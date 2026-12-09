"""Tests of stage 4: coordinates, locator, corrections, least squares, end to end."""

import math

import numpy as np
import pytest

from gnsslab import navigation as nv
from gnsslab import position as po

T0 = 300630.0
WEEK = 2448


def test_maidenhead():
    f = po.maidenhead_square("JO31jf")
    assert f["lat_min"] == pytest.approx(51.208333) and f["lon_min"] == pytest.approx(6.75)
    assert po.maidenhead(f["lat"], f["lon"]) == "JO31jf"
    assert po.maidenhead(48.1462, 11.6083) == "JN58td"            # Munich
    assert po.maidenhead(-33.8688, 151.2093, 4) == "QF56"           # Sydney
    assert po.maidenhead(51.227728, 6.792852, 8) == "JO31jf54"
    with pytest.raises(ValueError):
        po.maidenhead_square("JO3")


def test_coordinates_round_trip():
    for lat, lon, h in ((51.2, 6.8, 60.0), (-33.9, 151.2, 5.0), (0.0, -170.0, 3000.0), (89.9, 10, 0)):
        lat2, lon2, h2 = po.ecef_to_lla(po.lla_to_ecef(lat, lon, h))
        assert (lat2, lon2) == pytest.approx((lat, lon), abs=1e-9)
        assert h2 == pytest.approx(h, abs=1e-3)
    assert np.linalg.norm(po.lla_to_ecef(0, 0, 0)) == pytest.approx(po.WGS_A)


def test_corrections_order_of_magnitude():
    assert po.troposphere(90.0) == pytest.approx(2.47 / 1.0121, rel=1e-6)
    assert 20 < po.troposphere(5.0) < 30
    iono = nv.EXAMPLE_IONO_UTC
    zenith = po.klobuchar(iono, 51.2, 6.8, 0.0, 90.0, 14 * 3600) * po.C
    low = po.klobuchar(iono, 51.2, 6.8, 0.0, 10.0, 14 * 3600) * po.C
    night = po.klobuchar(iono, 51.2, 6.8, 0.0, 90.0, 2 * 3600) * po.C
    assert 1.5 < zenith < 30 and low > 2 * zenith and night == pytest.approx(5e-9 * po.C, rel=0.1)


def _geometry(lat=51.2292, lon=6.7917, h=60.0, mask=5.0):
    rx = po.lla_to_ecef(lat, lon, h)
    toe = nv.toe_for(T0)
    meas, ephs = [], {}
    for prn in range(1, 33):
        eph = nv.example_ephemeris(prn, toe, WEEK)
        tsv, az, el = po.signal_time(eph, rx, T0)
        if el > mask:
            meas.append((prn, tsv))
            ephs[prn] = eph
    return rx, meas, ephs


def test_least_squares_exact():
    rx, meas, ephs = _geometry()
    assert len(meas) >= 5
    clock = 2.5e-3
    s = po.solve(meas, ephs, T0 + clock)
    assert np.linalg.norm(s.ecef - rx) < 0.05
    assert s.clock_m / po.C == pytest.approx(clock, abs=1e-9)
    assert s.t_gps == pytest.approx(T0, abs=1e-9)
    assert s.rms < 0.05
    # recompute the DOP ourselves
    h = []
    for p in s.sats:
        az, el = s.az_el[p]
        a, e = math.radians(az), math.radians(el)
        h.append([-math.cos(e) * math.sin(a), -math.cos(e) * math.cos(a), -math.sin(e), 1.0])
    q = np.linalg.inv(np.array(h).T @ np.array(h))
    assert s.dop["hdop"] == pytest.approx(math.sqrt(q[0, 0] + q[1, 1]), rel=1e-3)
    assert s.dop["vdop"] == pytest.approx(math.sqrt(q[2, 2]), rel=1e-3)
    # without atmosphere correction an error of a few metres remains
    s2 = po.solve(meas, ephs, T0 + clock, po.Corrections(ionosphere=False, troposphere=False))
    assert 2 < np.linalg.norm(s2.ecef - rx) < 100


def test_outlier_and_mask():
    rx, meas, ephs = _geometry(mask=0.0)
    high = max(meas, key=lambda m: po.signal_time(ephs[m[0]], rx, T0)[2])[0]
    disturbed = [(p, t + (3e-6 if p == high else 0.0)) for p, t in meas]          # ≈ 900 m
    s = po.solve(disturbed, ephs, T0, mask_deg=10.0)
    assert high in s.rejected and "residual" in s.rejected[high]
    assert np.linalg.norm(s.ecef - rx) < 0.1
    low = [p for p, (az, el) in s.az_el.items() if el < 10]
    assert all(p in s.rejected for p in low)
    assert po.solve(meas[:3], ephs, T0) is None


def test_channel_interpolation():
    smp = np.arange(10) * 4000.0 + 0.5
    k = po.Channel(1, {}, smp, np.ones(10, bool), k_mark=4, tow_mark=100.0)
    assert k.t_sv(smp[4]) == pytest.approx(100.0)
    assert k.t_sv(smp[6] + 1000) == pytest.approx(100.00225)
    assert k.t_sv(0.0) is None and k.t_sv(smp[-1] + 1) is None


def test_check():
    z = {"lat": 51.2277, "lon": 6.7929, "height": 100.0, "residuals_rms_m": 2.0,
         "dop": {"pdop": 3.0}, "clock_drift_ppm": 0.35,
         "doppler": {"crystal_ppm": 0.345, "spread_hz": 0.2}}
    assert all(p["ok"] for p in po.check(z, "JO31jf"))
    z["lon"] = 7.5                                      # ≈ 50 km off
    res = po.check(z, "JO31jf")
    assert not res[0]["ok"] and "outside" in res[0]["text"]


@pytest.fixture(scope="module")
def pos_file(tmp_path_factory):
    from gnsslab.signalgen import generate_file
    f = po.maidenhead_square("JO31jf")
    sz, rx = po.scenario_from_orbits(f["lat"] + 0.01, f["lon"] - 0.02, 75.0, T0 - 3.0, 21.5,
                                     fs=2e6, max_sats=5, ppm=0.5, seed=4)
    path = str(tmp_path_factory.mktemp("pos") / "pos.bin")
    generate_file(path, sz, 21.5)
    return path, sz, rx


def test_end_to_end(pos_file):
    from gnsslab.tracking import ChannelStart, TrackParams, track_channel
    path, sz, rx = pos_file
    assert len(sz.sats) == 5
    tracks = [track_channel(path, ChannelStart(s.prn, sz.measured_doppler(s),
                                               s.code_phase * sz.fs / 1.023e6),
                            TrackParams(fs=sz.fs))
              for s in sz.sats]
    navc = nv.decode(tracks)
    chans, notes = po.channels_from(tracks, navc)
    assert len(chans) == 5, notes
    sols = po.positions(chans, sz.fs, 1.0)
    assert len(sols) >= 15
    z = po.summary(sols, "JO31jf", WEEK, None, chans)
    assert np.linalg.norm(np.array(z["ecef"]) - rx) < 5.0
    assert z["clock_drift_ppm"] == pytest.approx(0.5, abs=0.01)
    assert z["doppler"]["crystal_ppm"] == pytest.approx(0.5, abs=0.01)
    assert all(p["ok"] for p in z["checks"])
    assert z["gps_time"].startswith("2026-12-09 11:30:")


def test_cli_pos(pos_file, tmp_path, capsys):
    import json
    from gnsslab.cli import main
    path, sz, rx = pos_file
    js = str(tmp_path / "pos.json")
    assert main(["pos", path, "--fs", "2e6", "--processes", "1", "--json", js,
                 "--save", str(tmp_path / "pos.png")]) == 0
    out = capsys.readouterr().out
    assert "locator JO31" in out and "✗" not in out
    d = json.loads(open(js, encoding="utf-8").read())
    assert np.linalg.norm(np.array(d["summary"]["ecef"]) - rx) < 5.0
    assert (tmp_path / "pos.png").stat().st_size > 20000
