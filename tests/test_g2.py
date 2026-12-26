"""Stage 21: GLONASS L2OF (G2) – carriers, clock with Δτn, search → tracking → strings →
position, live, gap search, on synthetic band files."""

import os

import numpy as np
import pytest

from gnsslab import g2, gaps, glonass as glo, gnav, position as po, signalgen as sg, tracking as tk
from gnsslab.acquisition import acquire, load_window

FS, WEEK, DUR = 10e6, 2448, 16.0


def test_carriers_and_names():
    assert g2.carrier(1) == pytest.approx(1242.9375e6) and g2.carrier(14) == pytest.approx(1248.625e6)
    assert g2.F_CENTER == 1245.78125e6
    for p in g2.PRNS:                                    # 7/9 of L1 in every channel
        assert g2.carrier(p) / glo.carrier(p) == pytest.approx(7 / 9, abs=1e-12)
    i = po.sat_id("g2", 11)
    assert po.sat_label(i) == "R+03 G2" and po.system_of(i) == "g2" and not po.is_b3i(i)
    assert po.is_b3i(po.sat_id("b3i", 63)) and not po.is_g2(po.sat_id("b3i", 63))
    assert po.carrier_hz(i) == g2.carrier(11)
    from gnsslab import bands
    assert bands.for_frequency(1245.78125e6).name == "g2" == bands.band_for_system("g2").name


def test_clock_takes_off_the_later_l2_signal():
    """Δτn = t_f2 − t_f1 = 10 ns: the signal with the same time stamp leaves later, so with
    the L1 clock alone the satellite would look 3 m too far away."""
    e1 = dict(gnav.example_for(9, WEEK, 494460.0), dtau=10e-9)
    e2 = dict(e1, system="g2")
    t = e1["toe"] + 60.0
    assert gnav.clock_correction(e2, t) - gnav.clock_correction(e1, t) == pytest.approx(-10e-9)
    # time of transmission = stamp − Δt_SV: later on L2
    assert t - gnav.clock_correction(e2, t) > t - gnav.clock_correction(e1, t)


@pytest.fixture(scope="module")
def recording(tmp_path_factory):
    path = str(tmp_path_factory.mktemp("g2") / "g2.bin")
    _date, tod, _n4, _nt = gnav.gps_to_glonass(WEEK, 494460.0, 18)
    t0 = 494460.0 + (28.0 - tod % 30)
    sz, rx = po.scenario_from_orbits(30.0, 110.0, 200.0, t0, DUR, fs=FS, week=WEEK, mask_deg=10,
                                     max_sats=8, g2=True, cn0=(41, 48))
    assert sz.fc == g2.F_CENTER and all(s.system == "g2" for s in sz.sats) and len(sz.sats) == 8
    sg.generate_file(path, sz, DUR)
    yield path, sz, rx
    os.remove(path)


def test_position_from_a_file(recording):
    path, sz, rx = recording
    par = g2.acq_params(FS)                              # all 14 channels
    iq, start = load_window(path, "int8", FS, par.ms, 100)
    res = acquire(iq, par, start)
    assert sorted(k.prn for k in res.found()) == sorted(s.prn for s in sz.sats)
    trs = tk.track_all(path, tk.starts_from_acq(res.as_dict()), tk.TrackParams(fs=FS))
    assert all(tr.system == "g2" and tr.status == "tracking" for tr in trs)
    navc = gnav.decode(trs)
    assert all(k.system == "g2" and k.ephemeris["system"] == "g2" for k in navc)
    chans, notes = po.channels_from(trs, navc)
    assert len(chans) == 8, notes
    sols = po.positions(chans, FS, 1.0, po.Corrections(), 5.0)
    err = np.linalg.norm(np.mean([s.ecef for s in sols], axis=0) - rx)
    assert err < 5.0 and sols[-1].rms < 3.0
    dk = po.doppler_check(chans, sols[-1])               # orbit against carrier of each channel
    assert dk is not None and len(dk["satellites"]) == 8
    print("position error", err, "rms", sols[-1].rms)


def test_live(recording):
    from gnsslab import live
    path, sz, rx = recording
    r = live.LiveReceiver(live.FileSource(path, FS, speed=0), live.LiveParams(
        fs=FS, systems=("g2",), cache=None, guard=True, reference=None, spaceweather=False,
        wait_for_search=True))
    r.run()
    text = "\n".join(str(m) for m in r.messages)
    assert sorted(lc.tracker.prn for lc in r.channels.values()) == \
        sorted(s.prn for s in sz.sats), text
    assert all(lc.eph["system"] == "g2" for lc in r.channels.values()), text
    assert r.solutions and np.linalg.norm(r.solutions[-1].ecef - rx) < 8.0, text
    assert not r.jumps and r.guard.traffic_light()["level"] == 0, text
    assert {c["system"] for c in r.state()["channels"]} == {"g2"}


def _short(dur, tmp_path, missing, cut_s):
    sats = [(5, 1500.0), (8, -2100.0), (10, 900.0), (13, 300.0)]
    sz = sg.Scenario(fs=FS, ppm=0.3, seed=4, fc=g2.F_CENTER, sats=[
        sg.SatSignal(prn=p, system="g2", doppler=d, cn0=46, seed=i, code_phase=110.3 * (i + 1))
        for i, (p, d) in enumerate(sats)])
    full, path = str(tmp_path / "x.bin"), str(tmp_path / "gap.bin")
    sg.generate_file(full, sz, dur)
    raw = np.fromfile(full, dtype=np.int8).reshape(-1, 2)
    cut = int(cut_s * FS)
    np.concatenate([raw[:cut], raw[cut + missing:]]).tofile(path)
    return path, cut


def test_gap_search(tmp_path):
    path, cut = _short(5.2, tmp_path, 3400, 2.6)                    # 0.34 ms
    assert gaps.band_of(g2.F_CENTER) == "g2"
    r = gaps.find_gaps(path, fs=FS, band="g2", fc=g2.F_CENTER)
    assert len(r.prns) == 4 and len(r.gaps) == 1, (r.prns, r.gaps, r.notes)
    assert abs(r.gaps[0].sample - cut) <= 20000
    assert r.gaps[0].missing == pytest.approx(3400, abs=20.0)


def test_live_gap(tmp_path):
    """5.5 ms missing: noticed, all satellites back."""
    from gnsslab import live
    path, _ = _short(14.0, tmp_path, 55000, 9.0)
    r = live.LiveReceiver(live.FileSource(path, FS, speed=0), live.LiveParams(
        fs=FS, systems=("g2",), cache=None, spaceweather=False, wait_for_search=True))
    r.run()
    text = "\n".join(str(m) for m in r.messages)
    assert r.jumps == 1 and abs(r.data_gaps[0]["t"] - 9.0) < 1.5, text
    assert text.count("back after the jump") == 4, text


def test_bit_start_of_a_weak_signal():
    """30 dB-Hz: every position counts sign changes, the middle of the bits three times as
    many (real recording of 26 Dec 2026). Noise alone gives no bit start."""
    from gnsslab.glotracking import meander_boundary
    rng = np.random.default_rng(3)
    k = np.arange(3001)
    noise = rng.normal(size=(200, 3001)) + 1j * rng.normal(size=(200, 3001))
    found = []
    for i, z in enumerate(noise):
        bits = rng.integers(0, 2, 160) * 2 - 1
        for amp in (0.0, np.sqrt(2.0)):              # C/N0 30 dB-Hz: 0 dB in 1 ms
            s = z + amp * bits[(k + i) // 20 % 160] * np.where((k + i) % 20 < 10, 1, -1)
            flips = np.real(s[1:] * np.conj(s[:-1])) < 0
            m = meander_boundary(np.bincount(k[1:] % 20, weights=flips, minlength=20))
            if amp == 0.0:
                assert m is None
            elif m is not None:
                assert (m + i) % 20 == 0
                found.append(m)
    assert len(found) > 150


def test_search_command_takes_the_14_channels(tmp_path, capsys):
    from gnsslab import cli
    path = str(tmp_path / "s.bin")
    sg.generate_file(path, sg.Scenario(fs=FS, seed=2, fc=g2.F_CENTER, sats=[
        sg.SatSignal(prn=11, system="g2", doppler=900.0, cn0=48, code_phase=50.0)]), 0.2)
    cli.main(["acq", path, "--system", "g2", "--refine", "0"])
    out = capsys.readouterr().out
    assert "PRN 1–14" in out and "R+03 G2" in out
