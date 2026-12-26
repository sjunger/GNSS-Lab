"""Sky forecast (forecast.py, `gnsslab sky`, tab 8)."""

import datetime as dt
import json
import math

import numpy as np
import pytest

from gnsslab import almanac, cli, forecast as fc, gnav, position as po

PLACE = po.lla_to_ecef(50.0, 10.0, 0.0)
START = dt.datetime(2026, 12, 26, 12, 0, tzinfo=dt.timezone.utc)


def constellation(start=START):
    """24 GPS satellites in six planes and 24 GLONASS satellites."""
    week, tow = divmod(fc.gps_time(start), 604800)
    out = {}
    for i in range(24):
        a = {"system": "gps", "prn": i + 1, "week": int(week), "toa": tow, "sqrt_a": 5153.7,
             "e": 0.005, "i0": math.radians(55), "omega0": math.radians(60 * (i % 6)),
             "omega_dot": 0.0, "omega": 0.0, "m0": math.radians(90 * (i // 6) + 15 * (i % 6)),
             "health": 0}
        out[po.sat_id("gps", i + 1)] = a
    for slot in range(1, 25):
        a = gnav.example_almanac(slot, start.date())
        a["week"], a["toa"] = gnav.glonass_to_gps(start.date(), a["t_lam"], 18)
        out[po.sat_id("glonass", slot)] = a
    return out


def test_time_and_names():
    assert fc.gps_time(fc.GPS_EPOCH, 0) == 0
    assert fc.constellations(["l5", "g2", "e5a"]) == ("gps", "galileo", "glonass")
    assert fc.constellations(["b1i", "b3i"]) == ("beidou",)
    with pytest.raises(ValueError):
        fc.constellations(["gps", "nonsense"])
    assert fc.name(0, {"system": "glonass", "channel": -7}) == "R-07"
    assert fc.name(0, {"system": "beidou", "prn": 30}) == "C30"


def test_sector():
    assert fc.in_sector(200, (170, 355)) and not fc.in_sector(100, (170, 355))
    assert fc.in_sector(350, (300, 60)) and fc.in_sector(10, (300, 60))
    assert not fc.in_sector(180, (300, 60))
    assert fc.in_sector(123, None) and fc.in_sector(123, (0, 360))


def test_forecast_agrees_with_the_receiver():
    """Same elevations as the search prediction, same PDOP as the position fix."""
    alm = constellation()
    ms = fc.forecast(alm, PLACE, START, 6, 60, ["gps"], 10)
    assert len(ms) == 7 and ms[-1].time - ms[0].time == dt.timedelta(hours=6)
    for m in ms:
        t = fc.gps_time(m.time)
        el = almanac.AlmanacStore(alm).elevations(t, PLACE, range(1, 25))
        assert {k: round(v[1], 6) for k, v in m.seen.items()} == \
            {f"G{p:02d}": round(e, 6) for p, e in el.items() if e >= 10}
        u = np.array([almanac.position(alm[int(k[1:])], t) - PLACE for k in m.seen])
        h = np.column_stack([-u / np.linalg.norm(u, axis=1)[:, None], np.ones(len(u))])
        assert m.pdop == pytest.approx(po._dop(h, PLACE)["pdop"], rel=1e-6)


def test_forecast_limits():
    alm = constellation()
    whole = fc.forecast(alm, PLACE, START, 1, 60, ["gps", "g2"], 5)[0]
    west = fc.forecast(alm, PLACE, START, 1, 60, ["gps", "g2"], 5, (180, 360))[0]
    assert {k[0] for k in whole.seen} == {"G", "R"}
    assert west.hidden and {**west.seen, **west.hidden} == whole.seen and west.pdop >= whole.pdop
    k = next(k for k in whole.seen if k[0] == "G")
    alm[int(k[1:])]["health"] = 1                           # out of service
    assert k not in fc.forecast(alm, PLACE, START, 1, 60, ["gps"], 5)[0].seen
    late = START + dt.timedelta(days=20)                    # almanacs too old
    assert fc.usable(alm, late, ["gps"]) == 0 and fc.usable(alm, START, ["gps"]) == 24
    assert not fc.forecast(alm, PLACE, late, 1, 60, ["gps"])[0].seen
    with pytest.raises(ValueError):
        fc.forecast(alm, PLACE, START, 1, 0)


def test_wrong_almanac_and_shared_channel(tmp_path):
    """A wrong GLONASS almanac in the store is dropped; two satellites on one channel count once."""
    from gnsslab.live import EphemerisCache
    alm = constellation()
    a = dict(alm[po.sat_id("glonass", 15)], dT=1934.8, di=-0.238, e=0.0205)    # 26 Dec 2026
    assert not gnav.almanac_plausible(a)
    p = tmp_path / "c.json"
    p.write_text(json.dumps({"almanacs": {**{str(k): v for k, v in alm.items()},
                                          str(po.sat_id("glonass", 15)): a}}, default=float))
    assert set(EphemerisCache(str(p)).almanacs) == set(alm) - {po.sat_id("glonass", 15)}
    m = fc.forecast(alm, PLACE, START, 1, 60, ["glonass"], 0)[0]
    glo = [k for k in alm if alm[k]["system"] == "glonass"]
    t = fc.gps_time(START)
    up = [k for k in glo if po.azimuth_elevation(PLACE, almanac.position(alm[k], t))[1] > 0]
    alm[up[0]]["channel"] = alm[up[1]]["channel"]
    n = fc.forecast(alm, PLACE, START, 1, 60, ["glonass"], 0)[0]
    assert len(m.seen) == len(up) and len(n.seen) == len(up) - 1 and n.pdop > m.pdop


def test_span_text():
    def w(a, b):
        return tuple(fc.Moment(START + dt.timedelta(hours=h)) for h in (a, b, a))
    assert fc.span_text(w(0, 0)).count(":") == 1 and "–" not in fc.span_text(w(0, 0))
    assert fc.span_text(w(0, 1)).count(" ") == 1 and fc.span_text(w(0, 24)).count(" ") == 2


def test_pdop_counts_the_clocks():
    four = [("gps", 0, 80), ("gps", 0, 20), ("gps", 120, 20), ("gps", 240, 20)]
    assert fc.pdop(four) < 3
    assert fc.pdop(four[:3]) == float("inf")
    # one satellite of another constellation brings a clock of its own: no gain, no loss
    assert fc.pdop(four + [("glonass", 60, 45)]) == pytest.approx(fc.pdop(four))
    assert fc.pdop(four[:3] + [("glonass", 60, 45)]) == float("inf")


def test_windows():
    ms = [fc.Moment(START + dt.timedelta(minutes=i), pdop=p)
          for i, p in enumerate([9, 3, 2, 4, float("inf"), 5])]
    assert [(a.pdop, b.pdop, c.pdop) for a, b, c in fc.windows(ms, 6)] == [(3, 4, 2), (5, 5, 5)]
    assert fc.windows(ms, 1) == []


def test_command(tmp_path, capsys):
    now = dt.datetime.now(dt.timezone.utc).replace(second=0, microsecond=0)
    cache, out = tmp_path / "c.json", tmp_path / "o.json"
    cache.write_text(json.dumps({"almanacs": {str(k): v for k, v in constellation(now).items()}},
                                default=float))
    arg = ["sky", "--cache", str(cache), "--hours", "2", "--locator", "JO50aa"]
    assert not cli.main(arg + ["--system", "gps+g2", "--azimuth", "300-60", "--json", str(out)])
    text = capsys.readouterr().out
    assert "48 almanacs" in text and "PDOP up to 6" in text
    z = json.loads(out.read_text())
    assert len(z) == 5 and z[0]["outside_sector"]
    with pytest.raises(SystemExit, match="No almanacs"):
        cli.main(arg + ["--system", "galileo"])
    for bad in (["--system", "nonsense"], ["--azimuth", "west"], ["--step", "0"]):
        with pytest.raises(SystemExit):
            cli.main(arg + bad)


def test_tab(tmp_path, monkeypatch):
    pytest.importorskip("PySide6")
    from PySide6 import QtCore, QtWidgets
    from gnsslab import live
    from gnsslab.gui import MainWindow
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    now = dt.datetime.now(dt.timezone.utc)
    cache = tmp_path / "c.json"
    monkeypatch.setattr(live, "default_cache_path", lambda: str(cache))
    w = MainWindow(QtCore.QSettings(str(tmp_path / "t.ini"), QtCore.QSettings.IniFormat))
    t = w.sky_tab
    t.calculate()
    assert "No almanacs" in t.label.text() and not t.moments
    cache.write_text(json.dumps({"almanacs": {str(k): v for k, v in constellation(now).items()}},
                                default=float))
    t.systems.setCurrentIndex(1)                            # GPS
    t.hours.setValue(3)
    t.az0.setValue(180)
    t.calculate()
    assert len(t.moments) == 19 and "24 almanacs" in t.label.text()
    t.slider.setValue(5)
    assert f"{len(t.moments[5].seen)} satellites" in t.when.text()
    assert t.cursors[0].value() == t.moments[5].time.timestamp()
    w.pos_tab.reference.setText("")
    t.calculate()
    assert "locator" in t.label.text() and not t.moments
    w.close()
    app.processEvents()
