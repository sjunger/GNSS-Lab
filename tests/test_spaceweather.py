"""Stage 8: space weather – readers, scales, look-up, weighting, guard context."""

import datetime as dt
import json

import numpy as np
import pytest

from gnsslab import guard as gd, spaceweather as sw

T0 = dt.datetime(2026, 12, 11, 17, 20, tzinfo=sw.UTC)


def _write(path, data):
    path.write_text(json.dumps(data))
    return str(path)


@pytest.fixture
def folder(tmp_path):
    # SWPC as tables (header row + rows) …
    _write(tmp_path / "kp_3h.json", [
        ["time_tag", "Kp", "a_running", "station_count"],
        ["2026-12-11 09:00:00.000", "2.33", "9", "8"],
        ["2026-12-11 12:00:00.000", "5.67", "80", "8"],
        ["2026-12-11 15:00:00.000", "6.33", "111", "8"]])
    _write(tmp_path / "plasma_7d.json", [
        ["time_tag", "density", "speed", "temperature"],
        ["2026-12-11 17:15:00.000", "12.5", "640.2", "300000"],
        ["2026-12-11 17:19:00.000", None, "650.0", "310000"]])
    _write(tmp_path / "mag_7d.json", [
        ["time_tag", "bx_gsm", "by_gsm", "bz_gsm", "lon_gsm", "lat_gsm", "bt"],
        ["2026-12-11 17:18:00.000", "3.1", "-2.0", "-14.2", "300", "-60", "15.0"]])
    # … and as lists of objects (GOES X-rays: two bands, only 0.1–0.8 nm counts)
    _write(tmp_path / "xray_7d.json", [
        {"time_tag": "2026-12-11T17:14:00Z", "satellite": 19, "flux": 6.2e-5,
         "energy": "0.1-0.8nm"},
        {"time_tag": "2026-12-11T17:14:00Z", "satellite": 19, "flux": 9e-4,
         "energy": "0.05-0.4nm"},
        {"time_tag": "2026-12-11T17:40:00Z", "satellite": 19, "flux": 2e-6,
         "energy": "0.1-0.8nm"}])
    _write(tmp_path / "f107.json", [
        {"time_tag": "2026-12-11T00:00:00", "frequency": 2800, "flux": 182}])
    # real-time solar wind: two spacecraft, only the active one counts; 1-min Kp as text
    _write(tmp_path / "wind_1m.json", [
        {"time_tag": "2026-12-11T17:19:30", "active": False, "proton_speed": 999.0},
        {"time_tag": "2026-12-11T17:19:40", "active": True, "proton_speed": 655.0,
         "proton_density": 12.5}])
    return str(tmp_path)


def test_kp_minute_file_text_values(tmp_path):
    p = _write(tmp_path / "kp_1m.json", [
        {"time_tag": "2026-12-11T17:19:00", "kp_index": 6, "estimated_kp": 6.33, "kp": "6P"}])
    assert sw.read(p)["kp"].values == [6.33]


def test_scales_and_texts():
    assert [sw.g_scale(k) for k in (None, 3.0, 4.33, 4.67, 5.33, 5.67, 7.0, 9.0)] == \
        [0, 0, 0, 1, 1, 2, 3, 5]
    assert sw.kp_text(4.67) == "5-" and sw.kp_text(5.0) == "5o" and sw.kp_text(5.33) == "5+"
    assert sw.xray_class(2.3e-5) == "M2.3" and sw.xray_class(1.2e-4) == "X1.2"
    assert sw.xray_class(4e-7) == "B4.0"
    assert [sw.r_scale(f) for f in (None, 9e-6, 1e-5, 5e-5, 1e-4, 1e-3, 3e-3)] == \
        [0, 0, 1, 2, 3, 4, 5]
    assert sw.iono_sigma_m(2.0) == 0.5 and sw.iono_sigma_m(4.67) == 2.0
    assert sw.iono_sigma_m(8.67) == 8.0 and sw.iono_sigma_m(None) == 0.0
    assert sw.slant_factor(90) == pytest.approx(1.0)
    assert 2.5 < sw.slant_factor(10) < 3.2


def test_archive_conditions(folder):
    a = sw.Archive.from_dir(folder)
    assert not a.errors
    c = a.at(T0)
    assert c.kp == pytest.approx(6.33) and c.g == 2 and c.storm
    assert c.kp_max_24h == pytest.approx(6.33)
    assert c.speed == pytest.approx(655.0) and c.density == pytest.approx(12.5)
    assert c.bz == pytest.approx(-14.2)
    assert c.xray == pytest.approx(6.2e-5) and c.r == 2 and c.flare   # ±10 min maximum
    assert c.f107 == pytest.approx(182)
    assert "Kp 6+" in c.summary() and "G2 storm" in c.summary() and "M6.2" in c.summary()
    d = c.as_dict()
    assert d["iono_sigma_zenith_m"] == 3.0 and d["xray_class"] == "M6.2"
    # long after the data: nothing valid any more, except Kp's 3-h window
    late = a.at(T0 + dt.timedelta(hours=5))
    assert late.kp is None and late.speed is None and late.xray is None
    assert sw.Archive.from_dir(folder).at(T0 - dt.timedelta(hours=6)).kp == pytest.approx(2.33)


def test_archive_history_and_gfz(folder, tmp_path):
    a = sw.Archive.from_dir(folder)
    a.save_archive(folder)
    b = sw.Archive([f for f in sw.Archive.from_dir(folder).files if "archive_" in f])
    assert b.at(T0).summary() == a.at(T0).summary()
    gfz = tmp_path / "Kp_ap_since_1932.txt"
    gfz.write_text("# YYYY MM DD hh.h hh._m days days_m Kp ap D\n"
                   "2026 12 11 15.0 16.50 34313.62500 34313.68750 7.333 154 0\n"
                   "2026 12 11 18.0 19.50 34313.75000 34313.81250 -1.000 -1 0\n")
    k = sw.read(str(gfz))["kp"]
    assert len(k.times) == 1 and k.at(T0, 3 * 3600) == pytest.approx(7.333)


def test_conditions_at_and_gps_time(folder):
    t = sw.gps_to_utc(2448, 5 * 86400 + 17 * 3600 + 20 * 60 + 18, 18)
    assert t == T0
    assert sw.conditions_at(t, folder).g == 2
    assert sw.conditions_at(t, folder + "/empty") is None


def test_guard_names_space_weather(folder):
    g = gd.Guard(4e6)
    c = sw.Archive.from_dir(folder).at(T0)
    g.space_weather(10.0, c)
    assert any("Space weather" in e for e in g.events)
    for i in range(3):
        g.loss(20.0 + i, 5 + i)
    assert "geomagnetic storm G2" in g.p["losses"].text
    assert g.p["losses"].level == 1                     # context only: not lowered
    assert g.state()["space_weather"].startswith("Kp 6+")


def test_iono_sigma_weights_low_satellites():
    from gnsslab import estimation as es
    par = es.EstimatorParams(iono_sigma_zenith=3.0)
    # variance added for a satellite at 10° vs 80°: the low one counts much less
    lo = (3.0 * sw.slant_factor(10)) ** 2
    hi = (3.0 * sw.slant_factor(80)) ** 2
    assert lo / hi > 7
    assert par.iono_sigma_zenith == 3.0
