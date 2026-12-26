"""Tests of stage 6A: jamming and spoofing guard.

All jamming and spoofing signals exist only as files or in memory –
they are never transmitted.
"""

import copy
import math

import numpy as np
import pytest

from gnsslab import guard as gd
from gnsslab import live
from gnsslab import navigation as nv
from gnsslab import position as po
from gnsslab.signalgen import Jammer, SatSignal, Scenario, generate, generate_file

T_START = 300626.0
WEEK = 2448


def _gps_unix(tow):
    return nv.GPS_EPOCH.timestamp() + WEEK * nv.WEEK_S + tow - po.DEFAULT_LEAP_SECONDS


# ---------------------------------------------------------------- generator
def test_jammer_in_generator():
    sz = Scenario(fs=2e6, seed=1, sats=[SatSignal(prn=3, cn0=45, start_s=0.5)],
                  jammers=[Jammer("cw", 30.0, 1e5, 0.2, 0.4), Jammer("noise", 10.0, 0, 0.6)])
    x = generate(sz, int(0.8 * sz.fs))
    p = [10 * np.log10(np.mean(np.abs(x[i:i + 200000]) ** 2)) for i in range(0, x.size, 200000)]
    quiet = p[0]
    assert p[2] - quiet == pytest.approx(30.0, abs=0.3)     # 0.2–0.4 s: continuous wave
    assert p[4] - quiet == pytest.approx(0.0, abs=0.3)      # quiet in between
    assert p[7] - quiet == pytest.approx(10.4, abs=0.4)     # from 0.6 s: noise (+1 part noise floor)
    # spectrum: line exactly at 100 kHz
    seg = x[int(0.25 * sz.fs):int(0.25 * sz.fs) + 8192]
    f = np.fft.fftfreq(seg.size, 1 / sz.fs)
    assert f[np.argmax(np.abs(np.fft.fft(seg)))] == pytest.approx(1e5, abs=300)
    with pytest.raises(ValueError):
        generate(Scenario(fs=2e6, jammers=[Jammer("pulse", 10.0)]), 1000)


# ---------------------------------------------------------------- single checks
def _noise(rng, n, sigma=3.4):
    return ((rng.standard_normal(n) + 1j * rng.standard_normal(n)) * sigma / math.sqrt(2)) \
        .astype(np.complex64)


def test_level_spectrum_and_hold():
    fs = 2e6
    g = gd.Guard(fs)
    rng = np.random.default_rng(2)
    n = 4096 * 32
    for t in range(1, 13):
        g.spectrum(float(t), _noise(rng, n))
    assert g.level_ref == pytest.approx(10 * math.log10(3.4 ** 2 / 128 ** 2), abs=0.2)
    assert g.p["level"].level == 0 and g.p["spectrum"].level == 0
    # weak continuous wave: level hardly changed, but a new line
    tt = np.arange(n) / fs
    for t in range(13, 16):
        g.spectrum(float(t), _noise(rng, n) + (1.5 * np.exp(2j * np.pi * 250e3 * tt))
                   .astype(np.complex64))
    assert g.p["level"].level == 0
    assert g.p["spectrum"].level == 2 and "+250.0 kHz" in g.p["spectrum"].text
    assert g.traffic_light()["jamming"] == 2 and g.traffic_light()["spoofing"] == 0
    # noise jammer +7 dB
    g.spectrum(16.0, _noise(rng, n, 3.4 * 10 ** (7 / 20)))
    assert g.p["level"].level == 2
    # hold: the level drops only after hold_s without a finding
    for t in range(17, 25):
        g.spectrum(float(t), _noise(rng, n))
    assert g.p["level"].level == 2
    for t in range(25, 30):
        g.spectrum(float(t), _noise(rng, n))
    assert g.p["level"].level == 0 and g.p["level"].max_level == 2
    assert any("normal again" in e for e in g.events)


def test_cn0_checks_and_consequences():
    g = gd.Guard(2e6)
    values = {3: 33.0, 8: 36.0, 14: 41.0, 22: 30.0}
    for t in range(0, 40):
        g.channels(float(t), values)
    assert g.p["cn0_drop"].level == 0 and g.p["cn0_pattern"].level == 0
    # all 9 dB weaker at the same time
    for t in range(40, 45):
        g.channels(float(t), {p: c - 9.0 for p, c in values.items()})
    assert g.p["cn0_drop"].level == 2 and "shadowing" in g.p["cn0_drop"].text
    # three losses in a short time
    for i, prn in enumerate((3, 8, 14)):
        g.loss(45.0 + i, prn)
    assert g.p["losses"].level == 1
    # consequence: a position jump after the jamming started does not count as spoofing
    g._set(50.0, "jump", 2, "position jumped by 900 m")
    a = g.traffic_light()
    assert a["spoofing"] == 0 and a["consequences"] == ["jump"] and "corrupted" in a["text"]
    # spoofing pattern: all strong and equal
    g2 = gd.Guard(2e6)
    for t in range(0, 5):
        g2.channels(float(t), {p: 47.0 + 0.1 * (p % 3) for p in (1, 4, 9, 17, 23)})
    assert g2.p["cn0_pattern"].level == 1 and "almost equal" in g2.p["cn0_pattern"].text
    assert g2.traffic_light()["text"].startswith("Spoofing")
    g3 = gd.Guard(2e6)
    g3.channels(0.0, {1: 58.0, 4: 40.0, 9: 35.0, 17: 44.0})
    assert "unnaturally strong" in g3.p["cn0_pattern"].text


class _S:
    """Minimal solution for the position, clock and time checks."""

    def __init__(self, ecef, clock_m, t_gps, pdop=None):
        self.ecef, self.clock_m, self.t_gps = np.asarray(ecef, float), clock_m, t_gps
        if pdop is not None:
            self.dop = {"pdop": pdop}


def test_jump_after_weak_first_fix_is_no_spoofing():
    """Live test 10 December 2026: the first fix had 4 satellites and PDOP 52 and
    was about 400 m off; when a fifth satellite came in, the position "jumped"
    by 431 m to the truth. That is weak geometry, not a spoofer."""
    f = po.maidenhead_square("JO31jf")
    here = po.lla_to_ecef(f["lat"] + 0.005, f["lon"], 80.0)
    off = here + np.array([300.0, -250.0, 150.0])           # 430 m off
    rng = np.random.default_rng(2)
    g = gd.Guard(2e6)
    for t in range(20):                                       # weak geometry
        g.solution(float(t), _S(off + rng.normal(0, 40, 3), 1000.0 + 105.0 * t, T_START + t,
                                pdop=52.0))
    for t in range(20, 60):                                   # fifth satellite: PDOP 6
        g.solution(float(t), _S(here + rng.normal(0, 5, 3), 1000.0 + 105.0 * t, T_START + t,
                                pdop=6.0))
        assert g.p["jump"].level == 0, (t, g.p["jump"].text)
        if t == 25:
            assert "limit 780 m at PDOP 52" in g.p["jump"].text
    assert g.p["jump"].text == "stable (deviation " + g.p["jump"].text.split("(deviation ")[1]
    assert "limit" not in g.p["jump"].text                    # good geometry again
    # with good geometry a jump of 431 m is still an alarm
    for t in range(60, 64):
        g.solution(float(t), _S(off, 1000.0 + 105.0 * t, T_START + t, pdop=6.0))
    assert g.p["jump"].level == 2 and "limit" not in g.p["jump"].text


def test_position_clock_time():
    f = po.maidenhead_square("JO31jf")
    ref = po.lla_to_ecef(f["lat"], f["lon"], 0.0)
    g = gd.Guard(2e6, reference_ecef=ref)
    here = po.lla_to_ecef(f["lat"] + 0.005, f["lon"], 80.0)
    rng = np.random.default_rng(1)
    for t in range(30):
        g.solution(float(t), _S(here + rng.normal(0, 15, 3), 1000.0 + 105.0 * t, T_START + t),
                   gps_expected=T_START + t + 0.4)
    for k in ("position", "jump", "clock", "time"):
        assert g.p[k].level == 0, (k, g.p[k].text)
    assert g.p["position"].text.startswith("0.6 km")
    # spoofer takes over: position 2 km away, clock jumps by 20 µs, time +40 s
    away = po.lla_to_ecef(f["lat"] + 0.02, f["lon"] + 0.01, 80.0)
    for t in range(30, 34):
        g.solution(float(t), _S(away, 1000.0 + 105.0 * t + 6000.0, T_START + t + 40.0),
                   gps_expected=T_START + t)
    assert g.p["jump"].level == 2 and "jumped" in g.p["jump"].text
    assert g.p["clock"].level == 1 and "20.0 µs" in g.p["clock"].text
    assert g.p["time"].level == 2 and "+40.0 s" in g.p["time"].text
    assert g.p["position"].level == 0                      # 2 km: still in the reference area
    g._set(40.0, "position", 0, "")
    g.solution(40.0, _S(po.lla_to_ecef(52.52, 13.40, 40.0), 0.0, T_START + 40))
    assert g.p["position"].level == 2                      # Berlin instead of Düsseldorf
    # week change in the time comparison
    g2 = gd.Guard(2e6)
    g2.solution(0.0, _S(here, 0.0, 1.0), gps_expected=604799.0)
    assert g2.p["time"].level == 0 and "+2.0 s" in g2.p["time"].text


def test_ephemeris():
    g = gd.Guard(2e6)
    eph = nv.example_ephemeris(7, nv.toe_for(T_START), WEEK)
    g.ephemeris(1.0, 7, eph, copy.deepcopy(eph))
    assert g.p["ephemeris"].level == 0 and "matches" in g.p["ephemeris"].text
    wrong = copy.deepcopy(eph)
    wrong["m0"] += 1e-4                                    # ≈ 2.7 km along the orbit
    g.ephemeris(2.0, 7, wrong, eph)
    assert g.p["ephemeris"].level == 1 and "deviates" in g.p["ephemeris"].text
    impossible = copy.deepcopy(eph)
    impossible["sqrt_a"] *= 1.05
    g.ephemeris(3.0, 7, impossible)
    assert g.p["ephemeris"].level == 2 and "impossible" in g.p["ephemeris"].text


def test_eccentric_galileo_orbit_is_plausible():
    """Live test 10 December 2026: E18 (elliptical orbit since its launch in 2014)
    was at 32 516 km and the old radius check reported spoofing."""
    import math
    g = gd.Guard(2e6)
    e18 = nv.example_ephemeris(18, nv.toe_for(T_START), WEEK)
    e18.update(system="galileo", sqrt_a=math.sqrt(27_977.6e3), e=0.1563)
    assert gd.orbit_kind(e18).startswith("eccentric Galileo orbit")
    g.ephemeris(1.0, 118, e18)
    assert g.p["ephemeris"].level == 0 and "eccentric" in g.p["ephemeris"].text
    normal = dict(e18, sqrt_a=math.sqrt(29_600.3e3), e=0.0003)
    assert gd.orbit_kind(normal) == "Galileo orbit"
    # impossible combinations: eccentric orbit radius with a circular orbit,
    # GPS with Galileo's orbit, an eccentric orbit far too elongated
    for bad in (dict(e18, e=0.001), dict(e18, e=0.4), dict(e18, sqrt_a=math.sqrt(25_000e3)),
                dict(normal, system="gps")):
        assert gd.orbit_kind(bad) is None, bad
    g.ephemeris(2.0, 118, dict(e18, e=0.4))
    assert g.p["ephemeris"].level == 2
    assert "eccentricity 0.400 – impossible" in g.p["ephemeris"].text


def test_ephemeris_finding_decays():
    """Live test 10 December 2026: one ephemeris finding stayed until the end of
    the run, because the check only runs when a new data set arrives."""
    f = po.maidenhead_square("JO31jf")
    here = po.lla_to_ecef(f["lat"], f["lon"], 80.0)
    g = gd.Guard(2e6)
    eph = nv.example_ephemeris(7, nv.toe_for(T_START), WEEK)
    g.ephemeris(10.0, 7, dict(eph, e=0.4))
    assert g.p["ephemeris"].level == 2
    for t in range(11, 130):
        g.solution(float(t), _S(here, 1000.0 + 105.0 * t, T_START + t))
    assert g.p["ephemeris"].level == 2                    # 119 s: still held
    g.solution(130.0, _S(here, 1000.0 + 105.0 * 130, T_START + 130))
    assert g.p["ephemeris"].level == 0
    assert g.p["ephemeris"].text.startswith("no new finding for 120 s (last: PRN 7")
    assert g.p["ephemeris"].max_level == 2                # stays in the run summary


def test_doppler_finding_ends_without_positions():
    """L2C live run 20 December 2026: the position was lost right after a Doppler
    finding, the check never ran again and the alarm stayed until the end."""
    g = gd.Guard(2e6)
    g._set(435.0, "doppler", 2, "spread 98 Hz")
    for t in range(436, 495):
        g.channels(float(t), {1: 30.0})
    assert g.p["doppler"].level == 2                      # 59 s: still held
    g.channels(495.0, {1: 30.0})
    assert g.p["doppler"].level == 0
    assert g.p["doppler"].text.startswith("not confirmed for 60 s")
    assert g.p["doppler"].max_level == 2                  # stays in the run summary


def test_doppler_check_skips_a_slipping_satellite():
    """The carrier of a weak satellite that slips is no sign of spoofing; a steady
    carrier at the wrong frequency is."""
    f = po.maidenhead_square("JN58")
    here = po.lla_to_ecef(f["lat"], f["lon"], 80.0)
    n, fs = 3000, 4e6
    sample = np.arange(n) * fs / 1000
    sol = _S(here, 1000.0, T_START)
    sol.sample, sol.velocity = sample[2500], None
    rng = np.random.default_rng(1)

    def chan(prn, error):
        eph = nv.example_ephemeris(prn, nv.toe_for(T_START), WEEK)
        r1, r2 = (np.linalg.norm(po.satellite_position(eph, sol.t_gps + d) - here)
                  for d in (-0.5, 0.5))
        orbit = -(r2 - r1) / 299792458.0 * 1575.42e6
        return po.Channel(prn, eph, sample, np.ones(n, bool), 0, 0.0,
                          f_carrier=orbit - 500.0 + rng.normal(0, 3, n) + error)

    good = [chan(p, 0.0) for p in (3, 7, 11)]
    slips = np.repeat(rng.normal(0, 60, n // 200), 200)
    slips[2400:2600] = 150.0
    z = po.doppler_check(good + [chan(20, slips)], sol)
    assert z["unsteady"] == [20] and len(z["satellites"]) == 3 and z["spread_hz"] < 1
    z = po.doppler_check(good + [chan(20, 200.0)], sol)
    assert z["unsteady"] == [] and z["spread_hz"] > 80


def test_doppler_finding_names_the_satellite():
    """L2C live run 21 December 2026: a Doppler finding must say which satellite
    is off, or it cannot be traced afterwards."""
    sats = {1312: -530.0, 1313: -528.0, 1315: -533.0, 1320: -420.0, 1325: -531.0}
    dk = {"satellites": {p: {"difference_hz": v} for p, v in sats.items()},
          "spread_hz": 44.0, "crystal_ppm": 0.34, "unsteady": [1310]}
    text = gd.doppler_detail(dk)
    assert "furthest G20 L2C +110 Hz" in text
    assert "the other 4 within ±3 Hz" in text
    assert "left out as unsteady: G10 L2C" in text
    del dk["unsteady"]
    assert "unsteady" not in gd.doppler_detail(dk)


def test_osnma_check():
    """Wrong tags make the guard suspicious, many of them or a wrong key: alarm."""
    g = gd.Guard(2e6)

    def st(ok=0, failed=0, keys_failed=0):
        return {"transmitting": [11], "root_key": "unchecked", "authenticated": [11],
                "counts": {"tags_ok": ok, "tags_failed": failed, "keys_failed": keys_failed,
                           "sig_failed": 0},
                "failures": ["tag ADKD0 for E11"] if failed or keys_failed else []}

    g.osnma(10.0, {"transmitting": []})
    assert not g.p["osnma"].active                       # no OSNMA: no statement
    g.osnma(20.0, st(ok=5))
    assert g.p["osnma"].level == 0 and "5 tags ok" in g.p["osnma"].text
    g.osnma(30.0, st(ok=5, failed=1))
    assert g.p["osnma"].level == 1
    g.osnma(40.0, st(ok=6, failed=1))
    assert g.p["osnma"].level == 1                       # held …
    g.osnma(331.0, st(ok=20, failed=1))
    assert g.p["osnma"].level == 0                       # … for 300 s
    g.osnma(340.0, st(ok=20, failed=1, keys_failed=1))
    assert g.p["osnma"].level == 2
    g2 = gd.Guard(2e6)
    g2.osnma(10.0, st(ok=1, failed=4))
    assert g2.p["osnma"].level == 2


def test_peak_job():
    fs = 2e6
    real = SatSignal(prn=12, doppler=1500.0, code_phase=200.0, cn0=42.0)
    fake = SatSignal(prn=12, doppler=1500.0, code_phase=650.0, cn0=46.0)
    other = SatSignal(prn=5, doppler=-800.0, code_phase=900.0, cn0=44.0)
    n = int(0.05 * fs)
    for sats, expected in (([real, other], False), ([real, other, fake], True)):
        iq = generate(Scenario(fs=fs, seed=3, sats=sats), n)
        chans = [(12, 1500.0, 200.0 * fs / 1.023e6), (5, -800.0, 900.0 * fs / 1.023e6)]
        res = {e["prn"]: e for e in gd.peak_job(iq, 0, fs, chans, 40)["results"]}
        assert res[5]["z2"] < 7.0
        if not expected:
            assert res[12]["z2"] < 7.0 and res[12]["tracking_strongest"]
        else:
            e = res[12]
            assert e["z2"] > 20 and not e["tracking_strongest"]   # the weaker one is tracked
            assert abs(abs(e["offset_chips"]) - 450.0) < 2.0
            assert 2.0 < e["separation_db"] < 6.0


def test_peak_job_with_pulses():
    """One millisecond with ten times the power is no second peak; a real one stays."""
    fs = 2e6
    n1 = int(fs / 1000)
    real = SatSignal(prn=12, doppler=1500.0, code_phase=200.0, cn0=42.0)
    fake = SatSignal(prn=12, doppler=1500.0, code_phase=650.0, cn0=46.0)
    chans = [(12, 1500.0, 200.0 * fs / 1.023e6)]
    rng = np.random.default_rng(5)
    for sats, expected in (([real], False), ([real, fake], True)):
        clean = generate(Scenario(fs=fs, seed=3, sats=sats), int(0.05 * fs))
        rms = np.sqrt(np.mean(np.abs(clean) ** 2))
        for k in (4, 17, 30):
            iq = clean.copy()
            iq[k * n1:(k + 1) * n1] += 3.0 * rms / np.sqrt(2) * (
                rng.standard_normal(n1) + 1j * rng.standard_normal(n1))
            e = gd.peak_job(iq, 0, fs, chans, 40)["results"][0]
            assert (e["z2"] > 9.0) == expected, (k, expected, e["z2"])


def test_time_from_filename():
    import time
    t = gd.time_from_filename("/x/gps_live_20261209_182533.bin")
    assert time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(t)) == "2026-12-09 18:25:33"
    assert gd.time_from_filename("/x/recording.bin") is None


# ---------------------------------------------------------------- live with scenarios
def _cache(path, sz):
    c = live.EphemerisCache(path)
    for s in sz.sats:
        e = nv.example_ephemeris(s.prn, nv.toe_for(T_START), WEEK)
        e["week"] = WEEK
        c.remember(s.prn, e)
    return path


def _run(path, sz, eph, history=None):
    q = live.FileSource(path, sz.fs, speed=0, reference_time=_gps_unix(T_START))
    msgs = []
    r = live.LiveReceiver(q, live.LiveParams(fs=sz.fs, cache=eph, wait_for_search=True),
                          message=msgs.append)
    cb = None
    if history is not None:
        cb = lambda z: history.append((z["runtime_s"], z["guard"]["level"]))
    z = r.run(callback=cb, interval=0.0)
    return r, z["guard"], "\n".join(msgs)


@pytest.fixture(scope="module")
def folder(tmp_path_factory):
    return tmp_path_factory.mktemp("guard")


def test_live_continuous_wave(folder):
    """First 12 s undisturbed (no false alarm), then a continuous wave: jamming, no spoofing."""
    sz, _ = gd.example_scenario("JO31jf", 18.0, max_sats=5,
                                jammers=[Jammer("cw", 25.0, 213e3, 12.0)])
    path = str(folder / "cw.bin")
    generate_file(path, sz, 18.0)
    history = []
    r, g, text = _run(path, sz, _cache(str(folder / "cw.json"), sz), history)
    before = [s for t, s in history if t < 12.0]
    assert before and max(before) == 0, text
    p = {x["key"]: x for x in g["checks"]}
    assert p["level"]["max_level"] == 2 and p["spectrum"]["max_level"] == 2, text
    assert "+212.9 kHz" in p["spectrum"]["max_text"]
    assert p["time"]["level"] == 0
    assert g["jamming"] == 2 and g["spoofing"] == 0 and g["text"].startswith("Jamming"), g
    assert "Guard alarm: Spectrum" in text


def test_live_spoofer_from_start(folder):
    """Spoofer (stronger, 60 km away, time +60 s) is found instead of the real signals."""
    sz, _ = gd.example_scenario("JO31jf", 16.0, max_sats=5,
                                spoofer={"locator": "JO31nr", "cn0": 48.0, "time_offset_s": 60.0})
    path = str(folder / "spoof.bin")
    generate_file(path, sz, 16.0)
    r, g, text = _run(path, sz, _cache(str(folder / "spoof.json"), sz))
    p = {x["key"]: x for x in g["checks"]}
    assert r.first_fix_s is not None and r.first_fix_s < 9.0, text
    assert p["position"]["level"] == 2 and "km from the reference location" in p["position"]["text"]
    assert p["time"]["level"] == 2 and "+60.0 s" in p["time"]["text"]
    assert p["cn0_pattern"]["max_level"] == 1
    assert p["peaks"]["level"] >= 1 and p["peaks"]["active"], text
    assert p["level"]["level"] == 0
    assert g["spoofing"] == 2 and g["jamming"] == 0 and g["text"].startswith("Spoofing")


def test_live_spoofer_later(folder):
    """Spoofer appears after 8 s next to the tracked real signals: double peaks."""
    sz, _ = gd.example_scenario("JO31jf", 16.0, max_sats=5,
                                spoofer={"locator": "JO31nr", "cn0": 48.0, "start_s": 8.0})
    path = str(folder / "later.bin")
    generate_file(path, sz, 16.0)
    r, g, text = _run(path, sz, _cache(str(folder / "later.json"), sz))
    p = {x["key"]: x for x in g["checks"]}
    assert p["peaks"]["level"] == 2, text
    assert "the weaker one is being tracked" in p["peaks"]["text"]
    assert p["position"]["level"] == 0                     # real signals are still tracked
    assert g["spoofing"] == 2 and g["jamming"] == 0


def test_cn0_drop_needs_three_satellites():
    """Field run: with only two satellites, one fading signal raised a jamming
    warning. Two satellites are not judged."""
    g = gd.Guard(2e6)
    values = {1: 36.0, 8: 30.0}
    for t in range(0, 40):
        g.channels(float(t), values)
    for t in range(40, 45):
        g.channels(float(t), {1: 30.0, 8: 22.0})
    assert g.p["cn0_drop"].level == 0 and "not judged" in g.p["cn0_drop"].text


# --------------------------------------------------------------------------- data gaps
def _steady(g, here, t0, t1, clock0=1000.0, jump_m=0.0):
    rng = np.random.default_rng(int(t0))
    for t in range(t0, t1):
        g.solution(float(t), _S(here + rng.normal(0, 3, 3), clock0 + 105.0 * t + jump_m,
                                T_START + t))


def test_data_gap_is_a_note_not_a_finding():
    """A short gap in the sample stream (HackRF USB) loses every satellite at once
    and steps the receiver clock: no jamming and no spoofing finding as long as
    the satellites come back within the grace time and the step is small."""
    f = po.maidenhead_square("JO31jf")
    here = po.lla_to_ecef(f["lat"] + 0.005, f["lon"], 80.0)
    notes = []
    g = gd.Guard(2e6, message=lambda t, m: notes.append(m))
    values = {3: 44.0, 8: 41.0, 14: 43.0, 22: 39.0, 27: 42.0}
    for t in range(0, 40):
        g.channels(float(t), values)
    _steady(g, here, 0, 40)
    # gap at 40 s: losses of all five, re-acquired 0.3 s later
    g.data_gap(40.0, list(values), "channels faded at once")
    for prn in values:
        g.loss(40.1, prn)                       # a late loss report belongs to the gap
        g.gap_recovered(40.3, prn)
    # first solution again 6 s later; the clock stepped by 3.24 ms (the missing piece)
    step = 3.24e-3 * 299792458.0
    for t in range(41, 60):
        g.channels(float(t), {p: c - 9.0 if t < 43 else c for p, c in values.items()})
    _steady(g, here, 46, 70, jump_m=step)
    assert all(p.level == 0 for k, p in g.p.items() if k != "level" and k != "spectrum"), \
        [(k, p.text) for k, p in g.p.items() if p.level]
    assert g.traffic_light()["level"] == 0
    text = "\n".join(notes)
    assert "Note: data gap – 5 satellites" in text
    assert "stepped by 3.240 ms" in text and "bridged – all 5 satellites back" in text
    assert g.state()["gaps"] == [{"t": 40.0, "sats": 5, "back": 5,
                                  "clock_ms": pytest.approx(3.24), "open": False}]


def test_clock_step_of_a_second_gap_within_a_minute():
    """Replay of 20 Dec 2026: the clock before the first gap falsified the length of
    the second one (3.592 instead of 5.500 ms)."""
    f = po.maidenhead_square("JO31jf")
    here = po.lla_to_ecef(f["lat"] + 0.005, f["lon"], 80.0)
    notes, ms = [], 299792.458
    g = gd.Guard(2e6, message=lambda t, m: notes.append(m))
    _steady(g, here, 0, 8)
    g.data_gap(8.0, [3, 8, 14, 22], "channels faded at once")   # too early to be judged
    _steady(g, here, 14, 45, jump_m=9.0 * ms)
    g.data_gap(45.0, [3, 8, 14, 22], "channels faded at once")
    _steady(g, here, 52, 70, jump_m=14.5 * ms)
    assert any("stepped by 5.500 ms" in n for n in notes), notes
    assert g.p["clock"].max_level == 0


def test_cn0_drop_just_before_a_gap_is_withdrawn():
    """2nd 60-min run: the common C/N0 alarm came 1.2 s before the receiver
    detected the gap; the gap withdraws it."""
    g = gd.Guard(2e6)
    values = {3: 44.0, 8: 41.0, 14: 43.0, 22: 39.0, 27: 42.0}
    for t in range(0, 40):
        g.channels(float(t), values)
    t = 40.0
    while g.p["cn0_drop"].level == 0 and t < 45:
        g.channels(t, {p: c - 12.0 for p, c in values.items()})
        t += 0.2
    assert g.p["cn0_drop"].level >= 1
    g.data_gap(t + 1.2, list(values), "channels faded at once")
    assert g.p["cn0_drop"].level == 0 and "data gap" in g.p["cn0_drop"].text


def test_data_gap_without_return_counts_as_losses():
    """If the satellites do not come back within the grace time it was more than a
    gap (shadow, jammer): the losses count as usual."""
    g = gd.Guard(2e6)
    g.data_gap(10.0, [3, 8, 14], "channels lost at once")
    g.gap_recovered(10.5, 3)
    g.channels(15.0, {3: 40.0})
    assert g.p["losses"].level == 0
    g.channels(21.0, {3: 40.0})                 # grace time over, 8 and 14 missing
    g.loss(21.5, 22)
    assert g.p["losses"].level == 1 and "3 satellites lost" in g.p["losses"].text


def test_signal_lost_before_the_receiver_quiets_the_guard():
    """60-min live test: the wideband split lost 0.25–0.42 s; the solutions of the
    next seconds jumped and the clock stepped by 109 ms – clock, Doppler, distance
    and jump alarms. Now the signal lost opens a quiet time, and a clock step up
    to the lost time is explained by it, with or without a detected gap."""
    f = po.maidenhead_square("JO31jf")
    here = po.lla_to_ecef(f["lat"] + 0.005, f["lon"], 80.0)
    notes = []
    g = gd.Guard(2e6, reference_ecef=here, message=lambda t, m: notes.append(m))
    _steady(g, here, 0, 40)
    g.samples_lost(40.0, 0.25)
    far = here + np.array([90e3, 0.0, 0.0])                   # corrupted fixes, 90 km off
    for t in range(40, 49):
        g.solution(float(t), _S(far, 5e7, T_START + t))
    g.data_gap(43.0, [3, 8, 14, 22], "channels faded at once")
    _steady(g, here, 52, 70, jump_m=0.109 * 299792458.0)       # 109 ms < 250 ms + 50 ms
    assert all(p.level == 0 for p in g.p.values()), [(k, p.text) for k, p in g.p.items()
                                                    if p.level]
    assert any("stepped by 109.000 ms" in n for n in notes), notes
    # signal lost without a gap the receiver noticed: the step is judged the same way
    g2 = gd.Guard(2e6)
    _steady(g2, here, 0, 40)
    g2.samples_lost(40.0, 0.3)
    _steady(g2, here, 51, 70, jump_m=0.2 * 299792458.0)
    assert g2.p["clock"].level == 0
    assert g2.state()["gaps"] == []
    # 2nd 60-min run: 108 ms lost – below the 0.2 s that are reported – and a gap:
    # the deficit to the wall clock explains the step, a bigger step stays an alarm
    for lost, level in ((0.12, 0), (0.0, 2)):
        g3 = gd.Guard(2e6)
        _steady(g3, here, 0, 40)
        g3.wall_deficit(0.01)
        g3.wall_deficit(0.01 + lost)
        g3.data_gap(40.0, [3, 8, 14, 22], "channels faded at once")
        _steady(g3, here, 46, 70, jump_m=0.108 * 299792458.0)
        assert g3.p["clock"].max_level == level


def test_clock_step_beyond_the_gap_threshold_stays_an_alarm():
    """A clock step of more than gap_clock_ms after a gap is not explained by it."""
    f = po.maidenhead_square("JO31jf")
    here = po.lla_to_ecef(f["lat"] + 0.005, f["lon"], 80.0)
    g = gd.Guard(2e6)
    _steady(g, here, 0, 40)
    g.data_gap(40.0, [3, 8, 14, 22], "channels faded at once")
    _steady(g, here, 46, 50, jump_m=0.2 * 299792458.0)        # 200 ms
    assert g.p["clock"].level == 2 and g.state()["gaps"][0]["clock_ms"] is None


# ---- stage 13: fixed antenna and second band ---------------------------------

def _here():
    f = po.maidenhead_square("JO31jf")
    lat, lon = f["lat"] + 0.005, f["lon"]
    return lat, lon, po.lla_to_ecef(lat, lon, 80.0)


def _east_north(lat, lon, e, n):
    return np.linalg.inv(po.enu_matrix(lat, lon)) @ np.array([e, n, 0.0])


def _wander(rng, n, sigma=2.0, tau=60.0):
    """Horizontal error of a filtered position: slow (correlated), not white."""
    a = math.exp(-1 / tau)
    e = np.zeros((n, 2))
    for k in range(1, n):
        e[k] = a * e[k - 1] + sigma * math.sqrt(1 - a * a) * rng.normal(size=2)
    return e


def _fixed(move, n, seed=5, sigma=1.0, pdop=1.5, raw=10.0, stationary=True, events=None):
    """Guard fed with n s of a fixed antenna; move(t) = (east, north) of the
    spoofer. The raw single epochs scatter by `raw` metres. Returns the guard and
    the first time with a finding."""
    lat, lon, here = _here()
    rng = np.random.default_rng(seed)
    w = _wander(rng, n, sigma)
    g = gd.Guard(2e6, gd.GuardParams(stationary=stationary))
    first = None
    for t in range(n):
        if events and t in events:
            events[t](g, float(t))
        e, m = np.array(move(t), float) + w[t]
        x = here + _east_north(lat, lon, e, m)
        q = pdop(t) if callable(pdop) else pdop
        g.solution(float(t), _S(x + rng.normal(0, raw, 3), 1000.0 + 105.0 * t, T_START + t,
                                pdop=q),
                   filtered=_S(x, 1000.0 + 105.0 * t, T_START + t, pdop=q))
        if first is None and g.p["motion"].level:
            first = t
    return g, first


def test_fixed_antenna_that_moves():
    """Like FGI-SpoofRepo TG_SFMC: 70 m away and on a circle at 3 m/s; the jump
    check (300 m) sees nothing."""
    def circle(t):
        a = 2 * math.pi * (t - 120) / 145.0
        return (70 * math.cos(a), 70 * math.sin(a)) if t >= 120 else (0, 0)
    g, first = _fixed(circle, 180, raw=3.0)
    assert 120 <= first <= 125
    assert g.p["motion"].level == 2 and "seems to move" in g.p["motion"].text
    assert g.p["jump"].level == 0                   # the old check stays quiet
    assert g.traffic_light()["spoofing"] == 2


def test_fixed_antenna_walking_away_slowly():
    """Dragged off at 1 m/s: found by speed or distance within a minute."""
    g, first = _fixed(lambda t: (max(0, t - 150), 0.0), 300)
    assert first is not None and 150 < first < 210, first
    assert g.p["motion"].max_level == 2


def test_fixed_antenna_real_scatter_stays_quiet():
    """Live run 17 December 2026: raw single epochs scatter by 10 m and more, and
    the filtered position steps by metres when a satellite comes or goes. The first
    version of the check reported motion for 2091 of 3319 s."""
    for seed in range(4):
        g, first = _fixed(lambda t: (12.0 if t >= 400 else 0.0, 0.0), 900, seed=seed,
                          sigma=2.0, pdop=3.0)
        assert g.p["motion"].active and first is None, (seed, first, g.p["motion"].max_text)
    off, _ = _fixed(lambda t: (0, 0), 200, stationary=False)
    assert not off.p["motion"].active


def test_fixed_antenna_single_outlier_is_no_motion():
    g, first = _fixed(lambda t: (2700.0 if t == 300 else 0.0, 0.0), 420)
    assert first is None, g.p["motion"].max_text


def _after_gaps(t):
    """Live run of 18 December 2026: after a gap at 300 s the position runs 12–17 m off
    while the satellites come back; after a second gap at 336 s it is off to the
    other side and runs back within 20 s – both halves of the window move the same
    way (0.7 m/s reported at 1 m from the anchor)."""
    if 300 <= t < 336:
        return (-14.0 * min(1.0, (t - 300) / 20), -9.8 * min(1.0, (t - 300) / 20))
    if 336 <= t < 356:
        return (14.0 * (356 - t) / 20, 9.8 * (356 - t) / 20)
    return (0.0, 0.0)


def test_fixed_antenna_quiet_after_data_gaps():
    gaps = {300: lambda g, t: g.data_gap(t, [1, 2, 3]),
            318: lambda g, t: [g.gap_recovered(t, p) for p in (1, 2, 3)],
            336: lambda g, t: g.data_gap(t, [1, 2, 3]),
            347: lambda g, t: [g.gap_recovered(t, p) for p in (1, 2, 3)]}
    g, first = _fixed(_after_gaps, 600, sigma=0.5, raw=3.0, events=gaps)
    assert first is None, g.p["motion"].max_text
    # without the gaps known the same positions look like motion
    g, first = _fixed(_after_gaps, 600, sigma=0.5, raw=3.0)
    assert first is not None
    # a real motion after a gap is still found once the pause is over
    g, first = _fixed(lambda t: (max(0.0, t - 300.0) * 1.0, 0.0), 600, raw=3.0,
                      events={300: lambda g, t: g.data_gap(t, [1, 2, 3])})
    assert first is not None and first <= 400, first


def test_fixed_antenna_anchor_waits_and_improves():
    """No anchor at weak geometry; a better one replaces it when the PDOP falls."""
    g, _ = _fixed(lambda t: (0, 0), 200, pdop=8.0)
    assert g._anchor is None and not g.p["motion"].active
    g, first = _fixed(lambda t: (0.0 if t < 250 else 15.0, 0.0), 500,
                      pdop=lambda t: 4.0 if t < 250 else 2.0)
    assert first is None and g._anchor_pdop == 2.0
    lat, lon, here = _here()
    assert abs((po.enu_matrix(lat, lon) @ (g._anchor - here))[0] - 15.0) < 5.0


def test_second_band_disagrees():
    """L1/E1 is spoofed, L5/E5a of the same antenna is not: the two positions part."""
    lat, lon, here = _here()
    rng = np.random.default_rng(8)
    g = gd.Guard(2e6)
    for t in range(0, 300):
        g.second_band(T_START + t + 0.02, here + rng.normal(0, 0.3, 3), "L5 band (B2a, E5a)")
    for t in range(0, 60):                          # 6 m apart: a bias, no finding
        x = here + _east_north(lat, lon, 6.0, 0.0) + rng.normal(0, 3, 3)
        g.solution(float(t), _S(x, 1000.0 + 105.0 * t, T_START + t, pdop=1.1))
        assert g.p["cross_band"].level == 0, g.p["cross_band"].text
    assert "agrees with the L5 band (B2a, E5a)" in g.p["cross_band"].text
    for t in range(60, 70):
        x = here + _east_north(lat, lon, 70.0, 0.0)
        g.solution(float(t), _S(x, 1000.0 + 105.0 * t, T_START + t, pdop=1.1))
    assert g.p["cross_band"].level == 2 and "70 m from the L5 band" in g.p["cross_band"].text
    # no position of the other band at this time: no judgement
    h = gd.Guard(2e6)
    h.second_band(T_START + 1000.0, here)
    h.solution(0.0, _S(here, 1000.0, T_START, pdop=1.1))
    assert not h.p["cross_band"].active


def test_second_band_positions_from_pos_json(tmp_path):
    import json
    p = tmp_path / "l5.json"
    ep = [{"t_gps": T_START + 1, "ecef": [1.0, 2.0, 3.0], "satellites": [po.E5A_ID + 2]},
          {"t_gps": T_START, "ecef": [1.0, 2.0, 4.0], "satellites": [po.B2A_ID + 20]}]
    p.write_text(json.dumps({"epochs": ep}))
    name, pos = gd.second_band_positions(str(p))
    assert name == "L5 band (B2a, E5a)" and [t for t, _ in pos] == [T_START, T_START + 1]
    p.write_text(json.dumps({"epochs": []}))
    with pytest.raises(ValueError):
        gd.second_band_positions(str(p))


def test_fixed_antenna_not_judged_with_weak_geometry():
    """L5 band live, 19 December 2026: with a new set of satellites at PDOP 80 the
    filtered position was 90 m off and ran back at 0.7 m/s – reported as motion."""
    def back(t):
        return (max(0.0, 90.0 - 0.7 * (t - 300)), 0.0) if t >= 300 else (0.0, 0.0)

    def pdop(t):
        return 3.6 if t < 300 else max(15.0, 82.0 - 0.45 * (t - 300))
    g, first = _fixed(back, 600, sigma=0.5, raw=3.0, pdop=pdop)
    assert first is None, g.p["motion"].max_text
    assert g.p["motion"].active and g._anchor is not None
    # a real move at usable geometry is still found
    g, first = _fixed(lambda t: (max(0, t - 450) * 3.0, 0.0), 600, pdop=lambda t: (
        3.6 if t < 300 else 60.0 if t < 400 else 5.0))
    assert first is not None and 450 < first < 510


def test_summary_names_every_check():
    """End of a live run: each check with how often it was evaluated; those without
    data are named in one line."""
    import json
    g = gd.Guard(2e6)
    g._set(5.0, "band_pair", 0, "3 satellite(s) on both bands agree")
    g._set(6.0, "band_pair", 1, "G28 L1 against G28 L2C: range +50 m")
    g._set(7.0, "band_pair", 0, "3 satellite(s) on both bands agree")
    lines = g.summary_lines()
    assert lines[0].startswith("Guard at the end: ")
    pair = next(x for x in lines if x.startswith("  Same satellite, two bands:"))
    assert "3× from 5 s" in pair and "highest suspicious: G28 L1 against G28 L2C" in pair
    assert "Same satellite, two bands" not in lines[-1]
    assert lines[-1].startswith("  not evaluated (no data for them): Level")
    d = next(c for c in g.state()["checks"] if c["key"] == "band_pair")
    assert d["evaluated"] == 3 and d["first_t"] == 5.0
    json.dumps(g.state(), default=float)


def test_antenna_removed_is_no_jammer():
    """C/N0 falls together with the level: a jammer adds power, so the signal path is named and it
    stays "suspicious"; lines of the receiver itself, now above the noise, are not new."""
    fs, n = 2e6, 4096 * 32
    values = {3: 44.0, 8: 41.0, 14: 43.0, 22: 39.0, 27: 42.0}
    rng = np.random.default_rng(4)
    own = 0.05 * np.exp(2j * np.pi * 300e3 * np.arange(n) / fs)          # of the receiver

    def run(sigma, line=0.0):
        g = gd.Guard(fs)
        for t in range(55):
            on = t >= 45
            x = _noise(rng, n, sigma if on else 10.0) + own.astype(np.complex64)
            if on and line:
                x = x + (line * np.exp(2j * np.pi * 100e3 * np.arange(n) / fs)).astype(np.complex64)
            g.spectrum(float(t), x)
            g.channels(float(t), {p: c - (12.0 if on else 0.0) for p, c in values.items()})
        for prn in (3, 8, 14):
            g.loss(55.0, prn)
        return g
    g = run(1.0)                                         # -20 dB
    assert g.p["cn0_drop"].max_level == 1 and "antenna, cable" in g.p["cn0_drop"].text
    assert g.p["losses"].level == 1 and "antenna, cable" in g.p["losses"].text
    assert g.p["spectrum"].max_level == 0 and g.p["level"].max_level == 0
    z = g.traffic_light()
    assert z["level"] == 1 and z["text"].startswith("Signal weaker") and "amming" not in z["text"]
    g = run(10.0)                                        # level unchanged: as before
    assert g.p["cn0_drop"].level == 2 and "amming" in g.traffic_light()["text"]
    g = run(1.0, line=8.0)                               # less noise, but a strong new line
    assert g.p["spectrum"].level == 2 and g.traffic_light()["level"] == 2
