"""Stage 9: GLONASS L1OF – code, FDMA channels, strings, Hamming code, time,
orbit, and the chain search → tracking → strings → position on a synthetic
band file."""

import datetime as dt
import math

import numpy as np
import pytest

from gnsslab import glonass as glo, gnav, position as po, signalgen as sg, tracking as tk
from gnsslab.acquisition import acquire, load_window


def test_code_and_channels():
    c = glo.code_bits()
    assert len(c) == 511 and int(c.sum()) == 256                  # m-sequence
    assert "".join(map(str, c[:9])) == "111111100"                # ICD 3.3.2.2
    assert glo.carrier(glo.PRNS[0]) == pytest.approx(1598.0625e6)  # k = −7
    assert glo.carrier(glo.PRNS[-1]) == pytest.approx(1605.375e6)  # k = +6
    assert glo.offset(8) == pytest.approx(281.25e3)               # k = 0 against the centre
    assert glo.label(8) == "R+00" and glo.label(1) == "R-07"
    assert po.sat_label(po.sat_id("glonass", 11)) == "R+03"
    assert po.is_glonass(po.sat_id("glonass", 1)) and not po.is_b1i(po.sat_id("glonass", 1))
    assert po.carrier_hz(po.sat_id("glonass", 8)) == pytest.approx(1602e6)


def test_hamming_corrects_single_bits():
    eph = gnav.example_for(9, 2448, 494460.0)
    v = dict(eph, nt=100, n4=8, n=eph["slot"], tk_h=5, tk_m=30, tk_s=30)
    for m in (1, 2, 3, 4, 5):
        b = gnav.string_bits(m, v)
        assert gnav.hamming_check(b.copy()) == (True, 0)
        for p in range(9, 86):                     # every data bit is corrected
            c = b.copy()
            c[p] ^= 1
            ok, fixed = gnav.hamming_check(c)
            assert ok and fixed == p and np.array_equal(c, b)
        c = b.copy()
        c[20] ^= 1
        c[50] ^= 1
        assert not gnav.hamming_check(c)[0]       # two errors: erased


def test_weak_signal_makes_no_false_string():
    """The relative code turns a wrong symbol into two wrong bits: the Hamming code "corrects"
    a third one or notices nothing. Such strings must not pass."""
    eph = gnav.example_for(9, 2448, 494460.0)
    sym, _lead = gnav.encode_symbols(eph, 2448, 494460.0, 1000)
    sym = np.asarray(sym, dtype=np.float64)
    per = 10 * np.arange(len(sym))
    good = {s.symbol: s.fields for s in gnav.find_strings(sym, per, per)}
    assert len(good) >= 4
    rng = np.random.default_rng(5)

    def count(sigma, tries):
        false = right = 0
        for _ in range(tries):
            z = sym + sigma * rng.normal(size=len(sym))
            for s in gnav.find_strings(z, per, per):
                same = good.get(s.symbol) == s.fields
                right, false = right + same, false + (not same)
        return right / (tries * len(good)), false / (tries * len(good))

    assert count(np.sqrt(2) / 2.2, 400)[1] < 0.005           # 6 % without the check of the bits
    assert count(np.sqrt(2) / 6.0, 50)[0] > 0.95             # about 30 dB-Hz: nearly all pass
    # a wrong first data bit alone is still corrected
    z = sym.copy()
    first = min(good)
    z[first:first + 2] *= -1
    got = {s.symbol: s for s in gnav.find_strings(z, per, per)}
    assert got[first].corrected == gnav.FIRST_BIT and got[first].fields == good[first]


def test_orbit_check():
    eph = gnav.example_for(9, 2448, 494460.0)
    assert gnav.orbit_plausible(eph)
    assert not gnav.orbit_plausible(dict(eph, x=eph["x"] + 16e6))
    assert not gnav.orbit_plausible(dict(eph, vz=eph["vz"] + 500.0))


def test_words_sign_magnitude():
    b = np.zeros(86, dtype=np.int8)
    gnav.write_word(b, -3.0, 35, 9, True, 1.0)
    assert b[35] == 1 and gnav.read_word(b, 35, 9, True, 1.0) == -3
    f = gnav.string_fields(gnav.string_bits(1, dict(gnav.example_for(9, 2448, 494460.0),
                                                    tk_h=5, tk_m=30, tk_s=30)))
    assert f["m"] == 1 and (f["tk_h"], f["tk_m"], f["tk_s"]) == (5, 30, 30)


def test_time_scales():
    # GLONASS time = UTC(SU) + 3 h; the day is counted in the 4-year interval N4
    assert gnav.day_date(2, 839) == dt.date(2002, 4, 18)          # ICD A.3.1.3: year 2002
    date, tod, n4, nt = gnav.gps_to_glonass(2448, 494460.0, 18)
    assert gnav.day_date(n4, nt) == date
    assert gnav.glonass_to_gps(date, tod, 18) == (2448, pytest.approx(494460.0))


def test_orbit_integration():
    eph = gnav.example_for(9, 2448, 494460.0)
    r0 = np.array([eph[k] for k in "xyz"])
    assert np.allclose(gnav.satellite_position(eph, eph["toe"]), r0)
    r = gnav.satellite_position(eph, eph["toe"] + 900.0)
    assert 25.3e6 < np.linalg.norm(r) < 25.7e6                     # stays on the orbit
    v = (gnav.satellite_position(eph, eph["toe"] + 0.5)
         - gnav.satellite_position(eph, eph["toe"] - 0.5))
    assert np.allclose(v, [eph["vx"], eph["vy"], eph["vz"]], atol=0.05)
    # forward and back again
    s = gnav.state_at(eph, eph["toe"] + 600.0)
    back = dict(eph, x=s[0], y=s[1], z=s[2], vx=s[3], vy=s[4], vz=s[5], toe=eph["toe"] + 600.0)
    assert np.allclose(gnav.satellite_position(back, eph["toe"]), r0, atol=0.01)
    assert gnav.clock_correction(eph, eph["toe"]) == pytest.approx(-eph["tau"])


def test_encode_decode_symbols():
    eph = gnav.example_for(9, 2448, 494460.0)
    sym, lead = gnav.encode_symbols(eph, 2448, 494460.0, 2000)
    assert len(sym) % gnav.STRING_SYMBOLS == 0
    # 10-ms symbols as from the tracker: the 0th symbol is a bit start
    n = len(sym)
    strings = gnav.find_strings(-sym.astype(float), np.arange(n) * 10, np.arange(n) * 1e4)
    assert len(strings) >= 9 and all(s.ok for s in strings)     # polarity-free (relative code)
    ms = [s.m for s in strings]
    assert all((b - a) % 15 == 1 for a, b in zip(ms, ms[1:]))


@pytest.fixture(scope="module")
def band_file(tmp_path_factory):
    """4 MS/s band file with channels −2…+2 – strings 1–5 within 16 s."""
    path = str(tmp_path_factory.mktemp("glo") / "g.bin")
    week = 2448
    _date, tod, _n4, _nt = gnav.gps_to_glonass(week, 494460.0, 18)
    sow = 494460.0 + (27.5 - tod % 30)               # the frame starts 2.5 s into the file
    sats = [sg.SatSignal(prn=k + 8, system="glonass", doppler=d, code_phase=cp, cn0=46,
                         nav_tow_s=sow, nav_week=week)
            for k, d, cp in ((-2, 1500, 100.3), (0, -2200, 300.7), (1, 800, 50.2),
                             (2, -400, 420.9))]
    sz = sg.Scenario(fs=4e6, fc=glo.F_CENTER, ppm=0.5, seed=3, sats=sats)
    sg.generate_file(path, sz, 16.0)
    return path, sz, sow


def test_search_tracking_and_strings(band_file):
    path, sz, sow = band_file
    par = glo.acq_params(4e6, prns=[6, 8, 9, 10, 12], doppler_max=5000)
    iq, start = load_window(path, "int8", 4e6, par.ms, 100)
    res = acquire(iq, par, start)
    found = {k.prn: k for k in res.found()}
    assert set(found) == {6, 8, 9, 10}
    for s in sz.sats:                               # Doppler around the channel's own carrier
        assert found[s.prn].doppler == pytest.approx(s.doppler - 0.5e-6 * glo.carrier(s.prn),
                                                     abs=150)
    trs = tk.track_all(path, tk.starts_from_acq(res.as_dict()), tk.TrackParams(fs=4e6),
                       processes=1)
    g = sg.Generator(sz, 100)
    for tr in trs:
        assert tr.status == "tracking" and tr.bit_boundary is not None
        ch = gnav.decode_track(tr)
        assert ch.ephemeris is not None, ch.note
        i = [s.prn for s in sz.sats].index(tr.prn)
        tm = ch.time_mark()
        chips = g.expected_chips(i, tm["sample"])
        assert min(chips % 511, 511 - chips % 511) < 0.05        # string start on a period
        assert tm["tow_s"] == pytest.approx(sow + round(chips / 511) * 1e-3, abs=1e-6)
        true = gnav.example_for(tr.prn, 2448, sow)
        assert ch.ephemeris["x"] == pytest.approx(true["x"], abs=1.0)
        assert ch.ephemeris["tau"] == pytest.approx(true["tau"], abs=1e-9)


def test_glonass_only_position(tmp_path):
    """Orbit-consistent scenario at 10 MS/s: GLONASS-only position, single-epoch least
    squares from raw pseudoranges within a few metres (8 satellites, PDOP about 2)."""
    week, lat, lon, h = 2448, 30.0, 110.0, 200.0
    _date, tod, _n4, _nt = gnav.gps_to_glonass(week, 494460.0, 18)
    t0 = 494460.0 + (28.0 - tod % 30)
    sz, rx = po.scenario_from_orbits(lat, lon, h, t0, 13.0, fs=10e6, week=week, mask_deg=10,
                                     max_sats=8, glonass=True, cn0=(46, 47))
    assert len(sz.sats) >= 4 and all(s.system == "glonass" for s in sz.sats)
    path = str(tmp_path / "p.bin")
    sg.generate_file(path, sz, 13.0)
    par = glo.acq_params(10e6, prns=[s.prn for s in sz.sats], doppler_max=5000)
    iq, start = load_window(path, "int8", 10e6, par.ms, 100)
    res = acquire(iq, par, start)
    trs = tk.track_all(path, tk.starts_from_acq(res.as_dict()), tk.TrackParams(fs=10e6),
                       processes=1)
    navc = gnav.decode(trs)
    chans, notes = po.channels_from(trs, navc)
    assert len(chans) == len(sz.sats), notes
    sols = po.positions(chans, 10e6, 1.0, po.Corrections(), 5.0)
    assert sols
    err = np.linalg.norm(np.mean([s.ecef for s in sols], axis=0) - rx)
    assert err < 5.0 and sols[-1].dop["pdop"] < 4.0
    assert math.isfinite(sols[-1].rms) and sols[-1].rms < 3.0


# --------------------------------------------------------------------------- almanac, hot start

def _superframe_channel(week=2448, sow=494460.0):
    _date, tod, _n4, _nt = gnav.gps_to_glonass(week, sow, 18)
    start = sow - tod % 150                       # superframe start (00 h GLONASS + k·150 s)
    eph = gnav.example_for(9, week, start)
    sym, _lead = gnav.encode_symbols(eph, week, start, 15300)
    n = len(sym)
    ch = gnav.GloChannel(prn=9, bits=n,
                         strings=gnav.find_strings(sym.astype(float), np.arange(n) * 10,
                                                   np.arange(n) * 1e4))
    gnav.assemble(ch)
    return ch


def test_almanac_of_a_superframe():
    assert gnav.channel_from_h(25) == -7 and gnav.channel_from_h(31) == -1
    assert gnav.channel_from_h(6) == 6
    ch = _superframe_channel()
    assert sorted(ch.almanac) == list(range(1, 25))    # frame 5, strings 14/15 not taken
    assert ch.tau_c == pytest.approx(1e-9, abs=1e-9) and ch.tau_gps == pytest.approx(9e-9,
                                                                                    abs=1e-9)
    for slot, a in ch.almanac.items():
        assert a["channel"] == gnav.SLOT_CHANNEL[slot] and a["health"] == 0
        e = gnav.example_for(gnav.SLOT_CHANNEL[slot] + 8, 2448, 494460.0, slot)
        r = gnav.almanac_position(a, e["week"] * 604800 + e["toe"])
        assert np.linalg.norm(r - np.array([e[q] for q in "xyz"])) < 30e3
    # stored and evaluated like the other almanacs
    from gnsslab import almanac as al
    store = al.AlmanacStore()
    a = ch.almanac[9]
    t = a["week"] * 604800 + a["toa"]
    assert store.add(po.GLO_SLOT_ID + 9, a, t)
    assert not store.add(po.GLO_SLOT_ID + 9, a, t)          # not newer
    assert np.allclose(al.position(a, t + 600), gnav.almanac_position(a, t + 600))
    assert po.sat_label(po.GLO_SLOT_ID + 9) == "R slot 9"


def test_search_prediction_by_channel():
    """Two antipodal satellites share a channel: it is skipped only if both are
    below the horizon."""
    from types import SimpleNamespace
    from gnsslab import almanac as al, live, navigation as nav
    ch = _superframe_channel()
    rx = live.LiveReceiver.__new__(live.LiveReceiver)
    rx.par = live.LiveParams(reference="JN58")
    rx.solutions, rx.week, rx.channels, rx.fs = [], 2448, {}, 10e6
    rx.ring = SimpleNamespace(end=0)
    t0 = 2448 * 604800 + 494460.0
    rx.source = SimpleNamespace(time_reliable=True, reference_time=t0 + nav.GPS_EPOCH.timestamp()
                                - po.DEFAULT_LEAP_SECONDS)
    rx.cache = live.EphemerisCache(None)
    rx.almanac = al.AlmanacStore()
    for slot, a in ch.almanac.items():
        rx.almanac.add(po.GLO_SLOT_ID + slot, a, t0)
    keep, below, why = rx._predict("glonass", list(glo.PRNS))
    obs = po.lla_to_ecef(*[po.maidenhead_square("JN58")[k] for k in ("lat", "lon")], 0.0)
    for prn in glo.PRNS:
        els = [po.azimuth_elevation(obs, gnav.satellite_position(
            gnav.example_for(prn, 2448, 494460.0, s), 494460.0))[1]
            for s, k in gnav.SLOT_CHANNEL.items() if k == glo.channel_of(prn)]
        if not els or max(els) > 0:                 # no almanac (unused channel): searched
            assert prn in keep
        if els and max(els) < -10:
            assert prn in below
    assert below and why.startswith("almanac")


def test_time_from_any_string_with_the_computer_clock():
    from types import SimpleNamespace
    from gnsslab import live, navigation as nav
    rx = live.LiveReceiver.__new__(live.LiveReceiver)
    rx.fs, rx.leap_other = 10e6, None
    week, sow = 2448, 494460.0
    _d, tod, _n4, _nt = gnav.gps_to_glonass(week, sow, 18)
    m = int(tod % 30 // 2) + 1
    t_string = sow - tod % 2.0                        # start of the string m
    s0 = SimpleNamespace(m=m, period=0, sample=0.0)
    for clock_error in (-8.0, 0.0, 9.0):              # computer clock a few s off
        unix = week * 604800 + t_string + rx.TRAVEL_S + clock_error \
            + nav.GPS_EPOCH.timestamp() - po.DEFAULT_LEAP_SECONDS
        rx.source = SimpleNamespace(time_reliable=True, reference_time=unix)
        tm = rx._glonass_clock_mark(SimpleNamespace(strings=[s0]))
        assert tm["week"] == week and tm["tow_s"] == pytest.approx(t_string, abs=1e-6)
    rx.source = SimpleNamespace(time_reliable=False, reference_time=0.0)
    assert rx._glonass_clock_mark(SimpleNamespace(strings=[s0])) is None


def test_inter_channel_bias_diagnosis():
    from types import SimpleNamespace
    sols = [SimpleNamespace(residuals={po.sat_id("glonass", k + 8): 0.4 * k + 0.1 * (-1) ** k
                                       for k in (-3, -1, 0, 2, 4)}) for _ in range(5)]
    z = po.glonass_channel_bias(sols)
    assert z["channels"]["+4"] == pytest.approx(1.7)
    assert z["slope_m_per_channel"] == pytest.approx(0.4, abs=0.05)
    assert po.glonass_channel_bias([SimpleNamespace(residuals={5: 1.0})]) is None


# --------------------------------------------------------------------------- band plans

def test_band_plans_cover_their_signals():
    from gnsslab import bands
    for b in bands.BANDS.values():
        lo, hi = b.span_hz
        assert b.fs_hz <= 20e6                        # HackRF limit
        if b.filter_hz:
            assert b.filter_hz <= b.fs_hz
        for s in b.signals:
            if b.name in ("glonass", "g2"):           # FDMA: all channels −7 … +6
                step = 562.5e3 if b.name == "glonass" else 437.5e3
                f_lo, f_hi = s.carrier_hz - 7 * step, s.carrier_hz + 6 * step
                assert lo < f_lo - s.chip_rate_hz and f_hi + s.chip_rate_hz < hi
            else:   # main lobe ±chip rate; 10.23-Mchip/s signals: HackRF's ±10 MHz is the
                    # limit (98 % of the main lobe); wide: ±1.8 MHz after the split
                half = min(s.chip_rate_hz, 1.8e6 if b.name == "wide" else b.fs_hz / 2)
                assert lo <= s.carrier_hz - half and s.carrier_hz + half <= hi, (b.name, s.name)
    assert bands.get("glonass").fc_hz == glo.F_CENTER
    assert bands.for_frequency(1176.45e6).name == "l5"
    assert bands.get("l1").in_antenna_range() and not bands.get("l5").in_antenna_range()
    with pytest.raises(ValueError):
        bands.get("l3")
