"""Stage 7 step 7: BeiDou B1I – codes, D1 message, tracking, wideband split, leap seconds."""

import json
from types import SimpleNamespace

import numpy as np
import pytest

from gnsslab import b1i, d1nav, hackrf, position as po, signalgen as sg, wideband
from gnsslab.b1itracking import nh_boundary


# --------------------------------------------------------------------------- codes

def test_b1i_codes_length_balance_correlation():
    c1, c2 = b1i.b1i_code(1).astype(float), b1i.b1i_code(2).astype(float)
    assert len(c1) == b1i.CODE_LEN == 2046
    assert abs(c1.sum()) <= 2 and abs(c2.sum()) <= 2
    f1, f2 = np.fft.fft(c1), np.fft.fft(c2)
    auto = np.real(np.fft.ifft(f1 * np.conj(f1)))
    cross = np.real(np.fft.ifft(f1 * np.conj(f2)))
    assert auto[0] == pytest.approx(2046)
    assert np.max(np.abs(auto[1:])) < 200 and np.max(np.abs(cross)) < 200
    assert len({b1i.octal_chips(p) for p in b1i.PRNS}) == len(b1i.PRNS)


def test_geo_prns():
    assert all(b1i.is_geo(p) for p in (1, 5, 59, 63))
    assert not any(b1i.is_geo(p) for p in (6, 19, 30, 46))


def test_nh_boundary_from_sign_changes():
    rng = np.random.default_rng(1)
    for b in (0, 7, 19):
        hist = np.zeros(20)
        for _ in range(60):                         # 60 data bits of 20 ms
            bit_change = rng.random() < 0.5
            for j in range(20):
                if j == 0:
                    hist[b] += bit_change
                elif b1i.NH[j] != b1i.NH[j - 1]:
                    hist[(b + j) % 20] += 1
        assert nh_boundary(hist) == b
    assert nh_boundary(np.zeros(20)) is None


# --------------------------------------------------------------------------- D1

def test_bch_corrects_one_error():
    info = [1, 0, 1, 1, 0, 0, 1, 0, 1, 1, 1]
    w = d1nav.bch_encode(info)
    assert len(w) == 15
    for i in range(15):
        bad = list(w)
        bad[i] ^= 1
        out, fixed = d1nav.bch_decode(bad)
        assert list(out) == info and fixed == 1


def test_d1_encode_decode_fields():
    eph = d1nav.example_ephemeris(30, 352800.0, 1092)
    bits = d1nav.encode_bits(eph, 30, 345600, 900)        # SF1, SF2, SF3
    assert bits[:11].tolist() == [1, 1, 1, 0, 0, 0, 1, 0, 0, 1, 0]
    infos = [d1nav.decode_subframe(bits[i * 300:(i + 1) * 300])[0] for i in range(3)]
    f = [d1nav.read_fields(x, t) for x, t in zip(infos, (d1nav.SF1, d1nav.SF2, d1nav.SF3))]
    assert f[0]["fra_id"] == 1 and f[1]["fra_id"] == 2 and f[2]["fra_id"] == 3
    assert f[0]["sow"] == 345600 and f[2]["sow"] == 345612
    assert f[1]["sqrt_a"] == pytest.approx(eph["sqrt_a"], abs=2 ** -19)
    assert f[2]["i0"] == pytest.approx(eph["i0"], abs=1e-8)
    assert f[0]["af0"] == pytest.approx(eph["af0"], abs=2 ** -33)


@pytest.fixture(scope="module")
def b1i_file(tmp_path_factory):
    """25 s of two B1I satellites (D1 from subframe 1), 4 MS/s on 1561.098 MHz."""
    path = str(tmp_path_factory.mktemp("b1i") / "b1i.bin")
    tow = 345704.0 - 4                         # GPS time → BDT second 345686, SF1 at 345690
    sats = [sg.SatSignal(prn=30, system="b1i", doppler=1200, code_phase=300.5, cn0=44,
                         nav_tow_s=tow),
            sg.SatSignal(prn=14, system="b1i", doppler=-2500, code_phase=1500.2, cn0=41,
                         nav_tow_s=tow)]
    sz = sg.Scenario(fs=4e6, fc=b1i.F_CARRIER, ppm=0.5, seed=5, sats=sats)
    sg.generate_file(path, sz, 25.0)
    return path, sz


def test_b1i_acquisition_tracking_d1(b1i_file):
    from gnsslab import tracking as tk
    from gnsslab.acquisition import acquire, load_window
    path, sz = b1i_file
    par = b1i.acq_params(4e6, prns=[30, 14, 7], doppler_max=5000)
    iq, start = load_window(path, "int8", 4e6, par.ms, 100)
    res = acquire(iq, par, start)
    found = {k.prn: k for k in res.found()}
    assert set(found) == {30, 14}
    g = sg.Generator(sz, 100)
    for i, s in enumerate(sz.sats):
        assert found[s.prn].doppler == pytest.approx(sz.measured_doppler(s), abs=60)
        delay = -g.expected_chips(i, start) % 2046          # code delay at the window start
        assert found[s.prn].code_phase_chips == pytest.approx(delay, abs=0.3)
    trs = tk.track_all(path, tk.starts_from_acq(res.as_dict()), tk.TrackParams(fs=4e6),
                       processes=1)
    assert {t.name for t in trs} == {"C30i", "C14i"}
    chans = d1nav.decode(trs)
    for ch in chans:
        assert ch.ephemeris is not None, ch.note
        assert ch.ephemeris["system"] == "b1i" and ch.ephemeris["week"] == 2448
        tm = ch.time_mark()
        assert tm["tow_s"] == pytest.approx(345704.0)         # GPS time of SF2 (BDT + 14 s)
        i = [s.prn for s in sz.sats].index(ch.prn)
        chips = g.expected_chips(i, tm["sample"])
        # the time mark sample is a code start: chips ≡ 0 (mod 2046)
        assert min(chips % 2046, 2046 - chips % 2046) < 0.05


# --------------------------------------------------------------------------- wideband

def test_split_moves_both_bands_to_baseband(tmp_path):
    fs, n = wideband.WIDE_FS, 2_000_000                 # 0.1 s
    t = np.arange(n) / fs
    f_l1 = 1575.42e6 - wideband.WIDE_FC + 100e3      # +100 kHz in the L1 band
    f_b1 = b1i.F_CARRIER - wideband.WIDE_FC - 200e3  # −200 kHz in the B1I band
    rng = np.random.default_rng(0)
    x = 20 * np.exp(2j * np.pi * f_l1 * t) + 20 * np.exp(2j * np.pi * f_b1 * t) \
        + 10 * (rng.standard_normal(n) + 1j * rng.standard_normal(n))
    src = str(tmp_path / "w.bin")
    raw = np.empty(2 * n, dtype=np.int8)
    raw[0::2], raw[1::2] = np.clip(np.round(x.real), -128, 127), np.clip(np.round(x.imag), -128, 127)
    raw.tofile(src)
    res = wideband.split(src)
    from gnsslab.iq import read_iq
    for band, f in (("l1", 100e3), ("b1i", -200e3)):
        y = read_iq(res.outputs[band], "int8", 0, 400_000 - 100)
        assert len(y) > 390_000
        spec = np.abs(np.fft.fft(y[:2 ** 18])) ** 2
        freqs = np.fft.fftfreq(2 ** 18, 1 / (fs / wideband.DECIM))
        assert freqs[np.argmax(spec)] == pytest.approx(f, abs=50)
        assert np.sqrt(np.mean(np.abs(y) ** 2)) == pytest.approx(wideband.TARGET_RMS, rel=0.1)
    meta = json.load(open(res.meta_path))
    assert meta["fs"] == 4e6 and meta["bands"]["b1i"]["fc"] == b1i.F_CARRIER


def test_record_command_wideband_filter():
    par = hackrf.RecordParams(duration=1.0, fs=wideband.WIDE_FS, fc=wideband.WIDE_FC,
                              bandwidth=wideband.WIDE_BW)
    cmd = hackrf.command("x.bin", par, program="hackrf_transfer")
    assert cmd[cmd.index("-b") + 1] == "20000000"
    assert cmd[cmd.index("-f") + 1] == str(int(round(wideband.WIDE_FC)))
    assert "-t" not in cmd                                     # receive only
    with pytest.raises(ValueError):
        hackrf.command("x.bin", hackrf.RecordParams(bandwidth=13e6), program="hackrf_transfer")


# --------------------------------------------------------------------------- leap seconds

def test_leap_seconds_from_any_system():
    gps = SimpleNamespace(system="gps", iono_utc={"dt_ls": 18})
    gal = SimpleNamespace(system="galileo", utc={"dt_ls": 18})
    bds = SimpleNamespace(system="beidou", utc={"dt_ls": 4})
    d1 = SimpleNamespace(system="b1i", utc={"dt_ls": 4})
    assert po.leap_seconds_from([bds, gal, gps]) == (18, "GPS")
    assert po.leap_seconds_from([bds, gal]) == (18, "Galileo")
    assert po.leap_seconds_from([bds]) == (18, "BeiDou")
    assert po.leap_seconds_from([d1]) == (18, "BeiDou D1")
    assert po.leap_seconds_from([SimpleNamespace(system="gps", iono_utc=None)]) == (None, "")


# --------------------------------------------------------------------------- D2 (GEO, beta)

def test_d2_encode_decode_pages():
    from gnsslab import d2nav
    eph = d2nav.example_ephemeris(3, 352800.0, 1092)
    bits = d2nav.encode_bits(eph, 345606, 1500 * 10)     # starts with page 3
    subs = d2nav.find_subframes((1 - 2 * bits).astype(float), np.arange(len(bits)),
                                np.arange(len(bits), dtype=float))
    assert [s.fra_id for s in subs] == [1, 2, 3, 4, 5] * 10
    assert len({s.sow for s in subs[:5]}) == 1           # SOW: start of the frame
    sf1 = [s for s in subs if s.fra_id == 1]
    assert [int(s.fields["pnum"]) for s in sf1] == [3, 4, 5, 6, 7, 8, 9, 10, 1, 2]
    assert all(s.fixed == 0 for s in subs)
    ch = d1nav.D1Channel(prn=3, subframes=subs)
    d2nav.assemble(ch)
    e = ch.ephemeris
    assert e is not None and e["geo"] and e["week"] == 1092 + d1nav.BDT_WEEK_OFFSET
    for k, tol in (("sqrt_a", 2 ** -19), ("e", 2 ** -33), ("i0", 1e-9), ("omega0", 1e-9),
                   ("cuc", 2 ** -31), ("cic", 2 ** -31), ("af1", 2 ** -50), ("af0", 2 ** -33),
                   ("toe", 0), ("tgd1", 1e-10)):
        assert e[k] == pytest.approx(eph[k], abs=tol), k
    assert ch.iono["alpha0"] == pytest.approx(d1nav.EXAMPLE_IONO["alpha0"], abs=2 ** -30)
    assert "beta" in ch.note
    # nine pages are not enough
    part = d1nav.D1Channel(prn=3, subframes=subs[:45])
    d2nav.assemble(part)
    assert part.ephemeris is None and "30 s" in part.note


def test_d2_example_geo_is_geostationary():
    from gnsslab import d2nav
    for prn in (1, 3, 59):
        eph = d1nav.position_ephemeris(d2nav.example_ephemeris(prn, 352800.0, 1092), prn)
        x = [d1nav.satellite_position(eph, 352800.0 + dt) for dt in (0.0, 3600.0, 7200.0)]
        lon = np.degrees(np.arctan2(x[0][1], x[0][0]))
        assert lon == pytest.approx(d2nav.GEO_LON[prn], abs=0.5)
        assert np.linalg.norm(x[0]) == pytest.approx(42164e3, rel=1e-3)
        assert max(np.linalg.norm(a - x[0]) for a in x) < 50e3      # stays within 50 km


def test_d2_boundary():
    from gnsslab.b1itracking import d2_boundary
    assert d2_boundary(np.array([3.0, 4.0])) is None             # too few
    assert d2_boundary(np.array([12.0, 60.0])) == 1
    assert d2_boundary(np.array([40.0, 30.0])) is None           # no clear position


def test_d2_geo_tracking_and_decoding(tmp_path):
    """Synthetic GEO C03: 2-ms bits without NH code, 10 pages of subframe 1 (beta)."""
    from gnsslab import tracking as tk
    from gnsslab.acquisition import acquire, load_window
    from gnsslab.b1itracking import B1IGeoTracker
    path = str(tmp_path / "geo.bin")
    tow = 345700.0 + 14 - 1.3                       # BDT 345698.7, frame start 345699
    sats = [sg.SatSignal(prn=3, system="b1i", doppler=80, code_phase=700.3, cn0=45,
                         nav_tow_s=tow)]
    sz = sg.Scenario(fs=4e6, fc=b1i.F_CARRIER, ppm=0.5, seed=7, sats=sats)
    sg.generate_file(path, sz, 36.0)
    par = b1i.acq_params(4e6, prns=[3], doppler_max=3000)
    iq, start = load_window(path, "int8", 4e6, par.ms, 100)
    res = acquire(iq, par, start)
    assert [k.prn for k in res.found()] == [3]
    starts = tk.starts_from_acq(res.as_dict())
    trs = tk.track_all(path, starts, tk.TrackParams(fs=4e6), processes=1)
    tr = trs[0]
    assert tr.bit_boundary in (0, 1)
    ch = d1nav.decode_track(tr)
    assert ch.ephemeris is not None, ch.note
    assert ch.ephemeris["geo"] and ch.ephemeris["nav"] == "D2 (beta)"
    assert all(s.fixed == 0 for s in ch.subframes)
    tm = ch.time_mark()
    g = sg.Generator(sz, 100)
    chips = g.expected_chips(0, tm["sample"])
    assert min(chips % 2046, 2046 - chips % 2046) < 0.05        # a code start
    # transmit time of that code start (generator: code periods since nav_tow_s) = time mark
    assert tm["tow_s"] - tow == pytest.approx(round(chips / 2046) * 1e-3, abs=1e-6)
    assert isinstance(B1IGeoTracker.SYNC_PERIOD, int) and B1IGeoTracker.SYNC_PERIOD == 2


def test_d2_grid_numbering_follows_the_icd():
    from gnsslab import d2nav
    assert d2nav.igp_position(1) == (10.0, 70.0) and d2nav.igp_position(160) == (55.0, 145.0)
    assert d2nav.igp_position(161) == (7.5, 70.0) and d2nav.igp_position(320) == (52.5, 145.0)
    assert d2nav.ion_page_igps(13) == [157, 158, 159, 160]
    assert d2nav.ion_page_igps(73) == [317, 318, 319, 320]
    assert d2nav.ion_page_igps(14) == [] and len(d2nav.ion_page_igps(61)) == 13
    lats = sorted({la for la, _ in d2nav.IGP_AT})
    assert lats == [7.5 + 2.5 * k for k in range(20)]           # 5° × 2.5° cells


def _d2_corrections(corr, frames=120):
    from gnsslab import d2nav
    eph = d2nav.example_ephemeris(3, 352800.0, 1092)
    bits = d2nav.encode_bits(eph, 345600, 1500 * frames, corr=corr)
    subs = d2nav.find_subframes((1 - 2 * bits).astype(float), np.arange(len(bits)),
                                np.arange(len(bits), dtype=float))
    ch = d1nav.D1Channel(prn=3, subframes=subs)
    d2nav.assemble(ch)
    return ch, d2nav.corrections_from([ch])


def test_d2_differential_corrections_and_integrity():
    corr = {"dt": {6: 1.3, 8: -2.5, 11: 0.4, 14: 2.2, 33: 3.1},
            "rurai": {6: 4, 14: 15}, "udrei": {8: 5, 11: 14}}
    ch, c = _d2_corrections(corr, frames=8)
    assert "corrections for 5 satellites" in ch.note
    t = 345600 + 14 + 8 * 3
    d = c.for_sat(6, t)
    assert d["dt_m"] == pytest.approx(1.3) and d["rura_m"] == 2.25 and d["udre_m"] == 3.0
    assert c.for_sat(8, t)["udre_m"] == 5.0
    assert c.for_sat(33, t)["dt_m"] == pytest.approx(3.1)        # expanded (subframe 4)
    assert c.for_sat(11, t) is None                              # UDREI 14: not monitored
    assert c.for_sat(14, t) is None                              # RURAI 15: > 300 m
    assert c.for_sat(7, t) is None                               # no BDID
    assert c.for_sat(6, t + 120) is None                         # too old
    assert c.for_sat(6, 345600 + 14 - 10) is None                # not yet received


def test_d2_ionosphere_grid():
    from gnsslab import d2nav
    grid = {i: (2.0 + 0.125 * (i % 40), 4) for i in range(1, 321)}
    grid[d2nav.IGP_AT[(32.5, 115.0)]] = (63.875, 15)               # not available
    ch, c = _d2_corrections({"grid": grid})
    assert "320 grid points" in ch.note
    t = 345600 + 14 + 360
    lat, lon, az, el = 30.0, 112.0, 30.0, 70.0
    plat, plon, fpp = d2nav.pierce_point_375(lat, lon, az, el)
    la1, lo1 = 7.5 + np.floor((plat - 7.5) / 2.5) * 2.5, 70 + np.floor((plon - 70) / 5) * 5
    xp, yp = (plon - lo1) / 5, (plat - la1) / 2.5
    pts = [((la1, lo1), (1 - xp) * (1 - yp)), ((la1, lo1 + 5), xp * (1 - yp)),
           ((la1 + 2.5, lo1 + 5), xp * yp), ((la1 + 2.5, lo1), (1 - xp) * yp)]
    ok = [(grid[d2nav.IGP_AT[p]][0], w) for p, w in pts if grid[d2nav.IGP_AT[p]][0] < 63.75]
    want = fpp * sum(v * w for v, w in ok) / sum(w for _, w in ok)
    got = c.iono(lat, lon, az, el, t)
    assert got[0] == pytest.approx(want, rel=1e-9)
    assert c.iono(48.0, 10.0, 0.0, 60.0, t) is None              # outside the grid


def test_d2_corrections_in_the_measurement_model():
    from gnsslab import d2nav
    ch, c = _d2_corrections({"dt": {13: 1.7}, "grid": {i: (3.0, 4) for i in range(1, 321)}},
                            frames=75)                   # grid pages 1–13 and 61–73
    tsv = 345600 + 14 + 225
    eph = d1nav.position_ephemeris(d1nav.example_ephemeris(13, 345600.0, 1092), 13)
    x = po.lla_to_ecef(30.0, 112.0, 50.0)
    lla = (30.0, 112.0, 50.0)
    from gnsslab import navigation as nv
    m0 = po.sat_model(eph, tsv, x, po.Corrections(ionosphere=False), nv.EXAMPLE_IONO_UTC, lla)
    m1 = po.sat_model(eph, tsv, x, po.Corrections(bds_d2=c), nv.EXAMPLE_IONO_UTC, lla)
    _, _, fpp = d2nav.pierce_point_375(*lla[:2], m1.az, m1.el)
    # grid delay on B1I (no frequency scaling) and Δt: corrected = measured + Δt
    assert m1.model - m0.model == pytest.approx(3.0 * fpp - 1.7, abs=1e-6)
    m2 = po.sat_model(eph, tsv, x, po.Corrections(ionosphere=False, bds_d2=c),
                      nv.EXAMPLE_IONO_UTC, lla)
    assert m2.model - m0.model == pytest.approx(-1.7, abs=1e-9)


class _PairSource:
    """L1 band file and B1I band file on one sample axis, as live.WideSource
    delivers them (a wideband recording at 20 MS/s would take far longer to
    generate)."""

    def __new__(cls, l1, b1, fs):
        from gnsslab import iq as iqm, live

        class Pair(live.FileSource):
            def fetch(self, n):
                blocks = super().fetch(n)
                for s, x in blocks:
                    self.sizes[s] = x.size
                return blocks

            def take_band(self, start):
                return iqm.read_iq(b1, "int8", start, self.sizes.pop(start)).astype(np.complex64)

        src = Pair(l1, fs, "int8", speed=0)
        src.sizes = {}
        return src


def test_d2_live_corrections_remove_range_errors(tmp_path):
    """Live, synthetic receiver in Wuhan (beta): two GEOs (C01, C03) send D2 with
    Δt for two MEO satellites whose signals carry a range error of +12 m and
    −8 m. The live receiver tracks the GEOs with 2-ms bits, decodes D2, takes
    the GEO ephemerides after 30 s and applies Δt: the errors vanish from the
    solution. With --no-d2 they remain."""
    import dataclasses
    from gnsslab import live
    # GPS frame after 3 s, BeiDou D1 frame after 17 s: all ephemerides within 40 s
    t0 = 345627.0
    kw = dict(fs=4e6, max_sats=6, seed=3, b1i_sats=3, b1i_geo=True, cn0=(43, 47))
    sz, _ = po.scenario_from_orbits(30.6, 114.3, 50.0, t0, 40.0, **kw)
    meo = sorted(s.prn for s in sz.sats if s.system == "b1i" and not b1i.is_geo(s.prn))
    bias = {meo[0]: 12.0, meo[1]: -8.0}
    sz, _ = po.scenario_from_orbits(30.6, 114.3, 50.0, t0, 40.0, range_bias_m=bias, **kw)
    gps = [s for s in sz.sats if s.system == "gps"]
    bds = [s for s in sz.sats if s.system == "b1i" and (not b1i.is_geo(s.prn) or s.prn in (1, 3))]
    assert set(bias) <= {s.prn for s in bds}
    l1, b1 = str(tmp_path / "l1.bin"), str(tmp_path / "b1i.bin")
    sg.generate_file(l1, dataclasses.replace(sz, sats=gps), 40.0)
    sg.generate_file(b1, dataclasses.replace(sz, sats=bds, fc=b1i.F_CARRIER, seed=4,
                                             d2_corr={"dt": {p: -b for p, b in bias.items()}}),
                     40.0)
    biased = {f"C{p:02d}i" for p in bias}
    for d2 in (True, False):
        msgs = []
        rx = live.LiveReceiver(_PairSource(l1, b1, 4e6),
                               live.LiveParams(fs=4e6, systems=("gps", "b1i"),
                                               wait_for_search=True, guard=False,
                                               spaceweather=False, d2=d2),
                               message=msgs.append)
        rx.run()
        text = "\n".join(msgs)
        assert "C01i: ephemeris received (AODE 1, D2 decoder beta" in text, text
        assert "applied" in text if d2 else "not applied (switched off)" in text
        assert rx.d2.counts()[0] == 2
        sol = rx.solutions[-1]
        used = {po.sat_label(k): v for k, v in sol.residuals.items()}
        assert len(used) >= 8 and {"C01i", "C03i"} <= set(used), used
        if d2:      # Δt removes the range errors: every satellite fits
            assert biased <= set(used) and max(map(abs, used.values())) < 2.0, used
        else:       # without Δt: a biased satellite is thrown out or the fit suffers
            assert not biased <= set(used) or max(map(abs, used.values())) > 5.0, used


def test_d2_state_and_live_tab(tmp_path):
    """D2 for the display: Δt/UDRE/RURA per satellite (usable or not), valid grid
    points; the live tab shows them in its tab 'BeiDou D2 (beta)'."""
    import os
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    corr = {"dt": {6: 1.3, 8: -2.5, 11: 0.4}, "udrei": {11: 14},
            "grid": {i: (1.0 + 0.125 * (i % 8), 4) for i in range(1, 161)}}
    _, c = _d2_corrections(corr, frames=13)              # grid pages 1–13: IGP 1–160
    z = c.state()
    by = {s["prn"]: s for s in z["sats"]}
    assert by[6]["dt_m"] == pytest.approx(1.3) and by[6]["usable"]
    assert by[11]["udrei"] == 14 and not by[11]["usable"]       # not monitored
    assert len(z["grid"]) == 160 and z["geos"] == [3]
    lat, lon, d, g = z["grid"][0]
    assert (lat, lon) == d2nav_igp(1) and d == pytest.approx(1.125) and g == 4
    from PySide6 import QtCore, QtWidgets
    from gnsslab.gui import MainWindow
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    settings = QtCore.QSettings(str(tmp_path / "test.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(settings)
    lt = w.live_tab
    lt._show_d2(dict(z, applied=True))
    text = lt.d2_label.text()
    assert "C06i" in text and "+1.3 m" in text and "applied" in text
    assert any(lt.views.tabText(i) == "BeiDou D2 (beta)" for i in range(lt.views.count()))
    assert len(lt.p_d2.listDataItems()) == 1
    w.close()


def d2nav_igp(igp):
    from gnsslab import d2nav
    return d2nav.igp_position(igp)


# --------------------------------------------------------------------------- health words
HEA = {1: 0, 11: 1 << 6, 12: 3 << 6, 19: 1 << 1, 20: 1 << 8, 21: 511, 30: 1 << 5, 31: 1 << 6, 43: 511}


def _subframes(bits, module=d1nav):
    n = np.arange(len(bits))
    return module.find_subframes((1 - 2 * bits).astype(float), n, n.astype(float))


def test_health_word_text():
    """B3I ICD, table 5-16: bit 9 (MSB) clock, 8 B1I, 7 B2I, 6 B3I, 2 message."""
    t = d1nav.hea_text
    assert t(0) == "normal" and t(0b100000000) == "clock unavailable"
    assert t(0b111111111) == "failed or switched off"
    assert t(0b001000000) == "B2I abnormal"
    assert t(0b011100010) == "B1I and B2I and B3I abnormal, message invalid"
    assert t(0b001011000) == "B2I abnormal"              # C11 and most others on 1 January 2027
    assert "reserved" in t(0b100000001) and "reserved" in t(0b000000100)
    assert [d1nav.hea_unusable(v) for v in (0, 1 << 6, 1 << 1, 1 << 8, 511)] == \
        [False, False, True, True, True]
    assert d1nav.hea_summary({11: 64, 1: 0, 12: 64}) == \
        "normal: C01; B2I abnormal: C11 C12"


def test_health_words_d1():
    """Pages 7, 8 and 24 of subframe 5; a corrected subframe is not trusted."""
    eph = d1nav.example_ephemeris(30, 352800.0, 1092)
    bits = d1nav.encode_bits(eph, 30, 345600, 24 * 1500 + 300, hea=HEA)      # 24 pages
    subs = _subframes(bits)
    ch = d1nav.D1Channel(prn=30, subframes=subs)
    d1nav._assemble(ch)
    assert sorted(ch.hea) == list(range(1, 44))
    assert {k: v for k, v in ch.hea.items() if v} == {k: v for k, v in HEA.items() if v}
    at = {(s.fra_id, s.fields.get("pnum")): s for s in subs}
    assert at[5, 7].sow % 720 == 204 and at[5, 8].sow % 720 == 234
    # one wrong bit in page 7: corrected by the code, but C01 to C19 are left out
    bad = bits.copy()
    bad[at[5, 7].bit + 100] ^= 1
    assert sorted(d1nav.health_words(_subframes(bad))) == list(range(20, 44))
    # page 24 is a reserved page unless the almanac pages announce it
    assert sorted(d1nav.health_words([at[5, 7], at[5, 24]])) == list(range(1, 20))


def test_health_words_d2():
    from gnsslab import d2nav
    eph = d2nav.example_ephemeris(3, 352800.0, 1092)
    bits = d2nav.encode_bits(eph, 345600 + 34 * 3, 1500 * 3, corr={"hea": HEA})   # pages 35–37
    ch = d1nav.D1Channel(prn=3, subframes=_subframes(bits, d2nav))
    d2nav.assemble(ch)
    assert sorted(ch.hea) == list(range(1, 31)) and ch.hea[11] == 64 and ch.hea[21] == 511


def test_health_words_live(tmp_path):
    """Page 8 (C20 to C30) from the signal: in the log and in the status file. Received on B2I:
    D1 is the same there, and B1I runs live only with the wide band."""
    import json
    from gnsslab import b2i, live
    path = str(tmp_path / "hea.bin")
    sat = sg.SatSignal(prn=11, system="b2i", doppler=1200, code_phase=300.5, cn0=46,
                       nav_tow_s=345600.0 + 226 + d1nav.BDT_GPS_S)
    sg.generate_file(path, sg.Scenario(fs=4e6, fc=b2i.F_B2I, seed=5, sats=[sat], d1_hea=HEA), 24.0)
    msgs, out = [], str(tmp_path / "status.json")
    rx = live.LiveReceiver(live.FileSource(path, 4e6, speed=0),
                           live.LiveParams(fs=4e6, systems=("b2i",), wait_for_search=True, guard=False,
                                           spaceweather=False, cache=None, satstatus_file=out,
                                           satstatus_every_s=2.0), message=msgs.append)
    rx.run()
    text = "\n".join(msgs)
    assert text.count("BeiDou health from the almanac (C11 B2I)") == 1, text
    assert "clock unavailable: C20" in text and "B3I abnormal: C30" in text
    d = json.load(open(out))["beidou_almanac_health"]
    assert len(d) == 11 and d["C21"] == {"word": 511, "text": "failed or switched off"}
    assert "failed or switched off: C21" in open(out[:-5] + ".txt").read()
