"""Stage 6B, step 1: Galileo E1 codes, signal generator and acquisition."""

import numpy as np
import pytest

from gnsslab import galileo as gal
from gnsslab.acquisition import AcqParams, acquire
from gnsslab.signalgen import SatSignal, Scenario, generate


def test_code_table():
    for prn in (1, 11, 36, 50):
        for comp in "BC":
            c = gal.e1_code(prn, comp)
            assert c.shape == (gal.CODE_LEN,) and set(np.unique(c)) == {-1.0, 1.0}
            assert c.sum() == 0                        # memory codes are balanced
    # first chips as printed in the ICD (Annex C)
    assert gal.hex_start(1, "B") == "F5D710"
    assert gal.hex_start(1, "C") == "B39340"
    with pytest.raises(ValueError):
        gal.e1_code(51)


def test_codes_are_nearly_orthogonal():
    codes = np.stack([gal.e1_code(p, c) for p in range(1, 9) for c in "BC"])
    f = np.fft.fft(codes, axis=1)
    worst = max(np.abs(np.fft.ifft(f[i] * f[j].conj())).max()
                for i in range(len(codes)) for j in range(i + 1, len(codes)))
    assert worst / gal.CODE_LEN < 0.07
    auto = np.abs(np.fft.ifft(f[0] * f[0].conj()))
    assert auto[0] == pytest.approx(gal.CODE_LEN) and np.sort(auto)[-2] < 0.07 * gal.CODE_LEN


def test_boc_subcarrier_and_secondary_code():
    assert list(gal.subcarrier(np.array([0.0, 0.25, 0.5, 0.75, 1.0, 1.6]))) == \
        [1, 1, -1, -1, 1, -1]
    assert gal.SECONDARY_E1C.size == 25
    r = gal.sampled_code(3, 4.092e6, 8, code_phase=0.0)      # 4 samples per chip
    c = gal.e1_code(3)[:2]
    assert list(r) == [c[0], c[0], -c[0], -c[0], c[1], c[1], -c[1], -c[1]]


@pytest.fixture(scope="module")
def mixed():
    sats = [SatSignal(prn=11, system="galileo", doppler=1830.0, code_phase=1234.5, cn0=40.0),
            SatSignal(prn=24, system="galileo", doppler=-2710.0, code_phase=3900.2, cn0=36.0),
            SatSignal(prn=5, doppler=900.0, code_phase=300.0, cn0=42.0)]
    sz = Scenario(fs=4e6, ppm=0.4, seed=3, sats=sats)
    iq = generate(sz, int(0.12 * sz.fs))
    return sz, iq - iq.mean()


def test_galileo_acquisition(mixed):
    sz, iq = mixed
    res = acquire(iq, gal.acq_params(sz.fs, ms=40))
    assert [k.prn for k in res.found()] == [11, 24]
    for s in sz.sats[:2]:
        k = res.channel(s.prn)
        assert k.doppler == pytest.approx(sz.measured_doppler(s), abs=30)
        assert k.code_phase_chips == pytest.approx(s.code_phase, abs=0.1)
        assert s.cn0 - 6 < k.cn0_dbhz < s.cn0 + 1
    # the GPS search still finds only the GPS satellite
    assert [k.prn for k in acquire(iq, AcqParams(fs=sz.fs, ms=20)).found()] == [5]


def test_known_offset_from_gps(mixed):
    """With few Galileo satellites the median offset is coarse; the offset of the
    GPS search (same oscillator) replaces it and gives the true sat Dopplers."""
    sz, iq = mixed
    own = acquire(iq, gal.acq_params(sz.fs, ms=40))
    assert not own.offset_reliable                     # only 2 satellites
    res = acquire(iq, gal.acq_params(sz.fs, ms=40), offset_hz=sz.offset_hz(),
                  offset_source="the GPS search")
    assert res.offset_reliable and res.offset_hz == sz.offset_hz()
    assert "taken over from the GPS search" in res.notes[0]
    assert [k.prn for k in res.found()] == [11, 24]
    for s in sz.sats[:2]:
        assert res.channel(s.prn).sat_doppler == pytest.approx(s.doppler, abs=40)


def test_offset_start_value_checked(mixed):
    """A stored offset (clock drift of an earlier fix) is only a start value: it
    is used if it fits the detections, otherwise the search's own estimate wins."""
    sz, iq = mixed
    par = gal.acq_params(sz.fs, ms=40)
    ok = acquire(iq, par, offset_hz=sz.offset_hz() + 150, offset_source="stored drift",
                 offset_prior=True)
    assert ok.offset_hz == sz.offset_hz() + 150 and ok.offset_reliable
    assert ok.notes[0] == "Frequency offset taken over from stored drift."
    assert [k.prn for k in ok.found()] == [11, 24]
    bad = acquire(iq, par, offset_hz=sz.offset_hz() + 15000, offset_source="stored drift",
                  offset_prior=True)                 # e.g. another HackRF
    assert "does not fit the detections (0 of 2)" in bad.notes[0]
    assert bad.offset_hz != sz.offset_hz() + 15000 and not bad.offset_reliable
    assert [k.prn for k in bad.found()] == [11, 24]
    from gnsslab.live import search_job
    r = search_job(iq, 0, sz.fs, list(gal.PRNS), (40,), 4, "galileo",
                   sz.offset_hz() + 15000, "stored", True)
    assert r["prior_rejected"] and not r["offset_given"]


def test_search_near_the_expected_doppler(mixed):
    """With Dopplers from the orbits only ±500 Hz are searched: the same satellites as
    the full search; one 3 kHz beside its expected Doppler is not found, one without
    an expected Doppler is still searched everywhere."""
    from gnsslab.live import search_job
    sz, iq = mixed
    args = (iq, 0, sz.fs, [5, 11, 24], (40,), 4, "galileo", sz.offset_hz(), "orbits", False)
    wide = {f["prn"]: f for f in search_job(*args)["found"]}
    assert sorted(wide) == [11, 24]
    near = {p: f["doppler"] + 200.0 for p, f in wide.items()}
    res = search_job(*args, {**near, 5: 0.0}, True)
    assert sorted(f["prn"] for f in res["found"]) == [11, 24]
    assert [k["prn"] for k in res["channels"]] == [5, 11, 24]
    for f in res["found"]:
        assert f["doppler"] == pytest.approx(wide[f["prn"]]["doppler"], abs=40)
        assert f["code_start"] == pytest.approx(wide[f["prn"]]["code_start"], abs=0.5)
    beside = search_job(*args, {11: near[11] + 3000.0}, True)
    assert [f["prn"] for f in beside["found"]] == [24]


def test_live_search_takes_over_gps_offset(mixed):
    """Live mode: the GPS search remembers its reliable offset, the next Galileo
    search uses it (search_job in its own process gets it as an argument)."""
    from types import SimpleNamespace
    from gnsslab.live import LiveReceiver, search_job
    sz, iq = mixed
    own = search_job(iq, 0, sz.fs, list(gal.PRNS), (40,), 4, "galileo")
    assert not own["offset_reliable"] and not own["offset_given"]
    res = search_job(iq, 0, sz.fs, list(gal.PRNS), (40,), 4, "galileo", sz.offset_hz(),
                     "the GPS search")
    assert res["offset_given"] and res["offset_hz"] == sz.offset_hz()
    assert sorted(f["prn"] for f in res["found"]) == [11, 24]

    rx = LiveReceiver.__new__(LiveReceiver)        # only the state _adopt touches
    rx.gps_offset_hz, rx.channels, rx.messages, rx.solutions = None, {}, [], []
    rx.ring, rx.fs = SimpleNamespace(begin=0, end=0), sz.fs
    rx.par = SimpleNamespace(max_channels=12, offset_prior=None, predict=False)
    rx.report = rx.messages.append
    rx._adopt({"found": [], "compute_time": 0.1, "system": "gps",
               "offset_hz": 850.0, "offset_reliable": False, "offset_given": False})
    assert rx.gps_offset_hz is None                # too few satellites: not kept
    rx._adopt({"found": [], "compute_time": 0.1, "system": "gps",
               "offset_hz": 858.0, "offset_reliable": True, "offset_given": False})
    assert rx.gps_offset_hz == 858.0
    assert rx._search_offset("galileo") == (858.0, "the GPS search", False)
    assert rx._search_offset("gps") == (None, "", False)
    rx.par.offset_prior = {"offset_hz": -540.0, "offset_source": "stored"}
    assert rx._search_offset("gps") == (-540.0, "stored", True)     # start value
    assert rx._search_offset("galileo") == (858.0, "the GPS search", False)
    rx._adopt({"found": [], "compute_time": 0.1, "system": "galileo",
               "offset_hz": 858.0, "offset_reliable": True, "offset_given": True,
               "offset_source": "the GPS search"})
    assert rx.gps_offset_hz == 858.0
    assert "frequency offset +858 Hz taken over from the GPS search" in rx.messages

    # once there is a position: offset = −drift × f_L1 for both systems
    from gnsslab.constants import C, F_L1
    rx.ring.end = int(20 * sz.fs)
    rx.solutions.append(SimpleNamespace(sample=19 * sz.fs, drift_mps=0.344e-6 * C))
    for system in ("gps", "galileo"):
        off, src, prior = rx._search_offset(system)
        assert not prior
        assert off == pytest.approx(-0.344e-6 * F_L1) and "clock drift" in src
    rx.ring.end = int(40 * sz.fs)                  # solution too old: the crystal is the same …
    assert rx._search_offset("galileo") == (pytest.approx(-0.344e-6 * F_L1),
                                            "the last measurement", False)
    rx.ring.end = int(640 * sz.fs)                 # … for ten minutes, then the GPS search
    assert rx._search_offset("galileo") == (858.0, "the GPS search", False)
    # a GPS search with the drift offset does not overwrite the kept GPS offset
    rx._adopt({"found": [], "compute_time": 0.1, "system": "gps",
               "offset_hz": -542.0, "offset_reliable": True, "offset_given": True,
               "offset_source": "the clock drift of the position fix"})
    assert rx.gps_offset_hz == 858.0


def test_cli_synth_and_acq(tmp_path, capsys):
    from gnsslab.cli import main
    path = str(tmp_path / "mix.bin")
    assert main(["synth", path, "--duration", "0.2", "--count", "3", "--galileo", "3",
                 "--seed", "9", "--random-bits"]) == 0
    assert main(["acq", path, "--system", "galileo"]) == 0
    out = capsys.readouterr().out
    assert "Galileo E1" in out and "Found: 3 satellites: E" in out
    assert "false alarms: none" in out


# --------------------------------------------------------------------------- step 2: tracking

def _galileo_file(tmp_path, cn0, duration=3.0, seed=3):
    from gnsslab.signalgen import generate_file
    rng = np.random.default_rng(1)
    bits = rng.choice([-1.0, 1.0], 2000)
    s = SatSignal(prn=11, system="galileo", doppler=1830.0, doppler_rate=-0.5,
                  code_phase=1234.5, cn0=cn0, nav_bits=bits, carrier_phase=1.0)
    sz = Scenario(fs=4e6, ppm=0.4, seed=seed, sats=[s])
    path = str(tmp_path / f"gal_{cn0:g}.bin")
    generate_file(path, sz, duration)
    return path, sz, s, bits


@pytest.mark.parametrize("cn0, min_agree", [(40.0, 0.999), (30.0, 0.95)])
def test_galileo_tracking(tmp_path, cn0, min_agree):
    from gnsslab.galtracking import symbols
    from gnsslab.signalgen import Generator
    from gnsslab.tracking import MODE_PLL, ChannelStart, TrackParams, track_channel
    path, sz, s, bits = _galileo_file(tmp_path, cn0)
    start = ChannelStart(11, sz.measured_doppler(s) + 20, (s.code_phase + 0.08) * sz.fs / 1.023e6,
                         system="galileo")
    tr = track_channel(path, start, TrackParams(fs=sz.fs))
    assert tr.status == "tracking" and tr.system == "galileo" and tr.name == "E11"
    assert tr.pll_from_s is not None and tr.pll_from_s < 1.0
    d = tr.data
    pll = d["mode"] == MODE_PLL
    g = Generator(sz, 1)
    f_err = (d["f_carrier"] - g.expected_doppler(0, d["sample"]))[pll]
    assert abs(f_err.mean()) < 0.5 and f_err.std() < 4.0
    chips = g.expected_chips(0, d["sample"])
    code_err = (chips - np.round(chips / gal.CODE_LEN) * gal.CODE_LEN)[pll]
    assert np.abs(code_err).max() < 0.05                 # chips (BOC: narrow peak)
    assert np.nanmedian(d["cn0"][pll]) == pytest.approx(cn0, abs=1.5)
    # symbols after the PLL has settled (50 periods = 0.2 s)
    ok = pll.copy()
    ok[:np.argmax(pll) + 50] = False
    period = np.round(chips / gal.CODE_LEN).astype(int)
    truth = bits[period[ok] % len(bits)]
    assert np.mean(symbols(tr)[ok] == truth) >= min_agree


def test_secondary_alignment_finds_offset():
    from gnsslab.galtracking import secondary_alignment
    rng = np.random.default_rng(4)
    k0, true_a = 37, 11
    k = k0 + np.arange(200)
    p = gal.SECONDARY_E1C[(k - true_a) % 25] * np.exp(1j * (0.3 + 2 * np.pi * 3.0 * k * 0.004))
    p = p + 0.7 * (rng.standard_normal(200) + 1j * rng.standard_normal(200))
    score = secondary_alignment(p, k0)
    assert int(np.argmax(score)) == true_a
    assert score[true_a] > 1.5 * np.sort(score)[-2]


def test_galileo_tracking_rejects_noise(tmp_path):
    """No Galileo signal: the channel must give up, not lock onto noise."""
    from gnsslab.signalgen import generate_file
    from gnsslab.tracking import ChannelStart, TrackParams, track_channel
    sz = Scenario(fs=4e6, seed=5, sats=[SatSignal(prn=3, doppler=500, code_phase=100, cn0=45)])
    path = str(tmp_path / "noise.bin")
    generate_file(path, sz, 4.0)
    tr = track_channel(path, ChannelStart(19, 1000.0, 5000.0, system="galileo"),
                       TrackParams(fs=4e6))
    assert tr.status.startswith("lost") and tr.pll_from_s is None


def test_cli_track_galileo(tmp_path, capsys):
    from gnsslab.cli import main
    from gnsslab.tracking import load
    path = str(tmp_path / "mix.bin")
    npz = str(tmp_path / "tracks.npz")
    assert main(["synth", path, "--duration", "2", "--count", "3", "--galileo", "2",
                 "--seed", "9", "--random-bits"]) == 0
    assert main(["track", path, "--system", "galileo", "--processes", "1", "--npz", npz]) == 0
    out = capsys.readouterr().out
    assert "Tracking Galileo E" in out and out.count("tracking\n") >= 2
    tracks, meta = load(npz)
    assert {t.system for t in tracks} == {"galileo"} and "id" in tracks[0].data


# --------------------------------------------------------------------------- step 3: I/NAV

def test_crc24q_reference():
    from gnsslab import inav
    bits = np.unpackbits(np.frombuffer(b"123456789", dtype=np.uint8))
    assert inav.crc24q(bits) == 0xCDE703


def test_viterbi_corrects_noisy_symbols():
    from gnsslab import inav
    rng = np.random.default_rng(1)
    raw_errors = 0
    for _ in range(20):
        bits = np.concatenate([rng.integers(0, 2, 114), np.zeros(6, int)]).astype(np.uint8)
        sym = inav.part_symbols(bits)
        assert sym.size == 250 and np.array_equal(sym[:10], inav.SYNC)
        soft = (1 - 2.0 * sym[10:]) + rng.normal(0, 0.7, 240)
        raw_errors += int(np.sum((soft < 0) != (sym[10:] == 1)))
        dec, q = inav.viterbi(inav.deinterleave(soft), 120)
        assert np.array_equal(dec, bits) and 0.5 < q <= 1.0
    assert raw_errors > 100                      # about 8 % symbol errors, all corrected


def test_interleaver_round_trip():
    from gnsslab import inav
    x = np.arange(240)
    assert np.array_equal(inav.deinterleave(inav.interleave(x)), x)
    assert not np.array_equal(inav.interleave(x), x)


@pytest.mark.parametrize("wt", [0, 1, 2, 3, 4, 5, 6, 10])
def test_word_round_trip(wt):
    from gnsslab import inav
    eph = inav.example_ephemeris(7, 345600.0, 1424)
    vals = inav.word_values(wt, eph, 345002.0, 1424)
    t, f = inav.decode_word(inav.encode_word(wt, vals))
    assert t == wt
    for name, n, scale, _signed in inav.WORDS[wt]:
        if name in vals and not name.startswith(("spare", "res")):
            assert f[name] == pytest.approx(vals[name], abs=scale)


def test_inav_decoding_end_to_end(tmp_path):
    """Synthetic Galileo satellite with I/NAV at 30 dB-Hz: 34 s give all
    words, a complete ephemeris and the exact GST of each page."""
    from gnsslab import inav
    from gnsslab.signalgen import generate_file
    from gnsslab.tracking import ChannelStart, TrackParams, track_channel
    s = SatSignal(prn=11, system="galileo", doppler=1830.0, doppler_rate=-0.5,
                  code_phase=1234.5, cn0=30.0, nav_tow_s=345001.0, nav_week=2448)
    sz = Scenario(fs=4e6, ppm=0.4, seed=3, sats=[s])
    path = str(tmp_path / "inav.bin")
    generate_file(path, sz, 34.0)
    tr = track_channel(path, ChannelStart(11, sz.measured_doppler(s) + 10,
                                          s.code_phase * sz.fs / 1.023e6, system="galileo"),
                       TrackParams(fs=sz.fs))
    ch = inav.decode_channel(tr)
    assert ch.crc_errors == 0 and len(ch.pages) >= 14 and not ch.inverted
    assert {0, 1, 2, 3, 4, 5, 6, 10} <= {p.word_type for p in ch.pages}
    assert ch.week == 2448 - 1024
    tm = ch.time_mark()
    assert tm["tow_s"] == pytest.approx(345001.0 + 0.004 * tm["period"], abs=1e-9)
    ref = inav.example_ephemeris(11, 345600.0, 1424)
    e = ch.ephemeris
    assert e is not None and e["iodnav"] == ref["iodnav"]
    for key in ("sqrt_a", "e", "m0", "omega0", "i0", "af0"):
        assert e[key] == pytest.approx(ref[key], rel=1e-6, abs=1e-9)


# --------------------------------------------------------------------------- step 4: position

def _mixed_measurements(isb_m, t_rx=345700.0, clock_m=12345.0):
    """Exact satellite times for visible GPS and Galileo example satellites."""
    from gnsslab import inav, navigation as nav, position as po
    rx = po.lla_to_ecef(51.2292, 6.7917, 100.0)
    ephs, meas = {}, []
    cands = [(p, nav.example_ephemeris(p, 345600.0, 2448)) for p in range(1, 33)] + \
            [(po.GAL_ID + p, inav.example_ephemeris(p, 345600.0, 1424)) for p in range(1, 37)]
    for sid, eph in cands:
        tsv, _az, el = po.signal_time(eph, rx, t_rx)
        if el < 10:
            continue
        if po.is_galileo(sid):
            tsv -= isb_m / po.C                     # Galileo signals arrive later by the bias
        ephs[sid] = eph
        meas.append((sid, tsv - clock_m / po.C))
    return rx, ephs, meas, t_rx


@pytest.mark.parametrize("isb_m", [0.0, 25.0])
def test_mixed_solution_estimates_bias(isb_m):
    from gnsslab import position as po
    rx, ephs, meas, t_rx = _mixed_measurements(isb_m)
    n_gal = sum(po.is_galileo(p) for p, _ in meas)
    assert n_gal >= 2 and len(meas) - n_gal >= 2 and len(meas) >= 6
    sol = po.solve(meas, ephs, t_rx, po.Corrections())
    assert sol is not None and sol.isb_m == pytest.approx(isb_m, abs=0.05)
    assert np.linalg.norm(sol.ecef - rx) < 0.1 and sol.clock_m == pytest.approx(12345.0, abs=0.1)
    # without estimating it, the bias spoils the fit
    fixed = po.solve(meas, ephs, t_rx, po.Corrections(isb="fixed"))
    assert fixed.isb_m is None
    assert (fixed.rms > 2.0) == (isb_m > 0)


def test_galileo_only_solution():
    from gnsslab import position as po
    rx, ephs, meas, t_rx = _mixed_measurements(0.0)
    gal = [m for m in meas if po.is_galileo(m[0])]
    if len(gal) < 4:
        pytest.skip("fewer than four example Galileo satellites visible")
    sol = po.solve(gal, ephs, t_rx, po.Corrections())
    assert sol.isb_m is None and np.linalg.norm(sol.ecef - rx) < 0.1


def test_sat_labels():
    from gnsslab import position as po
    assert po.sat_label(po.sat_id("galileo", 5)) == "E05"
    assert po.sat_label(po.sat_id("gps", 5)) == "G05"
