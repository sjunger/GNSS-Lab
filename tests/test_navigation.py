"""Tests of stage 3: parity, fields, subframe search, ephemeris, clock."""

import math

import numpy as np
import pytest

from gnsslab import navigation as nv

# Real subframe 5 of PRN 23 from a recording (09.12.2026), preceded by the
# last 2 bits of the previous subframe. Checks the parity table independently
# of our own encoder.
REAL_SF5 = (
    "00100010110000011001000000000001100111100010001101001010000000010101010000100101"
    "00100101011001100011000011110011010100111011111101001111000000000000111101011110"
    "11110010111110101101101101101111111001101110000010001111001010110010111000110010"
    "01101110001100000010100000101100001001001111111110011100100100")


def _bits(text):
    return np.array([int(c) for c in text], dtype=np.uint8)


def _stream(bits, prn=1):
    """Bit stream from hard bits (1 -> positive)."""
    w = np.where(np.asarray(bits) > 0, 1.0, -1.0) * 1000
    n = len(w)
    return nv.BitStream(prn, w, np.arange(n) * 80000.0, np.arange(n) * 20, np.ones(n, bool))


def test_real_subframe_parity():
    x = _bits(REAL_SF5)
    assert len(x) == 302
    d29, d30 = int(x[0]), int(x[1])
    for w in range(10):
        word = x[2 + 30 * w:2 + 30 * (w + 1)]
        ok, d = nv.check_word(word, d29, d30)
        assert ok, f"word {w + 1}"
        d29, d30 = int(word[28]), int(word[29])
    sfs = nv.find_subframes(_stream(x))
    assert len(sfs) == 1 and sfs[0].ok
    assert sfs[0].id == 5 and sfs[0].tow_s == 300624.0
    assert sfs[0].fields["sv_id"] == 21
    # inverted (Costas ambiguity) must give the same result
    sfi = nv.find_subframes(_stream(1 - x))
    assert sfi[0].inverted and sfi[0].tow_s == 300624.0 and sfi[0].ok


def test_word_encoding_and_bit_errors():
    rng = np.random.default_rng(1)
    for _ in range(50):
        d = rng.integers(0, 2, 24)
        d29, d30 = (int(v) for v in rng.integers(0, 2, 2))
        w = nv.encode_word(d, d29, d30)
        ok, dd = nv.check_word(w, d29, d30)
        assert ok and np.array_equal(dd, d)
        # whole word including the previous bits inverted: parity ok, same data
        ok, dd = nv.check_word(1 - w, 1 - d29, 1 - d30)
        assert ok and np.array_equal(dd, d)
        # every single bit error is detected
        for i in range(30):
            f = w.copy()
            f[i] ^= 1
            assert not nv.check_word(f, d29, d30)[0]
    # t bits: D29 = D30 = 0
    w = nv.encode_word(rng.integers(0, 2, 24), 1, 1, solve_t=True)
    assert w[28] == 0 and w[29] == 0


def test_fields_round_trip():
    eph = nv.example_ephemeris(12, 302400.0, 2448)
    for sf_id, tab in nv.FIELDS_SF.items():
        bits = nv.encode_subframe(sf_id, 1234, eph)
        sf = nv.find_subframes(_stream(bits))[0]
        assert sf.ok and sf.id == sf_id and sf.tow_count == 1234
        for name, (sections, signed, scale, semicircle, _) in tab.items():
            tolerance = scale * (math.pi if semicircle else 1) * 0.51
            assert sf.fields[name] == pytest.approx(eph[name], abs=tolerance), name
    iono = dict(nv.EXAMPLE_IONO_UTC, sv_id=nv.SV_ID_IONO, data_id=1)
    sf = nv.find_subframes(_stream(nv.encode_subframe(4, 7, iono)))[0]
    for name in nv.FIELDS_IONO_UTC:
        assert sf.fields[name] == pytest.approx(iono[name], rel=1e-6, abs=1e-12), name


def test_value_too_large():
    with pytest.raises(ValueError):
        nv.encode_subframe(1, 1, dict(nv.example_ephemeris(1, 0.0, 2448), af0=1.0))


class _Track:
    """Minimal stand-in for a tracking result."""

    def __init__(self, prn, bits, bit_boundary=7, fs=4e6):
        from gnsslab.tracking import MODE_PLL
        n = len(bits) * 20 + bit_boundary
        ip = np.full(n, 0.0)
        ip[bit_boundary:] = np.repeat(np.where(bits > 0, 1.0, -1.0), 20)
        self.prn, self.fs, self.bit_boundary = prn, fs, bit_boundary
        self.data = {"ip": ip, "mode": np.full(n, MODE_PLL),
                     "sample": np.arange(n) * 4000.0 + 123.25}


def test_message_ephemeris_and_bit_errors():
    week = 2448
    tow0 = 300615.0                          # 3 s before a subframe start (bit 150)
    bits = nv.encode_message(9, tow0, 50 * 40, week)
    # disturbances: polarity inverted, bit errors in the preamble of the second
    # subframe and in word 5 of the sixth subframe
    rx = 1 - bits
    rx[450 + 3] ^= 1
    rx[1650 + 4 * 30 + 7] ^= 1
    k = nv.decode_channel(_Track(9, rx), reference=1.8e9)
    assert [sf.id for sf in k.subframes] == [4, 5, 1, 2, 3, 4]
    assert [sf.tow_s for sf in k.subframes] == [300618.0 + 6 * i for i in range(6)]
    assert all(sf.inverted for sf in k.subframes)
    assert k.subframes[1].parity[0] is False        # corrupted preamble, found via the grid
    assert k.parity_errors == 2
    assert k.week == week
    truth = nv.example_ephemeris(9, k.ephemeris["toe"], week)
    for name in ("sqrt_a", "e", "i0", "omega0", "omega", "m0", "af0", "toe", "iode"):
        assert k.ephemeris[name] == pytest.approx(truth[name], rel=1e-7, abs=1e-9), name
    assert k.iono_utc["dt_ls"] == 18
    tm = k.time_mark()
    assert tm["bit"] == 150 and tm["tow_s"] == 300618.0
    assert tm["sample"] == pytest.approx(123.25 + (7 + 20 * 150) * 4000.0)


def test_no_false_subframes_in_random_bits():
    rng = np.random.default_rng(4)
    k = nv.decode_channel(_Track(3, rng.integers(0, 2, 3000)))
    assert k.subframes == [] and "no preamble" in k.note


def test_week_rollover():
    ref = nv.GPS_EPOCH.timestamp() + 2448.3 * nv.WEEK_S
    assert nv.full_week(2448 % 1024, ref) == 2448
    assert nv.full_week(1023, ref) == 2047         # just before the 2019 rollover
    assert nv.full_week(0, ref) == 2048
    assert nv.gps_time_text(2448, 300624.0) == "2026-12-09 11:30:24 GPS"


def test_clock_correction():
    eph = nv.example_ephemeris(5, 302400.0, 2448)
    t = 302400.0 + 1000.0
    e = nv.eccentric_anomaly(eph, t)
    n = math.sqrt(nv.MU / eph["sqrt_a"] ** 6) + eph["delta_n"]
    m = eph["m0"] + n * 1000.0
    assert e - eph["e"] * math.sin(e) == pytest.approx(m, abs=1e-12)
    rel = nv.F_REL * eph["e"] * eph["sqrt_a"] * math.sin(e)
    assert abs(rel) < 50e-9
    truth = eph["af0"] + eph["af1"] * 1000 + eph["af2"] * 1e6 + rel - eph["tgd"]
    assert nv.clock_correction(eph, t) == pytest.approx(truth, abs=1e-15)
    # week change: t shortly after the start of the week, t_oc at the end of the week
    eph2 = dict(eph, toc=604000.0)
    assert nv._time_diff(100.0, 604000.0) == pytest.approx(900.0)
    assert abs(nv.clock_correction(eph2, 100.0) - eph["af0"]) < 1e-6


@pytest.fixture(scope="module")
def e2e_file(tmp_path_factory):
    """Synthetic recording with a real navigation message (subframe 1 from 4 s)."""
    from gnsslab.signalgen import SatSignal, Scenario, generate_file
    path = str(tmp_path_factory.mktemp("nav") / "nav.bin")
    sz = Scenario(fs=2e6, ppm=0.8, seed=5, sats=[
        SatSignal(prn=7, doppler=1500, doppler_rate=-0.4, code_phase=321.3, cn0=40,
                  bit_offset_ms=7, nav_tow_s=300626.0),
        SatSignal(prn=19, doppler=-2200, code_phase=55.0, cn0=36,
                  bit_offset_ms=13, nav_tow_s=300626.0)])
    generate_file(path, sz, 22.6)
    return path, sz


def test_end_to_end(e2e_file):
    from gnsslab.signalgen import Generator
    from gnsslab.tracking import ChannelStart, TrackParams, track_channel
    path, sz = e2e_file
    gen = Generator(sz, 10)
    for i, s in enumerate(sz.sats):
        st = ChannelStart(prn=s.prn, doppler=sz.measured_doppler(s),
                          code_start_sample=s.code_phase * sz.fs / 1.023e6)
        tr = track_channel(path, st, TrackParams(fs=sz.fs))
        k = nv.decode_channel(tr)
        assert k.parity_errors == 0
        assert [sf.id for sf in k.subframes if sf.ok][:3] == [1, 2, 3]
        assert k.ephemeris is not None and k.week == 2448
        truth = nv.example_ephemeris(s.prn, k.ephemeris["toe"], 2448)
        assert k.ephemeris["sqrt_a"] == pytest.approx(truth["sqrt_a"], abs=1e-5)
        # time mark: at the sample of the mark the generator starts exactly the bit
        # that was transmitted at transmit time tow_s.
        tm = k.time_mark()
        j = round((tm["tow_s"] - s.nav_tow_s) / 0.02)
        chips = gen.expected_chips(i, tm["sample"])
        assert chips == pytest.approx((20 * j - s.bit_offset_ms) * 1023, abs=0.05)


# --------------------------------------------------------------------------- satellite types
CONFIG = {sv: 8 | (1, 2, 3, 4)[sv % 4] for sv in range(1, 32)} | {32: 0}        # A-S on; 0: no information


def test_satellite_types_from_page_25():
    """4 bits per satellite over six words; the page comes once in 25 frames."""
    values = dict({f"conf{k}": v for k, v in CONFIG.items()}, sv_id=63, data_id=1)
    sf = nv.find_subframes(_stream(nv.encode_subframe(4, 7, values)))[0]
    assert {k: v for k, v in sf.fields.items() if k.startswith("conf")} == \
        {k: v for k, v in values.items() if k.startswith("conf")}
    # bits 69–84, 91–114 … 181–204 and 211–226 of the subframe
    got = [(w - 1) * 30 + b for (w, b, _), in (f[0] for f in nv.FIELDS_CONFIG.values())]
    assert got == [*range(69, 85, 4), *(s + k for s in (91, 121, 151, 181) for k in range(0, 24, 4)),
                   *range(211, 227, 4)]
    bits = nv.encode_message(9, 300000.0 + 24 * 30, 1800, 2448, config=CONFIG)     # page 25
    k = nv.decode_channel(_Track(9, bits), reference=1.8e9)
    assert len(k.gps_blocks) == 31 and 32 not in k.gps_blocks
    assert [k.gps_blocks[p] for p in (1, 2, 3, 4)] == ["IIR-M", "IIF", "III", "IIR"]
    assert k.as_dict()["gps_blocks"] == k.gps_blocks and k.ephemeris is not None
    bits = nv.encode_message(9, 300000.0, 1800, 2448, config=CONFIG)
    assert nv.decode_channel(_Track(9, bits), reference=1.8e9).gps_blocks == {}


def test_satellite_types_live_and_kept(tmp_path):
    """Live: one message, and the cache keeps them for the sky forecast."""
    from gnsslab import live, signalgen as sg
    path, cache = str(tmp_path / "g.bin"), str(tmp_path / "cache.json")
    sat = sg.SatSignal(prn=9, doppler=900, code_phase=200.0, cn0=48, nav_tow_s=300000.0 + 731)
    sg.generate_file(path, sg.Scenario(fs=4e6, seed=2, sats=[sat], gps_config=CONFIG), 21.0)
    msgs = []
    live.LiveReceiver(live.FileSource(path, 4e6, speed=0),
                      live.LiveParams(fs=4e6, systems=("gps",), wait_for_search=True, guard=False,
                                      spaceweather=False, cache=cache), message=msgs.append).run()
    text = "\n".join(msgs)
    assert text.count("satellite types received: 24 GPS satellites send L2C, 16 send L5") == 1, text
    kept = live.EphemerisCache(cache)
    assert kept.gps_blocks[2] == "IIF" and not kept.remember_gps_blocks(dict(kept.gps_blocks))
