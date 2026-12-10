"""Stage 6D: SBAS (EGNOS) messages and corrections."""

import numpy as np

from gnsslab import position as po, sbas
from gnsslab.inav import crc24q


def bits_of(v, n):
    return [(v >> (n - 1 - i)) & 1 for i in range(n)]


def message(mt, data, preamble=0x53):
    head = bits_of(preamble, 8) + bits_of(mt, 6) + list(data)
    assert len(head) == 226
    return np.array(head + bits_of(crc24q(head), 24), dtype=np.uint8)


def mask_msg(prns, iodp=1):
    d = [0] * 212
    for p in prns:
        d[p - 1] = 1
    d[210:212] = bits_of(iodp, 2)
    return message(1, d)


def fast_msg(prcs, iodp=1, mt=2):
    d = bits_of(0, 2) + bits_of(iodp, 2)
    for v in prcs + [0] * (13 - len(prcs)):
        d += bits_of(int(round(v / 0.125)) & 0xFFF, 12)
    d += bits_of(5, 4) * len(prcs) + bits_of(15, 4) * (13 - len(prcs))
    return message(mt, d + [0] * (212 - len(d)), 0x9A)


def long_msg(mask_no, iode, dx, dy, dz, daf0, iodp=1):
    h = [0] + bits_of(mask_no, 6) + bits_of(iode, 8)
    for v in (dx, dy, dz):
        h += bits_of(int(round(v / 0.125)) & 0x1FF, 9)
    h += bits_of(int(round(daf0 / 2 ** -31)) & 0x3FF, 10)
    h += [0] * 51 + bits_of(iodp, 2) + [0]
    assert len(h) == 106
    return message(25, h + [0] + [0] * 105, 0xC6)


def test_stream_through_encoder_and_viterbi():
    """Three messages, convolutionally encoded, with noise and inverted
    polarity: the decoder finds them with a valid CRC."""
    rng = np.random.default_rng(1)
    msgs = [mask_msg([2, 5, 7]), fast_msg([1.5, -2.25, 0.5]), long_msg(1, 59, 1.0, -0.5, 0.25, 1e-9)]
    lead = rng.integers(0, 2, 37).astype(np.uint8)
    bits = np.concatenate([lead] + msgs + [rng.integers(0, 2, 40).astype(np.uint8)])
    sym = 1.0 - 2.0 * sbas.conv_encode(bits)
    soft = -(sym + rng.normal(0, 0.6, len(sym)))           # inverted, about 4 dB Es/N0
    dec, q = sbas.viterbi_stream(soft)
    found = sbas.find_messages(dec)
    assert [i for i, _ in found] == [37, 287, 537] and all(inv for _, inv in found)
    assert q > 0.5


def test_corrections_mask_fast_long_term():
    c = sbas.Corrections()
    for t, m in enumerate([mask_msg([2, 5, 7]), fast_msg([1.5, -2.25, 0.5]),
                           long_msg(1, 59, 1.0, -0.5, 0.25, 1e-9)]):
        c.add(sbas.Message(prn=136, symbol=0, sample=0.0, bits=m, mt=sbas._value(m[8:14]),
                           crc_ok=True), 100.0 + t)
    k = c.for_sat(2, 105.0, 59)
    assert k["prc"] == 1.5 and k["long_term"]
    assert np.allclose(k["dpos"], (1.0, -0.5, 0.25))
    assert abs(k["dclock"] - 1e-9) < 2 ** -31
    assert c.for_sat(5, 105.0, None)["prc"] == -2.25
    assert not c.for_sat(2, 105.0, 60)["long_term"]          # other IODE: fast only
    assert c.for_sat(2, 130.0, 59) is None                     # fast correction too old
    assert c.for_sat(9, 105.0, None) is None                   # not in the mask
    # type 0 from another SBAS satellite (other provider in test mode) does not
    # switch off these corrections (real recording: S148 sends only type 0)
    z = np.zeros(212, dtype=np.uint8)
    c.add(sbas.Message(148, 0, 0.0, message(0, z), mt=0, crc_ok=True), 104.0)
    assert c.for_sat(2, 105.0, 59)["source"] == 136
    # type 0 from the same satellite: not used for a minute (unless asked for)
    c.add(sbas.Message(136, 0, 0.0, message(0, z), mt=0, crc_ok=True), 104.0)
    assert c.for_sat(2, 105.0, 59) is None
    c.use_test = True
    assert c.for_sat(2, 105.0, 59) is not None


def test_fast_correction_in_the_model():
    """PRC is added to the measured pseudorange, i.e. subtracted from the model."""
    from gnsslab import navigation as nv
    eph = nv.example_ephemeris(5, 345600.0, 2448)
    x = po.lla_to_ecef(51.0, 7.0, 100.0)

    class Fixed:
        def for_sat(self, prn, t, iode):
            return {"prc": 2.0, "dpos": (0.0, 0.0, 0.0), "dclock": 0.0}
    base = po.Corrections(ionosphere=False)
    a = po.sat_model(eph, 345600.07, x, base, {}, (51.0, 7.0, 100.0))
    b = po.sat_model(dict(eph, prn=eph.get("prn", 1)), 345600.07, x,
                     po.Corrections(ionosphere=False, sbas=Fixed()), {}, (51.0, 7.0, 100.0))
    assert abs((a.model - b.model) - 2.0) < 1e-6


def test_sbas_tracker_symbol_boundary():
    tr = sbas.SbasTracker.__new__(sbas.SbasTracker)
    assert tr._boundary(np.array([5.0, 200.0])) == 1
    assert tr._boundary(np.array([90.0, 110.0])) is None     # noise: no clear position
    assert tr._boundary(np.array([2143.0, 1588.0])) == 0     # weak signal (S148, 30 dB-Hz)
    assert tr._boundary(np.array([1650.0, 1600.0])) is None


class _FakeTracker:
    """Stands in for an SbasTracker: prompt values of a symbol stream (2 code
    periods per symbol), of which only the newest `window` periods are kept."""

    def __init__(self, symbols, fs=4e6):
        self.all_ip = np.repeat(symbols, 2).astype(np.float64)
        self.fs = fs
        self.bit_boundary = 0
        self.k = 0
        self.k0 = 0
        self.active = True
        self.status = "tracking"
        self.data = {}

    def advance_to(self, k, window=36000):
        self.k = k
        self.k0 = max(0, k - window)
        sl = slice(self.k0, k)
        n = k - self.k0
        self.data = {"ip": self.all_ip[sl], "mode": np.ones(n), "cn0": np.full(n, 35.0),
                     "sample": np.arange(self.k0, k) * self.fs / 1000}

    def advance(self, end):
        pass

    def track(self, copy=False):
        import types
        return types.SimpleNamespace(data=self.data, bit_boundary=(0 - self.k0) % 2,
                                     k0=self.k0, prn=136)


def test_live_decoding_with_a_moving_window():
    """Messages are found in a window of the newest symbols; the symbol
    pairing stays right when the window start moves by an odd number of
    symbols (live replay: only the first message was decoded before)."""
    rng = np.random.default_rng(3)
    msgs = [mask_msg([2, 5, 7]), fast_msg([1.5, -2.25, 0.5])] * 4
    bits = np.concatenate([rng.integers(0, 2, 11).astype(np.uint8)] + msgs)
    sym = 1.0 - 2.0 * sbas.conv_encode(bits) + rng.normal(0, 0.3, 2 * len(bits))
    fake = _FakeTracker(sym)
    lv = sbas.LiveSbas(4e6, None)
    ch = sbas._LiveChannel(fake)
    lv.channels[136] = ch
    total = len(fake.all_ip)
    for k in range(2200, total + 1, 1001):          # odd steps in symbols as well
        fake.advance_to(k, window=6000)
        lv._decode(136, ch)
    fake.advance_to(total, window=6000)
    lv._decode(136, ch)
    assert ch.messages == len(msgs)
    lv.feed(lambda s: 1000.0 + s / 4e6)
    assert lv.corr.for_sat(2, 1000.0 + total / 4000, None)["prc"] == 1.5


def test_protection_levels_against_dop():
    """With the same σ for every satellite the protection levels are the
    DOP values scaled by σ: HPL = 6.18·σ·d_major ≥ 6.18·σ·HDOP/√2, VPL = 5.33·σ·VDOP."""
    geo = [(0, 80), (90, 30), (180, 40), (270, 35), (45, 20), (200, 60)]
    sats = [dict(prn=i, az=a, el=e, udrei=5, iono_m=0.0, cn0=45.0) for i, (a, e) in enumerate(geo)]
    pl = sbas.protection_levels(sats, 51.0)
    # the same with an unweighted geometry: compare VPL/σ_u and the ordering
    assert pl["vpl"] == 5.33 * pl["sigma_u"] and pl["hpl"] == 6.18 * pl["sigma_h"]
    assert pl["hpl_pa"] < pl["hpl"]
    # a worse UDRE on all satellites makes the levels grow
    worse = sbas.protection_levels([dict(s, udrei=11) for s in sats], 51.0)
    assert worse["hpl"] > pl["hpl"] and worse["vpl"] > pl["vpl"]
    # UDREI 14/15 (not monitored / do not use): no protection level
    assert sbas.protection_levels([dict(sats[0], udrei=14)] + sats[1:], 51.0) is None
    assert sbas.protection_levels(sats[:3], 51.0) is None


def test_error_budget_terms():
    assert abs(sbas.SIGMA2_UDRE[5] - 0.8315) < 1e-9
    # Klobuchar σ: obliquity × 4.5 m at mid latitudes, at zenith exactly 4.5 m
    assert abs(np.sqrt(sbas.sigma2_iono_klobuchar(0.0, 90.0, 51.0)) - 4.5) < 1e-9
    assert np.sqrt(sbas.sigma2_iono_klobuchar(0.0, 10.0, 51.0)) > 2.5 * 4.5
    assert np.sqrt(sbas.sigma2_iono_klobuchar(30.0, 90.0, 51.0)) == 6.0   # large delay: T/5
    assert abs(np.sqrt(sbas.sigma2_tropo(90.0)) - 0.12) < 1e-3
    assert sbas.sigma2_receiver(10.0, 30.0) > sbas.sigma2_receiver(60.0, 45.0)


def test_igp_band_layout():
    """IGP bands of DO-229: spot checks across the band types."""
    assert sbas.igp_position(5, 1) == (-75, 20)        # band 5, first meridian 20° E
    assert sbas.igp_position(5, 28) == (-55, 25)       # next meridian starts at 55° S
    assert sbas.igp_position(4, 101) == (-75, 0)       # 0° meridian with the 85° N point
    assert sbas.igp_position(4, 128) == (85, 0)
    assert sbas.igp_position(9, 1) == (60, -180)       # band 9: 60° N parallel
    assert sbas.igp_position(9, 73) == (65, -180)      # 10° spacing from 65° N
    assert sbas.igp_position(8, 201) is None           # band 8 has 200 bits


def _msg(mt, d, prn=121):
    m = message(mt, list(d) + [0] * (212 - len(d)))
    return sbas.Message(prn=prn, symbol=0, sample=0.0, bits=m, mt=mt, crc_ok=True)


def test_grid_from_type_18_and_26():
    """A plane delay = 1 + 0.1·(lat−45) + 0.05·(lon−5) [m] on the band 5
    points around 50° N 5–10° E is interpolated exactly; σ² from GIVEI."""
    want = [(45, 5), (50, 5), (55, 5), (45, 10), (50, 10), (55, 10)]
    # band 4 holds the meridians 0°–15° E
    band = 4
    bits = {sbas.igp_position(band, b): b for b in range(1, 202)
            if sbas.igp_position(band, b) is not None}
    mask = [0] * 201
    for p in want:
        mask[bits[p] - 1] = 1
    order = sorted(want, key=lambda p: bits[p])
    c = sbas.Corrections()
    c.add(_msg(18, bits_of(5, 4) + bits_of(band, 4) + bits_of(2, 2) + mask), 0.0)

    def plane(lat, lon):
        return 1.0 + 0.1 * (lat - 45) + 0.05 * (lon - 5)

    d = bits_of(band, 4) + bits_of(0, 4)
    for i in range(15):
        if i < len(order):
            d += bits_of(int(round(plane(*order[i]) / 0.125)), 9) + bits_of(3, 4)
        else:
            d += bits_of(511, 9) + bits_of(15, 4)
    d += [0] * (203 - len(d)) + bits_of(2, 2)
    c.add(_msg(26, d), 10.0)
    assert len(c.src[121].grid) == 6
    v = sbas.grid_interpolate({k: v[:2] for k, v in c.src[121].grid.items()}, 47.5, 7.0)
    assert abs(v[0] - plane(47.5, 7.0)) < 0.07 and abs(v[1] - sbas.SIGMA2_GIVE[3]) < 1e-12
    # slant delay: obliquity × vertical at the pierce point
    lat, lon, f = sbas.pierce_point(49.0, 7.0, 180.0, 45.0)
    g = c.iono(49.0, 7.0, 180.0, 45.0, 20.0)
    assert abs(g[0] - f * plane(lat, lon)) < 0.1 and f > 1.2
    assert c.iono(49.0, 7.0, 180.0, 45.0, 20.0 + sbas.IONO_TIMEOUT_S) is None   # too old
    assert c.iono(60.0, 30.0, 0.0, 45.0, 20.0) is None                         # not covered
    # three corners: the triangle weights still reproduce the plane
    three = {k: v[:2] for k, v in c.src[121].grid.items() if k != (50, 10)}
    v3 = sbas.grid_interpolate(three, 46.0, 6.0)
    assert abs(v3[0] - plane(46.0, 6.0)) < 0.07
    # a different IODI in type 26 is ignored
    d2 = d[:203] + bits_of(1, 2)
    c.src[121].grid.clear()
    c.add(_msg(26, d2), 11.0)
    assert not c.src[121].grid


def test_fast_correction_degradation():
    c = sbas.Corrections()
    for t, m in enumerate([mask_msg([2, 5, 7]), fast_msg([1.5, -2.25, 0.5])]):
        c.add(sbas.Message(prn=136, symbol=0, sample=0.0, bits=m, mt=sbas._value(m[8:14]),
                           crc_ok=True), 100.0 + t)
    k = c.for_sat(2, 107.0, None)
    assert not k["degradation_known"] and abs(k["eps_fc"] - 0.0058 * 36 / 2) < 1e-12
    # type 7: latency 2 s, IODP 1, AI 4 for the first satellite
    d = bits_of(2, 4) + bits_of(1, 2) + [0, 0] + bits_of(4, 4) + bits_of(1, 4) * 2
    c.add(_msg(7, d, prn=136), 102.0)
    k = c.for_sat(2, 107.0, None)
    assert k["degradation_known"] and abs(k["eps_fc"] - 0.00015 * 8 ** 2 / 2) < 1e-12
