"""Stage 6D: SBAS (EGNOS) messages and corrections."""

import numpy as np
import pytest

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


def fast_msg(prcs, iodp=1, mt=2, iodf=0):
    d = bits_of(iodf, 2) + bits_of(iodp, 2)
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
    as_var = {k: (v[0], sbas.SIGMA2_GIVE[v[1]]) for k, v in c.src[121].grid.items()}
    v = sbas.grid_interpolate(as_var, 47.5, 7.0)
    assert abs(v[0] - plane(47.5, 7.0)) < 0.07 and abs(v[1] - sbas.SIGMA2_GIVE[3]) < 1e-12
    # slant delay: obliquity × vertical at the pierce point
    lat, lon, f = sbas.pierce_point(49.0, 7.0, 180.0, 45.0)
    g = c.iono(49.0, 7.0, 180.0, 45.0, 20.0)
    assert abs(g[0] - f * plane(lat, lon)) < 0.1 and f > 1.2
    assert c.iono(49.0, 7.0, 180.0, 45.0, 20.0 + sbas.IONO_TIMEOUT_S) is None   # too old
    assert c.iono(60.0, 30.0, 0.0, 45.0, 20.0) is None                         # not covered
    # three corners: the triangle weights still reproduce the plane
    three = {k: v for k, v in as_var.items() if k != (50, 10)}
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


def test_polar_grid_cells():
    """A field that only depends on latitude is reproduced in the cells
    between 75° and 85° and near the pole; at the pole all four 85° points
    weigh the same."""
    f = lambda lat: 2.0 + 0.05 * (abs(lat) - 75)
    grid = {}
    for lon in range(-180, 180, 10):
        grid[(75, lon)] = (f(75), 1.0)
        grid[(-75, lon)] = (f(75), 1.0)
    for lon in (-180, -90, 0, 90):
        grid[(85, lon)] = (f(85), 1.0)
    for lon in (-140, -50, 40, 130):
        grid[(-85, lon)] = (f(85), 1.0)
    for lat, lon in [(78.0, 13.0), (83.0, -101.0), (-80.0, 47.0), (76.0, 179.0)]:
        v = sbas.grid_interpolate(grid, lat, lon)
        assert abs(v[0] - f(lat)) < 1e-9 and abs(v[1] - 1.0) < 1e-12
    # beyond 85°: all four corners equal → that value, at any longitude
    for lon in (-170.0, 3.0, 95.0):
        assert abs(sbas.grid_interpolate(grid, 88.0, lon)[0] - f(85)) < 1e-9
    # at the pole the weights are 1/4 each
    g2 = dict(grid)
    for i, lon in enumerate((-180, -90, 0, 90)):
        g2[(85, lon)] = (float(i), 0.0)
    assert abs(sbas.grid_interpolate(g2, 90.0, 33.0)[0] - 1.5) < 1e-9
    # continuity at 85°: the polar formula meets the interpolation along the parallel
    a = sbas.grid_interpolate(g2, 84.999, -45.0)[0]
    b = sbas.grid_interpolate(g2, 85.0, -45.0)[0]
    assert abs(a - b) < 1e-3 and abs(b - 1.5) < 1e-9      # halfway between -90° (1) and 0° (2)
    del grid[(85, 0)]
    assert sbas.grid_interpolate(grid, 80.0, 5.0) is None


def test_geo_navigation_type_9():
    """Fields of type 9 and the GEO state vector; t0 (time of day) placed in the week."""
    def sb(v, n):
        return bits_of(v & ((1 << n) - 1), n)
    x, y, z = 4.2e7 * 0.73, 4.2e7 * 0.05, 1.5e5
    d = (bits_of(77, 8) + bits_of(int(3600 / 16), 13) + bits_of(4, 4)
         + sb(int(round(x / 0.08)), 30) + sb(int(round(y / 0.08)), 30) + sb(int(round(z / 0.4)), 25)
         + sb(int(round(1.0 / 0.000625)), 17) + sb(int(round(-2.0 / 0.000625)), 17)
         + sb(int(round(0.4 / 0.004)), 18)
         + sb(8, 10) + sb(-8, 10) + sb(16, 10)
         + sb(int(round(5e-7 / 2 ** -31)), 12) + sb(-5, 8))
    assert len(d) == 212
    t_rx = 2 * 86400 + 3700.0                           # Tuesday 01:01:40 GPS
    c = sbas.Corrections()
    c.add(_msg(9, d, prn=136), t_rx)
    eph = c.geo_ephemeris(136, t_rx + 10)
    n = eph["navs"][0]
    assert n["iodn"] == 77 and n["ura"] == 4 and n["t0"] == 2 * 86400 + 3600.0
    assert np.allclose(n["pos"], (x, y, z), atol=0.4)
    assert np.allclose(n["vel"], (1.0, -2.0, 0.4), atol=0.004)
    assert np.allclose(n["acc"], (1e-4, -1e-4, 1e-3))
    assert abs(n["af0"] - 5e-7) < 2 ** -31 and n["af1"] == -5 * 2.0 ** -40
    p = po.satellite_position(eph, n["t0"] + 100.0)
    assert np.allclose(p, n["pos"] + 100 * n["vel"] + 0.5 * n["acc"] * 1e4)
    from gnsslab import navigation as nv
    assert abs(nv.clock_correction(eph, n["t0"] + 100.0) - (n["af0"] + 100 * n["af1"])) < 1e-15
    assert c.geo_ephemeris(136, t_rx + 400) is None              # too old
    # time of day close to midnight belongs to the previous day
    assert sbas.tow_from_time_of_day(86000.0, 3 * 86400 + 100.0) == 2 * 86400 + 86000.0
    assert po.sat_label(po.sat_id("sbas", 121)) == "S121"
    assert po.is_sbas(321) and not po.is_galileo(321) and po.is_galileo(136)


def test_degradation_type_10():
    """Type 10 in the error budget: ε_er beyond 12 s, ε_iono in the grid
    variance, RSS or linear sum."""
    c = sbas.Corrections()
    for t, m in enumerate([mask_msg([2, 5, 7]), fast_msg([1.5, -2.25, 0.5])]):
        c.add(sbas.Message(prn=136, symbol=0, sample=0.0, bits=m, mt=sbas._value(m[8:14]),
                           crc_ok=True), 100.0 + t)
    fields = [(0, 10), (0, 10), (0, 10), (0, 9), (0, 10), (0, 9), (0, 10), (0, 10), (0, 9),
              (4, 6), (100, 10), (60, 9), (0, 10)]           # C_er 2 m, iono step 0.1 m per 60 s
    d = []
    for v, n in fields:
        d += bits_of(v, n)
    d10 = d + [0, 0] + [0] * 7
    c.add(_msg(10, d10, prn=136), 101.5)
    base = c.for_sat(2, 105.0, None)
    late = c.for_sat(2, 115.0, None)
    assert base["eps_er"] == 0.0 and late["eps_er"] == 2.0
    s_udre = np.sqrt(sbas.SIGMA2_UDRE[5])
    assert abs(late["sigma2_flt"] - (s_udre + late["eps_fc"] + 2.0) ** 2) < 1e-9
    d10_rss = d + [1, 0] + [0] * 7
    c.add(_msg(10, d10_rss, prn=136), 101.6)
    late = c.for_sat(2, 115.0, None)
    assert abs(late["sigma2_flt"] - (s_udre ** 2 + late["eps_fc"] ** 2 + 4.0)) < 1e-9
    p = sbas.degradation_parameters(np.array(d10 + [0] * (212 - len(d10)), dtype=np.uint8))
    assert p["c_er"] == 2.0 and abs(p["c_iono_step"] - 0.1) < 1e-12 and p["i_iono"] == 60.0
    assert len(d10) == 131


def _geo_eph(lon_deg=5.0, t0=300600.0):
    """A geostationary satellite above lon_deg (ECEF fixed, small drift)."""
    r = 42164e3
    pos = np.array([r * np.cos(np.radians(lon_deg)), r * np.sin(np.radians(lon_deg)), 2e4])
    nav = {"iodn": 1, "t0": t0, "ura": 4, "pos": pos, "vel": np.array([0.5, -0.3, 0.1]),
           "acc": np.zeros(3), "af0": 3e-7, "af1": 1e-12, "t_rx": t0}
    return {"system": "sbas", "prn": 136, "navs": [nav], "iode": 1, "health": 0, "ura": 4}


def test_geo_as_ranging_source():
    """A GEO pseudorange (satellite time from the type 9 orbit and clock)
    fits the GPS solution: exact position with the GEO in the solution."""
    from gnsslab import navigation as nv
    T0, rx = 300630.0, po.lla_to_ecef(51.2292, 6.7917, 60.0)
    meas, ephs = [], {}
    for prn in range(1, 33):
        eph = nv.example_ephemeris(prn, nv.toe_for(T0), 2448)
        t, _, e = po.signal_time(eph, rx, T0)
        if e > 5.0:
            meas.append((prn, t))
            ephs[prn] = eph
    geo = _geo_eph()
    sid = po.sat_id("sbas", 136)
    tsv, az, el = po.signal_time(geo, rx, T0)
    assert 20 < el < 40 and 150 < az < 210                   # south, low – as in Europe
    clock = 1.5e-3
    sol = po.solve(meas + [(sid, tsv)],
                   {**ephs, sid: geo}, T0 + clock)
    assert sid in sol.sats and abs(sol.residuals[sid]) < 0.05
    assert np.linalg.norm(sol.ecef - rx) < 0.05


def test_geo_channel_time_mark():
    """Message start = whole GPS second; satellite time counts 1 ms per code period."""
    class T:
        fs = 4e6
        data = {"sample": np.arange(5000) * 4000.0 + 17.0, "mode": np.ones(5000, int),
                "cn0": np.full(5000, 40.0)}
    m = sbas.Message(prn=136, symbol=0, sample=T.data["sample"][2000], bits=np.zeros(250),
                     mt=9, crc_ok=True)
    s, tow = sbas.geo_time_mark([m], lambda smp: 300600.0 + 0.131 + (smp - m.sample) / 4e6)
    assert s == m.sample and tow == 300600.0
    ch = sbas.geo_channel(136, T, s, tow, _geo_eph())
    assert ch.prn == 336 and ch.t_sv(T.data["sample"][2500]) == pytest.approx(300600.5)


def service_msg(iods, count, number, priority, inside, outside, regions):
    """Type 27 data: regions as (lat1, lon1, lat2, lon2, quadrangle)."""
    d = bits_of(iods, 3) + bits_of(count - 1, 3) + bits_of(number - 1, 3) + \
        bits_of(len(regions), 3) + bits_of(priority, 2) + bits_of(inside, 4) + bits_of(outside, 4)
    for la1, lo1, la2, lo2, quad in regions:
        d += bits_of(la1 & 0xFF, 8) + bits_of(lo1 & 0x1FF, 9) + bits_of(la2 & 0xFF, 8) + \
            bits_of(lo2 & 0x1FF, 9) + [1 if quad else 0]
    return d + [0] * (212 - len(d))


def test_service_message_type_27():
    """Type 27: fields, regions, priority and the complete set."""
    d = service_msg(3, 2, 1, 1, 2, 7, [(30, -20, 70, 40, True), (-10, -30, 10, 10, False)])
    m = sbas.service_message(np.array(d, dtype=np.uint8))
    assert (m["iods"], m["count"], m["number"], m["priority"]) == (3, 2, 1, 1)
    assert m["inside"] == 1.25 and m["outside"] == 5.0
    assert m["regions"][0] == {"lat1": 30, "lon1": -20, "lat2": 70, "lon2": 40,
                               "shape": "quadrangle"}
    assert m["regions"][1]["shape"] == "triangle" and m["regions"][1]["lon1"] == -30
    quad, tri = m["regions"]
    assert sbas.in_region(quad, 51.2, 6.8) and sbas.in_region(quad, 30, 40)
    assert not sbas.in_region(quad, 29.9, 6.8)
    # triangle (-10, -30)…(10, 10): on its diagonal inside, elsewhere in the
    # rectangle undecided, outside the rectangle outside
    assert sbas.in_region(tri, 0, -10) is True
    assert sbas.in_region(tri, 5, -25) is None and sbas.in_region(tri, -5, 5) is None
    assert sbas.in_region(tri, 11, 0) is False

    c = sbas.Corrections()
    for t, m in enumerate([mask_msg([2, 5, 7]), fast_msg([1.5, -2.25, 0.5])]):
        c.add(sbas.Message(prn=136, symbol=0, sample=0.0, bits=m, mt=sbas._value(m[8:14]),
                           crc_ok=True), 100.0 + t)
    s_udre = np.sqrt(sbas.SIGMA2_UDRE[5])
    c.add(_msg(27, d, prn=136), 101.2)
    k = c.for_sat(2, 102.0, None, (51.2, 6.8))
    assert k["delta_udre"] is None                              # message 2 of 2 missing
    # message 2: Europe again with priority 2 and δUDRE 1.1, outside 3
    c.add(_msg(27, service_msg(3, 2, 2, 2, 1, 5, [(40, 0, 60, 20, True)]), prn=136), 101.3)
    k = c.for_sat(2, 102.0, None, (51.2, 6.8))
    assert k["delta_udre"] == 1.1                               # highest priority wins
    assert abs(np.sqrt(k["sigma2_flt"]) - (1.1 * s_udre + k["eps_fc"])) < 1e-9
    assert c.for_sat(2, 102.0, None, (35.0, -10.0))["delta_udre"] == 1.25
    assert c.for_sat(2, 102.0, None, (-50.0, 100.0))["delta_udre"] == 3.0   # outside, prio 2
    assert c.for_sat(2, 102.0, None)["delta_udre"] is None                 # no position
    # a new IODS voids the old set
    c.add(_msg(27, service_msg(4, 2, 1, 1, 2, 7, []), prn=136), 101.4)
    assert c.for_sat(2, 102.0, None, (51.2, 6.8))["delta_udre"] is None


def test_live_summary_without_gps_time():
    """Messages held back for want of GPS time are reported as such."""
    lv = sbas.LiveSbas(4e6, None)
    lv.waiting = [_msg(2, [0] * 212)] * 3
    lv.feed(lambda sample: None)
    assert "GPS time unknown" in lv.state(None)["summary"]


def test_grid_note():
    assert sbas.grid_note({"sats": [1, 2, 3], "grid": []}) == "ionosphere: no EGNOS grid yet, Klobuchar"
    assert "2 of 3" in sbas.grid_note({"sats": [1, 2, 3], "grid": [1, 2]})
    assert sbas.grid_note({"sats": [1, 2], "grid": [1, 2]}) == ""


def test_service_triangle_conservative():
    """Inside the rectangle of an undecided triangle the larger δUDRE counts."""
    c = sbas.Corrections()
    for t, m in enumerate([mask_msg([2, 5, 7]), fast_msg([1.5, -2.25, 0.5])]):
        c.add(sbas.Message(prn=136, symbol=0, sample=0.0, bits=m, mt=sbas._value(m[8:14]),
                           crc_ok=True), 100.0 + t)
    # inside factor 50 (index 14), outside 1 (index 0): a region that raises UDRE
    c.add(_msg(27, service_msg(1, 1, 1, 0, 14, 0, [(40, 0, 60, 20, False)]), prn=136), 101.2)
    assert c.for_sat(2, 102.0, None, (45.0, 15.0))["delta_udre"] == 50.0   # undecided
    assert c.for_sat(2, 102.0, None, (50.0, 10.0))["delta_udre"] == 50.0   # on the diagonal
    assert c.for_sat(2, 102.0, None, (30.0, 10.0))["delta_udre"] == 1.0    # outside
    # inside factor 1, outside 100: undecided points get 100
    c.add(_msg(27, service_msg(2, 1, 1, 0, 0, 15, [(40, 0, 60, 20, False)]), prn=136), 101.3)
    assert c.for_sat(2, 102.0, None, (45.0, 15.0))["delta_udre"] == 100.0
    assert c.for_sat(2, 102.0, None, (50.0, 10.0))["delta_udre"] == 1.0


def test_range_rate_degradation():
    """ε_rrc: zero while the IODFs follow each other, else (a·I_fc/4 +
    B_rrc/Δt)·age; with IODF 3 the rule around I_fc/2."""
    f = {"t": 104.0, "iodf": 2, "prev_t": 100.0, "prev_iodf": 1}
    assert sbas.eps_range_rate(f, 106.0, 0.0058, 6, 0.5) == 0.0
    f = dict(f, iodf=0)                                       # one IODF skipped
    assert abs(sbas.eps_range_rate(f, 106.0, 0.0058, 6, 0.5)
               - (0.0058 * 6 / 4 + 0.5 / 4.0) * 2.0) < 1e-12
    f3 = dict(f, iodf=3)
    assert sbas.eps_range_rate(dict(f3, prev_t=101.0), 106.0, 0.0058, 6, 0.5) == 0.0   # Δt = I_fc/2
    assert abs(sbas.eps_range_rate(f3, 106.0, 0.0058, 6, 0.5)
               - (0.0058 * 1.0 / 2 + 0.5 / 4.0) * 2.0) < 1e-12
    assert sbas.eps_range_rate({"t": 104.0, "iodf": 0}, 106.0, 0.0058, 6, 0.5) == 0.0

    # through the corrections: IODF 0 → 1 consecutive, then 1 → 0 (skipped)
    c = sbas.Corrections()
    c.add(sbas.Message(prn=136, symbol=0, sample=0.0, bits=mask_msg([2, 5, 7]), mt=1,
                       crc_ok=True), 100.0)
    for t, iodf in ((101.0, 0), (105.0, 1)):
        c.add(sbas.Message(prn=136, symbol=0, sample=0.0, bits=fast_msg([1.5], iodf=iodf), mt=2,
                           crc_ok=True), t)
    d10 = bits_of(250, 10) + [0] * 77 + bits_of(0, 6) + [0] * 38   # B_rrc 0.5 m
    c.add(_msg(10, d10, prn=136), 105.5)
    assert c.for_sat(2, 107.0, None)["eps_rrc"] == 0.0
    c.add(sbas.Message(prn=136, symbol=0, sample=0.0, bits=fast_msg([1.5], iodf=0), mt=2,
                       crc_ok=True), 109.0)
    k = c.for_sat(2, 111.0, None)
    a, i_fc = sbas.FC_DEGRADATION[-1], sbas.FC_TIMEOUT_PA[-1]
    assert abs(k["eps_rrc"] - (a * i_fc / 4 + 0.5 / 4.0) * 2.0) < 1e-12


def test_sbas_time_type_12():
    """Type 12: UTC parameters, GPS time of the message; SNT − GPS into the
    GEO clock."""
    d = (bits_of(-3 & 0xFFFFFF, 24) + bits_of(20, 32) + bits_of(147, 8) + bits_of(30, 8)
         + bits_of(18, 8) + bits_of(137, 8) + bits_of(7, 8) + bits_of(18, 8)
         + bits_of(2, 3) + bits_of(475800, 20) + bits_of(370, 10) + [1])
    z = sbas.sbas_time(np.array(d + [0] * (212 - len(d)), dtype=np.uint8))
    assert z["dt_ls"] == 18 and z["dt_lsf"] == 18 and z["wn_lsf"] == 137 and z["dn"] == 7
    assert z["tow"] == 475800 and z["wn"] == 370 and z["utc_standard"] == 2 and z["glonass"]
    assert abs(z["a0"] - 20 * 2 ** -30) < 1e-18 and abs(z["a1"] + 3 * 2 ** -50) < 1e-25
    assert z["tot"] == 147 * 4096.0
    gps = {"a0": 5 * 2 ** -30, "a1": 0.0, "tot": 0.0}
    off = sbas.snt_minus_gps(z, gps, z["tot"])
    assert abs(off - 15 * 2 ** -30) < 1e-18                     # A0 difference at tot
    assert abs(sbas.snt_minus_gps(z, None, z["tot"]) - 20 * 2 ** -30) < 1e-18
    # into the GEO ephemeris
    c = sbas.Corrections()
    c.gps_utc = gps
    c.add(_msg(12, d, prn=121), 600000.0)
    nav = {"iodn": 1, "t0": 600000.0, "ura": 15, "pos": np.zeros(3), "vel": np.zeros(3),
           "acc": np.zeros(3), "af0": 1e-8, "af1": 0.0, "t_rx": 600000.0}
    c.src[121].geo = [nav]
    eph = c.geo_ephemeris(121, 600001.0)
    assert abs(sbas.geo_state(eph, 600001.0)[1] - (1e-8 + eph["snt_minus_gps"])) < 1e-18
    assert abs(eph["snt_minus_gps"]) < 2e-8
