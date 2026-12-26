"""Stage 10: GPS L5 (IS-GPS-705J) – codes, CNAV, tracking, position."""

import numpy as np
import pytest

from gnsslab import bcnav2, cnav, fnav, l5, navigation as nav, position as po, tracking

# first 13 XB chips from table 3-Ia/3-Ib (I5, Q5)
TABLE = {1: ("0101011100100", "1001011001100"), 10: ("0111111011110", "0010010000110"),
         19: ("1100100011111", "0011001011011"), 32: ("0000010111001", "1001000101010"),
         37: ("0011010010000", "0010011010001"), 63: ("0101111001011", "0010001101001")}


def test_codes_match_the_table():
    for prn, (i5, q5) in TABLE.items():
        assert l5.initial_xb_state(prn, "I") == i5
        assert l5.initial_xb_state(prn, "Q") == q5
    c = l5.code(1, "I")
    assert c.size == 10230 and np.dot(c, c) == 10230
    # XA starts all ones: the first chips are the complement of the XB chips
    assert "".join(str(b) for b in l5.code_bits(1, "I")[:13]) == \
        "".join("1" if x == "0" else "0" for x in TABLE[1][0][::-1])
    others = [abs(np.dot(c, l5.code(p, comp))) for p in (2, 3, 4) for comp in "IQ"]
    assert max(others) < 600 and abs(np.dot(c, l5.code(1, "Q"))) < 600


def test_nh_codes():
    assert "".join(map(str, l5.NH10)) == "0000110101"
    assert "".join(map(str, l5.NH20)) == "00000100110101001110"


@pytest.mark.parametrize("system", ["l5", "l2c", "e5a", "b2a"])
@pytest.mark.parametrize("noise, cut", [(0.3, 0), (0.75, 0), (0.3, 7)])
def test_next_message_alone_gives_the_same(system, noise, cut):
    """Live every 2 s: once a message is known, the next one is decoded alone. The same messages
    as from the whole track, at most one look later – also when weak, when the sign turns over
    and when some symbols are missing."""
    mod = {"e5a": fnav, "b2a": bcnav2}.get(system, cnav)
    n = {"e5a": 20, "b2a": 5}.get(system) or cnav.SYMBOL_PERIODS[system]
    prn = 25 if system == "b2a" else 5
    sym, _ = mod.encode_symbols(prn, 2448, 345603.0, 120000 // n,
                                **({"system": system} if mod is cnav else {}))

    def found(ch):
        if mod is cnav:
            return [(m, m.bits.tobytes()) for m in ch.messages]
        return [(m, repr(m.fields)) for m in (ch.pages if mod is fnav else ch.frames)
                if mod is bcnav2 or m.crc_ok]
    sym = sym.astype(float)
    sym[len(sym) // 2:] *= -1
    sym = np.delete(sym, np.arange(cut) + len(sym) * 2 // 3)
    g = np.random.default_rng(3)
    ip = np.repeat(sym, n) + g.normal(size=len(sym) * n) * noise * np.sqrt(n)
    whole, single = {}, {}
    for k in range(4000, len(ip), 2000):
        k0 = max(0, k - 45000)
        tr = tracking.Track(prn=prn, fs=4e6, system=system, k0=k0, bit_boundary=(3 * n - k0) % n, data={
            "ip": ip[k0:k], "mode": np.full(k - k0, tracking.MODE_PLL),
            "sample": np.arange(k0, k) * 4000.0})
        for m, content in found(mod.decode_track(tr)):
            whole.setdefault(m.period, (k, m, content))
        for m, content in found(mod.decode_track(tr, known={p: v[1] for p, v in single.items()})):
            single.setdefault(m.period, (k, m, content))
    assert len(whole) >= (5 if noise > 0.5 else 7) and set(whole) <= set(single)
    for p, (k, m, content) in whole.items():
        assert single[p][0] <= k + 2000 and single[p][2] == content
        assert single[p][1].sample == m.sample == p * 4000.0


def test_cnav_round_trip_and_orbit():
    week, sow = 2448, 345623.4
    sym, lead = cnav.encode_symbols(5, week, sow, 3000)
    for sign in (1.0, -1.0):                              # Costas: both polarities
        bits, q = cnav.viterbi_stream(sign * sym.astype(float))
        starts = cnav.find_messages(bits)
        assert len(starts) >= 4 and q > 0.99
        assert all(inv == (sign < 0) for _, inv in starts)
    i, inv = starts[0]
    b = bits[i:i + 300] ^ np.uint8(inv)
    ch = cnav.CnavChannel(prn=5)
    ch.messages = [cnav.Message(0, 0, 0.0, bits[j:j + 300] ^ np.uint8(v),
                                cnav._uint(bits[j:j + 300] ^ np.uint8(v), 15, 6),
                                cnav._uint(bits[j:j + 300] ^ np.uint8(v), 21, 17))
                   for j, v in starts]
    cnav.assemble(ch)
    assert ch.ephemeris is not None and ch.week == week and ch.iono["beta0"] == 86016.0
    assert cnav._uint(b, 9, 6) == 5
    eph, le = ch.ephemeris, nav.example_ephemeris(5, nav.toe_for(sow), week)
    assert np.linalg.norm(cnav.satellite_position(eph, sow)
                          - po.satellite_position(le, sow)) < 0.1
    assert cnav.clock_correction(eph, sow) == pytest.approx(
        nav.clock_correction(le, sow, False) - le["tgd"] + 2e-9, abs=1e-10)
    assert po.sat_label(po.sat_id("l5", 5)) == "G05 L5"
    assert po.system_of(po.sat_id("l5", 5)) == "l5"
    assert po.carrier_hz(po.sat_id("l5", 5)) == l5.F_L5
    assert po.is_glonass(po.sat_id("glonass", 3)) and not po.is_glonass(po.sat_id("l5", 3))


def test_search_tracking_and_messages(tmp_path):
    """Three satellites, 11 s at 12 MS/s: search, NH10 symbol sync, one CNAV
    message with the right time."""
    from gnsslab import acquisition as acq, iq, signalgen as sg, tracking as tk
    fs, dur = 12e6, 11.0
    f = po.maidenhead_square("JN58")
    sz, _ = po.scenario_from_orbits(f["lat"], f["lon"], 75.0, 345598.5, dur, fs=fs,
                                    max_sats=3, seed=4, ppm=0.5, l5=True, cn0=(44, 46))
    path = str(tmp_path / "l5.bin")
    sg.generate_file(path, sz, dur)
    x = iq.read_iq(path, "int8", 0, int(0.01 * fs), remove_dc=True)
    res = acq.acquire(x, l5.acq_params(fs=fs, prns=[s.prn for s in sz.sats] + [1]))
    assert sorted(k.prn for k in res.found()) == sorted(s.prn for s in sz.sats)
    for k in res.found():
        s = next(q for q in sz.sats if q.prn == k.prn)
        assert abs(k.doppler - sz.measured_doppler(s)) < 150
    trs = tk.track_all(path, tk.starts_from_acq(res.as_dict()), tk.TrackParams(fs=fs),
                       processes=1)
    for tr in trs:
        assert tr.status == "tracking" and tr.name == f"G{tr.prn:02d} L5"
        assert np.nanmedian(tr.data["cn0"]) > 40          # I5 alone: 3 dB below the total
        ch = cnav.decode_track(tr)
        tm = ch.time_mark()
        assert ch.messages and ch.messages[0].mt == 10 and tm["tow_s"] == 345600.0
        # time mark at the signal's transmit time: 1.5 s + travel time after the start
        t_s = tm["sample"] / fs
        assert 1.55 < t_s < 1.6


@pytest.mark.parametrize("system", ["l5", "e5a", "b2a"])
def test_weak_satellite_is_followed_on_the_pilot(system):
    """28 dB-Hz per component: the pilot is found in the first moments and gives the
    symbol start, the frequency and a steady lock."""
    from importlib import import_module
    from types import SimpleNamespace
    from gnsslab import acquisition as acq, signalgen as sg, tracking as tk
    fs, dur = 8e6, 5.0
    f = po.maidenhead_square("JN58")
    weak, strong = (po.scenario_from_orbits(
        f["lat"], f["lon"], 75.0, 345600.0, dur, fs=fs, max_sats=1, seed=4, ppm=0.5,
        cn0=(c, c), **{system: True})[0] for c in (31, 46))      # both components together
    s, n = weak.sats[0], int(dur * fs)
    mod = import_module(f"gnsslab.{system}")
    res = acq.acquire(sg.Generator(strong, n).block(0, int(0.02 * fs)).astype(np.complex64),
                      mod.acq_params(fs=fs, ms=10, prns=[s.prn]))     # start values only
    start = tk.starts_from_acq(res.as_dict())[0]
    cls = getattr(import_module(f"gnsslab.{system}tracking"), f"{system.capitalize()}Tracker")
    out = []
    for sz in (weak, strong):
        gen = sg.Generator(sz, n)
        x = np.concatenate([gen.block(i, min(1 << 20, n - i))
                            for i in range(0, n, 1 << 20)]).astype(np.complex64)
        v = cls(SimpleNamespace(get=lambda pos, m: x[pos:pos + m]), start, tk.TrackParams(fs=fs))
        v.advance(n)
        v.finish()
        out.append(v)
    v, ref = out
    d = v.track().data
    assert v.status == "tracking" and v.pilot_from < 1.5
    assert v.bit_boundary == ref.bit_boundary
    assert np.nanmedian(d["lock"][-2000:]) > 0.8
    assert abs(np.nanmedian(d["f_carrier"][-2000:]) - weak.measured_doppler(s)) < 25
