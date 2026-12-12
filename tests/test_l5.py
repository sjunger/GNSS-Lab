"""Stage 10: GPS L5 (IS-GPS-705J) – codes, CNAV, tracking, position."""

import numpy as np
import pytest

from gnsslab import cnav, l5, navigation as nav, position as po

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
