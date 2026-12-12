"""Stage 10: Galileo E5a (OS SIS ICD 2.1) – codes, F/NAV, tracking, position ids."""

import numpy as np
import pytest

from gnsslab import e5a, fnav, inav, position as po


def test_codes_match_tables_16_and_17():
    for comp, table in (("I", e5a.START_I), ("Q", e5a.START_Q)):
        for prn, (_, first24) in table.items():
            assert e5a.first_chips_hex(prn, comp) == "%06X" % first24, (comp, prn)
    c = e5a.code(1)
    assert c.size == 10230 and np.dot(c, c) == 10230
    assert max(abs(np.dot(c, e5a.code(p, q))) for p in (2, 3, 4) for q in "IQ") < 600


def test_secondary_codes():
    assert "".join(map(str, e5a.CS20)) == "10000100001011101001"      # CS20 = 842E9
    q = e5a.secondary_q(1)                                            # CS1001 = 83F6…
    assert q.size == 100 and list(q[:8]) == [-1, 1, 1, 1, 1, 1, -1, -1]


# Annex D.1 of the ICD: F/NAV FEC coding and interleaving example
_IN = ("11111111 11110000 11001100 10101010 00000000 00001111 00110011 01010101 11100011 "
       "11101100 11011111 10001010 00011100 00010011 00100000 01110101 01010101 01100001 "
       "01100010 01100011 10101010 10011110 10011101 10011100 00011100 00100011 00001101 "
       "00111001 11011100 11101100 0000")
_OUT = ("10100000 01011111 10001100 11110011 10000001 01111110 10111001 11010000 10111101 "
        "01000000 00110011 11001011 00010010 11101101 01000000 01001110 10100001 01000001 "
        "00111110 11111000 01110111 10111101 10001100 10111011 11000100 00110111 11001000 "
        "00111101 01000011 11011101 10001110 01111001 10000001 11111110 00000010 11011101 "
        "00101101 10100001 11000001 00111110 11000001 00111110 11100110 10011001 01100001 "
        "10110101 11011000 00100101 11010010 00101111 10000100 01111000 00011011 01100011 "
        "01101100 10000011 10011100 01100100 11011011 00111010 01000010")


def _bits(s):
    return np.array([int(c) for c in s.replace(" ", "")], dtype=np.uint8)


def test_fnav_coding_matches_annex_d():
    m, out = _bits(_IN), _bits(_OUT)
    assert np.array_equal(fnav.interleave(fnav.conv_encode(m)), out)
    bits, q = fnav.viterbi(1.0 - 2.0 * fnav.deinterleave(out), 244)
    assert np.array_equal(bits, m) and q == pytest.approx(1.0)


def test_fnav_round_trip_and_ephemeris():
    week, tow = 2448, 345598.5
    sym, lead = fnav.encode_symbols(11, week, tow, 2600)
    assert lead == 8500                                  # 345598.5 is 8.5 s into a page
    soft = -sym.astype(float)                            # Costas: the polarity is unknown
    starts = fnav.find_pages(soft)
    assert [s for s, _ in starts][:3] == [0, 500, 1000] and all(inv for _, inv in starts)
    ch = fnav.FnavChannel(prn=11)
    for i, inv in starts:
        bits, q = fnav.viterbi(fnav.deinterleave(-soft[i + 12:i + 500]), 244)
        pt, f, ok = fnav.read_page(bits)
        ch.pages.append(fnav.Page(i, 20 * i, 0.0, pt, f, ok, q))
    fnav._assign_time(ch)
    fnav.assemble(ch)
    assert [p.page_type for p in ch.pages][:5] == [6, 1, 2, 3, 4]   # 345600 s: subframe start
    assert ch.pages[0].tow_s == 345590.0 and ch.week == week - inav.GST_WEEK_OFFSET
    eph = ch.ephemeris
    assert eph is not None and eph["system"] == "e5a" and eph["week"] == week
    ref = fnav.example_ephemeris(11, eph["toe"], week - inav.GST_WEEK_OFFSET)
    for k in ("sqrt_a", "e", "m0", "omega0", "i0", "omega", "af0", "toe", "toc"):
        assert eph[k] == pytest.approx(ref[k], rel=1e-12, abs=1e-15), k
    assert eph["tgd"] == pytest.approx(fnav.BGD_FACTOR * eph["bgd_e1e5a"])
    assert ch.ggto["a0g"] == pytest.approx(3e-9, abs=2 ** -35)       # quantised
    assert ch.ggto["t0g"] == 345600 and ch.ggto["wn0g"] == (week - inav.GST_WEEK_OFFSET) % 64
    # E1 (I/NAV) and E5a (F/NAV) give the same orbit
    raw = inav.example_ephemeris(11, eph["toe"], week - inav.GST_WEEK_OFFSET)
    t = eph["toe"] + 1800
    assert np.linalg.norm(po.satellite_position(eph, t) - po.satellite_position(raw, t)) < 0.1


def test_satellite_ids():
    i = po.sat_id("e5a", 8)
    assert po.sat_label(i) == "E08 E5a" and po.system_of(i) == "e5a" and po.is_e5a(i)
    assert not po.is_l5(i) and po.is_l5(po.sat_id("l5", 8))
    assert po.carrier_hz(i) == e5a.F_E5A


def test_search_tracking_and_page(tmp_path):
    """Three Galileo satellites, 12.5 s at 8 MS/s: search (with the code-aligned
    fine Doppler), CS20 symbol sync and one F/NAV page with the right time."""
    from gnsslab import acquisition as acq, iq, signalgen as sg, tracking as tk
    fs, dur = 8e6, 12.5
    f = po.maidenhead_square("JN58")
    sz, _ = po.scenario_from_orbits(f["lat"], f["lon"], 75.0, 345598.5, dur, fs=fs,
                                    max_sats=3, seed=4, ppm=0.5, e5a=True, cn0=(44, 46))
    path = str(tmp_path / "e5a.bin")
    sg.generate_file(path, sz, dur)
    x = iq.read_iq(path, "int8", 0, int(0.01 * fs), remove_dc=True)
    res = acq.acquire(x, e5a.acq_params(fs=fs, prns=[s.prn for s in sz.sats] + [1]))
    assert sorted(k.prn for k in res.found()) == sorted(s.prn for s in sz.sats)
    for k in res.found():
        s = next(q for q in sz.sats if q.prn == k.prn)
        assert abs(k.doppler - sz.measured_doppler(s)) < 120
    trs = tk.track_all(path, tk.starts_from_acq(res.as_dict()), tk.TrackParams(fs=fs),
                       processes=1)
    for tr in trs:
        assert tr.status == "tracking" and tr.name == f"E{tr.prn:02d} E5a"
        assert np.nanmedian(tr.data["cn0"]) > 40
        ch = fnav.decode_track(tr)
        tm = ch.time_mark()
        assert ch.pages and ch.pages[0].page_type == 1 and ch.pages[0].crc_ok
        assert tm["tow_s"] == 345600.0 and 1.55 < tm["sample"] / fs < 1.6
