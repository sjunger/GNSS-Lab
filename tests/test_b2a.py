"""Stage 10: BeiDou B2a (BDS-SIS-ICD-B2a-1.0) – codes, B-CNAV2, tracking, position ids."""

import numpy as np

from gnsslab import b2a, bcnav1, bcnav2, navigation as nav, position as po


def test_codes_match_tables_5_2_to_5_4():
    for comp, table in (("data", b2a.DATA), ("pilot", b2a.PILOT)):
        for prn, (_, first, last) in table.items():
            bits = b2a.code_bits(prn, comp)
            assert b2a.octal(bits[:24]) == first and b2a.octal(bits[-24:]) == last, (comp, prn)
    for prn, (_, _, first, last) in b2a.SECONDARY.items():
        bits = b2a.secondary_pilot_bits(prn)
        assert b2a.octal(bits[:24]) == first and b2a.octal(bits[-24:]) == last, prn
    assert len(b2a.DATA) == len(b2a.PILOT) == len(b2a.SECONDARY) == 63
    c = b2a.code(19)
    assert c.size == 10230 and np.dot(c, c) == 10230
    assert max(abs(np.dot(c, b2a.code(p, q))) for p in (20, 21, 22) for q in ("data", "pilot")) < 600
    assert list(b2a.SEC_DATA_SIGN) == [1, 1, 1, -1, 1]                   # 00010


# ICD section 6.2.2, annex (1): LDPC(96,48) encoding example
_CODEWORD = (
        "001010 110010 010011 100001 001010 100110 010000 101001 101100 101111 011100 000101 "
        "001110 111010 001001 110100 100010 111111 000101 011100 000110 111101 000000 110001 "
        "110100 110111 000101 011001 010000 110011 011011 111010 001011 010000 001001 001000 "
        "110111 100101 100011 001001 110110 100111 010110 100000 011001 000100 001111 000111 "
        "100000 001000 101101 111001 001011 110111 101101 111111 000000 100011 000110 101110 "
        "101011 001100 100001 100101 010111 010010 000101 000010 111011 001010 101111 101100 "
        "011000 101010 010011 000001 000001 001101 111000 001100 111001 110101 100111 110100 "
        "101111 010111 111010 111111 101100 011111 101011 000010 000110 000001 110000 101100 "
)


def _bits(s):
    return np.array([int(c) for c in s.replace(" ", "")], dtype=np.int8)


def test_ldpc_matches_icd_example():
    cw = _bits("".join(_CODEWORD))
    assert cw.size == 576
    assert not bcnav1.syndrome(bcnav1.bits_to_gf(cw), 96).any()
    assert np.array_equal(bcnav1.ldpc_encode(cw[:288]), cw)


def test_messages_round_trip():
    eph = bcnav2._raw_example(25, 345600.0, 1092)
    for mt in bcnav2.TYPES:
        v = bcnav2.message_values(mt, 25, 345588.0, eph, 1092)
        bits = bcnav2.encode_message(v)
        assert bits.size == 288 and bcnav2._crc_ok(bits)
        f = bcnav2.parse_message(bits)
        assert (f["prn"], f["mt"], f["sow"]) == (25, mt, 345588)
    f10 = bcnav2.parse_message(bcnav2.encode_message(bcnav2.message_values(10, 25, 0, eph, 1092)))
    assert f10["wn"] == 1092 and f10["iode"] == 22 and abs(f10["e"] - eph["e"]) < 1e-9


def test_frames_decode_with_errors_and_inverted_polarity():
    sym, lead = bcnav2.encode_symbols(25, 2448, 345598.5, 2400)
    assert lead == 2500 and sym.size >= 2400               # BDT 345584.5 = frame start + 2.5 s
    soft = -1.0 * sym[:2400].astype(np.float64)            # Costas: unknown sign
    rng = np.random.default_rng(1)
    soft += rng.normal(0, 0.2, soft.size)
    soft[[650, 700, 900]] *= -0.1                          # three weak symbol errors in frame 2
    frames, failed = bcnav2.decode_frames(soft)
    sows = [bcnav2.parse_message(b)["sow"] for _, b in frames]
    assert sows == [345582, 345585, 345588, 345591] and failed == 0
    # strong noise (Eb/N0 ≈ 4 dB): many wrong symbols per frame, LDPC (BP) corrects them
    soft = -1.0 * sym[:2400].astype(np.float64) + rng.normal(0, 0.65, 2400)
    frames, _ = bcnav2.decode_frames(soft)
    assert [bcnav2.parse_message(b)["sow"] for _, b in frames] == [345582, 345585, 345588, 345591]


def test_ephemeris_and_clock():
    e = bcnav2.example_ephemeris(25, 345600.0, 1092)
    assert e["system"] == "b2a" and e["week"] == 2448 and e["iodc"] & 0xFF == e["iode"]
    t = 345590.0 + bcnav2.BDT_GPS_S                        # GPS time
    d = nav.clock_correction(e, t)
    assert abs(d - nav.clock_correction(e, t, with_tgd=False)
               + e["tgd_b2ap"] - e["isc_b2ad"]) < 1e-15      # ICD equation 7-5
    b1c = dict(e, system="beidou", tgd_b1cp=0.0)
    assert np.allclose(po.satellite_position(e, t), po.satellite_position(b1c, t))


def test_satellite_ids():
    i = po.sat_id("b2a", 19)
    assert i == po.B2A_ID + 19 and po.is_b2a(i) and not po.is_e5a(i)
    assert po.system_of(i) == "b2a" and po.sat_label(i) == "C19 B2a"
    assert po.is_e5a(po.sat_id("e5a", 36)) and not po.is_b2a(po.sat_id("e5a", 36))
    assert po.carrier_hz(i) == b2a.F_B2A


def test_search_tracking_and_frames(tmp_path):
    """Three BeiDou-3 satellites, 10 s at 8 MS/s: search, 00010 symbol sync and
    B-CNAV2 frames with the right time."""
    from gnsslab import acquisition as acq, iq, signalgen as sg, tracking as tk
    fs, dur, t0 = 8e6, 10.0, 345598.5
    f = po.maidenhead_square("JN58")
    sz, _ = po.scenario_from_orbits(f["lat"], f["lon"], 75.0, t0, dur, fs=fs,
                                    max_sats=3, seed=4, ppm=0.5, b2a=True, cn0=(44, 46))
    assert {s.system for s in sz.sats} == {"b2a"} and len(sz.sats) == 3
    path = str(tmp_path / "b2a.bin")
    sg.generate_file(path, sz, dur)
    x = iq.read_iq(path, "int8", 0, int(0.02 * fs), remove_dc=True)
    res = acq.acquire(x, b2a.acq_params(fs=fs, prns=[s.prn for s in sz.sats] + [50]))
    assert sorted(k.prn for k in res.found()) == sorted(s.prn for s in sz.sats)
    for k in res.found():
        s = next(q for q in sz.sats if q.prn == k.prn)
        assert abs(k.doppler - sz.measured_doppler(s)) < 120
    trs = tk.track_all(path, tk.starts_from_acq(res.as_dict()), tk.TrackParams(fs=fs),
                       processes=1)
    for tr in trs:
        assert tr.status == "tracking" and tr.name == f"C{tr.prn:02d} B2a"
        assert np.nanmedian(tr.data["cn0"]) > 40
        ch = bcnav2.decode_track(tr)
        assert len(ch.frames) >= 2 and ch.failed == 0
        tm = ch.time_mark()
        assert (tm["tow_s"] - bcnav2.BDT_GPS_S) % 3 == 0
        assert 0.06 < tm["sample"] / fs - (tm["tow_s"] - t0) < 0.1      # travel time


def test_live_receiver_b2a(tmp_path, monkeypatch):
    """Live replay of one B2a satellite: search, B-CNAV2 frames collected over the
    windows, time mark (BDT, kept as GPS time + 0) and the ephemeris of types 10/11 + 30."""
    from gnsslab import live, signalgen as sg
    fs, dur, t0 = 8e6, 20.0, 345598.5
    f = po.maidenhead_square("JN58")
    sz, _ = po.scenario_from_orbits(f["lat"], f["lon"], 75.0, t0, dur, fs=fs,
                                    max_sats=1, seed=4, ppm=0.5, b2a=True, cn0=(46, 46))
    prn = sz.sats[0].prn
    path = str(tmp_path / "b2a_live.bin")
    sg.generate_file(path, sz, dur)
    info = live.SYSTEM_INFO["b2a"]
    monkeypatch.setitem(live.SYSTEM_INFO, "b2a", info[:2] + ([prn, 50],) + info[3:])
    msgs = []
    q = live.FileSource(path, fs, speed=0)
    r = live.LiveReceiver(q, live.LiveParams(fs=fs, systems=("b2a",), wait_for_search=True,
                                             min_sats=1, guard=True, spaceweather=False),
                          message=msgs.append)
    z = r.run()
    text = "\n".join(msgs)
    name = f"C{prn:02d} B2a"
    assert f"new {name}" in text and f"{name}: time mark (BDT" in text, text
    assert f"{name}: ephemeris received" in text, text
    assert "Guard alarm" not in text, text
    lc = r.channels[po.sat_id("b2a", prn)]
    assert lc.eph["system"] == "b2a" and lc.week is not None
    assert (lc.time_mark[1] - bcnav2.BDT_GPS_S) % 3 == 0
    k = next(c for c in z["channels"] if c["name"] == name)
    assert k["system"] == "b2a" and k["subframes"] >= 4


def test_guard_knows_l5_band_orbits():
    """The guard judges L5-band ephemerides by their system's orbits; GPS CNAV
    gives ΔA instead of √A."""
    from gnsslab import cnav, guard
    assert guard.orbit_kind({"system": "l5", "delta_a": 0.0, "e": 0.01}) == "GPS orbit"
    assert guard.orbit_kind({"system": "e5a", "sqrt_a": 5440.6, "e": 0.0}) == "Galileo orbit"
    assert guard.orbit_kind({"system": "b2a", "sqrt_a": 27_906.1e3 ** 0.5, "e": 0.0}) == \
        "BeiDou MEO orbit"
    assert guard.orbit_kind({"system": "l5", "e": 0.01}) is None
    assert guard.semi_major_axis({"delta_a": 10.0}) == cnav.A_REF + 10.0
