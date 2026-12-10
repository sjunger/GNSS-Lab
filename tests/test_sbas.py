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
