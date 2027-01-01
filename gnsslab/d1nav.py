"""Stage 7, step 7: BeiDou D1 navigation message on B1I (BDS-SIS-ICD-B1I-3.0, 5.2).

Frame structure: 30 s frames of five 6 s subframes, 300 bits each at 50 bit/s
(ICD 5.2.2). Word 1 of a subframe: 15 bits plain (preamble 11100010010,
Rev, FraID) and one BCH(15,11) code word (FraID end, SOW MSBs); words 2–10:
two BCH(15,11) code words interleaved bit by bit (ICD 5.1.3). The 26 + 9·22
= 224 information bits of a subframe hold the fields one after the other
(ICD figures 5-8 to 5-11), so every field is described by its position in
this information stream.

Subframes 1–3 carry clock, Klobuchar parameters and ephemeris of the
satellite, subframes 4 and 5 the almanac in 24 pages and the time
parameters (UTC in page 10 of subframe 5). Pages 7, 8 and 24 of subframe 5 tell the
health of every satellite signal by signal (B1I, B2I, B3I), once in 12 minutes.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import b1i

PI = 3.1415926535898                     # ICD value of π
MU_BDS = 3.986004418e14
OMEGA_E_BDS = 7.2921150e-5
F_REL = -2.0 * math.sqrt(MU_BDS) / 299792458.0 ** 2
BDT_GPS_S = 14.0                         # BDT = GPS time − 14 s
BDT_WEEK_OFFSET = 1356
PREAMBLE = np.array([1, 1, 1, 0, 0, 0, 1, 0, 0, 1, 0], dtype=np.int8)
SUBFRAME_BITS = 300
INFO_BITS = 224

# --------------------------------------------------------------------------- BCH(15,11)
# g(X) = 1 + X + X^4; code word = 11 information bits (X^14 … X^4) and 4
# parity bits (X^3 … X^0). Syndrome → single-bit error (ICD table 5-2: the
# syndrome D3D2D1D0 of an error at X^k is X^k mod g).
_G = 0b10011


def _mod_g(v: int) -> int:
    for bit in range(14, 3, -1):
        if v >> bit & 1:
            v ^= _G << (bit - 4)
    return v


_SYNDROME = {_mod_g(1 << k): k for k in range(15)}


def bch_encode(info: Sequence[int]) -> List[int]:
    v = 0
    for b in info:
        v = v << 1 | int(b)
    p = _mod_g(v << 4)
    return [int(b) for b in info] + [p >> 3 & 1, p >> 2 & 1, p >> 1 & 1, p & 1]


def bch_decode(word: Sequence[int]) -> Tuple[List[int], int]:
    """Returns (11 information bits, 0 = clean / 1 = one bit corrected)."""
    v = 0
    for b in word:
        v = v << 1 | int(b)
    s = _mod_g(v)
    fixed = 0
    if s:
        v ^= 1 << _SYNDROME[s]
        fixed = 1
    return [v >> (14 - i) & 1 for i in range(11)], fixed


def encode_subframe(info: Sequence[int]) -> np.ndarray:
    """224 information bits → 300 transmitted bits (BCH and interleaving)."""
    info = [int(b) for b in info]
    assert len(info) == INFO_BITS
    out = info[:15] + bch_encode(info[15:26])
    for w in range(9):
        blk = info[26 + 22 * w: 48 + 22 * w]
        c1, c2 = bch_encode(blk[:11]), bch_encode(blk[11:])
        for a, b in zip(c1, c2):
            out += [a, b]
    return np.array(out, dtype=np.int8)


def decode_subframe(bits: Sequence[int]) -> Tuple[List[int], int]:
    """300 received bits → (224 information bits, number of corrected bits)."""
    bits = [int(b) for b in bits]
    info = bits[:15]
    w1, fixed = bch_decode(bits[15:30])
    info += w1
    for w in range(9):
        raw = bits[30 + 30 * w: 60 + 30 * w]
        a, fa = bch_decode(raw[0::2])
        b, fb = bch_decode(raw[1::2])
        info += a + b
        fixed += fa + fb
    return info, fixed


# --------------------------------------------------------------------------- fields
# (name, bits, signed, scale) in the order of the information stream
_HEAD = [("pre", 11, False, 1), ("rev0", 4, False, 1), ("fra_id", 3, False, 1),
         ("sow", 20, False, 1)]
SF1 = _HEAD + [
    ("sat_h1", 1, False, 1), ("aodc", 5, False, 1), ("urai", 4, False, 1),
    ("wn", 13, False, 1), ("toc", 17, False, 8), ("tgd1", 10, True, 1e-10),
    ("tgd2", 10, True, 1e-10),
    ("alpha0", 8, True, 2.0 ** -30), ("alpha1", 8, True, 2.0 ** -27),
    ("alpha2", 8, True, 2.0 ** -24), ("alpha3", 8, True, 2.0 ** -24),
    ("beta0", 8, True, 2.0 ** 11), ("beta1", 8, True, 2.0 ** 14),
    ("beta2", 8, True, 2.0 ** 16), ("beta3", 8, True, 2.0 ** 16),
    ("af2", 11, True, 2.0 ** -66), ("af0", 24, True, 2.0 ** -33),
    ("af1", 22, True, 2.0 ** -50), ("aode", 5, False, 1)]
SF2 = _HEAD + [
    ("delta_n", 16, True, 2.0 ** -43 * PI), ("cuc", 18, True, 2.0 ** -31),
    ("m0", 32, True, 2.0 ** -31 * PI), ("e", 32, False, 2.0 ** -33),
    ("cus", 18, True, 2.0 ** -31), ("crc", 18, True, 2.0 ** -6),
    ("crs", 18, True, 2.0 ** -6), ("sqrt_a", 32, False, 2.0 ** -19),
    ("toe_msb", 2, False, 1)]
SF3 = _HEAD + [
    ("toe_lsb", 15, False, 1), ("i0", 32, True, 2.0 ** -31 * PI),
    ("cic", 18, True, 2.0 ** -31), ("omega_dot", 24, True, 2.0 ** -43 * PI),
    ("cis", 18, True, 2.0 ** -31), ("idot", 14, True, 2.0 ** -43 * PI),
    ("omega0", 32, True, 2.0 ** -31 * PI), ("omega", 32, True, 2.0 ** -31 * PI),
    ("rev3", 1, False, 1)]
ALMANAC = _HEAD + [
    ("rev4", 1, False, 1), ("pnum", 7, False, 1), ("sqrt_a", 24, False, 2.0 ** -11),
    ("af1", 11, True, 2.0 ** -38), ("af0", 11, True, 2.0 ** -20),
    ("omega0", 24, True, 2.0 ** -23 * PI), ("e", 17, False, 2.0 ** -21),
    ("delta_i", 16, True, 2.0 ** -19 * PI), ("toa", 8, False, 2.0 ** 12),
    ("omega_dot", 17, True, 2.0 ** -38 * PI), ("omega", 24, True, 2.0 ** -23 * PI),
    ("m0", 24, True, 2.0 ** -23 * PI), ("am_id", 2, False, 1)]
PAGE_HEAD = _HEAD + [("rev4", 1, False, 1), ("pnum", 7, False, 1)]
UTC_PAGE = PAGE_HEAD + [
    ("dt_ls", 8, True, 1), ("dt_lsf", 8, True, 1), ("wn_lsf", 8, False, 1),
    ("a0_utc", 32, True, 2.0 ** -30), ("a1_utc", 24, True, 2.0 ** -50),
    ("dn", 8, False, 1), ("rev10", 90, False, 1)]
HEALTH_7 = PAGE_HEAD + [(f"hea{i}", 9, False, 1) for i in range(1, 20)] + [("rev7", 7, False, 1)]
HEALTH_8 = PAGE_HEAD + [(f"hea{i}", 9, False, 1) for i in range(20, 31)] + [
    ("wn_a", 8, False, 1), ("toa", 8, False, 2.0 ** 12), ("rev8", 63, False, 1)]
# satellites 31 to 63 in turns, told apart by AmID (B3I ICD, figure 5-11-7)
HEALTH_24 = PAGE_HEAD + [(f"hea{i}", 9, False, 1) for i in range(31, 44)] + [
    ("am_id", 2, False, 1), ("rev24", 59, False, 1)]

for _t in (SF1, SF2, SF3, ALMANAC, UTC_PAGE, HEALTH_7, HEALTH_8, HEALTH_24):
    assert sum(f[1] for f in _t) == INFO_BITS, _t[4][0]


def read_fields(info: Sequence[int], table) -> Dict[str, float]:
    out, pos = {}, 0
    for name, n, signed, scale in table:
        v = 0
        for b in info[pos:pos + n]:
            v = v << 1 | int(b)
        if signed and v >> (n - 1):
            v -= 1 << n
        out[name] = v * scale if scale != 1 else v
        pos += n
    return out


def write_fields(values: Dict[str, float], table) -> List[int]:
    out: List[int] = []
    for name, n, signed, scale in table:
        v = int(round(values.get(name, 0) / scale))
        lo, hi = (-(1 << (n - 1)), (1 << (n - 1)) - 1) if signed else (0, (1 << n) - 1)
        v = min(max(v, lo), hi) & ((1 << n) - 1)
        out += [v >> (n - 1 - i) & 1 for i in range(n)]
    return out + [0] * (INFO_BITS - len(out))


def page_table(fra_id: int, pnum: int):
    if fra_id == 1:
        return SF1
    if fra_id == 2:
        return SF2
    if fra_id == 3:
        return SF3
    if fra_id == 4 or (fra_id == 5 and (pnum <= 6 or 11 <= pnum <= 23)):
        return ALMANAC
    if fra_id == 5 and pnum == 10:
        return UTC_PAGE
    if fra_id == 5 and pnum == 8:
        return HEALTH_8
    if fra_id == 5 and pnum == 7:
        return HEALTH_7
    if fra_id == 5 and pnum == 24:
        return HEALTH_24
    return PAGE_HEAD


# ---- health of every satellite from the almanac (B3I ICD 5.2.4.17, table 5-16; B2I ICD 2.0,
# table 5-15): 9 bits, bit 9 is the first one
HEA_SIGNALS = ((1 << 7, "B1I"), (1 << 6, "B2I"), (1 << 5, "B3I"))
HEA_CLOCK, HEA_OFF, HEA_NAV_BAD = 1 << 8, 0x1FF, 1 << 1


def hea_unusable(hea: int) -> bool:
    """The whole satellite, not one of its signals: clock unavailable, off, or message bad."""
    return bool(hea & (HEA_CLOCK | HEA_NAV_BAD))


def hea_text(hea: int) -> str:
    """Readable health word. A signal with its bit set is abnormal: by the ICD 10 dB below
    nominal; the BeiDou-3 satellites, which do not send B2I, have the B2I bit set too."""
    if hea == HEA_OFF:
        return "failed or switched off"
    if hea == HEA_CLOCK:
        return "clock unavailable"
    if hea & HEA_CLOCK:
        return f"reserved code {hea:09b}"
    weak = [n for bit, n in HEA_SIGNALS if hea & bit]
    parts = [" and ".join(weak) + " abnormal"] if weak else []
    if hea & HEA_NAV_BAD:
        parts.append("message invalid")
    return ", ".join(parts) or ("normal" if not hea else f"normal (reserved bits {hea:09b})")


def hea_summary(hea: Dict[int, int]) -> str:
    """One line: the satellites grouped by their health."""
    groups: Dict[str, List[str]] = {}
    for sv, v in sorted(hea.items()):
        groups.setdefault(hea_text(v), []).append(f"C{sv:02d}")
    return "; ".join(f"{t}: {' '.join(s)}" for t, s in groups.items())


def health_words(subframes, pages=(7, 8, 24), almanac_pages=None) -> Dict[int, int]:
    """{satellite: health word} from the health pages of subframe 5 (D1: 7, 8, 24; D2: 35, 36,
    116). Only subframes without a corrected bit: the BCH code cannot tell two errors from one,
    and a wrong health word would go unnoticed. Satellites from 31 on only if the almanac pages
    announce them (AmEpID = 3)."""
    almanac_pages = almanac_pages or (lambda s: s.fra_id == 4 or s.fields["pnum"] <= 6)
    expanded = any(s.fields.get("am_id") == 3 for s in subframes if s.fra_id in (4, 5)
                   and "sqrt_a" in s.fields and almanac_pages(s))
    out: Dict[int, int] = {}
    for s in subframes:
        page = s.fields.get("pnum")
        if s.fra_id != 5 or page not in pages or s.fixed:
            continue
        shift = 0
        if page == pages[2]:
            if not expanded or s.fields.get("am_id") not in (1, 2, 3):
                continue
            shift = 13 * (int(s.fields["am_id"]) - 1)
        out.update({int(k[3:]) + shift: int(v) for k, v in s.fields.items()
                    if k.startswith("hea") and int(k[3:]) + shift <= 63})
    return out


# --------------------------------------------------------------------------- decoding
@dataclass
class D1Subframe:
    bit: int                       # index of the first preamble bit in the bit stream
    period: int                    # code period of that bit
    sample: float
    inverted: bool
    fra_id: int
    sow: int
    fixed: int                     # corrected bits
    fields: Dict[str, float]


@dataclass
class D1Channel:
    """Result of step 3 for one B1I satellite (D1 message)."""
    prn: int
    bits: int = 0
    subframes: List[D1Subframe] = field(default_factory=list)
    ephemeris: Optional[dict] = None
    iono: Optional[dict] = None    # Klobuchar α0–α3, β0–β3 (BDS variant)
    utc: Optional[dict] = None
    almanac: Dict[int, dict] = field(default_factory=dict)
    hea: Dict[int, int] = field(default_factory=dict)   # health words by satellite
    week: Optional[int] = None     # BDT week
    note: str = ""
    system: str = "b1i"

    def time_mark(self) -> Optional[dict]:
        """Code period ↔ transmit time as GPS second of week (start of a subframe;
        D2: the SOW belongs to subframe 1 of each frame)."""
        geo = b1i.is_geo(self.prn)
        for s in self.subframes:
            if geo and s.fra_id != 1:
                continue
            return {"sample": s.sample, "tow_s": (s.sow + BDT_GPS_S) % 604800.0,
                    "period": s.period}
        return None

    def as_dict(self) -> dict:
        return {"prn": self.prn, "system": self.system, "bits": self.bits,
                "subframes": [{"period": s.period, "fra_id": s.fra_id, "sow": s.sow,
                               "fixed": s.fixed, "pnum": s.fields.get("pnum")}
                              for s in self.subframes],
                "week": self.week, "time_mark": self.time_mark(),
                "ephemeris": self.ephemeris, "iono": self.iono, "utc": self.utc,
                "almanac": self.almanac, "hea": self.hea,
                "note": self.note}


def find_subframes(signs: np.ndarray, periods: np.ndarray, samples: np.ndarray
                   ) -> List[D1Subframe]:
    """Preamble search in the hard bits; a subframe counts if the preamble
    repeats 300 bits later or its FraID/SOW are consistent."""
    hard = (signs < 0).astype(np.int8)            # logic 1 → −1 (NH wiped)
    n = len(hard)
    out: List[D1Subframe] = []
    pre = PREAMBLE
    for inv in (False, True):
        h = 1 - hard if inv else hard
        cand = [i for i in range(n - SUBFRAME_BITS + 1) if np.array_equal(h[i:i + 11], pre)]
        for i in cand:
            info, fixed = decode_subframe(h[i:i + SUBFRAME_BITS])
            head = read_fields(info, _HEAD)
            if not 1 <= head["fra_id"] <= 5 or head["sow"] >= 604800 or head["sow"] % 6:
                continue
            # confirmation: the next (or previous) preamble 300 bits away
            nxt = i + SUBFRAME_BITS
            prv = i - SUBFRAME_BITS
            ok = (nxt + 11 <= n and np.array_equal(h[nxt:nxt + 11], pre)) or \
                 (prv >= 0 and np.array_equal(h[prv:prv + 11], pre))
            if not ok:
                continue
            pnum = read_fields(info, PAGE_HEAD)["pnum"] if head["fra_id"] >= 4 else 0
            f = read_fields(info, page_table(head["fra_id"], pnum))
            out.append(D1Subframe(i, int(periods[i]), float(samples[i]), inv,
                                  head["fra_id"], head["sow"], fixed, f))
    out.sort(key=lambda s: s.bit)
    # one polarity only: the one with more consistent subframes
    if out:
        good = max((False, True), key=lambda v: sum(s.inverted == v for s in out))
        out = [s for s in out if s.inverted == good]
    # SOW must advance by 6 s per 300 bits
    if len(out) > 1:
        ref = max(out, key=lambda s: sum(
            (t.sow - s.sow) % 604800 == (t.bit - s.bit) // 50 for t in out))
        out = [s for s in out if (s.sow - ref.sow) % 604800 == ((s.bit - ref.bit) // 50) % 604800]
    return out


def _assemble(ch: D1Channel) -> None:
    if b1i.is_geo(ch.prn):                         # D2 (GEO) – beta
        from . import d2nav
        d2nav.assemble(ch)
        return
    by_sow = {s.sow: s for s in ch.subframes}
    for s in ch.subframes:
        if s.fra_id == 1 and s.sow + 6 in by_sow and s.sow + 12 in by_sow:
            s2, s3 = by_sow[s.sow + 6], by_sow[s.sow + 12]
            if s2.fra_id != 2 or s3.fra_id != 3:
                continue
            f1, f2, f3 = s.fields, s2.fields, s3.fields
            e = {k: f2[k] for k in ("delta_n", "cuc", "m0", "e", "cus", "crc", "crs", "sqrt_a")}
            e.update({k: f3[k] for k in ("i0", "cic", "omega_dot", "cis", "idot", "omega0",
                                         "omega")})
            e["toe"] = float((int(f2["toe_msb"]) << 15 | int(f3["toe_lsb"])) * 8)
            e.update(toc=float(f1["toc"]), af0=f1["af0"], af1=f1["af1"], af2=f1["af2"],
                     tgd=f1["tgd1"], tgd1=f1["tgd1"], tgd2=f1["tgd2"], iode=int(f1["aode"]),
                     iodc=int(f1["aodc"]), urai=int(f1["urai"]), health=int(f1["sat_h1"]),
                     wn_bdt=int(f1["wn"]), week=int(f1["wn"]) + BDT_WEEK_OFFSET,
                     mu=MU_BDS, system="b1i", prn=ch.prn, geo=b1i.is_geo(ch.prn))
            ch.ephemeris = e
            ch.week = int(f1["wn"])
            ch.iono = {k: f1[k] for k in ("alpha0", "alpha1", "alpha2", "alpha3",
                                          "beta0", "beta1", "beta2", "beta3")}
    if ch.week is None:
        w = next((s.fields["wn"] for s in ch.subframes if s.fra_id == 1), None)
        ch.week = None if w is None else int(w)
    ch.hea = health_words(ch.subframes)
    am_ep = any(s.fields.get("am_id") == 3 for s in ch.subframes
                if s.fra_id == 4 or (s.fra_id == 5 and s.fields.get("pnum", 0) <= 6))
    for s in ch.subframes:
        f = s.fields
        if s.fra_id == 5 and f.get("pnum") == 10:
            ch.utc = {k: f[k] for k in ("dt_ls", "dt_lsf", "wn_lsf", "a0_utc", "a1_utc", "dn")}
        if "sqrt_a" not in f or s.fra_id not in (4, 5):
            continue
        p = int(f["pnum"])
        if s.fra_id == 4:
            sv = p
        elif p <= 6:
            sv = 24 + p
        elif 11 <= p <= 23 and am_ep and f["am_id"] in (1, 2, 3):
            sv = {1: 31, 2: 44, 3: 57}[int(f["am_id"])] + p - 11
        else:
            continue
        if not 1 <= sv <= 63 or f["sqrt_a"] < 1000:
            continue
        ch.almanac[sv] = {
            "system": "b1i", "prn": sv, "source": "d1", "week": None, "toa": f["toa"],
            "sqrt_a": f["sqrt_a"], "e": f["e"],
            "i0": (0.0 if b1i.is_geo(sv) else 0.30 * PI) + f["delta_i"],
            "omega0": f["omega0"], "omega_dot": f["omega_dot"], "omega": f["omega"],
            "m0": f["m0"], "af0": f["af0"], "af1": f["af1"],
            "health": int(hea_unusable(ch.hea.get(sv, 0)))}
    if not ch.subframes:
        ch.note = f"no subframe found in {ch.bits} bits"
    elif ch.ephemeris is None:
        have = sorted({s.fra_id for s in ch.subframes})
        ch.note = f"subframes {have} – no complete ephemeris (1+2+3 of one frame)"
    else:
        ch.note = "ephemeris complete"


def as_system(ch: D1Channel, system: str) -> D1Channel:
    """The same D1/D2 message received on another signal (stages 19 and 22: B3I, B2I): its
    system name; on B3I the clock needs no group delay (a0 refers to B3I), on B2I T_GD2."""
    ch.system = system
    if system == "b3i" and ch.ephemeris is not None:
        ch.ephemeris = dict(ch.ephemeris, system="b3i", tgd=0.0)
    if system == "b2i" and ch.ephemeris is not None:
        ch.ephemeris = dict(ch.ephemeris, system="b2i", tgd=ch.ephemeris["tgd2"])
    return ch


def decode_track(tr) -> D1Channel:
    system = getattr(tr, "system", "b1i") or "b1i"
    if system in ("b3i", "b2i"):
        return as_system(_decode_track(tr), system)
    return _decode_track(tr)


def _decode_track(tr) -> D1Channel:
    if b1i.is_geo(tr.prn):                         # D2 (GEO) – beta
        from . import d2nav
        return d2nav.decode_track(tr)
    from .navigation import bits_from_track
    bs = bits_from_track(tr)
    ch = D1Channel(prn=tr.prn, bits=len(bs.soft))
    if len(bs.soft) >= SUBFRAME_BITS + 11:
        use = bs.valid if hasattr(bs, "valid") else np.ones(len(bs.soft), bool)
        soft = np.where(use, bs.soft, 0.0)
        ch.subframes = find_subframes(soft, bs.period, bs.sample)
    _assemble(ch)
    return ch


def decode(tracks) -> List[D1Channel]:
    return [decode_track(tr) for tr in tracks]


# --------------------------------------------------------------------------- orbit, clock
def satellite_position(eph: dict, t_bdt: float) -> np.ndarray:
    """ECEF (BDCS ≈ WGS 84) at BDT second of week t_bdt (ICD table 5-11, incl. GEO)."""
    from .navigation import _time_diff
    a = eph["sqrt_a"] ** 2
    tk = _time_diff(t_bdt, eph["toe"])
    n = math.sqrt(MU_BDS / a ** 3) + eph["delta_n"]
    m = eph["m0"] + n * tk
    e = eph["e"]
    ek = m
    for _ in range(30):
        new = m + e * math.sin(ek)
        if abs(new - ek) < 1e-13:
            ek = new
            break
        ek = new
    v = math.atan2(math.sqrt(1 - e * e) * math.sin(ek), math.cos(ek) - e)
    phi = v + eph["omega"]
    s2, c2 = math.sin(2 * phi), math.cos(2 * phi)
    u = phi + eph["cus"] * s2 + eph["cuc"] * c2
    r = a * (1 - e * math.cos(ek)) + eph["crs"] * s2 + eph["crc"] * c2
    i = eph["i0"] + eph["idot"] * tk + eph["cis"] * s2 + eph["cic"] * c2
    x, y = r * math.cos(u), r * math.sin(u)
    if eph.get("geo"):
        om = eph["omega0"] + eph["omega_dot"] * tk - OMEGA_E_BDS * eph["toe"]
        g = np.array([x * math.cos(om) - y * math.cos(i) * math.sin(om),
                      x * math.sin(om) + y * math.cos(i) * math.cos(om), y * math.sin(i)])
        f = math.radians(-5.0)
        rx = np.array([[1, 0, 0], [0, math.cos(f), math.sin(f)], [0, -math.sin(f), math.cos(f)]])
        z = OMEGA_E_BDS * tk
        rz = np.array([[math.cos(z), math.sin(z), 0], [-math.sin(z), math.cos(z), 0], [0, 0, 1]])
        return rz @ rx @ g
    om = eph["omega0"] + (eph["omega_dot"] - OMEGA_E_BDS) * tk - OMEGA_E_BDS * eph["toe"]
    return np.array([x * math.cos(om) - y * math.cos(i) * math.sin(om),
                     x * math.sin(om) + y * math.cos(i) * math.cos(om), y * math.sin(i)])


def clock_correction(eph: dict, t_bdt: float, with_tgd: bool = True) -> float:
    """Δt_SV for single-frequency B1I or B2I [s] (ICD 5.2.4.9/10): a0 refers to B3I,
    B1I users subtract TGD1, B2I users TGD2."""
    from .navigation import _time_diff
    dt = _time_diff(t_bdt, eph["toc"])
    a = eph["sqrt_a"] ** 2
    n = math.sqrt(MU_BDS / a ** 3) + eph["delta_n"]
    m = eph["m0"] + n * _time_diff(t_bdt, eph["toe"])
    ek = m
    for _ in range(30):
        ek = m + eph["e"] * math.sin(ek)
    d = eph["af0"] + eph["af1"] * dt + eph["af2"] * dt * dt
    d += F_REL * eph["e"] * eph["sqrt_a"] * math.sin(ek)
    if not with_tgd:
        return d
    return d - eph["tgd2" if eph.get("system") == "b2i" else "tgd1"]


def klobuchar(iono: dict, lat: float, lon: float, az: float, el: float, t_bdt: float) -> float:
    """BeiDou Klobuchar model (ICD 5.2.4.7): delay on B1I [s]. Angles in degrees."""
    re_, h = 6378.0, 375.0
    e_, a_ = math.radians(el), math.radians(az)
    psi = PI / 2 - e_ - math.asin(re_ / (re_ + h) * math.cos(e_))
    pu, lu = math.radians(lat), math.radians(lon)
    pm = math.asin(math.sin(pu) * math.cos(psi) + math.cos(pu) * math.sin(psi) * math.cos(a_))
    lm = lu + math.asin(math.sin(psi) * math.sin(a_) / math.cos(pm))
    t = (t_bdt + lm * 43200.0 / PI) % 86400.0
    x = pm / PI
    a2 = max(sum(iono[f"alpha{n}"] * abs(x) ** n for n in range(4)), 0.0)
    a4 = sum(iono[f"beta{n}"] * abs(x) ** n for n in range(4))
    a4 = min(max(a4, 72000.0), 172800.0)
    iz = 5e-9 + a2 * math.cos(2 * PI * (t - 50400.0) / a4) if abs(t - 50400.0) < a4 / 4 \
        else 5e-9
    return iz / math.sqrt(1 - (re_ / (re_ + h) * math.cos(e_)) ** 2)


# --------------------------------------------------------------------------- encoder (tests)
def position_ephemeris(eph: dict, prn: int) -> dict:
    """Ephemeris with the keys the common position needs (GPS names, system b1i)."""
    e = dict(eph)
    e.update(tgd=eph["tgd1"], week=int(eph["wn"]) + BDT_WEEK_OFFSET, wn_bdt=int(eph["wn"]),
             mu=MU_BDS, system="b1i", prn=prn, geo=b1i.is_geo(prn))
    return e


def example_ephemeris(prn: int, toe: float, wn_bdt: int) -> dict:
    """Plausible MEO ephemeris for synthetic B1I signals."""
    k = prn % 24
    return {"delta_n": 3.9e-9, "cuc": -1e-6, "m0": -PI + (2 * PI / 24) * k * 7 % (2 * PI),
            "e": 0.0006 + 1e-5 * k, "cus": 5e-6, "crc": 180.0, "crs": 20.0,
            "sqrt_a": math.sqrt(27906100.0 + 300.0 * k), "toe": toe, "i0": 0.96 + 0.002 * (k % 5),
            "cic": -2e-8, "omega_dot": -6.7e-9, "cis": 1e-8, "idot": 1e-10,
            "omega0": -PI + (2 * PI / 3) * (k % 3) + 0.1, "omega": 0.3 + 0.05 * k,
            "toc": toe, "af0": 2e-4 + 1e-5 * k, "af1": 1e-12, "af2": 0.0, "tgd1": 3e-9,
            "tgd2": -1e-9, "aode": 1, "aodc": 1, "urai": 0, "sat_h1": 0, "wn": wn_bdt}


EXAMPLE_IONO = {"alpha0": 1.1e-8, "alpha1": 1.5e-8, "alpha2": -6e-8, "alpha3": -6e-8,
                "beta0": 90112.0, "beta1": 98304.0, "beta2": -65536.0, "beta3": -327680.0}


def subframe_info(eph: dict, prn: int, sow: int, iono: Optional[dict] = None,
                  hea: Optional[Dict[int, int]] = None) -> List[int]:
    """Information bits of the subframe that starts at BDT second sow. hea: health words by
    satellite (31–43 on page 24)."""
    fra = sow // 6 % 5 + 1
    head = {"pre": 0b11100010010, "fra_id": fra, "sow": sow}
    if fra == 1:
        v = dict(eph, **(iono or EXAMPLE_IONO), **head)
        return write_fields(v, SF1)
    if fra == 2:
        v = dict(eph, toe_msb=int(eph["toe"] / 8) >> 15, **head)
        return write_fields(v, SF2)
    if fra == 3:
        v = dict(eph, toe_lsb=int(eph["toe"] / 8) & 0x7FFF, **head)
        return write_fields(v, SF3)
    page = sow // 30 % 24 + 1
    if fra == 5 and page == 10:
        return write_fields(dict(head, pnum=10, dt_ls=4, dt_lsf=4, wn_lsf=0, a0_utc=0.0,
                                 a1_utc=0.0, dn=0), UTC_PAGE)
    if hea and (fra == 4 or page <= 6):            # an almanac page: announces satellites 31 on
        return write_fields(dict(head, pnum=page, am_id=3), ALMANAC)
    if hea and page in (7, 8, 24):
        return write_fields(dict(head, pnum=page, am_id=1,
                                 **{f"hea{k}": v for k, v in hea.items()}), page_table(5, page))
    return write_fields(dict(head, pnum=page), PAGE_HEAD)


def encode_bits(eph: dict, prn: int, sow_start: int, n_bits: int,
                hea: Optional[Dict[int, int]] = None) -> np.ndarray:
    """D1 bits (0/1) from the start of the subframe at sow_start (multiple of 6)."""
    out, sow = [], int(sow_start)
    while sum(map(len, out)) < n_bits:
        out.append(encode_subframe(subframe_info(eph, prn, sow, hea=hea)))
        sow = (sow + 6) % 604800
    return np.concatenate(out)[:n_bits]
