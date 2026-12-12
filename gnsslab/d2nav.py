"""BeiDou D2 navigation message of the GEO satellites on B1I – BETA, UNTESTED.

**Beta, untested with real signals.** From Central Europe no BeiDou GEO is
received (only C05 reaches about 14° elevation); the decoder is checked only
against the encoder below and synthetic signals. Users in Asia and the
Pacific, where the GEOs stand high, are the ones who can confirm it.

D2 (BDS-SIS-ICD-B1I-3.0, 5.3): 500 bit/s, one bit = 2 code periods, no
Neumann-Hoffman code. Subframe = 300 bits (0.6 s) with the same word
structure, preamble and BCH(15,11) coding as D1 (gnsslab/d1nav.py); frame =
5 subframes (3 s). Subframe 1 carries the basic navigation information of
the satellite in 10 pages, one page per frame, so a complete set takes
30 s. Subframes 2–4 (integrity and differential corrections for the
service area around China) and subframe 5 (almanac, time parameters) are
not evaluated here – the UTC parameters come from the other systems.

The information stream of a subframe-1 page is the D1 header (preamble,
Rev, FraID, SOW – 38 bits) followed by the page number Pnum1 (4 bits) and
the fields below, one after the other; long fields are split over two
pages (MSB part at the end of one page, LSB part at the start of the
next). This layout follows the ICD figures for D2 subframe 1 as they are
used in common open-source receivers; it has not been compared with a
real D2 transmission. Assumption: the SOW of a subframe-1 page is the
start of its frame (a multiple of 3 s) – only subframe 1 is used for the
time mark.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence

import numpy as np

from . import b1i
from .d1nav import (_HEAD, BDT_WEEK_OFFSET, INFO_BITS, MU_BDS, PI, PREAMBLE, SUBFRAME_BITS,
                    D1Channel, D1Subframe, decode_subframe, encode_subframe, read_fields,
                    write_fields)

BETA_NOTE = "D2 decoder (GEO) is beta – untested with real signals"
BIT_PERIODS = 2                    # code periods per D2 bit
BIT_RATE = 500
FRAME_S = 3
PAGES = 10

D2_HEAD = _HEAD + [("pnum", 4, False, 1)]
_P = 2.0 ** -31 * PI
# fields of subframe 1 per page (name, bits, signed, scale); "…_msb"/"…_lsb" are
# the two parts of a split field, combined in _assemble
SF1_PAGES: Dict[int, list] = {
    1: [("sat_h1", 1, False, 1), ("aodc", 5, False, 1), ("urai", 4, False, 1),
        ("wn", 13, False, 1), ("toc", 17, False, 8), ("tgd1", 10, True, 1e-10),
        ("tgd2", 10, True, 1e-10)],
    2: [("alpha0", 8, True, 2.0 ** -30), ("alpha1", 8, True, 2.0 ** -27),
        ("alpha2", 8, True, 2.0 ** -24), ("alpha3", 8, True, 2.0 ** -24),
        ("beta0", 8, True, 2.0 ** 11), ("beta1", 8, True, 2.0 ** 14),
        ("beta2", 8, True, 2.0 ** 16), ("beta3", 8, True, 2.0 ** 16)],
    3: [("rev3", 38, False, 1), ("af0", 24, True, 2.0 ** -33), ("af1_msb", 4, False, 1)],
    4: [("af1_lsb", 18, False, 1), ("af2", 11, True, 2.0 ** -66), ("aode", 5, False, 1),
        ("delta_n", 16, True, 2.0 ** -43 * PI), ("cuc_msb", 14, False, 1)],
    5: [("cuc_lsb", 4, False, 1), ("m0", 32, True, _P), ("cus", 18, True, 2.0 ** -31),
        ("e_msb", 10, False, 1)],
    6: [("e_lsb", 22, False, 1), ("sqrt_a", 32, False, 2.0 ** -19), ("cic_msb", 10, False, 1)],
    7: [("cic_lsb", 8, False, 1), ("cis", 18, True, 2.0 ** -31), ("toe", 17, False, 8),
        ("i0_msb", 21, False, 1)],
    8: [("i0_lsb", 11, False, 1), ("crc", 18, True, 2.0 ** -6), ("crs", 18, True, 2.0 ** -6),
        ("omega_dot_msb", 19, False, 1)],
    9: [("omega_dot_lsb", 5, False, 1), ("omega0", 32, True, _P), ("omega_msb", 27, False, 1)],
    10: [("omega_lsb", 5, False, 1), ("idot", 14, True, 2.0 ** -43 * PI)],
}
# split fields: name → (bits MSB part, bits LSB part, signed, scale)
SPLIT = {"af1": (4, 18, True, 2.0 ** -50), "cuc": (14, 4, True, 2.0 ** -31),
         "e": (10, 22, False, 2.0 ** -33), "cic": (10, 8, True, 2.0 ** -31),
         "i0": (21, 11, True, _P), "omega_dot": (19, 5, True, 2.0 ** -43 * PI),
         "omega": (27, 5, True, _P)}

for _p, _t in SF1_PAGES.items():
    assert sum(f[1] for f in D2_HEAD + _t) <= INFO_BITS, _p


def page_table(pnum: int) -> list:
    return D2_HEAD + SF1_PAGES.get(pnum, [])


def _join(f: Dict[str, float], name: str) -> float:
    nm, nl, signed, scale = SPLIT[name]
    v = int(f[name + "_msb"]) << nl | int(f[name + "_lsb"])
    n = nm + nl
    if signed and v >> (n - 1):
        v -= 1 << n
    return v * scale


def _split(value: float, name: str) -> Dict[str, int]:
    nm, nl, signed, scale = SPLIT[name]
    n = nm + nl
    v = int(round(value / scale))
    lo, hi = (-(1 << (n - 1)), (1 << (n - 1)) - 1) if signed else (0, (1 << n) - 1)
    v = min(max(v, lo), hi) & ((1 << n) - 1)
    return {name + "_msb": v >> nl, name + "_lsb": v & ((1 << nl) - 1)}


# --------------------------------------------------------------------------- bits, subframes
def bits_from_track(tr):
    """Prompt I of a B1I GEO track summed over 2 code periods (one D2 bit)."""
    from .navigation import BitStream
    from .tracking import MODE_PLL
    d = tr.data
    n = len(d["ip"])
    if tr.bit_boundary is None or n < BIT_PERIODS:
        empty = np.zeros(0)
        return BitStream(tr.prn, empty, empty, empty.astype(np.int64), empty.astype(bool))
    pll = d["mode"] == MODE_PLL
    first = int(np.argmax(pll)) if pll.any() else n
    k0 = first + ((tr.bit_boundary - first) % BIT_PERIODS)
    nb = (n - k0) // BIT_PERIODS
    sl = slice(k0, k0 + nb * BIT_PERIODS)
    ip = d["ip"][sl].astype(np.float64).reshape(nb, BIT_PERIODS)
    ok = pll[sl].reshape(nb, BIT_PERIODS).all(axis=1)
    per = k0 + BIT_PERIODS * np.arange(nb)
    return BitStream(tr.prn, ip.sum(axis=1), d["sample"][per].astype(np.float64), per, ok)


def find_subframes(signs: np.ndarray, periods: np.ndarray, samples: np.ndarray
                   ) -> List[D1Subframe]:
    """Subframe-1 pages in the hard bits: preamble, FraID 1, SOW a multiple of
    3 s, Pnum 1–10, the next or previous preamble 300 bits away, and the SOW
    advancing by 3 s per 1500 bits."""
    hard = (signs < 0).astype(np.int8)
    n = len(hard)
    out: List[D1Subframe] = []
    for inv in (False, True):
        h = 1 - hard if inv else hard
        hits = np.flatnonzero((np.lib.stride_tricks.sliding_window_view(h, 11)
                               == PREAMBLE).all(axis=1)) if n >= 11 else []
        for i in hits:
            i = int(i)
            if i > n - SUBFRAME_BITS:
                continue
            nxt, prv = i + SUBFRAME_BITS, i - SUBFRAME_BITS
            if not ((nxt + 11 <= n and np.array_equal(h[nxt:nxt + 11], PREAMBLE)) or
                    (prv >= 0 and np.array_equal(h[prv:prv + 11], PREAMBLE))):
                continue
            info, fixed = decode_subframe(h[i:i + SUBFRAME_BITS])
            head = read_fields(info, D2_HEAD)
            if head["fra_id"] != 1 or head["sow"] >= 604800 or head["sow"] % FRAME_S \
                    or not 1 <= head["pnum"] <= PAGES:
                continue
            f = read_fields(info, page_table(int(head["pnum"])))
            out.append(D1Subframe(i, int(periods[i]), float(samples[i]), inv, 1,
                                  int(head["sow"]), fixed, f))
    out.sort(key=lambda s: s.bit)
    if out:
        good = max((False, True), key=lambda v: sum(s.inverted == v for s in out))
        out = [s for s in out if s.inverted == good]
    per_frame = BIT_RATE * FRAME_S
    if len(out) > 1:
        ref = max(out, key=lambda s: sum(
            (t.sow - s.sow) % 604800 == FRAME_S * ((t.bit - s.bit) // per_frame) for t in out))
        out = [s for s in out
               if (s.sow - ref.sow) % 604800 == (FRAME_S * ((s.bit - ref.bit) // per_frame))
               % 604800 and (s.bit - ref.bit) % per_frame == 0]
    return out


def assemble(ch: D1Channel) -> None:
    """Ephemeris, clock and Klobuchar parameters from 10 consecutive frames
    (pages in any rotation, e.g. 3…10, 1, 2; the newest complete window)."""
    by_sow = {s.sow: s for s in ch.subframes}
    for s in sorted(ch.subframes, key=lambda x: -x.sow):
        pages = {}
        for k in range(PAGES):
            q = by_sow.get((s.sow - FRAME_S * k) % 604800)
            if q is None:
                break
            pages[int(q.fields["pnum"])] = q.fields
        if len(pages) < PAGES:
            continue
        f = {}
        for k in range(1, PAGES + 1):
            f.update(pages[k])
        e = {k: f[k] for k in ("delta_n", "m0", "cus", "sqrt_a", "cis", "crc", "crs",
                               "omega0", "idot", "af0", "af2")}
        for name in SPLIT:
            e[name] = _join(f, name)
        e.update(toe=float(f["toe"]), toc=float(f["toc"]), tgd=f["tgd1"], tgd1=f["tgd1"],
                 tgd2=f["tgd2"], iode=int(f["aode"]), iodc=int(f["aodc"]),
                 urai=int(f["urai"]), health=int(f["sat_h1"]), wn_bdt=int(f["wn"]),
                 week=int(f["wn"]) + BDT_WEEK_OFFSET, mu=MU_BDS, system="b1i", prn=ch.prn,
                 geo=True, nav="D2 (beta)")
        ch.ephemeris = e
        ch.week = int(f["wn"])
        ch.iono = {k: f[k] for k in ("alpha0", "alpha1", "alpha2", "alpha3",
                                     "beta0", "beta1", "beta2", "beta3")}
        break
    if ch.week is None:
        w = next((s.fields["wn"] for s in ch.subframes if s.fields.get("pnum") == 1), None)
        ch.week = None if w is None else int(w)
    if not ch.subframes:
        ch.note = f"D2 (beta): no subframe-1 page found in {ch.bits} bits"
    elif ch.ephemeris is None:
        have = sorted({int(s.fields["pnum"]) for s in ch.subframes})
        ch.note = f"D2 (beta): pages {have} of subframe 1 – a complete set takes 30 s"
    else:
        ch.note = "D2 (beta): ephemeris complete"


def decode_track(tr) -> D1Channel:
    bs = bits_from_track(tr)
    ch = D1Channel(prn=tr.prn, bits=len(bs.soft))
    if len(bs.soft) >= SUBFRAME_BITS + 11:
        soft = np.where(bs.valid, bs.soft, 0.0)
        ch.subframes = find_subframes(soft, bs.period, bs.sample)
    assemble(ch)
    return ch


# --------------------------------------------------------------------------- encoder (tests)
def page_info(eph: dict, sow: int, iono: Optional[dict] = None) -> List[int]:
    """Information bits of the subframe-1 page of the frame that starts at sow."""
    from .d1nav import EXAMPLE_IONO
    pnum = sow // FRAME_S % PAGES + 1
    v = dict(eph, **(iono or EXAMPLE_IONO), pre=0b11100010010, fra_id=1, sow=sow, pnum=pnum)
    for name in SPLIT:
        v.update(_split(eph[name], name))
    return write_fields(v, page_table(pnum))


def encode_bits(eph: dict, sow_start: int, n_bits: int, iono: Optional[dict] = None
                ) -> np.ndarray:
    """D2 bits (0/1) from the frame start sow_start (a multiple of 3 s). Subframes
    2–5 carry the header only (their content is not evaluated)."""
    out, sow = [], int(sow_start)
    while sum(map(len, out)) < n_bits:
        out.append(encode_subframe(page_info(eph, sow, iono)))
        for fra in range(2, 6):
            out.append(encode_subframe(write_fields(
                {"pre": 0b11100010010, "fra_id": fra, "sow": sow}, D2_HEAD)))
        sow = (sow + FRAME_S) % 604800
    return np.concatenate(out)[:n_bits]


# nominal longitudes of the BeiDou GEO slots [°E] (synthetic signals only)
GEO_LON = {1: 140.0, 2: 80.0, 3: 110.5, 4: 160.0, 5: 58.75,
           59: 144.5, 60: 140.0, 61: 80.0, 62: 110.5, 63: 160.0}


def example_ephemeris(prn: int, toe: float, wn_bdt: int, lon_deg: Optional[float] = None
                      ) -> dict:
    """Plausible GEO ephemeris (about geostationary at lon_deg, default: the
    PRN's slot) for synthetic signals."""
    if lon_deg is None:
        lon_deg = GEO_LON.get(prn, 140.0)
    from .d1nav import OMEGA_E_BDS
    # ICD GEO frame: the orbit is given in a frame tilted by +5° about x, so an
    # equatorial orbit has i0 = −5° there and its node on the x axis
    # (Ω0 = ωe·toe); the longitude is the argument of latitude (M0, ω = 0).
    e = {"delta_n": 0.0, "cuc": 1e-6, "m0": float(np.radians((lon_deg + 180.0) % 360.0 - 180.0)),
         "e": 0.0004, "cus": 2e-6, "crc": 100.0, "crs": -50.0, "sqrt_a": 6493.4, "toe": toe,
         "i0": -0.0873, "cic": 1e-8, "omega_dot": 0.0, "cis": -1e-8, "idot": 0.0, "omega": 0.0,
         "toc": toe, "af0": 1e-4, "af1": 1e-12, "af2": 0.0, "tgd1": 2e-9, "tgd2": -1e-9,
         "aode": 1, "aodc": 1, "urai": 0, "sat_h1": 0, "wn": wn_bdt}
    e["omega0"] = float((OMEGA_E_BDS * toe + np.pi) % (2 * np.pi) - np.pi)
    return e
