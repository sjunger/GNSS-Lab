"""Stage 10: Galileo F/NAV on E5a-I – pages, ephemeris, clock, encoder.

Source: Galileo OS SIS ICD, issue 2.1 (November 2023), sections 4.1, 4.2 and 5.1.

Pages. 25 bit/s, coded to 50 symbols/s. A page lasts 10 s = 500 symbols:

    sync 101101110000 (12 symbols, not coded) | 488 coded symbols

The 488 symbols are the 244 page bits, convolutionally coded (rate ½,
constraint length 7, 171/133 octal, the second output inverted – the code
of I/NAV) and block interleaved (written in 61 columns of 8, read out by
rows, ICD table 25). The page bits:

    type (6) | data (208) | CRC-24Q over type + data (24) | tail 000000

Every page is coded on its own (the tail brings the coder back to state 0).
The polarity of a tracked signal is unknown (Costas loop): the sync pattern
tells it.

Page types (tables 27–33): 1 clock (af0–af2 of the E1/E5a pair), SISA,
NeQuick coefficients, BGD(E1,E5a), E5a health, week and TOW; 2 and 3
ephemeris; 4 the rest of the ephemeris, GST–UTC and GST–GPS (GGTO), TOW;
5 and 6 almanacs. A subframe of 50 s carries the types 1, 2, 3, 4 and then
5 or 6, a frame of 600 s twelve subframes.

Time. The TOW of pages 1–4 is the Galileo system time (GST) at the start of
that page, i.e. at the first chip of the first sync symbol (5.1.2).

Clock of the single-frequency E5a user (ICD equation 18):
Δt_SV(E5a) = Δt_SV(E1,E5a) − (f_E1 / f_E5a)² · BGD(E1,E5a).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Collection, Dict, List, Optional, Sequence, Tuple

import numpy as np

from .inav import (GST_WEEK_OFFSET, MU_GALILEO, conv_encode, crc24q, viterbi)

SYNC = np.array([1, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0], dtype=np.uint8)
PAGE_SYMBOLS = 500
CODED = 488
COLS, ROWS = 61, 8               # block interleaver
PAGE_BITS = 244
PAGE_S = 10.0
SYMBOL_MS = 20
WEEK_S = 604800.0
F_E1, F_E5A = 1575.42e6, 1176.45e6
BGD_FACTOR = (F_E1 / F_E5A) ** 2      # 1.7933
PI = math.pi

# (name, bits, scale, signed) after the 6-bit page type; tables 28–33, scale
# factors from tables 60–76 of the ICD (the same as in I/NAV)
_S, _U = True, False
PAGES: Dict[int, Sequence[Tuple[str, int, float, bool]]] = {
    1: (("svid", 6, 1, _U), ("iodnav", 10, 1, _U), ("toc", 14, 60, _U),
        ("af0", 31, 2 ** -34, _S), ("af1", 21, 2 ** -46, _S), ("af2", 6, 2 ** -59, _S),
        ("sisa", 8, 1, _U), ("ai0", 11, 2 ** -2, _U), ("ai1", 11, 2 ** -8, _S),
        ("ai2", 14, 2 ** -15, _S), ("region", 5, 1, _U), ("bgd_e1e5a", 10, 2 ** -32, _S),
        ("e5a_hs", 2, 1, _U), ("wn", 12, 1, _U), ("tow", 20, 1, _U), ("e5a_dvs", 1, 1, _U),
        ("spare1", 26, 1, _U)),
    2: (("iodnav", 10, 1, _U), ("m0", 32, PI * 2 ** -31, _S),
        ("omega_dot", 24, PI * 2 ** -43, _S), ("e", 32, 2 ** -33, _U),
        ("sqrt_a", 32, 2 ** -19, _U), ("omega0", 32, PI * 2 ** -31, _S),
        ("idot", 14, PI * 2 ** -43, _S), ("wn", 12, 1, _U), ("tow", 20, 1, _U)),
    3: (("iodnav", 10, 1, _U), ("i0", 32, PI * 2 ** -31, _S), ("omega", 32, PI * 2 ** -31, _S),
        ("delta_n", 16, PI * 2 ** -43, _S), ("cuc", 16, 2 ** -29, _S),
        ("cus", 16, 2 ** -29, _S), ("crc", 16, 2 ** -5, _S), ("crs", 16, 2 ** -5, _S),
        ("toe", 14, 60, _U), ("wn", 12, 1, _U), ("tow", 20, 1, _U), ("spare3", 8, 1, _U)),
    4: (("iodnav", 10, 1, _U), ("cic", 16, 2 ** -29, _S), ("cis", 16, 2 ** -29, _S),
        ("a0", 32, 2 ** -30, _S), ("a1", 24, 2 ** -50, _S), ("dt_ls", 8, 1, _S),
        ("t0t", 8, 3600, _U), ("wn0t", 8, 1, _U), ("wn_lsf", 8, 1, _U), ("dn", 3, 1, _U),
        ("dt_lsf", 8, 1, _S), ("t0g", 8, 3600, _U), ("a0g", 16, 2 ** -35, _S),
        ("a1g", 12, 2 ** -51, _S), ("wn0g", 6, 1, _U), ("tow", 20, 1, _U),
        ("spare4", 5, 1, _U)),
    # almanacs: Ω0 of the second satellite is split over pages 5 and 6 (raw bits)
    5: (("ioda", 4, 1, _U), ("wna", 2, 1, _U), ("toa", 10, 600, _U), ("svid1", 6, 1, _U),
        ("dsqrt_a", 13, 2 ** -9, _S), ("e", 11, 2 ** -16, _U), ("omega", 16, PI * 2 ** -15, _S),
        ("delta_i", 11, PI * 2 ** -14, _S), ("omega0", 16, PI * 2 ** -15, _S),
        ("omega_dot", 11, PI * 2 ** -33, _S), ("m0", 16, PI * 2 ** -15, _S),
        ("af0", 16, 2 ** -19, _S), ("af1", 13, 2 ** -38, _S), ("e5a_hs", 2, 1, _U),
        ("svid2", 6, 1, _U), ("dsqrt_a_2", 13, 2 ** -9, _S), ("e_2", 11, 2 ** -16, _U),
        ("omega_2", 16, PI * 2 ** -15, _S), ("delta_i_2", 11, PI * 2 ** -14, _S),
        ("omega0_2_hi", 4, 1, _U)),
    6: (("ioda", 4, 1, _U), ("omega0_2_lo", 12, 1, _U), ("omega_dot_2", 11, PI * 2 ** -33, _S),
        ("m0_2", 16, PI * 2 ** -15, _S), ("af0_2", 16, 2 ** -19, _S),
        ("af1_2", 13, 2 ** -38, _S), ("e5a_hs_2", 2, 1, _U), ("svid3", 6, 1, _U),
        ("dsqrt_a_3", 13, 2 ** -9, _S), ("e_3", 11, 2 ** -16, _U),
        ("omega_3", 16, PI * 2 ** -15, _S), ("delta_i_3", 11, PI * 2 ** -14, _S),
        ("omega0_3", 16, PI * 2 ** -15, _S), ("omega_dot_3", 11, PI * 2 ** -33, _S),
        ("m0_3", 16, PI * 2 ** -15, _S), ("af0_3", 16, 2 ** -19, _S),
        ("af1_3", 13, 2 ** -38, _S), ("e5a_hs_3", 2, 1, _U), ("spare6", 3, 1, _U)),
}
for _t, _f in PAGES.items():
    assert 6 + sum(b for _, b, _, _ in _f) == 214, _t

NAMES = {1: "clock, iono, BGD, health, time", 2: "ephemeris 1/3", 3: "ephemeris 2/3",
         4: "ephemeris 3/3, UTC, GGTO", 5: "almanac (1)", 6: "almanac (2)", 63: "dummy"}


# ---------------------------------------------------------------------------
# bits, interleaver, pages
# ---------------------------------------------------------------------------
def _to_bits(value: int, n: int) -> List[int]:
    return [(value >> (n - 1 - i)) & 1 for i in range(n)]


def _uint(bits: Sequence[int], first: int, n: int) -> int:
    v = 0
    for b in bits[first:first + n]:
        v = (v << 1) | int(b)
    return v


def interleave(symbols: np.ndarray) -> np.ndarray:
    """Transmit order: written column by column into 8 × 61, read row by row."""
    return np.asarray(symbols).reshape(COLS, ROWS).T.reshape(-1)


def deinterleave(symbols: np.ndarray) -> np.ndarray:
    return np.asarray(symbols).reshape(ROWS, COLS).T.reshape(-1)


def page_bits(page_type: int, values: dict) -> np.ndarray:
    """The 244 page bits (type, data, CRC, tail) from field values."""
    bits = _to_bits(page_type, 6)
    for name, n, scale, signed in PAGES[page_type]:
        raw = int(round(values.get(name, 0) / scale))
        if signed:
            raw &= (1 << n) - 1
        bits += _to_bits(raw, n)
    bits += _to_bits(crc24q(bits), 24) + [0] * 6
    return np.array(bits, dtype=np.uint8)


def read_page(bits: Sequence[int]) -> Tuple[int, dict, bool]:
    """(page type, fields in physical units, CRC ok) of 244 decoded bits."""
    b = np.asarray(bits, dtype=np.uint8)
    pt = _uint(b, 0, 6)
    crc_ok = crc24q(b[:214]) == _uint(b, 214, 24)
    out: dict = {}
    p = 6
    for name, n, scale, signed in PAGES.get(pt, ()):
        raw = _uint(b, p, n)
        if signed and raw & (1 << (n - 1)):
            raw -= 1 << n
        out[name] = raw * scale
        p += n
    return pt, out, crc_ok


def page_symbols(bits244: np.ndarray) -> np.ndarray:
    """500 transmitted symbol bits of a page: sync + interleaved code."""
    return np.concatenate([SYNC, interleave(conv_encode(bits244))])


# ---------------------------------------------------------------------------
# decoder
# ---------------------------------------------------------------------------
@dataclass
class Page:
    symbol: int                     # index of the first sync symbol in the soft stream
    period: int                     # its code period (1 ms)
    sample: float
    page_type: int
    fields: dict
    crc_ok: bool
    quality: float
    tow_s: Optional[float] = None   # GST at the page start, once known


@dataclass
class FnavChannel:
    prn: int
    symbols: int = 0
    pages: List[Page] = field(default_factory=list)
    inverted: bool = False
    ephemeris: Optional[dict] = None
    iono: Optional[dict] = None     # NeQuick ai0–ai2, region flags
    utc: Optional[dict] = None
    ggto: Optional[dict] = None
    week: Optional[int] = None      # GST week
    quality: float = 0.0
    note: str = ""
    system: str = "e5a"
    almanac: Dict[int, dict] = field(default_factory=dict)

    def counts(self) -> Dict[int, int]:
        out: Dict[int, int] = {}
        for p in self.pages:
            if p.crc_ok:
                out[p.page_type] = out.get(p.page_type, 0) + 1
        return out

    def time_mark(self) -> Optional[dict]:
        """Code period ↔ GST second of week at a page start."""
        p = next((p for p in self.pages if p.crc_ok and p.tow_s is not None), None)
        if p is None:
            return None
        return {"period": p.period, "tow_s": p.tow_s, "sample": p.sample, "week": self.week}

    def as_dict(self) -> dict:
        return {"prn": self.prn, "system": "e5a", "symbols": self.symbols,
                "pages": [{"period": p.period, "type": p.page_type, "crc_ok": p.crc_ok,
                           "tow_s": p.tow_s} for p in self.pages],
                "counts": self.counts(), "week": self.week, "time_mark": self.time_mark(),
                "ephemeris": self.ephemeris, "iono": self.iono, "utc": self.utc,
                "ggto": self.ggto, "quality": self.quality, "note": self.note}


def soft_symbols(track) -> Tuple[np.ndarray, np.ndarray]:
    """20-ms soft symbols (sum of the prompt I over a symbol, CS20 already
    wiped) from the PLL part of a track, and the code period of each."""
    from .tracking import symbol_sums
    return symbol_sums(track, SYMBOL_MS)


def find_pages(soft: np.ndarray) -> List[Tuple[int, bool]]:
    """Page starts (symbol index, inverted): the sync pattern (hard decision,
    at most one symbol wrong) followed by a page with a valid CRC."""
    pat = 1.0 - 2.0 * SYNC
    out = []
    hard = np.sign(soft)
    for i in range(0, len(soft) - PAGE_SYMBOLS + 1):
        m = float(hard[i:i + SYNC.size] @ pat)
        if abs(m) < SYNC.size - 2:
            continue
        inv = m < 0
        s = -soft[i + SYNC.size:i + PAGE_SYMBOLS] if inv else soft[i + SYNC.size:i + PAGE_SYMBOLS]
        bits, _ = viterbi(deinterleave(s), PAGE_BITS)
        if read_page(bits)[2]:
            out.append((i, inv))
    return out


def decode_track(track, known: Collection[int] = ()) -> FnavChannel:
    """known: code periods (with k0) of pages decoded before; only new ones are looked for."""
    if known:
        from .tracking import next_block
        part = next_block(track, known, PAGE_SYMBOLS * SYMBOL_MS, SYMBOL_MS, SYNC.size * SYMBOL_MS)
        if part == []:
            return FnavChannel(prn=track.prn)
        if part is not None:
            ch = decode_track(part)
            if any(p.crc_ok for p in ch.pages):
                return ch
    soft, first = soft_symbols(track)
    ch = FnavChannel(prn=track.prn, symbols=len(soft))
    if len(soft) < PAGE_SYMBOLS + SYNC.size:
        ch.note = "too few symbols (a page takes 10 s)"
        return ch
    scale = float(np.median(np.abs(soft))) or 1.0
    soft = soft / scale
    k0 = getattr(track, "k0", 0)
    samples = np.asarray(track.data["sample"], dtype=np.float64)
    qs = []
    for i, inv in find_pages(soft):
        if np.any(np.diff(first[i:i + PAGE_SYMBOLS]) != SYMBOL_MS):
            continue                                # a gap inside the page
        s = soft[i + SYNC.size:i + PAGE_SYMBOLS]
        bits, q = viterbi(deinterleave(-s if inv else s), PAGE_BITS)
        pt, f, ok = read_page(bits)
        if pt == 1 and int(f.get("svid", track.prn)) != track.prn:
            continue
        ch.inverted = inv
        ch.pages.append(Page(i, int(first[i]) + k0, float(samples[first[i]]), pt, f, ok, q))
        qs.append(q)
    ch.quality = float(np.mean(qs)) if qs else 0.0
    _assign_time(ch)
    assemble(ch)
    return ch


def _assign_time(ch: FnavChannel) -> None:
    """TOW of pages 1–4 (GST at the page start), spread over all pages."""
    ref = next(((p.period, float(p.fields["tow"])) for p in ch.pages
                if p.crc_ok and p.page_type in (1, 2, 3, 4)), None)
    for p in ch.pages:
        if p.crc_ok and p.page_type in (1, 2, 3) and ch.week is None:
            ch.week = int(p.fields["wn"])
    if ref is None:
        return
    for p in ch.pages:
        p.tow_s = (ref[1] + (p.period - ref[0]) * 0.001) % WEEK_S


def assemble(ch: FnavChannel) -> None:
    """Ephemeris from pages 1–4 with the same IODnav; NeQuick, UTC, GGTO."""
    good = [p for p in ch.pages if p.crc_ok]
    by: Dict[Tuple[int, int], dict] = {}
    last: Dict[int, dict] = {}
    for p in good:
        last[p.page_type] = p.fields
        if p.page_type in (1, 2, 3, 4):
            by[(p.page_type, int(p.fields["iodnav"]))] = p.fields
    if 1 in last:
        ch.iono = {k: last[1][k] for k in ("ai0", "ai1", "ai2", "region")}
    if 4 in last:
        f4 = last[4]
        ch.utc = {k: f4[k] for k in ("a0", "a1", "dt_ls", "t0t", "wn0t", "wn_lsf", "dn",
                                     "dt_lsf")}
        ch.ggto = {k: f4[k] for k in ("a0g", "a1g", "t0g", "wn0g")}
    iods = [{i for (t, i) in by if t == pt} for pt in (1, 2, 3, 4)]
    common = set.intersection(*iods) if all(iods) else set()
    if common:
        iod = max(common)
        e: dict = {}
        for pt in (1, 2, 3, 4):
            e.update(by[(pt, iod)])
        e.pop("tow", None)
        e["tgd"] = BGD_FACTOR * e["bgd_e1e5a"]        # single-frequency E5a (equation 18)
        e["health"] = int(e["e5a_hs"]) | int(e["e5a_dvs"])
        e["mu"] = MU_GALILEO
        e["week"] = None if ch.week is None else ch.week + GST_WEEK_OFFSET
        e["system"] = "e5a"
        e["prn"] = ch.prn
        ch.ephemeris = e
    if not ch.pages:
        ch.note = "no page with a valid CRC"
    elif ch.ephemeris is not None:
        ch.note = "ephemeris complete"
    else:
        missing = [pt for pt, s in zip((1, 2, 3, 4), iods) if not s]
        ch.note = ("ephemeris incomplete, missing page " + ", ".join(map(str, missing))
                   if missing else "ephemeris: IODnav of pages 1–4 do not match")


def decode(tracks: Sequence) -> List[FnavChannel]:
    return [decode_track(tr) for tr in tracks]


# ---------------------------------------------------------------------------
# encoder for synthetic signals
# ---------------------------------------------------------------------------
SUBFRAME = (1, 2, 3, 4, 5)           # odd subframes; even ones end with type 6


def page_type_at(page: int) -> int:
    """Type of page number `page` (pages counted from the week start)."""
    j = page % 5
    if j < 4:
        return j + 1
    return 5 if (page // 5) % 2 == 0 else 6


def example_ephemeris(prn: int, toe: float, week_gst: int) -> dict:
    """The I/NAV example orbit (inav.example_ephemeris), quantised by the
    F/NAV fields, as the decoder delivers it."""
    from . import inav
    raw = inav.example_ephemeris(prn, toe, week_gst)
    raw.update(e5a_hs=0, e5a_dvs=0, svid=prn, wn=week_gst)
    e: dict = {}
    for pt in (1, 2, 3, 4):
        e.update(read_page(page_bits(pt, _values(pt, raw, 0.0, week_gst)))[1])
    e.pop("tow", None)
    e["tgd"] = BGD_FACTOR * e["bgd_e1e5a"]
    e["health"] = 0
    e["mu"] = MU_GALILEO
    e["week"] = week_gst + GST_WEEK_OFFSET
    e["system"] = "e5a"
    e["prn"] = prn
    return e


def _values(pt: int, eph: dict, tow: float, week_gst: int) -> dict:
    from . import inav
    v = dict(eph)
    v.update(inav.EXAMPLE_IONO)
    v.update(inav.EXAMPLE_UTC)
    v.update(inav.EXAMPLE_GGTO)
    v.update(tow=tow, wn=week_gst % 4096, wn0t=week_gst % 256, wn_lsf=week_gst % 256,
             wn0g=week_gst % 64, e5a_hs=0, e5a_dvs=0)
    return v


def encode_symbols(prn: int, week: int, tow_start: float, n_symbols: int
                   ) -> Tuple[np.ndarray, int]:
    """±1 symbols (bit 0 → +1) from the page in progress at GST tow_start,
    and the lead [ms]: time from that page's start to tow_start."""
    from .navigation import toe_for
    week_gst = week - GST_WEEK_OFFSET
    page = int(math.floor(tow_start / PAGE_S))
    lead = int(round((tow_start - page * PAGE_S) * 1000))
    from . import inav
    eph = inav.example_ephemeris(prn, toe_for(tow_start), week_gst)
    eph.update(svid=prn)
    out: List[np.ndarray] = []
    need = n_symbols + lead // SYMBOL_MS + 1
    while len(out) * PAGE_SYMBOLS < need:
        pt = page_type_at(page)
        tow = (page * PAGE_S) % WEEK_S
        out.append(page_symbols(page_bits(pt, _values(pt, eph, tow, week_gst))))
        page += 1
    sym = np.concatenate(out)
    return (1.0 - 2.0 * sym).astype(np.float32), lead
