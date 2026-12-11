"""Stage 6B, step 3 – Galileo I/NAV navigation message (E1-B).

From the symbols to the data, layer by layer:

1. **Page parts.** E1-B carries 250 symbols per second. Every second begins a
   page part: a 10-symbol synchronisation pattern 0101100000, then 240
   coded symbols.
2. **Deinterleaving.** The 240 symbols were written into a block of 8 rows ×
   30 columns and read out the other way. Undoing this spreads a burst of
   errors (a short fade) over the whole part, where the decoder can
   correct it.
3. **Viterbi decoding.** The data were encoded with a convolutional code of
   rate 1/2 and constraint length 7 (generators 171 and 133 octal, the
   second output inverted). Two symbols per bit give 120 bits. The last 6
   are zero ("tail") and bring the encoder back to its start state. The
   Viterbi decoder finds the most likely bit sequence and uses the soft
   symbol values, so it corrects many symbol errors.
4. **Pages.** An even part (1 s) and the following odd part (1 s) form a
   page. Together they carry a 128-bit word: 112 bits in the even part, 16
   in the odd part. The odd part also carries OSNMA data (40 bits) and a
   CRC-24Q over both parts.
5. **Words.** The first 6 bits give the word type:
   - 1–4: ephemeris and clock (one issue of data, IODnav);
   - 5: ionosphere, health, week and time of week;
   - 6: UTC;
   - 0: time;
   - 10: GPS–Galileo time offset.

Time: Galileo System Time (GST) counts seconds of week like GPS time, from a
week origin that matches GPS week 1024. The time of week (TOW) in words 0, 5
and 6 refers to the start of the even part of the page that carries the word.
Pages start at odd seconds of GST (checked against GPS time on a real
recording: both agree to the few ms of different signal travel time).

Field layout and scale factors follow the Galileo OS SIS ICD, section 4.3.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

SYMBOLS_PER_PART = 250
SYNC = np.array([0, 1, 0, 1, 1, 0, 0, 0, 0, 0], dtype=np.uint8)
ROWS, COLS = 8, 30                   # interleaver block
G1, G2 = 0o171, 0o133                # convolutional code, constraint length 7
MU_GALILEO = 3.986004418e14          # Earth's gravitational parameter (Galileo) [m³/s²]
GST_WEEK_OFFSET = 1024               # GST week 0 = GPS week 1024 (22 Aug 1999)

PI = math.pi

# (name, bits, scale, signed)
_W = Dict[int, Sequence[Tuple[str, int, float, bool]]]
WORDS: _W = {
    0: (("time_field", 2, 1, False), ("spare0", 88, 1, False), ("wn", 12, 1, False),
        ("tow", 20, 1, False)),
    1: (("iodnav", 10, 1, False), ("toe", 14, 60, False), ("m0", 32, PI * 2 ** -31, True),
        ("e", 32, 2 ** -33, False), ("sqrt_a", 32, 2 ** -19, False), ("res1", 2, 1, False)),
    2: (("iodnav", 10, 1, False), ("omega0", 32, PI * 2 ** -31, True),
        ("i0", 32, PI * 2 ** -31, True), ("omega", 32, PI * 2 ** -31, True),
        ("idot", 14, PI * 2 ** -43, True), ("res2", 2, 1, False)),
    3: (("iodnav", 10, 1, False), ("omega_dot", 24, PI * 2 ** -43, True),
        ("delta_n", 16, PI * 2 ** -43, True), ("cuc", 16, 2 ** -29, True),
        ("cus", 16, 2 ** -29, True), ("crc", 16, 2 ** -5, True), ("crs", 16, 2 ** -5, True),
        ("sisa", 8, 1, False)),
    4: (("iodnav", 10, 1, False), ("svid", 6, 1, False), ("cic", 16, 2 ** -29, True),
        ("cis", 16, 2 ** -29, True), ("toc", 14, 60, False), ("af0", 31, 2 ** -34, True),
        ("af1", 21, 2 ** -46, True), ("af2", 6, 2 ** -59, True), ("spare4", 2, 1, False)),
    5: (("ai0", 11, 2 ** -2, False), ("ai1", 11, 2 ** -8, True), ("ai2", 14, 2 ** -15, True),
        ("region", 5, 1, False), ("bgd_e1e5a", 10, 2 ** -32, True),
        ("bgd_e1e5b", 10, 2 ** -32, True), ("e5b_hs", 2, 1, False), ("e1b_hs", 2, 1, False),
        ("e5b_dvs", 1, 1, False), ("e1b_dvs", 1, 1, False), ("wn", 12, 1, False),
        ("tow", 20, 1, False), ("spare5", 23, 1, False)),
    6: (("a0", 32, 2 ** -30, True), ("a1", 24, 2 ** -50, True), ("dt_ls", 8, 1, True),
        ("t0t", 8, 3600, False), ("wn0t", 8, 1, False), ("wn_lsf", 8, 1, False),
        ("dn", 3, 1, False), ("dt_lsf", 8, 1, True), ("tow", 20, 1, False),
        ("spare6", 3, 1, False)),
    # almanac (Galileo OS SIS ICD 4.3.5): three satellites in words 7–10
    7: (("ioda", 4, 1, False), ("wna", 2, 1, False), ("toa", 10, 600, False),
        ("svid1", 6, 1, False), ("dsqrt_a", 13, 2 ** -9, True), ("e", 11, 2 ** -16, False),
        ("omega", 16, PI * 2 ** -15, True), ("delta_i", 11, PI * 2 ** -14, True),
        ("omega0", 16, PI * 2 ** -15, True), ("omega_dot", 11, PI * 2 ** -33, True),
        ("m0", 16, PI * 2 ** -15, True), ("spare7", 6, 1, False)),
    8: (("ioda", 4, 1, False), ("af0", 16, 2 ** -19, True), ("af1", 13, 2 ** -38, True),
        ("e5b_hs", 2, 1, False), ("e1b_hs", 2, 1, False), ("svid2", 6, 1, False),
        ("dsqrt_a_2", 13, 2 ** -9, True), ("e_2", 11, 2 ** -16, False),
        ("omega_2", 16, PI * 2 ** -15, True), ("delta_i_2", 11, PI * 2 ** -14, True),
        ("omega0_2", 16, PI * 2 ** -15, True), ("omega_dot_2", 11, PI * 2 ** -33, True),
        ("spare8", 1, 1, False)),
    9: (("ioda", 4, 1, False), ("wna", 2, 1, False), ("toa", 10, 600, False),
        ("m0_2", 16, PI * 2 ** -15, True), ("af0_2", 16, 2 ** -19, True),
        ("af1_2", 13, 2 ** -38, True), ("e5b_hs_2", 2, 1, False), ("e1b_hs_2", 2, 1, False),
        ("svid3", 6, 1, False), ("dsqrt_a_3", 13, 2 ** -9, True), ("e_3", 11, 2 ** -16, False),
        ("omega_3", 16, PI * 2 ** -15, True), ("delta_i_3", 11, PI * 2 ** -14, True)),
    10: (("ioda", 4, 1, False), ("omega0_3", 16, PI * 2 ** -15, True),
         ("omega_dot_3", 11, PI * 2 ** -33, True), ("m0_3", 16, PI * 2 ** -15, True),
         ("af0_3", 16, 2 ** -19, True), ("af1_3", 13, 2 ** -38, True),
         ("e5b_hs_3", 2, 1, False), ("e1b_hs_3", 2, 1, False),
         ("a0g", 16, 2 ** -35, True), ("a1g", 12, 2 ** -51, True), ("t0g", 8, 3600, False),
         ("wn0g", 6, 1, False)),
}
for _t, _f in WORDS.items():
    assert 6 + sum(b for _, b, _, _ in _f) == 128, _t


# ---------------------------------------------------------------------------
# CRC-24Q, convolutional code, interleaver
# ---------------------------------------------------------------------------
def crc24q(bits: Sequence[int]) -> int:
    """CRC-24Q (polynomial 0x1864CFB, initial value 0) over a bit sequence."""
    crc = 0
    for b in bits:
        crc ^= (int(b) & 1) << 23
        crc = ((crc << 1) ^ 0x1864CFB) & 0xFFFFFF if crc & 0x800000 else (crc << 1) & 0xFFFFFF
    return crc


def _parity(x: int) -> int:
    return bin(x).count("1") & 1


# transition tables: state = last 6 input bits (newest in the highest bit)
_NEXT = np.zeros((64, 2), dtype=np.int64)
_OUT = np.zeros((64, 2, 2), dtype=np.int8)      # output symbols as bits
for _s in range(64):
    for _b in (0, 1):
        reg = (_b << 6) | _s
        _NEXT[_s, _b] = reg >> 1
        _OUT[_s, _b] = (_parity(reg & G1), 1 - _parity(reg & G2))


def conv_encode(bits: Sequence[int]) -> np.ndarray:
    """Rate 1/2 encoding (start state 0): two symbol bits per data bit."""
    s = 0
    out = np.empty(2 * len(bits), dtype=np.uint8)
    for i, b in enumerate(bits):
        out[2 * i:2 * i + 2] = _OUT[s, int(b)]
        s = _NEXT[s, int(b)]
    return out


def viterbi(soft: np.ndarray, n_bits: int) -> Tuple[np.ndarray, float]:
    """Most likely bits for soft symbols (positive = bit 0), start and end in state 0.

    Every state d has two predecessors: 2m and 2m+1 with m = d mod 32, the
    input bit being d >> 5. Returns (bits, quality); quality is the metric of
    the winning path relative to the sum of |soft| (1 = all symbols agree).
    """
    exp = 1.0 - 2.0 * _OUT.astype(np.float64)                  # [state, bit, 2] as ±1
    d = np.arange(64)
    b = d >> 5
    p0, p1 = 2 * (d & 31), 2 * (d & 31) + 1
    e0, e1 = exp[p0, b], exp[p1, b]                             # [64, 2]
    metric = np.full(64, -1e18)
    metric[0] = 0.0
    choice = np.zeros((n_bits, 64), dtype=np.int8)              # 0: from p0, 1: from p1
    for i in range(n_bits):
        y = soft[2 * i:2 * i + 2]
        c0 = metric[p0] + e0 @ y
        c1 = metric[p1] + e1 @ y
        choice[i] = c1 > c0
        metric = np.where(c1 > c0, c1, c0)
    s = 0
    bits = np.zeros(n_bits, dtype=np.uint8)
    for i in range(n_bits - 1, -1, -1):
        bits[i] = s >> 5
        s = 2 * (s & 31) + int(choice[i, s])
    norm = float(np.abs(soft[:2 * n_bits]).sum()) or 1.0
    return bits, float(metric[0] / norm)


def interleave(symbols: np.ndarray) -> np.ndarray:
    """Transmit order: written column by column into 8 × 30, read row by row."""
    return symbols.reshape(COLS, ROWS).T.reshape(-1)


def deinterleave(symbols: np.ndarray) -> np.ndarray:
    return symbols.reshape(ROWS, COLS).T.reshape(-1)


# ---------------------------------------------------------------------------
# Words and pages
# ---------------------------------------------------------------------------
def _to_bits(value: int, n: int) -> List[int]:
    return [(value >> (n - 1 - i)) & 1 for i in range(n)]


def encode_word(word_type: int, values: dict) -> np.ndarray:
    """128-bit word from field values (physical units)."""
    bits = _to_bits(word_type, 6)
    for name, n, scale, signed in WORDS[word_type]:
        raw = int(round(values.get(name, 0) / scale))
        if signed:
            raw &= (1 << n) - 1
        bits += _to_bits(raw, n)
    return np.array(bits, dtype=np.uint8)


def decode_word(bits: Sequence[int]) -> Tuple[int, dict]:
    """(word type, field values in physical units); unknown types give {}."""
    b = np.asarray(bits, dtype=np.int64)
    wt = int(b[:6] @ (1 << np.arange(5, -1, -1)))
    if wt not in WORDS:
        return wt, {}
    out, p = {}, 6
    for name, n, scale, signed in WORDS[wt]:
        raw = 0
        for x in b[p:p + n]:
            raw = (raw << 1) | int(x)
        if signed and raw & (1 << (n - 1)):
            raw -= 1 << n
        out[name] = raw * scale
        p += n
    return wt, out


def page_parts(word: np.ndarray, osnma: int = 0) -> Tuple[np.ndarray, np.ndarray]:
    """Even and odd page part (120 bits each, with tail) for a 128-bit word."""
    even = np.concatenate([[0, 0], word[:112]]).astype(np.uint8)
    odd_head = np.concatenate([[1, 0], word[112:], _to_bits(osnma, 40), np.zeros(24, int)])
    crc = crc24q(np.concatenate([even, odd_head]))
    odd = np.concatenate([odd_head, _to_bits(crc, 24), np.zeros(8, int)]).astype(np.uint8)
    tail = np.zeros(6, dtype=np.uint8)
    return np.concatenate([even, tail]), np.concatenate([odd, tail])


def part_symbols(bits120: np.ndarray) -> np.ndarray:
    """250 transmitted symbol bits of a page part: sync + interleaved code."""
    return np.concatenate([SYNC, interleave(conv_encode(bits120))])


# ---------------------------------------------------------------------------
# Decoder
# ---------------------------------------------------------------------------
@dataclass
class Page:
    """A decoded page (even + odd part)."""
    period: int                     # code period at which the even part's sync begins
    sample: float                   # its sample
    word_type: int
    fields: dict
    crc_ok: bool
    quality: float                  # Viterbi quality (mean of both parts)
    osnma: int = 0
    tow_s: Optional[float] = None   # GST at the start of the even part, once known
    word: Optional[np.ndarray] = None   # the 128 word bits (for OSNMA, stage 6B step 6)

    def as_dict(self) -> dict:
        return {"period": self.period, "sample": self.sample, "word_type": self.word_type,
                "crc_ok": self.crc_ok, "quality": round(self.quality, 3),
                "tow_s": self.tow_s}


@dataclass
class InavChannel:
    """Result of step 3 for one Galileo satellite."""
    prn: int
    symbols: int
    parts: int = 0
    pages: List[Page] = field(default_factory=list)
    inverted: bool = False
    ephemeris: Optional[dict] = None
    iono: Optional[dict] = None
    utc: Optional[dict] = None
    ggto: Optional[dict] = None
    week: Optional[int] = None      # GST week (GPS week = GST week + 1024)
    note: str = ""
    system: str = "galileo"
    almanac: Dict[int, dict] = field(default_factory=dict)   # SVID → almanac (common form)

    @property
    def crc_errors(self) -> int:
        return sum(not p.crc_ok for p in self.pages)

    def time_mark(self) -> Optional[dict]:
        """Code period ↔ GST transmit time (start of an even part with known TOW)."""
        for p in self.pages:
            if p.crc_ok and p.tow_s is not None:
                return {"sample": p.sample, "tow_s": p.tow_s, "period": p.period}
        return None

    def as_dict(self) -> dict:
        return {"prn": self.prn, "system": "galileo", "symbols": self.symbols,
                "pages": [p.as_dict() for p in self.pages], "crc_errors": self.crc_errors,
                "inverted": self.inverted, "week": self.week, "time_mark": self.time_mark(),
                "ephemeris": self.ephemeris, "iono": self.iono, "utc": self.utc,
                "ggto": self.ggto, "almanac": self.almanac, "note": self.note}


def soft_symbols(track) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Soft E1-B symbols per code period (positive = bit 0) with period index
    and sample; only PLL mode, normalised by the median pilot amplitude."""
    from .tracking import MODE_PLL
    d = track.data
    ok = d["mode"] == MODE_PLL
    k = np.nonzero(ok)[0]
    if k.size == 0:
        return np.zeros(0), k, np.zeros(0)
    amp = float(np.median(np.abs(d["ip"][k]))) or 1.0
    return -d["id"][k].astype(np.float64) / amp, k, d["sample"][k]


def find_sync(soft: np.ndarray, k: np.ndarray) -> Optional[Tuple[int, bool]]:
    """Position (mod 250, in code periods) and polarity of the page-part sync."""
    if soft.size < SYMBOLS_PER_PART + SYNC.size:
        return None
    pattern = 1.0 - 2.0 * SYNC
    score = np.zeros(SYMBOLS_PER_PART)
    pos = {int(p): i for i, p in enumerate(k)}
    for off in range(SYMBOLS_PER_PART):
        tot = 0.0
        for start in range(int(k[0]) + (off - int(k[0])) % SYMBOLS_PER_PART,
                           int(k[-1]) - SYNC.size + 1, SYMBOLS_PER_PART):
            idx = [pos.get(start + j) for j in range(SYNC.size)]
            if None in idx:
                continue
            tot += float(soft[idx] @ pattern)
        score[off] = tot
    best = int(np.argmax(np.abs(score)))
    rest = np.delete(np.abs(score), best)
    # The repeated data words make wrong offsets correlate too, so the mean of
    # the others grows with the recording. Clearly ahead of the second best
    # is enough: every page is still checked by its CRC afterwards.
    if abs(score[best]) < min(3 * (rest.mean() + rest.std()), 1.5 * rest.max()) + 1e-12:
        return None
    return best, bool(score[best] < 0)


def decode_channel(track, crc_only: bool = True) -> InavChannel:
    """Complete step 3 for one Galileo tracking result."""
    soft, k, samples = soft_symbols(track)
    ch = InavChannel(prn=track.prn, symbols=int(soft.size))
    if soft.size == 0:
        ch.note = "no symbols (no PLL mode)"
        return ch
    sync = find_sync(soft, k)
    if sync is None:
        ch.note = f"no page synchronisation in {soft.size} symbols ({soft.size / 250:.1f} s)"
        return ch
    off, inverted = sync
    ch.inverted = inverted
    if inverted:
        soft = -soft
    pos = {int(p): i for i, p in enumerate(k)}
    parts = []                                       # (period, sample, bits, quality)
    first = int(k[0]) + (off - int(k[0])) % SYMBOLS_PER_PART
    for start in range(first, int(k[-1]) - SYMBOLS_PER_PART + 2, SYMBOLS_PER_PART):
        idx = [pos.get(start + j) for j in range(SYMBOLS_PER_PART)]
        if None in idx:
            continue
        sym = soft[idx]
        bits, q = viterbi(deinterleave(sym[SYNC.size:]), 120)
        parts.append((start, float(samples[idx[0]]), bits, q))
    ch.parts = len(parts)
    # pair even parts (first bit 0) with the odd part that follows 250 periods later
    for a, b in zip(parts, parts[1:]):
        if a[2][0] != 0 or b[2][0] != 1 or b[0] - a[0] != SYMBOLS_PER_PART:
            continue
        even, odd = a[2], b[2]
        crc_ok = crc24q(np.concatenate([even[:114], odd[:82]])) == \
            int("".join(map(str, odd[82:106])), 2)
        if even[1] or odd[1]:                       # alert page: no word
            continue
        word = np.concatenate([even[2:114], odd[2:18]])
        wt, fields = decode_word(word)
        osnma = int("".join(map(str, odd[18:58])), 2)
        ch.pages.append(Page(a[0], a[1], wt, fields, crc_ok, (a[3] + b[3]) / 2, osnma,
                             word=word.astype(np.uint8)))
    _assign_time(ch)
    _assemble(ch)
    return ch


def _assign_time(ch: InavChannel) -> None:
    """Spread the TOW of words 0 (time field valid), 5 and 6 over all pages."""
    ref = None
    for p in ch.pages:
        if not p.crc_ok:
            continue
        f = p.fields
        valid_time = p.word_type in (5, 6) or (p.word_type == 0 and f.get("time_field") == 2)
        if valid_time and ref is None:
            ref = (p.period, float(f["tow"]))
        if valid_time and p.word_type in (0, 5) and ch.week is None:
            ch.week = int(f["wn"])
    if ref is None:
        return
    for p in ch.pages:
        p.tow_s = (ref[1] + (p.period - ref[0]) * 0.004) % 604800.0


def _assemble(ch: InavChannel) -> None:
    good = [p for p in ch.pages if p.crc_ok]
    words: Dict[int, dict] = {}
    for p in good:
        words.setdefault(p.word_type, {}).update(p.fields)   # newest wins
        if p.word_type in (1, 2, 3, 4):
            words.setdefault(("iod", p.word_type), {})[p.fields["iodnav"]] = p.fields
    if 5 in words:
        w = words[5]
        ch.iono = {key: w[key] for key in ("ai0", "ai1", "ai2", "region")}
    if 6 in words:
        ch.utc = {key: words[6][key] for key in ("a0", "a1", "dt_ls", "t0t", "wn0t",
                                                  "wn_lsf", "dn", "dt_lsf")}
    if 10 in words:
        ch.ggto = {key: words[10][key] for key in ("a0g", "a1g", "t0g", "wn0g")}
    # almanacs (words 7–10); the 2-bit WNa is resolved with the time of reception
    from .almanac import from_galileo, resolve_week
    tow = next((p.tow_s for p in reversed(good) if p.tow_s is not None), None)
    if ch.week is not None and tow is not None:
        t_now = (ch.week + GST_WEEK_OFFSET) * 604800.0 + tow
        for a in from_galileo([(p.word_type, p.fields) for p in good]):
            ch.almanac[a["prn"]] = resolve_week(a, t_now)
    # ephemeris: words 1-4 with the same IODnav
    iods = [set(words.get(("iod", t), {})) for t in (1, 2, 3, 4)]
    common = set.intersection(*iods) if all(iods) else set()
    if common:
        iod = max(common)
        e: dict = {}
        for t in (1, 2, 3, 4):
            e.update(words[("iod", t)][iod])
        w5 = words.get(5, {})
        e["tgd"] = w5.get("bgd_e1e5b", 0.0)          # single frequency E1: BGD(E1, E5b)
        e["e1b_hs"] = int(w5.get("e1b_hs", 0))        # 0 ok, 1 out of service, 2 will be,
        e["e1b_dvs"] = int(w5.get("e1b_dvs", 0))      # 3 test; DVS 1 = no guarantee
        e["health"] = e["e1b_hs"] | e["e1b_dvs"]
        e["mu"] = MU_GALILEO
        e["week"] = None if ch.week is None else ch.week + GST_WEEK_OFFSET   # GPS-week count
        e["system"] = "galileo"
        ch.ephemeris = e
    have = sorted(t for t in (1, 2, 3, 4) if words.get(("iod", t)))
    if not ch.pages:
        ch.note = f"no complete page in {ch.parts} page parts"
    elif not good:
        ch.note = f"{len(ch.pages)} pages, all with CRC errors"
    elif ch.ephemeris is not None:
        ch.note = "ephemeris complete"
    else:
        missing = [t for t in (1, 2, 3, 4) if t not in have]
        ch.note = ("ephemeris incomplete, missing word " + ", ".join(map(str, missing))
                   if missing else "ephemeris: IODnav of words 1–4 do not match")


def decode(tracks: Sequence) -> List[InavChannel]:
    return [decode_channel(tr) for tr in tracks]


# ---------------------------------------------------------------------------
# Encoder for synthetic signals
# ---------------------------------------------------------------------------
# word sequence of one 30 s subframe (15 pages); 0 = time word
SCHEDULE = (2, 4, 6, 10, 0, 0, 0, 0, 0, 0, 1, 3, 5, 0, 0)


def example_ephemeris(prn: int, toe: float, week_gst: int) -> dict:
    """Plausible Galileo orbit and clock (radius ≈ 29 600 km, inclination 56°)."""
    r = np.random.default_rng(5000 + prn)
    plane = prn % 3
    e = {
        "iodnav": int(r.integers(0, 1024)), "toe": toe, "toc": toe,
        "m0": float(r.uniform(-PI, PI)), "e": float(r.uniform(1e-4, 6e-4)),
        "sqrt_a": float(r.uniform(5440.55, 5440.65)),
        "omega0": float(-PI + plane * 2 * PI / 3 + r.uniform(-0.05, 0.05)),
        "i0": float(r.uniform(0.975, 0.98)), "omega": float(r.uniform(-PI, PI)),
        "idot": float(r.uniform(-3e-10, 3e-10)), "omega_dot": float(r.uniform(-5.8e-9, -5.2e-9)),
        "delta_n": float(r.uniform(2.5e-9, 3.5e-9)), "cuc": float(r.uniform(-3e-6, 3e-6)),
        "cus": float(r.uniform(-3e-6, 3e-6)), "crc": float(r.uniform(100, 250)),
        "crs": float(r.uniform(-60, 60)), "cic": float(r.uniform(-1e-7, 1e-7)),
        "cis": float(r.uniform(-1e-7, 1e-7)), "sisa": 107, "svid": prn,
        "af0": float(r.uniform(-5e-4, 5e-4)), "af1": float(r.uniform(-5e-12, 5e-12)),
        "af2": 0.0, "bgd_e1e5b": float(r.uniform(-5e-9, 5e-9)),
        "bgd_e1e5a": float(r.uniform(-5e-9, 5e-9)), "wn": week_gst, "mu": MU_GALILEO,
        "system": "galileo", "health": 0,
    }
    e["tgd"] = e["bgd_e1e5b"]                          # as the decoder sets it
    return e


EXAMPLE_IONO = {"ai0": 50.0, "ai1": 0.2, "ai2": 0.002, "region": 0}
EXAMPLE_UTC = {"a0": 1e-9, "a1": 0.0, "dt_ls": 18, "t0t": 345600, "wn0t": 200,
               "wn_lsf": 200, "dn": 7, "dt_lsf": 18}
EXAMPLE_GGTO = {"a0g": 3e-9, "a1g": 0.0, "t0g": 345600, "wn0g": 10}


def word_values(word_type: int, eph: dict, tow: float, week_gst: int) -> dict:
    v = dict(eph)
    v.update(EXAMPLE_IONO)
    v.update(EXAMPLE_UTC)
    v.update(EXAMPLE_GGTO)
    v.update({"tow": tow, "wn": week_gst % 4096, "time_field": 2, "e1b_hs": 0, "e1b_dvs": 0,
              "wn0t": week_gst % 256, "wn_lsf": week_gst % 256, "wn0g": week_gst % 64})
    return v


def encode_symbols(eph: dict, tow_start: float, n_symbols: int, week_gst: int) -> np.ndarray:
    """±1 symbol stream (bit 0 -> +1), one symbol per 4 ms code period, with
    the first symbol sent at GST tow_start. Pages start at odd seconds; a
    start inside a page skips its first symbols."""
    skip = int(round((tow_start - 1) * 250)) % (2 * SYMBOLS_PER_PART)
    page = int(math.floor((tow_start - 1) / 2))
    out: List[np.ndarray] = []
    while len(out) * SYMBOLS_PER_PART < n_symbols + skip:
        tow = (page * 2 + 1) % 604800
        wt = SCHEDULE[page % len(SCHEDULE)]
        word = encode_word(wt, word_values(wt, eph, tow, week_gst))
        even, odd = page_parts(word)
        out += [part_symbols(even), part_symbols(odd)]
        page += 1
    sym = np.concatenate(out)[skip:skip + n_symbols]
    return (1.0 - 2.0 * sym).astype(np.float32)
