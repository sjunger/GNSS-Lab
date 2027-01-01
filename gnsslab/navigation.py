"""Stage 3 – Navigation message: bits, subframes, parity, ephemerides.

Structure of the message (IS-GPS-200)
-------------------------------------
Each satellite transmits at 50 bit/s (one bit = 20 code periods) a message
made of subframes of 300 bits each (6 s). A subframe consists of 10 words of
30 bits: 24 data bits + 6 parity bits (Hamming code).

* Word 1 – TLM: preamble 10001011, telemetry message
* Word 2 – HOW: TOW count (transmit time of the next subframe in 6 s
  steps), subframe number 1–5
* Subframe 1: week number, health, clock correction (a_f0, a_f1, a_f2,
  t_oc, T_GD)
* Subframes 2 and 3: ephemeris (orbital elements) – together with subframe
  1 they suffice to compute satellite position and clock
* Subframes 4 and 5: 25 pages in rotation (almanac, ionosphere, UTC …)

A complete set of subframes 1–3 takes 18 s – depending on the starting point
up to 30 s of recording.

Polarity
--------
The Costas discriminator in tracking locks with a 180° ambiguity: all bits
may be inverted. The preamble resolves this (10001011 or 01110100). The
parity check itself is insensitive to it: the last parity bit of the
previous word (D30*) indicates whether the data bits of a word were
transmitted inverted.

Decoder and encoder (for synthetic tests) work with the same field table,
so that bit positions and scalings are defined in one place.
"""

from __future__ import annotations

import math
import os
import time as _time
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Dict, List, Optional, Sequence

import numpy as np

from .constants import CODES_PER_BIT

PREAMBLE = np.array([1, 0, 0, 0, 1, 0, 1, 1], dtype=np.uint8)
BITS_PER_WORD = 30
WORDS = 10
BITS_PER_SUBFRAME = BITS_PER_WORD * WORDS
SUBFRAME_S = 6.0
WEEK_S = 604800.0
GPS_EPOCH = datetime(1980, 1, 6, tzinfo=timezone.utc)

MU = 3.986005e14                 # Earth's gravitational parameter (WGS-84, GPS) [m³/s²]
OMEGA_E = 7.2921151467e-5        # Earth rotation rate [rad/s]
F_REL = -4.442807633e-10         # relativistic constant [s/√m]

# ---------------------------------------------------------------------------
# Field table: name -> (sections [(word, first bit, bit count)], signed,
#                       scale, in semicircles?, unit)
# Words 1–10, bits 1–24 (data bits; 25–30 are parity).
# ---------------------------------------------------------------------------
_F = Dict[str, tuple]

FIELDS_SF1: _F = {
    "week_10bit":  ([(3, 1, 10)], False, 1, False, ""),
    "l2_code":     ([(3, 11, 2)], False, 1, False, ""),
    "ura_index":   ([(3, 13, 4)], False, 1, False, ""),
    "health":      ([(3, 17, 6)], False, 1, False, ""),
    "iodc":        ([(3, 23, 2), (8, 1, 8)], False, 1, False, ""),
    "l2_p":        ([(4, 1, 1)], False, 1, False, ""),
    "tgd":         ([(7, 17, 8)], True, 2.0 ** -31, False, "s"),
    "toc":         ([(8, 9, 16)], False, 2.0 ** 4, False, "s"),
    "af2":         ([(9, 1, 8)], True, 2.0 ** -55, False, "s/s²"),
    "af1":         ([(9, 9, 16)], True, 2.0 ** -43, False, "s/s"),
    "af0":         ([(10, 1, 22)], True, 2.0 ** -31, False, "s"),
}
FIELDS_SF2: _F = {
    "iode":        ([(3, 1, 8)], False, 1, False, ""),
    "crs":         ([(3, 9, 16)], True, 2.0 ** -5, False, "m"),
    "delta_n":     ([(4, 1, 16)], True, 2.0 ** -43, True, "rad/s"),
    "m0":          ([(4, 17, 8), (5, 1, 24)], True, 2.0 ** -31, True, "rad"),
    "cuc":         ([(6, 1, 16)], True, 2.0 ** -29, False, "rad"),
    "e":           ([(6, 17, 8), (7, 1, 24)], False, 2.0 ** -33, False, ""),
    "cus":         ([(8, 1, 16)], True, 2.0 ** -29, False, "rad"),
    "sqrt_a":      ([(8, 17, 8), (9, 1, 24)], False, 2.0 ** -19, False, "√m"),
    "toe":         ([(10, 1, 16)], False, 2.0 ** 4, False, "s"),
    "fit_flag":    ([(10, 17, 1)], False, 1, False, ""),
    "aodo":        ([(10, 18, 5)], False, 1, False, ""),
}
FIELDS_SF3: _F = {
    "cic":         ([(3, 1, 16)], True, 2.0 ** -29, False, "rad"),
    "omega0":      ([(3, 17, 8), (4, 1, 24)], True, 2.0 ** -31, True, "rad"),
    "cis":         ([(5, 1, 16)], True, 2.0 ** -29, False, "rad"),
    "i0":          ([(5, 17, 8), (6, 1, 24)], True, 2.0 ** -31, True, "rad"),
    "crc":         ([(7, 1, 16)], True, 2.0 ** -5, False, "m"),
    "omega":       ([(7, 17, 8), (8, 1, 24)], True, 2.0 ** -31, True, "rad"),
    "omega_dot":   ([(9, 1, 24)], True, 2.0 ** -43, True, "rad/s"),
    "iode":        ([(10, 1, 8)], False, 1, False, ""),
    "idot":        ([(10, 9, 14)], True, 2.0 ** -43, True, "rad/s"),
}
# Subframes 4/5: page identification (data ID, SV ID); page 18 of subframe 4 = SV ID 56
FIELDS_PAGE: _F = {
    "data_id":     ([(3, 1, 2)], False, 1, False, ""),
    "sv_id":       ([(3, 3, 6)], False, 1, False, ""),
}
# Ionosphere (Klobuchar) and UTC – subframe 4, page 18
FIELDS_IONO_UTC: _F = {
    "alpha0":      ([(3, 9, 8)], True, 2.0 ** -30, False, "s"),
    "alpha1":      ([(3, 17, 8)], True, 2.0 ** -27, False, "s/semicircle"),
    "alpha2":      ([(4, 1, 8)], True, 2.0 ** -24, False, "s/semicircle²"),
    "alpha3":      ([(4, 9, 8)], True, 2.0 ** -24, False, "s/semicircle³"),
    "beta0":       ([(4, 17, 8)], True, 2.0 ** 11, False, "s"),
    "beta1":       ([(5, 1, 8)], True, 2.0 ** 14, False, "s/semicircle"),
    "beta2":       ([(5, 9, 8)], True, 2.0 ** 16, False, "s/semicircle²"),
    "beta3":       ([(5, 17, 8)], True, 2.0 ** 16, False, "s/semicircle³"),
    "a1":          ([(6, 1, 24)], True, 2.0 ** -50, False, "s/s"),
    "a0":          ([(7, 1, 24), (8, 1, 8)], True, 2.0 ** -30, False, "s"),
    "tot":         ([(8, 9, 8)], False, 2.0 ** 12, False, "s"),
    "wnt":         ([(8, 17, 8)], False, 1, False, ""),
    "dt_ls":       ([(9, 1, 8)], True, 1, False, "s"),
    "wn_lsf":      ([(9, 9, 8)], False, 1, False, ""),
    "dn":          ([(9, 17, 8)], False, 1, False, ""),
    "dt_lsf":      ([(10, 1, 8)], True, 1, False, "s"),
}
SV_ID_IONO = 56
# Subframe 4, page 25 (SV ID 63, once in 12.5 min): 4 bits per satellite, the anti-spoof flag and
# the configuration, which names the signals it sends (IS-GPS-200, 20.3.3.5.1.4)
SV_ID_CONFIG = 63
FIELDS_CONFIG: _F = {
    f"conf{sv}": ([(w, 1 + 4 * k, 4)], False, 1, False, "")
    for sv, (w, k) in enumerate([(3, k) for k in range(2, 6)] + [(w, k) for w in range(4, 8)
                                for k in range(6)] + [(8, k) for k in range(4)], 1)}
#: configuration → block, named as by NAVCEN; 0 (no information) and codes to come are left out
CONFIG_BLOCKS = {1: "IIR", 2: "IIR-M", 3: "IIF", 4: "III", 5: "IIIF"}
# Almanac – subframe 5 pages 1–24 (SV 1–24), subframe 4 pages 2–5, 7–10 (SV 25–32);
# IS-GPS-200 table 20-VI. δi relative to 0.30 semicircles.
FIELDS_ALMANAC: _F = {
    "e":           ([(3, 9, 16)], False, 2.0 ** -21, False, ""),
    "toa":         ([(4, 1, 8)], False, 2.0 ** 12, False, "s"),
    "delta_i":     ([(4, 9, 16)], True, 2.0 ** -19, True, "rad"),
    "omega_dot":   ([(5, 1, 16)], True, 2.0 ** -38, True, "rad/s"),
    "health":      ([(5, 17, 8)], False, 1, False, ""),
    "sqrt_a":      ([(6, 1, 24)], False, 2.0 ** -11, False, "√m"),
    "omega0":      ([(7, 1, 24)], True, 2.0 ** -23, True, "rad"),
    "omega":       ([(8, 1, 24)], True, 2.0 ** -23, True, "rad"),
    "m0":          ([(9, 1, 24)], True, 2.0 ** -23, True, "rad"),
    "af0":         ([(10, 1, 8), (10, 20, 3)], True, 2.0 ** -20, False, "s"),
    "af1":         ([(10, 9, 11)], True, 2.0 ** -38, False, "s/s"),
}
FIELDS_SF = {1: FIELDS_SF1, 2: FIELDS_SF2, 3: FIELDS_SF3}

# Bit lists of the parity equations (IS-GPS-200, table 20-XIV), d1…d24
_PARITY = (
    (29, (1, 2, 3, 5, 6, 10, 11, 12, 13, 14, 17, 18, 20, 23)),
    (30, (2, 3, 4, 6, 7, 11, 12, 13, 14, 15, 18, 19, 21, 24)),
    (29, (1, 3, 4, 5, 7, 8, 12, 13, 14, 15, 16, 19, 20, 22)),
    (30, (2, 4, 5, 6, 8, 9, 13, 14, 15, 16, 17, 20, 21, 23)),
    (30, (1, 3, 5, 6, 7, 9, 10, 14, 15, 16, 17, 18, 21, 22, 24)),
    (29, (3, 5, 6, 8, 9, 10, 11, 13, 15, 19, 22, 23, 24)),
)


# ---------------------------------------------------------------------------
# Parity
# ---------------------------------------------------------------------------
def parity_bits(d: Sequence[int], d29s: int, d30s: int) -> np.ndarray:
    """The 6 parity bits D25…D30 for the source data bits d1…d24."""
    d = np.asarray(d, dtype=np.uint8)
    out = np.zeros(6, dtype=np.uint8)
    for j, (star, idx) in enumerate(_PARITY):
        v = d29s if star == 29 else d30s
        for i in idx:
            v ^= int(d[i - 1])
        out[j] = v
    return out


def check_word(word: Sequence[int], d29s: int, d30s: int):
    """Checks a 30-bit word. Returns (parity ok, source data bits d1…d24).

    The transmitted bits D1…D24 are the data bits d1…d24, inverted if the
    last bit of the previous word (D30*) is set.
    """
    w = np.asarray(word, dtype=np.uint8)
    d = w[:24] ^ np.uint8(d30s)
    return bool(np.array_equal(parity_bits(d, d29s, d30s), w[24:30])), d


def encode_word(d: Sequence[int], d29s: int, d30s: int, solve_t: bool = False) -> np.ndarray:
    """Creates a 30-bit word from 24 data bits.

    solve_t: choose bits 23/24 so that D29 = D30 = 0 (words 2 and 10).
    """
    d = np.array(d, dtype=np.uint8)
    if solve_t:
        for b23 in (0, 1):
            for b24 in (0, 1):
                d[22], d[23] = b23, b24
                p = parity_bits(d, d29s, d30s)
                if p[4] == 0 and p[5] == 0:
                    return np.concatenate([d ^ np.uint8(d30s), p])
        raise RuntimeError("t bits not solvable")  # cannot happen
    return np.concatenate([d ^ np.uint8(d30s), parity_bits(d, d29s, d30s)])


# ---------------------------------------------------------------------------
# Reading and writing fields
# ---------------------------------------------------------------------------
def _bits_to_int(bits) -> int:
    v = 0
    for b in bits:
        v = (v << 1) | int(b)
    return v


def read_fields(data: np.ndarray, table: _F, valid: Optional[Sequence[bool]] = None) -> dict:
    """Reads fields from the data bits of a subframe (shape 10×24) in SI units.

    valid: per word, whether it is present and its parity is correct;
    fields from invalid words are skipped.
    """
    out = {}
    for name, (sections, signed, scale, semicircle, _unit) in table.items():
        if valid is not None and not all(w <= len(valid) and valid[w - 1]
                                         for w, _, _ in sections):
            continue
        bits = np.concatenate([data[w - 1, b - 1:b - 1 + n] for w, b, n in sections])
        v = _bits_to_int(bits)
        if signed and bits[0]:
            v -= 1 << len(bits)
        value = v * scale
        if semicircle:
            value *= math.pi
        out[name] = int(value) if (scale == 1 and not semicircle) else float(value)
    return out


def write_fields(data: np.ndarray, values: dict, table: _F) -> None:
    """Counterpart of read_fields (for the encoder): round and insert values."""
    for name, (sections, signed, scale, semicircle, _unit) in table.items():
        if name not in values:
            continue
        value = float(values[name])
        if semicircle:
            value /= math.pi
        n_tot = sum(n for _, _, n in sections)
        v = int(round(value / scale))
        lo, hi = (-(1 << (n_tot - 1)), (1 << (n_tot - 1)) - 1) if signed else (0, (1 << n_tot) - 1)
        if not lo <= v <= hi:
            raise ValueError(f"{name}={values[name]} does not fit into {n_tot} bits")
        v &= (1 << n_tot) - 1
        bits = [(v >> (n_tot - 1 - i)) & 1 for i in range(n_tot)]
        pos = 0
        for w, b, n in sections:
            data[w - 1, b - 1:b - 1 + n] = bits[pos:pos + n]
            pos += n


# ---------------------------------------------------------------------------
# Bits from tracking
# ---------------------------------------------------------------------------
@dataclass
class BitStream:
    """Navigation bits of a channel."""
    prn: int
    soft: np.ndarray           # sum of prompt I over 20 code periods (sign = bit)
    sample: np.ndarray         # sample at which the first code period of the bit begins
    period: np.ndarray         # index of this code period in the track
    valid: np.ndarray          # all 20 periods in PLL mode

    @property
    def hard(self) -> np.ndarray:
        return (self.soft > 0).astype(np.uint8)

    def __len__(self):
        return len(self.soft)


def bits_from_track(tr) -> BitStream:
    """Combines prompt I of a tracking result into navigation bits (20 ms).

    Bits are only formed in PLL mode; before that the phase still rotates.
    """
    from .tracking import MODE_PLL
    d = tr.data
    n = len(d["ip"])
    if tr.bit_boundary is None or n < CODES_PER_BIT:
        empty = np.zeros(0)
        return BitStream(tr.prn, empty, empty, empty.astype(np.int64), empty.astype(bool))
    pll = d["mode"] == MODE_PLL
    first = int(np.argmax(pll)) if pll.any() else n
    k0 = first + ((tr.bit_boundary - first) % CODES_PER_BIT)
    nb = (n - k0) // CODES_PER_BIT
    sl = slice(k0, k0 + nb * CODES_PER_BIT)
    ip = d["ip"][sl].astype(np.float64).reshape(nb, CODES_PER_BIT)
    ok = pll[sl].reshape(nb, CODES_PER_BIT).all(axis=1)
    per = k0 + CODES_PER_BIT * np.arange(nb)
    return BitStream(tr.prn, ip.sum(axis=1), d["sample"][per].astype(np.float64), per, ok)


# ---------------------------------------------------------------------------
# Finding and decoding subframes
# ---------------------------------------------------------------------------
@dataclass
class Subframe:
    prn: int
    bit: int                       # index of the first preamble bit in the bit stream
    sample: float                  # sample at which this bit (code period) begins
    inverted: bool                 # bits were inverted (Costas ambiguity)
    id: int                        # subframe number 1–5 (0 = unknown)
    tow_count: int                 # TOW count from the HOW (start of the NEXT subframe / 6 s)
    parity: List[bool]             # parity result per word (present words only)
    complete: bool                 # all 10 words received
    fields: dict = field(default_factory=dict)
    tlm: int = 0
    alert: int = 0
    anti_spoofing: int = 0

    @property
    def tow_s(self) -> float:
        """GPS transmit time (second of week) at the start of this subframe."""
        return (self.tow_count * SUBFRAME_S - SUBFRAME_S) % WEEK_S

    @property
    def ok(self) -> bool:
        return self.complete and all(self.parity)

    def as_dict(self) -> dict:
        return {
            "id": self.id, "bit": self.bit, "sample": round(self.sample, 3),
            "tow_s": self.tow_s, "tow_count": self.tow_count,
            "inverted": self.inverted, "complete": self.complete,
            "parity": self.parity, "tlm": self.tlm, "alert": self.alert,
            "anti_spoofing": self.anti_spoofing, "fields": self.fields,
        }


def _decode_at(x: np.ndarray, p: int, prn: int, inverted: bool, stream: BitStream,
               strict: bool = True) -> Optional[Subframe]:
    """Decodes a subframe starting at bit p (x = polarity-corrected bits).

    strict: TLM (with preamble) and HOW must be correct. Otherwise the HOW
    suffices – for subframes whose position is known from the 300-bit grid.
    """
    n_w = min(WORDS, (len(x) - p) // BITS_PER_WORD)
    if p < 0 or n_w < 2:
        return None
    d29s, d30s = (int(x[p - 2]), int(x[p - 1])) if p >= 2 else (0, 0)
    data = np.zeros((WORDS, 24), dtype=np.uint8)
    par = []
    for w in range(n_w):
        word = x[p + w * BITS_PER_WORD:p + (w + 1) * BITS_PER_WORD]
        ok, d = check_word(word, d29s, d30s)
        par.append(ok)
        data[w] = d
        d29s, d30s = int(word[28]), int(word[29])
    if not par[1]:
        return None
    if strict and not (par[0] and np.array_equal(data[0, :8], PREAMBLE)):
        return None
    sf_id = _bits_to_int(data[1, 19:22])
    if not 1 <= sf_id <= 5:
        return None
    sf = Subframe(prn=prn, bit=p, sample=float(stream.sample[p]), inverted=inverted,
                  id=sf_id, tow_count=_bits_to_int(data[1, :17]), parity=par,
                  complete=n_w == WORDS,
                  tlm=_bits_to_int(data[0, 8:22]) if par[0] else 0,
                  alert=int(data[1, 17]), anti_spoofing=int(data[1, 18]))
    if sf_id in FIELDS_SF:
        sf.fields = read_fields(data, FIELDS_SF[sf_id], par)
    else:
        sf.fields = read_fields(data, FIELDS_PAGE, par)
        if sf_id == 4 and sf.fields.get("sv_id") == SV_ID_IONO:
            sf.fields.update(read_fields(data, FIELDS_IONO_UTC, par))
        elif sf_id == 4 and sf.fields.get("sv_id") == SV_ID_CONFIG:
            sf.fields.update(read_fields(data, FIELDS_CONFIG, par))
        elif sf.fields.get("data_id") == 1 and 1 <= sf.fields.get("sv_id", 0) <= 32:
            sf.fields.update(read_fields(data, FIELDS_ALMANAC, par))
    return sf


def config_blocks(fields: dict) -> Dict[int, str]:
    """{PRN: block} from the fields of subframe 4, page 25."""
    return {sv: CONFIG_BLOCKS[c & 7] for sv in range(1, 33)
            if (c := int(fields.get(f"conf{sv}", 0))) & 7 in CONFIG_BLOCKS}


def find_subframes(stream: BitStream) -> List[Subframe]:
    """Searches for preambles (both polarities) and decodes the subframes.

    A hit only counts if the TLM and HOW words pass the parity check and the
    subframe number is valid – the preamble alone occurs in random data
    about every 128 bits. Once the grid is established, subframes with a
    corrupted preamble (e.g. a bit error right after lock) are recovered via
    their HOW word if number and TOW match the neighbour.
    """
    h = stream.hard
    n = len(h)
    found: Dict[int, Subframe] = {}
    p = 0
    while p + 2 * BITS_PER_WORD <= n:
        window = h[p:p + 8]
        hit = None
        for inv in (False, True):
            if np.array_equal(window ^ np.uint8(inv), PREAMBLE) and stream.valid[p]:
                hit = _decode_at(h ^ np.uint8(inv), p, stream.prn, inv, stream)
                if hit is not None:
                    break
        if hit is not None:
            found[p] = hit
            p += BITS_PER_SUBFRAME
        else:
            p += 1
    # continue the grid forwards and backwards
    new = True
    while new:
        new = False
        for p0, sf in sorted(found.items()):
            for step in (-1, 1):
                q = p0 + step * BITS_PER_SUBFRAME
                if q in found or q < 0 or q + 2 * BITS_PER_WORD > n:
                    continue
                cand = _decode_at(h ^ np.uint8(sf.inverted), q, stream.prn, sf.inverted,
                                  stream, strict=False)
                if cand is None:
                    continue
                if cand.id == (sf.id - 1 + step) % 5 + 1 and \
                        cand.tow_count == (sf.tow_count + step) % 100800:
                    found[q] = cand
                    new = True
    return [found[k] for k in sorted(found)]


# ---------------------------------------------------------------------------
# Ephemeris and clock
# ---------------------------------------------------------------------------
def full_week(week_10bit: int, reference: Optional[float] = None) -> int:
    """Resolves the 1024-week rollover using a reference time (Unix time)."""
    if reference is None:
        reference = _time.time()
    ref_week = (reference - GPS_EPOCH.timestamp()) / WEEK_S
    k = round((ref_week - week_10bit) / 1024)
    return int(week_10bit + 1024 * k)


def _time_diff(t: float, t_ref: float) -> float:
    """t − t_ref, corrected across the week boundary."""
    d = t - t_ref
    if d > WEEK_S / 2:
        d -= WEEK_S
    elif d < -WEEK_S / 2:
        d += WEEK_S
    return d


def eccentric_anomaly(eph: dict, t: float) -> float:
    """Solves Kepler's equation M = E − e·sin E at transmit time t [s of week]."""
    a = eph["sqrt_a"] ** 2
    n = math.sqrt(eph.get("mu", MU) / a ** 3) + eph["delta_n"]   # Galileo has its own μ
    m = eph["m0"] + n * _time_diff(t, eph["toe"])
    e = m
    for _ in range(20):
        new = m + eph["e"] * math.sin(e)
        if abs(new - e) < 1e-13:
            return new
        e = new
    return e


def clock_correction(eph: dict, t: float, with_tgd: bool = True) -> float:
    """Satellite clock error Δt_SV [s] at transmit time t (second of week).

    Δt_SV = a_f0 + a_f1·Δt + a_f2·Δt² + Δt_r − T_GD
    with the relativistic term Δt_r = F·e·√A·sin E (orbital eccentricity).
    GPS system time is t_GPS = t_SV − Δt_SV.
    """
    if eph.get("system") == "sbas":                   # GEO: af0 + af1·dt (type 9)
        from .sbas import geo_state
        return geo_state(eph, t)[1]
    if eph.get("system") == "beidou":                 # B-CNAV1, BDT = GPS time − 14 s
        from . import bcnav1
        d = bcnav1.clock_correction(eph, t - bcnav1.BDT_GPS_S)
        return d if with_tgd else d + eph["tgd_b1cp"]
    if eph.get("system") == "b2a":                    # B-CNAV2: −T_GD,B2ap + ISC_B2ad
        from . import bcnav2
        return bcnav2.clock_correction(eph, t - bcnav2.BDT_GPS_S, with_tgd)
    if eph.get("system") == "b2b":                    # B-CNAV3: −T_GD,B2bI
        from . import bcnav3
        return bcnav3.clock_correction(eph, t - bcnav3.BDT_GPS_S, with_tgd)
    if eph.get("system") == "b3i":                    # stage 19: a0 refers to B3I, no T_GD
        from . import d1nav
        return d1nav.clock_correction(eph, t - d1nav.BDT_GPS_S, with_tgd=False)
    if eph.get("system") in ("b1i", "b2i"):           # D1: B1I TGD1, B2I TGD2; BDT = GPS − 14 s
        from . import d1nav
        return d1nav.clock_correction(eph, t - d1nav.BDT_GPS_S, with_tgd)
    if eph.get("system") == "gps_if":                 # stage 16: applied per band before
        return 0.0
    if eph.get("system") in ("glonass", "g2"):                # stage 9: −τn + γn·(t − tb)
        from . import gnav
        return gnav.clock_correction(eph, t)
    if eph.get("system") in ("l5", "l2c"):            # CNAV: −T_GD + ISC_L5I5 or ISC_L2C
        from . import cnav
        return cnav.clock_correction(eph, t, with_tgd)
    dt = _time_diff(t, eph["toc"])
    d = eph["af0"] + eph["af1"] * dt + eph["af2"] * dt * dt
    d += F_REL * eph["e"] * eph["sqrt_a"] * math.sin(eccentric_anomaly(eph, t))
    if with_tgd:
        d -= eph["tgd"]
    return d


@dataclass
class NavChannel:
    """Result of stage 3 for one satellite."""
    prn: int
    stream: BitStream
    subframes: List[Subframe]
    ephemeris: Optional[dict] = None
    iono_utc: Optional[dict] = None
    week: Optional[int] = None
    note: str = ""
    almanac: Dict[int, dict] = field(default_factory=dict)   # SV → almanac (common form)
    gps_blocks: Dict[int, str] = field(default_factory=dict)   # SV → block (subframe 4, page 25)

    @property
    def parity_errors(self) -> int:
        return sum(not p for sf in self.subframes for p in sf.parity)

    @property
    def words(self) -> int:
        return sum(len(sf.parity) for sf in self.subframes)

    def time_mark(self) -> Optional[dict]:
        """First valid subframe: sample ↔ GPS transmit time (basis for stage 4)."""
        for sf in self.subframes:
            if sf.parity[1]:
                return {"sample": sf.sample, "tow_s": sf.tow_s, "bit": sf.bit,
                        "period": int(self.stream.period[sf.bit])}
        return None

    def as_dict(self) -> dict:
        return {
            "prn": self.prn,
            "bits": len(self.stream),
            "subframes": [sf.as_dict() for sf in self.subframes],
            "words": self.words,
            "parity_errors": self.parity_errors,
            "week": self.week,
            "time_mark": self.time_mark(),
            "ephemeris": self.ephemeris,
            "iono_utc": self.iono_utc,
            "almanac": self.almanac,
            "gps_blocks": self.gps_blocks,
            "note": self.note,
        }


def assemble_ephemeris(subframes: Sequence[Subframe]) -> Optional[dict]:
    """Newest matching set of subframes 1, 2 and 3 (IODC = IODE)."""
    sf1 = [s for s in subframes if s.ok and s.id == 1]
    sf2 = [s for s in subframes if s.ok and s.id == 2]
    sf3 = [s for s in subframes if s.ok and s.id == 3]
    for a in reversed(sf1):
        for b in reversed(sf2):
            for c in reversed(sf3):
                iod = a.fields["iodc"] & 0xFF
                if b.fields["iode"] == iod and c.fields["iode"] == iod:
                    e = {}
                    e.update(a.fields)
                    e.update(b.fields)
                    e.update(c.fields)
                    return e
    return None


def decode_channel(tr, reference: Optional[float] = None) -> NavChannel:
    """Complete stage 3 for one tracking result."""
    stream = bits_from_track(tr)
    sfs = find_subframes(stream)
    k = NavChannel(prn=tr.prn, stream=stream, subframes=sfs)
    sf1 = [s for s in sfs if s.id == 1 and "week_10bit" in s.fields]
    if sf1:
        k.week = full_week(sf1[-1].fields["week_10bit"], reference)
    k.ephemeris = assemble_ephemeris(sfs)
    if k.ephemeris is not None:
        k.ephemeris["week"] = k.week
    from .almanac import from_gps, resolve_week
    for s in sfs:
        if s.ok and s.id == 4 and "dt_lsf" in s.fields:
            k.iono_utc = {key: v for key, v in s.fields.items() if key in FIELDS_IONO_UTC}
        if s.ok and s.id == 4 and "conf1" in s.fields:
            k.gps_blocks = config_blocks(s.fields)
        if s.ok and s.id in (4, 5) and "sqrt_a" in s.fields:
            a = from_gps(s.fields["sv_id"], s.fields)
            if a is not None and k.week is not None:     # week: nearest to the reception
                k.almanac[a["prn"]] = resolve_week(a, k.week * WEEK_S + s.tow_s)
    if stream.soft.size == 0:
        k.note = "no bits (no PLL mode or no bit boundary)"
    elif not sfs:
        k.note = (f"no preamble with valid parity in {len(stream)} bits "
                  f"({len(stream) / 50:.1f} s)")
    elif k.ephemeris is None:
        missing = sorted({1, 2, 3} - {s.id for s in sfs if s.ok})
        k.note = ("ephemeris incomplete, missing subframe " + ", ".join(map(str, missing))
                  if missing else "ephemeris: IODE/IODC do not match")
    else:
        k.note = "ephemeris complete"
    # sequence check: TOW must increase by 1 per subframe
    for a, b in zip(sfs, sfs[1:]):
        if b.bit - a.bit == BITS_PER_SUBFRAME and b.tow_count != a.tow_count + 1 \
                and not (a.tow_count == 100799 and b.tow_count == 0):
            k.note += f"; TOW jump {a.tow_count}→{b.tow_count}"
    return k


def decode(tracks: Sequence, reference: Optional[float] = None) -> List[NavChannel]:
    return [decode_channel(tr, reference) for tr in tracks]


def reference_from_file(path: Optional[str]) -> float:
    """Time of the recording ≈ modification time of the file (for the week rollover)."""
    try:
        return os.path.getmtime(path) if path else _time.time()
    except OSError:
        return _time.time()


def gps_time_text(week: Optional[int], tow_s: float) -> str:
    """GPS time as a readable date (without leap second correction = GPS time)."""
    if week is None:
        days = int(tow_s // 86400)
        rest = tow_s - 86400 * days
        wd = ["Sun", "Mon", "Tue", "Wed", "Thu", "Fri", "Sat"][days % 7]
        return f"{wd} {int(rest // 3600):02d}:{int(rest % 3600 // 60):02d}:{rest % 60:06.3f} (week ?)"
    ts = GPS_EPOCH.timestamp() + week * WEEK_S + tow_s
    return datetime.fromtimestamp(ts, tz=timezone.utc).strftime("%Y-%m-%d %H:%M:%S GPS")


def result_dict(channels: Sequence[NavChannel], source: str = "") -> dict:
    return {
        "stage": "navigation",
        "source": source,
        "channels": [k.as_dict() for k in channels],
    }


# ---------------------------------------------------------------------------
# Encoder: navigation message for synthetic signals
# ---------------------------------------------------------------------------
def toe_for(tow_s: float) -> float:
    """Reference time t_oe of the example ephemerides: next full 2-hour mark."""
    return (math.floor(tow_s / 7200) * 7200 + 7200) % WEEK_S


def example_ephemeris(prn: int, toe: float, week: int) -> dict:
    """Plausible, reproducible orbit and clock parameters for one satellite."""
    r = np.random.default_rng(1000 + prn)
    iod = int(r.integers(0, 256))
    return {
        "week_10bit": week % 1024, "l2_code": 1, "ura_index": 0, "health": 0,
        "iodc": iod, "l2_p": 0,
        "tgd": float(r.uniform(-1e-8, 1e-8)), "toc": toe,
        "af2": 0.0, "af1": float(r.uniform(-1e-11, 1e-11)), "af0": float(r.uniform(-5e-4, 5e-4)),
        "iode": iod, "crs": float(r.uniform(-100, 100)), "delta_n": float(r.uniform(3e-9, 5e-9)),
        "m0": float(r.uniform(-math.pi, math.pi)), "cuc": float(r.uniform(-5e-6, 5e-6)),
        "e": float(r.uniform(0.001, 0.02)), "cus": float(r.uniform(-5e-6, 1e-5)),
        "sqrt_a": float(r.uniform(5153.5, 5153.8)), "toe": toe, "fit_flag": 0, "aodo": 0,
        "cic": float(r.uniform(-2e-7, 2e-7)), "omega0": float(r.uniform(-math.pi, math.pi)),
        "cis": float(r.uniform(-2e-7, 2e-7)), "i0": float(r.uniform(0.94, 0.98)),
        "crc": float(r.uniform(150, 300)), "omega": float(r.uniform(-math.pi, math.pi)),
        "omega_dot": float(r.uniform(-8.5e-9, -7.5e-9)), "idot": float(r.uniform(-5e-10, 5e-10)),
    }


def example_almanac(sv: int, toe: float, week: int) -> dict:
    """Almanac page values (FIELDS_ALMANAC) that match example_ephemeris(sv):
    the orbit at t_oa = t_oe rounded down to 4096 s."""
    e = example_ephemeris(sv, toe, week)
    toa = int(toe) // 4096 * 4096
    n = math.sqrt(MU / e["sqrt_a"] ** 6) + e["delta_n"]
    m0 = (e["m0"] - n * (toe - toa) + math.pi) % (2 * math.pi) - math.pi
    return {"data_id": 1, "sv_id": sv, "e": e["e"], "toa": toa,
            "delta_i": e["i0"] - 0.30 * math.pi, "omega_dot": e["omega_dot"], "health": 0,
            "sqrt_a": e["sqrt_a"], "omega0": e["omega0"], "omega": e["omega"], "m0": m0,
            "af0": e["af0"], "af1": e["af1"]}


EXAMPLE_IONO_UTC = {
    "alpha0": 1.0244548320770e-08, "alpha1": 1.4901161193848e-08,
    "alpha2": -5.9604644775391e-08, "alpha3": -5.9604644775391e-08,
    "beta0": 86016.0, "beta1": 98304.0, "beta2": -65536.0, "beta3": -327680.0,
    "a1": 0.0, "a0": 0.0, "tot": 61440.0, "wnt": 0, "dt_ls": 18, "wn_lsf": 137,
    "dn": 7, "dt_lsf": 18,
}


def encode_subframe(sf_id: int, tow_count: int, values: dict, d29s: int = 0, d30s: int = 0,
                    tlm: int = 0, filler: Optional[np.ndarray] = None) -> np.ndarray:
    """One subframe (300 bits, 0/1). tow_count = TOW of the NEXT subframe / 6 s.

    filler: data bits (10×24) for all unused fields, e.g. as a stand-in for
    almanac data.
    """
    data = np.zeros((WORDS, 24), dtype=np.uint8)
    if filler is not None:
        data[:] = filler
    data[0, :8] = PREAMBLE
    data[0, 8:22] = [(tlm >> (13 - i)) & 1 for i in range(14)]
    data[1, :17] = [(tow_count >> (16 - i)) & 1 for i in range(17)]
    data[1, 19:22] = [(sf_id >> (2 - i)) & 1 for i in range(3)]
    if sf_id in FIELDS_SF:
        write_fields(data, values, FIELDS_SF[sf_id])
    else:
        write_fields(data, values, FIELDS_PAGE)
        if sf_id == 4 and values.get("sv_id") == SV_ID_IONO:
            write_fields(data, values, FIELDS_IONO_UTC)
        elif sf_id == 4 and values.get("sv_id") == SV_ID_CONFIG:
            write_fields(data, values, FIELDS_CONFIG)
        elif "sqrt_a" in values:
            write_fields(data, values, FIELDS_ALMANAC)
    bits = []
    for w in range(WORDS):
        word = encode_word(data[w], d29s, d30s, solve_t=w in (1, 9))
        bits.append(word)
        d29s, d30s = int(word[28]), int(word[29])
    return np.concatenate(bits)


def encode_message(prn: int, tow_start_s: float, n_bits: int, week: int,
                   eph: Optional[dict] = None, iono_utc: Optional[dict] = None,
                   config: Optional[Dict[int, int]] = None) -> np.ndarray:
    """Bit sequence (0/1) of the navigation message from transmit time tow_start_s
    (multiple of 20 ms).

    Subframe 4 always carries page 18 (ionosphere/UTC) for simplicity (with config, {SV: 4 bits},
    page 25 in its place in the cycle),
    subframe 5 an almanac page of example_almanac, the rest filled with random
    bits. (Important for tracking:
    long runs of zeros without bit changes make bit synchronisation harder.)
    """
    first_sf = int(math.floor(tow_start_s / SUBFRAME_S))
    before = int(round((tow_start_s - first_sf * SUBFRAME_S) * 50))
    count = int(math.ceil((before + n_bits) / BITS_PER_SUBFRAME)) + 1
    if eph is None:
        eph = example_ephemeris(prn, toe_for(tow_start_s), week)
    iono = dict(EXAMPLE_IONO_UTC if iono_utc is None else iono_utc, sv_id=SV_ID_IONO, data_id=1)
    parts = []
    d29s = d30s = 0
    for j in range(count):
        sf_no = first_sf + j
        sf_id = sf_no % 5 + 1
        conf = {**{f"conf{sv}": c for sv, c in config.items()}, "sv_id": SV_ID_CONFIG,
                "data_id": 1} if config and sf_no // 5 % 25 == 24 else None
        values = eph if sf_id <= 3 else ((conf or iono) if sf_id == 4 else
                                         example_almanac(sf_no // 5 % 24 + 1,
                                                         toe_for(tow_start_s), week))
        fill = np.random.default_rng([prn, sf_no]).integers(0, 2, (WORDS, 24)).astype(np.uint8)
        fill[:2] = 0
        b = encode_subframe(sf_id, (sf_no + 1) % 100800, values, d29s, d30s, filler=fill)
        parts.append(b)
        d29s, d30s = int(b[-2]), int(b[-1])
    return np.concatenate(parts)[before:before + n_bits]
