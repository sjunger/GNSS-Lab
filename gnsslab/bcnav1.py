"""Stage 7 – the B-CNAV1 navigation message of BeiDou B1C.

BDS-SIS-ICD-B1C-1.0, sections 6 and 7. One frame = 1800 symbols = 18 s =
one period of the pilot's secondary code, so the tracking already knows where
each frame starts.

    | subframe 1: 72 symbols | subframes 2 + 3 interleaved: 1728 symbols |

* **Subframe 1** (14 bits): PRN (6 bits, BCH(21,6)) and SOH, seconds of the
  hour in 18 s steps (8 bits, BCH(51,8)). Both codes are short: the decoder
  compares the received symbols with all 64 or 256 code words and takes the
  nearest (maximum likelihood).
* **Subframe 2** (600 bits): week, hour of week, IODE/IODC, ephemeris,
  clock, group delays, CRC-24Q. Coded with a 64-ary LDPC(200,100) code.
* **Subframe 3** (264 bits): one of four page types (ionosphere, UTC,
  almanacs, EOP, BDT–GNSS time offsets), CRC-24Q. LDPC(88,44).

The LDPC codes are systematic: the first half of each code word is the
message. With the strong signals of a fix the hard decisions are mostly
right; the parity check then confirms the code word and the CRC the
message. Code words with a failed parity check are repaired by a simple
symbol-flipping decoder that uses the soft values (see _repair); the CRC
decides in the end.

Times: BDT starts on 1 January 2006 (GPS week 1356) and has no leap seconds;
BDT = GPS time − 14 s.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from functools import lru_cache
from importlib import resources
from typing import Dict, List, Optional, Sequence

import numpy as np

from .inav import crc24q

FRAME_SYMBOLS = 1800
SF1_SYMBOLS = 72
BDT_GPS_S = 14.0                 # BDT = GPS time − 14 s
BDT_WEEK_OFFSET = 1356           # GPS week of the BDT origin
MU_BDS = 3.986004418e14          # BDCS [m³/s²]
OMEGA_E_BDS = 7.2921150e-5       # BDCS [rad/s]
A_REF = {3: 27906100.0, 2: 42162200.0, 1: 42162200.0}   # SatType: 3 MEO, 2 IGSO, 1 GEO
PI = 3.1415926535898

# ---------------------------------------------------------------------------
# subframe 1: BCH(21,6) + BCH(51,8)
# ---------------------------------------------------------------------------
G21 = (0, 1, 2, 4)               # g(x) = x^6 + x^4 + x^2 + x + 1 (without x^6)
G51 = (0, 1, 2, 3, 4, 7)         # g(x) = x^8 + x^7 + x^4 + x^3 + x^2 + x + 1


def bch_encode(value: int, k: int, n: int, taps: Sequence[int]) -> np.ndarray:
    """k-stage shift register of ICD figure 6-2: the k message bits (MSB
    first), then the register runs on by s[i] = Σ s[i − k + t], t ∈ taps."""
    s = [(value >> (k - 1 - i)) & 1 for i in range(k)]
    while len(s) < n:
        s.append(sum(s[len(s) - k + t] for t in taps) & 1)
    return np.array(s, dtype=np.int8)


@lru_cache(maxsize=2)
def _bch_table(k: int, n: int, taps: tuple) -> np.ndarray:
    return np.stack([1 - 2 * bch_encode(v, k, n, taps) for v in range(2 ** k)]).astype(np.float32)


def decode_sf1(soft: np.ndarray) -> tuple:
    """Subframe 1 from 72 soft symbols (+ = logic 0). Returns (prn, soh_s, margin):
    margin = distance of the best code word ahead of the second best
    (in units of the mean |soft|), small = unreliable."""
    a = np.abs(soft).mean() or 1.0
    c21 = _bch_table(6, 21, G21) @ soft[:21]
    c51 = _bch_table(8, 51, G51) @ soft[21:]
    s21, s51 = np.sort(c21)[::-1], np.sort(c51)[::-1]
    margin = min(s21[0] - s21[1], s51[0] - s51[1]) / (2 * a)
    return int(np.argmax(c21)), int(np.argmax(c51)) * 18, float(margin)


def encode_sf1(prn: int, soh_s: int) -> np.ndarray:
    return np.concatenate([bch_encode(prn, 6, 21, G21), bch_encode(soh_s // 18, 8, 51, G51)])


# ---------------------------------------------------------------------------
# interleaver (ICD 6.2.2.4): 36 rows × 48 columns, written by rows, read by columns
# ---------------------------------------------------------------------------
@lru_cache(maxsize=1)
def _interleave_map() -> tuple:
    """Positions in the 36×48 array (row-major) of the subframe 2 and 3 symbols."""
    sf2, sf3 = [], []
    for r in range(36):
        cells = [r * 48 + c for c in range(48)]
        if r < 33 and r % 3 == 2:
            sf3 += cells
        else:
            sf2 += cells
    return np.array(sf2), np.array(sf3)


def deinterleave(sym: np.ndarray) -> tuple:
    """1728 received symbols → (1200 subframe 2 symbols, 528 subframe 3 symbols)."""
    arr = np.empty(1728, dtype=sym.dtype)
    rows, cols = np.divmod(np.arange(1728), 36)[::-1]    # symbol j: column j // 36, row j % 36
    arr[rows * 48 + cols] = sym
    i2, i3 = _interleave_map()
    return arr[i2], arr[i3]


def interleave(sf2: np.ndarray, sf3: np.ndarray) -> np.ndarray:
    arr = np.empty(1728, dtype=sf2.dtype)
    i2, i3 = _interleave_map()
    arr[i2], arr[i3] = sf2, sf3
    j = np.arange(1728)
    return arr[(j % 36) * 48 + j // 36]


# ---------------------------------------------------------------------------
# GF(64) and the LDPC parity check
# ---------------------------------------------------------------------------
@lru_cache(maxsize=1)
def _gf() -> tuple:
    """exp/log tables of GF(2^6) with p(x) = 1 + x + x^6 (vector representation)."""
    exp = np.zeros(126, dtype=np.int64)
    log = np.full(64, -1, dtype=np.int64)
    v = 1
    for i in range(63):
        exp[i] = exp[i + 63] = v
        log[v] = i
        v <<= 1
        if v & 0x40:
            v ^= 0x43                     # x^6 = x + 1
    return exp, log


def gf_mul(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    exp, log = _gf()
    a, b = np.asarray(a), np.asarray(b)
    out = exp[(log[a] + log[b]) % 63]
    return np.where((a == 0) | (b == 0), 0, out)


@lru_cache(maxsize=4)
def parity_matrix(n: int) -> tuple:
    """(column indices [m, 4], elements [m, 4]) of H for n = 200 or 88 (B-CNAV1)
    or 96 (B-CNAV2 of B2a)."""
    text = resources.files("gnsslab").joinpath("resources/beidou_bcnav1_ldpc.txt").read_text()
    idx, el = [], []
    for line in text.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        v = [int(x) for x in line.split()]
        if v[0] == n:
            idx.append(v[2:6])
            el.append(v[6:10])
    return np.array(idx), np.array(el)


def bits_to_gf(bits: np.ndarray) -> np.ndarray:
    """6 bits (MSB first) per GF(64) symbol."""
    b = np.asarray(bits, dtype=np.int64).reshape(-1, 6)
    return b @ (1 << np.arange(5, -1, -1))


def syndrome(symbols: np.ndarray, n: int) -> np.ndarray:
    """Check sums of the code word (GF(64) symbols); all zero for a valid word."""
    idx, el = parity_matrix(n)
    prod = gf_mul(el, symbols[idx])
    return np.bitwise_xor.reduce(prod, axis=1)


def _gf_inv(a: int) -> int:
    exp, log = _gf()
    return int(exp[(63 - log[a]) % 63])


@lru_cache(maxsize=4)
def _parity_generator(n: int) -> np.ndarray:
    """P = H2⁻¹·H1 over GF(64): the check symbols are p = P·m (Annex, step 2)."""
    k = n // 2
    idx, el = parity_matrix(n)
    h = np.zeros((k, n), dtype=np.int64)
    for i in range(k):
        h[i, idx[i]] = el[i]
    a = np.concatenate([h[:, k:], h[:, :k]], axis=1)    # [H2 | H1], Gauss-Jordan on H2
    for c in range(k):
        r = c + int(np.nonzero(a[c:, c])[0][0])
        a[[c, r]] = a[[r, c]]
        a[c] = gf_mul(a[c], _gf_inv(int(a[c, c])))
        for r2 in range(k):
            if r2 != c and a[r2, c]:
                a[r2] ^= gf_mul(a[c], a[r2, c])
    return a[:, k:]


def ldpc_encode(bits: np.ndarray) -> np.ndarray:
    """Systematic 64-ary LDPC code word: message bits, then the check bits."""
    m = bits_to_gf(bits)
    p_mat = _parity_generator(2 * m.size)
    p = np.bitwise_xor.reduce(gf_mul(p_mat, m[None, :]), axis=1)
    chk = ((p[:, None] >> np.arange(5, -1, -1)) & 1).reshape(-1)
    return np.concatenate([np.asarray(bits, dtype=np.int8), chk.astype(np.int8)])


# ---------------------------------------------------------------------------
# LDPC decoding: belief propagation over GF(64) (FFT-BP)
# ---------------------------------------------------------------------------
_BITS = (np.arange(64)[:, None] >> np.arange(5, -1, -1)) & 1          # [64, 6], MSB first


@lru_cache(maxsize=1)
def _hadamard() -> np.ndarray:
    """64 × 64 Walsh-Hadamard matrix: the Fourier transform of the group (GF(64), +).
    Adding symbols is XOR, so the distribution of a sum of independent symbols
    is the XOR convolution of theirs – a product after this transform."""
    k = np.arange(64)
    pc = np.vectorize(lambda x: bin(x).count("1"))(k[:, None] & k[None, :])
    return np.where(pc % 2, -1.0, 1.0)


@lru_cache(maxsize=4)
def _graph(n: int) -> tuple:
    """Tanner graph of H: edge arrays (variable, row) and the permutations
    a → h·a and a → h⁻¹·a of every edge's coefficient h."""
    idx, el = parity_matrix(n)
    var = idx.reshape(-1)
    h = el.reshape(-1)
    a = np.arange(64)
    mul = gf_mul(h[:, None], a[None, :])                      # [E, 64]: h·a
    inv = np.array([_gf_inv(int(x)) for x in h])
    div = gf_mul(inv[:, None], a[None, :])                    # [E, 64]: h⁻¹·a
    return var, mul, div, idx.shape


def symbol_llr(soft: np.ndarray) -> np.ndarray:
    """Bit LLRs log P(0)/P(1) of BPSK soft symbols (+ = logic 0) of any scale:
    amplitude and noise from the moments, LLR = 2·A·y/σ²."""
    y = np.asarray(soft, dtype=np.float64)
    a = float(np.mean(np.abs(y)))
    var = max(float(np.mean(y * y)) - a * a, 1e-3 * a * a, 1e-30)
    return 2.0 * a * y / var


def ldpc_decode(soft: np.ndarray, n: int, iterations: int = 40) -> Optional[np.ndarray]:
    """Belief propagation over GF(64) for the 64-ary LDPC codes of B-CNAV1
    (n = 200, 88) and B-CNAV2 (n = 96), as suggested by the ICDs (B1C 6.2.3,
    B2a 6.2.2: "belief propagation or extended min-sum").

    Messages are probability vectors over the 64 symbols. A check node holds
    Σ h_j·x_j = 0: each incoming message is permuted by its h_j, transformed
    (Walsh-Hadamard), the product over the other edges taken and transformed
    back. A variable node multiplies its channel prior with the other
    incoming messages (in the log domain). Stops as soon as the hard decision
    passes the parity check. Returns the bits of the code word or None."""
    llr = symbol_llr(soft).reshape(-1, 6)
    if llr.shape[0] != n:
        raise ValueError(f"{llr.shape[0]} symbols for an LDPC code of length {n}")
    prior = -llr @ _BITS.T.astype(np.float64)                 # log P(a) up to a constant [n, 64]
    hard = np.argmax(prior, axis=1)
    if not syndrome(hard, n).any():
        return _BITS[hard].reshape(-1).astype(np.int8)
    var, mul, div, (rows, deg) = _graph(n)
    wh = _hadamard()
    e_idx = np.arange(var.size)[:, None]
    q = prior[var]                                            # log messages variable → check
    for _ in range(iterations):
        p = np.exp(q - q.max(axis=1, keepdims=True))
        p /= p.sum(axis=1, keepdims=True)
        f = (p[e_idx, div] @ wh).reshape(rows, deg, 64)       # permuted by h, transformed
        out = np.empty_like(f)
        for j in range(deg):                                  # product over the other edges
            others = [i for i in range(deg) if i != j]
            out[:, j] = np.prod(f[:, others], axis=1)
        r = (out.reshape(-1, 64) @ wh) / 64.0                 # back: distribution of h_j·x_j
        r = np.maximum(r[e_idx, mul], 1e-30)                  # un-permute: of x_j
        lr = np.log(r / r.sum(axis=1, keepdims=True))
        total = prior.copy()
        np.add.at(total, var, lr)
        hard = np.argmax(total, axis=1)
        if not syndrome(hard, n).any():
            return _BITS[hard].reshape(-1).astype(np.int8)
        q = total[var] - lr
    return None


def _repair(soft: np.ndarray, n: int, max_flips: int = 3) -> Optional[np.ndarray]:
    """Correct a 64-ary LDPC code word: belief propagation (ldpc_decode), and if
    it does not converge, bit flipping on the least reliable bits until the
    parity check holds (single, then pairs, then triples of the 12 least
    reliable bits). Returns the corrected bits or None.
    """
    hard = (soft < 0).astype(np.int8)
    if not syndrome(bits_to_gf(hard), n).any():
        return hard
    bits = ldpc_decode(soft, n)
    if bits is not None:
        return bits
    weak = np.argsort(np.abs(soft))[:12]
    from itertools import combinations
    for m in range(1, max_flips + 1):
        for comb in combinations(weak, m):
            b = hard.copy()
            b[list(comb)] ^= 1
            if not syndrome(bits_to_gf(b), n).any():
                return b
    return None


def _bits(b: np.ndarray, start: int, n: int, signed: bool = False) -> int:
    v = 0
    for x in b[start:start + n]:
        v = (v << 1) | int(x)
    if signed and v >= 1 << (n - 1):
        v -= 1 << n
    return v


class _Reader:
    def __init__(self, bits: np.ndarray):
        self.b, self.pos = bits, 0

    def u(self, n: int) -> int:
        v = _bits(self.b, self.pos, n)
        self.pos += n
        return v

    def s(self, n: int) -> int:
        v = _bits(self.b, self.pos, n, signed=True)
        self.pos += n
        return v


# subframe 2 (ICD figure 6-6, 6-12 to 6-14, tables 7-2, 7-5, 7-6, 7-8):
# (name, bits, signed, scale); angles in semicircles are converted to rad
_SC = PI
SF2_FIELDS = (
    ("wn", 13, False, 1), ("how", 8, False, 1), ("iodc", 10, False, 1), ("iode", 8, False, 1),
    ("toe", 11, False, 300), ("sat_type", 2, False, 1),
    ("delta_a", 26, True, 2.0 ** -9), ("a_dot", 25, True, 2.0 ** -21),
    ("delta_n0", 17, True, 2.0 ** -44 * _SC), ("delta_n0_dot", 23, True, 2.0 ** -57 * _SC),
    ("m0", 33, True, 2.0 ** -32 * _SC), ("e", 33, False, 2.0 ** -34),
    ("omega", 33, True, 2.0 ** -32 * _SC),
    ("omega0", 33, True, 2.0 ** -32 * _SC), ("i0", 33, True, 2.0 ** -32 * _SC),
    ("omega_dot", 19, True, 2.0 ** -44 * _SC), ("idot", 15, True, 2.0 ** -44 * _SC),
    ("cis", 16, True, 2.0 ** -30), ("cic", 16, True, 2.0 ** -30),
    ("crs", 24, True, 2.0 ** -8), ("crc", 24, True, 2.0 ** -8),
    ("cus", 21, True, 2.0 ** -30), ("cuc", 21, True, 2.0 ** -30),
    ("toc", 11, False, 300), ("af0", 25, True, 2.0 ** -34), ("af1", 22, True, 2.0 ** -50),
    ("af2", 11, True, 2.0 ** -66),
    ("tgd_b2ap", 12, True, 2.0 ** -34), ("isc_b1cd", 12, True, 2.0 ** -34),
    ("tgd_b1cp", 12, True, 2.0 ** -34), ("rev", 7, False, 1),
)
BGTO_FIELDS = (("gnss", 3, False, 1), ("wn0", 13, False, 1), ("t0", 16, False, 16),
               ("a0", 16, True, 2.0 ** -35), ("a1", 13, True, 2.0 ** -51),
               ("a2", 7, True, 2.0 ** -68))


def _parse(r: "_Reader", spec) -> dict:
    out = {}
    for name, n, signed, scale in spec:
        v = r.s(n) if signed else r.u(n)
        out[name] = v * scale if scale != 1 else v
    return out


def _encode(values: dict, spec) -> List[int]:
    bits: List[int] = []
    for name, n, signed, scale in spec:
        v = int(round(values.get(name, 0) / scale))
        lo, hi = (-(1 << (n - 1)), (1 << (n - 1)) - 1) if signed else (0, (1 << n) - 1)
        if not lo <= v <= hi:
            raise ValueError(f"B-CNAV1 field {name}: {values.get(name)} out of range")
        v &= (1 << n) - 1
        bits += [(v >> (n - 1 - i)) & 1 for i in range(n)]
    return bits


def parse_sf2(bits: np.ndarray) -> dict:
    """Subframe 2 message (600 bits incl. CRC) → parameters in SI units (π → rad)."""
    return _parse(_Reader(bits), SF2_FIELDS)


def encode_sf2(values: dict) -> np.ndarray:
    """600 bits of subframe 2 (with CRC) from the parameters (inverse of parse_sf2)."""
    b = _encode(values, SF2_FIELDS)
    b += [(crc24q(b) >> (23 - i)) & 1 for i in range(24)]
    return np.array(b, dtype=np.int8)


# subframe 3 (ICD figures 6-8 to 6-11, 6-15 to 6-21, tables 7-10, 7-13, 7-16 to 7-20)
SF3_HEAD = (("page", 6, False, 1), ("hs", 2, False, 1), ("dif", 1, False, 1),
            ("sif", 1, False, 1), ("aif", 1, False, 1), ("sismai", 4, False, 1))
SISAI_OE = (("sisai_oe", 5, False, 1),)
SISAI_OC = (("top", 11, False, 300), ("sisai_ocb", 5, False, 1), ("sisai_oc1", 3, False, 1),
            ("sisai_oc2", 3, False, 1))
# BDGIM: α1 unsigned, α3–α5 unsigned (α5 with a negative scale factor), the others signed
IONO_FIELDS = (("alpha1", 10, False, 2.0 ** -3), ("alpha2", 8, True, 2.0 ** -3),
               ("alpha3", 8, False, 2.0 ** -3), ("alpha4", 8, False, 2.0 ** -3),
               ("alpha5", 8, False, -2.0 ** -3), ("alpha6", 8, True, 2.0 ** -3),
               ("alpha7", 8, True, 2.0 ** -3), ("alpha8", 8, True, 2.0 ** -3),
               ("alpha9", 8, True, 2.0 ** -3))
UTC_FIELDS = (("a0_utc", 16, True, 2.0 ** -35), ("a1_utc", 13, True, 2.0 ** -51),
              ("a2_utc", 7, True, 2.0 ** -68), ("dt_ls", 8, True, 1), ("tot", 16, False, 16),
              ("wn_ot", 13, False, 1), ("wn_lsf", 13, False, 1), ("dn", 3, False, 1),
              ("dt_lsf", 8, True, 1))
REDUCED_FIELDS = (("prn", 6, False, 1), ("sat_type", 2, False, 1),
                  ("delta_a", 8, True, 2.0 ** 9), ("omega0", 7, True, 2.0 ** -6 * _SC),
                  ("phi0", 7, True, 2.0 ** -6 * _SC), ("health", 8, False, 1))
EOP_FIELDS = (("t_eop", 16, False, 16), ("pm_x", 21, True, 2.0 ** -20),
              ("pm_x_dot", 15, True, 2.0 ** -21), ("pm_y", 21, True, 2.0 ** -20),
              ("pm_y_dot", 15, True, 2.0 ** -21), ("dut1", 31, True, 2.0 ** -24),
              ("dut1_dot", 19, True, 2.0 ** -25))
MIDI_FIELDS = (("prn", 6, False, 1), ("sat_type", 2, False, 1), ("wn_a", 13, False, 1),
               ("toa", 8, False, 2.0 ** 12), ("e", 11, False, 2.0 ** -16),
               ("delta_i", 11, True, 2.0 ** -14 * _SC), ("sqrt_a", 17, False, 2.0 ** -4),
               ("omega0", 16, True, 2.0 ** -15 * _SC),
               ("omega_dot", 11, True, 2.0 ** -33 * _SC),
               ("omega", 16, True, 2.0 ** -15 * _SC), ("m0", 16, True, 2.0 ** -15 * _SC),
               ("af0", 11, True, 2.0 ** -20), ("af1", 10, True, 2.0 ** -37),
               ("health", 8, False, 1))
WNA_TOA = (("wn_a", 13, False, 1), ("toa", 8, False, 2.0 ** 12))
# blocks of each page type: (key in the result or None = top level, fields); then Rev
SF3_PAGES = {
    1: ((None, SISAI_OE), (None, SISAI_OC), ("iono", IONO_FIELDS), ("utc", UTC_FIELDS),
        (None, (("rev", 27, False, 1),))),
    2: ((None, SISAI_OC), (None, WNA_TOA), ("reduced", REDUCED_FIELDS),
        ("reduced", REDUCED_FIELDS), ("reduced", REDUCED_FIELDS), ("reduced", REDUCED_FIELDS),
        (None, (("rev", 30, False, 1),))),
    3: ((None, SISAI_OE), ("eop", EOP_FIELDS), ("bgto", BGTO_FIELDS),
        (None, (("rev", 14, False, 1),))),
    4: ((None, SISAI_OC), ("midi", MIDI_FIELDS), (None, (("rev", 47, False, 1),))),
}
for _p, _blocks in SF3_PAGES.items():
    assert sum(n for f in (SF3_HEAD,) + tuple(b for _, b in _blocks) for _, n, _, _ in f) == 240


def parse_sf3(bits: np.ndarray) -> dict:
    """Subframe 3 page (264 bits incl. CRC) → page type, health and the data blocks:
    page 1 BDGIM ionosphere ("iono") and BDT–UTC ("utc"), page 2 four reduced
    almanacs ("reduced", list), page 3 EOP ("eop") and BGTO ("bgto"), page 4 one
    midi almanac ("midi"). Unknown page types return only the head."""
    r = _Reader(bits)
    f = _parse(r, SF3_HEAD)
    for key, spec in SF3_PAGES.get(f["page"], ()):
        v = _parse(r, spec)
        if key is None:
            f.update(v)
        elif key == "reduced":
            f.setdefault("reduced", []).append(v)
        else:
            f[key] = v
    return f


def encode_sf3(page: int, hs: int = 0, bgto: Optional[dict] = None,
               **blocks) -> np.ndarray:
    """264 bits of a subframe 3 page (with CRC), inverse of parse_sf3. Data
    blocks as keyword arguments (iono, utc, eop, midi, reduced = list of up to 4,
    wn_a/toa of page 2); missing ones are sent as zeros."""
    values = dict(blocks.get("head", {}), page=page, hs=hs)
    b = _encode(values, SF3_HEAD)
    red = list(blocks.get("reduced") or [])
    for key, spec in SF3_PAGES.get(page, ()):
        if key is None:
            v = {k: blocks[k] for k, *_ in spec if k in blocks}
        elif key == "bgto":
            v = bgto or {}
        elif key == "reduced":
            v = red.pop(0) if red else {}
        else:
            v = blocks.get(key) or {}
        b += _encode(v, spec)
    b += [0] * (240 - len(b))
    b += [(crc24q(b) >> (23 - i)) & 1 for i in range(24)]
    return np.array(b, dtype=np.int8)


# ---------------------------------------------------------------------------
# frames of one channel
# ---------------------------------------------------------------------------
@dataclass
class Frame:
    period: int                     # code period of the first symbol
    sample: float
    prn: int
    soh: int                        # seconds of hour [s] (BDT) at the frame start
    sf1_margin: float
    sf2_ok: bool
    sf3_ok: bool
    sf2: Optional[dict] = None
    sf3: Optional[dict] = None
    sow: Optional[float] = None     # BDT second of week at the frame start


@dataclass
class Bcnav1Channel:
    """Decoded B-CNAV1 of one BeiDou satellite."""
    prn: int
    symbols: int
    frames: List[Frame] = field(default_factory=list)
    ephemeris: Optional[dict] = None
    bgto: Dict[int, dict] = field(default_factory=dict)    # GNSS id → BGTO parameters
    iono: Optional[dict] = None     # BDGIM α1–α9 (page 1)
    utc: Optional[dict] = None      # BDT–UTC (page 1)
    eop: Optional[dict] = None      # Earth orientation (page 3)
    almanac: Dict[int, dict] = field(default_factory=dict)  # PRN → almanac (pages 2 and 4)
    week: Optional[int] = None      # BDT week
    note: str = ""
    system: str = "beidou"

    @property
    def crc_errors(self) -> int:
        return sum((not f.sf2_ok) + (not f.sf3_ok) for f in self.frames)

    def time_mark(self) -> Optional[dict]:
        """Code period ↔ transmit time as GPS second of week (start of a frame)."""
        for f in self.frames:
            if f.sow is not None:
                return {"sample": f.sample, "tow_s": (f.sow + BDT_GPS_S) % 604800.0,
                        "period": f.period}
        return None

    def as_dict(self) -> dict:
        return {"prn": self.prn, "system": "beidou", "symbols": self.symbols,
                "frames": [{"period": f.period, "soh": f.soh, "sf2_ok": f.sf2_ok,
                            "sf3_ok": f.sf3_ok, "sow": f.sow} for f in self.frames],
                "crc_errors": self.crc_errors, "week": self.week,
                "time_mark": self.time_mark(), "ephemeris": self.ephemeris,
                "bgto": self.bgto, "iono": self.iono, "utc": self.utc, "eop": self.eop,
                "almanac": self.almanac, "note": self.note}


def _crc_ok(bits: np.ndarray) -> bool:
    return crc24q(bits[:-24]) == _bits(bits, len(bits) - 24, 24)


def decode_channel(track) -> Bcnav1Channel:
    """Frames of one B1C track: needs the secondary code alignment (frame start)."""
    from .tracking import MODE_PLL
    d = track.data
    soft = -np.asarray(d["qd"], dtype=np.float64)          # + = logic 0
    pll = d["mode"] == MODE_PLL
    ch = Bcnav1Channel(prn=track.prn, symbols=int(pll.sum()))
    if track.bit_boundary is None:
        ch.note = "no secondary code alignment (no PLL)"
        return ch
    k0 = track.k0 if hasattr(track, "k0") else 0
    first = (track.bit_boundary - k0) % FRAME_SYMBOLS
    for i in range(first, len(soft) - FRAME_SYMBOLS + 1, FRAME_SYMBOLS):
        if not pll[i:i + FRAME_SYMBOLS].all():
            continue
        s = soft[i:i + FRAME_SYMBOLS]
        prn, soh, margin = decode_sf1(s[:SF1_SYMBOLS])
        s2, s3 = deinterleave(s[SF1_SYMBOLS:])
        fr = Frame(period=k0 + i, sample=float(d["sample"][i]), prn=prn, soh=soh,
                   sf1_margin=margin, sf2_ok=False, sf3_ok=False)
        b2 = _repair(s2, 200)
        if b2 is not None and _crc_ok(b2[:600]):
            fr.sf2_ok, fr.sf2 = True, parse_sf2(b2[:600])
            fr.sow = fr.sf2["how"] * 3600.0 + soh
        b3 = _repair(s3, 88)
        if b3 is not None and _crc_ok(b3[:264]):
            fr.sf3_ok, fr.sf3 = True, parse_sf3(b3[:264])
        ch.frames.append(fr)
    _assign_time(ch)
    _assemble(ch)
    return ch


def _assign_time(ch: Bcnav1Channel) -> None:
    """Spread the time of week over all frames (SOH of each frame, HOW of one)."""
    ref = next((f for f in ch.frames if f.sow is not None), None)
    if ref is None:
        return
    for f in ch.frames:
        if f.sow is None:
            f.sow = (ref.sow + (f.period - ref.period) * 0.01) % 604800.0


def _assemble(ch: Bcnav1Channel) -> None:
    good = [f for f in ch.frames if f.sf2_ok]
    for f in ch.frames:
        if not f.sf3_ok:
            continue
        p = f.sf3
        if "bgto" in p and p["bgto"]["gnss"]:
            ch.bgto[p["bgto"]["gnss"]] = p["bgto"]
        for key in ("iono", "utc", "eop"):
            if key in p:
                setattr(ch, key, dict(p[key], sow=f.sow))
        if "midi" in p and p["midi"]["prn"]:
            ch.almanac[p["midi"]["prn"]] = almanac_from_midi(p["midi"])
        for red in p.get("reduced", []):
            have = ch.almanac.get(red["prn"])
            if red["prn"] and (have is None or have["source"] != "midi"):
                ch.almanac[red["prn"]] = almanac_from_reduced(red, p["wn_a"], p["toa"])
    hs = [f.sf3["hs"] for f in ch.frames if f.sf3_ok]
    if not ch.frames:
        ch.note = f"no complete frame in {ch.symbols} symbols ({ch.symbols / 100:.0f} s)"
        return
    if not good:
        ch.note = f"{len(ch.frames)} frames, no subframe 2 with a valid CRC"
        return
    # newest matched set: IODE = 8 LSBs of IODC (ICD 7.4.3)
    match = [f for f in good if f.sf2["iode"] == f.sf2["iodc"] & 0xFF]
    if not match:
        ch.note = "IODE and IODC do not match yet"
        return
    e = dict(match[-1].sf2)
    ch.week = e["wn"]
    e["week"] = e["wn"] + BDT_WEEK_OFFSET            # as GPS week count
    e["health"] = hs[-1] if hs else 0
    e["tgd"] = e["tgd_b1cp"]                         # the pseudorange comes from the pilot
    e["mu"] = MU_BDS
    e["system"] = "beidou"
    # √A at t_oe, as in the GPS and Galileo ephemerides (plausibility checks)
    e["sqrt_a"] = float(np.sqrt(A_REF.get(e["sat_type"], A_REF[3]) + e["delta_a"]))
    ch.ephemeris = e
    ch.note = "ephemeris complete"


def almanac_from_midi(m: dict) -> dict:
    """Midi almanac (page 4) → common almanac form (see gnsslab.almanac):
    inclination absolute (MEO/IGSO 0.30π + δi, GEO δi), week as GPS week count."""
    i_ref = 0.0 if m["sat_type"] == 1 else 0.30 * PI
    return {"system": "beidou", "prn": m["prn"], "source": "midi",
            "week": m["wn_a"] + BDT_WEEK_OFFSET, "toa": m["toa"], "sqrt_a": m["sqrt_a"],
            "e": m["e"], "i0": i_ref + m["delta_i"], "omega0": m["omega0"],
            "omega_dot": m["omega_dot"], "omega": m["omega"], "m0": m["m0"],
            "af0": m["af0"], "af1": m["af1"], "health": m["health"],
            "sat_type": m["sat_type"]}


def almanac_from_reduced(r: dict, wn_a: int, toa: float) -> dict:
    """Reduced almanac (page 2): circular orbit at A_ref + δA, i = 55° (MEO/IGSO)
    or 0 (GEO), Φ0 = M0 + ω; the other parameters are zero (ICD 7.10)."""
    a = A_REF.get(r["sat_type"], A_REF[3]) + r["delta_a"]
    return {"system": "beidou", "prn": r["prn"], "source": "reduced",
            "week": wn_a + BDT_WEEK_OFFSET, "toa": toa, "sqrt_a": math.sqrt(a), "e": 0.0,
            "i0": 0.0 if r["sat_type"] == 1 else math.radians(55.0), "omega0": r["omega0"],
            "omega_dot": 0.0, "omega": 0.0, "m0": r["phi0"], "af0": 0.0, "af1": 0.0,
            "health": r["health"], "sat_type": r["sat_type"]}


def decode(tracks: Sequence) -> List[Bcnav1Channel]:
    return [decode_channel(tr) for tr in tracks]


# ---------------------------------------------------------------------------
# orbit (ICD table 7-9) and clock (7.5.2)
# ---------------------------------------------------------------------------
def _tk(t: float, t_ref: float) -> float:
    d = t - t_ref
    if d > 302400.0:
        d -= 604800.0
    elif d < -302400.0:
        d += 604800.0
    return d


def eccentric_anomaly(eph: dict, t_bdt: float) -> float:
    tk = _tk(t_bdt, eph["toe"])
    a0 = A_REF.get(eph["sat_type"], A_REF[3]) + eph["delta_a"]
    n0 = math.sqrt(MU_BDS / a0 ** 3)
    n = n0 + eph["delta_n0"] + 0.5 * eph["delta_n0_dot"] * tk
    m = eph["m0"] + n * tk
    e = eph["e"]
    ek = m
    for _ in range(30):
        d = (ek - e * math.sin(ek) - m) / (1 - e * math.cos(ek))
        ek -= d
        if abs(d) < 1e-14:
            break
    return ek


def satellite_position(eph: dict, t_bdt: float) -> np.ndarray:
    """BDCS position [m] of a MEO/IGSO satellite at BDT transmit time (second of week)."""
    tk = _tk(t_bdt, eph["toe"])
    a0 = A_REF.get(eph["sat_type"], A_REF[3]) + eph["delta_a"]
    ak = a0 + eph["a_dot"] * tk
    e = eph["e"]
    ek = eccentric_anomaly(eph, t_bdt)
    v = math.atan2(math.sqrt(1 - e * e) * math.sin(ek), math.cos(ek) - e)
    phi = v + eph["omega"]
    s2, c2 = math.sin(2 * phi), math.cos(2 * phi)
    u = phi + eph["cus"] * s2 + eph["cuc"] * c2
    r = ak * (1 - e * math.cos(ek)) + eph["crs"] * s2 + eph["crc"] * c2
    i = eph["i0"] + eph["idot"] * tk + eph["cis"] * s2 + eph["cic"] * c2
    x, y = r * math.cos(u), r * math.sin(u)
    om = eph["omega0"] + (eph["omega_dot"] - OMEGA_E_BDS) * tk - OMEGA_E_BDS * eph["toe"]
    return np.array([x * math.cos(om) - y * math.cos(i) * math.sin(om),
                     x * math.sin(om) + y * math.cos(i) * math.cos(om),
                     y * math.sin(i)])


def clock_correction(eph: dict, t_bdt: float) -> float:
    """Δt_sv [s] incl. the relativistic term and TGD_B1Cp (pilot pseudorange)."""
    dt = _tk(t_bdt, eph["toc"])
    a0 = A_REF.get(eph["sat_type"], A_REF[3]) + eph["delta_a"]
    ak = a0 + eph["a_dot"] * _tk(t_bdt, eph["toe"])
    f = -2.0 * math.sqrt(MU_BDS) / 299792458.0 ** 2
    dtr = f * eph["e"] * math.sqrt(ak) * math.sin(eccentric_anomaly(eph, t_bdt))
    return eph["af0"] + eph["af1"] * dt + eph["af2"] * dt * dt + dtr - eph["tgd_b1cp"]


# ---------------------------------------------------------------------------
# encoder for synthetic signals
# ---------------------------------------------------------------------------
def example_ephemeris(prn: int, toe: float, week_bdt: int) -> dict:
    """Plausible MEO ephemeris (orbit plane and position along it depend on the PRN)."""
    k = prn % 24
    return {"wn": week_bdt, "iode": 22, "iodc": 22, "toe": toe, "toc": toe, "sat_type": 3,
            "delta_a": 150.0 + 7.0 * k, "a_dot": 0.0, "delta_n0": 3.5e-9, "delta_n0_dot": 0.0,
            "m0": -PI + (2 * PI / 24) * k * 7 % (2 * PI), "e": 0.0005 + 1e-5 * k,
            "omega": 0.3 + 0.05 * k, "omega0": -PI + (2 * PI / 3) * (k % 3) + 0.1,
            "i0": 0.96 + 0.002 * (k % 5), "omega_dot": -6.7e-9, "idot": 1e-10,
            "cis": 1e-8, "cic": -2e-8, "crs": 20.0, "crc": 180.0, "cus": 5e-6, "cuc": -1e-6,
            "af0": 2e-4 + 1e-5 * k, "af1": 1e-12, "af2": 0.0,
            "tgd_b2ap": -3e-9, "isc_b1cd": 1e-9, "tgd_b1cp": 5e-9}


EXAMPLE_BDGIM = {"alpha1": 14.0, "alpha2": -1.5, "alpha3": 2.25, "alpha4": 1.0,
                 "alpha5": -3.0, "alpha6": 0.5, "alpha7": -0.25, "alpha8": 0.75,
                 "alpha9": -0.5}
EXAMPLE_UTC = {"a0_utc": -5e-9, "a1_utc": 0.0, "a2_utc": 0.0, "dt_ls": 4, "tot": 0,
               "wn_ot": 0, "wn_lsf": 0, "dn": 0, "dt_lsf": 4}


def example_sf3(eph: dict, prn: int) -> Dict[int, dict]:
    """Subframe 3 contents of the encoder: BDGIM and UTC (page 1), a reduced
    almanac (page 2) and a midi almanac (page 4) of the satellite itself,
    derived from its ephemeris at t_oe."""
    toa = int(eph["toe"]) // 4096 * 4096
    a = A_REF.get(eph["sat_type"], A_REF[3]) + eph["delta_a"]
    n = math.sqrt(MU_BDS / a ** 3) + eph["delta_n0"]
    m0 = (eph["m0"] - n * (eph["toe"] - toa) + PI) % (2 * PI) - PI      # mean anomaly at t_oa
    midi = {"prn": prn, "sat_type": eph["sat_type"], "wn_a": eph["wn"], "toa": toa,
            "e": eph["e"], "delta_i": eph["i0"] - 0.30 * PI, "sqrt_a": math.sqrt(a),
            "omega0": eph["omega0"], "omega_dot": eph["omega_dot"], "omega": eph["omega"],
            "m0": m0, "af0": eph["af0"], "af1": 0.0, "health": 0}
    red = {"prn": prn, "sat_type": eph["sat_type"], "delta_a": eph["delta_a"],
           "omega0": eph["omega0"], "phi0": (m0 + eph["omega"] + PI) % (2 * PI) - PI,
           "health": 0}
    return {1: {"iono": EXAMPLE_BDGIM, "utc": EXAMPLE_UTC},
            2: {"wn_a": eph["wn"], "toa": toa, "reduced": [red]},
            4: {"midi": midi}}


def encode_frame(prn: int, sow: float, eph: dict, page: int = 1,
                 bgto: Optional[dict] = None, sf3: Optional[Dict[int, dict]] = None
                 ) -> np.ndarray:
    """One B-CNAV1 frame (1800 bits) that starts at BDT second of week `sow` (multiple of 18).
    sf3: page type → data blocks of encode_sf3 (default: example_sf3)."""
    sf1 = encode_sf1(prn, int(sow) % 3600)
    sf2 = encode_sf2(dict(eph, how=int(sow) // 3600 % 168))
    blocks = (example_sf3(eph, prn) if sf3 is None else sf3).get(page, {})
    b3 = encode_sf3(page, bgto=bgto, **blocks)
    return np.concatenate([sf1, interleave(ldpc_encode(sf2), ldpc_encode(b3))])


def encode_symbols(eph: dict, prn: int, sow_start: float, n_symbols: int,
                   bgto: Optional[dict] = None,
                   sf3: Optional[Dict[int, dict]] = None) -> np.ndarray:
    """Data symbols (±1, logic 0 → +1) from a frame start on; pages 1, 3, 2, 4 in turn."""
    out, sow, j = [], float(sow_start), 0
    while sum(map(len, out)) < n_symbols:
        page = (1, 3, 2, 4)[j % 4]
        out.append(1.0 - 2.0 * encode_frame(prn, sow, eph, page, bgto if page == 3 else None,
                                            sf3))
        sow, j = (sow + 18.0) % 604800.0, j + 1
    return np.concatenate(out)[:n_symbols].astype(np.float32)
