"""C/A code generator for GPS L1 (PRN 1–32) according to IS-GPS-200 and for
SBAS satellites such as EGNOS (PRN 120–148, RTCA DO-229).

The C/A code is a Gold code of length 1023, formed from two 10-stage
shift registers:

  G1 = 1 + x^3 + x^10
  G2 = 1 + x^2 + x^3 + x^6 + x^8 + x^9 + x^10

Each satellite taps G2 at two specific stages (phase selector); the XOR of
these taps equals a satellite-specific delay of the G2 code. Result: 32
nearly orthogonal codes.

Convention: logic value 0 -> +1, logic value 1 -> -1.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np

from .constants import CODE_LEN, F_CHIP

# G2 taps (phase selector) for PRN 1–32 per IS-GPS-200, table 3-Ia
G2_TAPS = {
    1: (2, 6),   2: (3, 7),   3: (4, 8),   4: (5, 9),   5: (1, 9),
    6: (2, 10),  7: (1, 8),   8: (2, 9),   9: (3, 10), 10: (2, 3),
    11: (3, 4),  12: (5, 6),  13: (6, 7),  14: (7, 8),  15: (8, 9),
    16: (9, 10), 17: (1, 4),  18: (2, 5),  19: (3, 6),  20: (4, 7),
    21: (5, 8),  22: (6, 9),  23: (1, 3),  24: (4, 6),  25: (5, 7),
    26: (6, 8),  27: (7, 9),  28: (8, 10), 29: (1, 6),  30: (2, 7),
    31: (3, 8),  32: (4, 9),
}

# First 10 chips (octal) per IS-GPS-200, table 3-Ia – used as check values
FIRST_CHIPS_OCTAL = {
    1: 0o1440,  2: 0o1620,  3: 0o1710,  4: 0o1744,  5: 0o1133,  6: 0o1455,
    7: 0o1131,  8: 0o1454,  9: 0o1626, 10: 0o1504, 11: 0o1642, 12: 0o1750,
    13: 0o1764, 14: 0o1772, 15: 0o1775, 16: 0o1776, 17: 0o1156, 18: 0o1467,
    19: 0o1633, 20: 0o1715, 21: 0o1746, 22: 0o1763, 23: 0o1063, 24: 0o1706,
    25: 0o1743, 26: 0o1761, 27: 0o1770, 28: 0o1774, 29: 0o1127, 30: 0o1453,
    31: 0o1625, 32: 0o1712,
}


# SBAS (EGNOS, WAAS, …): same Gold code family, the G2 code is delayed by a
# number of chips instead of being tapped (RTCA DO-229, appendix A).
SBAS_G2_DELAY = {
    120: 145, 121: 175, 122: 52, 123: 21, 124: 237, 125: 235, 126: 886, 127: 657,
    128: 634, 129: 762, 130: 355, 131: 1012, 132: 176, 133: 603, 134: 130, 135: 359,
    136: 595, 137: 68, 138: 386, 139: 797, 140: 456, 141: 499, 142: 883, 143: 307,
    144: 127, 145: 211, 146: 121, 147: 118, 148: 163,
}
# PRN 149–158 are left out: the delays and check values available here do not
# agree for them; EGNOS uses PRNs from the range 120–138.


def _register(taps_fb, n=1023) -> np.ndarray:
    """Output sequence (stage 10) of a 10-stage register started with all ones."""
    reg = [1] * 10
    out = np.empty(n, dtype=np.uint8)
    for i in range(n):
        out[i] = reg[9]
        fb = 0
        for t in taps_fb:
            fb ^= reg[t - 1]
        reg = [fb] + reg[:9]
    return out


@lru_cache(maxsize=None)
def ca_code_bits(prn: int) -> np.ndarray:
    """C/A code as logic sequence (0/1, uint8, 1023 chips)."""
    if prn in SBAS_G2_DELAY:
        g1 = _register((3, 10))
        g2 = _register((2, 3, 6, 8, 9, 10))
        bits = g1 ^ np.roll(g2, SBAS_G2_DELAY[prn])
        bits.setflags(write=False)
        return bits
    if prn not in G2_TAPS:
        raise ValueError(f"invalid PRN {prn} (allowed: 1–32, SBAS 120–148)")
    g1 = [1] * 10
    g2 = [1] * 10
    t1, t2 = G2_TAPS[prn]
    bits = np.empty(CODE_LEN, dtype=np.uint8)
    for i in range(CODE_LEN):
        bits[i] = g1[9] ^ g2[t1 - 1] ^ g2[t2 - 1]
        fb1 = g1[2] ^ g1[9]
        fb2 = g2[1] ^ g2[2] ^ g2[5] ^ g2[7] ^ g2[8] ^ g2[9]
        g1 = [fb1] + g1[:9]
        g2 = [fb2] + g2[:9]
    bits.setflags(write=False)
    return bits


def ca_code(prn: int) -> np.ndarray:
    """C/A code as ±1 sequence (float32, 1023 chips)."""
    return (1.0 - 2.0 * ca_code_bits(prn)).astype(np.float32)


def sampled_code(prn: int, fs: float, n: int, code_phase: float = 0.0,
                 chip_rate: float = F_CHIP) -> np.ndarray:
    """C/A code sampled at rate fs for n samples.

    code_phase: code phase [chips] at the first sample
    chip_rate:  chip rate [chips/s] (including code Doppler if desired)
    """
    code = ca_code(prn)
    chips = code_phase + np.arange(n) * (chip_rate / fs)
    idx = np.floor(chips).astype(np.int64) % CODE_LEN
    return code[idx]


def first_chips_octal(prn: int, count: int = 10) -> int:
    """The first `count` chips (logic values) as a number – for comparison with IS-GPS-200."""
    value = 0
    for b in ca_code_bits(prn)[:count]:
        value = (value << 1) | int(b)
    return value
