"""Stage 7, step 7: BeiDou B1I – ranging codes and signal constants.

Source: BDS-SIS-ICD-B1I-3.0 (China Satellite Navigation Office, 2019).

B1I is sent by BeiDou-2 and BeiDou-3 (MEO, IGSO and GEO) on 1561.098 MHz:
BPSK, 2.046 Mcps, 2046 chips (1 ms). The code is a balanced Gold code of
two 11-bit shift registers (G1, G2) cut by its last chip (ICD 4.3). Each
satellite selects a phase of G2 by adding two or three of its stages
(table 4-1).

MEO/IGSO satellites send the D1 message (50 bit/s) with a 20-bit
Neumann-Hoffman secondary code on top (1 kbps, one chip per code period);
GEO satellites send D2 (500 bit/s) without it (ICD 5.1, 5.2.1).
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np

F_CARRIER = 1561.098e6
F_CHIP = 2.046e6
CODE_LEN = 2046
PERIOD_MS = 1
PERIOD_S = 1e-3
NH = np.array([0, 0, 0, 0, 0, 1, 0, 0, 1, 1, 0, 1, 0, 1, 0, 0, 1, 1, 1, 0], dtype=np.int8)
NH_SIGN = (1 - 2 * NH).astype(np.float32)        # logic 0 → +1
BIT_MS = 20                                      # D1: 20 code periods per bit
GEO_PRNS = (1, 2, 3, 4, 5, 59, 60, 61, 62, 63)
PRNS = tuple(range(1, 64))

# G1(X) = 1+X+X7+X8+X9+X10+X11, G2(X) = 1+X+X2+X3+X4+X5+X8+X9+X11 (ICD 4.3):
# feedback from these stages into stage 1, output of G1 from stage 11.
G1_TAPS = (1, 7, 8, 9, 10, 11)
G2_TAPS = (1, 2, 3, 4, 5, 8, 9, 11)
INIT = (0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0)         # stages 1 … 11

# phase assignment of G2: stages added for the output (ICD table 4-1)
G2_PHASE = {
    1: (1, 3), 2: (1, 4), 3: (1, 5), 4: (1, 6), 5: (1, 8), 6: (1, 9), 7: (1, 10), 8: (1, 11),
    9: (2, 7), 10: (3, 4), 11: (3, 5), 12: (3, 6), 13: (3, 8), 14: (3, 9), 15: (3, 10),
    16: (3, 11), 17: (4, 5), 18: (4, 6), 19: (4, 8), 20: (4, 9), 21: (4, 10), 22: (4, 11),
    23: (5, 6), 24: (5, 8), 25: (5, 9), 26: (5, 10), 27: (5, 11), 28: (6, 8), 29: (6, 9),
    30: (6, 10), 31: (6, 11), 32: (8, 9), 33: (8, 10), 34: (8, 11), 35: (9, 10), 36: (9, 11),
    37: (10, 11), 38: (1, 2, 7), 39: (1, 3, 4), 40: (1, 3, 6), 41: (1, 3, 8), 42: (1, 3, 10),
    43: (1, 3, 11), 44: (1, 4, 5), 45: (1, 4, 9), 46: (1, 5, 6), 47: (1, 5, 8), 48: (1, 5, 10),
    49: (1, 5, 11), 50: (1, 6, 9), 51: (1, 8, 9), 52: (1, 9, 10), 53: (1, 9, 11),
    54: (2, 3, 7), 55: (2, 5, 7), 56: (2, 7, 9), 57: (3, 4, 5), 58: (3, 4, 9), 59: (3, 5, 6),
    60: (3, 5, 8), 61: (3, 5, 10), 62: (3, 5, 11), 63: (3, 6, 9),
}


def _run(taps, out_stages, n=CODE_LEN) -> np.ndarray:
    reg = list(INIT)
    out = np.empty(n, dtype=np.int8)
    for i in range(n):
        v = 0
        for s in out_stages:
            v ^= reg[s - 1]
        out[i] = v
        fb = 0
        for s in taps:
            fb ^= reg[s - 1]
        reg = [fb] + reg[:-1]
    return out


@lru_cache(maxsize=64)
def b1i_code_bits(prn: int) -> np.ndarray:
    """Chips (0/1) of the B1I ranging code of PRN 1–63."""
    if prn not in G2_PHASE:
        raise ValueError(f"B1I PRN {prn} outside 1–63")
    g1 = _run(G1_TAPS, (11,))
    g2 = _run(G2_TAPS, G2_PHASE[prn])
    return (g1 ^ g2).astype(np.int8)


def b1i_code(prn: int) -> np.ndarray:
    """Chips as ±1 (logic 0 → +1)."""
    return (1 - 2 * b1i_code_bits(prn)).astype(np.float32)


def octal_chips(prn: int, count: int = 12) -> str:
    """First `count` chips in octal (for comparison with other receivers)."""
    bits = b1i_code_bits(prn)[:count]
    return format(int("".join(map(str, bits)), 2), "o")


def sampled_code(prn: int, fs: float, n: int, code_phase: float = 0.0,
                 chip_rate: float = F_CHIP) -> np.ndarray:
    chips = code_phase + np.arange(n) * (chip_rate / fs)
    return b1i_code(prn)[np.floor(chips).astype(np.int64) % CODE_LEN]


def replicas(prn: int, fs: float, n: int) -> np.ndarray:
    return sampled_code(prn, fs, n)[None, :]


def is_geo(prn: int) -> bool:
    return prn in GEO_PRNS


def acq_params(fs: float = 4e6, ms: int = 20, **kw):
    """Acquisition settings for B1I: 1 ms blocks like GPS (NH flips do not
    matter for the non-coherent sum)."""
    from .acquisition import AcqParams
    kw.setdefault("prns", PRNS)
    return AcqParams(fs=fs, ms=ms, system="b1i", **kw)
