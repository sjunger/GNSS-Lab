"""C/A-Code-Generator für GPS-L1 (PRN 1–32) nach IS-GPS-200.

Der C/A-Code ist ein Gold-Code der Länge 1023, gebildet aus zwei
10-stufigen Schieberegistern:

  G1 = 1 + x^3 + x^10
  G2 = 1 + x^2 + x^3 + x^6 + x^8 + x^9 + x^10

Jeder Satellit greift G2 an zwei eigenen Stellen ab (Phase Selector);
das XOR dieser Abgriffe entspricht einer satellitenspezifischen
Verzögerung des G2-Codes. Ergebnis: 32 nahezu orthogonale Codes.

Konvention: Logikwert 0 -> +1, Logikwert 1 -> -1.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np

from .konstanten import CODE_LEN, F_CHIP

# G2-Abgriffe (Phase Selector) für PRN 1–32 laut IS-GPS-200, Tabelle 3-Ia
G2_TAPS = {
    1: (2, 6),   2: (3, 7),   3: (4, 8),   4: (5, 9),   5: (1, 9),
    6: (2, 10),  7: (1, 8),   8: (2, 9),   9: (3, 10), 10: (2, 3),
    11: (3, 4),  12: (5, 6),  13: (6, 7),  14: (7, 8),  15: (8, 9),
    16: (9, 10), 17: (1, 4),  18: (2, 5),  19: (3, 6),  20: (4, 7),
    21: (5, 8),  22: (6, 9),  23: (1, 3),  24: (4, 6),  25: (5, 7),
    26: (6, 8),  27: (7, 9),  28: (8, 10), 29: (1, 6),  30: (2, 7),
    31: (3, 8),  32: (4, 9),
}

# Erste 10 Chips (oktal) laut IS-GPS-200, Tabelle 3-Ia – dienen als Prüfwerte
ERSTE_CHIPS_OKTAL = {
    1: 0o1440,  2: 0o1620,  3: 0o1710,  4: 0o1744,  5: 0o1133,  6: 0o1455,
    7: 0o1131,  8: 0o1454,  9: 0o1626, 10: 0o1504, 11: 0o1642, 12: 0o1750,
    13: 0o1764, 14: 0o1772, 15: 0o1775, 16: 0o1776, 17: 0o1156, 18: 0o1467,
    19: 0o1633, 20: 0o1715, 21: 0o1746, 22: 0o1763, 23: 0o1063, 24: 0o1706,
    25: 0o1743, 26: 0o1761, 27: 0o1770, 28: 0o1774, 29: 0o1127, 30: 0o1453,
    31: 0o1625, 32: 0o1712,
}


@lru_cache(maxsize=None)
def ca_code_bits(prn: int) -> np.ndarray:
    """C/A-Code als Logikfolge (0/1, uint8, 1023 Chips)."""
    if prn not in G2_TAPS:
        raise ValueError(f"PRN {prn} ungültig (erlaubt: 1–32)")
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
    """C/A-Code als ±1-Folge (float32, 1023 Chips)."""
    return (1.0 - 2.0 * ca_code_bits(prn)).astype(np.float32)


def sampled_code(prn: int, fs: float, n: int, code_phase: float = 0.0,
                 chip_rate: float = F_CHIP) -> np.ndarray:
    """C/A-Code mit Abtastrate fs auf n Samples abgetastet.

    code_phase: Codephase [Chips] beim ersten Sample
    chip_rate:  Chiprate [Chips/s] (inkl. Code-Doppler, falls gewünscht)
    """
    code = ca_code(prn)
    chips = code_phase + np.arange(n) * (chip_rate / fs)
    idx = np.floor(chips).astype(np.int64) % CODE_LEN
    return code[idx]


def erste_chips_oktal(prn: int, anzahl: int = 10) -> int:
    """Die ersten `anzahl` Chips (Logikwerte) als Zahl – zum Vergleich mit IS-GPS-200."""
    wert = 0
    for b in ca_code_bits(prn)[:anzahl]:
        wert = (wert << 1) | int(b)
    return wert
