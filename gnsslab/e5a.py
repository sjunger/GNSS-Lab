"""Stage 10: Galileo E5a – codes, secondary codes, band and constants.

Source: Galileo OS SIS ICD, issue 2.1 (November 2023), sections 2.3, 3.4–3.5.

E5a (1176.45 MHz, the carrier of GPS L5) is the lower half of the AltBOC E5
signal. Received on its own, around 1176.45 MHz, it looks like L5: two
components of equal power in quadrature,

* **E5a-I** with the F/NAV navigation data: 25 bit/s, rate-½ convolutional
  code → 50 symbols/s; every 20-ms symbol is multiplied by the 20-chip
  secondary code CS20 = 842E9 (hex; one chip per 1-ms code period, the same
  for all satellites),
* **E5a-Q**, a data-free pilot with a 100-chip secondary code of its own per
  satellite (CS100n, n = code number).

Codes. 10230 chips at 10.23 Mchip/s (1 ms), the sum of two 14-stage shift
registers (feedback taps 40503 and 50661 octal, ICD table 15), both reset
after 10230 chips. Register 1 starts with all ones, register 2 with the
satellite's start value of table 16 (E5a-I) or 17 (E5a-Q). Convention of
the ICD (figures 10–12): bit j of the octal tap word (LSB = j 0) is the tap
of stage j; bit j−1 of the start value is the start of stage j; the output
is stage 14, the feedback goes into stage 1. The tables also give the first
24 chips – the tests compare all 100 codes.

GNSS-Lab tracks E5a-I like GPS L5 I5: CS20 is found from the sign changes,
wiped off, and 20-ms symbols follow. E5a-Q is generated in synthetic
signals; the receiver leaves it unused (3 dB).
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np

F_E5A = 1176.45e6
F_CHIP = 10.23e6
CODE_LEN = 10230
PERIOD_MS = 1
F_CENTER = F_E5A                # centre of the band recording (the L5 band)
FS_BAND = 20e6
FILTER_HZ = 20e6
PPM_REF = F_E5A                 # carrier for the code Doppler and the ppm conversion
SYMBOL_MS = 20                  # F/NAV symbol (50 sps)
PRNS = tuple(range(1, 37))
N_CODES = 50
REGISTER = 14
TAPS_1, TAPS_2 = 0o40503, 0o50661

CS20 = np.array([int(b) for b in f"{0x842E9:020b}"], dtype=np.int8)
CS20_SIGN = (1 - 2 * CS20).astype(np.float32)

# base register 2 start value (octal) and the first 24 chips (hex), table 16
START_I = {
    1: (0o30305, 0x3CEA9D), 2: (0o14234, 0x9D8CF1), 3: (0o27213, 0x45D1C8), 4: (0o20577, 0x7A0133),
    5: (0o23312, 0x64D423), 6: (0o33463, 0x23300D), 7: (0o15614, 0x91CEF2), 8: (0o12537, 0xAA82DC),
    9: (0o01527, 0xF2A17D), 10: (0o30236, 0x3D84AE), 11: (0o27344, 0x446D38), 12: (0o07272, 0xC514F2),
    13: (0o36377, 0x0C0184), 14: (0o17046, 0x8767E0), 15: (0o06434, 0xCB8EFF), 16: (0o15405, 0x93EBCD),
    17: (0o24252, 0x5D55CE), 18: (0o11631, 0xB19B7C), 19: (0o24776, 0x5805FC), 20: (0o00630, 0xF99EA1),
    21: (0o11560, 0xB23CE5), 22: (0o17272, 0x8515E8), 23: (0o27445, 0x436822), 24: (0o31702, 0x30F77B),
    25: (0o13012, 0xA7D629), 26: (0o14401, 0x9BFAC7), 27: (0o34727, 0x18A25B), 28: (0o22627, 0x69A39F),
    29: (0o30623, 0x39B27D), 30: (0o27256, 0x454598), 31: (0o01520, 0xF2BC62), 32: (0o14211, 0x9DDBC6),
    33: (0o31465, 0x332827), 34: (0o22164, 0x6E2FCA), 35: (0o33516, 0x22C6D5), 36: (0o02737, 0xE881D9),
    37: (0o21316, 0x74C4DB), 38: (0o35425, 0x13AB03), 39: (0o35633, 0x119323), 40: (0o24655, 0x594886),
    41: (0o14054, 0x9F4D89), 42: (0o27027, 0x47A3C0), 43: (0o06604, 0xC9ED53), 44: (0o31455, 0x334994),
    45: (0o34465, 0x1B2A30), 46: (0o25273, 0x5513F3), 47: (0o20763, 0x7831C1), 48: (0o31721, 0x30B93A),
    49: (0o17312, 0x84D5B4), 50: (0o13277, 0xA5029C),
}
# the same for E5a-Q, table 17
START_Q = {
    1: (0o25652, 0x515537), 2: (0o05142, 0xD67539), 3: (0o24723, 0x58B2E5), 4: (0o31751, 0x305914),
    5: (0o27366, 0x442710), 6: (0o24660, 0x593CF8), 7: (0o33655, 0x214AD7), 8: (0o27450, 0x435EA6),
    9: (0o07626, 0xC1A7D5), 10: (0o01705, 0xF0E94A), 11: (0o12717, 0xA8C239), 12: (0o32122, 0x2EB63B),
    13: (0o16075, 0x8F0A46), 14: (0o16644, 0x896DD4), 15: (0o37556, 0x0245F1), 16: (0o02477, 0xEB0160),
    17: (0o02265, 0xED28B3), 18: (0o06430, 0xCB9F5B), 19: (0o25046, 0x576592), 20: (0o12735, 0xA88811),
    21: (0o04262, 0xDD3649), 22: (0o11230, 0xB59F42), 23: (0o00037, 0xFF81F6), 24: (0o06137, 0xCE8128),
    25: (0o04312, 0xDCD55C), 26: (0o20606, 0x79E450), 27: (0o11162, 0xB63460), 28: (0o22252, 0x6D562B),
    29: (0o30533, 0x3A9010), 30: (0o24614, 0x59CD72), 31: (0o07767, 0xC0211A), 32: (0o32705, 0x28EB96),
    33: (0o05052, 0xD7554B), 34: (0o27553, 0x425126), 35: (0o03711, 0xE0DAFB), 36: (0o02041, 0xEF79F2),
    37: (0o34775, 0x18085D), 38: (0o05274, 0xD50CD8), 39: (0o37356, 0x0447B9), 40: (0o16205, 0x8DE877),
    41: (0o36270, 0x0D1FA0), 42: (0o06600, 0xC9FCF7), 43: (0o26773, 0x48116D), 44: (0o17375, 0x840BCC),
    45: (0o35267, 0x152004), 46: (0o36255, 0x0D4897), 47: (0o12044, 0xAF6D25), 48: (0o26442, 0x4B7593),
    49: (0o21621, 0x71BB1B), 50: (0o25411, 0x53DA0E),
}
# secondary codes CS100n of E5a-Q (n = code number), table 20
CS100 = {
    1: "83F6F69D8F6E15411FB8C9B1C", 2: "66558BD3CE0C7792E83350525", 3: "59A025A9C1AF0651B779A8381",
    4: "D3A32640782F7B18E4DF754B7", 5: "B91FCAD7760C218FA59348A93", 6: "BAC77E933A779140F094FBF98",
    7: "537785DE280927C6B58BA6776", 8: "EFCAB4B65F38531ECA22257E2", 9: "79F8CAE838475EA5584BEFC9B",
    10: "CA5170FEA3A810EC606B66494", 11: "1FC32410652A2C49BD845E567", 12: "FE0A9A7AFDAC44E42CB95D261",
    13: "B03062DC2B71995D5AD8B7DBE", 14: "F6C398993F598E2DF4235D3D5", 15: "1BB2FB8B5BF24395C2EF3C5A1",
    16: "2F920687D238CC7046EF6AFC9", 17: "34163886FC4ED7F2A92EFDBB8", 18: "66A872CE47833FB2DFD5625AD",
    19: "99D5A70162C920A4BB9DE1CA8", 20: "81D71BD6E069A7ACCBEDC66CA", 21: "A654524074A9E6780DB9D3EC6",
    22: "C3396A101BEDAF623CFC5BB37", 23: "C3D4AB211DF36F2111F2141CD", 24: "3DFF25EAE761739265AF145C1",
    25: "994909E0757D70CDE389102B5", 26: "B938535522D119F40C25FDAEC", 27: "C71AB549C0491537026B390B7",
    28: "0CDB8C9E7B53F55F5B0A0597B", 29: "61C5FA252F1AF81144766494F", 30: "626027778FD3C6BB4BAA7A59D",
    31: "E745412FF53DEBD03F1C9A633", 32: "3592AC083F3175FA724639098", 33: "52284D941C3DCAF2721DDB1FD",
    34: "73B3D8F0AD55DF4FE814ED890", 35: "94BF16C83BD7462F6498E0282", 36: "A8C3DE1AC668089B0B45B3579",
    37: "E23FFC2DD2C14388AD8D6BEC8", 38: "F2AC871CDF89DDC06B5960D2B", 39: "06191EC1F622A77A526868BA1",
    40: "22D6E2A768E5F35FFC8E01796", 41: "25310A06675EB271F2A09EA1D", 42: "9F7993C621D4BEC81A0535703",
    43: "D62999EACF1C99083C0B4A417", 44: "F665A7EA441BAA4EA0D01078C", 45: "46F3D3043F24CDEABD6F79543",
    46: "E2E3E8254616BD96CEFCA651A", 47: "E548231A82F9A01A19DB5E1B2", 48: "265C7F90A16F49EDE2AA706C8",
    49: "364A3A9EB0F0481DA0199D7EA", 50: "9810A7A898961263A0F749F56",
}


def _register(taps: int, start: int, n: int) -> np.ndarray:
    """n output chips of a 14-stage register in the ICD convention."""
    tap = [(taps >> j) & 1 for j in range(REGISTER + 1)]          # tap[j], j = 1 … 14
    c = [None] + [(start >> (j - 1)) & 1 for j in range(1, REGISTER + 1)]
    out = np.empty(n, dtype=np.int8)
    for i in range(n):
        out[i] = c[REGISTER]
        fb = 0
        for j in range(1, REGISTER + 1):
            if tap[j]:
                fb ^= c[j]
        c = [None, fb] + c[1:REGISTER]
    return out


@lru_cache(maxsize=1)
def _register_1() -> np.ndarray:
    return _register(TAPS_1, (1 << REGISTER) - 1, CODE_LEN)


@lru_cache(maxsize=128)
def code_bits(prn: int, comp: str = "I") -> np.ndarray:
    """Chips (0/1) of the E5a-I or E5a-Q primary code number 1–50."""
    table = START_I if comp == "I" else START_Q
    if prn not in table:
        raise ValueError(f"E5a code {prn} outside 1–{N_CODES}")
    bits = _register_1() ^ _register(TAPS_2, table[prn][0], CODE_LEN)
    bits.setflags(write=False)
    return bits


def code(prn: int, comp: str = "I") -> np.ndarray:
    """Chips as ±1 (logic 0 → +1)."""
    return (1 - 2 * code_bits(prn, comp)).astype(np.float32)


def first_chips_hex(prn: int, comp: str = "I") -> str:
    """The first 24 chips as hex, as in tables 16/17."""
    return "%06X" % int("".join(str(int(b)) for b in code_bits(prn, comp)[:24]), 2)


@lru_cache(maxsize=64)
def secondary_q(prn: int) -> np.ndarray:
    """CS100n of E5a-Q as ±1 (100 chips, one per 1-ms period)."""
    bits = np.array([int(b) for b in f"{int(CS100[prn], 16):0100b}"], dtype=np.int8)
    return (1 - 2 * bits).astype(np.float32)


def sampled_code(prn: int, fs: float, n: int, code_phase: float = 0.0,
                 comp: str = "I") -> np.ndarray:
    chips = code_phase + np.arange(n) * (F_CHIP / fs)
    return code(prn, comp)[np.floor(chips).astype(np.int64) % CODE_LEN]


def replicas(prn: int, fs: float, n: int) -> np.ndarray:
    """Search replicas: E5a-I and E5a-Q (powers added, as for L5)."""
    return np.stack([sampled_code(prn, fs, n, comp="I"), sampled_code(prn, fs, n, comp="Q")])


def acq_params(fs: float = FS_BAND, ms: int = 10, **kw):
    """Acquisition settings for E5a: 1 ms blocks, E1–E36."""
    from .acquisition import AcqParams
    kw.setdefault("prns", PRNS)
    return AcqParams(fs=fs, ms=ms, system="e5a", **kw)
