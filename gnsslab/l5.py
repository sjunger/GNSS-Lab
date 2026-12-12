"""Stage 10: GPS L5 – codes, Neumann-Hoffman codes, band and constants.

Source: IS-GPS-705J (1 August 2022), sections 3.2–3.3.

L5 (1176.45 MHz) carries two components of equal power in quadrature:

* **I5** with the CNAV navigation data: 50 bit/s, rate-½ convolutional code
  (171/133, as SBAS and Galileo) → 100 symbols/s; every 10-ms symbol is
  multiplied by the 10-bit Neumann-Hoffman code NH10 = 0000110101 (one chip
  per 1-ms code period).
* **Q5**, a data-free pilot, multiplied by NH20 = 00000100110101001110.

Codes. Both are 10230 chips at 10.23 Mchip/s (1 ms), the sum of two
13-stage shift registers (figure 3-2): XA (1 + x⁹ + x¹⁰ + x¹² + x¹³, all ones
at the start, short-cycled after 8190 chips) and XB (1 + x + x³ + x⁴ + x⁶ +
x⁷ + x⁸ + x¹² + x¹³, not short-cycled), restarted every millisecond. XB of
each satellite starts in its own state: all ones advanced by the number of
chips of table 3-Ia/3-Ib. The table also gives the first 13 XB chips – the
tests compare both.

GNSS-Lab tracks I5 (the data component) like BeiDou B1I: the NH10 code is
found from the sign changes and wiped off, symbols of 10 ms follow. Q5 is
generated in synthetic signals and adds to nothing in the receiver (3 dB
of the signal power unused – a pilot tracker would be the next step).

Band. The main lobe is ±10.23 MHz wide; the HackRF records at most 20 MS/s
(±10 MHz) at 1176.45 MHz with a 20 MHz filter (gnsslab record --band l5).
Galileo E5a and BeiDou B2a share the carrier.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np

F_L5 = 1176.45e6
F_CHIP = 10.23e6
CODE_LEN = 10230
PERIOD_MS = 1
F_CENTER = F_L5                 # centre of the band recording
FS_BAND = 20e6
FILTER_HZ = 20e6
PPM_REF = F_L5                  # carrier for the code Doppler and the ppm conversion
SYMBOL_MS = 10                  # CNAV symbol (100 sps)
PRNS = tuple(range(1, 33))

NH10 = np.array([0, 0, 0, 0, 1, 1, 0, 1, 0, 1], dtype=np.int8)
NH20 = np.array([0, 0, 0, 0, 0, 1, 0, 0, 1, 1, 0, 1, 0, 1, 0, 0, 1, 1, 1, 0], dtype=np.int8)
NH10_SIGN = (1 - 2 * NH10).astype(np.float32)
NH20_SIGN = (1 - 2 * NH20).astype(np.float32)

# XB code advance [chips] beyond the all-ones state, I5 and Q5 (tables 3-Ia, 3-Ib)
XB_ADVANCE = {
    1: (266, 1701), 2: (365, 323), 3: (804, 5292), 4: (1138, 2020), 5: (1509, 5429),
    6: (1559, 7136), 7: (1756, 1041), 8: (2084, 5947), 9: (2170, 4315), 10: (2303, 148),
    11: (2527, 535), 12: (2687, 1939), 13: (2930, 5206), 14: (3471, 5910), 15: (3940, 3595),
    16: (4132, 5135), 17: (4332, 6082), 18: (4924, 6990), 19: (5343, 3546), 20: (5443, 1523),
    21: (5641, 4548), 22: (5816, 4484), 23: (5898, 1893), 24: (5918, 3961), 25: (5955, 7106),
    26: (6243, 5299), 27: (6345, 4660), 28: (6477, 276), 29: (6518, 4389), 30: (6875, 3783),
    31: (7168, 1591), 32: (7187, 1601), 33: (7329, 749), 34: (7577, 1387), 35: (7720, 1661),
    36: (7777, 3210), 37: (8057, 708), 38: (5358, 4226), 39: (3550, 5604), 40: (3412, 6375),
    41: (819, 3056), 42: (4608, 1772), 43: (3698, 3662), 44: (962, 4401), 45: (3001, 5218),
    46: (4441, 2838), 47: (4937, 6913), 48: (3717, 1685), 49: (4730, 1194), 50: (7291, 6963),
    51: (2279, 5001), 52: (7613, 6694), 53: (5723, 991), 54: (7030, 7489), 55: (1475, 2441),
    56: (2593, 639), 57: (2904, 2097), 58: (2056, 2498), 59: (2757, 6470), 60: (3756, 2399),
    61: (6205, 242), 62: (5053, 3768), 63: (6437, 1186),
}
XA_TAPS = (9, 10, 12, 13)
XB_TAPS = (1, 3, 4, 6, 7, 8, 12, 13)


def _lfsr(taps, n: int, state=None) -> np.ndarray:
    """n output chips of a 13-stage register (output: stage 13, feedback of the
    tapped stages into stage 1). Returns the full sequence."""
    s = list(state) if state is not None else [1] * 13
    out = np.empty(n, dtype=np.int8)
    for i in range(n):
        out[i] = s[12]
        fb = 0
        for t in taps:
            fb ^= s[t - 1]
        s = [fb] + s[:12]
    return out


@lru_cache(maxsize=1)
def _xa() -> np.ndarray:
    seq = _lfsr(XA_TAPS, 8190)                  # short-cycled: restart after 8190 chips
    return np.concatenate([seq, seq])[:CODE_LEN]


@lru_cache(maxsize=1)
def _xb_natural() -> np.ndarray:
    return _lfsr(XB_TAPS, 8191)                 # m-sequence, not short-cycled


def xb_chips(advance: int, n: int = CODE_LEN) -> np.ndarray:
    """XB output from the state 'all ones advanced by `advance` chips'."""
    seq = _xb_natural()
    return seq[(advance + np.arange(n)) % 8191]


@lru_cache(maxsize=128)
def code_bits(prn: int, comp: str = "I") -> np.ndarray:
    """Chips (0/1) of the I5 or Q5 code of PRN 1–63."""
    if prn not in XB_ADVANCE:
        raise ValueError(f"L5 PRN {prn} outside 1–63")
    adv = XB_ADVANCE[prn][0 if comp == "I" else 1]
    bits = _xa() ^ xb_chips(adv)
    bits.setflags(write=False)
    return bits


def code(prn: int, comp: str = "I") -> np.ndarray:
    """Chips as ±1 (logic 0 → +1)."""
    return (1 - 2 * code_bits(prn, comp)).astype(np.float32)


def initial_xb_state(prn: int, comp: str = "I") -> str:
    """The first 13 XB chips in the notation of table 3-Ia (rightmost = first out)."""
    adv = XB_ADVANCE[prn][0 if comp == "I" else 1]
    return "".join(str(int(b)) for b in xb_chips(adv, 13)[::-1])


def sampled_code(prn: int, fs: float, n: int, code_phase: float = 0.0,
                 comp: str = "I") -> np.ndarray:
    chips = code_phase + np.arange(n) * (F_CHIP / fs)
    return code(prn, comp)[np.floor(chips).astype(np.int64) % CODE_LEN]


def replicas(prn: int, fs: float, n: int) -> np.ndarray:
    """Search replicas: I5 and Q5 (their powers are added – both components
    count, the NH codes do not matter for 1-ms blocks summed non-coherently)."""
    return np.stack([sampled_code(prn, fs, n, comp="I"), sampled_code(prn, fs, n, comp="Q")])


def acq_params(fs: float = FS_BAND, ms: int = 10, **kw):
    """Acquisition settings for L5: 1 ms blocks, PRN 1–32."""
    from .acquisition import AcqParams
    kw.setdefault("prns", PRNS)
    return AcqParams(fs=fs, ms=ms, system="l5", **kw)
