"""Stage 9: GLONASS L1OF – FDMA channels, ranging code, band and constants.

Source: GLONASS ICD, Navigational radiosignal in bands L1, L2, Edition 5.1
(Moscow 2008), sections 3.2–3.3.

All GLONASS satellites send the same ranging code; they are told apart by
their carrier frequency (FDMA): f_k = 1602 MHz + k·562.5 kHz with the
channel number k = −7…+6 (table 3.1). Antipodal satellites (same plane,
180° apart) share a channel – they are never visible together.

The code is a 511-chip maximum-length sequence at 0.511 Mchip/s (1 ms),
taken from the 7th stage of a 9-stage shift register with
G(X) = 1 + X⁵ + X⁹ and the initial state 111111111; it starts with the
group 111111100 (3.3.2.1).

Band. The 14 channels span 1598.0625–1605.375 MHz plus the main lobe of
±0.511 MHz. GNSS-Lab records them in one band of its own: centre
1601.71875 MHz (halfway between channels −1 and 0, so that the DC line of
the HackRF falls between two channels), 10 MS/s, 9 MHz baseband filter.
GPS L1 (1575.42 MHz) and BeiDou B1I lie outside – with one HackRF GLONASS
cannot be received together with them.

Channel ids. A GLONASS "PRN" in GNSS-Lab is the channel index
ch = k + 8 (1…14); the slot number of the satellite comes with the
navigation message. Labels: "R+03", "R-07".
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np

F_BASE = 1602.0e6               # carrier of channel 0 [Hz]
F_STEP = 562.5e3                # channel spacing [Hz]
CHANNELS = tuple(range(-7, 7))  # k = −7…+6
PRNS = tuple(k + 8 for k in CHANNELS)      # channel ids 1…14
F_CENTER = F_BASE - F_STEP / 2  # 1601.71875 MHz: centre of the GLONASS band recording
FS_BAND = 10e6                  # sample rate of the band recording [S/s]
FILTER_HZ = 9e6                 # baseband filter of the HackRF
F_CHIP = 0.511e6
CODE_LEN = 511
PERIOD_MS = 1
PERIOD_S = 1e-3
BIT_MS = 20                     # navigation bit (relative code) [ms]
SYMBOL_MS = 10                  # meander / time-mark chip [ms]
MEANDER = np.array([1.0] * 10 + [-1.0] * 10, dtype=np.float32)   # per ms from the bit start


def channel_of(prn: int) -> int:
    """Frequency channel k of a channel id (1…14)."""
    if prn not in PRNS:
        raise ValueError(f"GLONASS channel id {prn} outside 1–14 (k = −7…+6)")
    return prn - 8


def carrier(prn: int) -> float:
    """Carrier frequency of a channel id [Hz]."""
    return F_BASE + channel_of(prn) * F_STEP


def offset(prn: int, fc: float = F_CENTER) -> float:
    """Carrier of the channel relative to the centre of the recording [Hz]."""
    return carrier(prn) - fc


def label(prn: int) -> str:
    return f"R{channel_of(prn):+03d}"


@lru_cache(maxsize=1)
def code_bits() -> np.ndarray:
    """The 511 chips (0/1) of the ranging code (ICD 3.3.2.1, figure 3.2)."""
    reg = [1] * 9
    out = np.zeros(CODE_LEN, dtype=np.int8)
    for i in range(CODE_LEN):
        out[i] = reg[6]                     # output of the 7th stage
        fb = reg[4] ^ reg[8]                # X⁵, X⁹
        reg = [fb] + reg[:8]
    return out


def code(prn: int = 0) -> np.ndarray:
    """Chips as ±1 (logic 0 → +1); the same for all satellites."""
    return (1 - 2 * code_bits()).astype(np.float32)


def sampled_code(fs: float, n: int, code_phase: float = 0.0,
                 chip_rate: float = F_CHIP) -> np.ndarray:
    chips = code_phase + np.arange(n) * (chip_rate / fs)
    return code()[np.floor(chips).astype(np.int64) % CODE_LEN]


def replicas(prn: int, fs: float, n: int) -> np.ndarray:
    """Search replica: the plain code (the same for all channels); the channel's
    carrier offset is added to the Doppler grid (acquisition.correlate_for)."""
    return sampled_code(fs, n)[None, :]


# time mark: shortened PRS of 30 chips at 10 ms (g(x) = 1 + x³ + x⁵), ICD 3.3.2.2
TIME_MARK = np.array([int(c) for c in "111110001101110101000010010110"], dtype=np.int8)


def acq_params(fs: float = FS_BAND, ms: int = 20, **kw):
    """Acquisition settings for GLONASS: 1 ms blocks, all 14 channels."""
    from .acquisition import AcqParams
    kw.setdefault("prns", PRNS)
    return AcqParams(fs=fs, ms=ms, system="glonass", **kw)


class ShiftedSource:
    """A sample source seen through the channel's frequency offset: get(pos, n)
    returns the samples mixed down by `offset` [Hz]. The phase is computed from
    the absolute sample index, so blocks join without a seam (offset and fs
    are whole numbers of hertz)."""

    def __init__(self, source, offset_hz: float, fs: float):
        self.source = source
        self.off = int(round(offset_hz))
        self.fs = int(round(fs))
        self._idx = np.arange(0)

    def __getattr__(self, name):
        return getattr(self.source, name)

    def get(self, pos: int, n: int) -> np.ndarray:
        x = self.source.get(pos, n)
        if self._idx.size < n:
            self._idx = np.arange(int(n * 1.2) + 16, dtype=np.float64)
        ph0 = ((self.off * int(pos)) % self.fs) / self.fs
        step = self.off / self.fs
        return x * np.exp(-2j * np.pi * (ph0 + step * self._idx[:n])).astype(np.complex64)
