"""Stage 21: GLONASS L2OF (G2) – the second FDMA signal of GLONASS.

Source: GLONASS ICD, Navigational radiosignal in bands L1, L2, Edition 5.1
(Moscow 2008), sections 3.2–3.3 and 4.4.

The ranging code (511 chips at 0.511 Mchip/s), the meander, the time mark and
the navigation message are those of L1OF (glonass.py, gnav.py). What differs is
the carrier: f_k = 1246 MHz + k·437.5 kHz with the same channel number k = −7…+6
as on L1 (f_L2/f_L1 = 7/9 in every channel).

Clock. The L2 signal leaves the satellite later than the L1 signal by Δτn =
t_f2 − t_f1 (string 4, a few ns); gnav.clock_correction takes it off.

Band. The 14 channels span 1242.9375–1248.625 MHz plus the main lobe of ±0.511
MHz. Centre 1245.78125 MHz (halfway between channels −1 and 0: the DC line of the
HackRF falls between two channels), 10 MS/s, 9 MHz baseband filter. GPS L2C
(1227.60 MHz) lies outside.

Channel ids as on L1: ch = k + 8 (1…14). Labels: "R+03 G2".
"""

from __future__ import annotations

from .glonass import (BIT_MS, CODE_LEN, F_CHIP, MEANDER, PERIOD_MS, PERIOD_S, PRNS,  # noqa: F401
                      SYMBOL_MS, channel_of, code, label, replicas, sampled_code)

F_BASE = 1246.0e6               # carrier of channel 0 [Hz]
F_STEP = 437.5e3                # channel spacing [Hz]
F_CENTER = F_BASE - F_STEP / 2  # 1245.78125 MHz: centre of the band recording
FS_BAND = 10e6                  # sample rate of the band recording [S/s]
FILTER_HZ = 9e6                 # baseband filter of the HackRF
PPM_REF = F_CENTER              # carrier for the code Doppler and the ppm conversion


def carrier(prn: int) -> float:
    """Carrier frequency of a channel id [Hz]."""
    return F_BASE + channel_of(prn) * F_STEP


def offset(prn: int, fc: float = F_CENTER) -> float:
    """Carrier of the channel relative to the centre of the recording [Hz]."""
    return carrier(prn) - fc


def acq_params(fs: float = FS_BAND, ms: int = 20, **kw):
    """Acquisition settings: 1 ms blocks, all 14 channels (as on L1)."""
    from .acquisition import AcqParams
    kw.setdefault("prns", PRNS)
    return AcqParams(fs=fs, ms=ms, system="g2", **kw)
