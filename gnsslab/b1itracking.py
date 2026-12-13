"""Stage 7, step 7: tracking of BeiDou B1I.

The B1I channel is the GPS channel (tracking.ChannelTracker) with another
code (2046 chips at 2.046 Mcps), another carrier frequency for the code
Doppler aiding and – for the D1 message of MEO/IGSO satellites – the
20-bit Neumann-Hoffman code: in the FLL phase the sign changes from code
period to code period are counted as for GPS. With D1 they follow the
pattern of the NH code (changes wherever two neighbouring NH chips differ,
plus data bit changes at the bit start). The position of this pattern is the
bit start. From then on every prompt is multiplied by its NH chip, so that
the PLL can integrate coherently over up to 20 ms and the navigation bits
are formed as for GPS.

GEO satellites send D2 (500 bit/s, 2 ms bits, no NH code): B1IGeoTracker
finds the bit start among 2 code periods and integrates coherently over one
bit (2 ms). Beta – checked with one real recording (Shanghai, 2017) (gnsslab/d2nav.py).
"""

from __future__ import annotations

from dataclasses import replace
from typing import Optional

import numpy as np

from . import b1i
from .tracking import ChannelTracker

# expected share of sign changes at position j after the bit start
_NH_CHANGE = np.array([0.5] + [float(b1i.NH[j] != b1i.NH[j - 1]) for j in range(1, 20)])


def nh_boundary(hist: np.ndarray, min_count: float = 20.0) -> Optional[int]:
    """Bit start (code period mod 20) from the counted sign changes, or None.

    The NH pattern has 11 fixed changes; it is matched against all 20 shifts.
    The best shift must stand out clearly from the second best.
    """
    if hist.sum() < min_count:
        return None
    t = _NH_CHANGE - _NH_CHANGE.mean()
    h = hist / hist.sum()
    score = np.array([np.dot(np.roll(h, -b), t) for b in range(20)])
    order = np.argsort(score)[::-1]
    best, second = score[order[0]], score[order[1]]
    if best <= 0 or best < 1.5 * max(second, 0.0) + 0.01:
        return None
    return int(order[0])


class B1ITracker(ChannelTracker):
    SYSTEM = "b1i"
    CODE_LENGTH = b1i.CODE_LEN
    CHIP_RATE = b1i.F_CHIP
    CARRIER = b1i.F_CARRIER
    SECONDARY = b1i.NH_SIGN

    def _code(self, prn: int) -> np.ndarray:
        return b1i.b1i_code(prn)

    def _boundary(self, hist: np.ndarray) -> Optional[int]:
        return nh_boundary(hist)


def d2_boundary(hist: np.ndarray, min_count: float = 30.0) -> Optional[int]:
    """D2 bit start (code period mod 2): data changes fall on the bit start only,
    the other position sees only noise flips."""
    if hist.sum() < min_count:
        return None
    b = int(np.argmax(hist))
    if hist[b] < 2.0 * hist[1 - b] + 5:
        return None
    return b


class B1IGeoTracker(B1ITracker):
    """B1I of a GEO satellite: D2 bits of 2 code periods, no NH code – beta."""
    SYNC_PERIOD = 2
    SECONDARY = None

    def __init__(self, source, start, par, capacity: int = 0, window_ms=None):
        if par.coh_ms not in (1, 2):
            par = replace(par, coh_ms=2)        # coherent at most over one D2 bit
        super().__init__(source, start, par, capacity, window_ms)

    def _boundary(self, hist: np.ndarray) -> Optional[int]:
        return d2_boundary(hist)


def tracker_class(prn: int):
    return B1IGeoTracker if b1i.is_geo(prn) else B1ITracker
