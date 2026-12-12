"""Stage 10: tracking of GPS L5 (I5, the data component).

The L5 channel is the GPS channel (tracking.ChannelTracker) with the
10230-chip I5 code at 10.23 Mchip/s, the L5 carrier for the code Doppler
aiding and the 10-bit Neumann-Hoffman code on every 10-ms CNAV symbol. As
for BeiDou B1I, the sign changes counted in the FLL phase follow the NH
pattern (changes where two neighbouring NH chips differ, plus symbol changes
at the symbol start); its position is the symbol start. From then on every
prompt is multiplied by its NH chip, the PLL integrates coherently over up
to 10 ms and the "bits" of the track are the 10-ms CNAV symbols.
"""

from __future__ import annotations

from dataclasses import replace
from typing import Optional

import numpy as np

from . import l5
from .tracking import ChannelTracker


def nh_change_pattern(nh: np.ndarray) -> np.ndarray:
    """Expected share of sign changes at position j after the symbol start."""
    return np.array([0.5] + [float(nh[j] != nh[j - 1]) for j in range(1, len(nh))])


def nh_boundary(hist: np.ndarray, nh: np.ndarray, min_count: float = 20.0) -> Optional[int]:
    """Symbol start (code period mod len(nh)) from the counted sign changes, or None.
    The NH change pattern is matched against all shifts; the best must stand
    out clearly from the second best."""
    if hist.sum() < min_count:
        return None
    t = nh_change_pattern(nh)
    t = t - t.mean()
    h = hist / hist.sum()
    score = np.array([np.dot(np.roll(h, -b), t) for b in range(len(nh))])
    order = np.argsort(score)[::-1]
    best, second = score[order[0]], score[order[1]]
    if best <= 0 or best < 1.5 * max(second, 0.0) + 0.01:
        return None
    return int(order[0])


class L5Tracker(ChannelTracker):
    SYSTEM = "l5"
    SYNC_PERIOD = l5.SYMBOL_MS
    CODE_LENGTH = l5.CODE_LEN
    CHIP_RATE = l5.F_CHIP
    CARRIER = l5.F_L5
    SECONDARY = l5.NH10_SIGN

    def __init__(self, source, start, par, capacity: int = 0, window_ms=None):
        if par.coh_ms not in (1, 2, 5, 10):
            par = replace(par, coh_ms=10)           # coherent at most over one symbol
        super().__init__(source, start, par, capacity, window_ms)

    def _code(self, prn: int) -> np.ndarray:
        return l5.code(prn, "I")

    def _boundary(self, hist: np.ndarray) -> Optional[int]:
        return nh_boundary(hist, l5.NH10)
