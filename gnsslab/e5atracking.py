"""Stage 10: tracking of Galileo E5a (E5a-I, the data component).

The same channel as GPS L5 (l5tracking): the 10230-chip E5a-I code at
10.23 Mchip/s, the E5a carrier (= L5) for the code Doppler aiding, and on
every 20-ms F/NAV symbol the 20-chip secondary code CS20. Its change pattern
in the FLL phase gives the symbol start; from then on the secondary chips are
wiped off, the PLL integrates up to 20 ms coherently and the track's "bits"
are the 20-ms F/NAV symbols.
"""

from __future__ import annotations

from dataclasses import replace
from typing import Optional

import numpy as np

from . import e5a
from .l5tracking import nh_boundary
from .tracking import ChannelTracker


class E5aTracker(ChannelTracker):
    SYSTEM = "e5a"
    SYNC_PERIOD = e5a.SYMBOL_MS
    CODE_LENGTH = e5a.CODE_LEN
    CHIP_RATE = e5a.F_CHIP
    CARRIER = e5a.F_E5A
    SECONDARY = e5a.CS20_SIGN

    def __init__(self, source, start, par, capacity: int = 0, window_ms=None):
        if par.coh_ms not in (1, 2, 4, 5, 10, 20):
            par = replace(par, coh_ms=10)
        super().__init__(source, start, par, capacity, window_ms)

    def _code(self, prn: int) -> np.ndarray:
        return e5a.code(prn, "I")

    def _boundary(self, hist: np.ndarray) -> Optional[int]:
        return nh_boundary(hist, e5a.CS20)
