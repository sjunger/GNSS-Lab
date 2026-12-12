"""Stage 10: tracking of BeiDou B2a (B2a_data).

The channel of GPS L5 (l5tracking) with the B2a data code, the 5-chip
secondary code 00010 on every 5-ms B-CNAV2 symbol (its change pattern in the
FLL phase gives the symbol start) and coherent integration over at most one
symbol (1 or 5 ms).
"""

from __future__ import annotations

from dataclasses import replace
from typing import Optional

import numpy as np

from . import b2a
from .l5tracking import nh_boundary
from .tracking import ChannelTracker


class B2aTracker(ChannelTracker):
    SYSTEM = "b2a"
    SYNC_PERIOD = b2a.SYMBOL_MS
    CODE_LENGTH = b2a.CODE_LEN
    CHIP_RATE = b2a.F_CHIP
    CARRIER = b2a.F_B2A
    SECONDARY = b2a.SEC_DATA_SIGN

    def __init__(self, source, start, par, capacity: int = 0, window_ms=None):
        if par.coh_ms not in (1, 5):
            par = replace(par, coh_ms=5)
        super().__init__(source, start, par, capacity, window_ms)

    def _code(self, prn: int) -> np.ndarray:
        return b2a.code(prn, "data")

    def _boundary(self, hist: np.ndarray) -> Optional[int]:
        return nh_boundary(hist, b2a.SEC_DATA)
