"""Stages 9 and 21: tracking of GLONASS L1OF and L2OF (G2Tracker: other carriers).

The GLONASS channel is the GPS channel (tracking.ChannelTracker) with the
511-chip code at 0.511 Mchip/s, seen through the frequency offset of its
FDMA channel (glonass.ShiftedSource): the tracker itself then only follows
the Doppler, as for GPS.

Bit sync. The data (relative code, 20 ms bits) are added modulo 2 to a
100 Hz meander (10 ms high, 10 ms low): within every bit the sign changes
after 10 ms, at the bit start only when the data change. Counted sign
changes therefore peak at the middle of the bits (always) and reach half of
that at the bit starts; the 0.3-s time mark at the end of each string (30
chips of 10 ms) adds changes at 10-ms positions only. From the bit start on
every prompt is multiplied by its meander chip (SECONDARY), so the PLL can
integrate coherently over up to 10 ms and 20-ms bits are formed as for GPS.
"""

from __future__ import annotations

from dataclasses import replace
from typing import Optional

import numpy as np

from . import g2, glonass as glo
from .tracking import ChannelTracker


def meander_boundary(hist: np.ndarray, min_count: float = 40.0) -> Optional[int]:
    """Bit start (code period mod 20) from the counted sign changes, or None.

    The mid-bit position m (meander: every bit) must stand out from the
    positions that are not 10 ms away from it; the bit start is m − 10.

    Weak signals (about 30 dB-Hz): noise turns the sign of many 1-ms prompts, so
    every position counts changes and m is only about three times as high as the
    others (G2 recording of 26 Dec 2026). There m counts if it stands out
    clearly beyond the statistical scatter of the counts instead."""
    if hist.sum() < min_count:
        return None
    m = int(np.argmax(hist))
    others = np.delete(hist, [m, (m + 10) % 20])
    start = hist[(m + 10) % 20]
    if hist[m] < 4.0 * max(others.max(), 1.0) and not (
            hist[m] >= 1.5 * others.max()
            and hist[m] - others.mean() >= 6.0 * np.sqrt(hist[m] + others.mean())
            and hist[m] - start >= 2.5 * np.sqrt(hist[m] + start)):
        return None
    if start > hist[m]:
        return None
    return (m + 10) % 20


class GlonassTracker(ChannelTracker):
    SYSTEM = "glonass"
    SYNC_PERIOD = 20
    CODE_LENGTH = glo.CODE_LEN
    CHIP_RATE = glo.F_CHIP
    CARRIER = glo.F_BASE
    SECONDARY = glo.MEANDER
    BAND = glo                                           # module with carrier() and offset()

    def __init__(self, source, start, par, capacity: int = 0, window_ms=None,
                 fc: Optional[float] = None):
        fc = self.BAND.F_CENTER if fc is None else fc
        self.CARRIER = self.BAND.carrier(start.prn)            # code Doppler aiding per channel
        if par.coh_ms not in (1, 2, 5, 10):
            par = replace(par, coh_ms=10)               # coherent at most over one meander chip
        src = glo.ShiftedSource(source, self.BAND.offset(start.prn, fc), par.fs)
        super().__init__(src, start, par, capacity, window_ms)

    def _code(self, prn: int) -> np.ndarray:
        return glo.code(prn)

    def _boundary(self, hist: np.ndarray) -> Optional[int]:
        return meander_boundary(hist)


class G2Tracker(GlonassTracker):
    SYSTEM = "g2"
    CARRIER = g2.F_BASE
    BAND = g2
