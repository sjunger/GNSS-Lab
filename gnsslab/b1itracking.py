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

GEO satellites (D2, 500 bit/s, 2 ms bits, no NH code) are not tracked in
PLL mode here: their message is not decoded (see docs/stage7_beidou.md).
"""

from __future__ import annotations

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
