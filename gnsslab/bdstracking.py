"""Stage 7 – tracking of BeiDou B1C.

The B1C channel is the Galileo E1 channel (galtracking) with other codes:

* 10 ms code periods (Galileo 4 ms); pilot PLL over 2 periods (20 ms).
* The pilot's secondary code has 1800 chips (18 s) instead of 25. Trying
  every alignment with coherent sums, as for Galileo, would let one of the
  1799 wrong alignments win by chance too often. The alignment is found by
  **differential** detection instead: d_k = Re(p_k·p*_(k−1)) carries the
  product of two neighbouring secondary chips, independent of the carrier
  phase and of a residual frequency error. Correlating d_k with the
  differential secondary code c_j·c_(j−1) gives a sharp peak at the true
  alignment after 1–2 s.
* The alignment also gives the time within the 18 s message frame: one
  secondary code period is one B-CNAV1 frame.
* The pilot is in quadrature to the data (Galileo: in phase). With the PLL
  holding the pilot on the real axis the data appears in the imaginary part
  of the data prompt: symbol = −sign(Q_data) (see beidou.py for the signal
  model). Logic 1 is sent as −1, so bit = 1 where the symbol is −1.
"""

from __future__ import annotations

import numpy as np

from . import beidou as bds
from .galtracking import GalileoTracker
from .tracking import MODE_PLL


def differential_alignment(prompts: np.ndarray, k_first: int, code: np.ndarray) -> np.ndarray:
    """Score of every secondary code alignment from differential products.

    prompts[j]: pilot prompt of code period k = k_first + j. Alignment a means
    that period k carries secondary chip (k − a) mod N.
    """
    n_sec = code.size
    d = (prompts[1:] * np.conj(prompts[:-1])).real
    cc = code * np.roll(code, 1)                    # c_j · c_(j−1)
    k = k_first + 1 + np.arange(d.size)
    # circular cross-correlation over the code length via FFT
    acc = np.zeros(n_sec)
    np.add.at(acc, k % n_sec, d)
    return np.real(np.fft.ifft(np.fft.fft(acc) * np.conj(np.fft.fft(cc))))


class BeidouTracker(GalileoTracker):
    """BeiDou B1C channel: pilot PLL + BOC DLL, data prompt alongside."""

    SYSTEM = "beidou"
    SYNC_PERIOD = bds.SEC_LEN
    COH_PERIODS = 2          # 20 ms coherent pilot integration
    SYNC_MIN = 150           # 1.5 s of statistics before deciding
    SYNC_MAX = 1500          # give up after 15 s
    SYNC_RATIO = 2.0
    PERIOD_S = bds.PERIOD_S
    PILOT, DATA = "pilot", "data"
    PILOT_SHARE = bds.P_PILOT_A / (bds.P_PILOT_A + bds.P_DATA)

    def _code(self, prn: int, component: str) -> np.ndarray:
        return bds.b1c_code(prn, component)

    def _secondary(self) -> np.ndarray:
        return bds.b1c_code(self.start.prn, "secondary")

    def _sync(self, diffs: np.ndarray, k_first: int):
        score = differential_alignment(diffs, k_first, self._secondary())
        order = np.argsort(score)[::-1]
        best, second = score[order[0]], score[order[1]]
        if best > 0 and best >= self.SYNC_RATIO * max(second, 0.0):
            return int(order[0])
        return None


def symbols(track) -> np.ndarray:
    """B1C_data symbols (±1, +1 = logic 0) per code period in PLL mode (NaN elsewhere)."""
    s = -np.sign(track.data["qd"]).astype(np.float32)
    s[track.data["mode"] != MODE_PLL] = np.nan
    return s
