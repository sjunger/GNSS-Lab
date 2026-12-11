"""Stage 7, step 7: wideband recording of L1 and B1I, split into two bands.

B1I (BeiDou-2 and BeiDou-3, 1561.098 MHz) lies 14.322 MHz below L1/E1/B1C
(1575.42 MHz). A HackRF at 20 MS/s centred between both
(1568.259 MHz) sees both at ±7.161 MHz – with the baseband filter set to
20 MHz (the default 0.75 × fs would cut off the outer half of the bands).

split() turns such a recording into two ordinary 4 MS/s recordings:

  NAME_l1.bin    centre 1575.42 MHz – GPS L1 C/A, Galileo E1, BeiDou B1C, SBAS
  NAME_b1i.bin   centre 1561.098 MHz – BeiDou B1I

Both pass through the same mixer–filter–decimator, so their sample clocks
are identical: sample n of one band is sample n of the other. That is what
allows one common position from both bands. Each band: mixing to 0 Hz
(phase-continuous table of 20 000 samples, because 7.161 MHz / 20 MHz =
7161/20000), a 121-tap low-pass (pass band ±1.8 MHz), decimation by 5.
The output is int8 like a HackRF recording, scaled to an RMS of 20 LSB.

Samples that hackrf_transfer dropped (overruns) break the time axis. split()
can insert zeros where they were missing (gaps=[(position, count)] in input
samples), found with gnsslab.gaps in the L1 band of a first split – after
that the mixer phase and every satellite's timing run on without a jump.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass
from typing import Callable, Dict, Optional

import numpy as np

from .constants import F_L1
from .iq import read_iq, sample_count, write_iq


class GapFiller:
    """Reads a recording as if the dropped samples were there: zeros at the gaps.

    gaps: [(position in the file, missing samples)], positions as in the file
    (the first sample after the gap)."""

    def __init__(self, path: str, fmt: str, gaps=()):
        self.path, self.fmt = path, fmt
        self.gaps = sorted((int(p), int(n)) for p, n in gaps if n > 0)
        self.total_file = sample_count(path, fmt)
        self.total = self.total_file + sum(n for _, n in self.gaps)
        # virtual start of each gap
        self.vstart = []
        shift = 0
        for p, n in self.gaps:
            self.vstart.append(p + shift)
            shift += n

    def read(self, vpos: int, count: int) -> np.ndarray:
        out = np.zeros(max(0, min(count, self.total - vpos)), dtype=np.complex64)
        v, end = vpos, vpos + len(out)
        shift = 0
        segs = []                            # (virtual start, virtual end, file offset)
        prev = 0
        for (p, n), vs in zip(self.gaps, self.vstart):
            segs.append((prev, vs, -shift))
            prev = vs + n
            shift += n
        segs.append((prev, self.total, -shift))
        for a, b, off in segs:
            lo, hi = max(a, v), min(b, end)
            if hi > lo:
                out[lo - v:hi - v] = read_iq(self.path, self.fmt, lo + off, hi - lo)
        return out

F_B1I = 1561.098e6
WIDE_FC = (F_L1 + F_B1I) / 2          # 1568.259 MHz
WIDE_FS = 20e6
WIDE_BW = 20e6                        # baseband filter of the HackRF
DECIM = 5                             # 20 → 4 MS/s
TAPS = 121
CUTOFF = 1.8e6
TARGET_RMS = 20.0                     # output level [LSB]
BANDS = {"l1": F_L1, "b1i": F_B1I}
TABLE_LEN = 20000                     # mixer period at 20 MS/s (7161/20000)


@dataclass
class SplitResult:
    outputs: Dict[str, str]
    samples_in: int
    samples_out: int
    scale: Dict[str, float]
    meta_path: str


def lowpass(fs: float = WIDE_FS, taps: int = TAPS, cutoff: float = CUTOFF) -> np.ndarray:
    """Windowed-sinc low-pass (Blackman–Harris), unity gain at 0 Hz."""
    n = np.arange(taps) - (taps - 1) / 2
    h = np.sinc(2 * cutoff / fs * n)
    k = np.arange(taps) / (taps - 1)
    w = (0.35875 - 0.48829 * np.cos(2 * np.pi * k) + 0.14128 * np.cos(4 * np.pi * k)
         - 0.01168 * np.cos(6 * np.pi * k))
    h *= w
    return (h / h.sum()).astype(np.float32)


def _mixer_table(f_shift: float, fs: float, n: int) -> np.ndarray:
    """exp(−2πi·f_shift·t) over n samples (n·f_shift/fs must be whole)."""
    cycles = f_shift * n / fs
    if abs(cycles - round(cycles)) > 1e-6:
        raise ValueError("mixer table does not close – other sample rate or centre?")
    t = np.arange(n, dtype=np.float64)
    return np.exp(-2j * np.pi * (f_shift / fs) * t).astype(np.complex64)


def _decimate(x: np.ndarray, h: np.ndarray, down: int) -> np.ndarray:
    """Filtered and decimated: y[m] = Σ h[k]·x[m·down + k] (valid part only)."""
    try:
        # overlap-add FFT convolution: 2.4× faster than upfirdn for 121 taps (live
        # operation splits 20 MS/s in real time); differs by ~1e-6 LSB
        from scipy.signal import oaconvolve
        return oaconvolve(x, h[::-1].astype(np.complex64), mode="valid")[::down] \
            .astype(np.complex64, copy=False)
    except ImportError:            # pragma: no cover – numpy only
        n_out = (len(x) - len(h)) // down + 1
        idx = np.arange(n_out)[:, None] * down + np.arange(len(h))[None, :]
        return (x[idx] @ h[::-1]).astype(np.complex64)


def output_paths(path: str) -> Dict[str, str]:
    base = os.path.splitext(path)[0]
    return {b: f"{base}_{b}.bin" for b in BANDS}


def split(path: str, fmt: str = "int8", fs: float = WIDE_FS, fc: float = WIDE_FC,
          outputs: Optional[Dict[str, str]] = None, block_s: float = 0.1,
          progress: Optional[Callable[[float], None]] = None,
          gaps=(), gap_info: Optional[list] = None) -> SplitResult:
    """Splits a wideband recording into the L1 and the B1I band (4 MS/s, int8).

    gaps: [(input sample, missing input samples)] – filled with zeros."""
    if fs != WIDE_FS:
        raise ValueError(f"sample rate must be {WIDE_FS / 1e6:g} MS/s (is {fs / 1e6:g})")
    outputs = outputs or output_paths(path)
    h = lowpass(fs)
    src = GapFiller(path, fmt, gaps)
    total = src.total
    per = TABLE_LEN * max(1, int(round(block_s * fs / TABLE_LEN)))   # block: whole table periods
    tables = {b: _mixer_table(f - fc, fs, TABLE_LEN) for b, f in BANDS.items()}
    tail = np.zeros(TAPS - 1, dtype=np.complex64)   # filter memory (start: zeros)
    scale: Dict[str, float] = {}
    for b, out in outputs.items():
        if os.path.exists(out):
            os.remove(out)
    pos, n_out = 0, 0
    while pos < total:
        n = min(per, total - pos)
        n -= n % DECIM
        if n <= 0:
            break
        x = src.read(pos, n)
        xx = np.concatenate([tail, x])
        for b, out in outputs.items():
            tab = np.tile(tables[b], int(np.ceil((len(xx)) / TABLE_LEN)) + 1)
            # phase of the mixer at the first sample of xx (= pos − len(tail))
            off = (pos - len(tail)) % TABLE_LEN
            y = _decimate(xx * tab[off:off + len(xx)], h, DECIM)
            if b not in scale:
                rms = float(np.sqrt(np.mean(np.abs(y) ** 2))) or 1.0
                scale[b] = TARGET_RMS / rms
            write_iq(out, y * scale[b], "int8", append=True)
        n_out += len(y)
        tail = xx[len(xx) - (TAPS - 1):]
        pos += n
        if progress:
            progress(pos / total)
    meta = {"source": os.path.abspath(path), "fs_in": fs, "fc_in": fc, "fs": fs / DECIM,
            "bands": {b: {"file": os.path.abspath(o), "fc": BANDS[b], "scale": scale.get(b)}
                      for b, o in outputs.items()},
            "filter": {"taps": TAPS, "cutoff_hz": CUTOFF, "delay_in_samples": (TAPS - 1) / 2},
            "format": "int8",
            "gaps_filled": gap_info if gap_info is not None else
            [{"input_sample": p, "missing": m} for p, m in src.gaps]}
    meta_path = os.path.splitext(outputs["l1"] if "l1" in outputs else path)[0]
    meta_path = meta_path[:-3] + "_split.json" if meta_path.endswith("_l1") else \
        meta_path + "_split.json"
    with open(meta_path, "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=1)
    return SplitResult(outputs, total, n_out, scale, meta_path)


def band_file(path: str, band: str) -> Optional[str]:
    """The band file that belongs to a split recording (None if not there)."""
    for cand in (output_paths(path)[band],
                 os.path.splitext(path)[0].rsplit("_", 1)[0] + f"_{band}.bin"):
        if os.path.exists(cand):
            return cand
    return None


class Splitter:
    """split() as a stream (live operation): feed 20-MS/s blocks in order, get the
    L1 and B1I band at 4 MS/s. Block lengths need not be multiples of anything;
    the mixer phase follows the absolute input sample. A jump in the input sample
    count (samples dropped before they reached us) is filled with zeros, which
    keeps both bands on one continuous time axis."""

    def __init__(self, fs: float = WIDE_FS, fc: float = WIDE_FC, fixed_scale: float = None):
        if fs != WIDE_FS:
            raise ValueError(f"sample rate must be {WIDE_FS / 1e6:g} MS/s")
        self.h = lowpass(fs)
        self.tables = {b: _mixer_table(f - fc, fs, TABLE_LEN) for b, f in BANDS.items()}
        self.pending = np.zeros(TAPS - 1, dtype=np.complex64)   # filter memory + remainder
        self.pos = -(TAPS - 1)            # absolute input sample of pending[0]
        self.scale: Dict[str, float] = {} if fixed_scale is None else \
            {b: fixed_scale for b in BANDS}
        self.filled = 0                    # zeros inserted for dropped input samples

    def feed(self, start: int, x: np.ndarray) -> Dict[str, np.ndarray]:
        expected = self.pos + len(self.pending)
        if start > expected:
            gap = start - expected
            self.filled += gap
            x = np.concatenate([np.zeros(gap, np.complex64), x.astype(np.complex64)])
        elif start < expected:
            x = x[expected - start:]
        xx = np.concatenate([self.pending, x.astype(np.complex64)])
        n_out = (len(xx) - TAPS) // DECIM + 1 if len(xx) >= TAPS else 0
        out = {}
        for b, tab in self.tables.items():
            if n_out <= 0:
                out[b] = np.zeros(0, np.complex64)
                continue
            use = xx[:(n_out - 1) * DECIM + TAPS]
            idx = (self.pos + np.arange(len(use))) % TABLE_LEN
            y = _decimate(use * tab[idx], self.h, DECIM)
            if b not in self.scale:
                rms = float(np.sqrt(np.mean(np.abs(y) ** 2))) or 1.0
                self.scale[b] = TARGET_RMS / rms
            out[b] = (y * self.scale[b]).astype(np.complex64)
        consumed = n_out * DECIM
        self.pending = xx[consumed:]
        self.pos += consumed
        return out
