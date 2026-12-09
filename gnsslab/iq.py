"""Reading and writing IQ recordings.

Supported formats (samples interleaved I,Q,I,Q,…):

  int8     HackRF (hackrf_transfer -r), full scale ±128
  uint8    RTL-SDR (rtl_sdr), offset 127.5
  int16    e.g. SoapySDR CS16, full scale ±32768
  float32  complex floating point (cf32, GNU Radio), full scale ±1

Large files are read via memory mapping, so only the required section is
loaded into memory. Recordings of several minutes (several GB) can thus be
processed.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from typing import Iterator

import numpy as np


@dataclass(frozen=True)
class Format:
    name: str
    dtype: np.dtype
    offset: float        # subtracted before scaling
    full_scale: float


FORMATS = {
    "int8": Format("int8", np.dtype(np.int8), 0.0, 128.0),
    "uint8": Format("uint8", np.dtype(np.uint8), 127.5, 128.0),
    "int16": Format("int16", np.dtype(np.int16), 0.0, 32768.0),
    "float32": Format("float32", np.dtype(np.float32), 0.0, 1.0),
}
# Common alias names
FORMATS["cs8"] = FORMATS["int8"]
FORMATS["cu8"] = FORMATS["uint8"]
FORMATS["cs16"] = FORMATS["int16"]
FORMATS["cf32"] = FORMATS["float32"]


def get_format(fmt: str) -> Format:
    try:
        return FORMATS[fmt.lower()]
    except KeyError:
        raise ValueError(f"Unknown IQ format '{fmt}'. Allowed: {', '.join(sorted(FORMATS))}")


def sample_count(path: str, fmt: str = "int8") -> int:
    """Number of complex samples in the file."""
    f = get_format(fmt)
    return os.path.getsize(path) // (2 * f.dtype.itemsize)


def _raw_data(path: str, f: Format) -> np.ndarray:
    return np.memmap(path, dtype=f.dtype, mode="r")


def read_iq(path: str, fmt: str = "int8", start: int = 0, count: int | None = None,
            remove_dc: bool = False) -> np.ndarray:
    """Reads `count` complex samples from sample `start` as complex64.

    Values stay in the unit of the format (int8: LSB) so that levels are
    directly comparable.
    remove_dc: subtract the mean (removes the HackRF DC spike).
    """
    f = get_format(fmt)
    raw = _raw_data(path, f)
    total = raw.size // 2
    if count is None:
        count = total - start
    if start < 0 or start + count > total:
        raise ValueError(
            f"File too short: {total} samples available, {start + count} needed "
            f"(start {start}, count {count})")
    seg = np.asarray(raw[2 * start: 2 * (start + count)], dtype=np.float32)
    if f.offset:
        seg = seg - f.offset
    iq = np.empty(count, dtype=np.complex64)
    iq.real = seg[0::2]
    iq.imag = seg[1::2]
    if remove_dc:
        iq -= iq.mean()
    return iq


def iter_blocks(path: str, fmt: str = "int8", block: int = 1 << 20, start: int = 0,
                count: int | None = None) -> Iterator[np.ndarray]:
    """Yields the file block by block (memory-saving processing of long recordings)."""
    total = sample_count(path, fmt)
    end = total if count is None else min(total, start + count)
    pos = start
    while pos < end:
        n = min(block, end - pos)
        yield read_iq(path, fmt, pos, n)
        pos += n


def write_iq(path: str, iq: np.ndarray, fmt: str = "int8", append: bool = False) -> None:
    """Writes complex samples in the requested format (with rounding and clipping)."""
    f = get_format(fmt)
    inter = np.empty(2 * iq.size, dtype=np.float64)
    inter[0::2] = iq.real
    inter[1::2] = iq.imag
    if f.dtype.kind in "iu":
        info = np.iinfo(f.dtype)
        inter = np.clip(np.round(inter + f.offset), info.min, info.max)
    with open(path, "ab" if append else "wb") as fh:
        inter.astype(f.dtype).tofile(fh)


@dataclass
class SignalStats:
    samples: int
    rms: float                 # RMS in format units (LSB)
    dbfs: float                # level relative to full scale
    dc: complex                # DC component
    clipping_fraction: float   # fraction of values at the clipping limit
    iq_amplitude_db: float     # I/Q amplitude imbalance [dB]
    iq_phase_deg: float        # I/Q phase error [degrees] (from correlation)


def stats(iq_raw: np.ndarray, fmt: str = "int8") -> SignalStats:
    """Level and simple quality figures of a signal section."""
    f = get_format(fmt)
    dc = complex(iq_raw.mean())
    x = iq_raw - dc
    i, q = x.real.astype(np.float64), x.imag.astype(np.float64)
    p_i, p_q = np.mean(i * i), np.mean(q * q)
    rms = float(np.sqrt(p_i + p_q))
    limit = f.full_scale - 1 if f.dtype.kind in "iu" else f.full_scale
    raw_i = iq_raw.real + 0.0
    raw_q = iq_raw.imag + 0.0
    clip = (np.count_nonzero(np.abs(raw_i) >= limit) +
            np.count_nonzero(np.abs(raw_q) >= limit)) / (2 * iq_raw.size)
    rho = np.mean(i * q) / np.sqrt(p_i * p_q) if p_i > 0 and p_q > 0 else 0.0
    return SignalStats(
        samples=int(iq_raw.size),
        rms=rms,
        dbfs=float(20 * np.log10(max(rms, 1e-12) / f.full_scale)),
        dc=dc,
        clipping_fraction=float(clip),
        iq_amplitude_db=float(10 * np.log10(p_i / p_q)) if p_q > 0 else 0.0,
        iq_phase_deg=float(np.degrees(np.arcsin(np.clip(rho, -1, 1)))),
    )


def spectrum(iq: np.ndarray, fs: float, nfft: int = 4096, max_blocks: int = 500):
    """Averaged power spectral density (Welch, Hann window).

    Returns: (frequencies [Hz], power [dB, relative])
    """
    n_bl = min(max_blocks, iq.size // nfft)
    if n_bl < 1:
        raise ValueError("Too few samples for the spectrum")
    win = np.hanning(nfft).astype(np.float32)
    bl = iq[: n_bl * nfft].reshape(n_bl, nfft) * win
    p = np.mean(np.abs(np.fft.fft(bl, axis=1)) ** 2, axis=0)
    p = np.fft.fftshift(p)
    freq = np.fft.fftshift(np.fft.fftfreq(nfft, 1 / fs))
    return freq, 10 * np.log10(p / p.max() + 1e-20)
