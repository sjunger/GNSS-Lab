"""tools/convert_fgi_l5.py: 26 MS/s int8 → 13 MS/s, conjugated (mirrored spectrum)."""

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "tools"))
import convert_fgi_l5 as cf  # noqa: E402


def _tone_file(path, f_hz, seconds=0.2):
    n = int(seconds * cf.FS)
    t = np.arange(n) / cf.FS
    x = 6.0 * np.exp(2j * np.pi * f_hz * t)
    np.clip(np.round(np.column_stack([x.real, x.imag])), -7, 7).astype(np.int8).tofile(path)


def _peak(path):
    y = np.fromfile(path, np.int8).astype(np.float32)
    z = y[0::2] + 1j * y[1::2]
    f = np.fft.fftfreq(z.size, 1 / (cf.FS / cf.DEC))
    return f[np.argmax(np.abs(np.fft.fft(z)))]


def test_conjugates_and_halves_the_rate(tmp_path):
    src, dst = str(tmp_path / "in.dat"), str(tmp_path / "out.bin")
    _tone_file(src, 1.0e6)
    cf.convert(src, dst, 0.15)
    assert os.path.getsize(dst) == 2 * int(0.15 * cf.FS / cf.DEC)
    assert abs(_peak(dst) + 1.0e6) < 2e3                   # mirrored: −1 MHz
    meta = json.load(open(dst + ".json"))
    assert meta["fs"] == 13e6 and "conjugated" in meta["source"]
    cf.convert(src, dst, 0.15, conjugate=False)
    assert abs(_peak(dst) - 1.0e6) < 2e3
