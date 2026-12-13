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


def test_l1_real_samples_mixed_to_baseband(tmp_path):
    """tools/convert_fgi_l1.py: real 26 MS/s at 1569.03 MHz → complex 6.5 MS/s
    centred on L1; a tone 0.3 MHz above L1 ends at +0.3 MHz (−0.3 mirrored)."""
    import convert_fgi_l1 as c1
    n = int(0.2 * c1.FS)
    t = np.arange(n) / c1.FS
    x = 40 * np.cos(2 * np.pi * (c1.F_L1 - c1.FC_IN + 0.3e6) * t)
    src, dst = str(tmp_path / "l1.dat"), str(tmp_path / "l1.bin")
    np.round(x).astype(np.int8).tofile(src)
    for mirrored, f in ((False, 0.3e6), (True, -0.3e6)):
        c1.convert(src, dst, 0.15, mirrored=mirrored)
        y = np.fromfile(dst, np.int8).astype(np.float32)
        z = y[0::2] + 1j * y[1::2]
        assert z.size == int(0.15 * c1.FS / c1.DEC)
        fr = np.fft.fftfreq(z.size, c1.DEC / c1.FS)
        assert abs(fr[np.argmax(np.abs(np.fft.fft(z)))] - f) < 2e3
    assert json.load(open(dst + ".json"))["fc"] == 1575.42e6
