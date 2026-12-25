"""Live wideband mode: the streaming splitter equals split(), WideSource keeps
both bands on one sample axis."""
import numpy as np
import pytest

from gnsslab import live
from gnsslab import wideband as wb
from gnsslab.iq import read_iq, write_iq


def _noise(n, seed=0):
    rng = np.random.default_rng(seed)
    return ((rng.standard_normal(n) + 1j * rng.standard_normal(n)) * 20).astype(np.complex64)


def test_splitter_matches_split(tmp_path):
    p = tmp_path / "w.bin"
    write_iq(str(p), _noise(300_000), "int8")
    x = read_iq(str(p), "int8")
    r = wb.split(str(p), outputs={"l1": str(tmp_path / "l1.bin"), "b1i": str(tmp_path / "b1i.bin")})
    s = wb.Splitter()
    s.scale = dict(r.scale)
    got = {"l1": [], "b1i": []}
    pos = 0
    for n in (999, 40_001, 77_777, 181_223):
        out = s.feed(pos, x[pos:pos + n])
        for b in got:
            got[b].append(out[b])
        pos += n
    for b in got:
        y = np.concatenate(got[b])
        ref = read_iq(str(tmp_path / f"{b}.bin"), "int8")
        q = np.clip(np.round(y.real), -128, 127)
        m = min(len(q), len(ref))
        assert m >= len(ref) - 1
        d = np.abs(q[:m] - ref.real[:m])
        assert d.max() <= 1 and np.mean(d > 0) < 1e-4       # a value on the edge of rounding


def test_splitter_fills_dropped_input():
    s = wb.Splitter(fixed_scale=1.0)
    a = s.feed(0, _noise(10_000))
    b = s.feed(15_000, _noise(10_000, 1))          # 5000 input samples lost
    assert s.filled == 5000
    assert len(a["l1"]) + len(b["l1"]) == 25_000 // wb.DECIM            # same length as split()


def test_wide_source_pairs_bands(tmp_path):
    p = tmp_path / "w.bin"
    write_iq(str(p), _noise(400_000), "int8")
    src = live.WideSource(live.FileSource(str(p), wb.WIDE_FS, "int8", speed=0), process=False)
    src.start()
    total = 0
    while not src.finished:
        for start, iq in src.fetch(4):
            band = src.take_band(start)
            assert band is not None and band.size == iq.size
            assert start == total
            total += iq.size
    src.wait()
    assert src.error is None
    assert total == 400_000 // wb.DECIM


def test_wide_source_process(tmp_path):
    """Split in its own process: bands come back as int8, same as split()."""
    p = tmp_path / "w.bin"
    write_iq(str(p), _noise(400_000), "int8")
    r = wb.split(str(p), outputs={"l1": str(tmp_path / "l1.bin"), "b1i": str(tmp_path / "b1i.bin")})
    src = live.WideSource(live.FileSource(str(p), wb.WIDE_FS, "int8", speed=0), process=True)
    src.start()
    got = {"l1": [], "b1i": []}
    while not src.finished:
        for start, iq in src.fetch(4):
            got["l1"].append(iq)
            got["b1i"].append(src.take_band(start))
    src.wait()
    assert src.error is None
    for b in got:
        y = np.concatenate(got[b])
        ref = read_iq(str(tmp_path / f"{b}.bin"), "int8")
        assert y.size == ref.size
        # the scale comes from the first block instead of the whole file: compare shapes
        c = np.vdot(y, ref) / (np.linalg.norm(y) * np.linalg.norm(ref))
        assert abs(c) > 0.999


@pytest.mark.parametrize("n, pos", [(121, 0), (125, 7), (20000, 19990), (47123, -120),
                                    (190003, 123456789)])
def test_split_like_the_direct_formula(n, pos):
    """The common Fourier transform for both bands against mixer, low-pass and decimation
    written out, for any block length and mixer phase."""
    from gnsslab import wideband as wb
    rng = np.random.default_rng(n)
    x = (rng.normal(0, 20, n) + 1j * rng.normal(0, 20, n)).astype(np.complex64)
    h = wb.lowpass()
    y = wb.BandFilter(wb.WIDE_FS, wb.WIDE_FC, h)(x, pos)
    m = np.unique(np.linspace(0, (n - wb.TAPS) // wb.DECIM, 300).astype(int))
    k = m[:, None] * wb.DECIM + np.arange(wb.TAPS)
    for b, f in wb.BANDS.items():
        turns = ((k + pos) * round((f - wb.WIDE_FC) / 1e3) % 20000) / 20000
        want = (x[k] * np.exp(-2j * np.pi * turns)) @ h.astype(float)
        assert len(y[b]) == (n - wb.TAPS) // wb.DECIM + 1
        assert np.abs(y[b][m] - want).max() < 2e-3          # input 28 LSB rms
