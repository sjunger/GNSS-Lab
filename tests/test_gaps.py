"""Dropped samples: found from the code phase jumps, whole ms from the bit edges."""

import numpy as np
import pytest

from gnsslab import gaps, signalgen as sg
from gnsslab.iq import read_iq, write_iq
from gnsslab.wideband import GapFiller


def _recording(path, cut_s, missing, dur=14.0):
    sz = sg.random_scenario(6, cn0_range=(40, 46), seed=3)
    n = int(dur * 4e6)
    gen = sg.Generator(sz, n)
    cut = int(cut_s * 4e6)
    pos = 0
    while pos < n:
        m = min(1 << 20, n - pos)
        x = gen.block(pos, m)
        keep = np.ones(m, bool)
        a, b = max(cut, pos), min(cut + missing, pos + m)
        if b > a:
            keep[a - pos:b - pos] = False
        write_iq(path, x[keep], "int8", append=pos > 0)
        pos += m
    return cut


@pytest.mark.parametrize("missing", [3062, 37680])
def test_gap_found_with_whole_ms(tmp_path, missing):
    p = str(tmp_path / "g.bin")
    cut = _recording(p, 6.3, missing)
    r = gaps.find_gaps(p)
    assert len(r.gaps) == 1
    g = r.gaps[0]
    assert abs(g.sample - cut) <= 4000            # within 1 ms
    assert g.missing == pytest.approx(missing, abs=1.0)


def test_no_gap(tmp_path):
    p = str(tmp_path / "n.bin")
    _recording(p, 100.0, 0, dur=8.0)
    assert gaps.find_gaps(p).gaps == []


def test_gap_filler(tmp_path):
    p = str(tmp_path / "f.bin")
    x = (np.arange(100) % 50 - 25).astype(np.float32) + 0j
    write_iq(p, x, "int8")
    f = GapFiller(p, "int8", [(40, 7)])
    y = f.read(0, f.total)
    assert f.total == 107
    assert np.all(y[40:47] == 0)
    assert np.allclose(y[:40], read_iq(p, "int8", 0, 40))
    assert np.allclose(y[47:], read_iq(p, "int8", 40, 60))
    assert np.allclose(f.read(45, 10), y[45:55])
