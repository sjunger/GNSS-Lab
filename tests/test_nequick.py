"""NeQuick G against the benchmark of the JRC reference implementation (EUPL v1.2)."""

import os

import pytest

from gnsslab import nequick as nq

HERE = os.path.join(os.path.dirname(__file__), "data")

pytestmark = pytest.mark.skipif(not nq.available(), reason="NeQuick G data files missing")


@pytest.mark.parametrize("name", ["benchmarkHigh", "benchmarkMid", "benchmarkLow"])
def test_benchmark(name):
    lines = open(os.path.join(HERE, name)).read().split("\n")
    ai = [float(x) for x in lines[0].split()]
    n = 0
    for line in lines[1:]:
        v = line.split()
        if len(v) < 9:
            continue
        m, ut, lon1, lat1, h1, lon2, lat2, h2, ref = map(float, v)
        got = nq.stec(ai, int(m), ut, (lat1, lon1, h1), (lat2, lon2, h2))
        assert got == pytest.approx(ref, abs=1e-4)
        n += 1
    assert n == 36


def test_modip_and_az():
    assert nq.modip(90.0, 0.0) == 90.0
    assert -90 < nq.modip(50.0, 7.0) < 90
    assert nq.effective_ionisation([0, 0, 0], 40.0) == 63.7
    assert nq.effective_ionisation([1000, 0, 0], 40.0) == 400.0


def test_delay_for_is_cached_and_scaled():
    ai = {"ai0": 130.0, "ai1": -0.26, "ai2": -0.0073}
    rx, sat = (50.0, 7.0, 100.0), (30.0, 10.0, 23.2e6)
    d1 = nq.delay_for(ai, rx, sat, 2448, 300000.0)
    d5 = nq.delay_for(ai, rx, sat, 2448, 300000.0, f_hz=1176.45e6)
    assert d1 > 0 and d5 / d1 == pytest.approx((1575.42 / 1176.45) ** 2)


def test_delay_for_absurd_input_gives_zero():
    """A solution gone astray must not raise (live run ended with OverflowError)."""
    ai = {"ai0": 130.0, "ai1": -0.26, "ai2": -0.007}
    sat = (20.0, 10.0, 23.2e6)
    assert nq.delay_for(ai, (50.0, 7.0, 100.0), sat, 10**9, 0.0) == 0.0
    assert nq.delay_for(ai, (50.0, 7.0, 100.0), sat, 2400, float("nan")) == 0.0
    assert nq.delay_for(ai, (50.0, 7.0, 5e7), sat, 2400, 1000.0) == 0.0
