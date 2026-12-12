"""tools/iono_vs_ionex.py: delay → TEC conversion and the model functions."""
import datetime as dt
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "tools"))
import iono_vs_ionex as iv  # noqa: E402

from gnsslab import navigation as nv  # noqa: E402


def test_tecu_of_delay():
    # 1 TECU delays L1 by 40.3e16 / f² = 0.162 m
    d = 40.3e16 / iv.F_L1 ** 2 / iv.C
    assert iv.tecu(d, iv.F_L1) == pytest.approx(1.0)


def test_klobuchar_night_value_and_models():
    par = {"gps": dict(nv.EXAMPLE_IONO_UTC), "d1": dict(nv.EXAMPLE_IONO_UTC)}
    mods = dict(iv.models(par))
    assert set(mods) == {"Klobuchar GPS", "Klobuchar D1"}
    t = dt.datetime(2026, 12, 11, 2, 0)                 # night over Europe
    tow = 5 * 86400 + 2 * 3600 + 18
    # at night Klobuchar is the constant 5 ns ≈ 9.2 TECU on L1
    assert mods["Klobuchar GPS"](50.0, 10.0, t, tow) == pytest.approx(9.25, abs=0.05)
    assert mods["Klobuchar D1"](50.0, 10.0, t, tow) == pytest.approx(
        iv.tecu(5e-9, iv.F_B1I), abs=0.05)


def test_nequick_vertical():
    from gnsslab import nequick
    if not nequick.available():
        pytest.skip("NeQuick G files missing")
    mods = dict(iv.models({"nequick": {"ai0": 120.0, "ai1": 0.0, "ai2": 0.0}}))
    noon = mods["NeQuick G"](45.0, 10.0, dt.datetime(2026, 12, 11, 12, 0), 0.0)
    night = mods["NeQuick G"](45.0, 10.0, dt.datetime(2026, 12, 11, 1, 0), 0.0)
    assert 3.0 < night < noon < 60.0
