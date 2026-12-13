"""Radar view of the deviation from an exact position (radar.py)."""

import numpy as np
import pytest

from gnsslab import position as po, radar


def test_parse_position():
    assert radar.parse_position("") is None
    assert radar.parse_position("50.5, 7.25") == (50.5, 7.25, 0.0)
    assert radar.parse_position("50.5;7.25;120") == (50.5, 7.25, 120.0)
    with pytest.raises(ValueError):
        radar.parse_position("95, 7")
    with pytest.raises(ValueError):
        radar.parse_position("50.5")


def test_deviation_bearing_and_distance():
    ref = (48.0, 11.0, 500.0)
    # a fix 30 m east and 40 m north, 2 m higher
    r = po.enu_matrix(ref[0], ref[1])
    x = po.lla_to_ecef(*ref) + r.T @ np.array([30.0, 40.0, 2.0])
    enu = radar.deviations(np.array([x]), ref)
    assert np.allclose(enu[0], [30, 40, 2], atol=1e-6)
    z = radar.summary(enu)
    assert z["distance_m"] == pytest.approx(50.0)
    assert z["bearing_deg"] == pytest.approx(36.87, abs=0.01)
    assert radar.nice_radius(57.5) == 100 and radar.nice_radius(3) == 4
    assert radar.nice_radius(15) == 20 and radar.nice_radius(33) == 40


def test_heat_fades_and_stays_in_the_circle():
    en = np.array([[10.0, 0.0], [-10.0, 0.0]])          # east fresh, west old
    img = radar.heat(en, np.array([0.0, 60.0]), radius=20.0, n=81, tau=20.0)
    assert img.shape == (81, 81) and img.max() == pytest.approx(1.0)
    mid = 40
    east, west = img[mid, mid + 20], img[mid, mid - 20]   # columns = east
    assert east == pytest.approx(1.0, abs=0.05) and 0 < west < 0.5 * east
    assert img[0, 0] == 0.0                              # corner outside the circle
    north = radar.heat(np.array([[0.0, 15.0]]), np.array([0.0]), 20.0, n=81)
    assert north[mid + 30, mid] > north[mid - 30, mid]   # rows = north
    assert radar.heat(en, np.array([500.0, 500.0]), 20.0, n=81).max() == 0.0


def test_spot_size_follows_the_estimated_error():
    from types import SimpleNamespace
    good = SimpleNamespace(residuals={i: 0.5 for i in range(8)}, dop={"hdop": 1.0})
    bad = SimpleNamespace(residuals={i: (-1) ** i * 6.0 for i in range(6)}, dop={"hdop": 2.5})
    assert radar.horizontal_sigma(good) == pytest.approx(1.5)        # floor 1.5 m
    assert radar.horizontal_sigma(bad) == pytest.approx(2.5 * 6.0 * (6 / 2) ** 0.5)
    en, ages = np.array([[0.0, 0.0]]), np.array([0.0])
    small = radar.heat(en, ages, 20.0, n=81, sigmas=[2.0], gamma=1.0)
    wide = radar.heat(en, ages, 20.0, n=81, sigmas=[8.0], gamma=1.0)
    mid = 40                                          # one pixel = 0.5 m
    assert small[mid, mid + 10] == 0.0 < wide[mid, mid + 10]           # 5 m east
    # the visible edge of the spot lies at ±σ (the red circle)
    assert wide[mid, mid + 15] > 0.0 and wide[mid, mid + 17] == 0.0    # 7.5 / 8.5 m
    assert small[mid, mid + 3] > 0.0 and small[mid, mid + 5] == 0.0    # 1.5 / 2.5 m
    # σ jumps from 2 to 8 m: the cloud grows at once …
    ages = np.arange(20.0, -1.0, -1.0)                 # one fix per second
    assert radar.cloud_sigma([2.0] * 20 + [8.0], ages, tau=4.0) == pytest.approx(8.0)
    # … and shrinks back with a delay: 4 s after the drop to 2 m, 2 + 6/e
    assert radar.cloud_sigma([8.0] * 17 + [2.0] * 4, ages, tau=4.0) == \
        pytest.approx(2.0 + 6.0 * np.exp(-1.0))
    assert radar.cloud_sigma([8.0] * 5 + [2.0] * 16, ages, tau=4.0) == \
        pytest.approx(2.0 + 6.0 * np.exp(-4.0))
