"""Stage 8 step 4: own ionosphere measurements – S4, ΔTEC/ROTI, B1C/B1I pair."""

from types import SimpleNamespace

import numpy as np
import pytest

from gnsslab import ionomon as im, position as po

FS = 4e6


def _channel(sid, f_hz, tec, T=600.0, step=10, lo_hz=11.0):
    """Code arrival and carrier phase of a satellite with ionosphere tec(t) [TECU]
    (every step-th 1-ms code period), receiver LO off by lo_hz."""
    k = np.arange(0, int(T / 1e-3), step)
    t_tx = k * 1e-3
    rng = 20e6 + 300.0 * t_tx
    i = tec(t_tx) * im.metres_per_tecu(f_hz)
    arrival = t_tx + (rng + i) / im.C
    lam = im.C / f_hz
    phase = -(rng - i) / lam + 0.37 + lo_hz * arrival        # NCO phase: −range + I
    return po.Channel(sid, {}, arrival * FS, np.ones(len(k), bool), 0, 0.0, None, phase,
                      None, step * 1e-3)


def test_metres_per_tecu():
    assert im.metres_per_tecu() == pytest.approx(0.1624, abs=1e-4)
    f1, f2 = 1575.42e6, 1561.098e6
    assert im.metres_per_tecu(f1) * ((f1 / f2) ** 2 - 1) == pytest.approx(0.0030, abs=1e-4)


def test_cmc_recovers_tec_changes_and_removes_lo_trend():
    wave = lambda t: 3.0 * np.sin(2 * np.pi * t / 200)
    ramp = lambda t: 0.5 * t / 60
    chans = [_channel(po.sat_id("beidou", 30), 1575.42e6, wave),
             _channel(po.sat_id("gps", 5), 1575.42e6, lambda t: 0 * t),
             _channel(po.sat_id("gps", 7), 1575.42e6, ramp)]
    r = im.cmc_all(chans, FS)
    # the common trend is the LO error: λ·11 Hz / 2 → TECU/min
    assert r[chans[1].prn].trend_tecu_min == pytest.approx(
        im.C / 1575.42e6 * 11.0 / 2 / im.metres_per_tecu() * 60, rel=0.01)
    assert np.ptp(r[chans[1].prn].dtec) < 0.01
    assert np.ptp(r[chans[0].prn].dtec) / 2 == pytest.approx(3.0, abs=0.05)
    assert np.ptp(r[chans[2].prn].dtec) == pytest.approx(5.0, abs=0.1)
    # ROT of 3·sin(2πt/200): amplitude 5.65 TECU/min → standard deviation ≈ 4
    assert 3.3 < r[chans[0].prn].summary()["roti_median"] < 4.2
    assert r[chans[1].prn].summary()["roti_median"] < 0.01


def test_dual_frequency_b1c_b1i():
    wave = lambda t: 3.0 * np.sin(2 * np.pi * t / 200)
    c1 = _channel(po.sat_id("beidou", 30), 1575.42e6, wave)
    c2 = _channel(po.sat_id("b1i", 30), 1561.098e6, wave)
    d = im.dual_frequency(c1, c2, FS)
    truth = wave(d.t)
    truth = truth - truth[0]
    tt = d.t - d.t[0]
    truth = truth - np.polyval(np.polyfit(tt, truth, 1), tt) + np.polyval(
        np.polyfit(tt, truth, 1), 0)
    assert np.corrcoef(d.dtec, truth)[0, 1] > 0.99
    assert np.ptp(d.dtec) / 2 == pytest.approx(3.0, rel=0.2)
    # the common LO error leaves (λ₁ − λ₂)·11 Hz as trend
    assert d.trend_mm_s == pytest.approx((im.C / 1575.42e6 - im.C / 1561.098e6) * 11.0 * 1000,
                                         rel=0.02)


@pytest.mark.parametrize("s4_true", [0.0, 0.3])
def test_s4_with_noise_floor(s4_true):
    rng = np.random.default_rng(1)
    n = 120_000                                         # 120 s of 1-ms values
    g = np.exp(rng.standard_normal(n // 50) * s4_true)
    g = np.repeat(g / g.mean(), 50)                     # intensity, 50-ms correlation
    amp = np.sqrt(10 ** (42 / 10) * 1e-3)              # 42 dB-Hz, unit noise
    z = amp * np.sqrt(g) + (rng.standard_normal(n) + 1j * rng.standard_normal(n)) / np.sqrt(2)
    tr = SimpleNamespace(fs=FS, data={"sample": np.arange(n) * 4000.0, "ip": z.real,
                                      "qp": z.imag, "cn0": np.full(n, 42.0)})
    r = im.s4_from_track(tr, 1e-3)
    z = r.summary()
    assert z["windows"] == 1
    assert z["noise_median"] == pytest.approx(0.08, abs=0.01)
    true = float(np.sqrt(np.var(g) / np.mean(g) ** 2))
    assert z["s4_median"] == pytest.approx(true, abs=0.06)
