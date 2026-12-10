"""Stage 6C: Doppler velocity, carrier smoothing, Kalman filter."""

import re

import numpy as np
import pytest

from gnsslab import estimation as es
from gnsslab import navigation as nv
from gnsslab import position as po
from gnsslab.constants import C

T0 = 300630.0
WEEK = 2448
VELOCITY = np.array([10.0, -5.0, 0.0])          # east, north, up [m/s]


def test_satellite_velocity():
    eph = nv.example_ephemeris(5, nv.toe_for(T0), WEEK)
    v = es.satellite_velocity(eph, T0, 0.075)
    # GPS satellites move at ≈ 3.9 km/s inertially, ≈ 3–4 km/s in ECEF
    assert 2500 < np.linalg.norm(v) < 4500


def test_hatch_reduces_noise():
    rng = np.random.default_rng(1)
    fs = 1000.0
    h = es.HatchSmoother(fs, window=100)
    true = 2.2e7 + 800.0 * np.arange(200)       # range grows 800 m/s
    phase = -(true - true[0]) / es.LAMBDA        # carrier follows −range
    out = [h.update(5, k * fs, true[k] + rng.normal(0, 5), phase[k], 3 * fs)[0]
           for k in range(200)]
    err = np.array(out) - true
    assert np.std(err[100:]) < 1.0               # raw code: 5 m
    # a cycle slip (jump of the carrier) restarts the filter
    p, n = h.update(5, 200 * fs, true[-1] + 800, phase[-1] - 0.5 / es.LAMBDA * 1000, 3 * fs)
    assert n == 1 and h.resets == 1


def test_ekf_static_converges():
    """Plain geometry without signal processing: the filter beats the single epoch."""
    rng = np.random.default_rng(2)
    rx = po.lla_to_ecef(51.23, 6.79, 75.0)
    ephs = {p: nv.example_ephemeris(p, nv.toe_for(T0), WEEK) for p in range(1, 33)}
    corr = po.Corrections(ionosphere=False, troposphere=False)
    visible = [p for p, e in ephs.items()
               if po.signal_time(e, rx, T0, atmosphere=False)[2] > 15][:7]
    par = es.EstimatorParams()
    ekf = es.Ekf(par)
    clock = 3e4
    errors, single = [], []
    for k in range(60):
        t = T0 + k
        meas = {p: (po.signal_time(ephs[p], rx, t, atmosphere=False)[0]
                    - (clock + 150.0 * k + rng.normal(0, 3)) / C, False, 45.0) for p in visible}
        lsq = po.solve([(p, m[0]) for p, m in meas.items()], ephs, t, corr, 5, sample=k)
        single.append(np.linalg.norm(lsq.ecef - rx))
        if k == 0:
            ekf.init(lsq, None, None)
            continue
        ekf.predict(1.0)
        sol = ekf.update(meas, {}, ephs, t, corr, 5, k)
        errors.append(np.linalg.norm(sol.ecef - rx))
    assert np.mean(errors[-20:]) < 0.5 * np.mean(single[-20:])
    assert ekf.x[7] == pytest.approx(150.0, abs=2.0)      # drift from the code alone


@pytest.fixture(scope="module")
def moving(tmp_path_factory):
    from gnsslab.signalgen import generate_file
    from gnsslab.tracking import ChannelStart, TrackParams, track_channel
    f = po.maidenhead_square("JO31jf")
    sz, rx = po.scenario_from_orbits(f["lat"], f["lon"], 75.0, T0 - 3.0, 26.0, fs=2e6,
                                     max_sats=6, ppm=0.5, seed=4, velocity_enu=VELOCITY)
    path = str(tmp_path_factory.mktemp("move") / "move.bin")
    generate_file(path, sz, 26.0)
    tracks = [track_channel(path, ChannelStart(s.prn, sz.measured_doppler(s),
                                               s.code_phase * sz.fs / 1.023e6),
                            TrackParams(fs=sz.fs))
              for s in sz.sats]
    chans, notes = po.channels_from(tracks, nv.decode(tracks))
    assert len(chans) == 6, notes
    lat, lon, _ = po.ecef_to_lla(rx)
    r = po.enu_matrix(lat, lon)
    return path, sz, rx, chans, r


def _errors(sols, rx, r):
    """Position errors (ENU) against the true, moving position."""
    v = r.T @ VELOCITY
    return np.array([r @ (l.ecef - (rx + v * (l.t_gps - (T0 - 3.0)))) for l in sols])


def test_doppler_velocity_and_drift(moving):
    _, sz, rx, chans, r = moving
    sols = po.positions(chans, sz.fs, 1.0, estimator=es.Estimator(
        sz.fs, es.EstimatorParams(solver="ls", smoothing=False)))
    with_v = [l for l in sols if l.velocity is not None]
    assert len(with_v) >= 20
    v = np.array([l.velocity_enu for l in with_v])
    assert np.abs(v.mean(axis=0) - VELOCITY).max() < 0.05
    assert v.std(axis=0).max() < 0.1
    drift = np.array([l.drift_mps for l in with_v]) / C * 1e6
    assert drift.mean() == pytest.approx(0.5, abs=0.005)    # crystal error of the scenario
    z = po.summary(sols, None)
    assert z["velocity"]["speed_mean"] == pytest.approx(np.hypot(10, 5), abs=0.05)
    assert z["velocity"]["doppler_drift_ppm"] == pytest.approx(z["clock_drift_ppm"], abs=0.01)


def test_smoothing_reduces_spread(moving):
    _, sz, rx, chans, r = moving
    raw = po.positions(chans, sz.fs, 1.0)
    smooth = po.positions(chans, sz.fs, 1.0, estimator=es.Estimator(
        sz.fs, es.EstimatorParams(solver="ls", smoothing=True)))
    e_raw, e_smooth = _errors(raw, rx, r), _errors(smooth, rx, r)
    assert all(l.smoothed for l in smooth[2:])
    assert np.linalg.norm(e_smooth.std(axis=0)) < 0.6 * np.linalg.norm(e_raw.std(axis=0))


def test_ekf_moving(moving):
    _, sz, rx, chans, r = moving
    sols = po.positions(chans, sz.fs, 1.0, estimator=es.Estimator(sz.fs, es.EstimatorParams()))
    assert len(sols) >= 20 and all(l.kind == "ekf" for l in sols)
    e = _errors(sols, rx, r)
    assert np.linalg.norm(e[-10:].mean(axis=0)) < 4.0
    v = np.array([l.velocity_enu for l in sols[-10:]])
    assert np.abs(v.mean(axis=0) - VELOCITY).max() < 0.2


def test_cli_pos_solvers(moving, capsys):
    from gnsslab.cli import main
    path = moving[0]
    assert main(["pos", path, "--fs", "2e6", "--processes", "1", "--reference", ""]) == 0
    out = capsys.readouterr().out
    assert "Kalman filter + carrier smoothing" in out
    speed = float(re.search(r"– speed ([0-9.]+) m/s", out).group(1))
    assert speed == pytest.approx(np.hypot(10, 5), abs=0.15)
    assert main(["pos", path, "--fs", "2e6", "--processes", "1", "--reference", "",
                 "--solver", "ls", "--no-smoothing", "--no-velocity"]) == 0
    out = capsys.readouterr().out
    assert "least squares per epoch" in out and "velocity (mean" not in out


def test_noise_factor():
    assert es.noise_factor(None) == 1.0
    assert es.noise_factor(45.0) == pytest.approx(1.0)
    assert es.noise_factor(30.0) == pytest.approx(10 ** 0.75)
    assert es.noise_factor(10.0) == es.noise_factor(25.0)     # clipped


def _geometry(n_sats=7):
    rx = po.lla_to_ecef(51.23, 6.79, 75.0)
    ephs = {p: nv.example_ephemeris(p, nv.toe_for(T0), WEEK) for p in range(1, 33)}
    visible = [p for p, e in ephs.items()
               if po.signal_time(e, rx, T0, atmosphere=False)[2] > 15][:n_sats]
    return rx, ephs, visible


def test_ekf_keeps_four_satellites():
    """With four satellites a big error is not rejected (it cannot be identified);
    with five the faulty one is."""
    rx, ephs, visible = _geometry(5)
    corr = po.Corrections(ionosphere=False, troposphere=False)
    for n, expect_reject in ((4, False), (5, True)):
        sats = visible[:n]
        ekf = es.Ekf(es.EstimatorParams())
        meas = {p: (po.signal_time(ephs[p], rx, T0, atmosphere=False)[0], False, 45.0)
                for p in sats}
        lsq = po.solve([(p, m[0]) for p, m in meas.items()], ephs, T0, corr, 5)
        ekf.init(lsq, None, None)
        ekf.p = np.diag([4.0] * 3 + [1.0] * 3 + [4.0, 1.0])
        ekf.predict(1.0)
        meas = {p: (po.signal_time(ephs[p], rx, T0 + 1.0, atmosphere=False)[0], False, 45.0)
                for p in sats}
        bad = sats[0]
        meas[bad] = (meas[bad][0] - 80.0 / C, False, 45.0)       # 80 m error
        sol = ekf.update(meas, {}, ephs, T0 + 1.0, corr, 5, 1)
        assert (bad in sol.rejected) == expect_reject
        assert len(sol.sats) == (n - 1 if expect_reject else n)


def test_ekf_bridges_three_satellites():
    rx, ephs, visible = _geometry(5)
    corr = po.Corrections(ionosphere=False, troposphere=False)
    est = es.Estimator(1000.0, es.EstimatorParams(smoothing=False, velocity=False))

    class Fixed:                       # minimal channel with an exact satellite time
        def __init__(self, prn):
            self.prn, self.eph = prn, ephs[prn]

        def t_sv(self, s):
            return po.signal_time(self.eph, rx, T0 + s / 1000.0 - 1e-3, atmosphere=False)[0]

        def doppler(self, *a):
            return None

        def phase(self, s):
            return None

        def cn0_at(self, s):
            return 45.0

    chans = [Fixed(p) for p in visible]
    clock = lambda s: T0 + s / 1000.0 - 1e-3            # noqa: E731 – receiver clock
    for k in range(5):
        sol, _ = est.epoch(chans, k * 1000.0, clock(k * 1000.0), corr)
        assert sol is not None
    # a young filter (4 s of full epochs) does not bridge yet (live test 10 Dec 2026)
    assert not est.can_bridge(5000.0)
    for k in range(5, 21):
        sol, _ = est.epoch(chans, k * 1000.0, clock(k * 1000.0), corr)
    t = 21000.0
    sol, snap = est.epoch(chans[:3], t, clock(t), corr)
    assert snap is None and sol is not None and len(sol.sats) == 3
    assert np.linalg.norm(sol.ecef - rx) < 5.0
    # after bridge_s without a full epoch the filter stops
    assert est.can_bridge(20000.0 + 59e3) and not est.can_bridge(20000.0 + 61e3)
    sol, _ = est.epoch(chans[:2], t + 1000.0, clock(t + 1000.0), corr)
    assert sol is None


def test_oscillator_error_estimated(moving):
    """HackRF LO off by 11 Hz: carrier phase drifts against the code for all
    satellites alike. The estimator finds the offset; smoothing then no
    longer runs away and restarts."""
    from dataclasses import replace
    _, sz, rx, chans, r = moving
    lo = 11.0
    bad = [replace(k, carrier_phase=k.carrier_phase + lo * k.sample / sz.fs,
                   f_carrier=k.f_carrier + lo) for k in chans]
    est = es.Estimator(sz.fs, es.EstimatorParams(solver="ls"))
    sols = po.positions(bad, sz.fs, 1.0, estimator=est)
    assert est.lo_hz == pytest.approx(lo, abs=1.5)
    assert est.hatch.resets == 0
    drift = np.array([l.drift_mps for l in sols if l.drift_mps is not None]) / C * 1e6
    assert drift[5:].mean() == pytest.approx(0.5, abs=0.01)
    # without the estimate the smoothed ranges run away by λ·11 Hz ≈ 2 m/s
    off = es.Estimator(sz.fs, es.EstimatorParams(solver="ls", lo_estimate=False))
    po.positions(bad, sz.fs, 1.0, estimator=off)
    assert off.hatch.resets > 0
