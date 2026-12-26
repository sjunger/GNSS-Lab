"""Stage 16: two HackRFs, one position (tie of the second stream to the first)."""
import numpy as np
import pytest

from gnsslab import navigation as nv
from gnsslab import position as po
from gnsslab import twodev
from gnsslab.constants import C

T_START = 345600.0 + 3600.0
WEEK = 2448


def _channel(prn, rx, eps, start_s, fs, duration=60.0, period=0.1, l2c=False,
             eps_rate=0.0, delay_m=0.0, iono=None):
    """Channel of a receiver whose clock runs fast by eps (+ eps_rate per second:
    a crystal still warming up) and whose stream starts at the GPS time
    T_START + start_s (sample 0); delay_m delays the signal (hardware)."""
    eph = nv.example_ephemeris(prn, nv.toe_for(T_START), WEEK)
    if l2c:
        from gnsslab import cnav
        eph = cnav.example_ephemeris(prn, nv.toe_for(T_START), WEEK, "l2c")
        prn = prn + po.L2C_ID
    t_true = T_START + start_s + np.linspace(-1.0, duration + 1.0, 800)
    tsv = np.array([po.signal_time(eph, rx, t, iono)[0] for t in t_true])
    k_sv = np.arange(np.ceil(tsv[0] / period), np.floor(tsv[-1] / period)) * period
    t_at = np.interp(k_sv, tsv, t_true)              # true receive time of each period
    tau = t_at - T_START - start_s + delay_m / 299792458.0
    sample = (tau * (1.0 + eps) + 0.5 * eps_rate * tau ** 2) * fs
    ok = (sample >= 0) & (sample <= duration * fs)
    sample, k_sv = sample[ok], k_sv[ok]
    return po.Channel(prn, eph, sample, np.ones(len(sample), bool), 0, float(k_sv[0]),
                      period_s=period)


def _visible(rx, n):
    els = []
    for prn in range(1, 33):
        eph = nv.example_ephemeris(prn, nv.toe_for(T_START), WEEK)
        _, _, el = po.signal_time(eph, rx, T_START, atmosphere=False)
        if el > 10:
            els.append((el, prn))
    return [p for _, p in sorted(els, reverse=True)[:n]]


@pytest.fixture(scope="module")
def scene():
    f = po.maidenhead_square("JN58")
    rx = po.lla_to_ecef(f["lat"], f["lon"], 80.0)
    return rx, _visible(rx, 7)


def _fix(chans, fs, rx):
    sols = po.positions(chans, fs, 2.0)
    assert sols
    return max(np.linalg.norm(s.ecef - rx) for s in sols)


def test_free_running_clocks(scene):
    """Two crystals, 0.8 ppm apart, B starts 3.2 ms later: the tie finds both, and
    A's four satellites plus B's two give one position."""
    rx, prns = scene
    fs_a, fs_b = 4e6, 20e6
    a = [_channel(p, rx, 0.5e-6, 0.0, fs_a, l2c=True) for p in prns[:4]]
    b = [_channel(p, rx, -0.3e-6, 0.0032, fs_b) for p in prns[4:6]]
    tie = twodev.estimate(a, b, fs_a, fs_b)
    assert tie.rate_ppm == pytest.approx(-0.8, abs=0.01)
    # t_B = t_A + Δ: B's clock reads 3.2 ms less at the same moment
    assert tie.delta0_s == pytest.approx(-0.0032, abs=2e-7)
    assert tie.spread_m < 1.0
    joint = twodev.joint_channels(a, b, tie, fs_a, fs_b)
    assert [k.device for k in joint] == [0, 0, 0, 0, 1, 1]
    assert _fix(joint, fs_a, rx) < 1.0


def test_synchronised_clocks(scene):
    """Common clock: only the start offset is estimated."""
    rx, prns = scene
    a = [_channel(p, rx, 0.4e-6, 0.0, 4e6) for p in prns[:3]]
    b = [_channel(p, rx, 0.4e-6, -0.0005, 4e6, l2c=True) for p in prns[3:6]]
    tie = twodev.estimate(a, b, 4e6, 4e6, sync=True)
    assert tie.sync and tie.rate == 0.0
    assert tie.delta0_s == pytest.approx(0.0005 * (1 + 0.4e-6), abs=2e-7)
    assert _fix(twodev.joint_channels(a, b, tie, 4e6, 4e6), 4e6, rx) < 1.0
    assert "common clock" in tie.text()


def test_sync_claimed_but_clocks_differ(scene):
    """--sync with two free-running crystals: the constant offset does not fit, and
    the tie says so."""
    rx, prns = scene
    a = [_channel(p, rx, 0.4e-6, 0.0, 4e6) for p in prns[:4]]
    b = [_channel(p, rx, 0.2e-6, 0.0, 4e6, l2c=True) for p in prns[4:6]]
    tie = twodev.estimate(a, b, 4e6, 4e6, sync=True)
    assert tie.spread_m > 100
    assert "not synchronised" in tie.text()


def test_too_few_satellites(scene):
    rx, prns = scene
    a = [_channel(p, rx, 0.0, 0.0, 4e6) for p in prns[:3]]
    b = [_channel(p, rx, 0.0, 0.0, 4e6, l2c=True) for p in prns[3:4]]
    assert twodev.estimate(a, b, 4e6, 4e6) is None


def test_carrier_in_the_clock_of_a(scene):
    """The carrier of B is moved by δ·f, so B's Dopplers fit A's crystal."""
    rx, prns = scene
    k = _channel(prns[0], rx, 0.0, 0.0, 4e6)
    k = po.replace(k, f_carrier=np.full(len(k.sample), 100.0),
                   carrier_phase=np.zeros(len(k.sample)))
    tie = twodev.Tie(0.0, -0.2e-6)
    m = twodev.to_frame(k, tie, 4e6, 4e6)
    assert m.f_carrier[0] == pytest.approx(100.0 - 0.2e-6 * 1575.42e6)
    assert m.device == 1


def test_drift_per_serial(tmp_path):
    """Each HackRF keeps its own crystal value; the top level stays as it was."""
    from gnsslab import drift
    f = str(tmp_path / "drift.json")
    assert drift.store(0.348, "live", f)
    assert drift.store(0.186, "live", f, serial="b1")
    assert drift.load(f)["drift_ppm"] == 0.348
    assert drift.load(f, "b1")["drift_ppm"] == 0.186
    assert drift.load(f, "new")["drift_ppm"] == 0.348         # not seen yet: fallback
    assert drift.store(0.35, "x.bin", f)                     # top level keeps the devices
    assert drift.load(f, "b1")["drift_ppm"] == 0.186
    assert "HackRF …b1" in drift.start_offset(f, "b1")["offset_source"]


def test_crystal_still_warming_up(scene):
    """21 December 2026: the crystal of the second HackRF changed its rate during
    the run. A line over the whole recording lags; the tie over 60 s together
    with the remaining offset in the solution keeps the position."""
    rx, prns = scene
    a = [_channel(p, rx, 0.3e-6, 0.0, 4e6, duration=240.0, l2c=True) for p in prns[:4]]
    b = [_channel(p, rx, 0.1e-6, 0.001, 4e6, duration=240.0, eps_rate=1e-10)
         for p in prns[4:7]]
    line = twodev.estimate(a, b, 4e6, 4e6, window_s=0)
    tie = twodev.estimate(a, b, 4e6, 4e6)
    assert line.spread_m > 50
    assert tie.spread_m < 5
    # the remaining offset in the solution takes up even the lagging line …
    assert _fix(twodev.joint_channels(a, b, line, 4e6, 4e6), 4e6, rx) < 1
    # … and with the 60-s tie it is small (the filter keeps it as a slow mean)
    sols = po.positions(twodev.joint_channels(a, b, tie, 4e6, 4e6), 4e6, 5.0)
    assert max(abs(s.dev_m) for s in sols) < 10      # 10× the real warm-up
    assert max(np.linalg.norm(s.ecef - rx) for s in sols) < 1


def test_remaining_offset_of_the_second_hackrf(scene):
    """A delay of the second band that the tie did not see (here: B channels
    tied with the delay, then 25 m more) is estimated in the solution."""
    rx, prns = scene
    a = [_channel(p, rx, 0.3e-6, 0.0, 4e6, l2c=True) for p in prns[:4]]
    b = [_channel(p, rx, 0.3e-6, 0.0, 4e6) for p in prns[4:7]]
    tie = twodev.estimate(a, b, 4e6, 4e6, sync=True)
    late = [_channel(p, rx, 0.3e-6, 0.0, 4e6, delay_m=25.0) for p in prns[4:7]]
    joint = twodev.joint_channels(a, late, tie, 4e6, 4e6)
    sols = po.positions(joint, 4e6, 5.0)
    assert all(s.dev_m == pytest.approx(25.0, abs=1.0) for s in sols)
    assert max(np.linalg.norm(s.ecef - rx) for s in sols) < 1.0


def test_weak_satellite_does_not_move_the_second_hackrf(scene):
    """24 December 2026: G09 on L2C with 22 dB-Hz and 10 m of multipath moved the offset
    of the second HackRF, and the height by 11 m. Weighted, it hardly counts."""
    from gnsslab import estimation as es
    rx, prns = scene
    a = [_channel(p, rx, 0.3e-6, 0.0, 4e6, l2c=True) for p in prns[:4]]
    a[3] = _channel(prns[3], rx, 0.3e-6, 0.0, 4e6, l2c=True, delay_m=20.0)
    b = [_channel(p, rx, 0.3e-6, 0.0, 4e6) for p in prns[2:7]]
    joint = twodev.joint_channels(a, b, twodev.Tie(0.0, 0.0), 4e6, 4e6)
    joint = [po.replace(k, cn0=np.full(len(k.sample), 25.0 if i == 3 else 45.0))
             for i, k in enumerate(joint)]
    estimator = es.Estimator(4e6, es.EstimatorParams(), 5.0)
    sols = po.positions(joint, 4e6, 5.0, estimator=estimator)
    assert max(abs(s.dev_m) for s in sols) < 0.5
    assert max(np.linalg.norm(s.ecef - rx) for s in sols[1:]) < 2.0      # first: snapshot


def test_cn0_of_the_unfinished_block():
    """The newest block has no C/N0 yet: the value before counts, not "unknown"."""
    n = 1000
    cn0 = np.full(n, 28.0)
    cn0[900:] = np.nan
    k = po.Channel(1, {}, np.arange(n) * 4000.0, np.ones(n, bool), 0, 0.0, cn0=cn0,
                   period_s=1e-3)
    assert k.cn0_at(500 * 4000.0) == 28.0 and k.cn0_at(999 * 4000.0) == 28.0
    k.cn0 = np.r_[np.full(10, 28.0), np.full(3000, np.nan)]        # noise only since 3 s
    k.sample = np.arange(3010) * 4000.0
    assert k.cn0_at(3005 * 4000.0) == 20.0
    k.cn0 = np.full(3010, np.nan)
    assert k.cn0_at(3005 * 4000.0) is None


def test_ionosphere_free(scene):
    """An ionosphere the model does not know (2–9 m on L1, (f1/f2)² more on L2C):
    one band alone is metres off, the combination of L1 and L2C is not."""
    from gnsslab import estimation as es
    from gnsslab import ionofree
    rx, prns = scene
    extra = dict(zip(prns[:5], (2.0, 9.0, 4.0, 7.0, 3.0)))      # [m] on L1
    g = (1575.42e6 / 1227.6e6) ** 2
    a = [_channel(p, rx, 0.3e-6, 0.0, 4e6, l2c=True, delay_m=g * extra[p]) for p in prns[:5]]
    b = [_channel(p, rx, 0.3e-6, 0.0, 4e6, delay_m=extra[p]) for p in prns[:5]]
    tie = twodev.estimate(a, b, 4e6, 4e6, sync=True)
    joint = twodev.joint_channels(a, b, tie, 4e6, 4e6)

    def worst(ionofree_on):
        par = es.EstimatorParams(solver="ls", smoothing=False, velocity=False,
                                 ionofree=ionofree_on)
        sols = po.positions(joint, 4e6, 5.0, estimator=es.Estimator(4e6, par, 5.0))
        return max(np.linalg.norm(s.ecef - rx) for s in sols), sols

    single, _ = worst(False)
    free, sols = worst(True)
    assert single > 3.0
    assert free < 0.5
    assert all(po.is_if(p) for p in sols[-1].sats)
    assert ionofree.noise_factor(1227.6e6) == pytest.approx(2.98, abs=0.01)
    assert po.sat_label(po.IF_ID + 7) == "G07 IF"


def test_ionofree_pairs_only_gps():
    from gnsslab import ionofree
    ids = [5, po.L2C_ID + 5, 7, po.GAL_ID + 3, po.L5_ID + 9, 9, po.L2C_ID + 11]
    assert ionofree.pairs(ids) == [(5, po.L2C_ID + 5), (9, po.L5_ID + 9)]


def _pair_guard(a, b):
    """Run the guard over the joint single-epoch solutions of A and B."""
    from gnsslab import guard as gd
    tie = twodev.estimate(a, b, 4e6, 4e6, sync=True)
    joint = twodev.joint_channels(a, b, tie, 4e6, 4e6)
    g = gd.Guard(4e6)
    sols = po.positions(joint, 4e6, 2.0)
    for s in sols:
        g.solution(s.sample / 4e6, s, joint)
    return g, sols


def test_same_satellite_on_two_bands_agrees(scene):
    rx, prns = scene
    a = [_channel(p, rx, 0.3e-6, 0.0, 4e6, l2c=True) for p in prns[:5]]
    b = [_channel(p, rx, 0.3e-6, 0.0, 4e6) for p in prns[:5]]
    g, sols = _pair_guard(a, b)
    c = g.p["band_pair"]
    assert c.active and c.level == 0, c.text
    assert "5 satellite(s) on both bands agree" in c.text


def test_one_band_spoofed_is_found(scene):
    """A spoofer sends GPS L1 for a place 1 km away; L2C stays genuine. The tie
    takes what is common, the joint solution cannot fit both: the same satellite
    differs on the two bands by far more than ionosphere and noise."""
    rx, prns = scene
    f = po.ecef_to_lla(rx)
    fake = rx + po.enu_matrix(f[0], f[1]).T @ np.array([1000.0, 0.0, 0.0])
    a = [_channel(p, rx, 0.3e-6, 0.0, 4e6, l2c=True) for p in prns[:5]]
    b = [_channel(p, fake, 0.3e-6, 0.0, 4e6) for p in prns[:5]]
    g, _ = _pair_guard(a, b)
    c = g.p["band_pair"]
    assert c.level >= 1, c.text
    assert "one band does not fit the other" in c.max_text
    assert c.max_text.startswith("G")


def test_band_pair_rate_levels(monkeypatch):
    """Range rate: a satellite whose two carriers disagree by 25 m/s for three
    epochs in a row raises the alarm; one epoch alone does not."""
    from types import SimpleNamespace
    from gnsslab import guard as gd
    g = gd.Guard(4e6)
    vals = [{5: {"other": po.L2C_ID + 5, "code_m": 3.0, "rate_mps": 0.2}},
            {5: {"other": po.L2C_ID + 5, "code_m": 3.0, "rate_mps": 25.0}}]
    sol = SimpleNamespace(sample=0.0)
    monkeypatch.setattr(g, "band_pair_values", lambda s, c: vals[0])
    g._band_pairs(1.0, sol, [None])
    assert g.p["band_pair"].level == 0
    monkeypatch.setattr(g, "band_pair_values", lambda s, c: vals[1])
    g._band_pairs(2.0, sol, [None])
    assert g.p["band_pair"].level == 0              # one epoch is not enough
    g._band_pairs(3.0, sol, [None])
    g._band_pairs(4.0, sol, [None])
    assert g.p["band_pair"].level == 2
    assert "G05 L1 against G05 L2C" in g.p["band_pair"].text
    assert "range rate +25.0 m/s" in g.p["band_pair"].text


def test_velocity_with_second_hackrf_off(scene):
    """Right after the tie has formed B's carriers can be 100 Hz off as a group:
    with a drift of their own the fixed antenna keeps zero velocity."""
    from gnsslab import estimation as es
    rx, prns = scene
    t = T_START + 30.0
    ephs, meas, rates = {}, {}, {}
    for p in prns:
        eph = nv.example_ephemeris(p, nv.toe_for(T_START), WEEK)
        tsv = po.signal_time(eph, rx, t, atmosphere=False)[0]
        r1 = np.linalg.norm(po.satellite_position(eph, tsv - 0.5) - rx)
        r2 = np.linalg.norm(po.satellite_position(eph, tsv + 0.5) - rx)
        ephs[p], meas[p] = eph, tsv
        rates[p] = -(r2 - r1) / 1575.42e6 * 1575.42e6 / es.LAMBDA \
            + (100.0 if p in prns[4:] else 0.0)
    sol = po.solve(list(meas.items()), ephs, t, po.Corrections(), 5.0)
    sol.ecef = rx.copy()
    one = es.solve_velocity(sol, ephs, meas, rates, max_residual=1e9)
    own = es.solve_velocity(sol, ephs, meas, rates, max_residual=1e9, device=prns[4:])
    assert np.linalg.norm(one[0]) > 3.0
    assert np.linalg.norm(own[0]) < 0.5


@pytest.mark.parametrize("lag_s", [0.0, 0.3, 0.98, 2.4])
def test_live_epochs_when_the_second_stream_arrives_late(lag_s):
    """Live, the position takes the newest signal of both HackRFs: every second one
    epoch, none twice and none left out – also when the second stream arrives late,
    unevenly or stops (live 22 Dec 2026: 90 of 554 epochs were solved twice)."""
    from types import SimpleNamespace
    from gnsslab import live
    fs, block = 4e6, 200_000                    # 50 ms
    tie = twodev.Tie(0.013, -2.5e-7, epochs=10, spread_m=1.0)
    chan = lambda prn, end: po.Channel(prn, {}, np.array([0.0, float(end)]), None, 0, 0.0)
    epochs = []

    class A(live.LiveReceiver):
        def __init__(self):                     # only what _position needs
            self.fs, self.next_pos, self.iono = fs, 0, None
            self.bdgim = self.nequick = self.b1i_iono = None
            self.ring = SimpleNamespace(end=0)
            self.par = live.LiveParams(fs=fs)
            self.source = SimpleNamespace(time_reliable=False)
            self.tie = SimpleNamespace(tie=tie, ready=True, usable=True, points=[1],
                                       expected=tie.delta, update=lambda *a, **k: None)
            self.channels = {}
            self.partner = SimpleNamespace(
                ring=SimpleNamespace(end=0), fs=fs, channels={}, source=self.source,
                expect=lambda sample: None, relative_doppler=dict,
                ionosphere=lambda: dict.fromkeys(
                    ("iono_params", "bdgim", "nequick", "b1i_iono")),
                _collect_channels=lambda: ([chan(2, self.partner.ring.end)], []))

        def _share_time(self):
            pass

        def _collect_channels(self):
            return [chan(1, self.ring.end)], []

        def _solve(self, chans, without):
            epochs.append((min(k.sample[-1] for k in chans) / fs, len(chans)))

    rx = A()
    rng = np.random.default_rng(1)
    for i in range(1, 60 * 20):
        rx.ring.end = i * block
        t = i * 0.05
        if t < 40:                              # then the second HackRF stops
            late = lag_s + rng.uniform(0, 0.2)
            rx.partner.ring.end = max(rx.partner.ring.end, int((t - late) / 0.05) * block)
        rx._position()
    t = np.array([e[0] for e in epochs])
    step = np.diff(t[t > 1.0])
    both = [e for e in epochs if 4 < e[0] < 36]
    assert len(both) in (31, 32, 33) and all(n == 2 for _, n in both)
    assert (step > 0.5).all()
    before = np.diff(t[(t > 1.0) & (t < 36)])
    assert before.max() < 1.2 and before.min() > 0.8
    assert step.max() < 4.5                     # the stop: at most the waiting time more
    assert epochs[-1][1] == 1 and epochs[-1][0] > 58


@pytest.mark.parametrize("move_m", [0.0, 2.0])
def test_carrier_stays_with_the_code_when_the_tie_is_refitted(move_m):
    """Live the line of the tie is fitted anew every second: slope and start offset
    change, the offset of the moment hardly. Code and carrier of the second HackRF
    must move by the same amount, or the carrier smoothing runs away (live 22 Dec
    2026: the height was 55 m off for a while)."""
    fs, t, slope = 4e6, 600.0, 0.02 / C
    tb = np.arange(t - 1, t + 1, 0.001)
    k = po.Channel(5, {}, tb * fs, np.ones(len(tb), bool), 0, 0.0,
                   f_carrier=np.zeros(len(tb)), carrier_phase=np.zeros(len(tb)))
    old = twodev.to_frame(k, twodev.Tie(0.01, -2.5e-7), fs, fs)
    new = twodev.to_frame(k, twodev.Tie(0.01 - slope * t + move_m / C, -2.5e-7 + slope), fs, fs)
    code = -(new.t_sv(t * fs) - old.t_sv(t * fs)) * C              # pseudorange
    carrier = -(new.phase(t * fs) - old.phase(t * fs)) * k.wavelength
    assert code == pytest.approx(-move_m, abs=0.01)
    assert carrier == pytest.approx(code, abs=0.01)


def _live_tie(monkeypatch, delta):
    """LiveTie fed with the values delta(t) [s] instead of satellites."""
    from gnsslab import twodev as td
    monkeypatch.setattr(td, "tie_epoch", lambda ca, cb, s, *a, **k:
                        None if delta(s) is None else (delta(s), 1.0))
    tie = td.LiveTie()

    def epoch(t):
        note = tie.update([], [], float(t), 1.0, 1.0)
        return note, tie.usable
    return tie, epoch


@pytest.mark.parametrize("jump, before", [(1.5e-6, 13), (-0.1, 13), (-0.1, 60), (6.5, 7)])
def test_live_tie_back_soon_after_a_jump(monkeypatch, jump, before):
    """Values after a gap were fitted together with the old ones: a line that fits
    neither, and no tie until the old ones were 60 s old (replay 22 Dec 2026)."""
    rng = np.random.default_rng(2)
    rate = -0.235e-6
    noise = rng.normal(0, 5.0 / C, 200)
    tie, epoch = _live_tie(monkeypatch, lambda t: 1e-5 + rate * t + noise[int(t)]
                           + (jump if t >= before else 0.0))
    for t in range(before):
        note, usable = epoch(t)
    assert usable and tie.restarts == 0
    tie.suspend()                                               # the receiver noticed a gap
    assert not tie.usable
    used = [epoch(t)[1] for t in range(before, before + 20)]
    assert used.index(True) == 4 and all(used[4:]) and tie.restarts == 1
    t = before + 19
    assert abs(tie.tie.delta(t) - (1e-5 + rate * t + jump)) * C < 15.0


def test_live_tie_keeps_the_slope_over_a_gap(monkeypatch):
    """After a gap the slope of a few noisy values would run away within seconds
    (replay 23 Dec 2026: tied afresh again 9 s later); the old one is kept."""
    rate, rng = -0.235e-6, np.random.default_rng(4)
    noise = rng.normal(0, 6.0 / C, 200)
    tie, epoch = _live_tie(monkeypatch, lambda t: 1e-5 + rate * t + noise[int(t)]
                           + (300.0 / C if t >= 90 else 0.0))
    for t in range(40):
        epoch(t)
    tie.suspend()
    for t in range(90, 100):
        epoch(t)
        if tie.usable:
            ahead = tie.tie.delta(t + 10) - (1e-5 + rate * (t + 10) + 300.0 / C)
            assert abs(ahead) * C < 15.0, (t, ahead * C)
    assert tie.usable and tie.restarts == 1


def test_crystal_difference_from_common_satellites():
    """The Dopplers of a satellite on L2C (A) and L1 (B) differ by the crystals only;
    satellites of one device and channels still pulling in do not count."""
    from types import SimpleNamespace
    from gnsslab import live
    from gnsslab.constants import F_L1

    def channel(system, prn, f, n=5000):
        return SimpleNamespace(system=system, periods_per_s=1000, tracker=SimpleNamespace(
            prn=prn, k=n, k0=0, data={"f_carrier": np.full(n, f)}))
    f2 = live.CARRIER["l2c"]
    dop = {5: 2.1e-6, 7: -1.3e-6}
    rx = live.LiveReceiver.__new__(live.LiveReceiver)
    rx.channels = {k: channel("l2c", p, (d - 0.336e-6) * f2) for k, (p, d) in enumerate(dop.items())}
    rx.channels[9] = channel("l2c", 9, 500.0)
    rx.partner = live.LiveReceiver.__new__(live.LiveReceiver)
    rx.partner.channels = {k: channel("gps", p, (d - 0.100e-6) * F_L1)
                           for k, (p, d) in enumerate(dop.items())}
    rx.partner.channels[8] = channel("galileo", 9, -900.0)
    assert rx._crystal_difference() == pytest.approx(-0.236e-6, abs=1e-12)
    for c in rx.partner.channels.values():
        c.tracker.k = 2000
    assert rx._crystal_difference() is None


def test_live_tie_single_values_off_and_a_gap_without_a_jump(monkeypatch):
    bad = {20: 200.0, 30: -400.0, 31: 300.0}                    # [m]
    tie, epoch = _live_tie(monkeypatch, lambda t: None if t == 40 else
                           1e-5 + bad.get(int(t), 0.0) / C)
    used = {}
    for t in range(50):
        if t == 40:
            tie.suspend()
        used[t] = epoch(t)[1]
    assert tie.restarts == 0 and abs(tie.tie.delta0_s - 1e-5) * C < 0.1
    # one value off the line is ignored, two in a row or a gap are waited out
    assert [t for t in used if t > 5 and not used[t]] == [31, 40]


def _other_channel(kind, prn, rx, fs=4e6, duration=60.0, delay_m=0.0):
    """Galileo or BeiDou channel with carrier; its pseudorange follows the orbit of the message."""
    from gnsslab import bcnav1, bcnav2, fnav, inav
    toe = nv.toe_for(T_START)
    mod, base, period = {"e1": (inav, po.GAL_ID, 0.004), "e5a": (fnav, po.E5A_ID, 0.001),
                         "b1c": (bcnav1, po.BDS_ID, 0.01), "b2a": (bcnav2, po.B2A_ID, 0.001)}[kind]
    eph = dict(mod.example_ephemeris(prn, toe, WEEK),
               system={"e1": "galileo", "b1c": "beidou"}.get(kind, kind))
    k = _channel(1, rx, 0.0, 0.0, fs)                          # only the time grid
    t = T_START + np.arange(0.0, duration, 0.5)
    tsv = np.array([po.signal_time(eph, rx, x, atmosphere=False)[0] for x in t])
    m = np.arange(np.ceil(tsv[0] / period), np.floor(tsv[-1] / period)) * period
    tau = np.interp(m, tsv, t) - T_START + delay_m / C
    i = base + prn
    f = -np.gradient((np.interp(m, tsv, t) - m)) / period * po.carrier_hz(i)
    return po.replace(k, prn=i, eph=eph, sample=tau * fs, valid=np.ones(len(m), bool),
                      k_mark=0, tow_mark=float(m[0]), period_s=period, f_carrier=f,
                      carrier_phase=np.cumsum(f) * period)


def test_pairs_of_all_systems():
    from gnsslab import guard as gd
    ids = [5, po.L5_ID + 5, 7, po.GAL_ID + 3, po.E5B_ID + 3, po.GAL_ID + 4, po.BDS_ID + 30,
           po.B1I_ID + 30, po.B2A_ID + 30, po.B1I_ID + 8, po.B3I_ID + 8, po.E5A_ID + 9,
           po.GLO_ID + 11, po.G2_ID + 11, po.G2_ID + 4]
    assert gd.same_satellite(ids) == [
        (5, po.L5_ID + 5), (po.GAL_ID + 3, po.E5B_ID + 3),
        (po.B1I_ID + 8, po.B3I_ID + 8), (po.BDS_ID + 30, po.B2A_ID + 30),
        (po.GLO_ID + 11, po.G2_ID + 11)]
    assert gd._upper_label(po.GLO_ID + 11) == "R+03 G1"
    assert [gd._upper_label(i) for i in (5, po.GAL_ID + 3, po.B1I_ID + 8, po.BDS_ID + 30)] == \
        ["G05 L1", "E03 E1", "C08 B1I", "C30 B1C"]


@pytest.mark.parametrize("upper,lower,text", [("e1", "e5a", "E%02d E1 against E%02d E5a"),
                                              ("b1c", "b2a", "C%02d B1C against C%02d B2a")])
def test_galileo_and_beidou_on_two_bands(scene, upper, lower, text):
    """The range rates agree although the tracking values are 4 and 10 ms apart on one band and
    1 ms on the other; a range that is off is named with both bands."""
    from types import SimpleNamespace
    from gnsslab import guard as gd
    rx, _ = scene
    prns = (21, 24, 27, 30)
    ch = [_other_channel(k, p, rx) for p in prns for k in (upper, lower)]
    ids = [k.prn for k in ch]
    res = {i: 0.0 for i in ids}
    g = gd.Guard(4e6)
    sol = SimpleNamespace(sample=59.7 * 4e6, residuals=res)
    v = g.band_pair_values(sol, ch)
    assert set(v) == set(ids[::2])
    assert all(abs(x["rate_mps"]) < 0.2 for x in v.values()), v
    g._band_pairs(1.0, sol, ch)
    assert g.p["band_pair"].level == 0 and "4 satellite(s) on both bands agree" in g.p["band_pair"].text
    res[ids[2]] = 120.0
    for t in (2.0, 3.0, 4.0):
        g._band_pairs(t, sol, ch)
    assert g.p["band_pair"].level == 2
    assert text % (24, 24) in g.p["band_pair"].text
