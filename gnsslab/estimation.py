"""Stage 6C – velocity, carrier smoothing and Kalman filter.

Stage 4 solves every epoch on its own from code pseudoranges. The tracking
measures much more: the carrier frequency (Doppler) and the accumulated
carrier phase. This module uses them in three ways:

* **Doppler velocity.** The measured carrier frequency f gives the
  pseudorange rate −λ·f = u·(v_sat − v) + d. Here u is the unit vector to
  the satellite, v_sat its velocity from the ephemeris, v the receiver
  velocity and d the receiver clock drift × c. With ≥ 4 satellites, v and d
  follow by least squares, exactly like position and clock error. The
  frequency is taken from the carrier phase difference over 0.1 s
  (integrated Doppler), which is far less noisy than the NCO frequency.

* **Carrier smoothing (Hatch filter).** The carrier phase changes exactly
  like the range, with millimetre noise, but has an unknown constant offset.
  The code is noisy (metres) but absolute. The Hatch filter combines both:

      P̄_k = P_k / n + (n − 1)/n · (P̄_{k−1} − λ·(Φ_k − Φ_{k−1}))

  with n growing up to the window length (100 s). A jump between code and
  carrier larger than 20 m (cycle slip, lost channel) restarts the filter.

* **Extended Kalman filter.** State [x, y, z, vx, vy, vz, b, d]: position,
  velocity, clock error and clock drift (all in metres or m/s). Between
  epochs the state is predicted with a constant-velocity model, then
  updated with all pseudoranges and pseudorange rates. The filter averages
  over time, bridges epochs with fewer than four satellites and rejects
  single outliers via the innovation test.

The receiver clock drift from the Doppler is the same quantity as the slope
of the clock error from the pseudoranges (stage 4) – two independent paths.

The guard (stage 6A) keeps receiving the single-epoch solution of the raw
code ("snapshot"): a filter would smooth away exactly the jumps the guard
looks for.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import navigation as nav
from . import position as po
from .constants import C, F_L1

LAMBDA = C / F_L1                     # L1 wavelength ≈ 0.19 m


def _lam(eph_or_sat) -> float:
    """Wavelength of the signal: B1I 0.192 m, all others L1 (0.190 m)."""
    if isinstance(eph_or_sat, dict):
        if eph_or_sat.get("system") == "glonass":              # FDMA: per channel
            from .glonass import carrier
            return C / carrier(eph_or_sat["prn"])
        if eph_or_sat.get("system") == "g2":
            from .g2 import carrier
            return C / carrier(eph_or_sat["prn"])
        if eph_or_sat.get("system") == "l2c":
            from .l2c import F_L2
            return C / F_L2
        if eph_or_sat.get("system") in ("e5b", "b2b"):
            from .e5b import F_E5B
            return C / F_E5B
        if eph_or_sat.get("system") in ("l5", "e5a", "b2a"):
            from .l5 import F_L5
            return C / F_L5
        if eph_or_sat.get("system") == "b3i":
            from .b3i import F_B3I
            return C / F_B3I
        return C / 1561.098e6 if eph_or_sat.get("system") == "b1i" else LAMBDA
    return C / po.carrier_hz(eph_or_sat)

# white acceleration noise [m²/s³] of the motion model
DYNAMICS = {"static": 1e-3, "walk": 0.5, "car": 10.0}


@dataclass
class EstimatorParams:
    solver: str = "ekf"               # "ls" (single epoch) or "ekf" (Kalman filter)
    smoothing: bool = True            # carrier-smoothed pseudoranges
    velocity: bool = True             # Doppler velocity and clock drift
    hatch_s: float = 100.0            # smoothing window [s]
    slip_m: float = 20.0              # code−carrier jump that restarts the smoothing [m]
    doppler_half_s: float = 0.05      # Doppler from the phase difference over ±… s
    dynamics: str = "static"          # static / walk / car
    q_accel: Optional[float] = None   # overrides the value from `dynamics`
    q_bias: float = 1.0               # clock error noise [m²/s]
    q_drift: float = 0.1              # clock drift random walk [m²/s³]
    ionofree: bool = False            # stage 16: GPS on two bands → ionosphere-free rows
    sigma_code: float = 5.0           # raw pseudorange at cn0_ref [m]
    sigma_smoothed: float = 1.5       # smoothed pseudorange at cn0_ref [m]
    sigma_rate: float = 0.3           # pseudorange rate at cn0_ref [m/s]
    cn0_ref: float = 45.0             # the σ above apply here; weaker signals scale up
    # stage 8: 1σ error of the ionosphere model in the zenith on L1 [m], added to the
    # pseudorange noise with the slant factor (0 = not modelled). Set from the Kp
    # index (spaceweather.iono_sigma_m): in a storm low satellites count less.
    iono_sigma_zenith: float = 0.0
    gate: float = 5.0                 # innovation test [σ]
    min_sats: int = 4                 # the innovation test never leaves fewer satellites
    bridge_sats: int = 3              # a running filter continues with this many
    bridge_s: float = 60.0            # … but at most this long after the last full epoch
    # … and only once it has run this long on full epochs: a filter started from a
    # single 4-satellite fix knows its velocity too poorly to carry on with 3
    # (live test 10 December 2026: 441 m off after 60 s of bridging)
    bridge_after_s: float = 20.0
    max_rate_residual: float = 5.0    # velocity LS outlier limit [m/s]
    reinit_m: float = 150.0           # filter ↔ snapshot distance that counts as divergence
    carrier_offset_hz: float = 0.0    # F_L1 − centre frequency of the recording
    # The HackRF synthesiser does not hit the tuned frequency exactly: its local
    # oscillator is off by some Hz (about 11 Hz measured). The carrier phase sees
    # this, the code (sample clock) does not – code and carrier drift apart for all
    # satellites alike. The estimator measures it as the median code-minus-carrier
    # rate and corrects smoothing and Doppler with it.
    lo_estimate: bool = True
    lo_tau: float = 30.0              # averaging time of the estimate [epochs]

    @property
    def accel(self) -> float:
        if self.q_accel is not None:
            return self.q_accel
        if self.dynamics not in DYNAMICS:
            raise ValueError(f"unknown dynamics '{self.dynamics}' (static, walk, car)")
        return DYNAMICS[self.dynamics]


def noise_factor(cn0: Optional[float], ref: float = 45.0) -> float:
    """Scale factor of the measurement noise for a signal of cn0 dB-Hz.

    The tracking noise of code and carrier grows roughly with 1/√(C/N0), i.e.
    by a factor 10^(ΔC/N0 / 20): 30 dB-Hz is 5.6× noisier than 45 dB-Hz.
    Weak signals at a window also suffer more from multipath, which this
    rule covers only roughly.
    """
    if cn0 is None:
        return 1.0
    return 10 ** ((ref - min(max(cn0, 25.0), 50.0)) / 20)


# ---------------------------------------------------------------------------
# Satellite velocity
# ---------------------------------------------------------------------------
def satellite_velocity(eph: dict, t_tx: float, travel: float, sagnac: bool = True) -> np.ndarray:
    """Satellite velocity in the ECEF frame [m/s] (central difference over 1 s)."""
    v = po.satellite_position(eph, t_tx + 0.5) - po.satellite_position(eph, t_tx - 0.5)
    return po.sagnac(v, travel) if sagnac else v


def clock_drift(eph: dict, t: float) -> float:
    """Rate of the satellite clock correction [s/s] (a_f1 + 2·a_f2·(t − t_oc))."""
    if eph.get("system") == "sbas":
        return min(eph["navs"], key=lambda n: abs(t - n["t0"]))["af1"]
    if eph.get("system") in ("glonass", "g2"):                # −τn + γn·(t − tb)
        return eph["gamma"]
    return eph["af1"] + 2 * eph["af2"] * nav._time_diff(t, eph["toc"])


def _rate_row(eph: dict, g: po.SatModel, f_hz: float, corr: po.Corrections):
    """Observation z = −λ·f + c·ḋt_SV − u·v_sat for the model z = −u·v + d."""
    vsat = satellite_velocity(eph, g.t_tx, g.travel, corr.sagnac)
    z = -_lam(eph) * f_hz + (C * clock_drift(eph, g.t_tx) if corr.clock else 0.0)
    return z - float(g.u @ vsat), g.u, vsat


def solve_velocity(sol: po.Solution, ephs: Dict[int, dict], meas: Dict[int, float],
                   rates: Dict[int, float], corr: Optional[po.Corrections] = None,
                   max_residual: float = 5.0, device: Sequence[int] = ()
                   ) -> Optional[Tuple[np.ndarray, float, Dict[int, float]]]:
    """Receiver velocity and clock drift from Dopplers at a known position.

    meas: {PRN: satellite time} of the epoch, rates: {PRN: carrier frequency
    [Hz]}. Returns (velocity ECEF [m/s], drift × c [m/s], residuals [m/s]).

    device (stage 16): satellites of the second HackRF. Their carriers are in the
    frame of the first only as well as the tie knows the crystal difference –
    right after the tie has formed (five epochs) that can be 20 m/s off, which a
    single drift would put into the velocity (live 21 Dec 2026: 7.9 m/s of a
    fixed antenna, and a Doppler finding against the one satellite in another
    direction). They get a drift of their own with ≥ 2 of them and ≥ 2 others,
    else they are left out.
    """
    corr = corr or po.Corrections()
    iono = corr.iono_params or nav.EXAMPLE_IONO_UTC
    lla = po.ecef_to_lla(sol.ecef)
    rows = {}
    for prn in sol.sats:
        if prn not in rates or prn not in meas:
            continue
        g = po.sat_model(ephs[prn], meas[prn], sol.ecef, corr, iono, lla, sat_number=prn)
        z, u, _ = _rate_row(ephs[prn], g, rates[prn], corr)
        rows[prn] = (z, u)
    dev = set(device)
    while len(rows) >= 4:
        prns = list(rows)
        n_dev = sum(p in dev for p in prns)
        if 0 < n_dev and (n_dev < 2 or len(prns) - n_dev < 2 or len(prns) < 6):
            for p in [p for p in prns if p in dev]:      # too few for their own drift
                del rows[p]
            dev = set()
            continue
        extra = n_dev > 0
        h = np.array([[*(-rows[p][1]), 1.0] + ([1.0 if p in dev else 0.0] if extra else [])
                      for p in prns])
        z = np.array([rows[p][0] for p in prns])
        x, *_ = np.linalg.lstsq(h, z, rcond=None)
        res = z - h @ x
        worst = int(np.argmax(np.abs(res)))
        if abs(res[worst]) > max_residual and len(rows) > (5 if extra else 4):
            del rows[prns[worst]]
            continue
        return x[:3], float(x[3]), {p: float(r) for p, r in zip(prns, res)}
    return None


# ---------------------------------------------------------------------------
# Hatch filter
# ---------------------------------------------------------------------------
@dataclass
class _Hatch:
    p: float          # smoothed pseudorange [m]
    phase: float      # carrier phase at the last epoch [cycles]
    s: float          # sample of the last epoch
    n: int            # number of epochs in the average


class HatchSmoother:
    """Carrier smoothing of the pseudoranges, one state per satellite."""

    def __init__(self, fs: float, window: int, slip_m: float = 20.0,
                 carrier_offset_hz: float = 0.0):
        self.fs, self.window, self.slip_m = fs, max(1, window), slip_m
        self.offset = carrier_offset_hz
        self.state: Dict[int, _Hatch] = {}
        self.resets = 0

    def update(self, prn: int, s: float, p: float, phase: Optional[float],
               max_gap: float) -> Tuple[float, int]:
        """Smoothed pseudorange and number of epochs it contains (1 = raw code)."""
        st = self.state.get(prn)
        if phase is None:
            self.state.pop(prn, None)
            return p, 1
        if st is not None and 0 < s - st.s <= max_gap:
            dphi = phase - st.phase - self.offset * (s - st.s) / self.fs
            pred = st.p - _lam(prn) * dphi
            if abs(p - pred) <= self.slip_m:
                n = min(st.n + 1, self.window)
                ps = p / n + (n - 1) / n * pred
                self.state[prn] = _Hatch(ps, phase, s, n)
                return ps, n
            self.resets += 1
        self.state[prn] = _Hatch(p, phase, s, 1)
        return p, 1


# ---------------------------------------------------------------------------
# Kalman filter
# ---------------------------------------------------------------------------
class Ekf:
    """Extended Kalman filter, state [x, y, z, vx, vy, vz, b, d]."""

    def __init__(self, par: EstimatorParams):
        self.par = par
        self.x = np.zeros(8)
        self.p = np.eye(8)
        self.s: Optional[float] = None           # sample of the last epoch
        self.rates_off = 0                       # epochs in a row whose Dopplers contradict it

    def init(self, sol: po.Solution, velocity: Optional[np.ndarray], drift: Optional[float]):
        self.x[:3] = sol.ecef
        self.x[3:6] = velocity if velocity is not None else 0.0
        self.x[6] = sol.clock_m
        self.x[7] = drift if drift is not None else 0.0
        sp = max(10.0, 5.0 * sol.dop.get("pdop", 3.0))
        sv = 1.0 if velocity is not None else 30.0
        sd = 1.0 if drift is not None else 1e4
        self.p = np.diag([sp ** 2] * 3 + [sv ** 2] * 3 + [sp ** 2, sd ** 2])
        self.s = sol.sample
        self.rates_off = 0

    def predict(self, dt: float) -> None:
        f = np.eye(8)
        f[0:3, 3:6] = np.eye(3) * dt
        f[6, 7] = dt
        qa, qb, qd = self.par.accel, self.par.q_bias, self.par.q_drift
        q = np.zeros((8, 8))
        for i in range(3):
            q[i, i] = qa * dt ** 3 / 3
            q[i, i + 3] = q[i + 3, i] = qa * dt ** 2 / 2
            q[i + 3, i + 3] = qa * dt
        q[6, 6] = qb * dt + qd * dt ** 3 / 3
        q[6, 7] = q[7, 6] = qd * dt ** 2 / 2
        q[7, 7] = qd * dt
        self.x = f @ self.x
        self.p = f @ self.p @ f.T + q

    def update(self, meas: Dict[int, Tuple[float, bool, Optional[float]]],
               rates: Dict[int, float], ephs: Dict[int, dict], t_rx: float,
               corr: po.Corrections, mask_deg: float, sample: float) -> Optional[po.Solution]:
        """One measurement update. meas: {PRN: (satellite time, smoothed, C/N0)}.

        The measurement noise grows for weak signals (noise_factor). The
        innovation test removes the worst satellite as long as more than
        min_sats remain – with only four satellites an outlier cannot be told
        apart from the others. Returns None if most of five or more
        satellites fail the test (filter diverged); the caller then restarts.
        """
        par = self.par
        iono = corr.iono_params or nav.EXAMPLE_IONO_UTC
        x = self.x
        lla = po.ecef_to_lla(x[:3])
        rows, z, pred, r, kind = [], [], [], [], []
        az_el, rejected = {}, {}
        po.has_datum(corr, [(p, m[0]) for p, m in meas.items()], ephs)
        for prn, (tsv, smoothed, cn0) in meas.items():
            g = po.sat_model(ephs[prn], tsv, x[:3], corr, iono, lla, sat_number=prn)
            az_el[prn] = (g.az, g.el)
            if g.el < mask_deg:
                rejected[prn] = f"elevation {g.el:.1f}° below mask"
                continue
            f = noise_factor(cn0, par.cn0_ref)
            h = np.zeros(8)
            h[:3] = -g.u
            h[6] = 1.0
            rows.append(h)
            z.append(C * (t_rx - tsv))
            pred.append(g.model + x[6])
            var = (f * (par.sigma_smoothed if smoothed else par.sigma_code)
                   * ephs[prn].get("if_noise", 1.0)) ** 2       # stage 16: IF rows noisier
            if par.iono_sigma_zenith > 0:
                from .spaceweather import slant_factor
                var += (par.iono_sigma_zenith * slant_factor(g.el)
                        * (1575.42e6 / po.carrier_hz(prn)) ** 2) ** 2
            r.append(var)
            kind.append(("code", prn))
            if prn in rates:
                zr, u, vsat = _rate_row(ephs[prn], g, rates[prn], corr)
                h = np.zeros(8)
                h[3:6] = -u
                h[7] = 1.0
                rows.append(h)
                z.append(zr)
                pred.append(float(-u @ x[3:6] + x[7]))
                r.append((f * par.sigma_rate) ** 2)
                kind.append(("rate", prn))
        if not rows:
            return None
        hm = np.array(rows)
        nu = np.array(z) - np.array(pred)
        rm = np.array(r)
        s_diag = np.einsum("ij,jk,ik->i", hm, self.p, hm) + rm
        norm = np.abs(nu) / np.sqrt(s_diag)              # innovation in σ
        rate = [i for i, k in enumerate(kind) if k[0] == "rate"]
        off = len(rate) >= 3 and sum(norm[i] > par.gate for i in rate) > len(rate) / 2
        self.rates_off = self.rates_off + 1 if off else 0
        if self.rates_off >= 2:
            # most satellites contradict the velocity twice in a row: it is wrong, not
            # they – the gate would keep them out while the position runs away
            self.rates_off = 0
            self.p[3:6, :] = self.p[:, 3:6] = 0.0
            self.p[7, :] = self.p[:, 7] = 0.0
            self.p[range(3, 6), range(3, 6)] = 30.0 ** 2
            self.p[7, 7] = 1e4 ** 2
            s_diag = np.einsum("ij,jk,ik->i", hm, self.p, hm) + rm
            norm = np.abs(nu) / np.sqrt(s_diag)
        code = [i for i, k in enumerate(kind) if k[0] == "code"]
        if len(code) > par.min_sats and sum(norm[i] > par.gate for i in code) > len(code) / 2:
            return None
        # remove the worst satellite while enough remain
        active = list(code)
        while len(active) > par.min_sats:
            worst = max(active, key=lambda i: norm[i])
            if norm[worst] <= par.gate:
                break
            rejected[kind[worst][1]] = f"innovation {nu[worst]:+.0f} m ({norm[worst]:.0f} σ)"
            active.remove(worst)
        # a satellite whose code is rejected contributes nothing; rates are tested alone
        keep = np.array([k[1] not in rejected and (k[0] == "code" or norm[i] <= par.gate)
                         for i, k in enumerate(kind)])
        if not keep.any():
            return None
        hm, nu, rm = hm[keep], nu[keep], rm[keep]
        kind = [k for k, o in zip(kind, keep) if o]
        s_mat = hm @ self.p @ hm.T + np.diag(rm)
        k_gain = self.p @ hm.T @ np.linalg.inv(s_mat)
        dx = k_gain @ nu
        self.x = x + dx
        i_kh = np.eye(8) - k_gain @ hm
        self.p = i_kh @ self.p @ i_kh.T + k_gain @ np.diag(rm) @ k_gain.T
        self.s = sample
        post = nu - hm @ dx
        residuals = {k[1]: float(v) for k, v in zip(kind, post) if k[0] == "code"}
        code_rows = np.array([[*h[:3], 1.0] for h, k in zip(hm, kind) if k[0] == "code"])
        sats = sorted(residuals)
        dop = po._dop(code_rows, self.x[:3]) if len(sats) >= 4 else \
            {k: float("inf") for k in ("gdop", "pdop", "hdop", "vdop", "tdop")}
        return po.Solution(t_rx=t_rx, sample=sample, ecef=self.x[:3].copy(),
                           clock_m=float(self.x[6]), sats=sats, residuals=residuals,
                           az_el={p: az_el[p] for p in az_el}, dop=dop, rejected=rejected,
                           velocity=self.x[3:6].copy(), drift_mps=float(self.x[7]), kind="ekf")

    @property
    def sigma_position(self) -> float:
        """1σ position uncertainty [m] (root of the trace)."""
        return float(np.sqrt(np.trace(self.p[:3, :3])))


# ---------------------------------------------------------------------------
# Estimator: one call per epoch
# ---------------------------------------------------------------------------
class Estimator:
    """Position, velocity and clock per epoch – single epoch or Kalman filter.

    epoch() returns (solution, snapshot): the solution according to the
    parameters and the plain single-epoch solution of the raw code (for the
    guard and for comparison).
    """

    def __init__(self, fs: float, par: Optional[EstimatorParams] = None,
                 interval: float = 1.0):
        self.fs = fs
        self.par = par or EstimatorParams()
        self.interval = interval
        self.hatch = HatchSmoother(fs, int(round(self.par.hatch_s / interval)),
                                   self.par.slip_m, self.par.carrier_offset_hz)
        self.ekf = Ekf(self.par)
        self.initialized = False
        self.diverged = 0
        self.restarts = 0
        self.last_full: Optional[float] = None    # sample of the last epoch with ≥ 4 satellites
        self.full_since: Optional[float] = None   # sample of the first full epoch of the filter
        self.lo_hz: Optional[float] = None         # estimated local-oscillator error [Hz]
        self._lo_n = 0
        # stage 16: the same for further HackRFs (device → [Hz, count]); its own
        # synthesizer and, without a common clock, its own crystal
        self.lo_dev: Dict[int, List[float]] = {}
        self._prev: Dict[int, Tuple[float, float, float]] = {}   # prn: (sample, p, phase)
        self.isb: Optional[float] = None          # GPS–Galileo bias [m], averaged over snapshots
        self._isb_n = 0
        self.isb_bds: Optional[float] = None      # GPS–BeiDou bias [m], likewise
        self._isb_bds_n = 0
        self.isb_b1i: Optional[float] = None      # GPS–BeiDou B1I bias [m], likewise
        self._isb_b1i_n = 0
        self.isb_b2b: Optional[float] = None      # Galileo E5b–BeiDou B2b bias [m], likewise
        self._isb_b2b_n = 0
        self.isb_b3i: Optional[float] = None      # stage 19: GPS–BeiDou B3I bias [m], likewise
        self._isb_b3i_n = 0
        self.isb_g2: Optional[float] = None       # stage 21: bias of GLONASS G2 [m], likewise
        self._isb_g2_n = 0
        # stage 16: what the tie of a second HackRF leaves [m], mean over dev_n epochs
        self.dev: Optional[float] = None
        self._dev_n = 0
        self.dev_n = 30
        self.dev_jump_m = 100.0
        self.isb_if: Optional[float] = None       # bias of the ionosphere-free rows [m]
        self._isb_if_n = 0
        self.if_pairs = 0                         # satellites combined in the last epoch

    def reset(self) -> None:
        self.initialized = False
        self.diverged = 0

    def restart(self) -> None:
        """After a jump in the sample stream: filter, carrier smoothing and the
        code-minus-carrier history all belong to the time before – start afresh
        (the oscillator estimate itself stays valid)."""
        self.reset()
        self.hatch.state.clear()
        self._prev = {}

    def _update_lo(self, channels: Sequence[po.Channel], s: float, t_rx: float,
                   max_gap: float) -> None:
        """Common code-minus-carrier rate of all satellites -> oscillator error
        (one value per HackRF, stage 16)."""
        rates: Dict[int, list] = {}
        now = {}
        for k in channels:
            t, ph = k.t_sv(s), k.phase(s)
            if t is None or ph is None:
                continue
            p = C * (t_rx - t)
            now[k.prn] = (s, p, ph)
            old = self._prev.get(k.prn)
            if old is None or not 0 < s - old[0] <= max_gap:
                continue
            dt = (s - old[0]) / self.fs
            # code change minus carrier change, in cycles per second
            rates.setdefault(getattr(k, "device", 0), []).append(
                ((p - old[1]) / k.wavelength + (ph - old[2])) / dt - self.par.carrier_offset_hz)
        self._prev = now
        for dev, rr in rates.items():
            if len(rr) < (3 if dev == 0 else 2):
                continue
            r = float(np.median(rr))
            if dev == 0:
                if self.lo_hz is not None and abs(r - self.lo_hz) > 200.0:
                    continue                            # cycle slip or code jump
                self._lo_n = min(self._lo_n + 1, int(self.par.lo_tau))
                self.lo_hz = r if self.lo_hz is None else \
                    self.lo_hz + (r - self.lo_hz) / self._lo_n
                continue
            v = self.lo_dev.get(dev)
            if v is not None and abs(r - v[0]) > 200.0:
                continue
            n = min((v[1] if v else 0) + 1, int(self.par.lo_tau))
            self.lo_dev[dev] = [r if v is None else v[0] + (r - v[0]) / n, n]

    def _ionofree(self, snapshot, raw, smooth, rates, ephs, device, t_rx, corr, mask_deg, s):
        """Stage 16: every GPS satellite seen on L1 and on L2C/L5 becomes one
        ionosphere-free row (ionofree.combine); the snapshot is solved again
        with them. The measurements of the second HackRF carry the remaining
        offset of the tie already (self.dev)."""
        from . import ionofree
        shift = self.dev / C if self.dev is not None else 0.0
        raw_c = {p: (t + (shift if p in device else 0.0),) for p, t in raw.items()}
        comb, ephs_if, done = ionofree.combine(raw_c, ephs)
        self.if_pairs = len(done)
        if not done:
            return snapshot, raw, smooth, rates, ephs
        raw = {p: v[0] for p, v in comb.items()}
        smooth, _, _ = ionofree.combine(smooth, ephs)
        rates = dict(rates)
        for p1, p2, i in done:
            if p1 in rates:
                rates[i] = rates.pop(p1)            # the L1 Doppler (no ionosphere in it)
            rates.pop(p2, None)
        left = [p for p in device if p in raw]
        snapshot = po.solve(list(raw.items()), ephs_if, t_rx, corr, mask_deg, sample=s,
                            device=left) if len(raw) >= 4 else None
        return snapshot, raw, smooth, rates, ephs_if

    def lo_of(self, device: int) -> Optional[float]:
        """Oscillator error of a HackRF [Hz]; a second one without its own estimate
        yet borrows that of the first."""
        if device and device in self.lo_dev:
            return self.lo_dev[device][0]
        return self.lo_hz

    def can_bridge(self, s: float) -> bool:
        """True if a running filter may continue with only bridge_sats satellites at s."""
        return (self.par.solver == "ekf" and self.initialized and self.last_full is not None
                and self.full_since is not None
                and (self.last_full - self.full_since) / self.fs >= self.par.bridge_after_s
                and (s - self.last_full) / self.fs <= self.par.bridge_s)

    def _device_offset(self, snapshot: po.Solution, smooth: dict, ephs: Dict[int, dict],
                       t_rx: float, corr: po.Corrections, device: Sequence[int]
                       ) -> Optional[float]:
        """What the tie of the second HackRF leaves [m]: smoothed pseudoranges, weighted
        by C/N0. In the snapshot itself every satellite counts alike; there one weak
        signal with multipath (22 dB-Hz, 10 m off) moved the offset by 5–12 m and the
        position with it (live run 24 Dec 2026: 11 m too low)."""
        meas = [(p, smooth[p][0]) for p in snapshot.sats]
        est = [e for e, u in zip(po.ISB_SYSTEMS, po._estimate_isb(meas, corr)) if u]
        weights = {p: 1.0 / noise_factor(smooth[p][2], self.par.cn0_ref) for p, _ in meas}
        try:
            bias = po._least_squares(meas, ephs, t_rx, corr, est=est, weights=weights,
                                     device=[p for p, _ in meas if p in set(device)])[2]
        except np.linalg.LinAlgError:
            return snapshot.dev_m
        return bias.get("device", snapshot.dev_m)

    def epoch(self, channels: Sequence[po.Channel], s: float, t_rx: float,
              corr: Optional[po.Corrections] = None, mask_deg: float = 5.0
              ) -> Tuple[Optional[po.Solution], Optional[po.Solution]]:
        par = self.par
        corr = corr or po.Corrections()
        ephs = {k.prn: k.eph for k in channels}
        raw: Dict[int, float] = {}
        rates: Dict[int, float] = {}
        smooth: Dict[int, Tuple[float, bool, Optional[float]]] = {}
        max_gap = 3.0 * self.interval * self.fs
        if par.lo_estimate:
            self._update_lo(channels, s, t_rx, max_gap)
        offset = par.carrier_offset_hz + (self.lo_hz or 0.0)
        self.hatch.offset = offset
        for k in channels:
            t = k.t_sv(s)
            if t is None:
                self.hatch.state.pop(k.prn, None)
                continue
            raw[k.prn] = t
            # per HackRF (stage 16): its own oscillator error
            offset = par.carrier_offset_hz + (self.lo_of(getattr(k, "device", 0)) or 0.0)
            self.hatch.offset = offset
            if par.velocity:
                f = k.doppler(s, self.fs, par.doppler_half_s)
                if f is not None:
                    rates[k.prn] = f - offset
            if par.smoothing:
                p, n = self.hatch.update(k.prn, s, C * (t_rx - t), k.phase(s), max_gap)
                smooth[k.prn] = (t_rx - p / C, n > 1, k.cn0_at(s))
            else:
                smooth[k.prn] = (t, False, k.cn0_at(s))

        device = [k.prn for k in channels if getattr(k, "device", 0) and k.prn in raw]
        snapshot = po.solve(list(raw.items()), ephs, t_rx, corr, mask_deg, sample=s,
                            device=device) if len(raw) >= 4 else None
        if snapshot is not None and snapshot.dev_m is not None:
            snapshot.dev_m = self._device_offset(snapshot, smooth, ephs, t_rx, corr, device)
        if snapshot is not None and snapshot.dev_m is not None and not (
                self._dev_n >= 5 and abs(snapshot.dev_m - self.dev) > self.dev_jump_m):
            # the tie follows the crystal of the second HackRF; the rest changes
            # slowly: running mean over the last dev_n epochs (a jump is not taken)
            self._dev_n = min(self._dev_n + 1, self.dev_n)
            self.dev = snapshot.dev_m if self.dev is None else \
                self.dev + (snapshot.dev_m - self.dev) / self._dev_n
        if self.dev is not None and device:
            # the filter has no state for it: the measurements of the second
            # HackRF are corrected instead (pseudorange − dev)
            for p in device:
                if p in smooth:
                    t, sm, cn = smooth[p]
                    smooth[p] = (t + self.dev / C, sm, cn)
        if par.ionofree:
            snapshot, raw, smooth, rates, ephs = self._ionofree(
                snapshot, raw, smooth, rates, ephs, device, t_rx, corr, mask_deg, s)
        if snapshot is not None and snapshot.isb_m is not None:
            # the inter-system bias is a hardware constant: running mean (last 100 epochs)
            self._isb_n = min(self._isb_n + 1, 100)
            self.isb = snapshot.isb_m if self.isb is None else \
                self.isb + (snapshot.isb_m - self.isb) / self._isb_n
        if snapshot is not None and snapshot.isb_bds_m is not None:
            self._isb_bds_n = min(self._isb_bds_n + 1, 100)
            self.isb_bds = snapshot.isb_bds_m if self.isb_bds is None else \
                self.isb_bds + (snapshot.isb_bds_m - self.isb_bds) / self._isb_bds_n
        if snapshot is not None and snapshot.isb_if_m is not None:
            self._isb_if_n = min(self._isb_if_n + 1, 100)
            self.isb_if = snapshot.isb_if_m if self.isb_if is None else \
                self.isb_if + (snapshot.isb_if_m - self.isb_if) / self._isb_if_n
        if snapshot is not None and snapshot.isb_b1i_m is not None:
            self._isb_b1i_n = min(self._isb_b1i_n + 1, 100)
            self.isb_b1i = snapshot.isb_b1i_m if self.isb_b1i is None else \
                self.isb_b1i + (snapshot.isb_b1i_m - self.isb_b1i) / self._isb_b1i_n
        if snapshot is not None and snapshot.isb_b3i_m is not None:
            self._isb_b3i_n = min(self._isb_b3i_n + 1, 100)
            self.isb_b3i = snapshot.isb_b3i_m if self.isb_b3i is None else \
                self.isb_b3i + (snapshot.isb_b3i_m - self.isb_b3i) / self._isb_b3i_n
        if snapshot is not None and snapshot.isb_g2_m is not None:
            self._isb_g2_n = min(self._isb_g2_n + 1, 100)
            self.isb_g2 = snapshot.isb_g2_m if self.isb_g2 is None else \
                self.isb_g2 + (snapshot.isb_g2_m - self.isb_g2) / self._isb_g2_n
        if snapshot is not None:
            # E5b band: the clock reference (the system with more satellites) may change
            # from epoch to epoch – kept as the bias of B2b against E5b in both cases
            d = snapshot.isb_b2b_m
            if d is None and snapshot.isb_e5b_m is not None:
                d = -snapshot.isb_e5b_m
            if d is not None:
                self._isb_b2b_n = min(self._isb_b2b_n + 1, 100)
                self.isb_b2b = d if self.isb_b2b is None else \
                    self.isb_b2b + (d - self.isb_b2b) / self._isb_b2b_n
        if (self.isb is not None or self.isb_bds is not None or self.isb_b1i is not None
                or self.isb_b2b is not None or self.isb_if is not None
                or self.isb_b3i is not None or self.isb_g2 is not None) and corr.isb != "fixed":
            # the filter has no bias states: it uses the averaged estimates
            corr_f = po.replace(corr, isb="fixed", isb_m=self.isb or 0.0,
                                isb_bds_m=self.isb_bds or 0.0, isb_b1i_m=self.isb_b1i or 0.0,
                                isb_b2b_m=self.isb_b2b or 0.0, isb_if_m=self.isb_if or 0.0,
                                isb_b3i_m=self.isb_b3i or 0.0, isb_g2_m=self.isb_g2 or 0.0)
        else:
            corr_f = corr
        # velocity to start the filter with: only one that a fifth satellite confirms.
        # With four a slipped carrier goes unnoticed (live 22 Dec 2026 after a data gap:
        # 90 m/s taken as good to 1 m/s, 245 m off three seconds later)
        start_v = None
        if snapshot is not None and rates:
            v = solve_velocity(snapshot, ephs, raw, rates, corr, par.max_rate_residual,
                               device=[p for p in device if p in raw])
            if v is not None:
                snapshot.velocity, snapshot.drift_mps = v[0], v[1]
                start_v = v[0] if len(v[2]) > 4 else None
        start_d = snapshot.drift_mps if start_v is not None else None

        if par.solver == "ls":
            if not par.smoothing:
                return snapshot, snapshot
            sol = po.solve([(p, m[0]) for p, m in smooth.items()], ephs, t_rx, corr,
                           mask_deg, sample=s) if len(smooth) >= 4 else None
            if sol is not None:
                sol.smoothed = any(m[1] for m in smooth.values())
                if rates:
                    v = solve_velocity(sol, ephs, raw, rates, corr, par.max_rate_residual)
                    if v is not None:
                        sol.velocity, sol.drift_mps = v[0], v[1]
            return sol, snapshot
        if par.solver != "ekf":
            raise ValueError(f"unknown solver '{par.solver}' (ls, ekf)")

        # ---- Kalman filter
        if self.initialized and (s - self.ekf.s) / self.fs > 30.0:
            self.reset()                                  # long outage: start again
        if not self.initialized:
            if snapshot is None:
                return None, None
            self.ekf.init(snapshot, start_v, start_d)
            self.initialized = True
            self.restarts += 1
            self.last_full = self.full_since = s
            sol = po.Solution(**{**snapshot.__dict__, "kind": "ekf"})
            return sol, snapshot
        if len(smooth) >= 4:
            self.last_full = s
        elif len(smooth) < par.bridge_sats or not self.can_bridge(s):
            return None, snapshot
        self.ekf.predict((s - self.ekf.s) / self.fs)
        sol = self.ekf.update(smooth, rates, ephs, t_rx, corr_f, mask_deg, s)
        if sol is not None:
            sol.isb_m = self.isb
            sol.isb_bds_m = self.isb_bds
            sol.isb_b1i_m = self.isb_b1i
            sol.isb_b3i_m = self.isb_b3i
            sol.isb_g2_m = self.isb_g2
            sol.dev_m = self.dev
            sol.isb_if_m = self.isb_if
        if sol is not None and snapshot is not None:
            far = np.linalg.norm(sol.ecef - snapshot.ecef) > par.reinit_m
            self.diverged = self.diverged + 1 if far else 0
        if sol is None or self.diverged >= 3:
            self.reset()
            if snapshot is None:
                return None, None
            self.ekf.init(snapshot, start_v, start_d)
            self.initialized = True
            self.restarts += 1
            self.last_full = self.full_since = s
            sol = po.Solution(**{**snapshot.__dict__, "kind": "ekf"})
        sol.smoothed = any(m[1] for m in smooth.values())
        return sol, snapshot
