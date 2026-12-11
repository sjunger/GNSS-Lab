"""Stage 8, step 4: the receiver measures the ionosphere itself.

Three quantities from the tracking data, without extra hardware:

* **S4 – amplitude scintillation.** Signal intensity from the prompt
  correlator, averaged over 20 ms (50 Hz), divided by its 10-s running
  mean (removes slow changes: elevation, antenna pattern, multipath of the
  window), S4² = var / mean² over 60 s. The thermal noise makes a floor of its
  own; it is computed from the C/N0 and subtracted:
  S4N0² = (2/ρ + 1/ρ²) / M with ρ = C/N0 · T (signal-to-noise ratio of one code
  period of T seconds) and M code periods per 20-ms value. At 40 dB-Hz and
  1 ms: S4N0 ≈ 0.10. Over Central Europe S4 stays near the floor; strong
  scintillation (S4 > 0.5) occurs at low and high latitudes.

* **ROTI – rate of TEC index from code minus carrier.** The ionosphere
  delays the code and advances the carrier phase by the same amount I. Code
  minus carrier, P − λΦ (in GNSS-Lab, where the NCO phase counts the Doppler,
  P + λΦ_NCO), therefore contains 2·I plus a constant (the phase
  ambiguity), multipath and code noise; receiver clock and geometry cancel.
  From its change follows ΔTEC = Δ(P − λΦ) / 2 / (40.3·10¹⁶ / f²) – on L1
  0.162 m per TECU. ROT is the change per minute over 30 s steps, ROTI the
  standard deviation of ROT over 5 min (Pi et al. 1997). The usual ROTI uses
  two frequencies and the carrier only; with one frequency the code noise
  and the window multipath (metres!) raise the floor considerably – what
  remains measurable are strong disturbances.

* **B1C/B1I – one satellite on two frequencies.** BeiDou-3 satellites send
  B1C (1575.42 MHz) and B1I (1561.098 MHz). With a wideband recording both
  are tracked; the difference of the two carrier phases in metres,
  λ₁Φ₁ − λ₂Φ₂, removes geometry and clocks and leaves the difference of the
  ionospheric advances plus a constant: I₂ − I₁ = I₁ · ((f₁/f₂)² − 1)
  = 0.0184 · I₁, i.e. 3.0 mm per TECU.
  The carrier phase is millimetre-precise, so TEC *changes* of about a TECU
  should be visible – an experiment: the frequencies are only 14 MHz apart,
  and a differential phase drift of the two bands goes straight into it.
  A constant local-oscillator error gives a linear trend; it is removed.

All results are relative (changes), not absolute TEC.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np

C = 299_792_458.0
K_IONO = 40.3e16          # delay [m] = K_IONO · TEC[TECU] / f²
F_L1 = 1575.42e6


def metres_per_tecu(f_hz: float = F_L1) -> float:
    """Ionospheric delay of 1 TECU at frequency f [m] (L1: 0.162 m)."""
    return K_IONO / f_hz ** 2


# ---------------------------------------------------------------------------
# S4
# ---------------------------------------------------------------------------
@dataclass
class S4Result:
    t: np.ndarray                 # window centres [s of the recording]
    s4: np.ndarray                # measured (incl. noise)
    s4_noise: np.ndarray          # noise floor from the C/N0
    s4_corr: np.ndarray           # noise-corrected (0 where measured < floor)
    cn0: np.ndarray               # median C/N0 of the window [dB-Hz]

    def summary(self) -> dict:
        ok = np.isfinite(self.s4_corr)
        if not ok.any():
            return {"windows": 0}
        return {"windows": int(ok.sum()), "s4_median": float(np.median(self.s4_corr[ok])),
                "s4_max": float(np.max(self.s4_corr[ok])),
                "s4_raw_median": float(np.median(self.s4[ok])),
                "noise_median": float(np.median(self.s4_noise[ok]))}


def _running_mean(x: np.ndarray, n: int) -> np.ndarray:
    """Centred running mean of the same length; the ends use shorter windows
    (no padding: a ramp stays a ramp)."""
    if n <= 1 or len(x) == 0:
        return x.copy()
    c = np.concatenate([[0.0], np.cumsum(x)])
    i = np.arange(len(x))
    half = np.minimum(np.minimum(i, len(x) - 1 - i), n // 2)     # symmetric at the ends
    lo, hi = i - half, i + half + 1
    return (c[hi] - c[lo]) / (hi - lo)


def s4_from_track(tr, period_s: float, settle_s: float = 2.0, avg_s: float = 0.02,
                  detrend_s: float = 10.0, window_s: float = 60.0) -> S4Result:
    """S4 of one channel from its prompt correlator values (tracking.Track)."""
    d = tr.data
    fs = tr.fs
    sample = d["sample"].astype(np.float64)
    t = sample / fs
    p = d["ip"].astype(np.float64) ** 2 + d["qp"].astype(np.float64) ** 2
    cn0 = d.get("cn0")
    cn0 = np.full(len(p), np.nan) if cn0 is None else cn0.astype(np.float64)
    m = max(1, int(round(avg_s / period_s)))          # code periods per 20-ms value
    use = t >= t[0] + settle_s
    p, t, cn0 = p[use], t[use], cn0[use]
    n = len(p) // m
    if n < 10:
        return S4Result(*(np.array([]) for _ in range(5)))
    si = p[:n * m].reshape(n, m).mean(axis=1)
    ti = t[:n * m].reshape(n, m).mean(axis=1)
    ci = np.nanmedian(cn0[:n * m].reshape(n, m), axis=1) if np.isfinite(cn0).any() \
        else np.full(n, np.nan)
    per = 1.0 / (avg_s if m > 1 else period_s)        # values per second
    w = max(1, int(round(window_s * per)))
    out_t, out_s4, out_n, out_c, out_cn0 = [], [], [], [], []
    for a in range(0, n - w + 1, w):
        seg, cseg = si[a:a + w], ci[a:a + w]
        cn = float(np.nanmedian(cseg)) if np.isfinite(cseg).any() else np.nan
        if not np.isfinite(cn):
            continue
        rho = 10 ** (cn / 10) * period_s                 # SNR of one code period
        # remove the noise power from the mean: E[P] = A² (1 + 1/ρ)
        sig = seg / (1 + 1 / rho)
        norm = sig / _running_mean(sig, max(1, int(round(detrend_s * per))))
        s4 = float(np.sqrt(max(np.var(norm) / np.mean(norm) ** 2, 0.0)))
        s4n = float(np.sqrt((2 / rho + 1 / rho ** 2) / m))
        out_t.append(float(np.mean(ti[a:a + w])))
        out_s4.append(s4)
        out_n.append(s4n)
        out_c.append(float(np.sqrt(max(s4 ** 2 - s4n ** 2, 0.0))))
        out_cn0.append(cn)
    return S4Result(np.array(out_t), np.array(out_s4), np.array(out_n), np.array(out_c),
                    np.array(out_cn0))


# ---------------------------------------------------------------------------
# Code minus carrier, ROT, ROTI
# ---------------------------------------------------------------------------
@dataclass
class CmcResult:
    prn: int                      # satellite id (position.sat_id)
    t: np.ndarray                 # [s of the recording]
    dtec: np.ndarray              # TEC change since the start [TECU], trend removed
    rot_t: np.ndarray
    rot: np.ndarray               # rate of TEC [TECU/min]
    roti_t: np.ndarray
    roti: np.ndarray              # [TECU/min]
    trend_tecu_min: float         # removed linear trend (LO error, mean TEC trend) [TECU/min]
    noise_tecu: float             # scatter of dtec around a 60-s running mean [TECU]
    roti_window_s: float = 300.0

    def summary(self) -> dict:
        return {"epochs": int(len(self.t)),
                "dtec_range_tecu": float(np.ptp(self.dtec)) if len(self.dtec) else None,
                "noise_tecu": self.noise_tecu,
                "trend_tecu_min": self.trend_tecu_min,
                "roti_window_s": self.roti_window_s,
                "roti_median": float(np.median(self.roti)) if len(self.roti) else None,
                "roti_max": float(np.max(self.roti)) if len(self.roti) else None}


def cmc_series(ch, fs: float, step_s: float = 1.0, smooth_s: float = 10.0,
               carrier_offset_hz: float = 0.0, settle_s: float = 2.0) -> Optional[tuple]:
    """(t, code minus carrier [m]) of a position.Channel on a step_s grid.

    P = c·(t_rx − t_SV) with an arbitrary receiver time (the clock cancels), λΦ
    from the accumulated carrier NCO phase. The code is averaged over smooth_s
    (the DLL noise of single code periods would dominate otherwise)."""
    if ch.carrier_phase is None:
        return None
    lam = C / ch.carrier_hz
    smp = ch.sample
    ok = np.where(ch.valid)[0]
    if len(ok) < 10:
        return None
    s0 = smp[ok[0]] + settle_s * fs
    s1 = smp[ok[-1]] - 2
    grid = np.arange(s0, s1, step_s * fs)
    t_out, cmc = [], []
    for s in grid:
        tsv, ph = ch.t_sv(s), ch.phase(s)
        if tsv is None or ph is None:
            continue
        p = C * (s / fs - tsv)
        # carrier: the NCO phase counts the Doppler; range falls when it grows
        cmc.append(p + lam * (ph - carrier_offset_hz * s / fs))
        t_out.append(s / fs)
    if len(t_out) < 10:
        return None
    t_out, cmc = np.array(t_out), np.array(cmc)
    n = max(1, int(round(smooth_s / step_s)))
    return t_out, _running_mean(cmc, n)


def roti_from_cmc(prn: int, t: np.ndarray, cmc: np.ndarray, f_hz: float = F_L1,
                  rot_step_s: float = 30.0, roti_window_s: float = 300.0,
                  trend: Optional[float] = None) -> CmcResult:
    """ΔTEC, ROT and ROTI from a code-minus-carrier series [m].

    trend: linear trend to remove [m/s] (e.g. the median over all satellites =
    local-oscillator error); None = this satellite's own fit."""
    i = (cmc - cmc[0]) / 2.0                           # ionospheric delay change [m]
    tt = t - t[0]
    if trend is None:
        trend = float(np.polyfit(tt, i, 1)[0]) if len(t) > 2 else 0.0
    i = i - trend * tt
    dtec = i / metres_per_tecu(f_hz)
    noise = float(np.std(dtec - _running_mean(dtec, 60))) if len(dtec) > 60 else float("nan")
    # ROT on a rot_step_s grid
    grid = np.arange(t[0], t[-1] + 1e-9, rot_step_s)
    vals = np.interp(grid, t, dtec)
    rot = np.diff(vals) / (rot_step_s / 60.0)
    rot_t = grid[1:]
    # standard window 5 min; shorter recordings: the whole span (at least 2 min)
    span = (t[-1] - t[0]) if len(t) else 0.0
    if span < roti_window_s and span >= 120.0:
        roti_window_s = span - rot_step_s
    w = max(2, int(round(roti_window_s / rot_step_s)))
    roti_t, roti = [], []
    for a in range(0, len(rot) - w + 1, max(1, w // 2)):
        roti.append(float(np.std(rot[a:a + w])))
        roti_t.append(float(np.mean(rot_t[a:a + w])))
    return CmcResult(prn, t, dtec, rot_t, rot, np.array(roti_t), np.array(roti),
                     trend / metres_per_tecu(f_hz) * 60.0, noise, roti_window_s)


def cmc_all(channels: Sequence, fs: float, carrier_offset_hz: float = 0.0,
            **kw) -> Dict[int, CmcResult]:
    """ΔTEC/ROT/ROTI for every channel. The common trend (median over the
    satellites: local-oscillator error of the HackRF) is removed from all."""
    raw = {}
    for ch in channels:
        r = cmc_series(ch, fs, carrier_offset_hz=carrier_offset_hz)
        if r is not None:
            raw[ch.prn] = (r, ch.carrier_hz)
    if not raw:
        return {}
    slopes = [float(np.polyfit(t - t[0], (c - c[0]) / 2.0, 1)[0]) for (t, c), _ in raw.values()
              if len(t) > 2]
    common = float(np.median(slopes)) if slopes else 0.0
    return {p: roti_from_cmc(p, t, c, f, trend=common, **kw) for p, ((t, c), f) in raw.items()}


# ---------------------------------------------------------------------------
# B1C / B1I: geometry-free carrier combination
# ---------------------------------------------------------------------------
@dataclass
class DualResult:
    prn: int                      # BeiDou PRN
    t: np.ndarray
    dtec: np.ndarray              # TEC change [TECU] from λ₁Φ₁ − λ₂Φ₂, trend removed,
                                  # 10-s running mean
    trend_mm_s: float             # removed linear trend [mm/s]
    noise_tecu: float             # scatter of the 1-s values around a 10-s mean [TECU]
    cmc_dtec: Optional[np.ndarray] = None   # the same from B1C code minus carrier

    def summary(self) -> dict:
        z = {"epochs": int(len(self.t)), "dtec_range_tecu": float(np.ptp(self.dtec)),
             "noise_tecu": self.noise_tecu, "trend_mm_s": self.trend_mm_s}
        if self.cmc_dtec is not None and len(self.cmc_dtec) == len(self.dtec):
            z["correlation_with_cmc"] = float(np.corrcoef(self.dtec, self.cmc_dtec)[0, 1]) \
                if np.std(self.dtec) > 0 and np.std(self.cmc_dtec) > 0 else None
        return z


def dual_frequency(ch1, ch2, fs: float, step_s: float = 1.0, settle_s: float = 2.0,
                   offsets_hz=(0.0, 0.0), smooth_s: float = 10.0) -> Optional[DualResult]:
    """ΔTEC from the carrier phases of B1C (ch1) and B1I (ch2) of one satellite."""
    if ch1.carrier_phase is None or ch2.carrier_phase is None:
        return None
    f1, f2 = ch1.carrier_hz, ch2.carrier_hz
    l1, l2 = C / f1, C / f2
    s0 = max(ch1.sample[np.argmax(ch1.valid)], ch2.sample[np.argmax(ch2.valid)]) + settle_s * fs
    s1 = min(ch1.sample[-2], ch2.sample[-2])
    t, gf = [], []
    for s in np.arange(s0, s1, step_s * fs):
        a, b = ch1.phase(s), ch2.phase(s)
        if a is None or b is None:
            continue
        # both NCO phases count the Doppler with the same sign: λΦ ≈ −range + I
        ra = l1 * (a - offsets_hz[0] * s / fs)
        rb = l2 * (b - offsets_hz[1] * s / fs)
        gf.append(ra - rb)
        t.append(s / fs)
    if len(t) < 10:
        return None
    t, gf = np.array(t), np.array(gf)
    tt = t - t[0]
    gf = gf - gf[0]
    k = float(np.polyfit(tt, gf, 1)[0])
    gf = gf - k * tt
    # NCO phases: λΦ = −range + I (+ const), so λ₁Φ₁ − λ₂Φ₂ = I₁ − I₂
    # = −I₁·((f₁/f₂)² − 1) → in TECU (the delay of L1 per TECU as reference)
    per_tecu = metres_per_tecu(f1) * ((f1 / f2) ** 2 - 1)
    raw = -gf / per_tecu
    n = max(1, int(round(smooth_s / step_s)))
    dtec = _running_mean(raw, n)
    noise = float(np.std(raw - dtec))
    return DualResult(ch1.prn, t, dtec, k * 1000.0, noise)
