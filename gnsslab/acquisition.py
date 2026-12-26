"""Stage 1 – Acquisition: searching for GPS satellites in an IQ recording.

Method: Parallel Code Phase Search (PCPS)
-----------------------------------------
For each Doppler hypothesis f_d, a 1 ms block of the recording is mixed down
with exp(−j2π·f_d·t) and correlated with the C/A code via FFT:

    r[k] = IFFT( FFT(x·e^{−j2πf_d t}) · conj(FFT(code)) )[k]

This gives the correlation for all code phases k at once. The magnitudes
|r|² of several 1 ms blocks are summed (non-coherent integration) – this
increases sensitivity and is insensitive to navigation data bit changes.

Speed-ups
---------
* A frequency offset by whole FFT bins (for 1 ms blocks: multiples of
  1 kHz) is a cyclic shift of the spectrum. Mixing and transforming is
  therefore only done for the few fractional parts (with 250 Hz steps: 4),
  the rest is an np.roll.
* All PRNs are correlated together (vectorised).
* If SciPy is installed, the FFT runs on all CPU cores.

Code Doppler
------------
The code is compressed by the same relative factor as the carrier
(f_d / f_L1, including crystal offset). At ±40 kHz the code phase drifts by
about 0.026 chips per ms; over many milliseconds this smears the peak.
Each block is therefore shifted back by the matching fraction of a sample in
the frequency domain (phase ramp).

Crystal offset
--------------
Without TCXO the HackRF has ±20 ppm (up to ±30 kHz at L1, search range
±40 kHz needed); with the PortaPack TCXO it is ±0.5…2 ppm (≤ ±3 kHz), hence
the default search range ±10 kHz. All satellites appear shifted by the same
amount −ε·f_L1 (ε = crystal error of the HackRF). This common offset is
estimated as the median of the found Dopplers and subtracted; what remains
is the actual satellite Doppler (realistically about ±5 kHz).
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field, replace
from typing import Dict, List, Optional, Sequence

import numpy as np

from .cacode import sampled_code
from .constants import CODE_LEN, F_CHIP, F_L1, PRNS

# FFT threads of the search: all cores (-1) offline; live operation limits them
# (live.search_job), because the tracking needs a core of its own in real time
FFT_WORKERS = -1

try:  # SciPy is optional: multi-core FFT
    import scipy.fft as _sfft

    def _fft(a, axis=-1):
        return _sfft.fft(a, axis=axis, workers=FFT_WORKERS)

    def _ifft(a, axis=-1):
        return _sfft.ifft(a, axis=axis, workers=FFT_WORKERS)
except ImportError:  # pragma: no cover
    def _fft(a, axis=-1):
        return np.fft.fft(a, axis=axis)

    def _ifft(a, axis=-1):
        return np.fft.ifft(a, axis=axis)


@dataclass
class AcqParams:
    """Acquisition settings (defaults for a HackRF at 4 MS/s)."""
    fs: float = 4e6                 # sample rate [Hz]
    ms: int = 20                    # number of non-coherently summed 1 ms blocks
    doppler_max: float = 10000.0    # search range ± [Hz] around doppler_center (TCXO: ±10 kHz suffices)
    doppler_step: float = 250.0     # step [Hz]
    doppler_center: float = 0.0     # centre of the search range [Hz]
    threshold: float = 2.0          # minimum ratio peak/second peak
    z_threshold: float = 10.0       # minimum significance (peak above noise in σ)
    max_sat_doppler: float = 6000.0  # plausibility limit |sat Doppler| [Hz]
    max_ppm: float = 5.0            # plausibility limit crystal offset [ppm] (TCXO ±0.5…2 ppm)
    code_doppler: bool = True       # code Doppler correction across blocks
    fine_doppler: bool = True       # L5 band: fine Doppler of what was found (aligned_doppler,
                                    # 80 % of the time of a search for one satellite)
    prns: Sequence[int] = PRNS
    system: str = "gps"             # "gps" (C/A, 1 ms), "galileo" (E1-B/C, 4 ms, BOC)
                                    # or "beidou" (B1C, 10 ms, BOC)

    def _module(self):
        if self.system == "galileo":
            from . import galileo
            return galileo
        if self.system == "beidou":
            from . import beidou
            return beidou
        if self.system == "b1i":
            from . import b1i
            return b1i
        if self.system == "glonass":
            from . import glonass
            return glonass
        if self.system == "l5":
            from . import l5
            return l5
        if self.system == "e5a":
            from . import e5a
            return e5a
        if self.system == "b2a":
            from . import b2a
            return b2a
        if self.system == "e5b":
            from . import e5b
            return e5b
        if self.system == "b2b":
            from . import b2b
            return b2b
        if self.system == "l2c":
            from . import l2c
            return l2c
        if self.system == "e6":
            from . import e6
            return e6
        if self.system == "b3i":
            from . import b3i
            return b3i
        if self.system == "g2":
            from . import g2
            return g2
        if self.system != "gps":
            raise ValueError(f"unknown system {self.system!r} "
                             "(gps, galileo, beidou, b1i, glonass, l5, e5a, b2a, e5b, b2b, l2c, "
                             "e6, b3i, g2)")
        return None

    @property
    def carrier(self) -> float:
        """Carrier for the code Doppler and the ppm conversion (L5: 1176.45 MHz)."""
        return getattr(self._module(), "PPM_REF", F_L1)

    @property
    def period_ms(self) -> int:
        """Length of one coherent block = one code period [ms]."""
        m = self._module()
        return m.PERIOD_MS if m is not None else 1

    @property
    def code_len(self) -> int:
        m = self._module()
        return m.CODE_LEN if m is not None else CODE_LEN

    def replicas(self):
        """Function (prn, fs, n) -> replicas [K, n] for the correlation."""
        m = self._module()
        if m is not None:
            return m.replicas
        return lambda prn, fs, n: sampled_code(prn, fs, n)[None, :]

    def dopplers(self) -> np.ndarray:
        d = np.arange(-self.doppler_max, self.doppler_max + self.doppler_step / 2,
                      self.doppler_step)
        return self.doppler_center + d


@dataclass
class AcqChannel:
    """Search result for one satellite (PRN)."""
    prn: int
    doppler: float                  # measured Doppler (incl. crystal offset) [Hz]
    code_phase_samples: float       # code start in the search window [samples, interpolated]
    code_phase_chips: float         # code delay [chips]
    ratio: float                    # peak / second peak
    snr_db: float                   # peak / mean noise floor [dB]
    significance: float             # (peak − mean) / standard deviation of the noise
    cn0_dbhz: float                 # estimated C/N0 [dB-Hz]
    peak: float                     # correlation power (absolute)
    detected: bool = False          # threshold exceeded
    plausible: bool = True          # plausibility check passed
    sat_doppler: Optional[float] = None  # Doppler minus crystal offset [Hz]
    note: str = ""
    refined: bool = False           # found only in the refinement pass

    @property
    def ok(self) -> bool:
        return self.detected and self.plausible

    @property
    def status(self) -> str:
        if not self.detected:
            return ""
        return "FOUND" if self.plausible else "IMPLAUSIBLE"


@dataclass
class AcqResult:
    params: AcqParams
    channels: List[AcqChannel]
    dopplers: np.ndarray
    doppler_profile: Dict[int, np.ndarray]    # per PRN: maximum over code phase per Doppler
    start_sample: int = 0
    compute_time: float = 0.0
    offset_hz: Optional[float] = None
    offset_ppm: Optional[float] = None
    offset_reliable: bool = False             # at least 3 satellites -> estimate trustworthy
    notes: List[str] = field(default_factory=list)
    surfaces: Dict[int, np.ndarray] = field(default_factory=dict)  # [doppler, code phase]

    def channel(self, prn: int) -> AcqChannel:
        return next(k for k in self.channels if k.prn == prn)

    def found(self) -> List[AcqChannel]:
        return sorted([k for k in self.channels if k.ok], key=lambda k: k.prn)

    def as_dict(self) -> dict:
        """JSON-compatible representation (e.g. as hand-over to tracking)."""
        p = self.params
        return {
            "stage": "acquisition",
            "params": {
                "fs": p.fs, "ms": p.ms, "doppler_max": p.doppler_max,
                "doppler_step": p.doppler_step, "doppler_center": p.doppler_center,
                "threshold": p.threshold, "z_threshold": p.z_threshold,
                "max_sat_doppler": p.max_sat_doppler, "max_ppm": p.max_ppm,
                "code_doppler": p.code_doppler, "system": p.system,
            },
            "start_sample": self.start_sample,
            "compute_time_s": round(self.compute_time, 3),
            "offset_hz": self.offset_hz,
            "offset_ppm": self.offset_ppm,
            "offset_reliable": self.offset_reliable,
            "notes": self.notes,
            "found": [k.prn for k in self.found()],
            "channels": [{
                "prn": k.prn, "status": k.status, "doppler_hz": round(k.doppler, 1),
                "sat_doppler_hz": None if k.sat_doppler is None else round(k.sat_doppler, 1),
                "code_phase_chips": round(k.code_phase_chips, 3),
                "code_phase_samples": round(k.code_phase_samples, 3),
                "code_start_sample_absolute": round(self.start_sample + k.code_phase_samples, 3),
                "ratio": round(k.ratio, 3), "snr_db": round(k.snr_db, 2),
                "significance": round(k.significance, 2),
                "cn0_dbhz": round(k.cn0_dbhz, 1), "refined": k.refined,
                "note": k.note,
            } for k in sorted(self.channels, key=lambda k: k.prn)],
        }


def samples_per_ms(fs: float) -> int:
    n = int(round(fs / 1000.0))
    if n < CODE_LEN:
        raise ValueError(f"Sample rate {fs/1e6:.3f} MS/s too low (at least 1.023 MS/s)")
    return n


def limit_pulses(iq: np.ndarray, n: int) -> np.ndarray:
    """Milliseconds (n samples) with more than the usual power are scaled down
    to the median: a single one with a strong interference pulse would otherwise
    dominate the sum of the powers, and its noise alone passes for a satellite."""
    x = iq.reshape(-1, n)
    power = np.mean(x.real ** 2 + x.imag ** 2, axis=1)
    usual = float(np.median(power))
    if usual <= 0.0:
        return iq
    gain = np.sqrt(usual / np.maximum(power, usual)).astype(np.float32)
    return (x * gain[:, None]).reshape(-1)


def correlate(iq: np.ndarray, fs: float, ms: int, dopplers: np.ndarray,
              prns: Sequence[int], code_doppler: bool = True,
              surface_prns: Sequence[int] = (), max_elements: int = 1 << 22,
              period_ms: int = 1, replicas=None, carrier_offset: float = 0.0,
              carrier: float = F_L1):
    """Core of the PCPS search.

    iq: at least ms·(samples per ms) samples, DC already removed. The signal is
    cut into blocks of one code period (period_ms: 1 for GPS, 4 for Galileo),
    each correlated coherently, the powers summed. replicas(prn, fs, n)
    returns K replicas [K, n] whose powers are added (Galileo: data and pilot).
    Returns a dict with, per PRN, the figures of the best peak plus the
    Doppler profile and (on request) the complete correlation surface.
    """
    n = samples_per_ms(fs) * period_ms
    ms = ms // period_ms                  # from here on: number of blocks
    if ms < 1 or iq.size < n * ms:
        raise ValueError(f"Too few samples: {iq.size} < {n * max(ms, 1)}")
    prns = list(prns)
    P, D = len(prns), len(dopplers)
    blocks = np.ascontiguousarray(limit_pulses(iq[: n * ms], samples_per_ms(fs)).reshape(ms, n),
                                  dtype=np.complex64)

    if replicas is None:
        replicas = lambda prn, fs_, n_: sampled_code(prn, fs_, n_)[None, :]  # noqa: E731
    codes_f = np.conj(_fft(np.stack([replicas(p, fs, n) for p in prns]), axis=2)
                      ).astype(np.complex64)                          # [P, K, n]
    K = codes_f.shape[1]

    bin_hz = fs / n                       # frequency resolution of a 1 ms block
    t = np.arange(n) / fs
    kk = np.fft.fftfreq(n) * n            # signed FFT indices
    m_idx = np.arange(ms)

    # result buffers
    profile = np.zeros((P, D), dtype=np.float32)
    best_val = np.full(P, -1.0)
    best_row = np.zeros((P, n), dtype=np.float32)
    best_di = np.zeros(P, dtype=np.int64)
    total = np.zeros(P, dtype=np.float64)
    surfaces = {p: np.zeros((D, n), dtype=np.float32) for p in surface_prns}
    sf_idx = {i: p for i, p in enumerate(prns) if p in surfaces}

    # split PRNs into groups so that the intermediate result [Pc, ms, n] stays small
    pc = max(1, min(P, max_elements // (ms * n * K)))

    # group Dopplers by fractional part (relative to bin_hz)
    q_all = np.round(dopplers / bin_hz).astype(np.int64)
    r_all = np.round(dopplers - q_all * bin_hz, 6)
    for r in np.unique(r_all):
        mix = np.exp(-2j * np.pi * r * t).astype(np.complex64)
        X = _fft(blocks * mix, axis=1)                                # [ms, n]
        for di in np.nonzero(r_all == r)[0]:
            Xs = np.roll(X, -q_all[di], axis=1)                       # shift by q bins
            if code_doppler:
                # code start moves forward by n·f_d/f_carrier samples per block
                s = m_idx * n * (dopplers[di] - carrier_offset) / carrier   # [ms] samples
                Xs = Xs * np.exp(-2j * np.pi * np.outer(s, kk) / n).astype(np.complex64)
            for p0 in range(0, P, pc):
                p1 = min(P, p0 + pc)
                c = _ifft(Xs[None, None, :, :] * codes_f[p0:p1, :, None, :], axis=3)
                pw = (c.real ** 2 + c.imag ** 2).sum(axis=(1, 2))     # [Pc, n]
                mx = pw.max(axis=1)
                profile[p0:p1, di] = mx
                total[p0:p1] += pw.sum(axis=1)
                better = mx > best_val[p0:p1]
                for j in np.nonzero(better)[0]:
                    best_val[p0 + j] = mx[j]
                    best_row[p0 + j] = pw[j]
                    best_di[p0 + j] = di
                for j in range(p0, p1):
                    if j in sf_idx:
                        surfaces[sf_idx[j]][di] = pw[j - p0]
    mean = total / (D * n)
    return {
        "n": n, "k": K, "profile": profile, "best_row": best_row, "best_di": best_di,
        "best_val": best_val, "mean": mean, "surfaces": surfaces,
    }


def correlate_for(iq: np.ndarray, par: "AcqParams", prns: Sequence[int],
                  dopplers: Optional[np.ndarray] = None, ms: Optional[int] = None,
                  surface_prns: Sequence[int] = ()) -> dict:
    """correlate() with the settings of par. GLONASS (FDMA): every channel is
    searched on its own carrier – its offset from the band centre is added to
    the Doppler grid (whole FFT bins plus a remainder, so the code replica
    stays free of a phase seam); the results are joined per channel."""
    dopplers = par.dopplers() if dopplers is None else dopplers
    ms = par.ms if ms is None else ms
    if par.system not in ("glonass", "g2"):
        return correlate(iq, par.fs, ms, dopplers, prns, par.code_doppler, surface_prns,
                         period_ms=par.period_ms, replicas=par.replicas(), carrier=par.carrier)
    offset = par._module().offset
    parts = [correlate(iq, par.fs, ms, dopplers + offset(p), [p], par.code_doppler,
                       [p] if p in surface_prns else (), period_ms=par.period_ms,
                       replicas=par.replicas(), carrier_offset=offset(p),
                       carrier=par.carrier) for p in prns]
    out = {"n": parts[0]["n"], "k": parts[0]["k"], "surfaces": {}}
    for key in ("profile", "best_row", "best_di", "best_val", "mean"):
        out[key] = np.concatenate([r[key] for r in parts])
    for r in parts:
        out["surfaces"].update(r["surfaces"])
    return out


def _parabola(ym, y0, yp) -> float:
    """Vertex position of a parabola through three points (−1, 0, +1)."""
    denom = ym - 2 * y0 + yp
    if denom >= 0:
        return 0.0
    return float(np.clip(0.5 * (ym - yp) / denom, -0.5, 0.5))


def evaluate_peaks(raw: dict, prns: Sequence[int], dopplers: np.ndarray, fs: float,
                   ms: int, threshold: float, z_threshold: float,
                   code_len: int = CODE_LEN) -> List[AcqChannel]:
    """Evaluates the correlation results per PRN (peak, second peak, SNR, C/N0).

    Two detection measures, one of which must be met:
      * peak/second peak ≥ threshold – intuitive, but bounded above by
        C/N0·1 ms + 1: weak signals never reach it, however long the
        integration.
      * significance z = (peak − mean)/σ of the Doppler row ≥ z_threshold –
        grows with the square root of the integration time and therefore also
        finds weak satellites with long integration. Pure noise reaches
        (32 PRNs, ±10 kHz) at most z ≈ 8 at 20 ms, ≈ 6.5 at 100 ms.
    """
    n = raw["n"]
    chips_per_sample = code_len / n                  # B1I: 2.046 Mcps, others 1.023
    excl = int(np.ceil(1.5 / chips_per_sample))      # blank ±1.5 chips around the peak
    t_coh = n / fs                                    # coherent integration time (1 code period)
    step = dopplers[1] - dopplers[0] if len(dopplers) > 1 else 0.0
    out = []
    for i, prn in enumerate(prns):
        row = raw["best_row"][i]
        di = int(raw["best_di"][i])
        ci = int(np.argmax(row))
        peak = float(row[ci])
        # second peak: maximum of the same Doppler row outside ±1.5 chips
        r2 = row.copy()
        r2[np.arange(ci - excl, ci + excl + 1) % n] = 0
        second = float(r2.max())
        mask = np.ones(n, dtype=bool)
        mask[np.arange(ci - excl, ci + excl + 1) % n] = False
        noise = row[mask].astype(np.float64)
        sigma = float(noise.std())
        z = (peak - float(noise.mean())) / sigma if sigma > 0 else 0.0
        mean = float(raw["mean"][i])
        # fine estimate of code phase and Doppler by parabolic interpolation
        dc = _parabola(row[(ci - 1) % n], row[ci], row[(ci + 1) % n])
        prof = raw["profile"][i]
        dd = 0.0
        if 0 < di < len(dopplers) - 1:
            dd = _parabola(prof[di - 1], prof[di], prof[di + 1])
        cp_samples = (ci + dc) % n
        rel = peak / mean if mean > 0 else 0.0
        out.append(AcqChannel(
            prn=prn,
            doppler=float(dopplers[di] + dd * step),
            code_phase_samples=float(cp_samples),
            code_phase_chips=float((cp_samples * chips_per_sample) % code_len),
            ratio=peak / second if second > 0 else float("inf"),
            snr_db=float(10 * np.log10(max(rel, 1e-12))),
            significance=float(z),
            # with K replicas (data + pilot) the noise floor holds K noise terms
            cn0_dbhz=float(10 * np.log10(max(raw.get("k", 1) * (rel - 1.0), 1e-3) / t_coh)),
            peak=peak,
            detected=bool(peak / max(second, 1e-30) >= threshold or z >= z_threshold),
        ))
    return out


def estimate_offset(channels: List[AcqChannel], max_sat_doppler: float):
    """Robust estimate of the common frequency offset (median, iterative).

    Returns: (offset_hz or None, list of PRNs consistent with the offset)
    """
    cand = [k for k in channels if k.detected]
    if not cand:
        return None, []
    # start value is the median of all detections
    offset = float(np.median([k.doppler for k in cand]))
    matching = cand
    for _ in range(10):
        matching = [k for k in cand if abs(k.doppler - offset) <= max_sat_doppler]
        if not matching:
            # no satellite fits the median: use the strongest detection as anchor
            anchor = max(cand, key=lambda k: k.ratio)
            offset = anchor.doppler
            continue
        new = float(np.median([k.doppler for k in matching]))
        if abs(new - offset) < 1e-6:
            break
        offset = new
    return offset, [k.prn for k in matching]


def check_plausibility(res: AcqResult, offset_hz: Optional[float] = None,
                       offset_source: str = "", offset_prior: bool = False) -> None:
    """Estimate the offset, compute satellite Dopplers and flag suspicious detections.

    offset_hz: known receiver frequency offset (e.g. from the GPS search of the
    same recording – both systems share one oscillator). It replaces the
    median estimate, which is coarse with few satellites.
    offset_prior: offset_hz is only a start value from an earlier measurement
    (e.g. the stored clock drift of the last position fix). It is used only if
    it explains at least as many detections as the search's own estimate;
    otherwise (other receiver, crystal changed) the estimate wins."""
    p = res.params
    res.notes = []
    if offset_hz is not None and offset_prior:
        est, est_matching = estimate_offset(res.channels, p.max_sat_doppler)
        fit = [k for k in res.channels
               if k.detected and abs(k.doppler - offset_hz) <= p.max_sat_doppler]
        if est is not None and len(est_matching) > len(fit):
            res.notes.append(f"Stored frequency offset {offset_hz:+.0f} Hz"
                             f"{' (' + offset_source + ')' if offset_source else ''} does not "
                             f"fit the detections ({len(fit)} of {len(est_matching)}) – "
                             "estimated from this search instead.")
            offset_hz = None
    if offset_hz is not None:
        offset, matching = float(offset_hz), None
    else:
        offset, matching = estimate_offset(res.channels, p.max_sat_doppler)
    if offset is None:
        res.offset_hz = res.offset_ppm = None
        res.offset_reliable = False
        return
    res.offset_hz = offset
    # baseband offset = −ε·f_L1  ->  ε = −offset / f_L1
    res.offset_ppm = -offset / p.carrier * 1e6
    res.offset_reliable = matching is None or len(matching) >= 3
    if matching is None and offset_prior:
        res.notes.append(f"Frequency offset taken over{' from ' + offset_source if offset_source else ''}.")
    elif matching is None:
        res.notes.append(f"Frequency offset taken over{' from ' + offset_source if offset_source else ''} "
                         "(same receiver oscillator).")
    elif not res.offset_reliable:
        res.notes.append(
            f"Only {len(matching)} satellite(s) for the offset estimate – value uncertain.")
    if abs(res.offset_ppm) > p.max_ppm:
        res.notes.append(
            f"Crystal offset {res.offset_ppm:+.1f} ppm larger than expected (±{p.max_ppm:g} ppm) – "
            "TCXO active? Otherwise adjust --max-ppm.")

    for k in res.channels:
        k.sat_doppler = k.doppler - offset if k.detected else None
        k.plausible = True
        k.note = ""
        if k.detected and abs(k.sat_doppler) > p.max_sat_doppler:
            k.plausible = False
            k.note = (f"sat Doppler {k.sat_doppler:+.0f} Hz outside "
                      f"±{p.max_sat_doppler:.0f} Hz")

    # Cross-correlation: a weak detection on the Doppler grid (multiples of
    # 1 kHz) of a very strong satellite (≥ 20 dB stronger) is suspicious.
    det = [k for k in res.channels if k.detected and k.plausible]
    for weak in det:
        for strong in det:
            if strong is weak:
                continue
            delta = weak.doppler - strong.doppler
            grid = 1000.0 / p.period_ms          # spectral lines of the code period
            near = abs(delta - grid * round(delta / grid)) <= p.doppler_step
            # (L2 CM: 50-Hz lines say nothing, and its 10 230 chips suppress others by 40 dB)
            if near and p.system != "l2c" and strong.peak > 100 * weak.peak:
                weak.plausible = False
                weak.note = f"possible cross-correlation with PRN {strong.prn}"
                break


def load_window(path: str, fmt: str, fs: float, ms: int, skip_ms: float) -> tuple:
    """Reads the search window from the file (DC removed). Returns (iq, start_sample)."""
    from .iq import read_iq
    n = samples_per_ms(fs)
    start = int(round(skip_ms * fs / 1000.0))
    iq = read_iq(path, fmt, start, n * ms, remove_dc=True)
    return iq, start


def acquire(iq: np.ndarray, par: AcqParams, start_sample: int = 0,
            surface_prns: Sequence[int] = (), offset_hz: Optional[float] = None,
            offset_source: str = "", offset_prior: bool = False) -> AcqResult:
    """Complete acquisition on a signal section (complex64, DC-free).

    offset_hz, offset_prior: known receiver frequency offset or start value
    (see check_plausibility)."""
    t0 = time.time()
    if par.system == "l2c" and par.fs != par._module().FS_SEARCH:
        return _at_search_rate(
            lambda x, p: acquire(x, p, start_sample, surface_prns, offset_hz, offset_source,
                                 offset_prior), iq, par)
    dopplers = par.dopplers()
    prns = list(par.prns)
    raw = correlate_for(iq, par, prns, dopplers, surface_prns=surface_prns)
    chans = evaluate_peaks(raw, prns, dopplers, par.fs, par.ms, par.threshold, par.z_threshold,
                           par.code_len)
    res = AcqResult(
        params=par, channels=chans, dopplers=dopplers,
        doppler_profile={p: raw["profile"][i] for i, p in enumerate(prns)},
        start_sample=start_sample, surfaces=raw["surfaces"],
    )
    if par.system in ("l5", "e5a", "b2a", "e5b", "b2b", "e6", "b3i") and par.fine_doppler:
        aligned_doppler(res, iq[:par.ms * samples_per_ms(par.fs)])
    check_plausibility(res, offset_hz, offset_source, offset_prior)
    res.compute_time = time.time() - t0
    return res


def _at_search_rate(search, iq: np.ndarray, par: AcqParams) -> AcqResult:
    """L2C: blocks of 20 ms at the full rate would cost a multiple; the signal is
    only 2 MHz wide. Search at the lower rate, code phases in samples of iq."""
    m = par._module()
    t0 = time.time()
    x = m.resample(iq[:int(round(par.ms * par.fs / 1000))], par.fs)
    res = search(x, replace(par, fs=m.FS_SEARCH))
    for k in res.channels:
        k.code_phase_samples *= par.fs / m.FS_SEARCH
    res.params, res.compute_time = par, time.time() - t0
    return res


def aligned_doppler(res: AcqResult, iq: np.ndarray, span: float = 750.0,
                    step: float = 25.0) -> None:
    """Fine Doppler for codes with a secondary code on every 1-ms period
    (L5, E5a, B2a): their sign may flip inside a search block that does not start
    at the code start, which shifts and widens the Doppler peak (up to some
    hundred Hz). Here the blocks start at the found code start, so no flip
    falls inside; the powers of the 1-ms correlations (both components) are
    summed over a fine Doppler grid around the first estimate."""
    p = res.params
    m = p._module()
    fs = p.fs
    n = samples_per_ms(fs)
    t = np.arange(n) / fs
    for k in res.channels:
        if not k.detected:
            continue
        rep = np.conj(m.replicas(k.prn, fs, n))                     # [2, n]
        cp = int(round(k.code_phase_samples)) % n
        blocks = [iq[cp + j * n:cp + (j + 1) * n] for j in range((iq.size - cp) // n)][:p.ms]
        if len(blocks) < 2:
            continue
        grid = k.doppler + np.arange(-span, span + step / 2, step)
        power = np.zeros(grid.size)
        for j, x in enumerate(blocks):
            # the code Doppler over a few ms is far below a sample: ignored
            ph = np.exp(-2j * np.pi * np.outer(grid, t + (cp + j * n) / fs))   # [g, n]
            c = (ph * x[None, :]) @ rep.T                                       # [g, 2]
            power += (np.abs(c) ** 2).sum(axis=1)
        best = float(grid[int(np.argmax(power))])
        if res.offset_hz is not None:
            k.sat_doppler += best - k.doppler
        k.doppler = best


def refine(res: AcqResult, iq: np.ndarray, ms: int) -> List[int]:
    """Second, more sensitive pass for PRNs not yet found.

    Only useful if the crystal offset is reliably estimated: then a narrow
    Doppler window (offset ± max_sat_doppler) suffices, which allows longer
    integration (ms) at the same computing time.
    `iq` must contain at least ms·n samples from the same start sample.
    Returns: list of newly found PRNs.
    """
    if res.offset_hz is None or not res.offset_reliable:
        return []
    p = res.params
    rest = [k.prn for k in res.channels if not k.ok]
    if not rest:
        return []
    if p.system == "l2c" and p.fs != p._module().FS_SEARCH:
        m = p._module()
        x = m.resample(iq[:int(round(ms * p.fs / 1000))], p.fs)
        res.params = replace(p, fs=m.FS_SEARCH)
        try:
            new = refine(res, x, ms)
        finally:
            res.params = p
        for k in res.channels:
            if k.prn in new:
                k.code_phase_samples *= p.fs / m.FS_SEARCH
        return new
    par2 = AcqParams(fs=p.fs, ms=ms, doppler_max=p.max_sat_doppler,
                     doppler_step=p.doppler_step, doppler_center=res.offset_hz,
                     threshold=p.threshold, z_threshold=p.z_threshold,
                     max_sat_doppler=p.max_sat_doppler, max_ppm=p.max_ppm,
                     code_doppler=p.code_doppler, prns=rest, system=p.system)
    t0 = time.time()
    dopplers = par2.dopplers()
    raw = correlate_for(iq, p, rest, dopplers, ms=ms)
    new_chans = evaluate_peaks(raw, rest, dopplers, p.fs, ms, p.threshold, p.z_threshold,
                               p.code_len)
    new = []
    old = {k.prn: i for i, k in enumerate(res.channels)}
    for k in new_chans:
        if k.detected:
            k.refined = True
            res.channels[old[k.prn]] = k
            res.doppler_profile[k.prn] = raw["profile"][rest.index(k.prn)]
            new.append(k.prn)
    # do not re-estimate the offset (kept from the first pass), but check it
    offset = res.offset_hz
    for k in res.channels:
        if k.prn in new:
            k.sat_doppler = k.doppler - offset
            if abs(k.sat_doppler) > p.max_sat_doppler:
                k.plausible = False
                k.note = "sat Doppler out of range"
    res.compute_time += time.time() - t0
    return new


def staged_search(path: str, fmt: str, par: AcqParams, skip_ms: float = 100,
                  refine_ms: int = 400, long_ms: int = 200, min_sats: int = 4,
                  report=print, offset_hz: Optional[float] = None,
                  offset_source: str = "", offset_prior: bool = False) -> tuple:
    """Satellite search that integrates longer automatically if few are found.

    1. Fast search with par.ms (default 20 ms) and – if the crystal offset is
       reliable – refinement with refine_ms in the narrow window.
    2. Fewer than min_sats found: search again with long_ms over the full
       Doppler range (≈10·log10(long_ms/par.ms) dB more sensitive), then
       refine again.
    Returns (AcqResult, iq section).
    """
    from dataclasses import replace
    from .iq import read_iq
    n = samples_per_ms(par.fs)
    start = int(round(skip_ms * par.fs / 1000))
    ms_read = max(par.ms, refine_ms or 0, long_ms or 0)
    iq = read_iq(path, fmt, start, ms_read * n, remove_dc=True)
    if iq.size < par.ms * n:
        raise ValueError("Recording too short for the satellite search")
    res = acquire(iq, par, start_sample=start, offset_hz=offset_hz, offset_source=offset_source,
                  offset_prior=offset_prior)
    if refine_ms and iq.size >= refine_ms * n:
        refine(res, iq, refine_ms)
    if len(res.found()) < min_sats and long_ms and long_ms > par.ms and iq.size >= long_ms * n:
        report(f"  only {len(res.found())} satellite(s) with {par.ms} ms – searching again "
               f"with {long_ms} ms integration …")
        res2 = acquire(iq, replace(par, ms=long_ms), start_sample=start, offset_hz=offset_hz,
                       offset_source=offset_source, offset_prior=offset_prior)
        if refine_ms and refine_ms > long_ms and iq.size >= refine_ms * n:
            refine(res2, iq, refine_ms)
        if len(res2.found()) > len(res.found()):
            res = res2
    return res, iq
