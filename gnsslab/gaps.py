"""Gaps in a recording: samples that hackrf_transfer dropped.

At 20 MS/s the USB link of the HackRF sometimes cannot keep up; hackrf_transfer
then drops a transfer and reports an "overrun". The file simply continues –
everything after the gap arrives too early by the missing samples. Every
satellite's code phase jumps by the same amount at the same moment; the
tracking loops lose lock and the position breaks.

find_gaps() finds such jumps in a 4-MS/s band file (or any L1 recording):

1. the strongest GPS satellites are searched at the start;
2. every probe_s seconds a short non-coherent correlation (probe_ms) gives the
   code phase of each satellite, predicted from the two previous probes
   (code Doppler) – the Doppler is followed from the phase rotation;
3. where at least min_sats satellites jump by the same amount between two
   probes, the moment is narrowed down to 1 ms by bisection.

The size is only known modulo one C/A code period (1 ms = 4000 samples at
4 MS/s). The USB transfers of hackrf_transfer are 16 KB at most, < 0.5 ms at
20 MS/s, so this is no limit in practice; the recording's NAME.rec.json
contains the overruns hackrf_transfer reported (gnsslab record) for comparison.

wideband.split(..., gaps=...) inserts zeros at the found places, which restores
the continuous time axis.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, List, Optional

import numpy as np

from .cacode import sampled_code
from .iq import read_iq, sample_count


@dataclass
class Gap:
    sample: int                # first sample after the gap in the examined file
    missing: float             # missing samples at the file's rate (modulo 1 ms)
    time_s: float              # position in the file [s]
    sats: int                  # satellites that agree
    spread: float              # disagreement between them [samples]
    whole_ms: Optional[int] = None   # whole code periods, from the data-bit edges
    bit_votes: int = 0               # satellites whose bit edges agree on whole_ms

    def as_dict(self) -> dict:
        return {"sample": self.sample, "time_s": round(self.time_s, 4),
                "missing_samples": round(self.missing, 2), "satellites": self.sats,
                "spread_samples": round(self.spread, 2), "whole_ms": self.whole_ms,
                "bit_votes": self.bit_votes}


@dataclass
class GapReport:
    fs: float
    gaps: List[Gap]
    prns: List[int]
    probes: int
    duration_s: float
    notes: List[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {"fs": self.fs, "duration_s": self.duration_s, "probes": self.probes,
                "prns": self.prns, "gaps": [g.as_dict() for g in self.gaps],
                "notes": self.notes}


class _Probe:
    """Code phase of a few satellites in a short stretch of the file."""

    def __init__(self, path, fmt, fs, prns, dopplers):
        self.path, self.fmt, self.fs = path, fmt, fs
        self.n = int(round(fs * 1e-3))
        self.prns = list(prns)
        self.dop = dict(dopplers)
        self.codes = {p: np.conj(np.fft.fft(sampled_code(p, fs, self.n))) for p in prns}

    def rows(self, start: int, ms: int) -> Optional[np.ndarray]:
        x = read_iq(self.path, self.fmt, start, ms * self.n, remove_dc=True)
        if len(x) < ms * self.n:
            return None
        return x

    def corr(self, x: np.ndarray, start: int, prn: int) -> np.ndarray:
        """Complex correlation per ms row [ms, n] after Doppler wipe-off."""
        t = (start + np.arange(len(x))) / self.fs
        y = x * np.exp(-2j * np.pi * self.dop[prn] * t).astype(np.complex64)
        y = y.reshape(-1, self.n)
        return np.fft.ifft(np.fft.fft(y, axis=1) * self.codes[prn][None, :], axis=1)

    def measure(self, start: int, ms: int, follow: bool = True) -> dict:
        """{prn: (code phase [samples, interpolated], peak/noise)} at start."""
        x = self.rows(start, ms)
        if x is None:
            return {}
        out = {}
        for p in self.prns:
            c = self.corr(x, start, p)
            pw = np.sum(np.abs(c) ** 2, axis=0)
            k = int(np.argmax(pw))
            ym, y0, yp = pw[k - 1], pw[k], pw[(k + 1) % self.n]
            den = ym - 2 * y0 + yp
            frac = 0.5 * (ym - yp) / den if den < 0 else 0.0
            snr = float(y0 / (np.median(pw) + 1e-30))
            out[p] = ((k + frac) % self.n, snr)
            if follow and ms >= 4 and snr > 6:
                # Doppler from the rotation between ms rows (squared: data bits)
                z = c[:, k]
                r = np.sum((z[1:] * np.conj(z[:-1])) ** 2)
                self.dop[p] += float(np.angle(r)) / 2 / (2 * np.pi * 1e-3)
        return out

    def power_at(self, start: int, ms: int, lags: dict) -> np.ndarray:
        """Summed power over the satellites per ms row at the given lags {prn: [lag…]}."""
        x = self.rows(start, ms)
        if x is None:
            return np.zeros((0, 2))
        acc = None
        for p, ls in lags.items():
            c = self.corr(x, start, p)
            v = np.stack([np.abs(c[:, int(round(l)) % self.n]) ** 2 for l in ls], axis=1)
            v /= np.median(np.abs(c) ** 2) + 1e-30
            acc = v if acc is None else acc + v
        return acc


def _wrap(d: float, n: int) -> float:
    return (d + n / 2) % n - n / 2


def find_gaps(path: str, fmt: str = "int8", fs: float = 4e6, probe_s: float = 0.25,
              probe_ms: int = 20, max_sats: int = 6, min_sats: int = 3, min_snr: float = 6.0,
              tolerance: float = 1.5, start_s: float = 0.1,
              duration_s: Optional[float] = None,
              progress: Optional[Callable[[float], None]] = None,
              report=lambda s: None) -> GapReport:
    """Searches a GPS L1 recording for dropped samples (see module text)."""
    from .acquisition import AcqParams, staged_search
    total = sample_count(path, fmt)
    end = total if duration_s is None else min(total, int((start_s + duration_s) * fs))
    res, _ = staged_search(path, fmt, AcqParams(fs=fs), skip_ms=start_s * 1000,
                           report=report)
    found = sorted(res.found(), key=lambda k: -k.cn0_dbhz)[:max_sats]
    notes: List[str] = []
    if len(found) < min_sats:
        return GapReport(fs, [], [k.prn for k in found], 0, (end / fs),
                         [f"only {len(found)} GPS satellite(s) found – no gap search"])
    pr = _Probe(path, fmt, fs, [k.prn for k in found], {k.prn: k.doppler for k in found})
    n = pr.n
    step = int(round(probe_s * fs))
    pos = int(round(start_s * fs))
    hist = {p: [] for p in pr.prns}          # (sample, unwrapped code phase)
    gaps: List[Gap] = []
    probes = 0
    shift = 0.0                                # total correction for later predictions
    while pos + probe_ms * n <= end:
        m = pr.measure(pos, probe_ms)
        probes += 1
        jumps = {}
        for p, (ph, snr) in m.items():
            h = hist[p]
            if snr < min_snr:
                continue
            if len(h) >= 2:
                (s1, c1), (s2, c2) = h[-2], h[-1]
                pred = c2 + (c2 - c1) * (pos - s2) / (s2 - s1)
            elif h:
                pred = h[-1][1]
            else:
                continue
            d = _wrap(ph - pred, n)
            jumps[p] = d
        vals = np.array(list(jumps.values()))
        big = np.abs(vals) > tolerance
        if big.sum() >= 2:
            # candidates: the same jump in at least two satellites; confirmed by the
            # summed power of all satellites at the old and the new code phase
            med = float(np.median(vals[big]))
            agree = np.abs(vals[big] - med) < tolerance
            if agree.sum() < 2 and big.sum() >= 3:
                for v in vals[big]:
                    a = np.abs(vals[big] - v) < tolerance
                    if a.sum() >= 2:
                        med, agree = float(np.median(vals[big][a])), a
                        break
            if agree.sum() >= 2:
                g = _locate(pr, hist, pos - step, pos, med, n)
                if g is not None:
                    spread = float(np.ptp(vals[big][agree]))
                    frac = (-med) % n
                    whole, votes = _whole_periods(pr, hist, g, frac, n)
                    gap = Gap(g, frac + whole * n, g / fs, int(agree.sum()), spread,
                              whole if votes else None, votes)
                    gaps.append(gap)
                    report(f"  gap at {g / fs:8.3f} s: {gap.missing:8.1f} samples missing "
                           f"({gap.missing / fs * 1e3:.3f} ms, {int(agree.sum())} satellites"
                           + (f", whole ms from the data bits of {votes}" if votes else
                              ", whole ms unknown – assumed 0") + ")")
                    # continue the history with the jump removed
                    for p in hist:
                        hist[p] = [(s, c + med) for s, c in hist[p]]
                    for p in jumps:
                        jumps[p] -= med
        for p, (ph, snr) in m.items():
            if snr < min_snr:
                continue
            h = hist[p]
            if h:
                ph = h[-1][1] + _wrap(ph - h[-1][1], n)
            h.append((pos, ph))
            del h[:-3]
        if progress:
            progress((pos - start_s * fs) / max(1, end - start_s * fs))
        pos += step
    return GapReport(fs, gaps, pr.prns, probes, (end / fs), notes)


def _locate(pr: _Probe, hist: dict, a: int, b: int, jump: float, n: int,
            min_rows: int = 20) -> Optional[int]:
    """Narrows the gap between samples a and b down to 1 ms: in each ms row the
    old or the new code phase is stronger (summed over all satellites). None if
    the new phase does not clearly take over (no gap, only a wrong measurement)."""
    lags = {}
    for p, h in hist.items():
        if len(h) >= 2:
            (s1, c1), (s2, c2) = h[-2], h[-1]
            rate = (c2 - c1) / (s2 - s1)
        elif h:
            s2, c2, rate = h[-1][0], h[-1][1], 0.0
        else:
            continue
        lags[p] = (s2, c2, rate)
    if not lags:
        return None
    start = max(0, a - 10 * n)
    ms = int(round((b - start) / n)) + 40
    mid = start + ms * n / 2
    sel = {p: [c2 + rate * (mid - s2), c2 + rate * (mid - s2) + jump]
           for p, (s2, c2, rate) in lags.items()}
    v = pr.power_at(start, ms, sel)
    if len(v) < 2 * min_rows:
        return None
    new = (v[:, 1] > v[:, 0]).astype(float)
    # switch point: maximises agreement with "old before, new after"
    c_new = np.cumsum(new[::-1])[::-1]                # new rows from i on
    c_old = np.concatenate([[0.0], np.cumsum(1 - new)])[:-1]   # old rows before i
    score = c_new + c_old
    i = int(np.argmax(score))
    if i < min_rows // 2 or len(new) - i < min_rows:
        return None
    if new[i:].mean() < 0.8 or (1 - new[:i]).mean() < 0.8:
        return None
    return start + i * n


def _bit_edge(pr: _Probe, prn: int, start: int, ms: int, n: int,
              chunk: int = 100) -> Optional[float]:
    """Position of the 20-ms data-bit edges of a GPS satellite in file samples
    (modulo 20 code periods), from the sign changes of 1-ms correlations."""
    x = pr.rows(start, 20)
    if x is None:
        return None
    k0 = int(np.argmax(np.sum(np.abs(pr.corr(x, start, prn)) ** 2, axis=0)))
    # rows aligned with the code periods: each row holds exactly one period
    first = start + k0
    x = pr.rows(first, ms)
    if x is None:
        return None
    c = pr.corr(x, first, prn)
    edges = []
    ref = first
    for i0 in range(0, ms, chunk):
        blk = c[i0:i0 + chunk]
        k = int(np.argmax(np.sum(np.abs(blk) ** 2, axis=0)))   # follows the code drift
        z = blk[:, k]
        d = np.real(z[1:] * np.conj(z[:-1]))
        kk = k if k < n // 2 else k - n
        for i in np.nonzero(d < 0)[0] + 1:
            pos = first + (i0 + i) * n + kk                    # file sample of the edge
            edges.append(int(round((pos - ref) / n)) % 20)
    if len(edges) < 10:
        return None
    hist = np.bincount(edges, minlength=20)
    m = int(np.argmax(hist))
    if hist[m] < 0.5 * len(edges):
        return None
    return float((ref + m * n) % (20 * n))


def _whole_periods(pr: _Probe, hist: dict, g: int, frac: float, n: int,
                   span_ms: int = 2000) -> tuple:
    """Number of whole code periods in the gap from the bit edges before and after it:
    the edges move earlier by the missing samples. Returns (whole, votes)."""
    votes = []
    for p, h in hist.items():
        if not h:
            continue
        before = g - (span_ms + 20) * n
        if before < 0:
            continue
        e1 = _bit_edge(pr, p, before, span_ms, n)           # before the gap
        e2 = _bit_edge(pr, p, g + 20 * n, span_ms, n)       # after it
        if e1 is None or e2 is None:
            continue
        diff = (e1 - e2) % (20 * n)
        votes.append(int(round((diff - frac) / n)) % 20)
    if not votes:
        return 0, 0
    vals, cnt = np.unique(votes, return_counts=True)
    k = int(np.argmax(cnt))
    if cnt[k] < max(1, (len(votes) + 1) // 2):
        return 0, 0
    return int(vals[k]), int(cnt[k])
