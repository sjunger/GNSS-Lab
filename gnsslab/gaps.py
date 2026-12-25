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

Besides GPS L1 the bands of their own are supported (find_gaps(band=…)):

* "l5" – the pilots of GPS L5, Galileo E5a and BeiDou B2a. Their secondary
  codes (NH20, CS100, Weil 100) give the whole ms modulo 20 and 100;
* "e5b" – the pilot of Galileo E5b (CS100) and BeiDou B2b. B2b has neither pilot
  nor secondary code and a new symbol every ms: it shows the gap, but not its
  whole ms;
* "l2c" – the CM code of GPS L2C. It is 20 ms long, so one step of the search is
  20 ms instead of 1 ms: the moment is found to 20 ms, the length modulo 20 ms;
* "b3i" – BeiDou B3I. Its data bits run on top of the NH code (GEO: 2-ms bits
  without one): it shows the gap, but not its whole ms;
* "glonass" – the channels of the G1 band, each at its carrier offset. The sign
  changes of the meander give the whole ms modulo 20.

wideband.split(..., gaps=...) inserts zeros at the found places, which restores
the continuous time axis.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, List, Optional

import numpy as np

from .cacode import sampled_code
from .constants import F_CHIP, F_L1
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
    usable: int = 0                 # probes in which at least two satellites were strong enough

    @property
    def checked(self) -> bool:
        """False: without gaps found this says nothing about the recording."""
        return self.probes > 0 and self.usable >= MIN_USABLE * self.probes

    def as_dict(self) -> dict:
        return {"fs": self.fs, "duration_s": self.duration_s, "probes": self.probes,
                "usable": self.usable, "checked": self.checked,
                "prns": self.prns, "gaps": [g.as_dict() for g in self.gaps],
                "notes": self.notes}


@dataclass
class _Sig:
    """One satellite signal with a 1 ms code as the gap search uses it."""
    key: int                                   # satellite id (position.sat_id)
    doppler: float
    code: Callable                             # (fs, n) → code samples of 1 ms
    secondary: Optional[np.ndarray] = None     # pilot: ±1 per ms; None = edges every 20 ms
    offset: float = 0.0                        # carrier offset in the band [Hz]
    cn0: float = 0.0


BANDS = {"gps": ("gps",), "l5": ("l5", "e5a", "b2a"), "glonass": ("glonass",),
         "e5b": ("e5b", "b2b"), "l2c": ("l2c",), "b3i": ("b3i",)}
MIN_USABLE = 0.8                          # share of usable probes for a verdict "no gaps"
PERIOD_MS = {"l2c": 20}                   # code period of the search, 1 ms for the others


def band_of(fc: Optional[float]) -> str:
    """Band of the gap search for a centre frequency ("gps" if unknown)."""
    from . import b3i, e5b, glonass, l2c, l5
    if fc and abs(fc - b3i.F_B3I) < 5e6:
        return "b3i"
    if fc and abs(fc - l2c.F_L2) < 5e6:
        return "l2c"
    if fc and abs(fc - l5.F_L5) < 10e6:
        return "l5"
    if fc and abs(fc - e5b.F_E5B) < 10e6:
        return "e5b"
    if fc and abs(fc - glonass.F_CENTER) < 5e6:
        return "glonass"
    return "gps"


def _signals(path: str, fmt: str, fs: float, band: str, skip_ms: float, fc: Optional[float],
             report) -> List[_Sig]:
    """Search for the satellites of the band at skip_ms."""
    from . import b2a, b2b, b3i, e5a, e5b, glonass, l2c, l5
    from .acquisition import AcqParams, staged_search
    from .position import sat_id
    out = []
    for system in BANDS[band]:
        par = {"gps": AcqParams, "l5": l5.acq_params, "e5a": e5a.acq_params,
               "b2a": b2a.acq_params, "glonass": glonass.acq_params,
               "e5b": e5b.acq_params, "b2b": b2b.acq_params, "l2c": l2c.acq_params,
               "b3i": b3i.acq_params}[system](fs=fs)
        res, _ = staged_search(path, fmt, par, skip_ms=skip_ms, report=report)
        for k in res.found():
            q, sec, off = k.prn, None, 0.0
            if system == "l5":
                code = lambda fs, n, q=q: l5.sampled_code(q, fs, n, comp="Q")
                sec = l5.NH20_SIGN
            elif system == "e5a":
                code = lambda fs, n, q=q: e5a.sampled_code(q, fs, n, comp="Q")
                sec = e5a.secondary_q(q)
            elif system == "b2a":
                code = lambda fs, n, q=q: b2a.sampled_code(q, fs, n, comp="pilot")
                sec = b2a.secondary_pilot(q)
            elif system == "e5b":
                code = lambda fs, n, q=q: e5b.sampled_code(q, fs, n, comp="Q")
                sec = e5b.secondary_q(q)
            elif system == "b2b":
                code = lambda fs, n, q=q: b2b.sampled_code(q, fs, n)
                sec = np.ones(1, np.float32)     # symbols of 1 ms: whole periods, no edges
            elif system == "l2c":
                code = lambda fs, n, q=q: l2c.sampled_code(q, fs, n)
                sec = np.ones(1, np.float32)     # a symbol per CM period, as B2b
            elif system == "b3i":
                code = lambda fs, n, q=q: b3i.sampled_code(q, fs, n)
                sec = np.ones(1, np.float32)     # data bits on NH: whole periods, no edges
            elif system == "glonass":
                code = lambda fs, n: glonass.sampled_code(fs, n)
                off = glonass.offset(q, fc or glonass.F_CENTER)
            else:
                code = lambda fs, n, q=q: sampled_code(q, fs, n)
            out.append(_Sig(sat_id(system, q), k.doppler, code, sec, off, k.cn0_dbhz))
    return out


class _Probe:
    """Code phase of a few satellites in a short stretch of the file."""

    def __init__(self, path, fmt, fs, sigs: List[_Sig], chip_rate: float = F_CHIP,
                 period_ms: int = 1):
        self.path, self.fmt, self.fs = path, fmt, fs
        self.n = int(round(fs * 1e-3 * period_ms))          # one row: a code period
        self.prns = [g.key for g in sigs]
        self.dop = {g.key: g.doppler + g.offset for g in sigs}
        self.secondary = {g.key: g.secondary for g in sigs}
        self.codes = {g.key: np.conj(np.fft.fft(g.code(fs, self.n))) for g in sigs}
        # distance of the points for the peak interpolation: wide peaks (GLONASS at
        # 10 MS/s: 20 samples per chip) need more than the neighbouring samples
        self.d = max(1, int(fs / chip_rate / 8))
        self.align = {g.key: 0 for g in sigs}         # last code phase of the pilots

    def rows(self, start: int, ms: int) -> Optional[np.ndarray]:
        try:
            x = read_iq(self.path, self.fmt, start, ms * self.n, remove_dc=True)
        except ValueError:                               # beyond the end of the file
            return None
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
        pilots = any(s is not None for s in self.secondary.values())
        long = self.rows(start, ms + 1) if pilots else None
        out = {}
        for p in self.prns:
            a = 0
            if self.secondary[p] is None or long is None:
                c = self.corr(x, start, p)
                pw = np.sum(np.abs(c) ** 2, axis=0)
                k = int(np.argmax(pw))
            else:
                # The secondary code changes the sign in about every second period: rows
                # must hold whole periods, else the two halves cancel each other.
                for _ in range(2):
                    a = self.align[p]
                    c = self.corr(long[a:a + ms * self.n], start + a, p)
                    pw = np.sum(np.abs(c) ** 2, axis=0)
                    k = int(np.argmax(pw))
                    if abs(_wrap(k, self.n)) < self.n / 50:
                        break
                    self.align[p] = int(a + k) % self.n
            ym, y0, yp = pw[k - self.d], pw[k], pw[(k + self.d) % self.n]
            den = ym - 2 * y0 + yp
            frac = 0.5 * self.d * (ym - yp) / den if den < 0 else 0.0
            snr = float(y0 / (np.median(pw) + 1e-30))
            out[p] = ((a + k + frac) % self.n, snr)
            if follow and ms >= 4 and snr > 6:
                # Doppler from the rotation between ms rows (squared: data bits)
                z = c[:, k]
                r = np.sum((z[1:] * np.conj(z[:-1])) ** 2)
                self.dop[p] += float(np.angle(r)) / 2 / (2 * np.pi * self.n / self.fs)
        return out

    def power_at(self, start: int, ms: int, lags: dict) -> np.ndarray:
        """Summed power over the satellites per ms row at the given lags
        {prn: [(lag at start, drift in samples per sample), …]}. The lag follows
        the drift: on L5 the code moves by several chips in a quarter of a second."""
        x = self.rows(start, ms + 1)
        if x is None:
            return np.zeros((0, 2))
        rows = np.arange(ms)
        acc = None
        for p, ls in lags.items():
            v = []
            c = None
            for l0, rate in ls:
                l = l0 + rate * self.n * rows
                a = 0
                if self.secondary[p] is not None:    # whole periods, see measure()
                    a = int(round(l[ms // 2])) % self.n
                    c = None
                if c is None:
                    c = self.corr(x[a:a + ms * self.n], start + a, p)
                    noise = np.median(np.abs(c) ** 2) + 1e-30
                col = np.round(l - a).astype(int) % self.n
                v.append(np.abs(c[rows, col]) ** 2 / noise)
            v = np.stack(v, axis=1)
            acc = v if acc is None else acc + v
        return acc


def _wrap(d: float, n: int) -> float:
    return (d + n / 2) % n - n / 2


def find_gaps(path: str, fmt: str = "int8", fs: float = 4e6, probe_s: float = 0.25,
              probe_ms: int = 20, max_sats: int = 6, min_sats: int = 3, min_snr: Optional[float] = None,
              tolerance: Optional[float] = None, start_s: float = 0.1,
              duration_s: Optional[float] = None, band: str = "gps",
              fc: Optional[float] = None,
              progress: Optional[Callable[[float], None]] = None,
              report=lambda s: None) -> GapReport:
    """Searches a recording for dropped samples (see module text). band: "gps"
    (GPS L1), "l5", "e5b", "l2c", "b3i" or "glonass"; fc: centre frequency, for the GLONASS channels."""
    if band == "gps" and fc and abs(fc - F_L1) > 1e6:
        raise ValueError(f"centre {fc / 1e6:.3f} MHz: GPS L1 is not in the middle of this "
                         "recording – take the L1 band out first (gnsslab split; it searches "
                         "for gaps too)")
    total = sample_count(path, fmt)
    end = total if duration_s is None else min(total, int((start_s + duration_s) * fs))
    if band not in BANDS:
        raise ValueError(f"unknown band {band!r} (gps, l5, e5b, l2c, b3i, glonass)")
    chip = {"gps": F_CHIP, "l5": 10.23e6, "e5b": 10.23e6, "glonass": 0.511e6,
            "l2c": F_CHIP, "b3i": 10.23e6}[band]
    period_ms = PERIOD_MS.get(band, 1)
    probe_ms = max(5, probe_ms // period_ms)     # from here on in code periods
    if tolerance is None:                        # jumps agree within 3/8 chip, ≥ 1.5 samples
        tolerance = max(1.5, 0.375 * fs / chip)
    if min_snr is None:                          # peak / median; noise alone stays below 3
        min_snr = 6.0 if band == "gps" else 3.5
    found = sorted(_signals(path, fmt, fs, band, start_s * 1000, fc, report),
                   key=lambda k: -k.cn0)[:max_sats]
    notes: List[str] = []
    if len(found) < min_sats:
        return GapReport(fs, [], [k.key for k in found], 0, (end / fs),
                         [f"only {len(found)} satellite(s) found – no gap search"])
    pr = _Probe(path, fmt, fs, found, chip, period_ms)
    n = pr.n
    step = max(1, int(round(probe_s * fs / n))) * n       # whole code periods
    pos = int(round(start_s * fs))
    hist = {p: [] for p in pr.prns}          # (sample, unwrapped code phase)
    gaps: List[Gap] = []
    probes = usable = 0
    shift = 0.0                                # total correction for later predictions
    while pos + probe_ms * n <= end:
        m = pr.measure(pos, probe_ms)
        probes += 1
        usable += sum(snr >= min_snr for _, snr in m.values()) >= 2
        jumps = {}
        for p, (ph, snr) in m.items():
            h = hist[p]
            if snr < min_snr:
                continue
            if len(h) < 2:
                # Only from the second probe on is the drift of the code known: at
                # 20 MS/s it moves by ~10 samples per probe, the same in satellites
                # of similar Doppler – taken for a gap, again at every probe after
                # (recording of 18 December 2026: a "gap" of 20 ms every 0.25 s)
                continue
            (s1, c1), (s2, c2) = h[-2], h[-1]
            pred = c2 + (c2 - c1) * (pos - s2) / (s2 - s1)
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
                           + (f", whole ms from the bit or secondary-code edges of {votes}" if votes else
                              ", length modulo 20 ms" if period_ms > 1 else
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
    rep = GapReport(fs, gaps, pr.prns, probes, (end / fs), notes, usable)
    if not rep.checked:
        notes.append(f"signals too weak: only {usable} of {probes} probes usable – gaps may "
                     "have been missed")
    return rep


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
    sel = {p: [(c2 + rate * (start - s2), rate), (c2 + rate * (start - s2) + jump, rate)]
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


def _secondary_start(pr: _Probe, prn: int, start: int, ms: int, n: int) -> Optional[float]:
    """Start of the secondary code of a pilot in file samples (modulo its length),
    from the sign changes between 1-ms correlations."""
    sec = pr.secondary[prn]
    x = pr.rows(start, 20)
    if x is None:
        return None
    k0 = int(np.argmax(np.sum(np.abs(pr.corr(x, start, prn)) ** 2, axis=0)))
    first = start + k0
    x = pr.rows(first, ms)
    if x is None:
        return None
    c = pr.corr(x, first, prn)
    z = np.empty(ms, complex)
    for i0 in range(0, ms, 100):                     # follows the code drift
        blk = c[i0:i0 + 100]
        z[i0:i0 + 100] = blk[:, int(np.argmax(np.sum(np.abs(blk) ** 2, axis=0)))]
    d = np.real(z[1:] * np.conj(z[:-1]))
    L = len(sec)
    fold = np.bincount(np.arange(len(d)) % L, weights=d, minlength=L)
    want = sec * np.roll(sec, -1)                    # change from chip i to chip i + 1
    score = np.array([np.dot(np.roll(want, k), fold) for k in range(L)])
    k = int(np.argmax(score))                        # chip 0 in row k
    rest = np.delete(score, k)
    if score[k] < 1.3 * max(rest.max(), 0.0) or score[k] <= 0:
        return None
    return float((first + k * n) % (L * n))


def _whole_periods(pr: _Probe, hist: dict, g: int, frac: float, n: int,
                   span_ms: int = 2000) -> tuple:
    """Number of whole code periods in the gap from the bit edges before and after it:
    the edges move earlier by the missing samples. Returns (whole, votes)."""
    votes = []                                   # (whole periods, modulo)
    span_ms = min(span_ms, int(g // n) - 30)     # a gap near the start: what there is
    if span_ms < 200:
        return 0, 0
    for p, h in hist.items():
        if not h:
            continue
        sec = pr.secondary[p]
        if sec is not None and len(sec) < 2:
            continue                             # B2b: nothing marks the ms
        edge, mod = (_bit_edge, 20) if sec is None else (_secondary_start, len(sec))
        e1 = edge(pr, p, g - (span_ms + 20) * n, span_ms, n)          # before the gap
        e2 = edge(pr, p, g + 20 * n, span_ms, n)                      # after it
        if e1 is None or e2 is None:
            continue
        diff = (e1 - e2) % (mod * n)
        votes.append((int(round((diff - frac) / n)) % mod, mod))
    if not votes:
        return 0, 0
    # the smallest number that most satellites agree on
    cnt = [sum(w % m == v for v, m in votes) for w in range(max(m for _, m in votes))]
    k = int(np.argmax(cnt))
    if cnt[k] < max(1, (len(votes) + 1) // 2):
        return 0, 0
    return k, int(cnt[k])
