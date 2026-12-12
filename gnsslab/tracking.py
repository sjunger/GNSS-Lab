"""Stage 2 – Tracking: following satellites continuously.

Acquisition only delivers rough start values (Doppler ±50 Hz, code phase
±0.05 chips). Tracking keeps a local replica of code and carrier for each
satellite synchronised to the received signal – with two control loops:

Code loop (DLL, delay lock loop)
--------------------------------
Three correlators: early (½ chip earlier), prompt, late (½ chip later).
If the replica is aligned, |E| and |L| are equal; the normalised
discriminator (|E|−|L|)/(|E|+|L|) gives the code error in chips.
The DLL is carrier-aided: code Doppler is carrier Doppler / 1540, so the
DLL only has to remove residuals and can therefore be very narrow
(≈1 Hz) and low-noise.

Carrier loop (FLL-assisted PLL with Costas discriminator)
---------------------------------------------------------
* Pull-in: first only an FLL (frequency lock loop). Its discriminator
  compares the phase of two consecutive prompt values; pull-in range
  ±250 Hz at 1 ms – enough for the start values.
* Then a 2nd-order PLL (phase lock loop) with Costas discriminator
  atan(Q/I). It is insensitive to navigation bit changes (180° jumps) but
  has a 180° ambiguity, which is resolved only in stage 3 via the preamble.
  A weak FLL assist keeps the loop stable even with weak signals.

Once the PLL is locked, all signal energy is in I_P (Q_P ≈ 0) and the sign
of I_P shows the navigation bits (50 bit/s = 20 ms).

Measurements
------------
* C/N0 by the moments method (from prompt I/Q, bit-independent)
* PLL lock indicator cos(2Δφ) from Σ|I| and Σ|Q| over 20 ms (1 = perfect)
* For each code period the (fractional) sample at which chip 0 arrives –
  stage 4 forms the pseudoranges from it.
"""

from __future__ import annotations

import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool
from dataclasses import asdict, dataclass
from typing import Dict, List, Optional, Sequence

import numpy as np

from .cacode import ca_code
from .constants import CODE_LEN, F_CHIP, F_L1
from .iq import read_iq, sample_count

# Fields stored per code period (≈1 ms)
FIELDS = ("sample", "ie", "qe", "ip", "qp", "il", "ql", "f_carrier", "f_code",
          "carrier_phase", "e_pll", "e_fll", "e_dll", "cn0", "lock", "mode")

# Operating modes of a channel (field "mode")
MODE_FLL = 0         # pull-in / bit sync: pure frequency control, 1 ms
MODE_PLL = 1         # phase control, coherent integration within a bit
MODE_TEXT = {MODE_FLL: "FLL", MODE_PLL: "PLL"}


# carrier replica from a table: 1024 phase steps (at most 0.18° off, a loss far
# below 0.01 dB) instead of a complex exponential – four times faster, and the
# tracking loops run once per code period for every channel in real time
CARRIER_STEPS = 1024
_CARRIER_TABLE = np.exp(-2j * np.pi * np.arange(CARRIER_STEPS) / CARRIER_STEPS) \
    .astype(np.complex64)


def carrier_replica(phase: np.ndarray) -> np.ndarray:
    """exp(−2πi·phase) for phases in cycles (|phase| < 1000)."""
    k = ((phase + 1024.0) * CARRIER_STEPS + 0.5).astype(np.int64) & (CARRIER_STEPS - 1)
    return _CARRIER_TABLE[k]


@dataclass
class TrackParams:
    """Control loop settings (defaults designed for weak signals)."""
    fs: float = 4e6
    fmt: str = "int8"
    duration: Optional[float] = None   # tracked duration [s]; None = until end of file
    correlator_spacing: float = 1.0    # early–late spacing [chips]
    settle_time: float = 0.25          # wide-band FLL at the beginning [s]
    bn_fll_start: float = 10.0         # FLL bandwidth during pull-in [Hz]
    bn_fll_bitsync: float = 3.0        # FLL bandwidth during bit synchronisation [Hz]
    bitsync_ms: int = 1000             # duration of the bit boundary statistics [ms]
    coh_ms: int = 10                   # coherent integration in PLL mode [ms] (1, 2, 4, 5, 10, 20)
    bn_pll: float = 8.0                # PLL noise bandwidth [Hz]
    bn_fll: float = 1.0                # FLL assist in PLL mode [Hz] (0 = off)
    bn_dll_start: float = 2.0          # DLL bandwidth in the FLL phase [Hz]
    bn_dll: float = 0.5                # DLL bandwidth in PLL mode [Hz]
    cn0_window_ms: int = 200           # window of the C/N0 estimate
    lock_window_ms: int = 100          # window of the lock indicator
    loss_cn0: float = 24.0             # below this C/N0 the signal counts as weak
    loss_lock: float = 0.3             # lock indicator below this counts as weak (PLL mode)
    loss_duration: float = 2.0         # weak for this long -> give up the channel [s]
    bitsync_max_ms: int = 3000         # no bit boundary after this: no signal
    false_lock_ms: int = 200           # averaging window of the false-lock detector
    false_lock_hz: float = 20.0        # correct from this frequency deviation on
    lock_threshold: float = 0.6        # lock indicator from here on "locked"
    block_s: float = 0.25              # read buffer [s]


@dataclass
class ChannelStart:
    """Start values of a channel (from acquisition)."""
    prn: int
    doppler: float                     # measured Doppler [Hz]
    code_start_sample: float           # sample at which a code period begins
    system: str = "gps"                # "gps" or "galileo" (stage 6B)


@dataclass
class Track:
    """Result of a channel: time series per code period plus summary."""
    prn: int
    fs: float
    data: Dict[str, np.ndarray]
    status: str = ""                   # "tracking" or "lost after … s"
    compute_time: float = 0.0
    start: Optional[ChannelStart] = None
    settle_time: float = 0.25
    lock_threshold: float = 0.6
    bit_boundary: Optional[int] = None  # index of the first code period of a bit (mod 20)
    pll_from_s: Optional[float] = None  # time of the switch to PLL mode
    corrections: int = 0               # interventions of the false-lock detector
    k0: int = 0                        # index of the first stored code period (live)
    system: str = "gps"                # "gps" (1 ms periods) or "galileo" (4 ms periods)

    @property
    def name(self) -> str:
        if self.system == "beidou":
            return f"C{self.prn:02d}"
        if self.system == "b1i":
            return f"C{self.prn:02d}i"
        if self.system == "glonass":
            from .glonass import label
            return label(self.prn)
        if self.system == "l5":
            return f"G{self.prn:02d} L5"
        if self.system == "e5a":
            return f"E{self.prn:02d} E5a"
        if self.system == "b2a":
            return f"C{self.prn:02d} B2a"
        return f"E{self.prn:02d}" if self.system == "galileo" else f"PRN {self.prn}"

    def __len__(self):
        return len(self.data["ip"])

    @property
    def t(self) -> np.ndarray:
        """Time of the code start relative to the start of the file [s]."""
        return self.data["sample"] / self.fs

    def prompt(self) -> np.ndarray:
        return self.data["ip"] + 1j * self.data["qp"]

    def summary(self) -> dict:
        d = self.data
        n = len(self)
        if n == 0:
            return {"prn": self.prn, "status": self.status, "duration_s": 0.0}
        t = self.t
        pll = d["mode"] == MODE_PLL
        cn0 = d["cn0"][pll]
        cn0 = cn0[np.isfinite(cn0)]
        lock = d["lock"][pll]
        lock = lock[np.isfinite(lock)]
        f = d["f_carrier"]
        # Doppler rate by linear regression over locked sections
        ok = pll & (np.nan_to_num(d["lock"], nan=0.0) > self.lock_threshold)
        rate = float(np.polyfit(t[ok], f[ok], 1)[0]) if ok.sum() > 500 else None
        return {
            "prn": self.prn, "system": self.system,
            "status": self.status,
            "duration_s": round(float(t[-1] - t[0]), 3),
            "code_periods": n,
            "bit_boundary": self.bit_boundary,
            "pll_from_s": None if self.pll_from_s is None else round(self.pll_from_s, 3),
            "false_lock_corrections": self.corrections,
            "cn0_mean_dbhz": round(float(np.mean(cn0)), 1) if cn0.size else None,
            "lock_fraction": round(float(np.mean(lock > self.lock_threshold)), 3) if lock.size else 0.0,
            "doppler_start_hz": round(float(f[0]), 1),
            "doppler_end_hz": round(float(f[-1]), 1),
            "doppler_rate_hz_s": None if rate is None else round(rate, 3),
            "compute_time_s": round(self.compute_time, 2),
        }


class _Reader:
    """Buffered access to arbitrary sample sections (DC removed per buffer)."""

    def __init__(self, path: str, fmt: str, block: int):
        self.path, self.fmt, self.block = path, fmt, block
        self.total = sample_count(path, fmt)
        self.start = 0
        self.buf = np.zeros(0, dtype=np.complex64)

    def get(self, pos: int, n: int) -> np.ndarray:
        if pos < self.start or pos + n > self.start + self.buf.size:
            cnt = min(self.total - pos, max(self.block, n))
            self.buf = read_iq(self.path, self.fmt, pos, cnt, remove_dc=True)
            self.start = pos
        a = pos - self.start
        return self.buf[a:a + n]


def _cn0_moments(p: np.ndarray, t_coh: float) -> float:
    """C/N0 [dB-Hz] by the moments method from complex prompt values."""
    pw = p.real.astype(np.float64) ** 2 + p.imag.astype(np.float64) ** 2
    m2 = pw.mean()
    m4 = (pw * pw).mean()
    pd = np.sqrt(max(2 * m2 * m2 - m4, 0.0))
    pn = m2 - pd
    if pd <= 0 or pn <= 0:
        return float("nan") if pd <= 0 else 60.0
    return float(10 * np.log10(pd / (pn * t_coh)))


def bit_boundary_from_transitions(hist: np.ndarray) -> Optional[int]:
    """Bit boundary from the histogram of phase reversals (20 positions).

    A navigation bit lasts 20 code periods; a bit change rotates the phase by
    180°. For each position (k mod 20) we count how often
    Re(P_k · conj(P_k−1)) < 0. At the true bit boundary the reversals pile
    up; otherwise (noise) they are spread evenly.
    """
    if hist.sum() == 0:
        return None
    rest = np.delete(hist, int(np.argmax(hist)))
    mean, spread = rest.mean(), rest.std() + 1.0
    if hist.max() < mean + 4 * spread:
        return None
    return int(np.argmax(hist))


class DataLost(Exception):
    """The requested samples are no longer in the buffer (live: computer too slow)."""


class ChannelTracker:
    """A channel as a state machine: processes code periods as long as data is there.

    For files, processing runs once to the end; in live operation
    `advance(end)` is called again and again with the new buffer end. The
    control loops keep their state. With `window_ms` only the most recent
    code periods are stored (bounded memory with unbounded run time); `k0`
    is then the index of the oldest one.

    Sequence per channel: FLL (pull-in) -> FLL + bit boundary search -> PLL
    with coherent integration over coh_ms within one navigation bit.
    """

    FIELDS = FIELDS
    SYSTEM = "gps"
    SYNC_PERIOD = 20                   # code periods per navigation bit
    CODE_LENGTH = CODE_LEN             # chips per code period
    CHIP_RATE = F_CHIP                 # [chips/s]
    CARRIER = F_L1                     # carrier frequency [Hz] (code Doppler aiding)
    SECONDARY: Optional[np.ndarray] = None   # ±1 per code period after the bit start
                                             # (B1I: NH code), None = none

    def _code(self, prn: int) -> np.ndarray:
        return ca_code(prn)

    def __init__(self, source, start: ChannelStart, par: TrackParams,
                 capacity: int = 0, window_ms: Optional[int] = None):
        if self.SYSTEM == "gps" and 20 % par.coh_ms:
            raise ValueError("coh_ms must divide 20 (1, 2, 4, 5, 10, 20)")
        self.start, self.par, self.window_ms = start, par, window_ms
        self.cap = max(capacity, (window_ms or 0) + 10000, 1000)
        self.data = {k: np.full(self.cap, np.nan, dtype=np.float64
                                if k in ("sample", "carrier_phase") else np.float32)
                     for k in self.FIELDS}
        self.k0 = 0                    # index of the oldest stored code period
        self.k = 0                     # number of processed code periods
        self.status = "tracking"
        self.active = True
        self.bit_boundary: Optional[int] = None
        self.pll_from: Optional[float] = None
        self.corrections = 0
        self.compute_time = 0.0
        self._run = self._loop(source)
        next(self._run)

    @property
    def prn(self) -> int:
        return self.start.prn

    def advance(self, end: int) -> None:
        """Processes all code periods that lie completely before sample `end`."""
        if not self.active:
            return
        t = time.time()
        try:
            self._run.send(end)
        except StopIteration:
            self.active = False
        self.compute_time += time.time() - t

    def finish(self, status: Optional[str] = None) -> None:
        if self.active:
            self._run.close()
            self.active = False
        if status:
            self.status = status

    def _boundary(self, hist: np.ndarray) -> Optional[int]:
        return bit_boundary_from_transitions(hist)

    def _make_room(self) -> None:
        """Memory full: in window mode drop the oldest periods, otherwise grow."""
        n = self.k - self.k0
        if self.window_ms:
            drop = n - self.window_ms
            for key, arr in self.data.items():
                arr[:n - drop] = arr[drop:n]
                arr[n - drop:] = np.nan
            self.k0 += drop
        else:
            self.cap *= 2
            for key, arr in self.data.items():
                new = np.full(self.cap, np.nan, dtype=arr.dtype)
                new[:n] = arr[:n]
                self.data[key] = new

    def track(self, copy: bool = True) -> Track:
        """Result so far as a Track (indices relative to k0)."""
        n = self.k - self.k0
        data = {key: (arr[:n].copy() if copy else arr[:n]) for key, arr in self.data.items()}
        bb = None if self.bit_boundary is None else \
            (self.bit_boundary - self.k0) % self.SYNC_PERIOD
        return Track(prn=self.prn, fs=self.par.fs, data=data, status=self.status,
                     compute_time=self.compute_time, start=self.start,
                     settle_time=self.par.settle_time,
                     lock_threshold=self.par.lock_threshold, bit_boundary=bb,
                     pll_from_s=self.pll_from, corrections=self.corrections, k0=self.k0,
                     system=self.SYSTEM)

    def _loop(self, source):  # noqa: C901 – one loop, deliberately in one place
        par, start = self.par, self.start
        fs = par.fs
        end = yield

        # code with margin so that early/late can reach across the period boundary
        margin = 2
        CODE_LEN, F_CHIP, F_L1 = self.CODE_LENGTH, self.CHIP_RATE, self.CARRIER
        sec = self.SECONDARY
        code_ext = self._code(start.prn)[np.arange(-margin, CODE_LEN + margin) % CODE_LEN]
        half = par.correlator_spacing / 2
        out = self.data

        # NCO state
        f_carrier = start.doppler                     # carrier NCO [Hz]
        vel = start.doppler                           # integrator of the carrier loop [Hz]
        f_code = F_CHIP * (1 + f_carrier / F_L1)      # code NCO [chips/s]
        pos = int(np.ceil(start.code_start_sample))
        rem_code = (pos - start.code_start_sample) * f_code / fs   # chips since chip 0
        rem_carrier = 0.0                             # carrier phase [cycles, mod 1]
        carrier_acc = 0.0                             # accumulated whole cycles
        idx_cache = np.arange(int(fs / 1000 * 1.1) + 10, dtype=np.float64)
        a2 = np.sqrt(2.0)
        w0p = par.bn_pll / 0.53

        # operating mode
        mode = MODE_FLL
        hist = np.zeros(self.SYNC_PERIOD)
        bit_boundary = None
        p_prev = None                                 # last 1 ms prompt (FLL phase)
        acc_e = acc_p = acc_l = 0j                    # accumulators (PLL phase)
        acc_d = 0j                                    # Σ P_k·conj(P_k−1) within the blocks
        fl_ms = 0                                     # ms in the false-lock window
        acc_prev = None
        n_acc = 0
        coh = 1
        t_start = start.code_start_sample / fs
        weak_ms = 0
        k = 0

        while True:
            step = f_code / fs
            blk = int(np.ceil((CODE_LEN - rem_code) / step))
            while pos + blk > end:
                end = yield
                if end is None:
                    return
            try:
                x = source.get(pos, blk)
            except DataLost:
                self.status = "lost (data skipped – computer too slow?)"
                return
            if k - self.k0 >= self.cap:
                self._make_room()
            i = k - self.k0
            idx = idx_cache[:blk]
            # wipe off the carrier
            phase = rem_carrier + (f_carrier / fs) * idx
            bb = x * carrier_replica(phase)
            # correlators early / prompt / late
            ph = rem_code + step * idx + margin
            e = complex(bb @ code_ext[(ph + half).astype(np.int64)])
            p = complex(bb @ code_ext[ph.astype(np.int64)])
            l_ = complex(bb @ code_ext[(ph - half).astype(np.int64)])
            if sec is not None and bit_boundary is not None:
                sg = sec[(k - bit_boundary) % self.SYNC_PERIOD]   # wipe the secondary code
                e, p, l_ = e * sg, p * sg, l_ * sg

            t_ms = out["sample"][i] = pos - rem_code / step
            t_run = t_ms / fs - t_start
            out["ie"][i], out["qe"][i] = e.real, e.imag
            out["ip"][i], out["qp"][i] = p.real, p.imag
            out["il"][i], out["ql"][i] = l_.real, l_.imag
            out["f_carrier"][i] = f_carrier
            out["f_code"][i] = f_code
            out["carrier_phase"][i] = carrier_acc + rem_carrier
            out["mode"][i] = mode

            # advance the NCOs
            T1 = blk / fs
            dphi = f_carrier * T1
            carrier_acc += np.floor(rem_carrier + dphi)
            rem_carrier = (rem_carrier + dphi) % 1.0
            rem_code = rem_code + blk * step - CODE_LEN
            pos += blk

            if mode == MODE_FLL:
                # ---- FLL with 1 ms, in parallel statistics of the bit changes ----
                e_fll = 0.0
                if p_prev is not None:
                    cross = p_prev.real * p.imag - p_prev.imag * p.real
                    dot = p_prev.real * p.real + p_prev.imag * p.imag
                    if dot != 0:
                        e_fll = np.arctan(cross / dot) / (2 * np.pi * T1)       # [Hz]
                    if t_run >= par.settle_time and dot < 0:
                        hist[k % self.SYNC_PERIOD] += 1
                p_prev = p
                ae, al = abs(e), abs(l_)
                e_dll = (ae - al) / (ae + al) * (2 - par.correlator_spacing) / 2 if ae + al else 0.0
                bn_fll = par.bn_fll_start if t_run < par.settle_time else par.bn_fll_bitsync
                vel += T1 * (bn_fll / 0.25) * e_fll           # 1st-order FLL: Bn = w0/4
                f_carrier = vel
                f_code = F_CHIP * (1 + vel / F_L1) + 4 * par.bn_dll_start * e_dll
                out["e_fll"][i], out["e_dll"][i] = e_fll, e_dll
                # determine the bit boundary as soon as there are enough statistics
                if t_run >= par.settle_time + par.bitsync_ms / 1000:
                    bit_boundary = self._boundary(hist)
                    if bit_boundary is None and t_run >= par.settle_time + par.bitsync_max_ms / 1000:
                        self.status = f"lost after {t_run:.1f} s (no bit boundary – no signal?)"
                        self.k = k + 1
                        return
                    if bit_boundary is not None:
                        self.bit_boundary = bit_boundary
                        coh = par.coh_ms
                        mode = MODE_PLL
                        self.pll_from = t_run
                        acc_e = acc_p = acc_l = 0j
                        n_acc = 0
            else:
                # ---- PLL: coherent over coh ms, blocks aligned to the bit boundary ----
                if (k - bit_boundary) % coh == 0:
                    acc_e = acc_p = acc_l = 0j
                    n_acc = 0
                elif n_acc > 0:
                    # phase progress from ms to ms within the same bit (no bit change)
                    acc_d += p * p_prev.conjugate()
                p_prev = p
                acc_e += e
                acc_p += p
                acc_l += l_
                n_acc += 1
                if (k + 1 - bit_boundary) % coh == 0 and n_acc == coh:
                    T = coh * T1
                    e_pll = np.arctan(acc_p.imag / acc_p.real) / (2 * np.pi) if acc_p.real else 0.0
                    # FLL assist from consecutive blocks (low noise, but ambiguous at
                    # ±1/(2T) = ±50 Hz – the false-lock detector deals with that)
                    e_fll = 0.0
                    if acc_prev is not None:
                        cross = acc_prev.real * acc_p.imag - acc_prev.imag * acc_p.real
                        dot = acc_prev.real * acc_p.real + acc_prev.imag * acc_p.imag
                        if dot != 0:
                            e_fll = np.arctan(cross / dot) / (2 * np.pi * T)
                    acc_prev = acc_p
                    ae, al = abs(acc_e), abs(acc_l)
                    e_dll = (ae - al) / (ae + al) * (2 - par.correlator_spacing) / 2 if ae + al else 0.0
                    # 2nd-order PLL with FLL assist, 1st-order carrier-aided DLL
                    vel += T * (w0p * w0p * e_pll + (par.bn_fll / 0.25) * e_fll)
                    f_carrier = vel + a2 * w0p * e_pll
                    f_code = F_CHIP * (1 + vel / F_L1) + 4 * par.bn_dll * e_dll
                    # False-lock detector: average the phase steps from ms to ms within
                    # the bits over ~200 ms – unambiguous up to ±500 Hz. If the PLL locks
                    # onto a side maximum (typically ±50 Hz at 10 ms), the frequency jumps back.
                    fl_ms += coh
                    if fl_ms >= par.false_lock_ms:
                        if acc_d != 0:
                            f_error = float(np.angle(acc_d)) / (2 * np.pi * T1)
                            if abs(f_error) > par.false_lock_hz:
                                vel += f_error
                                f_carrier += f_error
                                self.corrections += 1
                        acc_d = 0j
                        fl_ms = 0
                    sl = slice(i + 1 - coh, i + 1)
                    out["e_pll"][sl], out["e_fll"][sl], out["e_dll"][sl] = e_pll, e_fll, e_dll

            # lock indicator (from coherent sums in PLL mode) and C/N0
            lw = par.lock_window_ms
            if (k + 1) % lw == 0 and mode == MODE_PLL and i + 1 >= lw \
                    and out["mode"][i + 1 - lw] == MODE_PLL:
                kk = coh if (coh > 1) else 1
                seg_i = out["ip"][i + 1 - lw:i + 1].reshape(-1, kk).sum(axis=1)
                seg_q = out["qp"][i + 1 - lw:i + 1].reshape(-1, kk).sum(axis=1)
                a = np.abs(seg_i).sum()
                b = np.abs(seg_q).sum()
                out["lock"][i + 1 - lw:i + 1] = (a * a - b * b) / (a * a + b * b)
            cw = par.cn0_window_ms
            if (k + 1) % cw == 0 and i + 1 >= cw:
                seg = out["ip"][i + 1 - cw:i + 1] + 1j * out["qp"][i + 1 - cw:i + 1]
                cn0 = _cn0_moments(seg, 1e-3)
                out["cn0"][i + 1 - cw:i + 1] = cn0
                lock_now = out["lock"][i]
                weak = (not np.isfinite(cn0) or cn0 < par.loss_cn0 or
                        (mode == MODE_PLL and np.isfinite(lock_now)
                         and lock_now < par.loss_lock))
                # Counts weak windows up and good ones down again: on pure noise the
                # C/N0 estimate scatters around the threshold – a single "good" window
                # must therefore not reset the counter completely. Good windows count
                # double: fluctuating real signals (≈ 29 dB-Hz) are kept.
                weak_ms = weak_ms + cw if weak else max(0, weak_ms - 2 * cw)
                if weak_ms >= par.loss_duration * 1000 and t_run > par.settle_time:
                    self.status = f"lost after {t_run:.1f} s"
                    self.k = k + 1
                    return
            k += 1
            self.k = k


def track_channel(path: str, start: ChannelStart, par: TrackParams) -> Track:
    """Tracks one satellite through the recording (one channel)."""
    reader = _Reader(path, par.fmt, int(par.block_s * par.fs))
    end = reader.total
    if par.duration is not None:
        end = min(end, int(start.code_start_sample + par.duration * par.fs))
    n_max = max(0, int((end - start.code_start_sample) / par.fs * 1000) + 5)
    if start.system == "galileo":
        from .galtracking import GalileoTracker
        v = GalileoTracker(reader, start, par, capacity=n_max // 4 + 5)
    elif start.system == "beidou":
        from .bdstracking import BeidouTracker
        v = BeidouTracker(reader, start, par, capacity=n_max // 10 + 5)
    elif start.system == "b1i":
        from .b1itracking import tracker_class
        v = tracker_class(start.prn)(reader, start, par, capacity=n_max)
    elif start.system == "glonass":
        from .glotracking import GlonassTracker
        v = GlonassTracker(reader, start, par, capacity=n_max)
    elif start.system == "l5":
        from .l5tracking import L5Tracker
        v = L5Tracker(reader, start, par, capacity=n_max)
    elif start.system == "e5a":
        from .e5atracking import E5aTracker
        v = E5aTracker(reader, start, par, capacity=n_max)
    elif start.system == "b2a":
        from .b2atracking import B2aTracker
        v = B2aTracker(reader, start, par, capacity=n_max)
    elif start.system == "sbas":
        from .sbas import SbasTracker
        v = SbasTracker(reader, start, par, capacity=n_max)
    else:
        v = ChannelTracker(reader, start, par, capacity=n_max)
    v.advance(end)
    v.finish()
    return v.track(copy=False)


def _track_args(args):
    return track_channel(*args)


def track_all(path: str, starts: Sequence[ChannelStart], par: TrackParams,
              processes: int = 0, progress=None) -> List[Track]:
    """Tracks several channels; in parallel on several CPU cores if processes != 1."""
    if processes == 0:
        processes = min(len(starts), os.cpu_count() or 1)
    tracks = []
    if processes <= 1 or len(starts) <= 1:
        for s in starts:
            tr = track_channel(path, s, par)
            if progress:
                progress(tr)
            tracks.append(tr)
        return tracks
    try:
        with ProcessPoolExecutor(max_workers=processes) as ex:
            for tr in ex.map(_track_args, [(path, s, par) for s in starts]):
                if progress:
                    progress(tr)
                tracks.append(tr)
    except (BrokenProcessPool, OSError):
        # worker processes not available (e.g. restricted environment): continue serially
        done = {(tr.system, tr.prn) for tr in tracks}
        for s in starts:
            if (s.system, s.prn) in done:
                continue
            tr = track_channel(path, s, par)
            if progress:
                progress(tr)
            tracks.append(tr)
    return tracks


def starts_from_acq(acq: dict, prns: Optional[Sequence[int]] = None) -> List[ChannelStart]:
    """Start values from the JSON result of the acquisition (found satellites only)."""
    found = set(acq["found"])
    out = []
    for k in acq["channels"]:
        if (prns is None and k["prn"] in found) or (prns is not None and k["prn"] in prns):
            out.append(ChannelStart(prn=k["prn"], doppler=k["doppler_hz"],
                                    code_start_sample=k["code_start_sample_absolute"],
                                    system=acq.get("params", {}).get("system", "gps")))
    return out


def save(path: str, tracks: Sequence[Track], par: TrackParams, source: str) -> None:
    """Saves all tracks in a compressed .npz file (hand-over to stage 3)."""
    arrays = {}
    for tr in tracks:
        for key, arr in tr.data.items():
            arrays[f"{_key(tr.system, tr.prn)}_{key}"] = arr
    meta = {
        "stage": "tracking", "source": source, "fs": par.fs,
        "params": asdict(par),
        "channels": [dict(tr.summary(),
                          start=asdict(tr.start) if tr.start else None) for tr in tracks],
    }
    np.savez_compressed(path, meta=np.array(json.dumps(meta, ensure_ascii=False)), **arrays)


def _key(system: str, prn: int) -> str:
    if system == "beidou":
        return f"bds{prn}"
    if system == "b1i":
        return f"b1i{prn}"
    return f"gal{prn}" if system == "galileo" else f"prn{prn}"


def load(path: str) -> tuple:
    """Loads saved tracks. Returns (list of Track, metadata)."""
    z = np.load(path, allow_pickle=False)
    meta = json.loads(str(z["meta"]))
    tracks = []
    par = meta.get("params", {})
    for k in meta["channels"]:
        prn = k["prn"]
        system = (k.get("start") or {}).get("system", "gps")
        head = _key(system, prn) + "_"
        data = {f[len(head):]: z[f] for f in z.files if f.startswith(head)}
        st = ChannelStart(**k["start"]) if k.get("start") else None
        tracks.append(Track(prn=prn, fs=meta["fs"], data=data, status=k["status"],
                            compute_time=k.get("compute_time_s", 0.0), start=st,
                            settle_time=par.get("settle_time", 0.25),
                            lock_threshold=par.get("lock_threshold", 0.6),
                            bit_boundary=k.get("bit_boundary"), pll_from_s=k.get("pll_from_s"),
                            corrections=k.get("false_lock_corrections", 0), system=system))
    return tracks, meta
