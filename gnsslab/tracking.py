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
from dataclasses import asdict, dataclass, replace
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


def carrier(phase: float, per_sample: float, n: int) -> np.ndarray:
    """exp(−2πi·(phase + per_sample·k)) for k = 0 … n−1, in cycles: the product of a coarse
    and a fine table, much cheaper than an exponential for every sample."""
    m = 80 if n < 8000 else 160
    fine = np.exp(-2j * np.pi * per_sample * np.arange(m)).astype(np.complex64)
    coarse = np.exp(-2j * np.pi * (phase + per_sample * m * np.arange(-(-n // m))))
    return (coarse.astype(np.complex64)[:, None] * fine).reshape(-1)[:n]


class CodeReplica:
    """Code replicas of a channel, used again as long as the code phase hardly changes.

    From one period to the next the code phase moves by |Doppler|/f_carrier·period, some 1/1000
    of a chip. Making the replicas is half of the computing of a channel, so they are kept
    while they are at most `limit` chips off. The offset is known: `get` returns it, and the
    loop adds it to the output of the code discriminator. New ones are made ahead of the
    motion, so that the offset goes from one side to the other."""

    LIMIT = 1 / 128            # chips (2.3 m at 1.023 Mchip/s)
    LIMIT_FAST = 1 / 32        # codes of 5 and 10 Mchip/s (0.9 m at 10.23 Mchip/s)
    MAX_AGE = 16               # periods

    def __init__(self, length: float, make, limit: float = LIMIT):
        """length: chips per period; make(phase in chips at every sample) → list of replicas"""
        self.length, self.make, self.limit = length, make, limit
        self.rows: list = []
        self.n = self.age = 0
        self.rem = self.step = 0.0

    def get(self, rem: float, step: float, n: int) -> tuple:
        """Replicas of n samples (or a few more) for the code phase rem + step·k, and how far they
        are ahead of it in the middle of the period [chips]."""
        half = n / 2
        off = self.rem - rem + (self.step - step) * half
        if n > self.n or abs(off) > self.limit * 1.001 or self.age >= self.MAX_AGE:
            drift = round(self.length / step) * step - self.length      # per period
            uses = min(self.MAX_AGE, int(2 * self.limit / max(abs(drift), 1e-9)) + 1)
            off = drift * (uses - 1) / 2             # in the middle of its time: no offset
            self.rem, self.step, self.n, self.age = rem + off, step, n + 1, 0
            self.rows = self.make(self.rem + step * np.arange(self.n, dtype=np.float64))
        self.age += 1
        return self.rows, off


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
    pilot: bool = True                 # follow the data-free pilot where there is one (E5b-Q)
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
    pilot_from_s: Optional[float] = None  # time since which the pilot is followed (E5b-Q)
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
        if self.system == "g2":
            from .glonass import label
            return label(self.prn) + " G2"
        if self.system == "l5":
            return f"G{self.prn:02d} L5"
        if self.system == "l2c":
            return f"G{self.prn:02d} L2C"
        if self.system == "e5a":
            return f"E{self.prn:02d} E5a"
        if self.system == "b2a":
            return f"C{self.prn:02d} B2a"
        if self.system == "e5b":
            return f"E{self.prn:02d} E5b"
        if self.system == "b2b":
            return f"C{self.prn:02d} B2b"
        if self.system == "b3i":
            return f"C{self.prn:02d} B3I"
        if self.system == "e6":
            return f"E{self.prn:02d} E6"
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
            "pilot_from_s": None if self.pilot_from_s is None else round(self.pilot_from_s, 3),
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


def _cn0_pilot(blocks: np.ndarray, powers: np.ndarray, coh: int) -> float:
    """C/N0 [dB-Hz] of the pilot from its sums over coh periods of 1 ms.

    blocks: the sums, powers: Σ|p|² of the same 1-ms prompts. The amplitude is the
    mean of the real parts (signs are known, so noise averages out instead of adding
    up), the noise the scatter within the blocks. Both must come from the same
    component: with a strong signal a few per cent of difference in power between
    data and pilot are more than the noise."""
    a = float(blocks.real.mean()) / coh
    noise = float(np.mean(powers - np.abs(blocks) ** 2 / coh)) / (coh - 1)
    if a <= 0 or noise <= 0:
        return 0.0
    return float(10 * np.log10(a * a / noise * 1000.0))


PILOT_SYNC_MS = 200            # prompts for the search of the pilot's secondary code
PILOT_SYNC_HZ = (0.0, -25.0, 25.0, -50.0, 50.0, -75.0, 75.0)   # tried around the loop's frequency
PILOT_STEP_MS = 5              # partial sums of the false-lock detector on the pilot


def pilot_sync(p: np.ndarray, first: int, sec: np.ndarray, symbol: int, coh: int,
               nco: Optional[np.ndarray] = None, around=(0.0,)) -> Optional[tuple]:
    """Start of the secondary code of a pilot and its frequency from 1-ms prompts.

    p: prompts, p[0] at code period `first` counted from a symbol start. The
    secondary starts with a symbol, so only every symbol-th shift is tried
    (symbol = 1: all of them, when the symbol boundary is not known yet), each
    with PILOT_SYNC_HZ about every frequency in `around`. The sums over coh ms
    are added up as powers. Noise alone gives about 1 times the power of the
    prompts, a signal of 28 dB-Hz 8 times.
    nco: phase of the carrier NCO [cycles] at each prompt against a constant
    frequency; it takes the wandering of the noisy loop out again.
    Returns (start relative to the symbol start, sign against the NCO at the end,
    frequency [Hz] against that constant one) or None."""
    k = first + np.arange(p.size)
    shifts = np.arange(0, sec.size, symbol)
    found = _best_row(p * sec[(k[None, :] - shifts[:, None]) % sec.size], coh, nco, around)
    return None if found is None else (int(shifts[found[0]]),) + found[1:]


def pilot_position(p: np.ndarray, symbol: int, coh: int, nco: Optional[np.ndarray] = None,
                   around=(0.0,)) -> Optional[tuple]:
    """The same for a long pilot code without a secondary code (L2 CL): p holds the
    1-ms prompts [ms, position], position j being the pilot advanced by j symbols.
    The start returned is therefore −j symbols."""
    found = _best_row(p.T, coh, nco, around)
    return None if found is None else (-symbol * found[0],) + found[1:]


def _best_row(wiped: np.ndarray, coh: int, nco: Optional[np.ndarray], around) -> Optional[tuple]:
    """(row, sign at the end, frequency) of the row [row, ms] that holds a steady carrier."""
    raw = wiped
    total = np.sum(np.abs(raw) ** 2, axis=1)
    if not np.all(total > 0):
        return None
    if nco is not None:
        wiped = raw * np.exp(2j * np.pi * nco)
    n_rows, t = len(raw), np.arange(raw.shape[1]) * 1e-3
    best = (0.0, 0, 0.0)
    for f in (c + d for c in around for d in PILOT_SYNC_HZ):
        s = (wiped * np.exp(-2j * np.pi * f * t)).reshape(n_rows, -1, coh).sum(axis=2)
        m = np.sum(np.abs(s) ** 2, axis=1) / total
        j = int(np.argmax(m))
        best = max(best, (float(m[j]), j, f))
    if best[0] < 4.0:
        return None
    grid = best[2] + np.arange(-15.0, 15.25, 0.5)
    df = float(grid[np.argmax(np.abs(np.exp(-2j * np.pi * np.outer(grid, t)) @ wiped[best[1]]))])
    last = raw[best[1]][-coh:].sum()
    return best[1], 1.0 if last.real >= 0 else -1.0, df


def symbol_sums(track, n: int) -> tuple:
    """Soft symbols of n code periods each (sum of the prompt I) from the PLL part of a
    track, and the index of the first period of each."""
    ip = np.asarray(track.data["ip"], dtype=np.float64)
    mode = np.asarray(track.data["mode"])
    if track.bit_boundary is None:
        return np.zeros(0), np.zeros(0, dtype=np.int64)
    a = track.bit_boundary
    m = max(0, (len(ip) - a) // n)
    first = a + n * np.arange(m)
    sym = ip[a:a + m * n].reshape(m, n).sum(axis=1)
    good = (mode[a:a + m * n].reshape(m, n) == MODE_PLL).all(axis=1) & np.isfinite(sym)
    return sym[good], first[good]


def next_block(track, known, length: int, n: int, lead: int = 0):
    """Live: blocks (pages, frames) of `length` code periods follow each other without a break, so the
    newest known one (known: their first periods, with k0) says where the next begins. The part of
    the track with the newest complete one, `lead` periods before it included; [] while
    none is complete; None when it cannot be cut out (then the whole track is searched)."""
    last, k0 = max(known), getattr(track, "k0", 0)
    count = (len(track.data["ip"]) + k0 - last) // length - 1
    if count < 1:
        return []
    begin = last + count * length - k0
    a = begin - lead
    if a < 0 or track.bit_boundary is None or (begin - track.bit_boundary) % n:
        return None
    return replace(track, bit_boundary=0, k0=k0 + a, data={
        k: track.data[k][a:begin + length] for k in ("ip", "mode", "sample")})


def _against_constant(buf: List[tuple]) -> tuple:
    """(prompts, NCO phase against a constant frequency [cycles], that frequency [Hz])
    from 1-ms pairs (prompt, NCO phase)."""
    z, nco = (np.array(c) for c in zip(*buf))
    f_ref = (nco[-1] - nco[0]) / (len(buf) - 1) * 1000.0
    return z, nco - nco[0] - f_ref * np.arange(nco.size) * 1e-3, f_ref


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

    PILOT_COH = 20                     # coherent integration with the pilot [ms]
    PILOT_TURN = -1j                   # turns the pilot (+90° to the data) onto the I axis

    def _code(self, prn: int) -> np.ndarray:
        return ca_code(prn)

    def _pilot(self, prn: int) -> Optional[tuple]:
        """(code ±1, secondary code ±1) of a pilot in quadrature to the data (+90°),
        or None. Its secondary code starts together with a data symbol."""
        return None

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
        self.pilot_from: Optional[float] = None   # time since which the pilot is followed
        self.pilot_start: Optional[int] = None    # code period at which the pilot begins, while followed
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

    def _segments(self, prn: int) -> Optional[np.ndarray]:
        """Codes longer than 1 ms: one row per ms [rows, CODE_LENGTH + 4] (L2C), else None."""
        return None

    def _pilot_segments(self, prn: int) -> Optional[np.ndarray]:
        """The same for a pilot without a secondary code (L2 CL)."""
        return None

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
                     pll_from_s=self.pll_from, pilot_from_s=self.pilot_from,
                     corrections=self.corrections, k0=self.k0,
                     system=self.SYSTEM)

    def _loop(self, source):  # noqa: C901 – one loop, deliberately in one place
        par, start = self.par, self.start
        fs = par.fs
        end = yield

        # code with margin so that early/late can reach across the period boundary
        margin = 2
        CODE_LEN, F_CHIP, F_L1 = self.CODE_LENGTH, self.CHIP_RATE, self.CARRIER
        sec = self.SECONDARY
        rows = self._segments(start.prn)              # L2C: another piece of the code every ms
        half = par.correlator_spacing / 2
        out = self.data

        # Replicas early, prompt, late of the data and of the pilot component, used again while
        # the code phase hardly moves. L2C has another piece of the code in every period: there
        # only the slot of every sample is kept.
        shifts = (margin + half, margin, margin - half)
        if rows is None:
            comps = [self._code(start.prn)]
            if par.pilot and self._pilot(start.prn) is not None:
                comps.append(self._pilot(start.prn)[0])
            around_code = np.arange(-margin, CODE_LEN + margin) % CODE_LEN
            comps = [c[around_code].astype(np.complex64) for c in comps]

            def make(ph):
                ix = [(ph + o).astype(np.int64) for o in shifts]
                return [c[j] for c in comps for j in ix]
        else:
            rows = rows.astype(np.complex64)

            def make(ph):
                return [(ph + o).astype(np.int64) for o in shifts]
        replica = CodeReplica(CODE_LEN, make,
                              CodeReplica.LIMIT_FAST if F_CHIP > 3e6 else CodeReplica.LIMIT)
        code_off, acc_off = 0.0, 0.0                  # replica ahead of the code NCO [chips]

        # NCO state
        f_carrier = start.doppler                     # carrier NCO [Hz]
        vel = start.doppler                           # integrator of the carrier loop [Hz]
        f_code = F_CHIP * (1 + f_carrier / F_L1)      # code NCO [chips/s]
        pos = int(np.ceil(start.code_start_sample))
        rem_code = (pos - start.code_start_sample) * f_code / fs   # chips since chip 0
        rem_carrier = 0.0                             # carrier phase [cycles, mod 1]
        carrier_acc = 0.0                             # accumulated whole cycles
        a2 = np.sqrt(2.0)
        w0p = par.bn_pll / 0.53

        # pilot (None: the loops work on the data component alone)
        pilot = self._pilot(start.prn) if par.pilot else None
        q_rows = self._pilot_segments(start.prn) if par.pilot else None
        if q_rows is not None:
            pilot = (q_rows, None)
        begin_pilot = None                            # set when a search has found it
        q_start = None                                # code period at which its secondary starts
        q_buf: List[tuple] = []                       # (1-ms prompt, NCO phase) until then
        q_sign, q_weak = 1.0, 0
        q_blocks: List[tuple] = []                    # (sum, Σ|p|²) over PILOT_COH, newest last
        cq, sym = self.PILOT_COH, self.SYNC_PERIOD
        if q_rows is not None:
            # every possible position of the pilot: rows[k mod 20] of [20, positions, slots]
            q_all = q_rows.reshape(-1, sym, q_rows.shape[1]).swapaxes(0, 1)
        elif pilot is not None:
            q_sec = np.asarray(pilot[1], dtype=np.float64)
        qp = 0j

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
            # wipe off the carrier
            bb = x * carrier(rem_carrier, f_carrier / fs, blk)
            # correlators early / prompt / late
            reps, code_off = replica.get(rem_code, step, blk)
            if rows is None:
                c_e, c_p, c_l = reps[:3]
            else:
                ix_e, ix_p, ix_l = (j[:blk] for j in reps)
                code_ext = rows[k % len(rows)]
                c_e, c_p, c_l = code_ext[ix_e], code_ext[ix_p], code_ext[ix_l]
            e = complex(np.dot(bb, c_e[:blk]))
            p = complex(np.dot(bb, c_p[:blk]))
            l_ = complex(np.dot(bb, c_l[:blk]))
            if pilot is not None:                             # turned by −90° onto the data
                if q_start is None and q_rows is not None:
                    slots = np.bincount(ix_p, bb.real, q_rows.shape[1]) \
                        + 1j * np.bincount(ix_p, bb.imag, q_rows.shape[1])
                    # all positions; after each symbol they have moved on by one
                    qp = self.PILOT_TURN * np.roll(q_all[k % sym] @ slots, -(k // sym))
                elif q_start is None:
                    qp = self.PILOT_TURN * complex(np.dot(bb, reps[4][:blk]))
                else:
                    turn = self.PILOT_TURN * q_sign
                    if q_rows is None:
                        turn *= q_sec[(k - q_start) % q_sec.size]
                    else:
                        q_ext = q_rows[(k - q_start) % len(q_rows)].astype(np.complex64)
                        reps = [None] * 3 + [q_ext[ix_e], q_ext[ix_p], q_ext[ix_l]]
                    qe, qp, ql = (turn * complex(np.dot(bb, c[:blk])) for c in reps[3:])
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
                e_dll += code_off
                bn_fll = par.bn_fll_start if t_run < par.settle_time else par.bn_fll_bitsync
                vel += T1 * (bn_fll / 0.25) * e_fll           # 1st-order FLL: Bn = w0/4
                f_carrier = vel
                f_code = F_CHIP * (1 + vel / F_L1) + 4 * par.bn_dll_start * e_dll
                out["e_fll"][i], out["e_dll"][i] = e_fll, e_dll
                if pilot is not None:
                    # Look for the pilot right away, over all starts of its secondary code:
                    # it gives the symbol boundary and the frequency as well. When weak, the
                    # FLL wanders off and the sign changes give a wrong boundary.
                    q_buf.append((qp, out["carrier_phase"][i] + 0.5 * dphi))
                    if len(q_buf) == PILOT_SYNC_MS:
                        z, nco, f_ref = _against_constant(q_buf)
                        around = (0.0, start.doppler - f_ref)
                        found = pilot_sync(z, k + 1 - len(q_buf), q_sec, 1, cq, nco, around) \
                            if q_rows is None else pilot_position(z, sym, cq, nco, around)
                        q_buf = []
                        if found is not None:
                            bit_boundary = self.bit_boundary = found[0] % sym
                            coh, mode = par.coh_ms, MODE_PLL
                            self.pll_from = t_run
                            begin_pilot = found[0]
                # determine the bit boundary as soon as there are enough statistics
                if mode == MODE_FLL and t_run >= par.settle_time + par.bitsync_ms / 1000:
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
                        if pilot is not None:
                            weak_ms = 0               # the search of the pilot gets its time
                            q_buf = []
                        acc_e = acc_p = acc_l = 0j
                        n_acc = 0
            elif q_start is not None:
                # ---- PLL on the pilot: no data changes its sign, so the phase is known over
                # the full circle and the blocks may be longer than a symbol. The data symbols
                # join in with the sign the pilot phase gives them.
                if (k - bit_boundary) % cq == 0:
                    acc_e = acc_p = acc_l = 0j
                    n_acc, symbols, q_pow = 0, [], 0.0
                    acc_off = 0.0
                    s_e = s_p = s_l = 0j
                if (k - bit_boundary) % PILOT_STEP_MS == 0:
                    q_step = 0j
                q_step += qp
                if (k + 1 - bit_boundary) % PILOT_STEP_MS == 0:
                    if q_prev is not None:
                        acc_d += q_step * q_prev.conjugate()
                    q_prev = q_step
                acc_e, acc_p, acc_l = acc_e + qe, acc_p + qp, acc_l + ql
                q_pow += abs(qp) ** 2
                acc_off += code_off
                n_acc += 1
                if n_acc and (k - bit_boundary) % sym == 0:
                    s_e = s_p = s_l = 0j
                s_e, s_p, s_l = s_e + e, s_p + p, s_l + l_
                if (k + 1 - bit_boundary) % sym == 0:
                    symbols.append((s_e, s_p, s_l))
                if (k + 1 - bit_boundary) % cq == 0 and n_acc == cq:
                    T = cq * T1
                    q_blocks = q_blocks[-49:] + [(acc_p, q_pow)]
                    ref = acc_p.conjugate()
                    for a_, b_, c_ in symbols:
                        g = 1.0 if (b_ * ref).real >= 0 else -1.0
                        acc_e, acc_p, acc_l = acc_e + g * a_, acc_p + g * b_, acc_l + g * c_
                    e_pll = float(np.angle(acc_p)) / (2 * np.pi)
                    e_fll = float(np.angle(acc_p * acc_prev.conjugate())) / (2 * np.pi * T) \
                        if acc_prev is not None else 0.0
                    acc_prev = acc_p
                    ae, al = abs(acc_e), abs(acc_l)
                    e_dll = (ae - al) / (ae + al) * (2 - par.correlator_spacing) / 2 if ae + al else 0.0
                    e_dll += acc_off / cq
                    vel += T * (w0p * w0p * e_pll + (par.bn_fll / 0.25) * e_fll)
                    f_carrier = vel + a2 * w0p * e_pll
                    bn_dll = par.bn_dll_start if t_run < par.settle_time else par.bn_dll
                    f_code = F_CHIP * (1 + vel / F_L1) + 4 * bn_dll * e_dll
                    fl_ms += cq
                    if fl_ms >= par.false_lock_ms:
                        # steps of 5 ms: unambiguous up to ±100 Hz, and about 6 times less
                        # noise than from ms to ms (28 dB-Hz: 3 instead of 19 Hz)
                        f_error = float(np.angle(acc_d)) / (2 * np.pi * T1 * PILOT_STEP_MS)
                        if abs(f_error) > par.false_lock_hz:
                            vel += f_error
                            f_carrier += f_error
                            self.corrections += 1
                        acc_d = 0j
                        fl_ms = 0
                    sl = slice(max(0, i + 1 - cq), i + 1)
                    out["e_pll"][sl], out["e_fll"][sl], out["e_dll"][sl] = e_pll, e_fll, e_dll
            else:
                # ---- PLL: coherent over coh ms, blocks aligned to the bit boundary ----
                if (k - bit_boundary) % coh == 0:
                    acc_e = acc_p = acc_l = 0j
                    acc_off = 0.0
                    n_acc = 0
                elif n_acc > 0:
                    # phase progress from ms to ms within the same bit (no bit change)
                    acc_d += p * p_prev.conjugate()
                p_prev = p
                acc_e += e
                acc_p += p
                acc_l += l_
                acc_off += code_off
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
                    e_dll += acc_off / coh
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

                if pilot is not None:
                    if q_buf or (k - bit_boundary) % cq == 0:
                        # NCO phase in the middle of this period
                        q_buf.append((qp, out["carrier_phase"][i] + 0.5 * dphi))
                    if len(q_buf) == PILOT_SYNC_MS:
                        z, nco, f_ref = _against_constant(q_buf)
                        found = pilot_sync(z, k + 1 - len(q_buf) - bit_boundary,
                                           q_sec, sym, cq, nco) \
                            if q_rows is None else pilot_position(z, sym, cq, nco)
                        q_buf = []
                        if found is not None:
                            begin_pilot = bit_boundary + found[0]
            if begin_pilot is not None:               # from the next code period on
                q_start, q_sign, begin_pilot = begin_pilot, found[1], None
                self.pilot_start = q_start
                vel = f_carrier = f_ref + found[2]
                f_code = F_CHIP * (1 + vel / F_L1)
                weak_ms = 0
                q_blocks, q_weak, acc_prev = [], 0, None
                acc_d, fl_ms, n_acc = 0j, 0, 0
                q_prev, q_step, q_pow = None, 0j, 0.0
                symbols, s_e, s_p, s_l = [], 0j, 0j, 0j
                if self.pilot_from is None:
                    self.pilot_from = t_run

            # lock indicator (from coherent sums in PLL mode) and C/N0
            lw = par.lock_window_ms
            if q_start is not None:
                if (k + 1) % lw == 0 and i + 1 >= lw and len(q_blocks) * cq >= lw:
                    b = np.array([c for c, _ in q_blocks[-(lw // cq):]])
                    a, b = float(b.real.sum()), float(np.abs(b.imag).sum())
                    if a * a + b * b > 0.0:         # zeros: signal dropped behind real time
                        q = a * a + b * b
                        out["lock"][i + 1 - lw:i + 1] = (a * abs(a) - b * b) / q if q else np.nan
            elif (k + 1) % lw == 0 and mode == MODE_PLL and i + 1 >= lw \
                    and out["mode"][i + 1 - lw] == MODE_PLL:
                kk = coh if (coh > 1) else 1
                seg_i = out["ip"][i + 1 - lw:i + 1].reshape(-1, kk).sum(axis=1)
                seg_q = out["qp"][i + 1 - lw:i + 1].reshape(-1, kk).sum(axis=1)
                a = np.abs(seg_i).sum()
                b = np.abs(seg_q).sum()
                q = a * a + b * b                      # 0 while samples are missing: no value
                out["lock"][i + 1 - lw:i + 1] = (a * a - b * b) / q if q else np.nan
            cw = par.cn0_window_ms
            if (k + 1) % cw == 0 and i + 1 >= cw:
                seg = out["ip"][i + 1 - cw:i + 1] + 1j * out["qp"][i + 1 - cw:i + 1]
                if q_start is not None and len(q_blocks) * cq >= cw:
                    cn0 = _cn0_pilot(*(np.array(c) for c in zip(*q_blocks[-(cw // cq):])), cq)
                else:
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
                if q_start is not None:
                    q_weak = q_weak + 1 if weak else 0
                    if q_weak >= 2:
                        # signal gone, or samples missing in the stream and the secondary
                        # code out of step: back to the data component, search it again
                        q_start, q_buf, acc_prev, n_acc = None, [], None, 0
                        self.pilot_start = None
                        acc_d, fl_ms = 0j, 0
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
    elif start.system == "b3i":
        from .b3itracking import tracker_class as b3i_tracker
        v = b3i_tracker(start.prn)(reader, start, par, capacity=n_max)
    elif start.system == "glonass":
        from .glotracking import GlonassTracker
        v = GlonassTracker(reader, start, par, capacity=n_max)
    elif start.system == "g2":
        from .glotracking import G2Tracker
        v = G2Tracker(reader, start, par, capacity=n_max)
    elif start.system == "l5":
        from .l5tracking import L5Tracker
        v = L5Tracker(reader, start, par, capacity=n_max)
    elif start.system == "l2c":
        from .l2ctracking import L2cTracker
        v = L2cTracker(reader, start, par, capacity=n_max)
    elif start.system == "e5a":
        from .e5atracking import E5aTracker
        v = E5aTracker(reader, start, par, capacity=n_max)
    elif start.system == "b2a":
        from .b2atracking import B2aTracker
        v = B2aTracker(reader, start, par, capacity=n_max)
    elif start.system == "e5b":
        from .e5btracking import E5bTracker
        v = E5bTracker(reader, start, par, capacity=n_max)
    elif start.system == "b2b":
        from .b2btracking import B2bTracker
        v = B2bTracker(reader, start, par, capacity=n_max)
    elif start.system == "e6":
        from .e6tracking import E6Tracker
        v = E6Tracker(reader, start, par, capacity=n_max)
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
    if system in ("l5", "e5a", "b2a", "e5b", "b2b", "l2c", "e6", "b3i", "g2", "glonass", "sbas"):
        return f"{system}_{prn}"              # two systems may have the same number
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
        if not any(f.startswith(head) for f in z.files):
            head = f"prn{prn}_"                      # files up to 19 Dec 2026
        data = {f[len(head):]: z[f] for f in z.files if f.startswith(head)}
        st = ChannelStart(**k["start"]) if k.get("start") else None
        tracks.append(Track(prn=prn, fs=meta["fs"], data=data, status=k["status"],
                            compute_time=k.get("compute_time_s", 0.0), start=st,
                            settle_time=par.get("settle_time", 0.25),
                            lock_threshold=par.get("lock_threshold", 0.6),
                            bit_boundary=k.get("bit_boundary"), pll_from_s=k.get("pll_from_s"),
                            pilot_from_s=k.get("pilot_from_s"),
                            corrections=k.get("false_lock_corrections", 0), system=system))
    return tracks, meta
