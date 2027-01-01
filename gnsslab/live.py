"""Stage 5 – Live operation: process the signal continuously, position every second.

Data flow
---------
Source (reader thread)  ->  queue  ->  ring buffer  ->  channels (tracking)
                                            |                 |
                              satellite search (own           navigation data
                              process, every 30 s)            (every 2 s per channel)
                                                              |
                                                 position (every second)

* Source: hackrf_transfer writes with "-r -" to standard output (receive
  only, the same check as for recording), or a file is replayed in real
  time or as fast as possible.
* Ring buffer: the last seconds as complex64, absolutely indexed. If data is
  missing (computer too slow), the gap is filled with zeros so that the
  time axis stays correct.
* Channels: tracking.ChannelTracker with a fixed memory window.
* Satellite search: runs in its own process so that tracking does not
  stall. Its start values are already seconds old when adopted and are
  advanced by whole code periods.
* Navigation data: the same decoding as in stage 3 on the current window;
  found subframes are collected per satellite.
* Ephemeris cache: received orbit data is saved and used at the next start
  (valid ±2 h around t_oe). Then a time mark from one HOW word (every 6 s)
  suffices for the first position instead of subframes 1–3 (18–30 s).
"""

from __future__ import annotations

import json
import os
import queue
import shutil
import subprocess
import sys
import threading
import time
from collections import deque
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from concurrent.futures import wait as futures_wait
from concurrent.futures.process import BrokenProcessPool
from dataclasses import dataclass, field, replace
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

from . import acquisition
from . import almanac as alm_mod
from . import satstatus
from . import estimation as es
from . import geoid
from . import guard as gd
from . import hackrf
from . import hackrflib
from . import inav
from . import livedetail
from . import navigation as nv
from . import osnma
from . import position as po
from . import priority
from . import sbas
from .acquisition import AcqParams, samples_per_ms
from .constants import F_L1, PRNS
from .iq import check_readable, get_format
from .tracking import MODE_PLL, ChannelStart, ChannelTracker, DataLost, TrackParams
from .galtracking import GalileoTracker
from .bdstracking import BeidouTracker
from . import bcnav1
from . import beidou as bds
from . import galileo as gal
from . import b1i as b1i_mod
from . import d1nav
from . import forecast as fc
from . import d2nav
from .b1itracking import B1ITracker
from . import g2 as g2_mod
from . import glonass as glo
from . import gnav
from .glotracking import G2Tracker, GlonassTracker
from . import l5 as l5_mod
from . import e5a as e5a_mod
from . import b2a as b2a_mod
from . import bcnav2, cnav, fnav
from .l5tracking import L5Tracker
from .e5atracking import E5aTracker
from .b2atracking import B2aTracker
from . import b2b as b2b_mod
from . import bcnav3
from . import e5b as e5b_mod
from .b2btracking import B2bTracker
from .bands import B3_BAND, E5B_BAND, L2_BAND, OWN_BANDS
from .e5btracking import E5bTracker
from . import l2c as l2c_mod
from .l2ctracking import L2cTracker
from . import b3i as b3i_mod
from .b3itracking import B3ITracker
from . import b2i as b2i_mod
from .b2itracking import B2ITracker
from . import e6 as e6_mod
from . import has as has_mod
from .e6tracking import E6Tracker

C = po.C
EPH_VALID_S = 7200.0                 # use an ephemeris ±2 h around t_oe

# per system: tracker class, code periods per second, PRNs, name, shortest search [ms]
SYSTEM_INFO = {
    "gps": (ChannelTracker, 1000, PRNS, "GPS", 1),
    "galileo": (GalileoTracker, 250, gal.PRNS, "Galileo", 40),
    "beidou": (BeidouTracker, 100, bds.PRNS, "BeiDou", 80),
    "b1i": (B1ITracker, 1000, b1i_mod.PRNS, "BeiDou B1I", 20),   # needs a WideSource
    "glonass": (GlonassTracker, 1000, glo.PRNS, "GLONASS", 1),   # own band (stage 9)
    # L5 band at 1176.45 MHz (stage 10): one recording, three systems
    "l5": (L5Tracker, 1000, l5_mod.PRNS, "GPS L5", 20),
    "e5a": (E5aTracker, 1000, e5a_mod.PRNS, "Galileo E5a", 20),
    "b2a": (B2aTracker, 1000, b2a_mod.PRNS, "BeiDou B2a", 20),
    # E5b band at 1207.14 MHz (stage 14)
    "e5b": (E5bTracker, 1000, e5b_mod.PRNS, "Galileo E5b", 20),
    "b2b": (B2bTracker, 1000, b2b_mod.PRNS, "BeiDou B2b", 20),
    # … and the BeiDou-2 satellites in it (stage 22), with the messages of B1I
    "b2i": (B2ITracker, 1000, b2i_mod.PRNS, "BeiDou B2I", 20),
    # L2 band at 1227.60 MHz (stage 15): steps of 1 ms, search in blocks of 20 ms
    "l2c": (L2cTracker, 1000, l2c_mod.PRNS, "GPS L2C", 100),
    # E6 band at 1278.75 MHz (stage 17): the HAS corrections, no position of its own
    "e6": (E6Tracker, 1000, e6_mod.PRNS, "Galileo E6", 20),
    # B3 band at 1268.52 MHz (stage 19): the B1I messages D1 and D2 (GEO)
    "b3i": (B3ITracker, 1000, b3i_mod.PRNS, "BeiDou B3I", 20),
    # G2 band at 1246 MHz (stage 21): GLONASS L2OF, the message of L1OF
    "g2": (G2Tracker, 1000, g2_mod.PRNS, "GLONASS G2", 1),
}
# L5, E5b and L2 band: code modules of the signals (OWN_BANDS)
BAND_MODULES = {"l5": l5_mod, "e5a": e5a_mod, "b2a": b2a_mod, "e5b": e5b_mod, "b2b": b2b_mod,
                "e6": e6_mod, "b3i": b3i_mod, "g2": g2_mod, "b2i": b2i_mod,
                "l2c": l2c_mod}
# what one search resolves [ms] where that is more than a tracking step: the CM code
SEARCH_PERIOD_MS = {"l2c": l2c_mod.PERIOD_MS}
# other systems: F_L1; GLONASS: the band centre (each channel is ±4 MHz from it)
CARRIER = {"b1i": b1i_mod.F_CARRIER, "glonass": glo.F_CENTER,
           "l5": l5_mod.F_L5, "e5a": l5_mod.F_L5, "b2a": l5_mod.F_L5,
           "e5b": e5b_mod.F_E5B, "b2b": e5b_mod.F_E5B, "l2c": l2c_mod.F_L2, "e6": e6_mod.F_E6,
           "b3i": b3i_mod.F_B3I, "g2": g2_mod.F_CENTER, "b2i": b2i_mod.F_B2I}
# live sample rate of the L5 and E5b band: 10 MS/s keeps the main lobe of the 10.23-Mchip/s
# codes well enough (synthetic tests) and halves the tracking load of 20 MS/s
# orbit of a signal: the almanac of the system on L1 (stage 10: L5 band; B1I)
ORBIT_SYSTEM = {"l5": "gps", "e5a": "galileo", "b2a": "beidou", "b1i": "beidou",
                "e5b": "galileo", "b2b": "beidou", "l2c": "gps", "e6": "galileo",
                "b3i": "beidou", "g2": "glonass", "b2i": "beidou"}
L5_LIVE_FS = 10e6
# attempts to find a satellite again after a data gap: (wait since the attempt before [s],
# integration [ms]). A satellite at 35 dB-Hz was found in 16 of 25 searches of 40 ms and
# in 25 of 25 of 80 ms (B2a, real signal). All within the guard's grace time of 10 s.
REACQ = ((0.0, 80), (0.5, 80), (1.5, 120), (3.0, 200))
L5_LIVE_FILTER = 9e6


def search_ms(system: str, ms: int) -> int:
    """Integration time of a search: whole code periods, at least the minimum."""
    per = 1000 // SYSTEM_INFO[system][1]
    return max(SYSTEM_INFO[system][4], ms // per * per)


def _health_text(eph: dict) -> str:
    if eph.get("system") in ("galileo", "e5b"):
        sig = "e5b" if eph["system"] == "e5b" else "e1b"
        hs = {1: "out of service", 2: "will be out of service", 3: "in test"}
        parts = [hs[eph[sig + "_hs"]]] if eph.get(sig + "_hs") in hs else []
        if eph.get(sig + "_dvs"):
            parts.append("data without guarantee")
        return ", ".join(parts) or f"health {eph.get('health')}"
    return f"health {eph.get('health')}"


def _joined(*labels) -> Optional[str]:
    """Labels of the correction column, e.g. 'authenticated + HAS'."""
    return " + ".join(w for w in labels if w) or None


def sat_text(i: int) -> str:
    """Satellite name in messages: 'PRN 5' for GPS, 'E11' for Galileo, 'C30'/'C30i' for BeiDou."""
    return po.sat_label(i) if po.system_of(i) in ("galileo", "beidou", "b1i", "glonass") \
        + OWN_BANDS else f"PRN {i}"


def _tail(tr, periods: int, sync: int):
    """The last code periods of a track, cut on its symbol raster (sync periods)."""
    n = len(tr.data["sample"])
    a = max(0, n - periods)
    a = min(a + ((tr.bit_boundary or 0) - a) % sync, n)
    tr.data = {k: x[a:] for k, x in tr.data.items()}
    tr.k0 += a
    tr.bit_boundary = 0
    return tr


# ---------------------------------------------------------------------------
# Ring buffer
# ---------------------------------------------------------------------------
class RingBuffer:
    """The last `seconds` of samples, absolutely indexed (accessed by one thread only)."""

    def __init__(self, fs: float, seconds: float = 3.0):
        self.cap = int(fs * seconds)
        self.buf = np.zeros(self.cap, dtype=np.complex64)
        self.end = 0                   # absolute index after the last sample
        self.gaps = 0                  # samples filled with zeros
        self._dc: Optional[complex] = None

    @property
    def begin(self) -> int:
        return max(0, self.end - self.cap)

    def write(self, start: int, iq: np.ndarray) -> None:
        if start > self.end:
            self.gaps += start - self.end
            self._copy(np.zeros(min(start - self.end, self.cap), dtype=np.complex64),
                       start - self.end)
        elif start < self.end:
            iq = iq[self.end - start:]
        if iq.size == 0:
            return
        # remove the DC component (DC spike of the HackRF) continuously
        dc = complex(iq.mean())
        self._dc = dc if self._dc is None else 0.8 * self._dc + 0.2 * dc
        self._copy((iq - np.complex64(self._dc)).astype(np.complex64, copy=False), iq.size)

    def _copy(self, iq: np.ndarray, length: int) -> None:
        self.end += length - iq.size           # for overlong gaps only advance
        n = iq.size
        if n > self.cap:
            self.end += n - self.cap
            iq = iq[-self.cap:]
            n = self.cap
        a = self.end % self.cap
        e = min(n, self.cap - a)
        self.buf[a:a + e] = iq[:e]
        self.buf[:n - e] = iq[e:]
        self.end += n

    def get(self, pos: int, n: int) -> np.ndarray:
        if pos < self.begin or pos + n > self.end:
            raise DataLost(f"samples {pos}…{pos + n} not in the buffer "
                           f"({self.begin}…{self.end})")
        a = pos % self.cap
        if a + n <= self.cap:
            return self.buf[a:a + n]
        return np.concatenate((self.buf[a:], self.buf[:a + n - self.cap]))

    def latest(self, n: int):
        """Copy of the last n samples. Returns (iq, start sample)."""
        n = min(n, self.end - self.begin)
        start = self.end - n
        return self.get(start, n).copy(), start


# ---------------------------------------------------------------------------
# Data sources
# ---------------------------------------------------------------------------
def raw_to_iq(raw: np.ndarray, fmt) -> np.ndarray:
    """Interleaved I/Q of the HackRF as complex64: one conversion to float32,
    whose pairs already are the complex numbers (no copies of I and Q)."""
    seg = raw[:raw.size // 2 * 2].astype(np.float32)
    if fmt.offset:
        seg -= fmt.offset
    return seg.view(np.complex64)


class Source:
    """Base: a reader thread delivers (start sample, IQ block) into a queue.

    blocking=True waits until there is room (file replay as fast as
    possible). Otherwise blocks are dropped when the queue is full and
    counted as a gap – like a real receiver, which cannot wait.
    """
    name = "Source"

    def __init__(self, fs: float, fmt: str = "int8", block_s: float = 0.05,
                 buffer_s: float = 2.0, blocking: bool = False):
        self.fs = fs
        self.fmt = get_format(fmt)
        self.block = max(1000, int(block_s * fs))
        self.q: "queue.Queue" = queue.Queue(maxsize=max(4, int(buffer_s / block_s)))
        self.blocking = blocking
        self.read = 0                          # delivered + dropped samples
        self.dropped = 0
        self.info: dict = {}
        self.error: Optional[str] = None
        self.reference_time = time.time()      # for the 1024-week rollover
        self.time_reliable = False             # reference_time = time of the first sample?
        self._stop = threading.Event()
        self._done = threading.Event()
        self._thread: Optional[threading.Thread] = None

    def start(self) -> None:
        self._thread = threading.Thread(target=self._safe, name=self.name, daemon=True)
        self._thread.start()

    def _safe(self) -> None:
        if not self.blocking:
            priority.prefer()
        try:
            self._run()
        except Exception as e:                 # pragma: no cover - shown to the user
            self.error = f"{type(e).__name__}: {e}"
        finally:
            self._done.set()

    def _run(self) -> None:
        raise NotImplementedError

    def _deliver(self, iq: np.ndarray) -> None:
        start = self.read
        self.read += iq.size
        if self.blocking:
            while not self._stop.is_set():
                try:
                    self.q.put((start, iq), timeout=0.1)
                    return
                except queue.Full:
                    continue
        else:
            try:
                self.q.put_nowait((start, iq))
            except queue.Full:
                self.dropped += iq.size

    def fetch(self, max_blocks: int = 1) -> list:
        out = []
        while len(out) < max_blocks:
            try:
                out.append(self.q.get_nowait())
            except queue.Empty:
                break
        return out

    def stop(self) -> None:
        self._stop.set()

    def wait(self, timeout: float = 5.0) -> None:
        if self._thread is not None:
            self._thread.join(timeout)

    @property
    def finished(self) -> bool:
        return self._done.is_set() and self.q.empty()

    @property
    def backlog(self) -> int:
        return self.q.qsize() * self.block


def _doppler_before_fade(cn0: np.ndarray, f_carrier: np.ndarray, per_s: int
                         ) -> Optional[float]:
    """Doppler of a lost channel from its last second at full level: once the signal
    is gone the loop wanders off, and the weak phase before a declared loss can
    last several seconds."""
    ok = np.isfinite(cn0)
    if ok.sum() < per_s:
        return None
    level = float(np.percentile(cn0[ok], 75))
    good = np.flatnonzero(ok & (cn0 >= level - 6.0))
    end = int(good[-1]) + 1
    fc = f_carrier[max(0, end - per_s):end]
    fc = fc[np.isfinite(fc)]
    return float(np.median(fc)) if fc.size else None


def _recent_cn0(cn0: np.ndarray, per_s: int) -> np.ndarray:
    """C/N0 values of the last 0.5 s. The estimate comes in blocks, written backwards:
    the newest, unfinished one is still empty. With 1-ms code periods a block lasts
    200 ms; an empty value before that means that the estimate found no signal at all
    (half of all blocks on pure noise) and counts as 20 dB-Hz. Left out, it hid the
    channels that had lost the most (live run of 19 Dec 2026: two of 16 gaps noticed
    3–4 s late, positions up to 10 km off)."""
    c = cn0[-int(0.5 * per_s):]
    good = np.isfinite(c)
    if per_s != 1000 or good.all():
        return c[good]
    filled = int(np.flatnonzero(good)[-1]) + 1 if good.any() else 0
    c = c[:max(filled, c.size - 199)]                  # without the unfinished block
    return np.where(np.isfinite(c), c, 20.0)


def _faded(cn0: np.ndarray, per_s: int) -> bool:
    """C/N0 just fell far below the channel's own level (below 30 dB-Hz and more than
    10 dB under the median of the 10 s before): the loop no longer follows the
    signal – after a sample jump for up to 2 s until the loss is declared. Its
    pseudorange would pull the position by hundreds of metres. A steadily weak
    signal does not count."""
    recent = _recent_cn0(cn0, per_s)
    before = cn0[-int(11 * per_s):-int(1 * per_s)]
    before = before[np.isfinite(before)]
    if not recent.size or before.size < per_s:
        return False
    now = float(np.median(recent))
    return now < 30.0 and float(np.median(before)) - now > 10.0


def _dipped(cn0: np.ndarray, per_s: int) -> bool:
    """C/N0 below 31 dB-Hz and more than 5 dB under the channel's own level: for a
    satellite of the L5 band at 34–38 dB-Hz this is all that a sample jump shows
    (the estimate without a signal reads 25–28 dB-Hz, so _faded never sees it). Too
    weak a sign by itself – see _code_shift."""
    recent = _recent_cn0(cn0, per_s)
    before = cn0[-int(11 * per_s):-int(1 * per_s)]
    before = before[np.isfinite(before)]
    if not recent.size or before.size < per_s:
        return False
    now = float(np.median(recent))
    return now < 31.0 and float(np.median(before)) - now > 5.0


def _rec_start(path: str) -> Optional[float]:
    """Start of a recording (Unix time) from NAME.rec.json of 'gnsslab record'."""
    try:
        with open(path + ".rec.json", encoding="utf-8") as fh:
            s = json.load(fh)["start_utc"]
        import datetime as _dt
        return _dt.datetime.strptime(s, "%Y-%m-%d %H:%M:%S.%f").replace(
            tzinfo=_dt.timezone.utc).timestamp()
    except (OSError, ValueError, KeyError, TypeError):
        return None


class FileSource(Source):
    """Replays a recording: speed=1 in real time, speed=0 as fast as possible."""
    name = "File replay"

    def __init__(self, path: str, fs: float, fmt: str = "int8", speed: float = 1.0,
                 duration: Optional[float] = None, reference_time: Optional[float] = None, **kw):
        super().__init__(fs, fmt, blocking=speed <= 0, **kw)
        if os.path.isfile(path):
            check_readable(path)
        self.path, self.speed, self.duration = path, speed, duration
        name_time = gd.time_from_filename(path) or _rec_start(path)
        self.reference_time = reference_time or name_time or nv.reference_from_file(path)
        # time comparison of the guard only with a known start time (given, from the file
        # name or from NAME.rec.json of 'gnsslab record')
        self.time_reliable = (reference_time or name_time) is not None

    def _run(self) -> None:
        raw = np.memmap(self.path, dtype=self.fmt.dtype, mode="r")
        total = raw.size // 2
        if self.duration is not None:
            total = min(total, int(self.duration * self.fs))
        t0 = time.time()
        pos = 0
        while pos < total and not self._stop.is_set():
            n = min(self.block, total - pos)
            iq = raw_to_iq(np.asarray(raw[2 * pos:2 * (pos + n)]), self.fmt)
            if self.speed > 0:
                wait = t0 + pos / self.fs / self.speed - time.time()
                if wait > 0:
                    time.sleep(wait)
            self._deliver(iq)
            pos += n


class HackRFSource(Source):
    """Live data from the HackRF – receive only.

    process=True: a process of its own reads (hackrfreader), so that tracking and
    navigation cannot hold it up: directly through libhackrf (hackrflib) if it is
    installed with hackrf_transfer, else the standard output of hackrf_transfer. The
    wideband split process (process=False) reads with a thread from a pipe: from our own
    program with libhackrf (hackrfreader.stream_command) or from hackrf_transfer."""
    name = "HackRF"
    READ_QUEUE_S = 10.0                        # blocks waiting between the processes

    def __init__(self, par: hackrf.RecordParams, capture: Optional[str] = None,
                 program: Optional[str] = None, process: bool = True, **kw):
        super().__init__(par.fs, "int8", **kw)
        self.process = process
        self._sent = None
        prog = program or hackrf.find_program()
        if prog is None:
            raise FileNotFoundError(hackrf.INSTALL_HINT)
        par = hackrf.RecordParams(**{**par.__dict__, "duration": None})
        self.par, self.program = par, prog
        self.command = hackrf.command("-", par, prog)      # checks: receive only
        self.library = hackrflib.find(prog)
        self.capture = capture
        self.messages: deque = deque(maxlen=20)
        self.proc: Optional[subprocess.Popen] = None
        self.zeros = 0                         # samples our program replaced by zeros
        self._pipe_waiting = 0                 # bytes waiting there

    def _stderr(self) -> None:
        from .hackrfreader import WAITING
        for raw in self.proc.stderr:
            line = raw.decode(errors="replace").strip()
            if line.startswith(WAITING):
                self._pipe_waiting = int(line[len(WAITING):])
            elif line:
                self.messages.append(line)
                values = hackrf.parse_status_line(line)
                self.zeros += values.pop("zero_bytes", 0) // 2
                self.info.update(values)

    def _take(self, raw: bytes, arrived: float) -> None:
        # The queue here holds 2 s, the reading process 10 s more: wait instead of dropping.
        # (hackrf_transfer behind a plain pipe cannot wait: there blocks are dropped.)
        while (self.process or self.library) and self.q.full() and not self._stop.is_set():
            time.sleep(0.005)
        if not self.time_reliable:
            # computer clock at the first sample (for the guard's time comparison)
            self.reference_time = arrived - len(raw) / 2 / self.fs
            self.time_reliable = True
        raw = raw[:len(raw) // 2 * 2]
        self._deliver(raw_to_iq(np.frombuffer(raw, dtype=np.int8), self.fmt))

    @property
    def backlog(self) -> int:
        """Samples waiting for the receiver, including those between the processes."""
        waiting = super().backlog
        if self._sent is not None:
            waiting += max(0, int(self._sent.value) // 2 - self.read)
        return waiting + self._pipe_waiting // 2

    def _run(self) -> None:
        if self.process:
            self._run_process()
        else:
            self._run_thread()

    def _run_process(self) -> None:
        import multiprocessing as mp
        from .hackrfreader import read_worker
        hackrf.check_receive_only(self.command)
        ctx = mp.get_context("spawn")
        n = max(40, int(self.READ_QUEUE_S * self.fs / self.block))
        q = ctx.Queue(maxsize=n)
        stop = ctx.Event()
        self._sent = ctx.Value("q", 0, lock=False)
        proc = ctx.Process(target=read_worker, name="gnsslab-hackrf", daemon=True,
                           args=(self.command, 2 * self.block, self.capture, q, stop,
                                 self._sent, n, self.library, self.par))
        proc.start()
        try:
            while True:
                if self._stop.is_set():
                    stop.set()
                try:
                    item = q.get(timeout=0.2)
                except queue.Empty:
                    if not proc.is_alive():
                        self.error = self.error or "HackRF reading process ended unexpectedly"
                        break
                    continue
                if item[0] == "data":
                    _, first, raw, arrived = item
                    if first // 2 > self.read:            # keep the absolute sample axis
                        self.dropped += first // 2 - self.read
                        self.read = first // 2
                    self._take(raw, arrived)
                elif item[0] == "info":
                    self.info.update(item[1])
                    for m in item[2]:
                        if m not in self.messages:
                            self.messages.append(m)
                else:                                     # "end"
                    self.error = self.error or item[1]
                    break
        finally:
            stop.set()
            proc.join(5)
            if proc.is_alive():
                proc.terminate()

    def _run_thread(self) -> None:
        hackrf.check_receive_only(self.command)
        run = self.command
        if self.library is not None:
            from .hackrfreader import stream_command
            run = stream_command(self.library, self.par)
        self.proc = subprocess.Popen(run, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                     stdin=subprocess.DEVNULL)
        threading.Thread(target=self._stderr, daemon=True).start()
        fh = open(self.capture, "wb") if self.capture else None
        try:
            n_bytes = 2 * self.block
            while not self._stop.is_set():
                raw = self.proc.stdout.read(n_bytes)
                if not raw:
                    break
                arrived = time.time()
                if fh:
                    fh.write(raw)
                self._take(raw, arrived)
        finally:
            if fh:
                fh.close()
            if self.proc.poll() is None:
                self.proc.terminate()
                self.proc.stdout.close()              # what still waits is not wanted
                try:
                    self.proc.wait(3)
                except subprocess.TimeoutExpired:
                    self.proc.kill()
            code = self.proc.wait()
            if code not in (0, None) and not self._stop.is_set():
                last = " | ".join(list(self.messages)[-3:])
                self.error = last if self.library is not None and last else \
                    f"hackrf_transfer exited (code {code}): {last}"


# One FFT thread per search: tracking, split and reading keep their cores (a search on all
# cores pushed the tracking behind real time), and helper threads have no precedence – under
# full load a search with two threads took twice as long as with one (24 instead of 12 s)
SEARCH_FFT_WORKERS = 1
# L5/E5b band: second, longer look for a satellite of the long search (_confirm)
CONFIRM_MS, CONFIRM_Z = 200, 8.0
# compute load (share of one core) above which no further channels are taken:
# the tracking runs in one Python thread; live test with 13 channels in the
# wideband mode: 93 %, then the receiver fell behind and lost every channel
MAX_LOAD = 0.8
# about 5 % of a core per channel at 4 MS/s (live: 4 channels 46 %, 13 channels
# 93 %, the rest is the fixed load of ring buffers, guard and position)
LOAD_PER_CHANNEL = 0.05


# The search leaves the fast cores for SLOW_S when the receiver is this far behind [s]:
SLOW_BACKLOG_S, SLOW_S = 1.0, 60.0
# satellites found but not taken for lack of computing time: how long the result is good
# for a second look (the Doppler changes by up to 1 Hz/s, looked at within ±250 Hz), and
# the time between two of them (the load is a mean over ~10 s)
REFUSED_S, REFUSED_EVERY_S = 180.0, 10.0


def _search_priority() -> None:
    """Search process: behind the tracking, but not behind every other program.

    macOS: the priority of a window. The tracking and the reading of the HackRF stay ahead
    (priority.prefer). With "nice 10", as before 26 December 2026, a search under full load
    got next to no computing time (live: BeiDou 211 and 219 s). Elsewhere nothing has
    precedence, so the search steps back (live test: the receiver fell 4 s behind real time
    during a 25 s search)."""
    if priority.release():
        return
    try:                                       # pragma: no cover - not on macOS
        os.nice(10)
    except (AttributeError, OSError):          # pragma: no cover - Windows
        pass


def _background(on: bool, pid: int = 0) -> bool:
    """macOS: move a process (0: this one) into the background band – efficiency cores
    only – or back. Elsewhere nothing happens.

    Until 25 December 2026 the search always ran there, because on the fast cores it took
    computing time from the tracking. Since the tracking has precedence (priority.py) this is
    only needed when the receiver falls behind: the same search takes 6 times as long."""
    if not hasattr(os, "PRIO_DARWIN_BG"):
        return False
    try:                                                # pragma: no cover - macOS only
        os.setpriority(os.PRIO_DARWIN_PROCESS, pid, os.PRIO_DARWIN_BG if on else 0)
        return True
    except OSError:                                     # pragma: no cover - macOS only
        return False


def _search_process() -> None:
    """Start of the search process: its priority, and it ends with the receiver's
    process (after a forced quit it would wait for work for ever)."""
    import multiprocessing as mp
    _search_priority()
    parent = mp.parent_process()
    if parent is not None:
        def watch() -> None:
            parent.join()
            os._exit(1)
        threading.Thread(target=watch, daemon=True).start()


def _search_ready() -> None:
    """First work of the search process: the modules of a search are loaded."""
    from . import acquisition  # noqa: F401


def _end_executor(ex) -> None:
    """End the search at once. shutdown() alone lets a running search finish, and
    Python waits for it when the program ends: after closing the window on the
    L5 band up to two minutes (19 Dec 2026)."""
    processes = list((getattr(ex, "_processes", None) or {}).values())
    ex.shutdown(wait=False, cancel_futures=True)
    for p in processes:
        p.terminate()


def _source_spec(src: Source) -> tuple:
    """Recipe to rebuild a source in another process."""
    if isinstance(src, HackRFSource):
        return ("hackrf", src.par, src.capture, src.program)
    if isinstance(src, FileSource):
        return ("file", src.path, src.fs, src.fmt.name, src.speed, src.duration,
                src.reference_time)
    raise TypeError(f"no process recipe for {type(src).__name__}")


def _build_source(spec: tuple, process: bool = False) -> Source:
    if spec[0] == "hackrf":
        return HackRFSource(spec[1], capture=spec[2], program=spec[3], process=process)
    _, path, fs, fmt, speed, duration, ref = spec
    return FileSource(path, fs, fmt, speed=speed, duration=duration, reference_time=ref)


def _quantize(y: np.ndarray) -> bytes:
    """Band samples as interleaved int8 IQ (like the band files of `gnsslab split`)."""
    out = np.empty(2 * y.size, dtype=np.float32)
    out[0::2] = y.real
    out[1::2] = y.imag
    return np.clip(np.round(out), -128, 127).astype(np.int8).tobytes()


def split_worker(spec: tuple, out, stop, sent=None, waiting=None) -> None:
    """Runs in its own process: reads the 20-MS/s source and splits it into the
    L1 and the B1I band. Sends ("data", start, l1, b1i), ("info", dict) and at
    the end ("end", error). sent: band samples handed over; waiting: band samples that
    still have to be split."""
    from .wideband import DECIM, Splitter
    error = None
    src = None
    try:
        src = _build_source(spec)
        if not src.blocking:
            priority.prefer()
        sp = Splitter(src.fs)
        src.start()
        split_time, next_info, n_out, helpers = 0.0, 0.0, 0, set()
        in_hand = 0                                       # samples fetched, not handed over

        def behind() -> None:
            if waiting is not None:
                waiting.value = (src.backlog + in_hand) // DECIM

        def filled() -> int:
            return sp.filled + getattr(src, "zeros", 0)

        while not stop.is_set():
            behind()
            blocks = src.fetch(4)
            if not blocks:
                if src.finished or src.error:
                    break
                time.sleep(0.003)
                continue
            in_hand = sum(iq.size for _, iq in blocks)
            for start, iq in blocks:
                behind()
                t = time.time()
                bands = sp.feed(start, iq)
                n_out += bands["l1"].size                 # band sample after this block
                msg = ("data", n_out, _quantize(bands["l1"]), _quantize(bands["b1i"]))
                split_time += time.time() - t
                while not stop.is_set():
                    try:
                        out.put(msg, timeout=0.2)
                        if sent is not None:              # band samples on their way
                            sent.value = n_out
                        in_hand -= iq.size
                        behind()
                        break
                    except queue.Full:
                        behind()
                        continue
            if time.time() >= next_info:
                next_info = time.time() + 1.0
                if not src.blocking:
                    priority.prefer_threads(helpers)
                out.put(("info", {"info": dict(src.info), "split_time": split_time,
                                  "filled": filled(), "inner_dropped": src.dropped,
                                  "reference_time": src.reference_time,
                                  "time_reliable": src.time_reliable,
                                  "messages": list(getattr(src, "messages", []))[-5:]}))
        error = src.error
        out.put(("info", {"info": dict(src.info), "split_time": split_time,
                          "filled": filled(), "inner_dropped": src.dropped,
                          "reference_time": src.reference_time,
                          "time_reliable": src.time_reliable,
                          "messages": list(getattr(src, "messages", []))[-5:]}))
    except Exception as e:                     # pragma: no cover - reported to the parent
        error = f"{type(e).__name__}: {e}"
    finally:
        if src is not None:
            src.stop()
            src.wait()
        out.put(("end", error))


class WideSource(Source):
    """Wideband operation (stage 7 step 7 live): an inner source at 20 MS/s centred
    between L1 and B1I (HackRF with 20-MHz filter, or a wideband recording) is
    split block by block into the L1 band (delivered as usual, 4 MS/s) and the
    B1I band (take_band). Both bands share one sample clock: sample n of one is
    sample n of the other. Samples the inner source dropped are filled with
    zeros before splitting, so the time axis stays continuous.

    The split runs in its own process (process=True): in a thread it competes
    with the tracking loops for Python's global interpreter lock, and the live
    test fell behind real time. Both bands come back as int8 like the band
    files of `gnsslab split`."""
    name = "Wideband"

    def __init__(self, inner: Source, process: bool = True, buffer_s: float = 10.0, **kw):
        from .wideband import DECIM, Splitter
        # the bands wait as int8 (2 bytes per sample): 10 s bridge a receiver that
        # falls behind during a long satellite search (live test: 4 s behind)
        super().__init__(inner.fs / DECIM, "int8", blocking=inner.blocking,
                         buffer_s=buffer_s, **kw)
        self.inner = inner
        self.process = process
        self.splitter = Splitter(inner.fs)
        # band samples handed over by the split process / still to be split there
        self._sent = self._unsplit = None
        self.side: Dict[int, np.ndarray] = {}
        self._side_lock = threading.Lock()
        self.split_time = 0.0
        self.filled = 0
        self.command = getattr(inner, "command", None)
        self.messages = getattr(inner, "messages", deque())
        self.reference_time = inner.reference_time
        self.time_reliable = inner.time_reliable

    def _store(self, start: int, l1: np.ndarray, b1i: np.ndarray) -> None:
        if l1.size == 0:
            return
        if start > self.read:                  # keep the absolute sample axis
            self.dropped += start - self.read
            self.read = start
        with self._side_lock:
            self.side[self.read] = b1i
            for k in [k for k in self.side if k < self.read - 50 * l1.size]:
                del self.side[k]
        before = self.dropped
        self._deliver(l1)
        if self.dropped != before:
            with self._side_lock:
                self.side.pop(self.read - l1.size, None)

    def _store_raw(self, start: int, l1: bytes, b1i: bytes) -> None:
        """Queue int8 bands as they come from the split process; converted in fetch."""
        n = len(l1) // 2
        if n == 0:
            return
        if start > self.read:
            self.dropped += start - self.read
            self.read = start
        with self._side_lock:
            self.side[self.read] = b1i
            for k in [k for k in self.side if k < self.read - self.q.maxsize * 2 * n]:
                del self.side[k]
        start = self.read
        self.read += n
        try:
            if self.blocking:
                while not self._stop.is_set():
                    try:
                        self.q.put((start, l1), timeout=0.1)
                        return
                    except queue.Full:
                        continue
            else:
                self.q.put_nowait((start, l1))
        except queue.Full:
            self.dropped += n
            with self._side_lock:
                self.side.pop(start, None)

    def fetch(self, max_blocks: int = 1) -> list:
        fmt = get_format("int8")
        return [(start, raw_to_iq(np.frombuffer(iq, np.int8), fmt) if isinstance(iq, bytes) else iq)
                for start, iq in super().fetch(max_blocks)]

    def _run(self) -> None:
        if self.process:
            self._run_process()
        else:
            self._run_thread()

    # blocks the split process may queue for the receiver: while the tracking is
    # busy (a satellite search), the thread that collects them gets little time.
    # With 40 blocks (~2 s) the split process stalled, hackrf_transfer's buffer
    # overflowed and 5.6 s of signal were lost in the 60-min live test; 10 s of
    # int8 bands are about 160 MB.
    SPLIT_QUEUE_S = 10.0

    def _run_process(self) -> None:
        import multiprocessing as mp
        ctx = mp.get_context("spawn")
        block_s = self.inner.block / self.inner.fs
        q = ctx.Queue(maxsize=max(40, int(self.SPLIT_QUEUE_S / block_s)))
        stop = ctx.Event()
        self._sent = ctx.Value("q", 0, lock=False)
        self._unsplit = ctx.Value("q", 0, lock=False)
        proc = ctx.Process(target=split_worker,
                           args=(_source_spec(self.inner), q, stop, self._sent, self._unsplit),
                           name="gnsslab-split", daemon=True)
        proc.start()
        try:
            while True:
                if self._stop.is_set():
                    stop.set()
                try:
                    item = q.get(timeout=0.2)
                except queue.Empty:
                    if not proc.is_alive():
                        self.error = self.error or "split process ended unexpectedly"
                        break
                    continue
                if item[0] == "data":
                    _, end, l1, b1i = item
                    self._store_raw(end - len(l1) // 2, l1, b1i)
                elif item[0] == "info":
                    z = item[1]
                    self.info = dict(z["info"], filled=z["filled"])
                    self.split_time, self.filled = z["split_time"], z["filled"]
                    if z["time_reliable"] and not self.time_reliable:
                        self.reference_time, self.time_reliable = z["reference_time"], True
                    for m in z["messages"]:
                        if m not in self.messages:
                            self.messages.append(m)
                else:                                     # "end"
                    self.error = self.error or item[1]
                    break
        finally:
            stop.set()
            proc.join(5)
            if proc.is_alive():
                proc.terminate()
            self.splitter.filled = self.filled

    def _run_thread(self) -> None:
        self.inner.start()
        try:
            while not self._stop.is_set():
                blocks = self.inner.fetch(4)
                if not blocks:
                    if self.inner.finished or self.inner.error:
                        break
                    time.sleep(0.005)
                    continue
                for start, iq in blocks:
                    if not self.time_reliable and self.inner.time_reliable:
                        self.reference_time = self.inner.reference_time
                        self.time_reliable = True
                    t = time.time()
                    bands = self.splitter.feed(start, iq)
                    self.split_time += time.time() - t
                    self._store(self.read, bands["l1"], bands["b1i"])
        finally:
            self.inner.stop()
            self.inner.wait()
            self.error = self.error or self.inner.error
            self.filled = self.splitter.filled
            self.info = dict(self.inner.info, filled=self.filled)

    @property
    def backlog(self) -> int:
        """Samples waiting for the receiver, including those still in the queue
        from the split process: up to 10 s – without them the wall-clock check
        took queued signal for lost (2nd 60-min run)."""
        waiting = super().backlog
        if self._sent is not None:
            waiting += max(0, int(self._sent.value) - self.read)
        if self._unsplit is not None:
            waiting += int(self._unsplit.value)
        return waiting

    def take_band(self, start: int) -> Optional[np.ndarray]:
        with self._side_lock:
            band = self.side.pop(start, None)
        if isinstance(band, bytes):
            band = raw_to_iq(np.frombuffer(band, np.int8), get_format("int8"))
        return band


# ---------------------------------------------------------------------------
# Ephemeris cache
# ---------------------------------------------------------------------------
def _cache_dir(name: str, linux_name: str) -> str:
    """The system's cache folder of a program (former place of the files)."""
    from .appdir import old_cache_dir
    return old_cache_dir(name, linux_name)


def default_cache_path() -> str:
    """Ephemeris cache in GNSS-Lab's data folder (appdir); a cache of the former
    name GPS-Lab is taken over once."""
    from .appdir import data_dir
    path = os.path.join(data_dir(), "ephemerides.json")
    old = os.path.join(_cache_dir("GPS-Lab", "gpslab"), "ephemerides.json")
    if not os.path.exists(path) and os.path.exists(old):
        try:
            os.makedirs(os.path.dirname(path), exist_ok=True)
            shutil.copyfile(old, path)
        except OSError:
            pass
    return path


def gps_seconds(unix_time: float) -> float:
    """Approximate GPS time in seconds since the GPS epoch (default leap seconds)."""
    return unix_time - nv.GPS_EPOCH.timestamp() + po.DEFAULT_LEAP_SECONDS


class EphemerisCache:
    """Stores received ephemerides, almanacs and ionosphere parameters as JSON."""

    def __init__(self, path: Optional[str]):
        self.path = path
        self.ephemerides: Dict[int, dict] = {}
        self.almanacs: Dict[int, dict] = {}
        self.iono_utc: Optional[dict] = None
        self.gps_blocks: Dict[int, str] = {}               # from subframe 4, page 25
        if path and os.path.exists(path):
            try:
                with open(path, encoding="utf-8") as fh:
                    d = json.load(fh)
                self.ephemerides = {int(p): e for p, e in d.get("ephemerides", {}).items()}
                self.almanacs = {int(p): a for p, a in d.get("almanacs", {}).items()
                                 if a.get("system") != "glonass" or gnav.almanac_plausible(a)}
                self.iono_utc = d.get("iono_utc")
                self.gps_blocks = {int(p): b for p, b in d.get("gps_blocks", {}).items()}
            except (OSError, ValueError):
                pass

    def valid(self, gps_s: float) -> Dict[int, dict]:
        """Ephemerides whose t_oe is at most 2 h (GLONASS: 15 min) away from gps_s."""
        out = {}
        for p, e in self.ephemerides.items():
            if e.get("week") is None:
                continue
            limit = gnav.EPH_VALID_S if e.get("system") in ("glonass", "g2") else EPH_VALID_S
            if abs(e["week"] * nv.WEEK_S + e["toe"] - gps_s) <= limit:
                out[p] = e
        return out

    def remember(self, prn: int, eph: dict) -> None:
        if eph.get("week") is None:
            return
        self.ephemerides[prn] = eph
        self._write()

    def remember_almanacs(self, almanacs: Dict[int, dict]) -> None:
        self.almanacs = dict(almanacs)
        self._write()

    def remember_iono(self, iono: dict) -> None:
        if iono != self.iono_utc:
            self.iono_utc = iono
            self._write()

    def remember_gps_blocks(self, blocks: Dict[int, str]) -> bool:
        """True if something changed."""
        if blocks == self.gps_blocks:
            return False
        self.gps_blocks = dict(blocks)
        self._write()
        return True

    def _write(self) -> None:
        if not self.path:
            return
        try:
            os.makedirs(os.path.dirname(self.path) or ".", exist_ok=True)
            tmp = f"{self.path}.{os.getpid()}.tmp"      # the second HackRF's process writes too
            with open(tmp, "w", encoding="utf-8") as fh:
                json.dump({"ephemerides": {str(p): e for p, e in self.ephemerides.items()},
                           "almanacs": {str(p): a for p, a in self.almanacs.items()},
                           "iono_utc": self.iono_utc,
                           "gps_blocks": {str(p): b for p, b in self.gps_blocks.items()}}, fh, indent=1, default=float)
            os.replace(tmp, self.path)
        except OSError:
            pass


# ---------------------------------------------------------------------------
# Satellite search in the background
# ---------------------------------------------------------------------------
#: half width of the search around a Doppler known from orbit and receiver offset [Hz]:
#: almanac and place are good to some 10 Hz, 200 Hz are left for an antenna moving at 40 m/s
EXPECTED_SPAN = 500.0
#: largest Doppler on L1 [Hz] of a satellite without an orbit, seen from the ground: GPS 4430,
#: Galileo 3450, BeiDou 3760 (every place and geometry), and about 340 Hz for an antenna
#: moving at 40 m/s and the receiver offset. E14 and E18 fly on elongated orbits (up to
#: 7150 Hz): for them the full range stays.
SAT_DOPPLER = {"gps": 4800.0, "galileo": 3800.0, "beidou": 4100.0}
ELONGATED = (14, 18)


def _doppler_limit(system: str, prn: int) -> float:
    """How far from the receiver offset this satellite can be [Hz on its carrier]."""
    orbit = ORBIT_SYSTEM.get(system, system)
    if orbit not in SAT_DOPPLER or orbit == "galileo" and prn in ELONGATED:
        return float("inf")
    return SAT_DOPPLER[orbit] * CARRIER.get(system, F_L1) / F_L1


def _search_around(iq: np.ndarray, par, start: int, offset_hz: Optional[float],
                   offset_source: str, offset_prior: bool, expected: Dict[int, float],
                   measured: bool):
    """acquire() over the full Doppler range for the PRNs without an expected Doppler,
    a narrow one for each of the others; one result for all."""
    from .acquisition import acquire, check_plausibility
    kw = dict(start_sample=start, offset_hz=offset_hz, offset_source=offset_source,
              offset_prior=offset_prior)
    known = measured and offset_hz is not None
    if known:
        par = replace(par, doppler_center=offset_hz,
                      doppler_max=min(par.doppler_max, par.max_sat_doppler))
    near = [p for p in par.prns if p in expected]
    wide = [p for p in par.prns if p not in expected]
    groups: Dict[float, List[int]] = {}
    for p in wide:
        span = min(par.doppler_max, _doppler_limit(par.system, p)) if known else par.doppler_max
        groups.setdefault(span, []).append(p)
    if not near and list(groups) == [par.doppler_max]:
        return acquire(iq, par, **kw)
    parts = [acquire(iq, replace(par, prns=prns, doppler_max=span), **kw)
             for span, prns in groups.items()]
    parts += [acquire(iq, replace(par, prns=[p], doppler_center=expected[p],
                                  doppler_max=EXPECTED_SPAN), **kw) for p in near]
    res = parts[0]
    res.params = par
    by_prn = {k.prn: k for part in parts for k in part.channels}
    res.channels = [by_prn[p] for p in par.prns]
    check_plausibility(res, offset_hz, offset_source, offset_prior)
    return res


def search_job(iq: np.ndarray, start: int, fs: float, prns: Sequence[int],
               stages: Sequence[int], min_sats: int, system: str = "gps",
               offset_hz: Optional[float] = None, offset_source: str = "",
               offset_prior: bool = False,
               expected: Optional[Dict[int, float]] = None, measured: bool = False) -> dict:
    """Searches in iq (runs in its own process). Stages: integration times [ms].

    The next stage only runs if fewer than min_sats were found. Galileo uses
    whole 4 ms code periods (at least 40 ms), BeiDou 10 ms periods (at least 80 ms). offset_hz: receiver frequency
    offset known from the clock drift of the position fix or from an earlier
    GPS search (same oscillator); it replaces the estimate of this search in
    the plausibility check. offset_prior: offset_hz is only a stored start
    value, checked against the detections (see check_plausibility).
    expected: Doppler of a satellite [Hz, with the receiver offset] from its
    orbit; only ±EXPECTED_SPAN Hz around it are searched. measured: offset_hz
    is known to some 10 Hz, so the others are searched only as far around it as
    satellites can be (max_sat_doppler, more would be implausible anyway).
    """
    from . import acquisition
    from .acquisition import AcqParams, acquire
    acquisition.FFT_WORKERS = SEARCH_FFT_WORKERS
    n = samples_per_ms(fs)
    t0 = time.time()
    best, seen = None, []
    offset, reliable, given = None, False, False
    for ms in stages:
        ms = search_ms(system, ms)
        if iq.size < ms * n:
            continue
        if system == "galileo":
            par = gal.acq_params(fs, ms=ms, prns=list(prns))
        elif system == "beidou":
            par = bds.acq_params(fs, ms=ms, prns=list(prns))
        elif system == "b1i":
            par = b1i_mod.acq_params(fs, ms=ms, prns=list(prns))
        elif system == "glonass":
            par = glo.acq_params(fs, ms=ms, prns=list(prns))
        elif system in L2_BAND:
            # 25-Hz steps make this search long; a known receiver offset (clock drift of
            # the position fix) leaves only the Doppler of the satellites
            known = {} if offset_hz is None or offset_prior else \
                dict(doppler_center=offset_hz, doppler_max=4500.0)
            par = l2c_mod.acq_params(fs, ms=ms, prns=list(prns), **known)
        elif system in OWN_BANDS:
            par = BAND_MODULES[system].acq_params(
                fs, ms=ms, prns=list(prns))
        else:
            par = AcqParams(fs=fs, ms=ms, prns=list(prns))
        res = _search_around(iq, par, start, offset_hz, offset_source, offset_prior,
                             expected or {}, measured)
        taken = offset_hz is not None and res.offset_hz == offset_hz
        found = [{"prn": k.prn, "system": system, "doppler": float(k.doppler),
                  "code_start": float(start + k.code_phase_samples),
                  "cn0": float(k.cn0_dbhz), "ms": ms} for k in res.channels if k.ok]
        if best is None or len(found) >= len(best):
            seen = [{"prn": k.prn, "ok": bool(k.ok), "detected": bool(k.detected),
                     "significance": float(k.significance), "doppler": float(k.doppler),
                     "cn0": float(k.cn0_dbhz) if k.detected else None}
                    for k in res.channels]
        if best is None or len(found) > len(best):
            best = found
            offset, reliable = res.offset_hz, bool(res.offset_reliable)
            given = taken
        if len(best) >= min_sats:
            break
    return {"found": best or [], "channels": seen, "compute_time": time.time() - t0,
            "stages": list(stages), "prns": len(prns), "system": system,
            "offset_hz": offset, "offset_reliable": reliable,
            "offset_given": given, "offset_source": offset_source,
            "prior_rejected": offset_prior and offset_hz is not None and not given}


# ---------------------------------------------------------------------------
# Receiver
# ---------------------------------------------------------------------------
@dataclass
class LiveParams:
    fs: float = 4e6
    buffer_s: float = 3.0              # ring buffer
    window_s: float = 36.0             # stored tracking data per channel
    interval: float = 1.0              # position every … s
    first_search_ms: Sequence[int] = (20, 200)
    research_ms: int = 200
    research_every_s: float = 30.0
    min_sats: int = 4
    max_channels: int = 12
    nav_every_s: float = 2.0
    mask_deg: float = 5.0
    ionosphere: bool = True
    troposphere: bool = True
    reference: Optional[str] = po.REFERENCE_LOCATOR
    average_s: float = 30.0            # summary over the last … s
    cache: Optional[str] = None        # path of the ephemeris cache (None = off)
    wait_for_search: bool = False      # replay: hold the signal until the search is done
    process_for_search: bool = True
    guard: bool = True                 # jamming and spoofing guard (stage 6A)
    spaceweather: bool = True          # stage 8: space weather files as context and weighting
    spaceweather_dir: Optional[str] = None
    guard_params: gd.GuardParams = field(default_factory=gd.GuardParams)
    # stage 6C: Kalman filter, carrier smoothing, Doppler velocity
    estimator: es.EstimatorParams = field(default_factory=es.EstimatorParams)
    # live: give up a channel only after 4 s of weakness (bridges short shadowing)
    track: TrackParams = field(default_factory=lambda: TrackParams(loss_duration=4.0))
    systems: Sequence[str] = ("gps",)  # "gps", "galileo" (6B), "beidou" (7) – searched in turn
    isb: str = "auto"                  # GPS–Galileo receiver bias (see position.Corrections)
    d2: bool = True                    # apply the BeiDou D2 corrections of the GEOs (beta)
    # stored clock drift of an earlier fix as start value of the frequency offset
    # before the first position: {"offset_hz": …, "offset_source": …} (GUI settings)
    offset_prior: Optional[dict] = None
    # OSNMA (stage 6B step 6): check the Galileo navigation data; files from the
    # GSC OSNMA server (public key, Merkle tree) are read from this folder
    osnma: bool = True
    osnma_dir: Optional[str] = None
    osnma_log: Optional[str] = None            # append the Galileo pages (JSON lines)
    # EGNOS/SBAS (stage 6D): track the SBAS satellites and apply their corrections
    sbas: bool = False
    sbas_test: bool = False            # use corrections even while type 0 is sent
    sbas_ranging: bool = False         # SBAS satellites as additional ranging sources
    sbas_ranging_anyway: bool = False  # … even with URA 15 ("do not use for ranging")
    # stage 7: search only satellites that the almanac puts above predict_min_el;
    # every full_search_every-th search of a system checks all PRNs again
    predict: bool = True
    predict_min_el: float = -5.0
    full_search_every: int = 4
    # L5 band live (10 MS/s: tracking 2.5 times as expensive, a full search 130–160 s;
    # 30-min live run of 18 Dec 2026): full searches are rarer, satellites flagged
    # unhealthy are released at the load limit and looked at again after release_s, and with min_sats healthy satellites a search is followed by a pause
    # of search_pause times its own duration
    full_search_every_l5: int = 12
    release_unhealthy: bool = True
    release_s: float = 3600.0
    search_pause: float = 2.0
    # epochs whose geometry is this weak are dropped: the 60-min live test fed
    # fixes with PDOP 749 and 3592 to the display and the guard – 800–1800 km off
    max_pdop: float = 100.0
    # stage 11: online ADS-B data of the aircraft in the region as a guard source
    # (live with the HackRF only: the data is of now, not of a recording). The
    # query sends the centre rounded to adsb_round_deg; None = the first fix.
    adsb: bool = False
    adsb_source: str = "adsb.lol"
    adsb_radius_nm: float = 150.0
    adsb_interval_s: float = 300.0
    adsb_round_deg: float = 0.5
    adsb_center: Optional[Tuple[float, float]] = None
    adsb_fetch: Optional[Callable] = None      # tests: replaces the online query
    # stage 12: satellite status. The status in the signal is written every
    # satstatus_every_s to satstatus_file (None: live with the HackRF
    # satstatus.json in the data folder, second HackRF satstatus_b.json; on recordings
    # none; "" = off);
    # satstatus_online adds the operators' pages (opt-in).
    satstatus_file: Optional[str] = None
    satstatus_every_s: float = 60.0
    satstatus_online: bool = False
    satstatus_fetch: Optional[Callable] = None  # tests: url → page
    satstatus_cache: Optional[str] = None       # folder of the pages (None: data folder)
    # stage 16: second HackRF – its receiver only tracks and decodes, the first one
    # computes the joint position
    positioning: bool = True
    label: str = ""                             # prefix of its messages, e.g. "B"


@dataclass
class LiveChannel:
    tracker: ChannelTracker
    begin: int                                     # start sample
    sid: int = 0                                   # satellite id (Galileo 100, BeiDou 400 + PRN)
    pages: Dict[int, inav.Page] = field(default_factory=dict)   # Galileo: by absolute period
    subframes: Dict[int, nv.Subframe] = field(default_factory=dict)   # by TOW count
    frames: Dict[int, bcnav1.Frame] = field(default_factory=dict)   # BeiDou: by absolute period
    d1: Dict[int, "d1nav.D1Subframe"] = field(default_factory=dict)  # B1I: by absolute period
    glo_strings: int = 0                           # GLONASS: strings in the window
    glo_have: list = field(default_factory=list)   # … and their numbers m
    glo_msgs: list = field(default_factory=list)   # … and the strings themselves
    l5msgs: Dict[int, object] = field(default_factory=dict)   # L5 band: by absolute period
    l5note: str = ""                               # L5 band: state of the ephemeris
    time_mark: Optional[tuple] = None              # (absolute code period, transmit time)
    shared: Optional[tuple] = None                 # … calculated, not decoded (_share_time)
    eph: Optional[dict] = None
    eph_source: str = ""
    week: Optional[int] = None
    next_nav: int = 0
    flagged: bool = False                          # unhealthy satellite already reported
    has_seen: set = field(default_factory=set)     # E6: page starts already collected [s]

    @property
    def prn(self) -> int:
        """Satellite id (GPS: PRN, Galileo: 100 + PRN, BeiDou: 400 + PRN)."""
        return self.sid or self.tracker.prn

    @property
    def system(self) -> str:
        return self.tracker.SYSTEM

    @property
    def gps(self) -> bool:
        return self.system == "gps"

    @property
    def galileo(self) -> bool:
        return self.system == "galileo"

    @property
    def beidou(self) -> bool:
        return self.system == "beidou"

    @property
    def b1i(self) -> bool:
        return self.system == "b1i"

    @property
    def d1msg(self) -> bool:
        """The D1/D2 message: B1I, B3I (stage 19) and B2I (stage 22)."""
        return self.system in ("b1i", "b3i", "b2i")

    @property
    def glonass(self) -> bool:
        """L1OF or L2OF (stage 21): the same message."""
        return self.system in ("glonass", "g2")

    @property
    def l5band(self) -> bool:
        """A signal of the L5, E5b or L2 band."""
        return self.system in OWN_BANDS

    @property
    def periods_per_s(self) -> int:
        return SYSTEM_INFO[self.system][1]


def _clock_text(second_of_week: float) -> str:
    t = second_of_week % 86400
    return f"{int(t // 3600):02d}:{int(t % 3600 // 60):02d}:{int(t % 60):02d}"


def seen_from(z: dict, eph: Optional[dict], last: Optional[po.Solution]) -> dict:
    """A channel's state with what the last position says about its satellite."""
    prn = z["prn"]
    az_el = last.az_el.get(prn) if last else None
    if az_el is None and eph is not None and last is not None:
        az_el = po.azimuth_elevation(last.ecef, po.satellite_position(eph, last.t_gps))
    return dict(z, az=az_el[0] if az_el else None, el=az_el[1] if az_el else None,
                used=bool(last and prn in last.sats),
                residual=last.residuals.get(prn) if last else None)


def second_receiver(source: Source, par: LiveParams,
                    message: Optional[Callable[[str], None]] = None):
    """Stage 16: the receiver of the second HackRF. In real time it gets a process of its
    own (secondprocess); a replay as fast as possible stays in this one, where both
    recordings advance in step."""
    if not source.blocking and isinstance(source, (HackRFSource, FileSource)):
        from .secondprocess import RemoteReceiver
        return RemoteReceiver(source, par, message)
    return LiveReceiver(source, par, message)


def other_programs(pid: Optional[int] = None) -> Optional[float]:
    """Cores in use by all programs but this one and its helper processes (mean of about the
    last minute). macOS only: elsewhere `ps` gives the mean since the start of each process."""
    if sys.platform != "darwin":
        return None
    try:
        text = subprocess.run(["ps", "-Ao", "pid=,ppid=,pcpu="], capture_output=True, text=True,
                              timeout=10, env=dict(os.environ, LC_ALL="C")).stdout
        rows = [(int(a), int(b), float(c)) for a, b, c in map(str.split, text.splitlines())]
    except (OSError, ValueError, subprocess.SubprocessError):
        return None
    own, size = {os.getpid() if pid is None else pid}, 0
    while len(own) > size:
        size = len(own)
        own |= {a for a, b, _ in rows if b in own}
    return sum(c for a, _, c in rows if a not in own) / 100.0


class LiveReceiver:
    """Processes a source continuously. All methods run in one thread."""

    def __init__(self, source: Source, par: Optional[LiveParams] = None,
                 message: Optional[Callable[[str], None]] = None):
        self.source = source
        self.par = par or LiveParams(fs=source.fs)
        self.par.track.fs = self.par.fs = source.fs
        self.fs = source.fs
        self.ring = RingBuffer(self.fs, self.par.buffer_s)
        # B1I band of a WideSource: its own ring on the same sample axis
        self.ring_b1i: Optional[RingBuffer] = None
        self._b1i_note = ""
        if "b1i" in self.par.systems:
            if hasattr(source, "take_band"):
                self.ring_b1i = RingBuffer(self.fs, self.par.buffer_s)
            else:
                self.par.systems = tuple(x for x in self.par.systems if x != "b1i")
                self._b1i_note = ("BeiDou B1I needs the wideband mode (20 MS/s, --wide) – "
                                  "left out")
        self.channels: Dict[int, LiveChannel] = {}
        self.lost: Dict[int, str] = {}
        self.cache = EphemerisCache(self.par.cache)
        self.cached = self.cache.valid(gps_seconds(source.reference_time)) \
            if self.par.cache else {}
        self.iono: Optional[dict] = self.cache.iono_utc if self.par.cache else None
        self.solutions: deque = deque(maxlen=3600)
        self.pos_channels: List[po.Channel] = []
        self.estimator = es.Estimator(self.fs, self.par.estimator, self.par.interval)
        self.t0: Optional[float] = None
        self.next_pos = 0
        self.next_search = int(0.1 * self.fs)
        self.searches = 0
        self._stop: Optional[threading.Event] = None    # set: run() is to end
        self._search = None
        self._search_info: Optional[dict] = None    # the running (or last) search
        self.search_seen: Dict[int, dict] = {}      # newest search result per satellite
        self.search_log: deque = deque(maxlen=50)
        self.search_threshold = AcqParams().z_threshold
        # details for tabs 2–5 of the user interface (livedetail): None or
        # (views, selected satellite); set by the interface, read in state()
        self.detail: Optional[tuple] = None
        self._ex = None
        self.first_fix_s: Optional[float] = None
        self.note = "waiting for data …"
        self.week: Optional[int] = None
        self.space = None                  # stage 8: spaceweather.Conditions
        self._space_next = 0.0             # signal time of the next look-up [s]
        self.adsb = None                   # stage 11: adsb.Watch
        self._adsb_thread: Optional[threading.Thread] = None
        self._adsb_stop = threading.Event()
        self._adsb_lock = threading.Lock()
        self._adsb_new: list = []          # results of the query thread (assessment or error)
        self._adsb_state: Optional[dict] = None
        self._adsb_center: Optional[Tuple[float, float]] = None
        # stage 20: own reception of aircraft; returns the newest list (modes.Reception.data) or None
        self.own_aircraft: Optional[Callable[[], Optional[dict]]] = None
        self._own_watch = None
        self._own_next = 0
        self._own_running = False
        self.satstatus = satstatus.SignalStatus()          # stage 12
        self._sat_operator: dict = {}
        self._sat_notes: List[str] = []
        self._sat_findings: List[dict] = []
        self._sat_next = 0.0
        self._sat_thread: Optional[threading.Thread] = None
        self._sat_new: list = []
        self._sat_info: Optional[dict] = None
        self.bds_hea: Dict[int, int] = {}                  # BeiDou: health words of the almanac
        self.satstatus_path = self.par.satstatus_file
        if self.satstatus_path is None:
            # the second HackRF sees other signals: a file of its own (they would overwrite
            # each other's)
            name = "satstatus_b.json" if self.par.label else "satstatus.json"
            self.satstatus_path = (os.path.join(satstatus.default_dir(), name)
                                   if self._realtime() else "")
        self._iono_seen: set = set()
        self._iono_source = "cache" if self.iono is not None else ""
        self._peaks = None
        self.next_look = int(1.0 * self.fs)
        self.next_peaks = int(15.0 * self.fs)
        self.guard: Optional[gd.Guard] = None
        if self.par.guard:
            ref = None
            if self.par.reference:
                f = po.maidenhead_square(self.par.reference)
                ref = po.lla_to_ecef(f["lat"], f["lon"], 0.0)
            self.guard = gd.Guard(self.fs, self.par.guard_params,
                                  source.fmt.full_scale, ref,
                                  message=lambda t, text: self.report(text))
        self._message = message
        self.messages: deque = deque(maxlen=200)
        self.osnma: Optional[osnma.Receiver] = None
        self._osnma_notes: List[str] = []
        if self.par.osnma and "galileo" in self.par.systems:
            mat, self._osnma_notes = osnma.load_material(self.par.osnma_dir)
            self.osnma = osnma.Receiver(**mat, log=self.par.osnma_log)
        self.sbas: Optional[sbas.LiveSbas] = None
        self._sbas_search = None
        self.next_sbas_search = int(10.0 * self.fs)
        self._sbas_retry_after_fix = False
        if self.par.sbas:
            self.sbas = sbas.LiveSbas(self.fs, self.par.track, self.par.sbas_test,
                                      window_s=self.par.window_s, report=self.report)
        self._new: List[str] = []
        self._overruns_seen = 0
        self._dropped_seen = 0
        self._recent_losses: List[dict] = []
        self._reacq: List[dict] = []
        self._jump_until = -1.0
        self.jumps = 0
        self._next_fade = 0
        self.data_gaps: List[dict] = []          # (t, satellites) of every bridged gap
        self._wall0: Optional[float] = None
        self._lag: deque = deque()                 # (signal time, wall clock − signal)
        self._short_seen = 0.0
        self._weak_noted = False
        self._full_noted = False
        self.compute_time = 0.0
        self._last = deque(maxlen=200)      # (signal time, compute time) for the load (~10 s)
        self.ggto: Optional[dict] = None    # GST − GPS (Galileo word 10)
        self.bgto: Optional[dict] = None    # BDT − GPS (B-CNAV1 subframe 3, page 3)
        self.bdgim: Optional[dict] = None   # BeiDou ionosphere (B-CNAV1 page 1)
        self.nequick: Optional[dict] = None  # Galileo ai0–ai2 for NeQuick G (I/NAV word 5)
        self.b1i_iono: Optional[dict] = None  # BeiDou Klobuchar of D1 (if no BDGIM)
        self.d2 = d2nav.D2Corrections()        # BeiDou GEO corrections (beta)
        # stage 17: HAS corrections received on E6 (for the partner's position)
        self.has_col = has_mod.HasCollector()
        self.has_corr = has_mod.HasCorrections() if "e6" in self.par.systems else None
        self._has_used = 0
        self._e6_pages: Dict[int, list] = {}   # E6: newest (second, page or None for dummy)
        self._d2_counts = (0, 0)
        self.leap_other: Optional[int] = None   # GPS − UTC from Galileo or BeiDou
        self.almanac = alm_mod.AlmanacStore(self.cache.almanacs if self.par.cache else None)
        self._almanac_new = 0
        self._searches_of: Dict[str, int] = {}      # searches per system (full search cycle)
        self._next_system = 0               # searches alternate between the systems
        self._slow, self._slow_until, self._slow_dropped = False, -1.0, 0   # _search_speed()
        self._refused: Dict[int, tuple] = {}        # found, no computing time: (result, time)
        self._next_refused = 0.0
        self._long_started = False          # L5/E5b band: order after the short searches chosen
        self._released: Dict[int, float] = {}       # unhealthy satellites: not searched until …
        self._next_release = 0.0
        self.gps_offset_hz: Optional[float] = None  # from the last reliable GPS search
        self.partner: Optional["LiveReceiver"] = None   # stage 16: second HackRF
        self.tie = None                                 # twodev.LiveTie (both share it)
        self._gap_dropped = 0                           # source.dropped at the last gap
        if self._b1i_note:
            self.report(self._b1i_note)
        if self.cached:
            self.report(f"ephemerides from the cache: "
                        f"{', '.join(po.sat_label(i) for i in sorted(self.cached))}")

    # ---- helpers -----------------------------------------------------------
    def attach(self, partner: "LiveReceiver", sync: bool = False,
               guess_s: float = 0.0) -> None:
        """Stage 16: a second HackRF whose satellites join this receiver's position.
        guess_s: start guess of t_B − t_A [s] (difference of the stream starts)."""
        from . import twodev
        self.partner = partner
        partner.par.positioning = False
        self.tie = partner.tie = twodev.LiveTie(sync=sync, guess_s=guess_s)

    def report(self, text: str) -> None:
        if self.par.label:
            text = f"{self.par.label}: {text}"
        line = f"{self.ring.end / self.fs:7.1f} s  {text}"
        self.messages.append(line)
        self._new.append(line)
        if self._message:
            self._message(line)

    def _ring(self, system: str) -> RingBuffer:
        return self.ring_b1i if system == "b1i" and self.ring_b1i is not None else self.ring

    def _executor(self):
        if self._ex is None:
            if self.par.process_for_search:
                try:
                    import multiprocessing as mp
                    self._ex = ProcessPoolExecutor(1, mp_context=mp.get_context("spawn"),
                                                   initializer=_search_process)
                except (OSError, ValueError):
                    self._ex = None
            if self._ex is None:
                self._ex = ThreadPoolExecutor(1)
        return self._ex

    # ---- main step ---------------------------------------------------------
    def step(self, max_blocks: int = 8) -> int:
        """Fetches available blocks and processes them. Returns the number of blocks."""
        if self.par.wait_for_search and self._search is not None:
            self._check_search(wait=True)
        if self.par.wait_for_search and self._peaks is not None:
            self._check_peaks(wait=True)
        if self.partner is not None:
            self.partner.step(max_blocks)
        blocks = self.source.fetch(max_blocks)
        for start, iq in blocks:
            t = time.time()
            self.ring.write(start, iq)
            if self.ring_b1i is not None:
                band = self.source.take_band(start)
                self.ring_b1i.write(start, band if band is not None
                                    else np.zeros(iq.size, np.complex64))
            for lc in self.channels.values():
                lc.tracker.advance(self.ring.end)
            if self.sbas is not None:
                self.sbas.advance(self.ring.end)
                self.sbas.feed(self._gps_time_of)
                self._check_sbas_search()
            self._overruns()
            self._behind()
            self._search_speed()
            self._losses()
            self._fade_check()
            self._reacquire()
            self._guard_step()
            self._check_search()
            self._take_refused()
            self._navigation()
            self._position()
            self._sat_status()
            self._own_reception()
            self._release_unhealthy()
            dt = time.time() - t
            self.compute_time += dt
            self._last.append((iq.size / self.fs, dt))
            if self.par.wait_for_search and self._search is not None:
                self._check_search(wait=True)
            if self.par.wait_for_search and self._peaks is not None:
                self._check_peaks(wait=True)
        return len(blocks)

    OTHERS_EVERY_S = 60.0
    _others: Optional[threading.Thread] = None
    _others_text, _others_next = "", 0.0

    def _ask_others(self) -> None:
        """Behind real time: was it other programs? Asked in a thread, reported by _behind()."""
        if self._others is not None or time.monotonic() < self._others_next:
            return
        self._others_next = time.monotonic() + self.OTHERS_EVERY_S

        def ask():
            n = other_programs()
            if n is not None:
                self._others_text = (f"other programs on this computer use {n:.1f} "
                                     f"of {os.cpu_count()} cores")
        self._others = threading.Thread(target=ask, daemon=True)
        self._others.start()

    WALL_START_S, WALL_WINDOW_S = 6.0, 3.0      # comparison of signal and wall clock [s]

    def _behind(self) -> None:
        """Blocks the source dropped because the receiver fell behind real time,
        and (live) signal that went missing before it reached us: the signal
        received plus the backlog must keep pace with the wall clock."""
        if not self.source.blocking and isinstance(self.source, (HackRFSource, WideSource)):
            now = time.time()
            got = (self.ring.end + self.source.backlog) / self.fs
            # Delays in the pipe come and go, lost samples stay lost: the smallest
            # deficit of the last seconds counts. The HackRF and its process start up
            # unevenly, so the comparison begins after that.
            end = self.ring.end / self.fs
            self._lag.append((end, now - got))
            while self._lag[0][0] < end - self.WALL_WINDOW_S:
                self._lag.popleft()
            lag = min(x for _, x in self._lag)
            if self._wall0 is None:
                if end >= self.WALL_START_S:
                    self._wall0 = lag
            else:
                short = lag - self._wall0
                if self.guard:
                    self.guard.wall_deficit(short)
                if short > self._short_seen + 0.2:
                    self.report(f"signal {short - self._short_seen:.2f} s shorter than the time "
                                f"that passed – samples lost before the receiver "
                                f"(USB or split process)")
                    if self.guard:
                        self.guard.samples_lost(self.ring.end / self.fs, short - self._short_seen)
                    self._short_seen = short
        d = self.source.dropped
        if d > self._dropped_seen + 0.05 * self.fs:
            self.report(f"receiver behind real time: {(d - self._dropped_seen) / self.fs:.1f} s "
                        f"of signal dropped (compute load {100 * (self.load() or 0):.0f} %) – "
                        f"channels may be lost")
            self._dropped_seen = d
            self._ask_others()
        if self._others is not None and not self._others.is_alive():
            self._others = None
            if self._others_text:
                self.report(self._others_text)
            self._others_text = ""

    def _room(self) -> Optional[int]:
        """How many more channels fit below MAX_LOAD (None: no limit known yet)."""
        src = getattr(self, "source", None)
        if src is None or src.blocking or not hasattr(self, "_last"):
            return None                         # replay as fast as possible: no real time
        load = self.load()
        sig = sum(a for a, _ in self._last)
        if load is None or sig < 5.0 or load < 0.75 * MAX_LOAD:
            return None
        per = LOAD_PER_CHANNEL * self.fs / 4e6            # tracking cost grows with fs
        return max(0, int((MAX_LOAD - load) / per))

    def _overruns(self) -> None:
        """The HackRF counts dropped USB transfers ("overruns"). The stream
        just gets shorter, so every tracked signal jumps by an unknown number
        of samples: say so at once (instead of a puzzling burst of losses and
        guard alarms) and search again soon."""
        n = (self.source.info or {}).get("overflows")
        if n is None or n == self._overruns_seen:
            return
        new = n - self._overruns_seen
        self._overruns_seen = n
        longest = self.source.info.get("longest_bytes")
        self.report(f"HackRF: {new} overrun{'s' if new > 1 else ''} – samples lost on "
                    f"USB" + (f" (longest so far {longest} bytes)" if longest else "")
                    + ", the signal jumps; channels may be lost and are searched again")
        if self._search is None:
            self.next_search = min(self.next_search, self.ring.end + int(1.0 * self.fs))

    def _loss_entry(self, sid: int, lc: "LiveChannel") -> Optional[dict]:
        """What a re-acquisition needs of a lost channel (None if it never tracked
        properly)."""
        v = lc.tracker
        nn = v.k - v.k0
        dop = _doppler_before_fade(v.data["cn0"][:nn], v.data["f_carrier"][:nn],
                                   lc.periods_per_s) if nn > 0 else None
        if dop is None or v.bit_boundary is None:
            return None
        return {"t": self.ring.end / self.fs, "sid": sid, "prn": v.prn, "system": lc.system,
                "doppler": dop, "eph": lc.eph, "eph_source": lc.eph_source, "week": lc.week}

    def _losses(self) -> None:
        lost = []
        lost_sids = []
        for prn, lc in list(self.channels.items()):
            if lc.tracker.active:
                continue
            del self.channels[prn]
            x = self._loss_entry(prn, lc)
            if x is not None:                                      # was tracking properly
                lost.append(x)
            self.lost[prn] = lc.tracker.status
            # diagnosis: C/N0 shortly before the loss and before that
            v = lc.tracker
            n = v.k - v.k0
            cn0 = v.data["cn0"][:n]
            per_s = lc.periods_per_s
            recent = cn0[-int(v.par.loss_duration * per_s):]
            before = cn0[-12 * per_s:-int(v.par.loss_duration * per_s)]
            parts = []
            for name, x in (("last", recent), ("before", before)):
                x = x[np.isfinite(x)]
                if x.size:
                    parts.append(f"{name} {np.median(x):.0f}")
            level = self.source.info.get("dbfs")
            info = ("C/N0 " + ", ".join(parts) + " dB-Hz") if parts else ""
            if level is not None:
                info += f"; level {level:.1f} dBFS"
            self.report(f"{sat_text(prn)}: {lc.tracker.status}" + (f" ({info})" if info else ""))
            lost_sids.append(prn)
            # search for lost satellites again soon
            if self._search is None:
                self.next_search = min(self.next_search, self.ring.end + int(1.0 * self.fs))
        if lost:
            self._jump_check(lost)
        if self.guard:
            # reported after the jump check: losses in a data gap are no finding
            for sid in lost_sids:
                self.guard.loss(self.ring.end / self.fs, sid)

    # ---- guard (stage 6A) --------------------------------------------------
    def _guard_step(self) -> None:
        g = self.guard
        if g is None:
            return
        self._check_peaks()
        if self.ring.end < self.next_look:
            return
        self.next_look = self.ring.end + int(1.0 * self.fs)
        t = self.ring.end / self.fs
        iq, _ = self.ring.latest(g.par.fft * g.par.blocks)
        g.spectrum(t, iq)
        cn0 = {}
        for prn, lc in self.channels.items():
            v = lc.tracker
            n = v.k - v.k0
            if v.bit_boundary is None or n < 1:
                continue                                 # still settling
            c = v.data["cn0"][max(0, n - 400):n]
            c = c[np.isfinite(c)]
            if c.size:
                cn0[prn] = float(c[-1])
        g.channels(t, cn0)
        # double peaks: regularly, when no search is running
        if (self.ring.end >= self.next_peaks and self._search is None
                and self._peaks is None and cn0):
            ms = g.par.peaks_ms
            iq, start = self.ring.latest(ms * samples_per_ms(self.fs))
            chans = []
            for prn in cn0:
                if po.system_of(prn) != "gps":
                    continue                             # peak search: GPS C/A only
                v = self.channels[prn].tracker
                n = v.k - v.k0
                chans.append((prn, float(v.data["f_carrier"][n - 1]),
                              float(v.data["sample"][n - 1])))
            if chans:
                self._peaks = self._executor().submit(gd.peak_job, iq, start, self.fs, chans, ms)
            self.next_peaks = self.ring.end + int(g.par.peaks_every_s * self.fs)

    def _check_peaks(self, wait: bool = False) -> None:
        if self._peaks is None or not (wait or self._peaks.done()):
            return
        try:
            res = self._peaks.result()
        except (BrokenProcessPool, OSError, RuntimeError):
            res = None
        self._peaks = None
        if res and self.guard:
            self.guard.peaks(self.ring.end / self.fs, res["results"])

    # ---- satellite search --------------------------------------------------
    def _healthy(self) -> int:
        """Channels that can serve the position: ephemeris there, not flagged."""
        return sum(1 for lc in self.channels.values()
                   if lc.eph is not None and lc.eph.get("health", 0) == 0)

    def _release_unhealthy(self) -> None:
        """L5 band in real time: a satellite flagged unhealthy is not used, but costs
        as much computing as any other. When the compute load limits the channels
        (_room), the weakest one is released, then the load is measured anew. Below
        that limit they stay: their signals help to notice data gaps (live run of
        18 Dec 2026: with all of them released, gaps were noticed 3 s late). Never
        during a data gap, whose bridging counts on all channels."""
        t = self.ring.end / self.fs
        if not self.par.release_unhealthy or self.source.blocking \
                or t <= self._jump_until or self._reacq or t < self._next_release \
                or len(self.channels) <= self.par.min_sats + 1 or self._room() is None:
            return
        bad = [(self._level_of(lc), sid) for sid, lc in self.channels.items()
               if lc.flagged and lc.system in OWN_BANDS and (lc.eph or {}).get("health", 0)]
        if not bad:
            return
        sid = min(bad)[1]
        del self.channels[sid]
        self._released[sid] = t + self.par.release_s
        self._next_release = t + 12.0                # the load is a mean over ~10 s
        self.lost[sid] = "unhealthy – released"
        self.report(f"{sat_text(sid)}: released – unhealthy, compute load "
                    f"{100 * (self.load() or 0):.0f} % (looked at again in "
                    f"{self.par.release_s / 60:.0f} min)")

    @staticmethod
    def _level_of(lc: "LiveChannel") -> float:
        """Median C/N0 of the last 10 s [dB-Hz]."""
        v = lc.tracker
        c = v.data["cn0"][:v.k - v.k0][-10 * lc.periods_per_s:]
        c = c[np.isfinite(c)]
        return float(np.median(c)) if c.size else 0.0

    def _check_search(self, wait: bool = False) -> None:
        if self._search is not None:
            while wait and not self._search.done():     # replay: until done or stopped
                if self._stop is not None and self._stop.is_set():
                    return
                futures_wait([self._search], timeout=0.1)
            if not self._search.done():
                return
            try:
                res = self._search.result()
            except (BrokenProcessPool, OSError, RuntimeError) as e:
                self.report(f"search process not available ({type(e).__name__}) – "
                            f"searching in a thread")
                self._ex = ThreadPoolExecutor(1)
                self.par.process_for_search = False
                self._search = None
                self.searches -= 1
                self.next_search = self.ring.end
                return
            self._search = None
            livedetail.remember_search(self, res, self._search_info or {})
            self._adopt(res)
            if not self.source.blocking and res.get("system") in OWN_BANDS \
                    and self.searches >= len(self.par.systems) \
                    and self._healthy() >= self.par.min_sats:
                # enough for a position: no back-to-back searches
                pause = self.par.search_pause * res["compute_time"]
                self.next_search = max(self.next_search, self.ring.end + int(pause * self.fs))
        if self.ring.end < self.next_search or self._peaks is not None:
            return
        systems = list(self.par.systems) or ["gps"]
        if self.searches == len(systems) > 1 and not self._long_started \
                and systems[0] in OWN_BANDS:
            self._long_started = True
            # the short searches are through: the long one first where most is missing
            count = {s: sum(lc.system == s for lc in self.channels.values()) for s in systems}
            # (GPS L5 last: its satellites are flagged unhealthy and give no position yet)
            self._next_system = systems.index(min(systems, key=lambda s: (s == "l5", count[s])))
        if self.channels:
            self._quick_until = None
        elif self._quick_until is None and self._kept_offset is not None:
            self._quick_until = self.ring.end + int(self.QUICK_S * self.fs)
            self._next_system = 0             # all satellites lost: the quickest system first
        # … and at first only satellites whose Doppler is known: a wide search would hold
        # up the others (live 23 Dec 2026: 57 s)
        quick = not self.channels and self._quick_until is not None and self.par.predict \
            and self.ring.end < self._quick_until
        system = systems[self._next_system % len(systems)]
        all_prns = SYSTEM_INFO[system][2]
        t = self.ring.end / self.fs
        free = [p for p in all_prns if po.sat_id(system, p) not in self.channels
                and self._released.get(po.sat_id(system, p), -1.0) <= t]
        if not free or len(self.channels) >= self.par.max_channels:
            self._next_system += 1
            self.next_search = self.ring.end + int(self.par.research_every_s * self.fs)
            return
        first = self.searches < len(systems)
        room = self._room()
        if room == 0 and len(self.channels) >= self.par.min_sats:
            if not self._full_noted:
                self.report(f"compute load {100 * self.load():.0f} % – no further satellites "
                            f"searched (real-time limit {100 * MAX_LOAD:.0f} %)")
                self._full_noted = True
            self.next_search = self.ring.end + int(self.par.research_every_s * self.fs)
            return
        self._full_noted = False
        count = self._searches_of.get(system, 0)
        self._searches_of[system] = count + 1
        skipped, why, full = [], "", True
        every = max(1, self.par.full_search_every_l5 if system in OWN_BANDS
                    else self.par.full_search_every)
        if self.par.predict and (quick or count % every != every - 1):
            full = False
            free, skipped, why = self._predict(system, free)
            livedetail.remember_skipped(self, system, skipped)
        stages = tuple(self.par.first_search_ms) if first else (self.par.research_ms,)
        if first and system in OWN_BANDS and not self.source.blocking:
            # L5 and E5b band: what the short stage finds is tracked at once. The long
            # stage took 81 to 195 s (live 18 and 19 Dec 2026) and held up even
            # satellites found before; it follows as a search of its own
            stages = stages[:1]
        stages = tuple(search_ms(system, m) for m in stages)
        n = max(stages) * samples_per_ms(self.fs)
        if self.ring.end - int(0.1 * self.fs) < n:
            self._searches_of[system] = count         # not enough signal yet
            return
        if not free:                                  # all predicted below the horizon
            self.report(f"satellite search {SYSTEM_INFO[system][3]}: all {len(skipped)} free "
                        f"PRNs below the horizon ({why}) – skipped")
            self._next_system += 1
            self.next_search = self.ring.end + int(self.par.research_every_s * self.fs)
            return
        iq, start = self._ring(system).latest(n)
        # satellites of the other system count too: stop the staged search earlier
        others = sum(1 for lc in self.channels.values() if lc.system != system)
        min_sats = max(2, self.par.min_sats - others) if others else self.par.min_sats
        if first and system in OWN_BANDS and len(systems) > 1:
            # L5 band: the first position comes from E5a and B2a together – the long
            # stage for a fourth satellite of one system took 195 s (live 18 Dec 2026);
            # it follows in the later searches
            min_sats = min(min_sats, 2)
        offset, source, prior = self._search_offset(system)
        # with a measured receiver offset the orbits tell where to look; every
        # full search looks everywhere again
        measured = offset is not None and not prior and source != "the GPS search"
        expected = {} if full or not measured else \
            {p: d + offset for p, d in self._orbit_dopplers(system, free).items()}
        if quick:
            free = [p for p in free if p in expected] or free
        self._search = self._executor().submit(search_job, iq, start, self.fs, free, stages,
                                               min_sats, system, offset, source, prior,
                                               expected, measured)
        self._search_info = {"t": t, "system": system, "skipped": skipped}
        self.searches += 1
        self._next_system += 1
        label = f"{SYSTEM_INFO[system][3]} " if len(systems) > 1 else ""
        self.report(f"satellite search {label}({'/'.join(map(str, stages))} ms, "
                    f"{len(free)} PRNs"
                    + (f", {len(expected)} near the expected Doppler" if expected else "")
                    + (f", {len(skipped)} below the horizon skipped ({why})" if skipped else "")
                    + ") running …")
        gap = self.par.research_every_s if len(self.channels) >= self.par.min_sats else 5.0
        if first and (len(systems) > 1 or system in OWN_BANDS):
            gap = 0.5                                 # search the other system right away
        if quick:
            gap = self.QUICK_PAUSE_S
        self.next_search = self.ring.end + int(gap * self.fs)

    def _search_speed(self) -> None:
        """Live: the search runs on the fast cores, behind the tracking. If the receiver falls
        behind real time, it goes to the efficiency cores for a while, a running one too."""
        if not self._realtime() or not isinstance(self._ex, ProcessPoolExecutor):
            return
        t = self.ring.end / self.fs
        behind = self.source.backlog / self.fs
        if behind > SLOW_BACKLOG_S or self.source.dropped > self._slow_dropped:
            self._slow_until = t + SLOW_S
            self._slow_dropped = self.source.dropped
        slow = t < self._slow_until
        if slow == self._slow:
            return
        done = [_background(slow, pid) for pid in list(self._ex._processes or {})]
        if not any(done):
            return
        self._slow = slow
        if slow:
            self._ask_others()
        self.report(f"receiver {behind:.1f} s behind real time – satellite search slowed down"
                    if slow else "satellite search at full speed again")

    def _observer(self) -> Optional[tuple]:
        """(GPS seconds since the epoch at the newest sample, ECEF position, source)
        for the visibility prediction: the last fix, otherwise the reference
        locator with the computer clock (live) or the file time."""
        last = self.solutions[-1] if self.solutions else None
        week = self._fix_week()
        if last is not None and week is not None:
            t = week * nv.WEEK_S + last.t_gps + (self.ring.end - last.sample) / self.fs
            return t, last.ecef, "position fix"
        if not (self.source.time_reliable and self.par.reference):
            return None
        try:
            f = po.maidenhead_square(self.par.reference)
        except (ValueError, IndexError):
            return None
        t = gps_seconds(self.source.reference_time) + self.ring.end / self.fs
        return t, po.lla_to_ecef(f["lat"], f["lon"], 0.0), f"locator {self.par.reference}"

    def _predict(self, system: str, free: List[int]) -> tuple:
        """Split the PRNs to search into (likely visible, below the horizon, reason).
        A satellite counts as below the horizon if its almanac – or a cached
        ephemeris of the last day – puts it under predict_min_el. Satellites
        without an orbit are searched."""
        obs = self._observer()
        if obs is None or not len(self.almanac) and not self.cache.ephemerides:
            return free, [], ""
        t, ecef, where = obs

        def from_ephemeris(sid):
            e = self.cache.ephemerides.get(sid)
            if e is None or e.get("week") is None or \
                    abs(e["week"] * nv.WEEK_S + e["toe"] - t) > 86400.0:
                return None
            return po.satellite_position(e, t % nv.WEEK_S)

        if system in ("glonass", "g2"):
            # almanacs are kept by orbital slot; a channel is shared by two antipodal
            # satellites and lies below the horizon only if all its satellites do
            slots = {k: a for k, a in self.almanac.items.items() if a.get("system") == "glonass"}
            el = self.almanac.elevations(t, ecef, slots)
            below = []
            for p in free:
                mine = [el[k] for k, a in slots.items() if k in el
                        and a.get("channel") == glo.channel_of(p)]
                if mine and max(mine) < self.par.predict_min_el:
                    below.append(p)
            if not below:
                return free, [], ""
            return [p for p in free if p not in below], below, f"almanac, {where}"
        # the signals of other bands fly on the satellites of the L1 almanacs:
        # GPS L5 on GPS, E5a and E5b on Galileo, B1I, B2a and B2b on BeiDou
        orbit = ORBIT_SYSTEM.get(system, system)
        sids = {po.sat_id(orbit, p): p for p in free}

        def from_either(sid):
            own = from_ephemeris(sid - po.sat_id(orbit, 0) + po.sat_id(system, 0))
            return own if own is not None else from_ephemeris(sid)

        el = self.almanac.elevations(t, ecef, sids, fallback=from_either)
        below = [p for sid, p in sids.items() if sid in el and el[sid] < self.par.predict_min_el]
        if not below:
            return free, [], ""
        keep = [p for p in free if p not in below]
        return keep, below, f"almanac, {where}"

    def _orbit_dopplers(self, system: str, prns: Iterable[int]) -> Dict[int, float]:
        """Doppler of the satellites from their orbits [Hz], without the receiver's
        offset; only where an almanac (14 days) or a cached ephemeris (1 day) and
        place and time are known. GLONASS is left out (channels shared by two)."""
        obs = self._observer()
        if obs is None or system in ("glonass", "g2"):
            return {}
        t, ecef, _ = obs
        ecef = np.asarray(ecef, float)
        orbit = ORBIT_SYSTEM.get(system, system)

        def position(p: int, at: float) -> Optional[np.ndarray]:
            alm = self.almanac.items.get(po.sat_id(orbit, p))
            if alm is not None and abs(at - alm_mod.t_ref(alm)) <= 14 * 86400.0:
                return alm_mod.position(alm, at)
            for sid in (po.sat_id(system, p), po.sat_id(orbit, p)):
                e = self.cache.ephemerides.get(sid)
                if e is not None and e.get("week") is not None and \
                        abs(e["week"] * nv.WEEK_S + e["toe"] - at) <= 86400.0:
                    return po.satellite_position(e, at % nv.WEEK_S)
            return None

        out = {}
        for p in prns:
            a, b = position(p, t - 0.5), position(p, t + 0.5)
            if a is not None and b is not None:
                rate = float(np.linalg.norm(b - ecef) - np.linalg.norm(a - ecef))    # m/s
                out[p] = -rate / C * CARRIER.get(system, F_L1)
        return out

    def _tracked_offset(self) -> Optional[float]:
        """Receiver offset on L1 [Hz] from the tracked satellites: measured minus
        expected Doppler. At least two, and more than half, must agree within 150 Hz –
        for a receiver without a position of its own (second HackRF) or before the
        first one, right after the first satellites are found."""
        by_system: Dict[str, List[LiveChannel]] = {}
        for lc in self.channels.values():
            if lc.tracker.k > lc.tracker.k0:
                by_system.setdefault(lc.system, []).append(lc)
        diff = []
        for system, lcs in by_system.items():
            expected = self._orbit_dopplers(system, [lc.tracker.prn for lc in lcs])
            for lc in lcs:
                if lc.tracker.prn in expected:
                    tr = lc.tracker
                    f = float(tr.data["f_carrier"][tr.k - tr.k0 - 1])
                    diff.append((f - expected[lc.tracker.prn]) * F_L1 / CARRIER.get(system, F_L1))
        if len(diff) < 2:
            return None
        middle = float(np.median(diff))
        near = [d for d in diff if abs(d - middle) <= 150.0]
        return float(np.median(near)) if len(near) >= 2 and 2 * len(near) > len(diff) else None

    def _check_sbas_search(self) -> None:
        """SBAS satellites are geostationary: their Doppler is essentially the
        receiver's frequency offset. The search waits for a known offset
        (position fix, GPS search, stored drift) and then covers ±1.5 kHz;
        without one, after 60 s it covers ±6 kHz. A search without result is
        repeated after 20 s (±6 kHz until the first fix) and right after the fix."""
        if self._sbas_search is not None:
            if not self._sbas_search.done():
                return
            try:
                res = self._sbas_search.result()
            except (BrokenProcessPool, OSError, RuntimeError):
                res = None
            self._sbas_search = None
            if res is not None:
                self.sbas.adopt(res, self.ring, self.ring.end)
            if not self.sbas.channels:
                # nothing found (often a wrong frequency offset before the first
                # fix): try again soon, and right after the fix
                self.next_sbas_search = min(self.next_sbas_search,
                                            self.ring.end + int(20 * self.fs))
                self._sbas_retry_after_fix = not self.solutions
        if self._sbas_retry_after_fix and self.solutions:
            self._sbas_retry_after_fix = False
            self.next_sbas_search = self.ring.end
        if self.ring.end < self.next_sbas_search or self._search is not None:
            return
        free = self.sbas.free_prns()
        if not free or len(self.sbas.channels) >= self.sbas.max_channels:
            self.next_sbas_search = self.ring.end + int(60 * self.fs)
            return
        offset, _, _ = self._search_offset("galileo")
        if offset is None and self.ring.end < 60 * self.fs:
            self.next_sbas_search = self.ring.end + int(5 * self.fs)
            return
        # after a search without result and before a fix the offset (from the
        # GPS search) may be wrong: search wide
        wide = offset is None or (self._sbas_retry_after_fix and not self.solutions)
        span = 6000.0 if wide else 1500.0
        n = 200 * samples_per_ms(self.fs)
        if self.ring.end - int(0.1 * self.fs) < n:
            return
        iq, start = self.ring.latest(n)
        self._sbas_search = self._executor().submit(sbas.search_iq, iq, start, self.fs, free,
                                                    offset or 0.0, span)
        self.report(f"SBAS search ({len(free)} PRNs, ±{span:.0f} Hz around "
                    f"{offset or 0.0:+.0f} Hz) running …")
        # found ones stay; a new search for the others every 2 minutes
        self.next_sbas_search = self.ring.end + int(120 * self.fs)

    def _sbas_label(self, lc: LiveChannel) -> str:
        """"EGNOS" when a correction for this GPS satellite applies now."""
        if self.sbas is None or not lc.gps or lc.eph is None:
            return ""
        t = self._gps_time_of(self.ring.end)
        if t is None:
            return ""
        iode = lc.eph.get("iode") if lc.eph else None
        return "EGNOS" if self.sbas.corr.for_sat(lc.prn, t, iode) is not None else ""

    def _gps_time_of(self, sample: float) -> Optional[float]:
        """GPS time of a sample: from the last position fix; before the first
        fix coarsely (a few 10 ms) from the time mark of a GPS satellite plus a
        typical travel time – enough for the SBAS messages, whose corrections
        and grid can then build up before the fix."""
        if self.solutions:
            last = self.solutions[-1]
            return last.t_gps + (sample - last.sample) / self.fs
        return self._coarse_gps_time_of(sample)

    TRAVEL_S = 0.075                    # typical GPS signal travel time [s]

    def _coarse_gps_time_of(self, sample: float) -> Optional[float]:
        for lc in self.channels.values():
            if not lc.gps or lc.time_mark is None:
                continue
            tr = lc.tracker
            n = tr.k - tr.k0
            if n <= 0:
                continue
            idx = lc.time_mark[0] - tr.k0
            j = min(max(idx, 0), n - 1)
            s_mark = tr.data["sample"][j] + (idx - j) * 0.001 * self.fs
            return lc.time_mark[1] + self.TRAVEL_S + (sample - s_mark) / self.fs
        return None

    #: receiver offset on L1 [Hz] measured last, and the sample: (offset, sample)
    _kept_offset: Optional[tuple] = None
    #: all satellites lost: quick searches until this sample (None: not lost)
    _quick_until: Optional[int] = None
    KEEP_OFFSET_S = 600.0               # a crystal moves by some 10 Hz in this time
    QUICK_S, QUICK_PAUSE_S = 120.0, 2.0

    def _crystal_difference(self) -> Optional[float]:
        """Rate of the tie between the two HackRFs from the Dopplers (mean of 1 s) of the
        satellites that both track, on any band: the satellite's own Doppler cancels,
        the difference of the crystals stays (some 0.001 ppm). None without a common one."""
        a, b = self.relative_doppler(), self.partner.relative_doppler()
        both = [a[k] - b[k] for k in a if k in b]
        return float(np.median(both)) if both else None

    def relative_doppler(self) -> Dict[int, float]:
        """Doppler / carrier frequency of every tracked satellite (mean of 1 s)."""
        out = {}
        for lc in self.channels.values():
            tr = lc.tracker
            n = tr.k - tr.k0
            if lc.system in ("glonass", "g2") or n < 3 * lc.periods_per_s:
                continue                                          # still pulling in
            f = float(np.mean(tr.data["f_carrier"][n - lc.periods_per_s:n]))
            orbit = po.sat_id(ORBIT_SYSTEM.get(lc.system, lc.system), tr.prn)
            out[orbit] = f / CARRIER.get(lc.system, F_L1)
        return out

    def _search_offset(self, system: str) -> tuple:
        """Known receiver frequency offset for the next search:
        (offset_hz, source, is only a start value).

        The median of the Dopplers found by a search is only a coarse estimate:
        it assumes that the satellite Dopplers cancel out, which with 4–6
        satellites they rarely do (live test: +1624 Hz instead of −540 Hz).
        Once there is a position, the clock drift of the solution gives the
        offset to a few Hz: offset = −drift × f_L1. Before that, Galileo and
        BeiDou take over the offset of the GPS search (same oscillator); otherwise the stored
        drift of an earlier fix is a start value, checked against the detections."""
        last = self.solutions[-1] if self.solutions else None
        scale = CARRIER.get(system, F_L1) / F_L1
        if last is not None and last.drift_mps is not None \
                and self.ring.end - last.sample <= 10.0 * self.fs:
            self._kept_offset = (-last.drift_mps / C * F_L1, self.ring.end)
            return -last.drift_mps / C * F_L1 * scale, "the clock drift of the position fix", \
                False
        tracked = self._tracked_offset() if self.par.predict else None
        if tracked is not None:
            self._kept_offset = (tracked, self.ring.end)
            return tracked * scale, "the tracked satellites and their orbits", False
        if self._kept_offset is not None and \
                self.ring.end - self._kept_offset[1] <= self.KEEP_OFFSET_S * self.fs:
            # all satellites lost (data gap, shadowing): the crystal is still the same
            return self._kept_offset[0] * scale, "the last measurement", False
        if system in ("galileo", "beidou", "b1i", "e5a", "b2a") \
                and self.gps_offset_hz is not None:
            return self.gps_offset_hz * scale, "the GPS search", False
        prior = self.par.offset_prior
        if prior and prior.get("offset_hz") is not None:
            return float(prior["offset_hz"]) * scale, prior.get("offset_source", "a stored value"), \
                True
        return None, "", False

    def _adopt(self, res: dict) -> None:
        new = []
        if res.get("offset_given"):
            self.report(f"frequency offset {res['offset_hz']:+.0f} Hz taken over "
                        f"from {res.get('offset_source') or 'the GPS search'}")
        else:
            if res.get("prior_rejected"):
                self.report("stored frequency offset does not fit the detections – "
                            "estimated from this search")
            if res.get("system", "gps") in ("gps", "l5", "l2c") and res.get("offset_reliable") \
                    and res.get("offset_hz") is not None:            # kept at the L1 scale
                self.gps_offset_hz = float(res["offset_hz"]) * F_L1 / \
                    CARRIER.get(res.get("system", "gps"), F_L1)
        target = max(self.ring.begin, self.ring.end - int(0.2 * self.fs))
        room = self._room()
        found = sorted(res["found"], key=lambda f: -f["cn0"])
        if room is not None and len(self.channels) >= self.par.min_sats and len(found) > room:
            what = f"only the {room} strongest of" if room else "none of the"
            self.report(f"compute load {100 * self.load():.0f} %: {what} {len(found)} found "
                        f"satellites taken (real-time limit), the others when there is room")
            for f in found[room:]:
                self._refused[po.sat_id(f.get("system", "gps"), f["prn"])] = \
                    (f, self.ring.end / self.fs)
            self._next_refused = self.ring.end / self.fs + REFUSED_EVERY_S
            found = found[:room]
        for f in found:
            system = f.get("system", "gps")
            sid = po.sat_id(system, f["prn"])
            if sid in self.channels or len(self.channels) >= self.par.max_channels:
                continue
            if system != "gps" and (self.ring.end - f["code_start"]) / self.fs > 1.0:
                # the search took long: Doppler error × search time shifts the code by
                # tenths of a chip – enough for the BOC DLL to lock onto a side peak.
                # A short search of this one satellite in the current signal renews it.
                f = self._confirm(f)
                if f is None:
                    continue
            self._start_channel(f, target)
            name = str(f["prn"]) if system == "gps" else po.sat_label(sid)
            new.append(f"{name} ({f['cn0']:.0f} dB-Hz)")
        self.report(f"search done ({res['compute_time']:.1f} s): "
                    + (("new " + ", ".join(new)) if new else "no new satellites"))

    def _take_refused(self) -> None:
        """Satellites found but not taken for lack of computing time (_adopt): the strongest
        one is looked at again in the current signal as soon as there is room."""
        t = self.ring.end / self.fs
        if not self._refused or t < self._next_refused:
            return
        self._refused = {sid: x for sid, x in self._refused.items()
                         if t - x[1] <= REFUSED_S and sid not in self.channels}
        if not self._refused or t <= self._jump_until or self._reacq \
                or len(self.channels) >= self.par.max_channels or self._room() == 0 \
                or self.source.backlog > 0.5 * self.fs:
            return
        self._next_refused = t + REFUSED_EVERY_S
        sid = max(self._refused, key=lambda k: self._refused[k][0]["cn0"])
        f, _ = self._refused.pop(sid)
        # 200 ms: in 40 ms a weak satellite would be missed
        g = self._refresh(f, ms=200) if f.get("system", "gps") in ("gps", "b1i", "glonass") \
            else self._confirm(f)
        if g is not None:
            self._start_channel(g, max(self.ring.begin, self.ring.end - int(0.2 * self.fs)))
            self.report(f"{sat_text(sid)}: taken now, there is computing time "
                        f"({g['cn0']:.0f} dB-Hz)")

    def _confirm(self, f: dict) -> Optional[dict]:
        """A search result that is seconds old, found again in the current signal.

        L5 and E5b band: 40 ms first, then CONFIRM_MS. What the 200-ms search finds
        at 30–34 dB-Hz is hardly ever seen in 40 ms (recording of 19 Dec 2026:
        C30, C39 and C40 in 0 of 11 tries, in 200 ms in 30 of 33). Only a few
        Doppler steps of one satellite are tried, so CONFIRM_Z is enough: without
        a signal the significance stayed below 7 in 1848 tries."""
        if f.get("system", "gps") in ("glonass", "g2"):
            # 200 ms at once: live R+06 G2 (32 dB-Hz) was dropped five times by 40 ms (26 Dec 2026)
            return self._refresh(f, ms=CONFIRM_MS, z=CONFIRM_Z)
        if f.get("system", "gps") not in OWN_BANDS:
            return self._refresh(f)
        if f["system"] in L2_BAND:
            return self._refresh(f, ms=CONFIRM_MS)
        g = self._refresh(f, quiet=True)
        if g is None:
            # the Doppler of the long search is better than that of the coarse grid
            g = self._refresh(f, ms=CONFIRM_MS, fine=False, z=CONFIRM_Z)
            if g is not None:
                g["doppler"] = f["doppler"]
        return g

    def _refresh(self, f: dict, quiet: bool = False, span: float = 250.0,
                 ms: Optional[int] = None, fine: Optional[bool] = None,
                 z: Optional[float] = None) -> Optional[dict]:
        """Re-acquire one satellite in the latest signal around its known Doppler
        (±span Hz): GPS, B1I, GLONASS and the L5 band over ms (default 40 ms), Galileo
        and BeiDou B1C over 200 ms. A narrow span (Doppler known to a few Hz) gets
        finer steps; in the L5 band its Doppler is then only that of the grid.
        fine=False: the wide span without the fine Doppler of the L5 band (most of
        the compute time); z: another detection threshold."""
        from .acquisition import AcqParams, acquire
        system = f.get("system", "gps")
        ms = (ms or 40) if system in ("gps", "b1i", "glonass") + OWN_BANDS else 200
        iq, start = self._ring(system).latest(ms * samples_per_ms(self.fs))
        kw = dict(ms=ms, prns=[f["prn"]], doppler_center=f["doppler"], doppler_max=span)
        narrow = span <= 100.0
        if z is not None:
            kw["z_threshold"] = z
        if system == "galileo":
            par = gal.acq_params(self.fs, doppler_step=25.0 if narrow else 62.5, **kw)
        elif system == "beidou":
            par = bds.acq_params(self.fs, doppler_step=25.0, **kw)
        elif system == "b1i":
            par = b1i_mod.acq_params(self.fs, doppler_step=25.0 if narrow else 125.0, **kw)
        elif system in ("glonass", "g2"):
            par = BAND_MODULES.get(system, glo).acq_params(
                self.fs, doppler_step=25.0 if narrow else 125.0, **kw)
        elif system in L2_BAND:
            # few blocks of 20 ms: at least 100 ms; one satellite, few Doppler steps
            kw["ms"] = max(100, search_ms(system, ms))
            kw.setdefault("z_threshold", l2c_mod.z_threshold(kw["ms"], 1e-8))
            iq, start = self._ring(system).latest(kw["ms"] * samples_per_ms(self.fs))
            par = l2c_mod.acq_params(self.fs, **kw)
        elif system in OWN_BANDS:
            par = BAND_MODULES[system].acq_params(
                self.fs, doppler_step=25.0 if narrow else 125.0,
                fine_doppler=not narrow if fine is None else fine, **kw)
        else:
            par = AcqParams(fs=self.fs, doppler_step=25.0 if narrow else 125.0, **kw)
        try:
            k = acquire(iq, par, start_sample=start).channels[0]
        except (ValueError, IndexError):
            return None
        if not k.ok:
            if not quiet:
                name = po.sat_label(po.sat_id(system, f["prn"]))
                self.report(f"{name}: not confirmed in the current signal – skipped")
            return None
        return {**f, "doppler": float(k.doppler), "code_start": float(start + k.code_phase_samples),
                "cn0": float(k.cn0_dbhz)}

    def _start_channel(self, f: dict, target: int) -> LiveChannel:
        """Start tracking from an acquisition result f (advanced into the present)."""
        system = f.get("system", "gps")
        sid = po.sat_id(system, f["prn"])
        cls, per_s = SYSTEM_INFO[system][:2]
        if system == "b1i":
            from .b1itracking import tracker_class
            cls = tracker_class(f["prn"])             # GEO: D2 tracker (beta)
        elif system == "b3i":
            from .b3itracking import tracker_class as b3i_class
            cls = b3i_class(f["prn"])
        elif system == "b2i":
            from .b2itracking import tracker_class as b2i_class
            cls = b2i_class(f["prn"])
        period = self.fs / per_s / (1 + f["doppler"] / CARRIER.get(system, F_L1)) \
            * SEARCH_PERIOD_MS.get(system, 1)
        m = max(0, int(np.ceil((target - f["code_start"]) / period)))
        start = ChannelStart(f["prn"], f["doppler"], f["code_start"] + m * period,
                             system=system)
        v = cls(self._ring(system), start, self.par.track,
                window_ms=int(self.par.window_s * per_s))
        v.advance(self.ring.end)
        lc = LiveChannel(tracker=v, begin=int(start.code_start_sample), sid=sid,
                         next_nav=self.ring.end + int(self.par.nav_every_s * self.fs))
        self.channels[sid] = lc
        self.lost.pop(sid, None)
        return lc

    # ---- signal jumps --------------------------------------------------------
    def _jump_check(self, lost: List[dict]) -> None:
        """Many channels lost within a few seconds while the level stays: the
        sample stream jumped (the HackRF drops USB data now and then without a
        report – live test: about every 6 minutes, 240 µs + whole ms). Every
        channel then sits on the wrong code phase. Instead of the slow full
        searches, each lost satellite is re-acquired at its known Doppler; its
        ephemeris is kept, the time mark comes back with the next subframe."""
        t = self.ring.end / self.fs
        self._recent_losses = [x for x in self._recent_losses if t - x["t"] <= 5.0] + lost
        n_lost = len(self._recent_losses)
        level_rose = bool(self.guard and self.guard.p["level"].level)
        if self._jump_until < t and n_lost >= 3 and not level_rose and \
                n_lost >= 0.5 * (n_lost + len(self.channels)):
            self._gap_start(t, list(self._recent_losses),
                            f"{n_lost} channels lost at once")
        elif self._jump_until >= t:
            self._reacq.extend(lost)
            if self.guard:
                self.guard.data_gap(t, [x["sid"] for x in lost])

    def _gap_start(self, t: float, entries: List[dict], how: str) -> None:
        """A gap in the sample stream: re-acquire every satellite at its known
        Doppler, restart the position filter, tell the guard. A gap shifts every
        channel – also one that happens to keep tracking (a gap of whole code
        periods) carries a time mark that is off by the length of the gap."""
        for sid, lc in list(self.channels.items()):
            x = self._loss_entry(sid, lc)
            del self.channels[sid]
            self.lost[sid] = "data gap – re-acquiring"
            if x is not None:
                entries.append(x)
        # given up just before the gap was noticed: lost to the same gap
        have = {x["sid"] for x in entries}
        entries += [x for x in self._recent_losses if t - x["t"] <= 5.0 and x["sid"] not in have]
        self._recent_losses = []
        self._jump_until = t + 10.0
        self.jumps += 1
        self.data_gaps.append({"t": t, "sats": len(entries)})
        self.report(f"signal jump: {how} (level unchanged) – samples missing in the stream; "
                    f"re-acquiring all {len(entries)} satellites at the known Doppler")
        self._reacq.extend(entries)
        self.estimator.restart()                 # its clock and smoothing are from before
        if self.tie is not None and self.source.dropped == self._gap_dropped:
            # samples that nobody counted: the other HackRF may notice it seconds later,
            # and with its old time marks the height was 500 m off (replay 22 Dec 2026)
            self.tie.suspend()
        self._gap_dropped = self.source.dropped
        if self.guard:
            self.guard.data_gap(t, [x["sid"] for x in entries], how)

    def _fade_check(self) -> None:
        """Early sign of a gap: several channels lose their signal within the same
        moment while the level stays. If a quick search still finds the strongest
        of them at its Doppler, the signal is there and only the trackers sit on
        the wrong code phase – a gap in the stream. Then all faded channels are
        re-acquired at once instead of after the 2–5 s until each loss is
        declared (by then the next subframe, and with it the time mark, is
        often missed). A real shadow fails the probe and is left to the trackers."""
        if self.ring.end < self._next_fade:
            return
        self._next_fade = self.ring.end + int(0.2 * self.fs)
        t = self.ring.end / self.fs
        settled, faded = 0, []
        for sid, lc in self.channels.items():
            v = lc.tracker
            n = v.k - v.k0
            if v.bit_boundary is None or n < 2 * lc.periods_per_s:
                continue
            settled += 1
            if _faded(v.data["cn0"][:n], lc.periods_per_s):
                faded.append((sid, lc))
        if len(faded) < 3 or len(faded) < 0.5 * settled:
            self._dip_check(t)
            return
        if self.guard and self.guard.p["level"].level:
            return                               # level rose: a jammer, not a gap
        entries = [x for sid, lc in faded if (x := self._loss_entry(sid, lc)) is not None]
        if len(entries) < 3:
            self._dip_check(t)
            return
        probe = max(entries, key=lambda x: x["system"] in ("gps", "b1i"))   # 40-ms search
        f = self._refresh({"prn": probe["prn"], "system": probe["system"],
                           "doppler": probe["doppler"], "cn0": 0.0}, quiet=True, span=100.0)
        if f is None or f["cn0"] < 33.0:
            # no signal: shadow – trackers coast; or the one satellite asked was too
            # weak (L5 band): then the code phases decide
            self._dip_check(t)
            return
        self._gap_start(t, [], f"{len(entries)} channels faded at once")

    def _dip_check(self, t: float) -> None:
        """L5 band: the same for weak or few satellites (30-min live run of 18 Dec
        2026: with 4 satellites at 34–38 dB-Hz gaps were noticed only when the
        channels were given up, 3 s late; positions 13 km off and a spoofing alarm).
        Two satellites are searched at their Doppler: if both are there and their
        code lies away from their trackers by the same amount, samples are missing.
        Shadowing shifts no code."""
        dips = []
        settled = 0
        for sid, lc in self.channels.items():
            v = lc.tracker
            n = v.k - v.k0
            if lc.system not in OWN_BANDS or v.bit_boundary is None or n < 2 * lc.periods_per_s:
                continue
            settled += 1
            c = v.data["cn0"][:n]
            if _dipped(c, lc.periods_per_s):
                dips.append((float(np.nanmedian(c[-11 * lc.periods_per_s:
                                                  -lc.periods_per_s])), sid, lc))
        if len(dips) < 2 or len(dips) < 0.5 * settled \
                or (self.guard and self.guard.p["level"].level):
            return
        self._next_fade = self.ring.end + int(0.5 * self.fs)       # two searches: not too often
        shifts = []
        for _level_db, sid, lc in sorted(dips, key=lambda d: -d[0])[:3]:
            shift = self._code_shift(sid, lc)
            if shift is not None:
                shifts.append(shift)
            if len(shifts) == 2:
                break
        if len(shifts) < 2:
            return
        period = self.fs / 1000.0 * SEARCH_PERIOD_MS.get(dips[0][2].system, 1)
        chip = self.fs / SYSTEM_INFO[dips[0][2].system][0].CHIP_RATE
        apart = (shifts[0] - shifts[1] + period / 2) % period - period / 2
        if min(abs(x) for x in shifts) > 2.5 * chip and abs(apart) < 2.5 * chip:
            self._gap_start(t, [], f"{len(dips)} weak channels off their code by the same "
                                   f"{abs(shifts[0]) / self.fs * 1e6:.1f} µs")

    def _code_shift(self, sid: int, lc: "LiveChannel") -> Optional[float]:
        """Samples between the code phase of the signal (short search at the known
        Doppler) and that of the tracker, within ± half a code period; None if the
        signal is not found."""
        x = self._loss_entry(sid, lc)
        if x is None:
            return None
        f = self._refresh({"prn": x["prn"], "system": x["system"], "doppler": x["doppler"],
                           "cn0": 0.0}, quiet=True, span=100.0, ms=80)
        if f is None:
            return None
        v = lc.tracker
        step = self.fs / lc.periods_per_s / (1 + x["doppler"] / CARRIER[lc.system])
        steps = SEARCH_PERIOD_MS.get(lc.system, 1)
        period = step * steps
        d = f["code_start"] - float(v.data["sample"][v.k - v.k0 - 1]) + (v.k - 1) % steps * step
        return (d + period / 2) % period - period / 2

    def _reacquire(self) -> None:
        """One satellite per step (an acquisition takes 0.05–0.3 s). One that is not
        found is tried again after a moment with more signal (REACQ): weak satellites
        often miss the short first search."""
        now = self.ring.end / self.fs
        self._reacq = [x for x in self._reacq if x["sid"] not in self.channels]
        x = next((x for x in self._reacq if x.get("next", 0.0) <= now), None)
        if x is None:
            return
        self._reacq.remove(x)
        tries = x.get("tries", 0)
        f = self._refresh({"prn": x["prn"], "system": x["system"], "doppler": x["doppler"],
                           "cn0": 0.0}, quiet=True, span=100.0, ms=REACQ[tries][1])
        name = po.sat_label(x["sid"])
        if f is None:
            if tries + 1 < len(REACQ):
                x["tries"], x["next"] = tries + 1, now + REACQ[tries + 1][0]
                self._reacq.append(x)
                return
            self.report(f"{name}: not found again after the jump ({len(REACQ)} attempts) – "
                        f"left to the search")
            # no pause between the searches now, and its own system first
            systems = list(self.par.systems)
            if x["system"] in systems:
                self._next_system = systems.index(x["system"])
            self.next_search = min(self.next_search, self.ring.end + int(1.0 * self.fs))
            return
        # the search's Doppler (1-ms blocks) is good to some ten Hz only, the one
        # from before the jump to a few Hz: the search gives the code phase
        f["doppler"] = x["doppler"]
        lc = self._start_channel(f, max(self.ring.begin, self.ring.end - int(0.2 * self.fs)))
        if x.get("eph") is not None:
            lc.eph, lc.eph_source, lc.week = x["eph"], x["eph_source"], x["week"]
        self.report(f"{name}: back after the jump ({f['cn0']:.0f} dB-Hz"
                    + (f", attempt {tries + 1}" if tries else "") + ")")
        if self.guard:
            self.guard.gap_recovered(now, x["sid"])

    # ---- navigation data ---------------------------------------------------
    def _navigation(self) -> None:
        for lc in self.channels.values():
            if self.ring.end < lc.next_nav or lc.tracker.bit_boundary is None:
                continue
            lc.next_nav = self.ring.end + int(self.par.nav_every_s * self.fs)
            if lc.system in E5B_BAND + L2_BAND + B3_BAND and self._mark_check(lc):
                return                           # a gap: all channels start anew
            if lc.galileo or lc.system == "e5b":
                self._navigation_galileo(lc)
                continue
            if lc.beidou:
                self._navigation_beidou(lc)
                continue
            if lc.d1msg:
                self._navigation_b1i(lc)
                continue
            if lc.glonass:
                self._navigation_glonass(lc)
                continue
            if lc.system == "e6":
                self._navigation_e6(lc)
                continue
            if lc.l5band:
                self._navigation_l5band(lc)
                continue
            tr = lc.tracker.track(copy=False)
            nk = nv.decode_channel(tr, self.source.reference_time)
            for sf in nk.subframes:
                old = lc.subframes.get(sf.tow_count)
                if old is None or (sf.ok and not old.ok) or sum(sf.parity) > sum(old.parity):
                    lc.subframes[sf.tow_count] = sf
            for key in sorted(lc.subframes)[:-25]:
                del lc.subframes[key]
            with_how = [sf for sf in nk.subframes if sf.parity[1]]
            if with_how:
                sf = with_how[-1]
                k_abs = int(nk.stream.period[sf.bit]) + tr.k0
                if lc.time_mark is None:
                    self.report(f"PRN {lc.prn}: time mark from subframe {sf.id} "
                                f"(TOW {sf.tow_s:.0f} s)")
                lc.time_mark = (k_abs, sf.tow_s)
            if nk.week is not None:
                lc.week = nk.week
            if nk.almanac and with_how:
                self._take_almanacs("gps", nk.almanac, nk.week, with_how[-1].tow_s)
            if nk.gps_blocks and self.cache.remember_gps_blocks(nk.gps_blocks):
                n = [sum(b not in fc.WITHOUT[s] for b in nk.gps_blocks.values()) for s in ("l2c", "l5")]
                self.report(f"PRN {lc.prn}: satellite types received: {n[0]} GPS satellites send "
                            f"L2C, {n[1]} send L5")
            sfs = [lc.subframes[k] for k in sorted(lc.subframes)]
            eph = nv.assemble_ephemeris(sfs)
            if eph is not None:
                week = lc.week or self._week()
                eph["week"] = week
                if lc.eph is None or lc.eph_source != "received" or \
                        lc.eph.get("iode") != eph.get("iode"):
                    lc.eph, lc.eph_source = eph, "received"
                    self.report(f"PRN {lc.prn}: ephemeris received (IODE {eph.get('iode')})")
                    if self.guard:
                        old = self.cached.get(lc.prn)
                        if old is not None and abs(nv._time_diff(eph["toe"], old["toe"])) > \
                                EPH_VALID_S:
                            old = None
                        self.guard.ephemeris(self.ring.end / self.fs, lc.prn, eph, old)
                    if self.par.cache:
                        self.cache.remember(lc.prn, eph)
            elif lc.eph is None and lc.prn in self.cached and lc.time_mark is not None:
                e = self.cached[lc.prn]
                if abs(nv._time_diff(lc.time_mark[1], e["toe"])) <= EPH_VALID_S:
                    lc.eph, lc.eph_source = e, "cache"
                    self.report(f"PRN {lc.prn}: ephemeris from the cache")
            for sf in sfs:
                key = (lc.prn, sf.tow_count)
                if not (sf.ok and sf.id == 4 and "dt_lsf" in sf.fields) \
                        or key in self._iono_seen:
                    continue
                self._iono_seen.add(key)               # evaluate each subframe only once
                iono = {k: v for k, v in sf.fields.items() if k in nv.FIELDS_IONO_UTC}
                klob = [k for k in iono if k[:4] in ("alph", "beta")] + ["dt_ls"]
                first = self.iono is None or self._iono_source != "received"
                changed = self.iono is not None and any(
                    abs(iono[k] - self.iono.get(k, 0.0)) > 1e-12 * max(1.0, abs(iono[k]))
                    for k in klob)
                if first or changed:
                    self.report(f"ionosphere parameters {'updated' if not first else 'received'}"
                                f" (PRN {lc.prn}, GPS − UTC = {iono['dt_ls']:.0f} s)")
                    self.iono = iono
                    self._iono_source = "received"
                    if self.par.cache:
                        self.cache.remember_iono(iono)

    def _mark_check(self, lc: LiveChannel) -> bool:
        """E5b band: a gap of whole code periods (B2b has no secondary code, CS4 of
        E5b resolves 4 ms only; B3I, B2I: NH20 20 ms, a GEO none) keeps the tracking alive, but moves the time
        marks of later messages against the earlier ones. Compare the newest
        with the oldest kept; True if a gap was found and handled."""
        if lc.system == "e5b":
            marks = [(p.period, p.fields["tow"]) for p in lc.pages.values()
                     if p.crc_ok and (p.word_type in (5, 6) or p.word_type == 0
                                      and p.fields.get("time_field") == 2)]
        elif lc.system == "l2c":                     # CL repeats after 1.5 s only
            marks = [(m.period, m.t_start) for m in lc.l5msgs.values()]
        elif lc.system in ("b3i", "b2i"):            # D2: the SOW is that of subframe 1
            geo = b3i_mod.is_geo(lc.tracker.prn)
            marks = [(k, m.sow) for k, m in lc.d1.items() if not geo or m.fra_id == 1]
        else:
            marks = [(m.period, m.sow) for m in lc.l5msgs.values()]
        if len(marks) < 2 or self._jump_until >= self.ring.end / self.fs:
            return False
        (k0, t0), (k1, t1) = min(marks), max(marks)
        off = nv._time_diff(t1, t0) - (k1 - k0) / lc.periods_per_s
        if abs(off) < 0.5 / lc.periods_per_s:
            return False
        self._gap_start(self.ring.end / self.fs, [],
                        f"time marks of {po.sat_label(lc.prn)} moved by {1000 * off:+.0f} ms")
        return True

    def _navigation_galileo(self, lc: LiveChannel) -> None:
        """I/NAV on E1-B or E5b-I: decode the stored window, collect pages,
        assemble the ephemeris."""
        tr = lc.tracker.track(copy=False)
        ch = inav.decode_channel(tr)
        if lc.system == "e5b" and lc.pages and \
                not any(p.period > len(tr.data["sample"]) - 7000
                        for p in ch.pages if p.crc_ok):
            # nothing in the newest 7 s: a gap may have moved the page raster there
            tr = _tail(tr, 8000, 4)
            ch = inav.decode_channel(tr)
        for p in ch.pages:
            k = p.period + tr.k0
            old = lc.pages.get(k)
            if old is None or (p.crc_ok and not old.crc_ok):
                lc.pages[k] = inav.Page(k, p.sample, p.word_type, p.fields, p.crc_ok,
                                        p.quality, p.osnma, word=p.word)
        for key in sorted(lc.pages)[:-40]:                   # about 80 s
            del lc.pages[key]
        acc = inav.InavChannel(prn=lc.tracker.prn, symbols=0, system=lc.system,
                               pages=[lc.pages[k] for k in sorted(lc.pages)])
        inav._assign_time(acc)
        inav._assemble(acc)
        if lc.galileo:                                       # not sent on E5b
            self._osnma(lc, acc)
        if acc.iono and self.nequick is None:
            from . import nequick
            if nequick.available():
                self.nequick = {k: acc.iono[k] for k in ("ai0", "ai1", "ai2")}
                self.report(f"Galileo ionosphere (NeQuick G) received ({po.sat_label(lc.prn)})")
        tm0 = acc.time_mark()
        self._take_almanacs("galileo", acc.almanac,
                            None if acc.week is None else acc.week + inav.GST_WEEK_OFFSET,
                            None if tm0 is None else tm0["tow_s"])
        if acc.utc and acc.utc.get("dt_ls") is not None:
            self.leap_other = int(acc.utc["dt_ls"])           # Galileo before BeiDou
        if acc.ggto and acc.ggto != self.ggto:
            first = self.ggto is None
            self.ggto = acc.ggto
            if first:
                self.report(f"GPS–Galileo time offset received ({po.sat_label(lc.prn)}: "
                            f"{acc.ggto['a0g'] * 1e9:+.1f} ns)")
        tm = acc.time_mark()
        if tm is not None:
            if lc.time_mark is None:
                self.report(f"{po.sat_label(lc.prn)}: time mark from word "
                            f"{next(p.word_type for p in acc.pages if p.period == tm['period'])}"
                            f" (GST {tm['tow_s']:.0f} s)")
            lc.time_mark = (tm["period"], tm["tow_s"])          # GST
        if acc.week is not None:
            lc.week = acc.week + inav.GST_WEEK_OFFSET
        eph = acc.ephemeris
        if eph is not None:
            eph["week"] = lc.week or self._week()
            if lc.eph is None or lc.eph_source != "received" or \
                    lc.eph.get("iodnav") != eph.get("iodnav"):
                lc.eph, lc.eph_source = eph, "received"
                self.report(f"{po.sat_label(lc.prn)}: ephemeris received "
                            f"(IODnav {eph.get('iodnav')})")
                if self.guard:
                    old = self.cached.get(lc.prn)
                    if old is not None and abs(nv._time_diff(eph["toe"], old["toe"])) > \
                            EPH_VALID_S:
                        old = None
                    self.guard.ephemeris(self.ring.end / self.fs, lc.prn, eph, old)
                if self.par.cache:
                    self.cache.remember(lc.prn, eph)
        elif lc.eph is None and lc.prn in self.cached and lc.time_mark is not None:
            e = self.cached[lc.prn]
            if abs(nv._time_diff(lc.time_mark[1], e["toe"])) <= EPH_VALID_S:
                lc.eph, lc.eph_source = e, "cache"
                self.report(f"{po.sat_label(lc.prn)}: ephemeris from the cache")

    def _navigation_b1i(self, lc: LiveChannel) -> None:
        """D1: decode the stored window, collect subframes (6 s), assemble the
        ephemeris (subframes 1–3 of one frame)."""
        tr = lc.tracker.track(copy=False)
        ch = d1nav.decode_track(tr)
        for sf in ch.subframes:
            k = sf.period + tr.k0
            if k not in lc.d1:
                lc.d1[k] = d1nav.D1Subframe(sf.bit, k, sf.sample, sf.inverted, sf.fra_id,
                                            sf.sow, sf.fixed, sf.fields)
        geo = b1i_mod.is_geo(lc.tracker.prn)
        for key in sorted(lc.d1)[:-(60 if geo else 25)]:     # D1 150 s, D2 36 s
            del lc.d1[key]
        acc = d1nav.D1Channel(prn=lc.tracker.prn,
                              subframes=[lc.d1[k] for k in sorted(lc.d1)])
        d1nav._assemble(acc)
        if lc.system in ("b3i", "b2i"):
            d1nav.as_system(acc, lc.system)                   # clock without T_GD, with T_GD2
        if geo:                                               # D2: corrections (beta)
            self.d2.add(acc.subframes, lc.tracker.prn)
            n = self.d2.counts()
            if n != self._d2_counts and self._d2_counts == (0, 0):
                self.report(self.d2.summary() + " – applied" if self.par.d2 else
                            self.d2.summary() + " – not applied (switched off)")
            self._d2_counts = n
        new = {sv: v for sv, v in acc.hea.items() if self.bds_hea.get(sv) != v}
        if new:
            self.bds_hea.update(new)
            self.report(f"BeiDou health from the almanac ({po.sat_label(lc.prn)}): "
                        + d1nav.hea_summary(new))
        if acc.iono and self.b1i_iono is None:
            self.b1i_iono = acc.iono
        if acc.utc and acc.utc.get("dt_ls") is not None and self.leap_other is None:
            self.leap_other = int(acc.utc["dt_ls"]) + po.BDT_GPS_LEAP_S
        tm = acc.time_mark()
        if tm is not None:
            if lc.time_mark is None:
                self.report(f"{po.sat_label(lc.prn)}: time mark from subframe "
                            f"(BDT {tm['tow_s'] - d1nav.BDT_GPS_S:.0f} s)")
            lc.time_mark = (tm["period"], tm["tow_s"])          # BDT + 14 s
        eph = acc.ephemeris
        if eph is not None:
            lc.week = eph["week"]
            if lc.eph is None or lc.eph.get("iode") != eph.get("iode") or \
                    lc.eph.get("toe") != eph.get("toe"):
                lc.eph, lc.eph_source = eph, "received"
                beta = ", D2 decoder beta" if eph.get("geo") else ""
                self.report(f"{po.sat_label(lc.prn)}: ephemeris received (AODE {eph['iode']}"
                            f"{beta})")

    def _navigation_glonass(self, lc: LiveChannel) -> None:
        """L1OF, L2OF: decode the stored window (36 s hold a whole 30-s frame); the
        time of the strings comes from tk (string 1), the day from NT/N4."""
        tr = lc.tracker.track(copy=False)
        ch = gnav.decode_track(tr, self.leap_other if self.leap_other is not None else 18)
        if ch.almanac:
            t_now = (ch.week or self._week() or 0) * nv.WEEK_S + (ch.time_mark() or {}).get("tow_s", 0)
            new = [n for n, a in ch.almanac.items()
                   if self.almanac.add(po.GLO_SLOT_ID + n, a, t_now)]
            if new:
                self._almanac_new += len(new)
                if self.par.cache:
                    self.cache.remember_almanacs(self.almanac.items)
        lc.glo_strings, lc.glo_msgs = len(ch.strings), ch.strings
        lc.glo_have = sorted({s.m for s in ch.strings})
        tm = ch.time_mark()
        how = f"string {ch.strings[0].m}" if ch.strings else ""
        if tm is None and ch.strings:
            tm = self._glonass_clock_mark(ch)
            how += " and the computer clock"
        if tm is not None:
            if lc.time_mark is None:
                self.report(f"{po.sat_label(lc.sid)}: time mark from {how} "
                            f"(GPS {tm['tow_s']:.0f} s)")
            lc.time_mark = (tm["period"] + tr.k0, tm["tow_s"])     # GPS time
            if lc.week is None and tm.get("week") is not None:
                lc.week = tm["week"]
        if ch.ephemeris is None and lc.eph is None and lc.time_mark is not None \
                and lc.prn in self.cached:
            e = self.cached[lc.prn]
            if abs(nv._time_diff(lc.time_mark[1], e["toe"])) <= gnav.EPH_VALID_S:
                lc.eph, lc.eph_source = e, "cache"
                self.report(f"{po.sat_label(lc.sid)}: ephemeris from the cache "
                            f"(slot {e.get('slot')})")
        eph = ch.ephemeris
        if eph is not None:
            lc.week = eph["week"]
            if lc.eph is None or lc.eph.get("toe") != eph.get("toe") or \
                    lc.eph_source != "received":
                lc.eph, lc.eph_source = eph, "received"
                if self.par.cache:
                    self.cache.remember(lc.prn, eph)
                self.report(f"{po.sat_label(lc.sid)}: ephemeris received (slot {eph['slot']}, "
                            f"tb {eph['tb'] / 60:.0f} min)")

    # messages kept per channel (about 100 s): CNAV 6 s, F/NAV pages 10 s, B-CNAV2 3 s
    L5_KEEP = {"l5": 16, "e5a": 10, "b2a": 32, "b2b": 90, "l2c": 8}

    def _navigation_e6(self, lc: LiveChannel) -> None:
        """Stage 17: C/NAV pages of the stored window into the HAS collector; a
        completed message of type 1 updates the corrections. Receive time: the
        computer clock of the stream start (seconds are enough: it resolves the
        hour of TOH and orders the corrections)."""
        # only the newest 5 s: two whole pages and more beyond the last call (2 s);
        # the whole window every time costs more than the receiver can spare
        tr = _tail(lc.tracker.track(copy=False), 5000, 1)
        ch = has_mod.decode_track(tr)
        for t, page in ch.pages:
            key = round(t)
            if key in lc.has_seen:
                continue
            lc.has_seen.add(key)
            self._e6_pages.setdefault(lc.prn, []).append((key, page))
            del self._e6_pages[lc.prn][:-120]
            msg = self.has_col.add(page)
            if msg is None or msg.mt != 1:
                continue
            t_rx = (gps_seconds(self.source.reference_time + t)) % 604800.0
            try:
                mt1 = has_mod.parse_mt1(msg.data, self.has_corr.masks)
            except ValueError as e:
                self.report(f"HAS: message {msg.mid} not readable ({e})")
                continue
            self.has_corr.add(mt1, t_rx)
            parts = [w for w, v in (("mask", mt1.mask), ("orbit", mt1.orbit),
                                    ("clock", mt1.clock), ("code biases", mt1.code_bias)) if v]
            self.report(f"HAS: message {msg.mid} ({msg.k} pages, from "
                        f"{' '.join(f'E{p:02d}' for p in msg.prns)}): {', '.join(parts)}")
        for key in sorted(lc.has_seen)[:-120]:
            lc.has_seen.discard(key)

    def _navigation_l5band(self, lc: LiveChannel) -> None:
        """GPS L5 and L2C (CNAV), Galileo E5a (F/NAV), BeiDou B2a (B-CNAV2) and B2b
        (B-CNAV3): decode the stored window and collect the messages over several windows – an E5a
        ephemeris needs pages 1–4 (40 s), more than one window holds."""
        tr = lc.tracker.track(copy=False)
        system = lc.system
        name = po.sat_label(lc.prn)
        if system in ("l5", "l2c"):
            items = cnav.decode_track(tr, known=lc.l5msgs).messages
        elif system == "e5a":
            items = [p for p in fnav.decode_track(tr, known=lc.l5msgs).pages if p.crc_ok]
        elif system == "b2b":
            # one frame per second: after the first ones only the newest signal –
            # a gap of whole ms then shows at once (_mark_check)
            if lc.l5msgs:
                tr = _tail(tr, int((self.par.nav_every_s + 3.0) * 1000), 1)
            items = bcnav3.decode_track(tr, known=lc.l5msgs).frames
        else:
            items = bcnav2.decode_track(tr, known=lc.l5msgs).frames
        for m in items:
            lc.l5msgs.setdefault(m.period, m)
        for key in sorted(lc.l5msgs)[:-self.L5_KEEP[system]]:
            del lc.l5msgs[key]
        msgs = [lc.l5msgs[k] for k in sorted(lc.l5msgs)]
        if system in ("l5", "l2c"):
            acc = cnav.CnavChannel(prn=tr.prn, messages=msgs, system=system)
            cnav.assemble(acc)
            week = acc.week
            if acc.iono and (self.iono is None or self._iono_source == "cache"):
                self.iono = dict(acc.iono, dt_ls=self._leap_seconds())
                self._iono_source = "received"
                self.report(f"ionosphere parameters received ({name}, CNAV type 30)")
        elif system == "e5a":
            acc = fnav.FnavChannel(prn=tr.prn, pages=msgs)
            fnav._assign_time(acc)
            fnav.assemble(acc)
            week = None if acc.week is None else acc.week + inav.GST_WEEK_OFFSET
            if acc.iono and self.nequick is None:
                from . import nequick
                if nequick.available():
                    self.nequick = {k: acc.iono[k] for k in ("ai0", "ai1", "ai2")}
                    self.report(f"Galileo ionosphere (NeQuick G) received ({name})")
            if acc.utc and acc.utc.get("dt_ls") is not None:
                self.leap_other = int(acc.utc["dt_ls"])
            if acc.ggto and acc.ggto != self.ggto:
                if self.ggto is None:
                    self.report(f"GPS–Galileo time offset received ({name}: "
                                f"{acc.ggto['a0g'] * 1e9:+.1f} ns)")
                self.ggto = acc.ggto
        else:
            if system == "b2b":
                acc = bcnav3.Bcnav3Channel(prn=tr.prn, frames=msgs)
                bcnav3.assemble(acc)
            else:
                acc = bcnav2.Bcnav2Channel(prn=tr.prn, frames=msgs)
                bcnav2.assemble(acc)
            week = None if acc.week is None else acc.week + bcnav2.BDT_WEEK_OFFSET
            if acc.iono and acc.iono != self.bdgim:
                if self.bdgim is None:
                    self.report(f"BeiDou ionosphere (BDGIM) received ({name})")
                self.bdgim = {k: v for k, v in acc.iono.items() if k.startswith("alpha")}
            if acc.utc and acc.utc.get("dt_ls") is not None and self.leap_other is None:
                self.leap_other = int(acc.utc["dt_ls"]) + po.BDT_GPS_LEAP_S
            g = acc.bgto.get(1)                             # GNSS id 1 = GPS
            if g and g != self.bgto:
                if self.bgto is None:
                    self.report(f"GPS–BeiDou time offset received ({name}: "
                                f"{g['a0'] * 1e9:+.1f} ns)")
                self.bgto = g
        lc.l5note = acc.note
        tm = acc.time_mark()
        if tm is not None:
            if lc.time_mark is None:
                scale = {"l5": "GPS", "l2c": "GPS", "e5a": "GST"}.get(system, "BDT")
                t = tm["tow_s"] - (bcnav2.BDT_GPS_S if scale == "BDT" else 0.0)
                self.report(f"{name}: time mark ({scale} {t % nv.WEEK_S:.0f} s)")
            # GPS L5: GPS time; E5a: GST; B2a, B2b: BDT + 14 s (converted in _position)
            lc.time_mark = (tm["period"], tm["tow_s"])
        if week is not None:
            lc.week = week
        eph = acc.ephemeris
        if eph is not None:
            if eph.get("week") is None:
                eph["week"] = lc.week or self._week()
            iod = eph.get("iodnav", eph.get("iode", eph.get("toe")))
            old_iod = None if lc.eph is None else \
                lc.eph.get("iodnav", lc.eph.get("iode", lc.eph.get("toe")))
            if lc.eph is None or lc.eph_source != "received" or old_iod != iod:
                lc.eph, lc.eph_source = eph, "received"
                self.report(f"{name}: ephemeris received (t_oe {eph['toe']:.0f} s)")
                if self.guard:
                    old = self.cached.get(lc.prn)
                    if old is not None and abs(nv._time_diff(eph["toe"], old["toe"])) > \
                            EPH_VALID_S:
                        old = None
                    self.guard.ephemeris(self.ring.end / self.fs, lc.prn, eph, old)
                if self.par.cache:
                    self.cache.remember(lc.prn, eph)
        elif lc.eph is None and lc.prn in self.cached and lc.time_mark is not None:
            e = self.cached[lc.prn]
            if abs(nv._time_diff(lc.time_mark[1], e["toe"])) <= EPH_VALID_S:
                lc.eph, lc.eph_source = e, "cache"
                self.report(f"{name}: ephemeris from the cache")

    def _glonass_clock_mark(self, ch) -> Optional[dict]:
        """Time of the first string without string 1: string m starts 2(m − 1) s
        after a frame start, and frames start every 30 s of GLONASS time. The
        computer clock (a few seconds off at most) picks the right frame – a
        GLONASS hot start together with a cached ephemeris."""
        if not self.source.time_reliable:
            return None
        s0 = ch.strings[0]
        leap = self.leap_other if self.leap_other is not None else po.DEFAULT_LEAP_SECONDS
        t_c = gps_seconds(self.source.reference_time) + s0.sample / self.fs - self.TRAVEL_S
        week = int(t_c // nv.WEEK_S)
        _date, tod, _n4, _nt = gnav.gps_to_glonass(week, t_c - week * nv.WEEK_S, leap)
        want = 2.0 * (s0.m - 1)
        tod_x = want + 30.0 * round((tod - want) / 30.0)
        if abs(tod_x - tod) > 10.0:                 # clock more than 10 s off: no guess
            return None
        t_x = t_c + (tod_x - tod)
        return {"period": s0.period, "tow_s": t_x % nv.WEEK_S, "week": int(t_x // nv.WEEK_S),
                "sample": s0.sample}

    def _take_almanacs(self, system: str, almanacs: Dict[int, dict], week: Optional[int],
                       tow: Optional[float]) -> None:
        """Store newly received almanacs (for the search prediction)."""
        if not almanacs or week is None or tow is None:
            return
        t_now = week * nv.WEEK_S + tow
        new = [prn for prn, a in almanacs.items()
               if self.almanac.add(po.sat_id(system, prn), a, t_now)]
        if new:
            self._almanac_new += len(new)
            if self.par.cache:
                self.cache.remember_almanacs(self.almanac.items)

    def _navigation_beidou(self, lc: LiveChannel) -> None:
        """B-CNAV1: decode the frames of the stored window that are new. Every
        18 s frame carries the complete ephemeris and clock (subframe 2)."""
        tr = lc.tracker.track(copy=False)
        n = len(tr.data["sample"])
        last = max(lc.frames) if lc.frames else None
        # nothing to do until a frame after the last decoded one is complete
        if last is not None and tr.k0 + n < last + 2 * bcnav1.FRAME_SYMBOLS:
            return
        ch = bcnav1.decode_channel(tr)
        for f in ch.frames:
            old = lc.frames.get(f.period)
            if old is None or (f.sf2_ok + f.sf3_ok) > (old.sf2_ok + old.sf3_ok):
                lc.frames[f.period] = f
        for key in sorted(lc.frames)[:-4]:                  # about 72 s
            del lc.frames[key]
        acc = bcnav1.Bcnav1Channel(prn=lc.tracker.prn, symbols=0,
                                   frames=[lc.frames[k] for k in sorted(lc.frames)])
        bcnav1._assign_time(acc)
        bcnav1._assemble(acc)
        if acc.utc and acc.utc.get("dt_ls") is not None and self.leap_other is None:
            self.leap_other = int(acc.utc["dt_ls"]) + po.BDT_GPS_LEAP_S
        if acc.iono and acc.iono != self.bdgim:
            if self.bdgim is None:
                self.report(f"BeiDou ionosphere (BDGIM) received ({po.sat_label(lc.prn)})")
            self.bdgim = {k: v for k, v in acc.iono.items() if k.startswith("alpha")}
        tm0 = acc.time_mark()
        self._take_almanacs("beidou", acc.almanac,
                            None if acc.week is None else acc.week + bcnav1.BDT_WEEK_OFFSET,
                            None if tm0 is None else tm0["tow_s"])
        g = acc.bgto.get(1)                                 # GNSS id 1 = GPS
        if g and g != self.bgto:
            first = self.bgto is None
            self.bgto = g
            if first:
                self.report(f"GPS–BeiDou time offset received ({po.sat_label(lc.prn)}: "
                            f"{g['a0'] * 1e9:+.1f} ns)")
        tm = acc.time_mark()
        if tm is not None:
            if lc.time_mark is None:
                self.report(f"{po.sat_label(lc.prn)}: time mark from subframe 1 "
                            f"(BDT {(tm['tow_s'] - bcnav1.BDT_GPS_S) % nv.WEEK_S:.0f} s)")
            lc.time_mark = (tm["period"], tm["tow_s"])     # GPS second of week
        if acc.week is not None:
            lc.week = acc.week + bcnav1.BDT_WEEK_OFFSET
        eph = acc.ephemeris
        if eph is not None:
            if lc.eph is None or lc.eph_source != "received" or \
                    lc.eph.get("iode") != eph.get("iode"):
                lc.eph, lc.eph_source = eph, "received"
                self.report(f"{po.sat_label(lc.prn)}: ephemeris received "
                            f"(IODE {eph.get('iode')})")
                if self.guard:
                    old = self.cached.get(lc.prn)
                    if old is not None and abs(nv._time_diff(eph["toe"], old["toe"])) > \
                            EPH_VALID_S:
                        old = None
                    self.guard.ephemeris(self.ring.end / self.fs, lc.prn, eph, old)
                if self.par.cache:
                    self.cache.remember(lc.prn, eph)
        elif lc.eph is None and lc.prn in self.cached and lc.time_mark is not None:
            e = self.cached[lc.prn]
            if abs(nv._time_diff(lc.time_mark[1], e["toe"])) <= EPH_VALID_S:
                lc.eph, lc.eph_source = e, "cache"
                self.report(f"{po.sat_label(lc.prn)}: ephemeris from the cache")

    def _osnma(self, lc: LiveChannel, acc) -> None:
        """Hand the pages to the OSNMA receiver and report what it found."""
        if self.osnma is None:
            return
        if self._osnma_notes:
            for n in self._osnma_notes:
                self.report("OSNMA: " + n)
            self._osnma_notes = []
        week = acc.week if acc.week is not None else \
            (lc.week - inav.GST_WEEK_OFFSET if lc.week else None)
        if week is None:
            return
        for p in acc.pages:
            if p.tow_s is not None and p.word is not None:
                # OSNMA uses the plain Galileo PRN (PRNA/PRND), not the satellite id
                self.osnma.add_page(lc.prn - po.GAL_ID, week * osnma.WEEK_S + int(round(p.tow_s)),
                                    p.osnma, "".join(map(str, p.word)), p.crc_ok)
        for m in self.osnma.process():
            self.report("OSNMA: " + m)
        if self.guard:
            self.guard.osnma(self.ring.end / self.fs, self.osnma.status())

    def _week(self) -> Optional[int]:
        """GPS week: once known, it is remembered (even if all channels are gone)."""
        for lc in self.channels.values():
            for w in (lc.week, (lc.eph or {}).get("week")):
                if w is not None:
                    self.week = w
                    return w
        if self.week is None and self.cached:
            self.week = next(iter(self.cached.values())).get("week")
        return self.week

    fix_week: Optional[int] = None      # week of t0, once known

    def _fix_week(self) -> Optional[int]:
        """GPS week in which the time of the positions counts. That time runs on past
        604800 s when the week changes during reception; the week of the satellites
        does not belong to it any more then."""
        if self.fix_week is None and self.solutions and (week := self._week()) is not None:
            self.fix_week = week - int(self.solutions[-1].t_gps // nv.WEEK_S)
        return self.fix_week

    # ---- position ----------------------------------------------------------
    SHARE_AGE_S = 120.0                 # last position at most this old …
    SHARE_TOL_S = 1e-4                  # … and 0.1 ms: 30 km of movement in between

    def _share_time(self) -> None:
        """L5 and E5b band, after a data gap: one satellite with a time mark gives
        it to the others. Each would otherwise wait for its own next message – F/NAV
        of E5a up to 20 s, B-CNAV2 of B2a up to 6 s (live runs of 19 Dec 2026: no
        position for 20–30 s after each gap, BeiDou was ready long before Galileo).

        The receiver time follows from the first satellite, the last position and the
        orbits, the transmit time of the others from that to some µs. It must agree
        with their code (whole ms) and symbols, else nothing is taken over. The own
        time mark replaces the calculated one as soon as it is decoded."""
        last = self.solutions[-1] if self.solutions else None
        if last is None or self.ring.end - last.sample > self.SHARE_AGE_S * self.fs:
            return
        have, need = [], []
        for lc in self.channels.values():
            if lc.system in OWN_BANDS and not lc.glonass and lc.eph is not None and not lc.eph.get("health", 0):
                if lc.time_mark is None:
                    need.append(lc)
                elif lc.time_mark is not lc.shared:
                    have.append(lc)
        if not need:
            return
        rx = np.asarray(last.ecef, dtype=float)

        def newest(lc):
            """(absolute code period, its start sample, periods since a symbol start)."""
            tr = lc.tracker.track(copy=False)
            n = len(tr.data["sample"])
            if n < 300 or tr.bit_boundary is None \
                    or not (tr.data["mode"][-50:] == MODE_PLL).all() \
                    or _faded(tr.data["cn0"], lc.periods_per_s) \
                    or _dipped(tr.data["cn0"], lc.periods_per_s):
                return None
            sync = lc.tracker.SYNC_PERIOD
            return tr.k0 + n - 1, float(tr.data["sample"][-1]), (n - 1 - tr.bit_boundary) % sync

        def to_gps(lc, t):
            """System time of the satellite → GPS time, as in _position."""
            return t - (po.ggto_s(self.ggto, t) if lc.system in ("e5a", "e5b") else
                        po.bgto_s(self.bgto, t) if lc.system in ("b2a", "b2b", "b3i", "b2i") else 0.0)

        if not have:
            self._pilot_time([lc for lc in need if lc.system == "l2c"], last, rx, newest)
            return
        times = []                                       # GPS time of sample 0
        for lc in have:
            x = newest(lc)
            if x is None:
                continue
            k, sample, _ = x
            t_sv = po.same_week(to_gps(lc, lc.time_mark[1] + (k - lc.time_mark[0])
                                       / lc.periods_per_s), last.t_gps)
            t_tx = t_sv - nv.clock_correction(lc.eph, t_sv)
            travel = 0.075
            for _ in range(3):
                travel = float(np.linalg.norm(
                    po.sagnac(po.satellite_position(lc.eph, t_tx), travel) - rx)) / C
            times.append(t_tx + travel - sample / self.fs)
        if not times or max(times) - min(times) > self.SHARE_TOL_S:
            return                                       # also: a mark from before a gap
        t0, named = float(np.median(times)), []
        for lc in need:
            x = newest(lc)
            if x is None:
                continue
            k, sample, in_symbol = x
            t_sv, _az, _el = po.signal_time(lc.eph, rx, t0 + sample / self.fs, atmosphere=False)
            t_sv += t_sv - to_gps(lc, t_sv)
            count = round(t_sv * lc.periods_per_s)       # code periods of the week
            if abs(t_sv - count / lc.periods_per_s) > self.SHARE_TOL_S \
                    or (count - in_symbol) % lc.tracker.SYNC_PERIOD:
                continue
            lc.time_mark = lc.shared = (k, (count / lc.periods_per_s) % nv.WEEK_S)
            named.append(po.sat_label(lc.prn))
        if named:
            self.report(f"time taken over from {po.sat_label(have[0].prn)} and the last position: "
                        f"{', '.join(named)}")

    def _pilot_time(self, need: List[LiveChannel], last, rx: np.ndarray, newest) -> None:
        """L2C after a data gap: the CL code starts at every multiple of 1.5 s of GPS
        time, so a tracked pilot gives the time but for multiples of 1.5 s. These
        follow from the last position and the sample count, which a gap shifts by
        its length. No message of 12 s has to be awaited. All satellites – two at
        least – must show the same shift to 0.1 ms.

        A gap whose length nobody knows may be longer than half of the 1.5 s (replay
        22 Dec 2026: 6.5 s taken for 0.5 s, position 15 km off). The satellites have
        moved on differently in each 1.5 s, by some 100 m: only the right multiple
        puts all their codes in line with the last position. If that is not clear,
        the messages have to give the time."""
        period = l2c_mod.CL_MS / 1000.0
        ready = []
        for lc in need:
            x, start = newest(lc), lc.tracker.pilot_start
            if x is None or start is None:
                continue
            k, sample, _ = x
            ready.append((lc, k, last.t_gps + (sample - last.sample) / self.fs,
                          ((k - start) % l2c_mod.CL_MS) / lc.periods_per_s))
        if len(ready) < 2:
            return

        def at(gap):
            """(gap + rest [s], satellite, code period, its time) for a gap of this length."""
            out = []
            for lc, k, t, phase in ready:
                t_sv = po.signal_time(lc.eph, rx, t + gap, atmosphere=False)[0]
                t_code = round((t_sv - phase) / period) * period + phase
                out.append((gap + t_code - t_sv, lc, k, t_code))
            return out

        def spread(f):
            return max(x[0] for x in f) - min(x[0] for x in f)
        found = at(0.0)
        if spread(found) > self.SHARE_TOL_S:
            return
        rest = float(np.median([f[0] for f in found]))
        if abs(rest) > self.PILOT_KNOWN_S or spread(found) > self.PILOT_FIT_S:
            tries = sorted((at(rest + i * period) for i in range(self.PILOT_TRIES)
                            if rest + i * period > -self.PILOT_KNOWN_S), key=spread)
            if spread(tries[0]) > self.PILOT_FIT_S or \
                    spread(tries[1]) < 3.0 * max(spread(tries[0]), self.PILOT_NOISE_S):
                return
            found = tries[0]
        shifts = [f[0] for f in found]
        for _, lc, k, t_code in found:
            lc.time_mark = lc.shared = (k, t_code % nv.WEEK_S)
        self.report(f"time taken from the pilot codes (gap of {1000 * np.median(shifts):.2f} ms): "
                    + ", ".join(po.sat_label(f[1].prn) for f in found))

    # _pilot_time: a shift below this is no unknown gap (the samples were counted) [s];
    # codes in line with the last position; their noise after 1 s; lengths tried (60 s)
    PILOT_KNOWN_S, PILOT_FIT_S, PILOT_NOISE_S, PILOT_TRIES = 2e-5, 1.5e-6, 1e-7, 40

    def _position(self) -> None:
        if self.ring.end < self.next_pos:
            return
        step = int(self.par.interval * self.fs)
        if not self.par.positioning:            # stage 16: second HackRF
            self.next_pos = self.ring.end + step
            self._share_time()                  # the first one collects the channels
            return
        end_b = self._partner_end() if self.partner is not None else None
        join = self.partner is not None
        if end_b is not None and end_b < self.next_pos:
            if self.ring.end - end_b < self.PARTNER_WAIT_S * self.fs:
                return                          # its signal for this epoch is on the way
            join = False                        # it has stopped: go on alone
        # waited for the second HackRF: the next epoch still follows after one interval
        self.next_pos = (self.next_pos if end_b is not None and join
                         and self.ring.end - self.next_pos < self.PARTNER_WAIT_S * self.fs
                         else self.ring.end) + step
        if self.partner is not None:
            t = self.next_pos / self.fs
            self.partner.expect((t + self.tie.expected(t)) * self.partner.fs)
        self._share_time()
        chans, without = self._collect_channels()
        if join:
            chans = self._join(chans)
        self._solve(chans, without)

    #: the position waits this long for the signal of the second HackRF [s]
    PARTNER_WAIT_S = 3.0

    def expect(self, sample: float) -> None:
        """The next epoch needs this receiver's channels up to this sample: nothing to
        do here, they are collected when needed (secondprocess has to ask for them)."""

    def _partner_end(self) -> Optional[float]:
        """Newest sample of the second HackRF in the samples of this one (None
        until the two are tied)."""
        if not self.tie.usable:
            return None
        t_b = self.partner.ring.end / self.partner.fs
        return (t_b - self.tie.tie.delta0_s) / (1.0 + self.tie.tie.rate) * self.fs

    def _join(self, chans: List[po.Channel]) -> List[po.Channel]:
        """Stage 16: the satellites of the second HackRF, tied to this one's time."""
        from . import twodev
        # collected now: a list the second HackRF had stored once per second could be
        # a second old – the same epoch was then solved twice and the next one left
        # out (22 Dec 2026: 90 of 554 solutions)
        have = {c.prn for c in chans}
        other = [k for k in self.partner._collect_channels()[0] if k.prn not in have]
        if not chans or not other:
            return chans
        s = min(k.sample[-1] for k in chans) - 0.25 * self.fs
        if not self.tie.points and self.source.time_reliable \
                and self.partner.source.time_reliable:
            # start guess: the computer clock at the first sample of each stream
            self.tie.guess = self.source.reference_time - self.partner.source.reference_time
        # the epoch must lie in the signal of both: the second stream may arrive later
        end_b = min(k.sample[-1] for k in other) / self.partner.fs - 0.25
        s = min(s, (end_b - self.tie.expected(s / self.fs)) * self.fs)
        corr = self._corrections()
        was = self.tie.usable
        note = self.tie.update(chans, other, s, self.fs, self.partner.fs, corr,
                               self.par.mask_deg,
                               rate=self._crystal_difference())
        if note:
            self.report(note)
        if not (was and self.tie.usable):
            return chans            # just tied: joint from the next epoch, which waits for B
        return twodev.joint_channels(chans, other, self.tie.tie, self.fs, self.partner.fs)

    def ionosphere(self) -> dict:
        """The received ionosphere models by name (Corrections)."""
        return {"iono_params": self.iono, "bdgim": self.bdgim, "nequick": self.nequick,
                "b1i_iono": self.b1i_iono}

    def _corrections(self) -> po.Corrections:
        """Ionosphere models of this receiver; what it has not received comes from the
        second HackRF (Galileo or BeiDou may be there only)."""
        models = self.ionosphere()
        if self.partner is not None:
            other = self.partner.ionosphere()
            models = {k: v or other[k] for k, v in models.items()}
        if models["bdgim"]:
            models["b1i_iono"] = None
        return po.Corrections(ionosphere=self.par.ionosphere,
                              troposphere=self.par.troposphere, isb=self.par.isb, **models)

    def _collect_channels(self) -> Tuple[List[po.Channel], List[int]]:
        """Channels with time mark and ephemeris for the position, and the
        satellites still waiting for them."""
        chans = []
        without = []
        for lc in self.channels.values():
            if lc.eph is None or lc.time_mark is None:
                without.append(lc.prn)
                continue
            if lc.eph.get("health", 0) != 0:
                if not lc.flagged:
                    lc.flagged = True
                    self.report(f"{sat_text(lc.prn)}: satellite flagged unhealthy "
                                f"({_health_text(lc.eph)}) – not used")
                continue
            # the second HackRF's channels are used later, by the first receiver: by
            # then its tracker has moved its data (21 Dec 2026: 10 s off) – a copy
            tr = lc.tracker.track(copy=not self.par.positioning)
            d = tr.data
            if len(d["sample"]) < 300:
                continue
            # C/N0 is filled in blocks (Galileo: every 400 ms, backwards): the newest
            # periods may still be empty
            if _faded(d["cn0"], lc.periods_per_s) or \
                    lc.system in OWN_BANDS and _dipped(d["cn0"], lc.periods_per_s):
                continue                       # just lost the signal: code phase meaningless
            fresh = d["sample"] > d["sample"][-1] - 0.5 * self.fs
            ok = (d["mode"] == MODE_PLL) & (np.isfinite(d["cn0"]) | fresh)
            tow, period_s = lc.time_mark[1], 1.0 / lc.periods_per_s
            if lc.galileo or lc.system in ("e5a", "e5b"):
                tow -= po.ggto_s(self.ggto, tow)                 # GST -> GPS time
            elif lc.beidou or lc.d1msg or lc.system in ("b2a", "b2b"):
                tow -= po.bgto_s(self.bgto, tow)                 # BDT + 14 s -> GPS time
            eph = lc.eph
            if self.sbas is not None and lc.gps and "prn" not in eph:
                eph = lc.eph = dict(eph, prn=lc.prn)        # SBAS corrections need the PRN
            chans.append(po.Channel(lc.prn, eph, d["sample"], ok, lc.time_mark[0] - tr.k0,
                                    tow, d["f_carrier"], d["carrier_phase"], d["cn0"],
                                    period_s, device=1 if self.par.label else 0))
        if self.sbas is not None and (self.par.sbas_ranging or self.par.sbas_ranging_anyway) \
                and len(chans) >= 4:
            chans = chans + self.sbas.ranging_channels(self._gps_time_of,
                                                       self.par.sbas_ranging_anyway)
        return chans, without

    def _solve(self, chans: List[po.Channel], without: List[int]) -> None:
        self.pos_channels = chans
        s = min(k.sample[-1] for k in chans) - 0.25 * self.fs if chans else 0.0
        need = self.par.estimator.bridge_sats if self.estimator.can_bridge(s) else 4
        if len(chans) < need:
            self.note = (f"{len(chans)} of 4 satellites ready"
                         + (f" – waiting for navigation data from "
                            f"{', '.join(sat_text(i) for i in sorted(without))}"
                            if without else ""))
            return
        meas = [(k.prn, t) for k in chans if (t := k.t_sv(s)) is not None]
        if len(meas) < need:
            self.note = f"only {len(meas)} valid measurements at the epoch"
            return
        if self.t0 is None:
            self.t0 = max(t for _, t in meas) + 0.070 - s / self.fs
        corr = self._corrections()
        if self.par.d2 and any(self._d2_counts):
            corr.bds_d2 = self.d2
        if self.sbas is not None:
            self.sbas.feed(self._gps_time_of)
            corr.sbas = self.sbas.corr
        hc = self.has_corr if self.has_corr is not None else \
            getattr(self.partner, "has_corr", None)
        if hc is not None and hc.clock:          # stage 17: HAS of the E6 HackRF
            corr.has = hc
        resumes = self.estimator.resumes
        sol, snapshot = self.estimator.epoch(chans, s, self.t0 + s / self.fs, corr,
                                             self.par.mask_deg)
        if self.estimator.resumes > resumes:
            self.report(f"position from before the gap carried on (a single measurement is "
                        f"{self.estimator.resume_off_m:.0f} m from it)")
        if sol is None:
            self.note = "no solution (geometry or measurement errors)"
            return
        if corr.has is not None and corr.has.used and not self._has_used:
            self.report(f"HAS corrections in use ({len(corr.has.clock)} clocks, "
                        f"{len(corr.has.orbit)} orbits from E6)")
        if corr.has is not None:
            self._has_used = corr.has.used
        pdop = max(float((getattr(x, "dop", None) or {}).get("pdop", 0.0) or 0.0)
                   for x in (sol, snapshot) if x is not None)
        if not pdop <= self.par.max_pdop:                  # also inf / nan
            if len(sol.sats) < 4:
                # not the geometry: satellites are missing, say which and why
                why = ", ".join(f"{sat_text(i)} {w}" for i, w in sorted(sol.rejected.items()))
                reason = f"only {len(sol.sats)} of 4 satellites usable" + (f" ({why})" if why else "")
                self.note = f"{reason} – epoch dropped"
            else:
                reason = (f"geometry too weak (PDOP {pdop:.0f}, limit {self.par.max_pdop:.0f}) – "
                          f"{len(chans)} satellites")
                self.note = f"geometry too weak (PDOP {pdop:.0f}) – epoch dropped"
            if not self._weak_noted:
                self._weak_noted = True
                self.report(f"position dropped: {reason}")
            return
        self._weak_noted = False
        if self.sbas is not None:
            sol.integrity = sbas.protection_for_solution(
                sol, self.sbas.corr, chans, self.iono or nv.EXAMPLE_IONO_UTC, s)
        self.solutions.append(sol)
        self.note = ""
        self._space_weather(sol, s)
        self._aircraft(sol, s)
        if self.guard:
            expected = None
            if self.source.time_reliable:
                expected = (gps_seconds(self.source.reference_time) + s / self.fs) % nv.WEEK_S
            # the guard looks at the raw single-epoch solution: a filter would hide jumps
            if snapshot is not None:
                self.guard.solution(self.ring.end / self.fs, snapshot, chans, expected,
                                    filtered=sol)
        if self.first_fix_s is None:
            self.first_fix_s = s / self.fs
            la, lo, h = sol.lla
            self.report(f"first position after {s / self.fs:.1f} s: {la:.5f}° {lo:.5f}° "
                        f"{po.maidenhead(la, lo, 8)} ({len(sol.sats)} satellites)"
                        + (f" – {weak}" if (weak := po.weak_geometry(sol.dop)) else ""))

    # ---- state for the display ---------------------------------------------
    def _channel_state(self, lc: LiveChannel, last: Optional[po.Solution]) -> dict:
        v = lc.tracker
        n = v.k - v.k0
        d = v.data
        cn0 = d["cn0"][:n]
        cn0 = cn0[np.isfinite(cn0)]
        lock = d["lock"][:n]
        lock = lock[np.isfinite(lock)]
        if v.bit_boundary is None:
            t = (self.ring.end - lc.begin) / self.fs
            state = "settling" if t < v.par.settle_time else \
                ("bit search" if lc.gps else "secondary code search")
        elif lc.eph is not None and lc.eph.get("health", 0) != 0:
            state = "unhealthy – not used"
        elif lc.eph is not None and lc.time_mark is not None:
            state = "ready"
        elif lc.system == "e6":                  # stage 17: HAS pages only
            n_has = sum(1 for _, p in self._e6_pages.get(lc.prn, ()) if p is not None)
            state = (f"C/NAV: {len(lc.has_seen)} pages, HAS {n_has}" if lc.has_seen
                     else "PLL, waiting for a C/NAV page (1 s)")
        elif lc.l5band and lc.system not in ("e5b", "b3i", "b2i", "g2"):
            what = {"l5": "a message (6 s)", "e5a": "a page (10 s)", "b2a": "a frame (3 s)",
                    "b2b": "a frame (1 s)", "l2c": "a message (12 s)"}
            state = (lc.l5note or "ephemeris") if lc.l5msgs else \
                f"PLL, waiting for {what[lc.system]}"
        elif lc.glonass:
            state = (f"ephemeris (strings {lc.glo_have})" if lc.glo_have else
                     "PLL, searching time marks (2 s)")
        elif lc.d1msg:
            have = sorted({sf.fra_id for sf in lc.d1.values()})
            state = (f"ephemeris (subframes {have})" if have else
                     "PLL, searching preamble (D1)")
        elif lc.beidou:
            ok = [f for f in lc.frames.values() if f.sf2_ok]
            state = "ephemeris (subframe 2 without valid CRC)" if lc.frames and not ok \
                else ("ephemeris (IODE/IODC)" if ok else "PLL, waiting for a frame (18 s)")
        elif lc.galileo or lc.system == "e5b":
            have = {p.word_type for p in lc.pages.values() if p.crc_ok}
            missing = [w for w in (1, 2, 3, 4) if w not in have]
            state = ("ephemeris (missing word " + ",".join(map(str, missing)) + ")") \
                if lc.pages else "PLL, searching page sync"
        elif lc.time_mark is not None:
            missing = sorted({1, 2, 3} - {sf.id for sf in lc.subframes.values() if sf.ok})
            state = "ephemeris (missing SF " + ",".join(map(str, missing)) + ")" if missing \
                else "ephemeris"
        else:
            state = "PLL, searching preamble"
        return seen_from({
            "prn": lc.prn, "name": po.sat_label(lc.prn), "system": v.SYSTEM, "state": state,
            "cn0": float(cn0[-1]) if cn0.size else None,
            "doppler": float(d["f_carrier"][n - 1]) if n else None,
            "lock": float(lock[-1]) if lock.size else None,
            "subframes": len(lc.pages) if lc.galileo or lc.system == "e5b" else
            (len(lc.frames) if lc.beidou else len(lc.d1) if lc.d1msg else
             len(lc.l5msgs) if lc.l5band else len(lc.subframes)),
            "ephemeris": lc.eph_source if lc.eph is not None else "",
            "since_s": (self.ring.end - lc.begin) / self.fs,
            "osnma": _joined(self.osnma.label(lc.prn - po.GAL_ID)
                             if lc.galileo and self.osnma is not None else
                             self._d2_label(lc) if lc.b1i else self._sbas_label(lc),
                             self._has_label(lc)),
        }, lc.eph, last)

    def channel_states(self, last: Optional[po.Solution]) -> List[dict]:
        return [self._channel_state(lc, last) for _, lc in sorted(self.channels.items())]

    def detail_view(self, name: str, sid: Optional[int] = None) -> dict:
        """One view of livedetail for this receiver alone."""
        return livedetail.of_one(self, name, sid)

    def _has_state(self) -> Optional[dict]:
        """Stage 17: HAS of the E6 receiver (this one or the partner) for the display."""
        rx = self if self.has_corr is not None else self.partner
        hc = getattr(rx, "has_corr", None)
        if hc is None:
            return None
        return {"messages": len(rx.has_col.messages), "clocks": len(hc.clock),
                "orbits": len(hc.orbit),
                "corrected": [po.sat_label(lc.sid) for lc in self.channels.values()
                              if self._has_label(lc)]}

    def _has_label(self, lc: LiveChannel) -> str:
        """Stage 17: "HAS" when the HAS corrections of the E6 HackRF apply to this
        GPS L1 C/A or Galileo E1 satellite now."""
        hc = self.has_corr if self.has_corr is not None else \
            getattr(self.partner, "has_corr", None)
        if hc is None or not hc.clock or lc.eph is None or not (lc.gps or lc.galileo):
            return ""
        t = self._gps_time_of(self.ring.end)
        if t is None:
            return ""
        system = "gps" if lc.gps else "galileo"
        iod = lc.eph.get("iode") if lc.gps else lc.eph.get("iodnav")
        return "HAS" if hc.for_sat(system, lc.tracker.prn, iod, t, count=False) else ""

    def _d2_label(self, lc: LiveChannel) -> Optional[str]:
        """B1I satellite with a usable D2 equivalent clock correction Δt (beta)."""
        if not self.par.d2 or not self.d2.sat:
            return None
        t = self._gps_time_of(self.ring.end)
        if t is None:
            return None
        return "D2 Δt" if self.d2.for_sat(lc.tracker.prn, t) is not None else None

    def load(self) -> Optional[float]:
        sig = sum(a for a, _ in self._last)
        return sum(b for _, b in self._last) / sig if sig else None

    def state(self) -> dict:
        last = self.solutions[-1] if self.solutions else None
        z = {
            "runtime_s": self.ring.end / self.fs,
            "source": self.source.name,
            "level_dbfs": self.source.info.get("dbfs"),
            "dropped_s": self.source.dropped / self.fs,
            "data_gaps": [dict(g) for g in self.data_gaps],
            "gaps_s": self.ring.gaps / self.fs,
            "backlog_s": self.source.backlog / self.fs,
            "load": self.load(),
            "search_running": self._search is not None,
            "channels": self.channel_states(last)
            + ([dict(z, device=1) for z in self.partner.channel_states(last)]
               if self.partner is not None else []),
            "second": None if self.partner is None else
            {"dropped_s": self.partner.source.dropped / self.partner.fs,
             "load": self.partner.load()},
            "tie": None if self.tie is None or self.tie.tie is None else
            dict(text=self.tie.tie.text(), ready=self.tie.usable,
                 delta0_ms=self.tie.tie.delta0_s * 1e3, rate_ppm=self.tie.tie.rate_ppm,
                 restarts=self.tie.restarts),
            "lost": dict(self.lost),
            "almanacs": self.almanac.systems(),
            "first_fix_s": self.first_fix_s,
            "note": self.note,
            # the second HackRF's messages too (its own state() is never asked for)
            "messages": self._new + (self.partner._new if self.partner is not None else []),
            "solution": None, "summary": None, "points": [],
            "iono_received": self.iono is not None and self.iono != self.cache.iono_utc
            if self.par.cache else self.iono is not None,
            "error": self.source.error,
            "guard": self.guard.state() if self.guard else None,
            "osnma": None if self.osnma is None else
            dict(self.osnma.status(), summary=self.osnma.summary()),
            "sbas": None if self.sbas is None else
            self.sbas.state(self._gps_time_of(self.ring.end)),
            "aircraft": self._adsb_state,
            "has": self._has_state(),
            "satstatus": self._sat_info,
            "d2": dict(self.d2.state(), applied=self.par.d2)
            if self.d2.geos or self.d2.grid else None,
        }
        self._new = []
        if self.partner is not None:
            self.partner._new = []
        if self.detail is not None:
            views, sid = self.detail
            try:
                z["detail"] = livedetail.collect(self, views, sid)
            except Exception as e:             # noqa: BLE001 – a display must not stop the receiver
                z["detail"] = {"error": f"{type(e).__name__}: {e}"}
        if last is not None:
            la, lo, h = last.lla
            week = self._fix_week()
            z["solution"] = {
                "lat": la, "lon": lo, "height": h,
                "height_msl": geoid.above_sea_level(la, lo, h), "locator": po.maidenhead(la, lo, 8),
                "satellites": last.sats, "dop": last.dop, "rms": last.rms,
                "rejected": last.rejected,
                "gps_time": nv.gps_time_text(week, last.t_gps),
                "utc": nv.gps_time_text(week, last.t_gps - self._leap_seconds())
                .replace(" GPS", " UTC"),
                "age_s": (self.ring.end - last.sample) / self.fs,
                "time_utc": _clock_text(last.t_gps - self._leap_seconds()),
                "az_el": {p: list(v) for p, v in last.az_el.items()},
                "kind": last.kind, "smoothed": last.smoothed,
                "speed": last.speed,
                "velocity_enu": None if last.velocity is None
                else [float(v) for v in last.velocity_enu],
                "drift_ppm": None if last.drift_mps is None else last.drift_mps / C * 1e6,
                "names": [po.sat_label(i) for i in last.sats],
                "isb_m": last.isb_m,
                "isb_bds_m": last.isb_bds_m,
                "isb_glo_m": last.isb_glo_m,
                "isb_e5a_m": last.isb_e5a_m,
                "isb_b2a_m": last.isb_b2a_m,
                "isb_e5b_m": last.isb_e5b_m,
                "isb_b2b_m": last.isb_b2b_m,
                "isb_b3i_m": last.isb_b3i_m,
                "isb_g2_m": last.isb_g2_m,
                "isb_b2i_m": last.isb_b2i_m,
                "space_weather": None if self.space is None else self.space.summary(),
                "integrity": last.integrity,
            }
            limit = last.sample - self.par.average_s * self.fs
            selection = [l for l in self.solutions if l.sample >= limit]
            z["summary"] = po.summary(
                selection, self.par.reference, week, self._leap_seconds(),
                self.pos_channels or None)
            from .radar import horizontal_sigma
            z["points"] = [[float(v) for v in l.ecef] + [l.sample / self.fs, horizontal_sigma(l)]
                           for l in list(self.solutions)[-600:]]
        return z

    def _space_weather(self, sol, s: float) -> None:
        """Every 10 minutes of signal time: the space weather at the time of the fix
        from the local files (nothing is downloaded here). It goes to the guard as
        context and to the Kalman filter as ionosphere uncertainty."""
        if not self.par.spaceweather or s / self.fs < self._space_next:
            return
        self._space_next = s / self.fs + 600.0
        week = self._fix_week()
        if week is None:
            return
        from . import spaceweather as sw
        try:
            c = sw.conditions_at(sw.gps_to_utc(week, sol.t_gps, self._leap_seconds()),
                                 self.par.spaceweather_dir)
        except (OSError, ValueError):
            c = None
        changed = (c is None) != (self.space is None) or \
            (c is not None and c.summary() != self.space.summary())
        self.space = c
        if c is not None and changed:
            self.report(f"space weather: {c.summary()}")
        if self.estimator is not None:
            from dataclasses import replace
            self.estimator.par = replace(
                self.estimator.par,
                iono_sigma_zenith=c.iono_sigma_m() if c is not None and c.kp is not None else 0.0)
        if self.guard is not None:
            self.guard.space_weather(s / self.fs, c)

    # ---- stage 11: aircraft (online ADS-B) ----------------------------------
    def _realtime(self) -> bool:
        src = self.source
        if isinstance(src, WideSource):
            src = src.inner
        return isinstance(src, HackRFSource)

    def _aircraft(self, sol, s: float) -> None:
        """Starts the query thread at the first fix (centre: adsb_center or the fix,
        rounded) and hands its results to the guard."""
        if not self.par.adsb:
            return
        if self._adsb_thread is None:
            if not self._realtime() and self.par.adsb_fetch is None:
                if self.adsb is None:
                    self.adsb = False
                    self.report("aircraft (ADS-B): only live with the HackRF – the online "
                                "data is of now, not of the recording")
                return
            from . import adsb
            c = self.par.adsb_center or tuple(sol.lla[:2])
            self._adsb_center = adsb.round_centre(c[0], c[1], self.par.adsb_round_deg)
            self.adsb = adsb.Watch(source=self.par.adsb_source,
                                   radius_nm=self.par.adsb_radius_nm)
            self._adsb_thread = threading.Thread(target=self._adsb_loop, daemon=True,
                                                 name="adsb")
            self._adsb_thread.start()
            self.report(f"aircraft (ADS-B): online data from {self.par.adsb_source} every "
                        f"{self.par.adsb_interval_s / 60:.0f} min, "
                        f"{self.par.adsb_radius_nm:.0f} NM around a point rounded to "
                        f"{self.par.adsb_round_deg:g}°")
        with self._adsb_lock:
            new, self._adsb_new = self._adsb_new, []
        for item in new:
            if isinstance(item, str):
                self.report(f"aircraft (ADS-B): {item}")
                continue
            z = self.adsb.assess(item)
            first = self._adsb_state is None
            self._adsb_state = z.as_dict(*self._adsb_center)
            if first or z.jam_level or z.spoof_level:
                self.report(f"aircraft (ADS-B): {z.summary()}")
            if self.guard is not None:
                self.guard.aircraft(s / self.fs, z)

    OWN_AIRCRAFT_S = 10.0

    def _own_reception(self) -> None:
        """Stage 20: hands the aircraft received here to the guard – also without a position of our
        own, which is just what is missing under jamming."""
        if self.own_aircraft is None or self.ring.end < self._own_next:
            return
        self._own_next = self.ring.end + int(self.OWN_AIRCRAFT_S * self.fs)
        from . import adsb
        t = self.ring.end / self.fs
        if self._own_watch is None:
            self._own_watch = adsb.Watch(source="own reception", radius_nm=adsb.MAX_RADIUS_NM)
        data = self.own_aircraft()
        if data is None:
            if self._own_running:
                self._own_running = False
                self.report("aircraft (own reception): ended")
                if self.guard is not None:
                    self.guard.aircraft_ended(t, self._own_watch.source)
            return
        z = self._own_watch.assess(data)
        if not self._own_running or z.jam_level or z.spoof_level:
            self.report(f"aircraft (own reception): {z.summary()}")
        self._own_running = True
        if self._adsb_center is None:                   # else the online data are shown
            c = self.solutions[-1].lla[:2] if self.solutions else (None, None)
            self._adsb_state = z.as_dict(*c)
        if self.guard is not None:
            self.guard.aircraft(t, z)

    def _adsb_loop(self) -> None:
        from . import adsb
        lat, lon = self._adsb_center
        wait = 0.0
        while not self._adsb_stop.wait(wait):
            wait = max(self.par.adsb_interval_s, adsb.MIN_INTERVAL_S)
            try:
                if self.par.adsb_fetch is not None:
                    data = self.par.adsb_fetch(lat, lon, self.par.adsb_radius_nm)
                else:
                    data = adsb.fetch(lat, lon, self.par.adsb_radius_nm, self.par.adsb_source,
                                      step=0)                  # centre is already rounded
                item = data
            except adsb.FetchError as e:
                item = f"query failed ({e})"
                if e.retry_after:
                    wait = max(wait, e.retry_after)
            except Exception as e:                             # noqa: BLE001 – keep running
                item = f"query failed ({type(e).__name__}: {e})"
            with self._adsb_lock:
                self._adsb_new.append(item)

    # ---- stage 12: satellite status ---------------------------------------
    def _unix_now(self) -> float:
        """Time of the newest signal: wall clock live, else the recording's time."""
        src = self.source.inner if isinstance(self.source, WideSource) else self.source
        if self._realtime() or not getattr(src, "time_reliable", False):
            return time.time()
        return src.reference_time + self.ring.end / self.fs

    def _sat_status(self) -> None:
        """Health of every satellite from its ephemeris (else from the almanac),
        changes reported; every satstatus_every_s the info file is written and,
        opt-in, compared with the operators' status."""
        now = self._unix_now()
        for lc in self.channels.values():
            if lc.eph is not None and satstatus.sat_name(lc.prn):
                msg = self.satstatus.update(now, lc.prn, lc.system, lc.eph, "ephemeris")
                if msg:
                    self.report(msg)
        if self.ring.end < self._sat_next:
            return
        self._sat_next = self.ring.end + self.par.satstatus_every_s * self.fs
        for sid, a in self.almanac.items.items():
            if a.get("system") in ("gps", "galileo", "beidou") and satstatus.sat_name(sid):
                self.satstatus.update(now, sid, a["system"], a, "almanac")
        if self.par.satstatus_online:
            if self._sat_thread is None:
                if not self._realtime() and self.par.satstatus_fetch is None:
                    self.par.satstatus_online = False
                    self.report("operator status: only live with the HackRF – the pages "
                                "show the status of now, not of the recording")
                else:
                    self._sat_thread = threading.Thread(target=self._sat_loop, daemon=True,
                                                        name="satstatus")
                    self._sat_thread.start()
                    self.report("operator status: NAVCEN (GPS) and GSC (Galileo) pages, "
                                "at most once an hour")
            with self._adsb_lock:
                new, self._sat_new = self._sat_new, []
            for op, notes in new:
                first = not self._sat_operator
                self._sat_operator, self._sat_notes = op, notes
                for n in notes:
                    self.report(f"operator status: {n}")
                if first and op:
                    bad = sorted(k for k, r in op.items() if r["status"] != satstatus.USABLE)
                    self.report(f"operator status: {len(op)} satellites, not usable/planned: "
                                f"{', '.join(bad) or 'none'}")
        if self._sat_operator:
            used = set()
            if self.solutions:
                used = {satstatus.sat_name(i) for i in self.solutions[-1].sats}
            findings = satstatus.compare(self.satstatus.sats, self._sat_operator, used)
            for f in findings:
                if f["text"] not in {x["text"] for x in self._sat_findings}:
                    self.report(f"operator status: {f['text']}")
            self._sat_findings = findings
            if self.guard is not None:
                self.guard.operator(self.ring.end / self.fs, findings)
        self._sat_info = satstatus.info(self.satstatus.sats, self._sat_operator,
                                        self._sat_findings, self._sat_notes, now,
                                        self.bds_hea)
        if self.satstatus_path:
            try:
                satstatus.write_info(self.satstatus_path, self._sat_info)
            except OSError as e:
                self.report(f"satellite status: cannot write {self.satstatus_path} ({e})")
                self.satstatus_path = ""

    def _sat_loop(self) -> None:
        systems = [s for s in ("gps", "galileo", "beidou") if s in self.par.systems
                   or (s == "beidou" and "b1i" in self.par.systems)]
        wait = 0.0
        while not self._adsb_stop.wait(wait):
            wait = satstatus.MIN_INTERVAL_S
            try:
                fetch = None
                if self.par.satstatus_fetch is not None:
                    fetch = self.par.satstatus_fetch
                item = satstatus.operator_status(systems, cache=self.par.satstatus_cache,
                                                 fetch=fetch,
                                                 max_age_s=satstatus.MIN_INTERVAL_S)
            except Exception as e:                             # noqa: BLE001 – keep running
                item = ({}, [f"query failed ({type(e).__name__}: {e})"])
            with self._adsb_lock:
                self._sat_new.append(item)

    def _leap_seconds(self) -> int:
        """GPS − UTC: GPS page 18, else Galileo, else BeiDou (BDT − UTC + 14 s)."""
        if self.iono:
            return int(self.iono["dt_ls"])
        if self.leap_other is not None:
            return self.leap_other
        return po.DEFAULT_LEAP_SECONDS

    # ---- run ---------------------------------------------------------------
    def run(self, stop: Optional[threading.Event] = None,
            callback: Optional[Callable[[dict], None]] = None,
            interval: float = 1.0, duration: Optional[float] = None) -> dict:
        """Runs until stopped, end of source or `duration` seconds of signal. Returns the last state."""
        realtime, helpers = self._realtime(), set()
        activity = priority.Activity()
        if realtime:
            activity.begin()
            priority.prefer()
            # looking again after a data gap happens in this thread: FFT threads would have
            # normal priority, and the tracking would wait for them
            fft_workers, acquisition.FFT_WORKERS = acquisition.FFT_WORKERS, 1
        stop = self._stop = stop or threading.Event()
        for rx in (self, self.partner):
            # its process takes a while to start, under full load many seconds
            # (a second HackRF in a process of its own does the same there)
            if isinstance(rx, LiveReceiver) and realtime and rx.par.process_for_search:
                rx._executor().submit(_search_ready)
        if self.partner is not None:
            self.partner._stop = stop
            self.partner.source.start()
        self.source.start()
        next_cb = time.time() + interval
        next_help = 0.0
        try:
            while not stop.is_set():
                n = self.step()
                if realtime and time.time() >= next_help:
                    priority.prefer_threads(helpers)
                    next_help = time.time() + 1.0
                if duration is not None and self.ring.end >= duration * self.fs:
                    break
                if callback and time.time() >= next_cb:
                    callback(self.state())
                    next_cb = time.time() + interval
                if n == 0:
                    if self.source.finished:
                        break
                    time.sleep(0.005)
        finally:
            self._adsb_stop.set()
            if realtime:
                acquisition.FFT_WORKERS = fft_workers
                priority.release(threading.main_thread().ident)
                activity.end()
            self.source.stop()
            self.source.wait(5.0)
            if self.partner is not None:
                p = self.partner
                p.source.stop()
                p.source.wait(5.0)
                if p._ex is not None:
                    _end_executor(p._ex)
            if self._ex is not None:
                _end_executor(self._ex)
            if self.osnma is not None:
                self.osnma.save_chains()        # root key for the next run
        if self.detail is not None:             # the last state fills every tab
            self.detail = (livedetail.VIEWS, self.detail[1])
        z = self.state()
        z["finished"] = True
        if callback:
            callback(z)
        return z
