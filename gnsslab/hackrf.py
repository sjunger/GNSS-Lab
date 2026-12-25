"""Recording with the HackRF One via hackrf_transfer – receive only.

GNSS-Lab never transmits. This module only builds commands with "-r"
(receive into a file) and rejects every command that contains a transmit
option (-t, -c, -x, -R). The check runs immediately before every start.
"""

from __future__ import annotations

import os
import queue
import re
import shutil
import subprocess
import threading
import time
from collections import deque
from dataclasses import dataclass
from typing import Callable, List, Optional

from .constants import F_L1

PROGRAM = "hackrf_transfer"

# options of hackrf_transfer that transmit or drive a transmitter
TRANSMIT_OPTIONS = {"-t", "-c", "-x", "-R"}

LNA_STEPS = tuple(range(0, 41, 8))           # 0 … 40 dB in 8 dB steps
VGA_STEPS = tuple(range(0, 63, 2))           # 0 … 62 dB in 2 dB steps
# baseband filter bandwidths of the MAX2837 [Hz]
BW_STEPS = (1.75e6, 2.5e6, 3.5e6, 5e6, 5.5e6, 6e6, 7e6, 8e6, 9e6, 10e6, 12e6, 14e6, 15e6,
            20e6, 24e6, 28e6)

INSTALL_HINT = (
    "hackrf_transfer not found. Installation: macOS 'brew install hackrf', "
    "Debian/Ubuntu 'sudo apt install hackrf', Windows: PothosSDR or hackrf-tools.")


@dataclass
class RecordParams:
    """Settings of a recording (defaults as in the previous recordings)."""
    duration: Optional[float] = 60.0  # [s]; None = until stopped (live operation)
    fs: float = 4e6                   # sample rate [Hz]
    fc: float = F_L1                  # centre frequency [Hz]
    lna: int = 32                     # -l: LNA gain (IF) [dB]
    vga: int = 30                     # -g: VGA gain (baseband) [dB]
    amp: bool = False                 # -a: RF preamplifier (+14 dB)
    antenna_power: bool = True        # -p: bias tee 3.3 V for an active antenna
    bandwidth: Optional[float] = None  # -b: baseband filter [Hz]; None = hackrf_transfer's
                                       # default (0.75 × fs)
    serial: Optional[str] = None      # -d: which HackRF (stage 16; None = the first found)

    @property
    def samples(self) -> int:
        return 0 if self.duration is None else int(round(self.duration * self.fs))

    @property
    def bytes(self) -> int:
        return 2 * self.samples          # int8 I + int8 Q


class TransmitForbidden(ValueError):
    """A command would have made the HackRF transmit."""


def check_receive_only(cmd: List[str]) -> None:
    """Raises TransmitForbidden if the command is not unambiguously a receive command."""
    name = re.split(r"[\\/]", cmd[0])[-1].lower() if cmd else ""
    if name not in (PROGRAM, PROGRAM + ".exe"):
        raise TransmitForbidden(f"unexpected program: {cmd[:1]}")
    forbidden = TRANSMIT_OPTIONS.intersection(cmd[1:])
    if forbidden:
        raise TransmitForbidden(f"transmit option(s) {', '.join(sorted(forbidden))} "
                                f"are forbidden in GNSS-Lab.")
    if cmd.count("-r") != 1:
        raise TransmitForbidden("the command must contain exactly one receive option -r.")


def command(path: str, par: RecordParams, program: Optional[str] = None) -> List[str]:
    """Command line for hackrf_transfer (receive only).

    path "-" writes the samples to standard output (live operation),
    par.duration None records without a length limit.
    """
    if par.lna not in LNA_STEPS:
        raise ValueError(f"LNA gain {par.lna} dB invalid (0–40 in 8 dB steps)")
    if par.vga not in VGA_STEPS:
        raise ValueError(f"VGA gain {par.vga} dB invalid (0–62 in 2 dB steps)")
    if not 2e6 <= par.fs <= 20e6:
        raise ValueError("sample rate must be between 2 and 20 MS/s")
    if par.duration is not None and par.duration <= 0:
        raise ValueError("duration must be positive")
    if par.bandwidth is not None and par.bandwidth not in BW_STEPS:
        raise ValueError(f"baseband filter {par.bandwidth / 1e6:g} MHz invalid ("
                         + ", ".join(f"{b / 1e6:g}" for b in BW_STEPS) + " MHz)")
    b = [program or PROGRAM, "-r", path,
         "-f", str(int(round(par.fc))), "-s", str(int(round(par.fs))),
         "-a", "1" if par.amp else "0",
         "-l", str(par.lna), "-g", str(par.vga),
         "-p", "1" if par.antenna_power else "0"]
    if par.bandwidth is not None:
        b += ["-b", str(int(round(par.bandwidth)))]
    if par.serial:
        if not re.fullmatch(r"[0-9a-fA-F]{1,32}", par.serial):
            raise ValueError(f"HackRF serial number {par.serial!r} invalid (hex digits)")
        b += ["-d", par.serial]
    if par.duration is not None:
        b += ["-n", str(par.samples)]
    check_receive_only(b)
    return b


# Common installation locations. On macOS a program started from a desktop
# icon only inherits the minimal PATH (/usr/bin:/bin:…) without Homebrew.
SEARCH_PATHS = [
    "/opt/homebrew/bin", "/usr/local/bin", "/opt/local/bin", "/usr/bin",
    os.path.expanduser("~/.local/bin"),
    r"C:\Program Files\PothosSDR\bin", r"C:\Program Files\HackRF\bin",
]


def find_program(extra_paths: Optional[List[str]] = None) -> Optional[str]:
    """Path to hackrf_transfer: first via PATH, then in the usual locations."""
    found = shutil.which(PROGRAM)
    if found:
        return found
    paths = list(extra_paths or []) + SEARCH_PATHS
    return shutil.which(PROGRAM, path=os.pathsep.join(o for o in paths if os.path.isdir(o)))


_POWER = re.compile(r"average power\s+(-?[\d.]+)\s*dBfs", re.IGNORECASE)
_RATE = re.compile(r"([\d.]+)\s*M(?:i)?B\s*/\s*[\d.]+\s*sec", re.IGNORECASE)
_OVERFLOW = re.compile(r"(\d+)\s+(?:overflows?|overruns?)", re.IGNORECASE)
_ZEROS = re.compile(r"not taken in time: (\d+) bytes")
_LONGEST = re.compile(r"longest\s+(\d+)\s+bytes", re.IGNORECASE)


def parse_status_line(line: str) -> dict:
    """Reads power [dBFS], data volume of the last second [MB] and overflows from a status line.

    hackrf_transfer counts dropped USB transfers as "overruns" (older versions:
    "overflows"), cumulative since the start, with the longest one in bytes.
    Each one is a gap in the recording."""
    out = {}
    m = _POWER.search(line)
    if m:
        out["dbfs"] = float(m.group(1))
    m = _RATE.search(line)
    if m:
        out["mb"] = float(m.group(1))
    m = _OVERFLOW.search(line)
    if m:
        out["overflows"] = int(m.group(1))
    m = _ZEROS.search(line)
    if m:
        out["zero_bytes"] = int(m.group(1))            # our own program (hackrfreader)
    m = _LONGEST.search(line)
    if m:
        out["longest_bytes"] = int(m.group(1))
    return out


BUFFER_MB = 1024       # RAM buffer between hackrf_transfer and the disk (25 s at 20 MS/s)
CHUNK = 1 << 20


class Recorder:
    """A program that reads the HackRF writes into a pipe; a reader thread keeps it empty
    and a writer thread puts the samples on disk, with up to buffer_mb in between.

    The program is our own one with libhackrf (hackrfreader.stream_command), which takes
    precedence over other programs; without the library it is hackrf_transfer (cmd).

    Written straight to the disk, a stall of the disk of a few milliseconds held
    up hackrf_transfer's USB callback and the HackRF dropped samples without any
    overrun report (18 December 2026, 20 MS/s on an SSD 90 % full: 7 gaps of
    0.6–11.6 ms in 300 s; on a RAM disk none). The buffer takes up such stalls.

    Its status lines (standard error) go to output(line) from a
    thread of their own; written, buffered and peak_mb tell how it is going."""

    def __init__(self, path: str, par: RecordParams, program: Optional[str] = None,
                 output: Callable[[str], None] = print, buffer_mb: float = BUFFER_MB):
        prog = program or find_program()
        if prog is None:
            raise FileNotFoundError(INSTALL_HINT)
        self.path, self.par = path, par
        self.cmd = command("-", par, prog)               # checks: receive only
        from . import hackrflib, priority
        self.library = hackrflib.find(prog)
        self._activity = priority.Activity()              # no App Nap while recording
        self.output = output
        self.limit = int(buffer_mb * 1e6)
        self._q: deque = deque()
        self._cv = threading.Condition()
        self.buffered = 0                                 # bytes in RAM now
        self.peak = 0                                     # most bytes in RAM at once
        self.written = 0                                  # bytes on disk
        self.full = 0                                     # times the buffer was full
        self.error: Optional[BaseException] = None
        self._eof = False
        self.proc: Optional[subprocess.Popen] = None

    @property
    def peak_mb(self) -> float:
        return self.peak / 1e6

    @property
    def source(self) -> str:
        """What reads the HackRF, for messages."""
        if self.library is None:
            return " ".join(self.cmd)
        p = self.par
        return (f"libhackrf, {p.fs / 1e6:g} MS/s at {p.fc / 1e6:.3f} MHz, LNA {p.lna} dB, "
                f"VGA {p.vga} dB, preamplifier {'on' if p.amp else 'off'}, antenna power "
                f"{'on' if p.antenna_power else 'off'}")

    def start(self) -> "Recorder":
        run = self.cmd
        if self.library is not None:
            from .hackrfreader import stream_command
            run = stream_command(self.library, self.par)
        self._activity.begin()
        self.proc = subprocess.Popen(run, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                     bufsize=0)
        self._threads = [threading.Thread(target=f, daemon=True)
                         for f in (self._read, self._write, self._status)]
        for t in self._threads:
            t.start()
        return self

    def _read(self):
        from . import priority
        priority.prefer()
        fd = self.proc.stdout.fileno()
        try:
            while True:
                b = os.read(fd, CHUNK)
                if not b:
                    break
                with self._cv:
                    if self.buffered + len(b) > self.limit:
                        self.full += 1
                        while self.buffered + len(b) > self.limit and self.error is None:
                            self._cv.wait(0.1)
                    self._q.append(b)
                    self.buffered += len(b)
                    self.peak = max(self.peak, self.buffered)
                    self._cv.notify_all()
        finally:
            with self._cv:
                self._eof = True
                self._cv.notify_all()

    def _write(self):
        from . import priority
        priority.prefer()                                 # shares Python's lock with _read
        try:
            with open(self.path, "wb") as f:
                while True:
                    with self._cv:
                        while not self._q and not self._eof:
                            self._cv.wait(0.5)
                        if not self._q:
                            break
                        parts = []
                        while self._q and sum(len(x) for x in parts) < 8 * CHUNK:
                            parts.append(self._q.popleft())
                    data = b"".join(parts)
                    f.write(data)
                    with self._cv:
                        self.buffered -= len(data)
                        self.written += len(data)
                        self._cv.notify_all()
        except BaseException as e:                       # disk full etc.
            self.error = e
            if self.proc and self.proc.poll() is None:
                self.proc.terminate()
            with self._cv:
                self._cv.notify_all()

    def _status(self):
        from .hackrfreader import WAITING
        for raw in iter(self.proc.stderr.readline, b""):
            for line in raw.decode(errors="replace").replace("\r", "\n").split("\n"):
                if line.strip() and not line.startswith(WAITING):
                    self.output(line.rstrip())

    def running(self) -> bool:
        return any(t.is_alive() for t in self._threads)

    def stop(self) -> None:
        if self.proc and self.proc.poll() is None:
            self.proc.terminate()

    def wait(self) -> int:
        rc = self.proc.wait()
        for t in self._threads:
            t.join()
        self._activity.end()
        if self.error is not None:
            raise OSError(f"writing {self.path} failed: {self.error}")
        return rc


def record(path: str, par: RecordParams, output=print,
           buffer_mb: float = BUFFER_MB) -> "Recorder":
    """Records with the HackRF (receive only) through the RAM buffer and passes on the
    status lines. Returns the finished Recorder (exit code in .returncode)."""
    rec = Recorder(path, par, output=output, buffer_mb=buffer_mb)
    output("Starting: " + rec.source + f"  (RAM buffer {buffer_mb:g} MB → {path})")
    rec.start()
    try:
        while rec.proc.poll() is None:
            time.sleep(0.2)
    except KeyboardInterrupt:
        rec.stop()
        output("Recording cancelled.")
    rec.returncode = rec.wait()
    return rec



def serials(program: Optional[str] = None) -> List[str]:
    """Serial numbers of the connected HackRFs (hackrf_info; read only)."""
    import subprocess
    info = os.path.join(os.path.dirname(program or find_program() or PROGRAM), "hackrf_info")
    try:
        out = subprocess.run([info if os.path.exists(info) else "hackrf_info"],
                             capture_output=True, text=True, timeout=20).stdout
    except (OSError, subprocess.SubprocessError):
        return []
    return re.findall(r"Serial number:\s*([0-9a-fA-F]+)", out)


def resolve_serial(text: str, found: Optional[List[str]] = None) -> str:
    """Full serial number from its end (e.g. the last 8 digits, as hackrf_info
    and GNSS-Lab show them); ValueError if none or several match."""
    found = serials() if found is None else found
    hits = [s for s in found if s.lower().endswith(text.lower())]
    if len(hits) != 1:
        raise ValueError(f"HackRF '{text}': " + ("not connected" if not hits else
                                                 "several match – give more digits")
                         + (f" (connected: {', '.join('…' + s[-8:] for s in found)})"
                            if found else " (no HackRF found)"))
    return hits[0]
