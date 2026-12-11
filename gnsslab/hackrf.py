"""Recording with the HackRF One via hackrf_transfer – receive only.

GNSS-Lab never transmits. This module only builds commands with "-r"
(receive into a file) and rejects every command that contains a transmit
option (-t, -c, -x, -R). The check runs immediately before every start.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from typing import List, Optional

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
    m = _LONGEST.search(line)
    if m:
        out["longest_bytes"] = int(m.group(1))
    return out


def record(path: str, par: RecordParams, output=print) -> int:
    """Starts hackrf_transfer (receive only) and passes on its status lines.

    Returns the exit code of hackrf_transfer.
    """
    prog = find_program()
    if prog is None:
        raise FileNotFoundError(INSTALL_HINT)
    b = command(path, par, prog)
    output("Starting: " + " ".join(b))
    with subprocess.Popen(b, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                          errors="replace") as proc:
        try:
            for line in proc.stdout:
                output(line.rstrip())
        except KeyboardInterrupt:
            proc.terminate()
            output("Recording cancelled.")
        return proc.wait()
