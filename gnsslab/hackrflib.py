"""Reads the HackRF through libhackrf, without hackrf_transfer – receive only.

hackrf_transfer is a program of its own at normal priority: with every core taken by other
programs it gets none in time, and samples are lost before GNSS-Lab sees them (bench
24 Dec 2026, 26 threads: 1.1–1.6 s). Here the library's USB thread runs in the reader
process (hackrfreader) and gets the same precedence as the tracking (priority).

GNSS-Lab never transmits: only the functions in RECEIVE_FUNCTIONS are ever looked up in
the library, and a name that could transmit is refused.

The library is the one that belongs to the hackrf_transfer found (same installation).
Without it, or with GNSSLAB_HACKRF_TRANSFER=1 in the environment, hackrf_transfer reads as
before. The module imports nothing heavy.
"""

from __future__ import annotations

import ctypes
import glob
import math
import os
import re
import sys
import threading
import time
from types import SimpleNamespace
from typing import Callable, Optional

from . import hackrf, priority

SUCCESS, TRUE = 0, 1
NO_DATA_S = 2.0               # so long without a single sample: the HackRF is gone
FORCE_PROGRAM = "GNSSLAB_HACKRF_TRANSFER"


class _Transfer(ctypes.Structure):
    _fields_ = [("device", ctypes.c_void_p), ("buffer", ctypes.c_void_p),
                ("buffer_length", ctypes.c_int), ("valid_length", ctypes.c_int),
                ("rx_ctx", ctypes.c_void_p), ("tx_ctx", ctypes.c_void_p)]


class _M0State(ctypes.Structure):
    _fields_ = [("requested_mode", ctypes.c_uint16), ("request_flag", ctypes.c_uint16)] + [
        (n, ctypes.c_uint32) for n in (
            "active_mode", "m0_count", "m4_count", "num_shortfalls", "longest_shortfall",
            "shortfall_limit", "threshold", "next_mode", "error")]


_CALLBACK = ctypes.CFUNCTYPE(ctypes.c_int, ctypes.POINTER(_Transfer))
_DEV = ctypes.c_void_p

# name: (result, arguments). Nothing else of the library is used.
RECEIVE_FUNCTIONS = {
    "hackrf_init": (ctypes.c_int, []),
    "hackrf_exit": (ctypes.c_int, []),
    "hackrf_error_name": (ctypes.c_char_p, [ctypes.c_int]),
    "hackrf_library_release": (ctypes.c_char_p, []),
    "hackrf_open_by_serial": (ctypes.c_int, [ctypes.c_char_p, ctypes.POINTER(_DEV)]),
    "hackrf_close": (ctypes.c_int, [_DEV]),
    "hackrf_set_sample_rate": (ctypes.c_int, [_DEV, ctypes.c_double]),
    "hackrf_set_baseband_filter_bandwidth": (ctypes.c_int, [_DEV, ctypes.c_uint32]),
    "hackrf_set_freq": (ctypes.c_int, [_DEV, ctypes.c_uint64]),
    "hackrf_set_amp_enable": (ctypes.c_int, [_DEV, ctypes.c_uint8]),
    "hackrf_set_antenna_enable": (ctypes.c_int, [_DEV, ctypes.c_uint8]),
    "hackrf_set_lna_gain": (ctypes.c_int, [_DEV, ctypes.c_uint32]),
    "hackrf_set_vga_gain": (ctypes.c_int, [_DEV, ctypes.c_uint32]),
    "hackrf_start_rx": (ctypes.c_int, [_DEV, _CALLBACK, ctypes.c_void_p]),
    "hackrf_stop_rx": (ctypes.c_int, [_DEV]),
    "hackrf_is_streaming": (ctypes.c_int, [_DEV]),
    "hackrf_get_m0_state": (ctypes.c_int, [_DEV, ctypes.POINTER(_M0State)]),
}
_TRANSMITS = re.compile(r"tx|sweep|operacake|write|erase", re.IGNORECASE)


def check_receive_only(names) -> None:
    """Raises TransmitForbidden for a library function that is not for receiving."""
    bad = sorted(n for n in names if _TRANSMITS.search(n) or n not in RECEIVE_FUNCTIONS)
    if bad:
        raise hackrf.TransmitForbidden(f"library function(s) {', '.join(bad)} are forbidden "
                                       "in GNSS-Lab.")


def find(program: Optional[str]) -> Optional[str]:
    """The libhackrf installed together with this hackrf_transfer, None without one.

    Only next to the program: a stand-in for hackrf_transfer never leads to the real
    library, and program and library are of the same version."""
    if not program or os.environ.get(FORCE_PROGRAM, "") not in ("", "0"):
        return None
    home = os.path.dirname(os.path.realpath(program))
    if sys.platform.startswith("win"):
        patterns = [os.path.join(home, n) for n in ("hackrf.dll", "libhackrf.dll")]
    else:
        lib = os.path.join(os.path.dirname(home), "lib")
        name = "libhackrf.0.dylib" if sys.platform == "darwin" else "libhackrf.so.0"
        patterns = [os.path.join(lib, name), os.path.join(lib, "*-linux-gnu*", name),
                    os.path.join(lib + "64", name)]
    for p in patterns:
        for path in sorted(glob.glob(p)):
            if usable(path):
                return path
    return None


def usable(path: str) -> bool:
    """True if the library can be loaded and has all functions needed."""
    try:
        _load(path)
        return True
    except (OSError, AttributeError):
        return False


def _load(path: str) -> SimpleNamespace:
    check_receive_only(RECEIVE_FUNCTIONS)
    lib = ctypes.CDLL(path)
    out = {}
    for name, (result, args) in RECEIVE_FUNCTIONS.items():
        f = getattr(lib, name)
        f.restype, f.argtypes = result, args
        out[name[len("hackrf_"):]] = f
    return SimpleNamespace(**out)


class Receiver:
    """One HackRF, receiving. emit(first byte, raw bytes, time of arrival) gets blocks of
    n_bytes on the USB thread of the library; it must return at once."""

    def __init__(self, path: str, par: hackrf.RecordParams, n_bytes: int,
                 emit: Callable[[int, bytes, float], None]):
        hackrf.command("-", par)                      # the same checks of the settings
        self.par, self.n_bytes, self.emit = par, n_bytes, emit
        self.lib = _load(path)
        self.info: dict = {}
        self.message = ""
        self._dev = _DEV()
        self._init = self._streaming = False
        self._callback = _CALLBACK(self._received)    # kept: the library holds only a pointer
        self._rest = bytearray()
        self._start = 0                               # first byte of the next block
        self._preferred = False
        self._lock = threading.Lock()
        self._bytes = self._seen = 0                  # received / at the last status
        self._power, self._values = 0, 0
        self._last_data = self._last_status = time.monotonic()
        self._m0 = True

    def _check(self, result: int, what: str) -> None:
        if result not in (SUCCESS, TRUE):
            name = self.lib.error_name(result)
            raise RuntimeError(f"HackRF: {what} failed: "
                               f"{name.decode(errors='replace') if name else '?'} ({result})")

    def start(self) -> None:
        lib, par = self.lib, self.par
        self._check(lib.init(), "start of libhackrf")
        self._init = True
        serial = par.serial.encode() if par.serial else None
        self._check(lib.open_by_serial(serial, ctypes.byref(self._dev)), "opening")
        d = self._dev
        # sets the baseband filter too (0.75 × fs), so the filter comes after it
        self._check(lib.set_sample_rate(d, float(round(par.fs))), "sample rate")
        if par.bandwidth is not None:
            self._check(lib.set_baseband_filter_bandwidth(d, int(round(par.bandwidth))),
                        "baseband filter")
        self._check(lib.set_freq(d, int(round(par.fc))), "frequency")
        self._check(lib.set_amp_enable(d, int(par.amp)), "preamplifier")
        self._check(lib.set_antenna_enable(d, int(par.antenna_power)), "antenna power")
        self._check(lib.set_lna_gain(d, par.lna), "LNA gain")
        self._check(lib.set_vga_gain(d, par.vga), "VGA gain")
        self._last_data = self._last_status = time.monotonic()
        self._check(lib.start_rx(d, self._callback, None), "start of the reception")
        self._streaming = True
        priority.prefer_all()                         # libusb's own thread too
        # the firmware switches the bias tee off when it goes idle: once more while it runs
        self._check(lib.set_antenna_enable(d, int(par.antenna_power)), "antenna power")
        release = lib.library_release()
        self.message = (f"HackRF read directly through libhackrf "
                        f"{release.decode(errors='replace') if release else '?'}")

    def _received(self, transfer) -> int:
        """On the USB thread of the library: copy, hand over, return."""
        now = time.time()
        if not self._preferred:
            self._preferred = True
            priority.prefer()
        t = transfer.contents
        n = t.valid_length
        if n <= 0:
            return 0
        raw = ctypes.string_at(t.buffer, n)
        # about 1000 values from the whole transfer (odd step: I and Q) are enough for the level
        part = memoryview(raw).cast("b")[::255].tolist()
        with self._lock:
            self._bytes += n
            self._power += sum(v * v for v in part)
            self._values += len(part)
            self._last_data = time.monotonic()
        self._rest += raw
        while len(self._rest) >= self.n_bytes:
            block = bytes(self._rest[:self.n_bytes])
            del self._rest[:self.n_bytes]
            # arrival of the last byte of this block
            self.emit(self._start, block, now - len(self._rest) / 2 / self.par.fs)
            self._start += len(block)
        return 0

    def poll(self) -> Optional[str]:
        """To be called regularly: refreshes info; an error text once the stream ended."""
        now = time.monotonic()
        with self._lock:
            quiet = now - self._last_data
        state = self.lib.is_streaming(self._dev)
        if state != TRUE:
            name = self.lib.error_name(state)
            return ("HackRF: the reception ended ("
                    f"{name.decode(errors='replace') if name else state}) – unplugged?")
        if quiet > NO_DATA_S:
            return f"HackRF: no samples for {quiet:.0f} s – unplugged or reset?"
        if now - self._last_status >= 1.0:
            self._status(now)
        return None

    @property
    def last_status(self) -> float:
        """When info was refreshed last."""
        return self._last_status

    def _status(self, now: float) -> None:
        """The values hackrf_transfer prints every second (hackrf.parse_status_line)."""
        with self._lock:
            power, values, total = self._power, self._values, self._bytes
            self._power = self._values = 0
        self.info["mb"] = (total - self._seen) / 1e6
        self._seen, self._last_status = total, now
        if values:
            ratio = 2 * power / values / 127.0 ** 2       # I² + Q², as hackrf_transfer
            self.info["dbfs"] = round(10 * math.log10(ratio), 1) if ratio > 0 else -99.0
        if self._m0:
            m0 = _M0State()
            if self.lib.get_m0_state(self._dev, ctypes.byref(m0)) == SUCCESS:
                self.info["overflows"] = int(m0.num_shortfalls)
                self.info["longest_bytes"] = int(m0.longest_shortfall)
            else:                                     # older firmware: not available
                self._m0 = False

    def stop(self) -> None:
        """Ends the reception and gives the device back; may be called twice."""
        if self._streaming:
            self._streaming = False
            self.lib.stop_rx(self._dev)
        if self._dev:
            self.lib.close(self._dev)
            self._dev = _DEV()
        if self._init:
            self._init = False
            self.lib.exit()
