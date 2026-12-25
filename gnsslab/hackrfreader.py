"""Reads the HackRF in a process of its own: directly through libhackrf or hackrf_transfer.

hackrf_transfer has room for about 50 ms of samples (at 10 MS/s); if nobody empties its pipe
in time, samples are lost without a report. In the receiver's own process the
reading thread shares Python's interpreter lock with tracking, navigation and
position. Here one thread does nothing but read; what it read waits in memory
until the receiver takes it. The module imports nothing heavy.

With libhackrf (hackrflib) there is no hackrf_transfer and no pipe: the USB thread of the
library runs in this process, with precedence over other programs.

Messages to the parent: ("data", first byte, raw bytes, time of arrival),
("info", dict, messages) and at the end ("end", error text or None).

Recordings and the wideband mode read a pipe instead: stream_command() starts this module
as a program that behaves like "hackrf_transfer -r -" (samples on standard output, the
same status lines on standard error) but reads through libhackrf and keeps up to
STREAM_BUFFER_S of samples while nobody takes them.
"""

from __future__ import annotations

import json
import multiprocessing as mp
import os
import queue
import signal
import subprocess
import sys
import threading
import time
from collections import deque


def _wait(proc) -> int:
    """Ends hackrf_transfer (SIGTERM, after 3 s SIGKILL); its exit code."""
    if proc.poll() is None:
        proc.terminate()
        try:
            proc.wait(3)
        except subprocess.TimeoutExpired:
            proc.kill()
    return proc.wait()


class _Program:
    """hackrf_transfer with its pipe and its messages."""

    def __init__(self, command: list, n_bytes: int, emit, info: dict, messages: deque):
        from . import hackrf
        hackrf.check_receive_only(command)
        self.command, self.n_bytes, self.emit = command, n_bytes, emit
        self.info, self.messages, self.proc = info, messages, None

    def start(self) -> None:
        self.proc = subprocess.Popen(self.command, stdout=subprocess.PIPE,
                                     stderr=subprocess.PIPE, stdin=subprocess.DEVNULL)
        self.err = threading.Thread(target=self._status, daemon=True)
        self.err.start()
        threading.Thread(target=self._read, daemon=True).start()

    def _status(self) -> None:
        from . import hackrf
        for raw in self.proc.stderr:
            line = raw.decode(errors="replace").strip()
            if line:
                self.messages.append(line)
                self.info.update(hackrf.parse_status_line(line))

    def _read(self) -> None:
        from . import priority
        priority.prefer()
        start = 0
        while True:
            raw = self.proc.stdout.read(self.n_bytes)
            self.emit(start, raw, time.time())
            if not raw:
                return
            start += len(raw)

    def poll(self):
        return None                                   # its end shows as an empty block

    def finish(self, stopped: bool):
        """Ends the program; an error text if it ended by itself with an error."""
        code = _wait(self.proc) if stopped else self.proc.wait(5)
        self.err.join(1.0)
        if code != 0 and not stopped:
            return f"hackrf_transfer exited (code {code}): " + " | ".join(list(self.messages)[-3:])
        return None

    def close(self) -> None:
        if self.proc is not None:
            _wait(self.proc)


class _Library:
    """libhackrf in this process (hackrflib)."""

    def __init__(self, path: str, par, n_bytes: int, emit, info: dict, messages: deque):
        from . import hackrflib
        self.rx = hackrflib.Receiver(path, par, n_bytes, emit)
        self.rx.info, self.messages = info, messages

    def start(self) -> None:
        self.rx.start()
        self.messages.append(self.rx.message)

    def poll(self):
        return self.rx.poll()

    def finish(self, stopped: bool):
        return None

    def close(self) -> None:
        self.rx.stop()


def read_worker(command: list, n_bytes: int, capture, out, stop, sent,
                max_wait: int, library=None, par=None) -> None:
    """Runs in its own process. sent: bytes up to the last block handed over;
    max_wait: blocks kept in memory while the receiver does not take any;
    library: path of libhackrf to read with (settings: par) instead of `command`."""
    from . import priority
    priority.prefer()
    try:
        signal.signal(signal.SIGINT, signal.SIG_IGN)      # Ctrl+C: the parent ends us
    except (ValueError, OSError):                         # pragma: no cover
        pass
    killed = threading.Event()

    def terminated(*_) -> None:                           # terminate(): give the HackRF back
        killed.set()
        out.cancel_join_thread()
        sys.exit(1)
    try:
        signal.signal(signal.SIGTERM, terminated)
    except (ValueError, OSError):                         # pragma: no cover
        pass
    error, device, fh = None, None, None
    parent = mp.parent_process()

    def orphan() -> bool:
        return parent is not None and not parent.is_alive()
    info: dict = {}
    messages: deque = deque(maxlen=20)
    try:
        blocks: "queue.Queue" = queue.Queue()

        def emit(start: int, raw: bytes, arrived: float) -> None:
            if not raw or blocks.qsize() < max_wait:      # else lost; start shows it
                blocks.put((start, raw, arrived))
        device = _Library(library, par, n_bytes, emit, info, messages) if library else \
            _Program(command, n_bytes, emit, info, messages)
        device.start()
        fh = open(capture, "wb") if capture else None
        next_info, helpers = 0.0, set()

        def ended() -> bool:
            return stop.is_set() or orphan()              # parent gone: stop too

        while not ended():
            try:
                start, raw, t = blocks.get(timeout=0.2)
            except queue.Empty:
                raw = None
            error = device.poll()
            if error or raw == b"":
                break
            if raw is None:
                continue
            if fh:
                fh.write(raw)
            while not ended():
                try:
                    out.put(("data", start, raw, t), timeout=0.2)
                    sent.value = start + len(raw)
                    break
                except queue.Full:
                    continue                              # blocks collects meanwhile
            if t >= next_info:
                next_info = t + 0.5
                priority.prefer_threads(helpers)
                out.put(("info", dict(info), list(messages)[-5:]))
        stopped = ended()
        error = error or device.finish(stopped)
    except Exception as e:                     # noqa: BLE001 – reported to the parent
        error = f"{type(e).__name__}: {e}"
    finally:
        if device is not None:
            device.close()
        if fh:
            fh.close()
        if not orphan() and not killed.is_set():
            out.put(("info", dict(info), list(messages)[-5:]))
            out.put(("end", error))
        else:                                  # nobody reads the queue any more
            out.cancel_join_thread()


# ---------------------------------------------------------------------------
# The same as a program with a pipe (recordings, wideband mode)
# ---------------------------------------------------------------------------
STREAM_BLOCK = 262144                                 # bytes, one USB transfer
WAITING = "bytes waiting:"                            # line for the program that reads the pipe
STREAM_BUFFER_S = 10.0                                # 400 MB at 20 MS/s


def stream_command(library: str, par) -> list:
    """Command line of the program that reads with libhackrf into its standard output."""
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    # the package from here, nothing from the current directory
    boot = (f"import sys; sys.path = [{root!r}] + [p for p in sys.path if p]; "
            "from gnsslab.hackrfreader import stream_main; sys.exit(stream_main(sys.argv[1:]))")
    return [sys.executable, "-c", boot, library, json.dumps(par.__dict__)]


def status_line(info: dict) -> str:
    """The values of the last second as hackrf_transfer prints them."""
    line = f"{info.get('mb', 0.0):.1f} MB / 1.000 sec"
    if "dbfs" in info:
        line += f", average power {info['dbfs']:.1f} dBfs"
    if "overflows" in info:
        line += f", {info['overflows']} overruns, longest {info.get('longest_bytes', 0)} bytes"
    return line


class _Pipe:
    """Blocks waiting for standard output. When there are too many, the new ones are
    replaced by zeros of the same length: the time axis stays right."""

    def __init__(self, fd: int, limit: int, total=None):
        self.fd, self.limit, self.total = fd, limit, total
        self.done = threading.Event()                 # all wanted samples received
        self.broken = threading.Event()               # nobody reads the pipe any more
        self.lost = 0                                 # bytes replaced by zeros
        self._q: "queue.SimpleQueue" = queue.SimpleQueue()
        self._waiting = self._zeros = 0               # bytes, zeros among them
        self._lock = threading.Lock()
        self.thread = threading.Thread(target=self._write, daemon=True)

    def emit(self, start: int, raw: bytes, arrived: float) -> None:
        """On the USB thread."""
        if self.done.is_set():
            return
        if self.total is not None and start + len(raw) >= self.total:
            raw = raw[:self.total - start]
            self.done.set()
        with self._lock:
            full = self._waiting - self._zeros + len(raw) > self.limit
            self._waiting += len(raw)
            if full:
                self._zeros += len(raw)
        if full:
            self.lost += len(raw)
        self._q.put(len(raw) if full else raw)

    def _write(self) -> None:
        from . import priority
        priority.prefer()
        try:
            while True:
                item = self._q.get()
                if item is None:
                    return
                view = memoryview(bytes(item) if isinstance(item, int) else item)
                while view:
                    view = view[os.write(self.fd, view):]
                n = item if isinstance(item, int) else len(item)
                with self._lock:
                    self._waiting -= n
                    if isinstance(item, int):
                        self._zeros -= n
        except OSError:
            self.broken.set()

    @property
    def waiting(self) -> int:
        """Bytes received and not yet taken."""
        with self._lock:
            return self._waiting

    def finish(self) -> None:
        """Hands over what still waits; to be called when the reception has ended."""
        self._q.put(None)
        self.thread.join()


def stream_main(args: list) -> int:
    """Receives until the duration is reached or SIGTERM comes; exit code."""
    from . import hackrf, hackrflib, priority
    par = hackrf.RecordParams(**json.loads(args[1]))
    stop = threading.Event()
    signal.signal(signal.SIGINT, signal.SIG_IGN)      # Ctrl+C: the parent ends us
    signal.signal(signal.SIGTERM, lambda *_: stop.set())
    priority.prefer()

    def say(text: str) -> None:
        try:
            print(text, file=sys.stderr, flush=True)
        except OSError:
            pass
    pipe = _Pipe(sys.stdout.fileno(), int(STREAM_BUFFER_S * 2 * par.fs),
                 None if par.duration is None else par.bytes)
    rx, error, seen, lost, told = None, None, None, 0, 0
    try:
        rx = hackrflib.Receiver(args[0], par, STREAM_BLOCK, pipe.emit)
        pipe.thread.start()
        rx.start()
        say(rx.message)
        while not (stop.is_set() or pipe.done.is_set() or pipe.broken.is_set()):
            error = rx.poll()
            if error:
                break
            if rx.info.get("mb") is not None and rx.last_status != seen:
                seen = rx.last_status
                say(status_line(rx.info))
            if pipe.lost > lost:
                say(f"samples not taken in time: {pipe.lost - lost} bytes "
                    f"({(pipe.lost - lost) / 2 / par.fs * 1e3:.0f} ms) replaced by zeros")
                lost = pipe.lost
            waiting = pipe.waiting
            if waiting > 0.1 * 2 * par.fs or told:    # tells the receiver how far it is behind
                told = waiting if waiting > 0.1 * 2 * par.fs else 0
                say(f"{WAITING} {told}")
            pipe.done.wait(0.1)
    except Exception as e:                            # noqa: BLE001 – reported to the parent
        error = str(e)
    finally:
        if rx is not None:
            rx.stop()                                 # first: the HackRF is free again
    if pipe.thread.ident is not None and not pipe.broken.is_set():
        pipe.finish()
    if error:
        say(error)
        return 1
    return 0
