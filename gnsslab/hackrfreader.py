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
"""

from __future__ import annotations

import multiprocessing as mp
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
