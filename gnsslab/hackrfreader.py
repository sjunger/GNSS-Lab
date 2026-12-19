"""Reads hackrf_transfer in a process of its own.

hackrf_transfer has room for about 50 ms of samples (at 10 MS/s); if nobody empties its pipe
in time, samples are lost without a report. In the receiver's own process the
reading thread shares Python's interpreter lock with tracking, navigation and
position. Here one thread does nothing but read; what it read waits in memory
until the receiver takes it. The module imports nothing heavy.

Messages to the parent: ("data", first byte, raw bytes, time of arrival),
("info", dict, messages) and at the end ("end", error text or None).
"""

from __future__ import annotations

import multiprocessing as mp
import queue
import signal
import subprocess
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


def read_worker(command: list, n_bytes: int, capture, out, stop, sent,
                max_wait: int) -> None:
    """Runs in its own process. sent: bytes up to the last block handed over;
    max_wait: blocks kept in memory while the receiver does not take any."""
    from . import hackrf
    try:
        signal.signal(signal.SIGINT, signal.SIG_IGN)      # Ctrl+C: the parent ends us
    except (ValueError, OSError):                         # pragma: no cover
        pass
    error, proc, fh = None, None, None
    parent = mp.parent_process()

    def orphan() -> bool:
        return parent is not None and not parent.is_alive()
    info: dict = {}
    messages: deque = deque(maxlen=20)
    try:
        hackrf.check_receive_only(command)
        proc = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                stdin=subprocess.DEVNULL)
        blocks: "queue.Queue" = queue.Queue()

        def status() -> None:
            for raw in proc.stderr:
                line = raw.decode(errors="replace").strip()
                if line:
                    messages.append(line)
                    info.update(hackrf.parse_status_line(line))

        def read() -> None:
            start = 0
            while True:
                raw = proc.stdout.read(n_bytes)
                if not raw:
                    blocks.put((start, raw, time.time()))
                    return
                if blocks.qsize() < max_wait:             # else lost; start shows it
                    blocks.put((start, raw, time.time()))
                start += len(raw)

        err = threading.Thread(target=status, daemon=True)
        err.start()
        threading.Thread(target=read, daemon=True).start()
        fh = open(capture, "wb") if capture else None
        next_info = 0.0

        def ended() -> bool:
            return stop.is_set() or orphan()              # parent gone: stop too

        while not ended():
            try:
                start, raw, t = blocks.get(timeout=0.2)
            except queue.Empty:
                continue
            if not raw:
                break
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
                out.put(("info", dict(info), list(messages)[-5:]))
        stopped = ended()
        code = _wait(proc) if stopped else proc.wait(5)
        err.join(1.0)
        if code != 0 and not stopped:
            error = f"hackrf_transfer exited (code {code}): " + " | ".join(list(messages)[-3:])
    except Exception as e:                     # noqa: BLE001 – reported to the parent
        error = f"{type(e).__name__}: {e}"
    finally:
        if proc is not None:
            _wait(proc)
        if fh:
            fh.close()
        if not orphan():
            out.put(("info", dict(info), list(messages)[-5:]))
            out.put(("end", error))
        else:                                  # nobody reads the queue any more
            out.cancel_join_thread()
