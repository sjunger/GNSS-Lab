"""Reading through libhackrf (gnsslab/hackrflib.py): receive only, settings, stream, errors.

No hardware: tests/fake_hackrf.c is compiled into a stand-in for the library.
"""
import os
import re
import shutil
import stat
import subprocess
import sys
import time

import numpy as np
import pytest

from gnsslab import hackrf, hackrflib, hackrfreader, live

HERE = os.path.dirname(os.path.abspath(__file__))
LIB = "libhackrf.0.dylib" if sys.platform == "darwin" else "libhackrf.so.0"
CC = shutil.which("cc")
needs_cc = pytest.mark.skipif(CC is None or sys.platform.startswith("win"),
                              reason="needs a C compiler")


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    """An installation with bin/hackrf_transfer (must never run) and lib/libhackrf."""
    home = tmp_path_factory.mktemp("hackrf")
    (home / "bin").mkdir()
    (home / "lib").mkdir()
    prog = home / "bin" / "hackrf_transfer"
    prog.write_text("#!/bin/sh\necho started >> \"$0.started\"\nexit 1\n")
    prog.chmod(prog.stat().st_mode | stat.S_IXUSR)
    subprocess.run([CC, "-shared", "-fPIC", "-O2", "-pthread", "-o", str(home / "lib" / LIB),
                    os.path.join(HERE, "fake_hackrf.c")], check=True)
    return home


@pytest.fixture
def home(built, tmp_path, monkeypatch):
    monkeypatch.setenv("FAKE_HACKRF_LOG", str(tmp_path / "calls.txt"))
    for name in ("FAKE_HACKRF_FAIL", "FAKE_HACKRF_END", hackrflib.FORCE_PROGRAM):
        monkeypatch.delenv(name, raising=False)
    return built


def _source(home, **par):
    return live.HackRFSource(hackrf.RecordParams(**{"fs": 4e6, **par}),
                             program=str(home / "bin" / "hackrf_transfer"))


def _calls(tmp_path):
    return [(n, int(v)) for n, v in
            (line.split() for line in (tmp_path / "calls.txt").read_text().splitlines())]


def test_only_receive_functions():
    hackrflib.check_receive_only(hackrflib.RECEIVE_FUNCTIONS)
    for name in ("hackrf_start_tx", "hackrf_set_txvga_gain", "hackrf_init_sweep",
                 "hackrf_spiflash_write", "hackrf_reset"):
        with pytest.raises(hackrf.TransmitForbidden):
            hackrflib.check_receive_only([name])
    # no part of the program names a transmit function of the library
    folder = os.path.dirname(hackrflib.__file__)
    for name in os.listdir(folder):
        if name.endswith(".py"):
            with open(os.path.join(folder, name), encoding="utf-8") as fh:
                assert not re.search(r"hackrf_(start|stop|set|enable)_tx", fh.read()), name


def test_library_only_next_to_the_program(tmp_path):
    """A stand-in for hackrf_transfer never leads to an installed library."""
    prog = tmp_path / "bin" / "hackrf_transfer"
    prog.parent.mkdir()
    prog.write_text("")
    assert hackrflib.find(str(prog)) is None and hackrflib.find(None) is None
    (tmp_path / "lib").mkdir()
    (tmp_path / "lib" / LIB).write_text("not a library")
    assert hackrflib.find(str(prog)) is None


@needs_cc
def test_back_to_hackrf_transfer(home, monkeypatch):
    assert _source(home).library == str(home / "lib" / LIB)
    monkeypatch.setenv(hackrflib.FORCE_PROGRAM, "1")
    assert _source(home).library is None


@needs_cc
def test_stream_and_settings(home, tmp_path):
    """Every byte arrives in order; the settings reach the device before the start; the
    device is given back; hackrf_transfer never runs."""
    cap = tmp_path / "capture.bin"
    q = live.HackRFSource(
        hackrf.RecordParams(fs=4e6, fc=1227.6e6, lna=24, vga=30, bandwidth=2.5e6, serial="12"),
        capture=str(cap), program=str(home / "bin" / "hackrf_transfer"))
    q.start()
    blocks, end = [], time.time() + 20
    while sum(b.size for _, b in blocks) < 10e6 and time.time() < end:
        blocks += q.fetch(100)
        time.sleep(0.01)
    info = dict(q.info)
    q.stop()
    q.wait(10)
    blocks += q.fetch(1000)
    assert q.error is None and q.dropped == 0 and q.time_reliable
    pos = 0
    for start, iq in blocks:
        assert start == pos
        pos += iq.size
    assert pos >= 10e6
    value = np.concatenate([b.real for _, b in blocks])
    np.testing.assert_array_equal(value, (2 * np.arange(pos) // 1000) % 100)
    assert cap.stat().st_size >= 2 * pos
    assert info["overflows"] == 0 and 5 < info["mb"] < 12
    # int8 values 0 … 99 evenly: mean square 3283.5, I and Q together −3.9 dBFS
    assert abs(info["dbfs"] + 3.9) < 0.15
    calls = _calls(tmp_path)
    before = calls[:calls.index(("start_rx", 0))]
    assert before[:2] == [("init", 0), ("open", 12)]
    assert {("rate", 4000000), ("filter", 2500000), ("freq", 1227600000), ("amp", 0),
            ("antenna", 1), ("lna", 24), ("vga", 30)} <= set(before)
    assert before.index(("rate", 4000000)) < before.index(("filter", 2500000))
    assert [n for n, _ in calls[-3:]] == ["stop_rx", "close", "exit"]
    assert not (home / "bin" / "hackrf_transfer.started").exists()


@needs_cc
def test_receiver_held_up(home):
    """The receiver's process keeps Python's lock for a while: nothing is lost."""
    q = _source(home)
    q.start()
    blocks, end = [], time.time() + 15
    while not blocks and time.time() < end:
        blocks += q.fetch(100)
        time.sleep(0.01)
    for _ in range(3):
        sum(range(int(3e7)))                          # one C call that keeps the lock
        blocks += q.fetch(100)
    end = time.time() + 1.2                           # the next status; the receiver goes on
    while time.time() < end:                          # taking blocks (its queue holds 2 s)
        blocks += q.fetch(100)
        time.sleep(0.01)
    q.stop()
    q.wait(10)
    blocks += q.fetch(1000)
    assert q.error is None and q.dropped == 0 and q.info["overflows"] == 0
    pos = 0
    for start, iq in blocks:
        assert start == pos
        pos += iq.size


@needs_cc
def test_receiver_stands_still(home):
    """Nobody takes blocks for longer than the queue of the source holds (2 s): they wait in
    the reading process, nothing is dropped, and the backlog says how much it is."""
    for process in (True, False):
        q = live.HackRFSource(hackrf.RecordParams(fs=4e6), process=process,
                              program=str(home / "bin" / "hackrf_transfer"))
        q.start()
        end = time.time() + 15
        while not q.q.qsize() and time.time() < end:
            time.sleep(0.01)
        time.sleep(3.5)
        assert 2.7 < q.backlog / q.fs < 4.2, process
        pos, end = 0, time.time() + 15
        while pos < 5 * q.fs and time.time() < end:
            for start, iq in q.fetch(100):
                assert start == pos
                pos += iq.size
            time.sleep(0.01)
        q.stop()
        q.wait(10)
        assert pos >= 5 * q.fs and q.error is None and q.dropped == 0 and q.zeros == 0


@pytest.mark.skipif(sys.platform != "darwin", reason="Mach threads")
def test_all_threads_preferred():
    """Threads started by libraries get precedence as well; checked in another process."""
    code = ("import os, subprocess, threading, time\n"
            "from gnsslab import priority\n"
            "[threading.Thread(target=time.sleep, args=(3,), daemon=True).start() for _ in 'ab']\n"
            "assert priority.prefer_all() >= 3\n"
            "print(subprocess.run(['ps', '-M', str(os.getpid())], capture_output=True, "
            "text=True).stdout)")
    root = os.path.dirname(HERE)
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, cwd=root)
    assert out.returncode == 0, out.stderr
    assert len(re.findall(r"\b9\dR\b", out.stdout)) >= 3, out.stdout


@needs_cc
def test_errors_are_reported(home, tmp_path, monkeypatch):
    monkeypatch.setenv("FAKE_HACKRF_FAIL", "open")
    q = _source(home)
    q.start()
    q.wait(15)
    assert "opening failed" in q.error and "not found" in q.error
    assert _calls(tmp_path)[-1][0] == "exit"
    monkeypatch.delenv("FAKE_HACKRF_FAIL")
    monkeypatch.setenv("FAKE_HACKRF_END", "10")       # unplugged during the reception
    q = _source(home)
    q.start()
    q.wait(15)
    assert "reception ended" in q.error
    assert [n for n, _ in _calls(tmp_path)[-3:]] == ["stop_rx", "close", "exit"]


def _pattern(n: int, first: int = 0) -> np.ndarray:
    """Bytes of the stand-in from byte `first` on."""
    return ((np.arange(first, first + n) // 1000) % 100).astype(np.int8)


@needs_cc
def test_recording(home, tmp_path):
    """The whole recording at 20 MS/s to the exact length; status lines as before."""
    lines, target = [], str(tmp_path / "r.bin")
    par = hackrf.RecordParams(duration=2.3, fs=20e6, bandwidth=20e6)
    rec = hackrf.Recorder(target, par, str(home / "bin" / "hackrf_transfer"),
                          output=lines.append)
    assert rec.source.startswith("libhackrf")
    rec.start()
    assert rec.wait() == 0
    np.testing.assert_array_equal(np.fromfile(target, np.int8), _pattern(par.bytes))
    values = [v for v in map(hackrf.parse_status_line, lines) if "dbfs" in v]
    assert values and all(abs(v["dbfs"] + 3.9) < 0.15 and v["overflows"] == 0
                          and 35 < v["mb"] < 50 for v in values)
    assert [n for n, _ in _calls(tmp_path)[-3:]] == ["stop_rx", "close", "exit"]
    assert not (home / "bin" / "hackrf_transfer.started").exists()


@needs_cc
def test_recording_stopped_and_failed(home, tmp_path, monkeypatch):
    prog = str(home / "bin" / "hackrf_transfer")
    target = str(tmp_path / "s.bin")
    rec = hackrf.Recorder(target, hackrf.RecordParams(duration=60, fs=4e6), prog,
                          output=lambda z: None).start()
    end = time.time() + 15
    while rec.written < 4e6 and time.time() < end:
        time.sleep(0.02)
    rec.stop()
    assert rec.wait() == 0 and rec.written >= 4e6
    np.testing.assert_array_equal(np.fromfile(target, np.int8), _pattern(rec.written))
    assert [n for n, _ in _calls(tmp_path)[-3:]] == ["stop_rx", "close", "exit"]
    monkeypatch.setenv("FAKE_HACKRF_FAIL", "open")
    lines = []
    rec = hackrf.Recorder(target, hackrf.RecordParams(duration=1), prog, output=lines.append)
    rec.start()
    assert rec.wait() == 1 and rec.written == 0
    assert any("opening failed" in z for z in lines)


def test_pipe_not_read_in_time():
    """Too much waiting: zeros instead of samples, the length stays right."""
    r, w = os.pipe()
    pipe = hackrfreader._Pipe(w, limit=300_000, total=950_000)
    data = _pattern(1_000_000).tobytes()
    for k in range(0, 1_000_000, 100_000):            # the writer has not started yet
        pipe.emit(k, data[k:k + 100_000], 0.0)
    assert pipe.done.is_set() and pipe.lost == 650_000 and pipe.waiting == 950_000
    pipe.thread.start()
    got = b""
    while len(got) < 950_000:
        got += os.read(r, 1 << 20)
    pipe.finish()
    assert pipe.waiting == 0
    os.close(w)
    assert os.read(r, 10) == b""
    os.close(r)
    assert got == data[:300_000] + bytes(650_000)


@needs_cc
def test_wideband(home, tmp_path):
    """The split process of the wideband mode reads through the library as well."""
    inner = live.HackRFSource(hackrf.RecordParams(fs=20e6, bandwidth=20e6), process=False,
                              program=str(home / "bin" / "hackrf_transfer"))
    q = live.WideSource(inner)
    q.start()
    n, end = 0, time.time() + 30
    while (n < 6e6 or "overflows" not in q.info) and time.time() < end:   # first status: 1–2 s
        for start, iq in q.fetch(100):
            assert start == n
            assert q.take_band(start).size == iq.size
            n += iq.size
        time.sleep(0.01)
    info = dict(q.info)
    began = time.time()
    q.stop()
    q.wait(10)
    assert n >= 6e6 and q.error is None and q.dropped == 0 and q.time_reliable
    assert info["overflows"] == 0 and info["filled"] == 0
    assert time.time() - began < 3
    assert [n for n, _ in _calls(tmp_path)[-3:]] == ["stop_rx", "close", "exit"]
    assert not (home / "bin" / "hackrf_transfer.started").exists()
