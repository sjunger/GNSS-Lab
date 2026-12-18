"""Recording via hackrf_transfer: receive only, command line, status lines, user interface.

The tests need no HackRF: for the user interface a small script called
hackrf_transfer replaces the real program and writes noise.
"""

import os
import stat
import sys
import time

import pytest

from gnsslab import hackrf


def test_command_receive_only():
    par = hackrf.RecordParams(duration=60, fs=4e6, lna=32, vga=30)
    b = hackrf.command("/x/gps.bin", par)
    assert b[0] == "hackrf_transfer"
    assert b[b.index("-r") + 1] == "/x/gps.bin"
    assert b[b.index("-n") + 1] == "240000000"
    assert b[b.index("-f") + 1] == "1575420000"
    assert b[b.index("-p") + 1] == "1" and b[b.index("-a") + 1] == "0"
    assert not hackrf.TRANSMIT_OPTIONS.intersection(b)
    assert par.bytes == 480_000_000


@pytest.mark.parametrize("option", ["-t", "-c", "-x", "-R"])
def test_transmit_options_forbidden(option):
    b = hackrf.command("/x/gps.bin", hackrf.RecordParams(duration=1))
    with pytest.raises(hackrf.TransmitForbidden):
        hackrf.check_receive_only(b + [option, "1"])


def test_other_commands_forbidden():
    with pytest.raises(hackrf.TransmitForbidden):
        hackrf.check_receive_only(["rm", "-r", "/"])
    with pytest.raises(hackrf.TransmitForbidden):
        hackrf.check_receive_only(["hackrf_transfer", "-f", "1575420000"])     # no -r
    hackrf.check_receive_only(["C:\\hackrf\\hackrf_transfer.exe", "-r", "a.bin"])


@pytest.mark.parametrize("field,value", [("lna", 30), ("vga", 63), ("fs", 1e6), ("duration", 0)])
def test_invalid_values(field, value):
    par = hackrf.RecordParams(**{field: value})
    with pytest.raises(ValueError):
        hackrf.command("/x/a.bin", par)


def test_status_lines():
    w = hackrf.parse_status_line(" 7.9 MB / 1.003 sec =  7.8 MB/second, average power -31.8 dBfs")
    assert w == {"dbfs": -31.8, "mb": 7.9}
    w = hackrf.parse_status_line("7.9 MiB / 1.000 sec = 7.9 MiB/second, average power -5 dBfs, "
                                 "0 bytes free in buffer, 3 overflows, 0 dropped")
    assert w["dbfs"] == -5.0 and w["overflows"] == 3
    assert hackrf.parse_status_line("call hackrf_set_freq(1575420000 Hz)") == {}


STAND_IN = r'''#!{python}
# Stand-in for hackrf_transfer in tests: writes noise, transmits nothing.
import sys, time, numpy as np
a = sys.argv[1:]
assert "-t" not in a
path = a[a.index("-r") + 1]
n = int(a[a.index("-n") + 1])
fs = int(a[a.index("-s") + 1])
# like hackrf_transfer: "-r -" writes the samples to standard output, messages
# go to standard error then
msg = sys.stderr if path == "-" else sys.stdout
print("call hackrf_set_sample_rate(%d Hz)" % fs, file=msg, flush=True)
rng = np.random.default_rng(1)
f = sys.stdout.buffer if path == "-" else open(path, "wb")
rest = n
while rest > 0:
    k = min(rest, fs // 4)
    f.write((rng.standard_normal(2 * k) * 3).astype(np.int8).tobytes())
    f.flush()
    rest -= k
    print(" %.1f MB / 0.250 sec = 8.0 MB/second, average power -33.0 dBfs" % (2 * k / 1e6),
          file=msg, flush=True)
    time.sleep(0.05)
print("exit", file=msg, flush=True)
'''


@pytest.fixture
def stand_in_program(tmp_path):
    p = tmp_path / "bin" / "hackrf_transfer"
    p.parent.mkdir()
    p.write_text(STAND_IN.replace("{python}", sys.executable))
    p.chmod(p.stat().st_mode | stat.S_IXUSR)
    return str(p)


@pytest.mark.skipif(sys.platform.startswith("win"), reason="stand-in script needs a Unix shebang")
def test_gui_recording(tmp_path, stand_in_program):
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtCore, QtWidgets
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from gnsslab.gui import MainWindow
    settings = QtCore.QSettings(str(tmp_path / "t.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(settings)
    r = w.record_tab
    r.r_duration.setValue(1)
    w.fs.setValue(2.0)
    target = str(tmp_path / "rec.bin")
    r.start_recording(target, r.record_params(), stand_in_program)
    t = time.time()
    while (r.proc is not None or w.workers) and time.time() - t < 30:
        app.processEvents()
        time.sleep(0.01)
    for _ in range(10):
        app.processEvents()
    assert os.path.getsize(target) == 2 * 2_000_000
    assert r.r_level and r.r_level[-1] == -33.0
    assert r.r_status.text().startswith("Done")
    assert w.file.text() == target                 # file taken over and analysed
    assert "dBFS" in w.record_tab.text.text()
    assert settings.value("record/duration") in (1, 1.0, "1", "1.0")
    w.close()


def test_program_without_path(monkeypatch, stand_in_program):
    """Start via the desktop icon: PATH without Homebrew – search in the usual places."""
    monkeypatch.setenv("PATH", "/usr/bin:/bin")
    folder = os.path.dirname(stand_in_program)
    assert hackrf.find_program([folder]) == stand_in_program


@pytest.mark.skipif(sys.platform.startswith("win"), reason="stand-in script needs a Unix shebang")
def test_recording_through_the_ram_buffer(tmp_path, stand_in_program):
    """hackrf_transfer writes into a pipe, a thread puts it on disk: every sample
    arrives, status lines come through, a stalling disk is taken up by the buffer."""
    lines = []
    par = hackrf.RecordParams(duration=1.0, fs=2e6)
    target = str(tmp_path / "r.bin")
    rec = hackrf.Recorder(target, par, stand_in_program, output=lines.append, buffer_mb=64)
    assert rec.cmd[rec.cmd.index("-r") + 1] == "-"
    slow = rec._write

    def stalling():                                  # the disk stops for 0.3 s at first
        time.sleep(0.3)
        slow()
    rec._write = stalling
    rec.start()
    assert rec.wait() == 0
    assert os.path.getsize(target) == par.bytes == rec.written
    assert rec.peak > 0 and rec.full == 0 and rec.buffered == 0
    assert any("average power -33.0 dBfs" in z for z in lines)
    assert hackrf.parse_status_line(lines[-2])["dbfs"] == -33.0


@pytest.mark.skipif(sys.platform.startswith("win"), reason="stand-in script needs a Unix shebang")
def test_record_command(tmp_path, stand_in_program, monkeypatch, capsys):
    """'gnsslab record': whole file, NAME.rec.json with the use of the buffer."""
    import json
    from gnsslab.cli import main
    monkeypatch.setenv("PATH", os.path.dirname(stand_in_program) + os.pathsep
                       + os.environ["PATH"])
    target = str(tmp_path / "c.bin")
    main(["record", target, "--duration", "1", "--fs", "2e6", "--buffer-mb", "32"])
    assert os.path.getsize(target) == 4_000_000
    meta = json.load(open(target + ".rec.json"))
    assert meta["samples"] == 2_000_000 and meta["ram_buffer"]["mb"] == 32
    assert meta["ram_buffer"]["full"] == 0
    assert "RAM buffer: at most" in capsys.readouterr().out
