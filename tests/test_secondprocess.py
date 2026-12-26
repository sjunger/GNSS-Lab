"""Stage 16: the receiver of the second HackRF in a process of its own."""
import stat
import sys
import time
from types import SimpleNamespace

import numpy as np
import pytest

from gnsslab import hackrf, live, livedetail, twodev
from gnsslab import position as po
from gnsslab import secondprocess as sp
from gnsslab.signalgen import generate_file


def _params(**kw):
    return live.LiveParams(fs=2e6, systems=("gps",), guard=False, label="B", **kw)


def _until(rx, ready, limit_s):
    end = time.time() + limit_s
    while time.time() < end:
        rx.step()
        if ready():
            return True
        time.sleep(0.02)
    return False


@pytest.fixture(scope="module")
def recording(tmp_path_factory):
    f = po.maidenhead_square("JO31jf")
    sz, _ = po.scenario_from_orbits(f["lat"], f["lon"], 75.0, 300626.0, 40.0, fs=2e6,
                                    max_sats=5, ppm=0.5, seed=4)
    path = str(tmp_path_factory.mktemp("second") / "b.bin")
    generate_file(path, sz, 40.0)
    return path


def test_cut_channel_measures_the_same():
    n = 30000
    k = po.Channel(5, {}, np.arange(n) * 4000.0, np.ones(n, bool), 700, 1234.0,
                   np.full(n, 10.0), np.arange(n) * 0.01, np.full(n, 40.0))
    c = sp._cut(k, 4e6)
    assert len(c.sample) == len(c.cn0) == 10000
    s = (n - 500.3) * 4000.0
    assert c.t_sv(s) == pytest.approx(k.t_sv(s), abs=1e-9)
    assert c.phase(s) == k.phase(s) and c.doppler(s, 4e6) == k.doppler(s, 4e6)
    assert sp._cut(c, 4e6) is c


def test_only_real_time_gets_a_process(recording):
    fast = live.second_receiver(live.FileSource(recording, 2e6, speed=0), _params())
    timed = live.second_receiver(live.FileSource(recording, 2e6, speed=1), _params())
    assert isinstance(fast, live.LiveReceiver) and isinstance(timed, sp.RemoteReceiver)
    assert timed.source.proc is None                    # nothing runs before start()


def test_second_process_tracks_and_answers(recording):
    """Real time: channels for the position when asked for, states and details for the
    display, messages with their label; it ends when told to."""
    lines = []
    rx = live.second_receiver(live.FileSource(recording, 2e6, speed=1), _params(),
                              message=lines.append)
    rx.tie = twodev.LiveTie()
    assert rx.detail_view("tracking")["channels"] == []
    rx.source.start()
    try:
        assert _until(rx, lambda: len(rx.channels) >= 4, 35.0), lines
        end = rx.ring.end
        rx.expect(end + 1.5 * rx.fs)
        assert _until(rx, lambda: rx.ring.end >= end + 1.5 * rx.fs, 10.0)
        assert rx.ring.end < end + 3.0 * rx.fs
        states = rx.channel_states(None)
        assert [z["prn"] for z in states] == sorted(rx.channels)
        assert all(z["az"] is None and not z["used"] for z in states)
        sid = max(rx.channels)
        for name in ("search", "tracking", "navigation"):
            rx._details.clear()
            assert _until(rx, lambda: rx.detail_view(name, sid) and name in rx._details, 5.0)
        z = rx.detail_view("navigation", sid)
        z["channels"][0]["sid"] += livedetail.DEVICE_B           # the caller marks its copy
        assert rx.detail_view("navigation", sid)["channels"][0]["sid"] < livedetail.DEVICE_B
        assert _until(rx, lambda: len(rx.relative_doppler()) >= 4, 6.0) and rx.load() > 0
        assert any(" B: search done" in x for x in lines) and list(rx.messages) == lines
        assert rx.source.dropped == 0
    finally:
        rx.source.stop()
        rx.source.wait(10.0)
    assert not rx.source.proc.is_alive() and rx.source.error is None and rx.source.finished


def test_second_process_dies(recording):
    """The first receiver learns of it and goes on alone."""
    rx = live.second_receiver(live.FileSource(recording, 2e6, speed=1), _params())
    rx.source.start()
    assert _until(rx, lambda: rx.ring.end > 0, 10.0)
    rx.source.proc.kill()
    assert _until(rx, lambda: rx.source.error is not None, 5.0)
    assert rx.source.finished and rx._collect_channels() == ([], [])
    assert "stopped" in rx.messages[-1]
    rx.expect(1.0)                                       # nobody there: no error
    rx.source.wait(1.0)


STAND_IN = r'''#!{python}
# Stand-in for hackrf_transfer: plays a recording of 2 MS/s in real time. Transmits nothing.
import sys, time
assert "-t" not in sys.argv
t0 = time.perf_counter()
with open("{file}", "rb") as f:
    n = 0
    while block := f.read(40000):
        time.sleep(max(0, t0 + n * 0.01 - time.perf_counter()))
        sys.stdout.buffer.write(block)
        sys.stdout.buffer.flush()
        n += 1
'''


@pytest.mark.skipif(sys.platform.startswith("win"), reason="stand-in script needs a Unix shebang")
def test_live_run_with_two_hackrfs(recording, tmp_path, monkeypatch):
    """The whole run as with two real HackRFs, not a replay: 26 Dec 2026 it ended at the start,
    because the receiver of the second HackRF has no search process of its own here."""
    prog = tmp_path / "hackrf_transfer"
    prog.write_text(STAND_IN.replace("{python}", sys.executable).replace("{file}", recording))
    prog.chmod(prog.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setattr(live.satstatus, "default_dir", lambda: str(tmp_path))
    a, b = (live.HackRFSource(hackrf.RecordParams(fs=2e6, serial=n), program=str(prog)) for n in "12")
    rx = live.LiveReceiver(a, live.LiveParams(fs=2e6, systems=("gps",), guard=False))
    second = live.second_receiver(b, _params(satstatus_file=""))    # not into the data folder
    assert isinstance(second, sp.RemoteReceiver)
    rx.attach(second)
    own = live.LiveReceiver(b, _params())                # as the second process builds it
    assert rx.satstatus_path.endswith("satstatus.json")
    assert own.satstatus_path.endswith("satstatus_b.json")
    seen = [0, 0]

    def look(z):
        seen[:] = max(seen[0], len(rx.channels)), max(seen[1], len(second.channels))
    z = rx.run(callback=look, interval=0.2, duration=15.0)
    assert z["finished"] and rx.source.error is None and second.source.error is None
    assert min(seen) >= 1                               # both search and track


def test_messages_of_the_second_process():
    src = live.FileSource.__new__(live.FileSource)
    live.Source.__init__(src, 2e6)
    src.path, src.speed, src.duration = "none", 1, None
    rx = sp.RemoteReceiver(src, _params())
    rx.tie = twodev.LiveTie()
    rx._take(("suspend",))
    assert rx.tie.suspended
    # HAS (E6): what was applied is counted in the first process and stays
    rx._take(("has", SimpleNamespace(used=0, rejected={}), 3, 1))
    rx.has_corr.used, rx.has_corr.rejected = 7, {"old": 2}
    rx._take(("has", SimpleNamespace(used=0, rejected={}), 4, 1))
    assert rx.has_corr.used == 7 and rx.has_corr.rejected == {"old": 2}
    assert len(rx.has_col.messages) == 4


def test_first_receiver_uses_the_ionosphere_of_the_second():
    """Galileo only on the second HackRF: its NeQuick coefficients count for all."""
    a = live.LiveReceiver(live.Source(2e6), live.LiveParams(guard=False, cache=None))
    b = live.LiveReceiver(live.Source(2e6), _params(cache=None))
    a.attach(b)
    assert a._corrections().nequick is None
    b.nequick, b.b1i_iono = {"ai0": 70.0, "ai1": 0.0, "ai2": 0.0}, {"alpha0": 1e-8}
    a.iono = {"own": 1}
    b.iono = {"other": 1}
    c = a._corrections()
    assert c.nequick is b.nequick and c.iono_params is a.iono and c.b1i_iono is b.b1i_iono
    a.bdgim = {"alpha1": 1.0}
    assert a._corrections().b1i_iono is None
