"""Tests of stage 5: ring buffer, sources, ephemeris cache, live receiver."""

import json
import os
import stat
import sys
import time

import numpy as np
import pytest

from gnsslab import hackrf, live
from gnsslab import navigation as nv
from gnsslab import position as po
from gnsslab.tracking import ChannelStart, ChannelTracker, DataLost, TrackParams, track_channel

T_START = 300626.0
WEEK = 2448


def test_ring_buffer():
    r = live.RingBuffer(1000, 1.0)                   # 1000 samples
    a = (np.arange(700) + 1j).astype(np.complex64)
    r.write(0, a)
    assert r.end == 700 and r.begin == 0
    np.testing.assert_allclose(r.get(10, 5) - r.get(10, 5).mean(), a[10:15] - a[10:15].mean())
    r.write(700, a)                                  # overflow: the ring wraps around
    assert r.end == 1400 and r.begin == 400
    x = r.get(950, 100)                              # across the ring boundary
    assert x.size == 100 and np.allclose(np.diff(x.real)[:49], 1)
    with pytest.raises(DataLost):
        r.get(399, 10)
    with pytest.raises(DataLost):
        r.get(1395, 10)
    r.write(1500, a[:100])                           # gap of 100 samples
    assert r.gaps == 100 and r.end == 1600
    assert np.all(r.get(1400, 100) == 0)


def test_command_live():
    par = hackrf.RecordParams(duration=None)
    b = hackrf.command("-", par)
    assert b[1:3] == ["-r", "-"] and "-n" not in b
    with pytest.raises(hackrf.TransmitForbidden):
        hackrf.check_receive_only(b + ["-x", "20"])


def test_cache(tmp_path):
    path = str(tmp_path / "sub" / "eph.json")
    c = live.EphemerisCache(path)
    eph = nv.example_ephemeris(7, nv.toe_for(T_START), WEEK)
    eph["week"] = WEEK
    c.remember(7, eph)
    c.remember_iono(dict(nv.EXAMPLE_IONO_UTC))
    new = live.EphemerisCache(path)
    t = WEEK * nv.WEEK_S + eph["toe"]
    assert new.valid(t - 3600)[7]["sqrt_a"] == pytest.approx(eph["sqrt_a"])
    assert new.valid(t + 3 * 3600) == {}
    assert new.iono_utc["alpha0"] == pytest.approx(nv.EXAMPLE_IONO_UTC["alpha0"])
    assert live.EphemerisCache(str(tmp_path / "missing.json")).ephemerides == {}


@pytest.fixture(scope="module")
def live_file(tmp_path_factory):
    """Orbit-consistent signal, 25 s, 2 MS/s: subframes 1–3 from 4 s."""
    from gnsslab.signalgen import generate_file
    f = po.maidenhead_square("JO31jf")
    sz, rx = po.scenario_from_orbits(f["lat"] + 0.01, f["lon"] - 0.02, 75.0, T_START, 25.0,
                                     fs=2e6, max_sats=5, ppm=0.5, seed=4)
    path = str(tmp_path_factory.mktemp("live") / "live.bin")
    generate_file(path, sz, 25.0)
    return path, sz, rx


def test_tracker_piecewise(live_file):
    """Block by block with a limited window gives the same values as in one piece."""
    from gnsslab.tracking import _Reader
    path, sz, _ = live_file
    s = sz.sats[0]
    start = ChannelStart(s.prn, sz.measured_doppler(s), s.code_phase * sz.fs / 1.023e6)
    par = TrackParams(fs=sz.fs, duration=14.0)
    whole = track_channel(path, start, par)
    v = ChannelTracker(_Reader(path, "int8", int(0.25 * sz.fs)), start, par, window_ms=2000)
    end = start.code_start_sample + 14.0 * sz.fs
    e = 0
    while e + 77777 < end:
        e += 77777
        v.advance(e)
    tr = v.track()
    assert v.k0 > 0 and tr.bit_boundary == (whole.bit_boundary - v.k0) % 20
    n = len(tr)
    for f in ("sample", "ip", "qp", "f_carrier", "carrier_phase", "mode"):
        np.testing.assert_array_equal(tr.data[f], whole.data[f][v.k0:v.k0 + n])


def _gps_unix(tow):
    return nv.GPS_EPOCH.timestamp() + WEEK * nv.WEEK_S + tow - po.DEFAULT_LEAP_SECONDS


def test_live_cold_and_warm(live_file, tmp_path, capsys):
    from gnsslab.cli import main
    path, sz, rx = live_file
    eph = str(tmp_path / "eph.json")
    js = str(tmp_path / "live.json")
    # cold start via the command line; ephemerides into the cache
    assert main(["live", "--file", path, "--fs", "2e6", "--speed", "0", "--cache", eph,
                 "--json", js, "--status-every", "100"]) == 0
    out = capsys.readouterr().out
    assert "First position after 2" in out and "✗" not in out, out
    d = json.loads(open(js, encoding="utf-8").read())
    assert len(d["epochs"]) >= 1
    assert np.linalg.norm(np.array(d["summary"]["ecef"]) - rx) < 10.0
    assert len(json.loads(open(eph, encoding="utf-8").read())["ephemerides"]) == 5

    # warm start: ephemerides from the cache -> position after the first time mark
    q = live.FileSource(path, sz.fs, speed=0, reference_time=_gps_unix(T_START + 20))
    msgs = []
    r = live.LiveReceiver(q, live.LiveParams(fs=sz.fs, cache=eph, wait_for_search=True),
                          message=msgs.append)
    z = r.run()
    assert z["first_fix_s"] < 9.0, msgs
    assert len(r.solutions) >= 15
    errors = [np.linalg.norm(s.ecef - rx) for s in r.solutions]
    assert np.median(errors) < 6.0
    zz = z["summary"]
    assert zz["clock_drift_ppm"] == pytest.approx(0.5, abs=0.02)
    assert zz["doppler"]["crystal_ppm"] == pytest.approx(0.5, abs=0.01)
    assert all(p["ok"] for p in zz["checks"])
    assert {k["ephemeris"] for k in z["channels"]} == {"received"}
    assert any("cache" in m for m in msgs)
    assert z["dropped_s"] == 0 and z["gaps_s"] == 0


STAND_IN_LIVE = r'''#!{python}
# Stand-in for hackrf_transfer in live operation: writes a file to stdout, transmits nothing.
import os, sys, time
a = sys.argv[1:]
assert "-t" not in a and a[a.index("-r") + 1] == "-" and "-n" not in a
data = open(os.environ["GNSSLAB_STAND_IN_FILE"], "rb").read()
for i in range(0, len(data), 200000):
    sys.stdout.buffer.write(data[i:i + 200000])
    sys.stdout.buffer.flush()
    print("0.2 MB / 0.025 sec = 8.0 MB/second, average power -34.5 dBfs", file=sys.stderr,
          flush=True)
    time.sleep(0.005)
'''


@pytest.mark.skipif(sys.platform.startswith("win"), reason="stand-in script needs a Unix shebang")
@pytest.mark.parametrize("process", [True, False])
def test_hackrf_source(tmp_path, monkeypatch, process):
    prog = tmp_path / "hackrf_transfer"
    prog.write_text(STAND_IN_LIVE.replace("{python}", sys.executable))
    prog.chmod(prog.stat().st_mode | stat.S_IXUSR)
    raw = (np.random.default_rng(3).standard_normal(2 * 300000) * 10).astype(np.int8)
    infile = tmp_path / "in.bin"
    raw.tofile(infile)
    monkeypatch.setenv("GNSSLAB_STAND_IN_FILE", str(infile))
    cap = str(tmp_path / "capture.bin")
    q = live.HackRFSource(hackrf.RecordParams(fs=2e6), capture=cap, program=str(prog),
                          process=process)
    assert "-n" not in q.command and q.command[1:3] == ["-r", "-"]
    q.start()
    q.wait(20)
    blocks = q.fetch(10000)
    assert q.error is None
    iq = np.concatenate([b for _, b in blocks])
    assert iq.size == 300000 and blocks[1][0] == blocks[0][1].size
    np.testing.assert_array_equal(iq.real, raw[0::2])
    assert q.info.get("dbfs") == -34.5
    assert open(cap, "rb").read() == infile.read_bytes()
    assert q.time_reliable and q.backlog == 0 and q.dropped == 0


STAND_IN_STEADY = r'''#!{python}
# Stand-in for hackrf_transfer at a steady 4 MB/s. A write blocked for longer than
# 30 ms would cost samples: noted in a file. Transmits nothing.
import os, sys, time
late, t0, n = 0, time.perf_counter(), 0
open(sys.argv[0] + ".pid", "w").write(str(os.getpid()))
while True:
    time.sleep(max(0, t0 + n * 0.01 - time.perf_counter()))
    a = time.perf_counter()
    view = memoryview(bytes([n % 100]) * 40000)
    while view:
        view = view[os.write(1, view):]
    if time.perf_counter() - a > 0.03:
        late += 1
        open(sys.argv[0] + ".late", "w").write(str(late))
    n += 1
'''


def _gone(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return True
    return False


@pytest.mark.skipif(sys.platform.startswith("win"), reason="stand-in script needs a Unix shebang")
def test_hackrf_reader_not_held_up(tmp_path):
    """The receiver's process is busy for a while without giving Python's lock away:
    the pipe of hackrf_transfer is emptied all the same, nothing is lost, and
    stopping ends hackrf_transfer."""
    prog = tmp_path / "hackrf_transfer"
    prog.write_text(STAND_IN_STEADY.replace("{python}", sys.executable))
    prog.chmod(prog.stat().st_mode | stat.S_IXUSR)
    q = live.HackRFSource(hackrf.RecordParams(fs=2e6), program=str(prog))
    q.start()
    blocks, end = [], time.time() + 15
    while not blocks and time.time() < end:
        blocks += q.fetch(100)
        time.sleep(0.01)
    late = tmp_path / "hackrf_transfer.late"
    late.unlink(missing_ok=True)                  # the start does not count
    for _ in range(2):
        t = time.perf_counter()
        sum(range(int(3e7)))                      # one C call that keeps the lock
        assert time.perf_counter() - t > 0.06
        time.sleep(0.3)
        blocks += q.fetch(100)
    pid = int((tmp_path / "hackrf_transfer.pid").read_text())
    q.stop()
    q.wait(10)
    blocks += q.fetch(1000)
    assert not late.exists()
    assert q.error is None and q.dropped == 0
    pos = 0
    for start, iq in blocks:
        assert start == pos
        pos += iq.size
    value = np.concatenate([b.real for _, b in blocks])
    np.testing.assert_array_equal(value, (np.arange(pos) // 20000) % 100)
    assert _gone(pid)


class _WithOutage(live.FileSource):
    """Replays the file and then delivers only noise (antenna covered)."""

    def _run(self):
        super()._run()
        rng = np.random.default_rng(5)
        for _ in range(int(15.0 / 0.05)):
            if self._stop.is_set():
                return
            self._deliver((rng.standard_normal(self.block) * 8
                           + 1j * rng.standard_normal(self.block) * 8).astype(np.complex64))


def test_outage_and_diagnosis(live_file, tmp_path):
    """Warm start from a self-filled cache, then signal outage: diagnosis and stale position."""
    path, sz, rx = live_file
    eph = str(tmp_path / "eph.json")
    c = live.EphemerisCache(eph)
    for s in sz.sats:
        e = nv.example_ephemeris(s.prn, nv.toe_for(T_START), WEEK)
        e["week"] = WEEK
        c.remember(s.prn, e)
    q = _WithOutage(path, sz.fs, speed=0, duration=14.0, reference_time=_gps_unix(T_START + 10))
    msgs = []
    r = live.LiveReceiver(q, live.LiveParams(fs=sz.fs, cache=eph, wait_for_search=True,
                                             research_every_s=1000),
                          message=msgs.append)
    z = r.run()
    text = "\n".join(msgs)
    assert z["first_fix_s"] < 9.0, text
    assert z["channels"] == [] and len(z["lost"]) == 5, text
    assert "C/N0 last" in text and "Satellite losses" in text
    s = z["solution"]
    assert s["age_s"] > 4.0 and z["note"].startswith("0 of 4")
    assert s["time_utc"] == live._clock_text(s and r.solutions[-1].t_gps - 18)
    assert r.week == WEEK and s["gps_time"].startswith("2026-12-09")


def test_cache_of_former_name_taken_over(tmp_path, monkeypatch):
    import sys
    from gnsslab import live
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "cache"))
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path / "local"))
    old = live._cache_dir("GPS-Lab", "gpslab")
    os.makedirs(old)
    with open(os.path.join(old, "ephemerides.json"), "w") as fh:
        fh.write('{"ephemerides": {}}')
    path = live.default_cache_path()
    assert "GNSS-Lab" in path or "gnsslab" in path
    assert open(path).read() == '{"ephemerides": {}}'
    assert sys.platform != "darwin" or path.startswith(str(tmp_path))


def test_coarse_gps_time_before_first_fix():
    """Before the first fix the GPS time comes from a time mark: transmit
    time of the marked code period + 75 ms travel time."""
    from types import SimpleNamespace
    from gnsslab import live
    rx = live.LiveReceiver.__new__(live.LiveReceiver)
    rx.fs, rx.solutions = 4e6, []
    tr = SimpleNamespace(SYSTEM="gps", k=1000, k0=100,
                         data={"sample": np.arange(2000) * 4000.0 + 123.0})
    rx.channels = {5: SimpleNamespace(gps=True, galileo=False, time_mark=(600, 475800.0),
                                      tracker=tr)}
    s_mark = tr.data["sample"][500]
    assert abs(rx._gps_time_of(s_mark) - 475800.075) < 1e-9
    assert abs(rx._gps_time_of(s_mark + 4e6) - 475801.075) < 1e-9
    rx.channels[5].time_mark = (1500, 475800.0)                 # beyond the stored periods
    assert abs(rx._gps_time_of(tr.data["sample"][899] + 501 * 4000.0) - 475800.075) < 1e-9
    rx.channels = {}
    assert rx._gps_time_of(0.0) is None


class _WithJump(live.FileSource):
    """Replays the file but silently skips 3.24 ms at jump_at – like the HackRF, which
    now and then loses USB data without an overrun report (240 µs + whole ms)."""
    jump_at = 7.0

    def _run(self):
        raw = np.memmap(self.path, dtype=self.fmt.dtype, mode="r")
        total = raw.size // 2
        jump, skip = int(self.jump_at * self.fs), int(3.24e-3 * self.fs)
        pos = 0
        while pos < total and not self._stop.is_set():
            if pos == jump:
                pos += skip                  # missing in the stream, sample counter not
            n = min(self.block, total - pos, jump - pos if pos < jump else total)
            self._deliver(live.raw_to_iq(np.asarray(raw[2 * pos:2 * (pos + n)]), self.fmt))
            pos += n


@pytest.mark.parametrize("jump_at", [7.0, 10.0])
def test_signal_jump_recovery(live_file, tmp_path, jump_at):
    """Silent sample jump: the receiver sees the channels fade at once, confirms with
    a quick search that the signal is still there, re-acquires every satellite at
    its known Doppler with its ephemeris and computes correct positions again.
    The guard only notes the gap – no jamming or spoofing finding."""
    path, sz, rx = live_file
    eph = str(tmp_path / "eph.json")
    c = live.EphemerisCache(eph)
    for s in sz.sats:
        e = nv.example_ephemeris(s.prn, nv.toe_for(T_START), WEEK)
        e["week"] = WEEK
        c.remember(s.prn, e)
    q = _WithJump(path, sz.fs, speed=0, reference_time=_gps_unix(T_START))
    q.jump_at = jump_at
    msgs = []
    r = live.LiveReceiver(q, live.LiveParams(fs=sz.fs, cache=eph, wait_for_search=True,
                                             research_every_s=1000),
                          message=msgs.append)
    z = r.run()
    text = "\n".join(msgs)
    assert r.jumps == 1 and "faded at once" in text, text
    assert z["data_gaps"][0]["t"] < jump_at + 1.0          # seen within a second
    assert text.count("back after the jump") == 5, text
    assert "no bit boundary" not in text and "not found again" not in text, text
    assert len(z["channels"]) == 5 and not z["lost"], text
    # the guard: a note, no finding
    assert "Guard suspicious" not in text and "Guard alarm" not in text, text
    assert "Note: data gap" in text and "bridged – all 5 satellites back" in text, text
    assert z["guard"]["level"] == 0
    # no position from channels that already lost the signal, none from the old clock;
    # every satellite catches the next subframe
    assert max(np.linalg.norm(s.ecef - rx) for s in r.solutions) < 10.0, text
    after = [s for s in r.solutions if s.t_gps - T_START > jump_at + 7]
    assert len(after) >= 4 and all(len(s.sats) == 5 for s in after), text
    assert r.estimator.restarts == 2           # first fix and after the jump


def test_live_hands_aircraft_to_the_guard(live_file):
    from gnsslab import adsb
    path, sz, rx = live_file
    asked = []

    def fake_fetch(lat, lon, radius):
        asked.append((lat, lon, radius))
        return adsb.example_answer(1_797_000_000.0, lat, lon, n=20, degraded=3)

    q = live.FileSource(path, sz.fs, speed=0)
    r = live.LiveReceiver(q, live.LiveParams(fs=sz.fs, wait_for_search=True, adsb=True,
                                             adsb_fetch=fake_fetch, adsb_radius_nm=120))
    z = r.run()
    assert asked and asked[0][2] == 120
    la, lo = asked[0][:2]
    assert la * 2 == round(la * 2) and lo * 2 == round(lo * 2)     # rounded to 0.5°
    assert z["aircraft"]["n_adsb"] == 20 and z["aircraft"]["jam_level"] == 1
    checks = {c["key"]: c for c in z["guard"]["checks"]}
    assert checks["aircraft"]["level"] == 1 and checks["aircraft"]["active"]
    # replay without the test hook: no online query, a note instead
    msgs = []
    q = live.FileSource(path, sz.fs, speed=0)
    r = live.LiveReceiver(q, live.LiveParams(fs=sz.fs, wait_for_search=True, adsb=True),
                          message=msgs.append)
    z = r.run()
    assert z["aircraft"] is None and any("only live with the HackRF" in m for m in msgs)


def test_weak_geometry_epochs_are_dropped(live_file):
    """60-min live test: fixes with PDOP 749 and 3592 reached the display and the
    guard, 800–1800 km off. Epochs above max_pdop are dropped with one note."""
    path, sz, rx = live_file
    msgs = []
    q = live.FileSource(path, sz.fs, speed=0)
    r = live.LiveReceiver(q, live.LiveParams(fs=sz.fs, wait_for_search=True, max_pdop=1.0),
                          message=msgs.append)
    r.run()
    assert not r.solutions
    assert sum("geometry too weak" in m for m in msgs) == 1, msgs


def test_satellite_below_the_mask_is_named(live_file):
    """L2C live run 20 December 2026: the fourth satellite was below the elevation
    mask, the log only said "geometry too weak (PDOP inf)"."""
    path, sz, rx = live_file
    r = live.LiveReceiver(live.FileSource(path, sz.fs, speed=0),
                          live.LiveParams(fs=sz.fs, wait_for_search=True))
    r.run()
    el = sorted((e for _, e in r.solutions[-1].az_el.values()), reverse=True)
    msgs = []
    r = live.LiveReceiver(live.FileSource(path, sz.fs, speed=0),
                          live.LiveParams(fs=sz.fs, wait_for_search=True,
                                          mask_deg=(el[2] + el[3]) / 2), message=msgs.append)
    r.run()
    text = [m for m in msgs if "position dropped" in m]
    assert text and "only 3 of 4 satellites usable" in text[0] and "below mask" in text[0], msgs
    assert not any("geometry too weak" in m for m in msgs)


def test_wide_backlog_counts_samples_on_their_way(tmp_path):
    """Band samples already sent by the split process but not yet collected are
    waiting, not lost (2nd 60-min run: queued signal looked like 0.2–0.3 s lost)."""
    from types import SimpleNamespace
    path = tmp_path / "w.bin"
    path.write_bytes(bytes(400000))
    ws = live.WideSource(live.FileSource(str(path), 20e6, speed=0))
    assert ws.backlog == 0
    ws._sent = SimpleNamespace(value=ws.read + 5000)
    assert ws.backlog == 5000
    ws._unsplit = SimpleNamespace(value=300)          # not split yet
    assert ws.backlog == 5300


def test_live_satellite_status(live_file, tmp_path):
    """Stage 12: the health of every satellite goes to the info file; with the
    operators' status (test hook instead of the internet) a satellite healthy in
    its signal but 'unusable until further notice' at NAVCEN is suspicious."""
    import json
    from gnsslab import satstatus
    from test_satstatus import navcen_page, navcen_row
    path, sz, rx = live_file
    prn = sz.sats[0].prn
    page = navcen_page(navcen_row(str(prn), "01 DEC 2026", "UNUSUFN",
                                  f"SVN99 (PRN{prn:02d}) UNUSABLE UNTIL FURTHER NOTICE"))
    msgs = []
    info = tmp_path / "satstatus.json"
    q = live.FileSource(path, sz.fs, speed=0)
    r = live.LiveReceiver(q, live.LiveParams(
        fs=sz.fs, wait_for_search=True, satstatus_file=str(info), satstatus_every_s=4.0,
        satstatus_online=True, satstatus_fetch=lambda url: page,
        satstatus_cache=str(tmp_path / "pages")), message=msgs.append)
    z = r.run()
    d = json.loads(info.read_text())
    name = f"G{prn:02d}"
    assert d["satellites"][name]["signal"]["healthy"]
    assert d["satellites"][name]["operator"]["status"] == satstatus.NOT_USABLE
    assert any(name in x for x in d["disagreements"]), d
    checks = {c["key"]: c for c in z["guard"]["checks"]}
    assert checks["operator"]["level"] == 1
    assert (tmp_path / "satstatus.txt").exists() and z["satstatus"]["time"]
    # a recording without a file name writes nothing, and no online query
    q = live.FileSource(path, sz.fs, speed=0)
    r = live.LiveReceiver(q, live.LiveParams(fs=sz.fs, wait_for_search=True,
                                             satstatus_online=True), message=msgs.append)
    assert r.satstatus_path == ""
    r.run()
    assert any("only live with the HackRF" in m and "operator status" in m for m in msgs)


def test_files_move_out_of_the_cache_folder(tmp_path, monkeypatch):
    """macOS emptied ~/Library/Caches when the disk ran full (18 Dec 2026): the
    files now live in a data folder, and the old cache folder is taken over once."""
    import sys
    from gnsslab import appdir, drift, osnma, satstatus, spaceweather
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "cache"))
    monkeypatch.setenv("XDG_DATA_HOME", str(tmp_path / "data"))
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path / "local"))
    monkeypatch.delenv(drift.ENV, raising=False)
    monkeypatch.delenv(osnma.ENV, raising=False)
    old = appdir.old_cache_dir()
    os.makedirs(os.path.join(old, "osnma"))
    with open(os.path.join(old, "ephemerides.json"), "w") as fh:
        fh.write('{"almanacs": {"1": {}}}')
    with open(os.path.join(old, "osnma", "key.xml"), "w") as fh:
        fh.write("k")
    new = appdir.data_dir()
    assert new.startswith(str(tmp_path))
    if not sys.platform.startswith("win"):
        assert new != old and "Caches" not in new and "cache" not in os.path.relpath(new, tmp_path)
    assert open(os.path.join(new, "ephemerides.json")).read() == '{"almanacs": {"1": {}}}'
    assert open(os.path.join(new, "osnma", "key.xml")).read() == "k"
    for p in (drift.default_path(), osnma.default_dir(), satstatus.default_dir(),
              spaceweather.cache_dir()):
        assert p.startswith(new)
    # taken over only once: later changes in the old folder do not come back
    os.remove(os.path.join(new, "osnma", "key.xml"))
    appdir.data_dir()
    assert not os.path.exists(os.path.join(new, "osnma", "key.xml"))


def _l5_receiver(**par):
    """Receiver on the L5 band in real time, without source and signal."""
    from types import SimpleNamespace
    from gnsslab import live
    rx = live.LiveReceiver.__new__(live.LiveReceiver)
    rx.par = live.LiveParams(systems=("e5a", "b2a", "l5"), **par)
    rx.fs, rx.ring = 10e6, SimpleNamespace(end=int(100 * 10e6), begin=0)
    rx.source = SimpleNamespace(blocking=False)
    rx.channels, rx.lost, rx._released, rx._reacq = {}, {}, {}, []
    rx._jump_until, rx._next_release, rx._next_fade, rx.guard = -1.0, 0.0, 0, None
    rx.messages, rx._new, rx._message, rx._last = [], [], None, []
    rx._search_info, rx.search_seen, rx.search_log = None, {}, []
    rx.solutions, rx._ex, rx._long_started = [], None, False
    return rx


def _l5_channels(rx, n_healthy, n_unhealthy, level=37.0, now=None):
    """Channels with 12 s of C/N0; now: level of the last second."""
    from types import SimpleNamespace
    from gnsslab import position as po
    for k, (system, prn) in enumerate([("e5a", p + 1) for p in range(n_healthy)]
                                      + [("l5", p + 1) for p in range(n_unhealthy)]):
        sid, bad = po.sat_id(system, prn), k >= n_healthy
        cn0 = np.full(12000, level + prn)
        if now is not None:
            cn0[-1000:] = now
        v = SimpleNamespace(k=12000, k0=0, bit_boundary=3, data={"cn0": cn0})
        rx.channels[sid] = SimpleNamespace(prn=sid, system=system, flagged=bad, tracker=v,
                                           periods_per_s=1000, eph={"health": int(bad)})


def test_unhealthy_l5_satellites_are_released():
    """30-min live run of 18 Dec 2026: three GPS L5 satellites flagged unhealthy took
    a third of the tracking load; without them gaps were noticed late."""
    from gnsslab import position as po
    l5 = [po.sat_id("l5", p) for p in (1, 2, 3)]
    rx = _l5_receiver()
    _l5_channels(rx, 4, 3)
    rx._release_unhealthy()                          # computing to spare: all stay
    assert len(rx.channels) == 7
    rx._room = lambda: 0                             # at the load limit
    rx._jump_until = 105.0                           # … but a data gap is being bridged
    rx._release_unhealthy()
    assert len(rx.channels) == 7
    rx._jump_until = 90.0
    rx._release_unhealthy()
    rx._release_unhealthy()                          # the load is measured anew first
    assert l5[0] not in rx.channels and len(rx.channels) == 6     # the weakest
    assert rx._released == {l5[0]: 100.0 + rx.par.release_s}
    for _ in range(4):
        rx.ring.end += int(15 * rx.fs)
        rx._release_unhealthy()
    assert len(rx.channels) == rx.par.min_sats + 1   # enough left to notice a gap
    rx = _l5_receiver()
    rx._room, rx.source.blocking = (lambda: 0), True            # a replay keeps everything
    _l5_channels(rx, 4, 3)
    rx._release_unhealthy()
    assert len(rx.channels) == 7


def test_gap_with_few_weak_l5_satellites():
    """Satellites at 34–38 dB-Hz fall to the 25–28 dB-Hz of an empty channel: less
    than the 10 dB of _faded. The common code shift tells a gap from shadowing."""
    from gnsslab import live, position as po
    sids = [po.sat_id("e5a", p) for p in (1, 2, 3, 4)]

    def run(shifts, now=27.0):
        rx = _l5_receiver()
        _l5_channels(rx, 4, 0, level=32.0, now=now)
        gaps = []
        rx._gap_start = lambda t, entries, how: gaps.append(how)
        rx._code_shift = lambda sid, lc: shifts[sids.index(sid)]
        rx._fade_check()
        return gaps

    rx = _l5_receiver()
    _l5_channels(rx, 4, 0, level=32.0, now=27.0)
    c = rx.channels[sids[3]].tracker.data["cn0"]
    assert live._dipped(c, 1000) and not live._faded(c, 1000)
    assert run([2100.2, 2100.5, 2099.9, 2100.0])                  # samples missing
    assert run([-4999.8, 4999.9, 4999.9, -4999.8])                # half a period: wraps
    assert not run([0.2, -0.1, 0.0, 0.1])                         # weak, code in place
    assert not run([None, None, None, None])                      # shadow: no signal
    assert not run([2100.0, 350.0, 1200.0, -800.0])               # no common shift
    assert not run([2100.0] * 4, now=34.0)                        # no dip: not even searched


def test_fast_band_confirms_weak_satellites_with_a_longer_search():
    """A weak satellite (33 dB-Hz) of the 200-ms search is not seen in 40 ms; the longer
    look finds it. Without a signal both find nothing."""
    from types import SimpleNamespace
    from gnsslab import b2b, live
    fs, n = 10e6, 2_500_000
    rng = np.random.default_rng(3)
    t = np.arange(n) / fs
    doppler, shift = 30.0, 4321              # near zero: the code below has no Doppler
    rep = b2b.replicas(30, fs, 10000)[0]
    code = np.roll(np.tile(np.real(rep) / np.sqrt(np.mean(np.abs(rep) ** 2)), 250), shift)
    bits = np.repeat(rng.choice([-1.0, 1.0], 251), 10000)[10000 - shift:][:n]
    noise = (rng.normal(size=n) + 1j * rng.normal(size=n)) / np.sqrt(2)      # power 1 in fs
    sig = np.sqrt(10 ** 3.3 / fs) * code * bits * np.exp(2j * np.pi * doppler * t)
    said = []
    for x, there in ((noise + sig, True), (noise, False)):
        x = x.astype(np.complex64)
        rx = live.LiveReceiver.__new__(live.LiveReceiver)
        rx.fs, rx.report = fs, said.append
        rx._ring = lambda system, x=x: SimpleNamespace(latest=lambda m: (x[-m:], n - m))
        f = {"prn": 30, "system": "b2b", "doppler": 20.0, "cn0": 31.0, "code_start": 0.0}
        assert rx._refresh(f, quiet=True) is None
        g = rx._confirm(f)
        assert (g is not None) == there
        if there:
            off = (g["code_start"] - shift + 5000) % 10000 - 5000
            assert abs(off) < 2 and g["doppler"] == 20.0 and not said
    assert len(said) == 1 and "not confirmed" in said[0]


def test_fast_band_searches_short_first():
    """L5 and E5b band in real time: one short search per system, then the long one
    first for the system with the fewest satellites. A replay keeps both stages in
    one search."""
    from concurrent.futures import ProcessPoolExecutor
    from types import SimpleNamespace
    from gnsslab import live, position as po
    sent = []

    class Pool(ProcessPoolExecutor):
        def __init__(self):                                    # no process needed
            pass

        def submit(self, fn, iq, start, fs, free, stages, n, system, *a):
            sent.append((system, tuple(stages)))
            return SimpleNamespace(done=lambda: True, result=lambda: {
                "system": system, "compute_time": 1.0, "found": []})

    for blocking in (False, True):
        sent.clear()
        rx = _l5_receiver(predict=False)
        rx.par.systems = ("e5b", "b2b")
        rx.source.blocking = blocking
        rx._realtime = lambda: not blocking
        rx._last = []
        rx._search, rx._peaks, rx.searches, rx.next_search = None, None, 0, 0
        rx._next_system, rx._full_noted, rx._searches_of = 0, False, {}
        rx._ring = lambda system: SimpleNamespace(latest=lambda n: (None, 0))
        rx._search_offset = lambda system: (None, "", False)
        rx._ex = Pool()
        rx._executor = lambda rx=rx: rx._ex
        rx._adopt = lambda res: None
        for k in range(4):
            if k == 1:                                          # found by the first search
                _l5_channels(rx, 3, 0)
                rx.channels = {po.sat_id("e5b", i): SimpleNamespace(
                    system="e5b", eph=None) for i in range(1, 4)}
            if k == 3:
                rx.solutions = [None]                           # position reached
            rx.ring.end = max(rx.ring.end, rx.next_search)
            rx._check_search()
        if blocking:
            assert sent[:2] == [("e5b", (20, 200)), ("b2b", (20, 200))]
        else:
            assert sent == [("e5b", (20,)), ("b2b", (20,)), ("b2b", (200,)), ("e5b", (200,))]
    # L5 band: GPS L5 (unhealthy) does not get the first long search
    sent.clear()
    rx.par.systems, rx.source.blocking = ("e5a", "b2a", "l5"), False
    rx.channels = {po.sat_id("e5a", 1): SimpleNamespace(system="e5a", eph=None)}
    rx.searches, rx._long_started = 3, False
    rx.ring.end = max(rx.ring.end, rx.next_search)
    rx._search = None
    rx._check_search()
    assert sent[0][:2] == ("b2a", (200,))


def test_l5_searches_pause_and_skip_released():
    from types import SimpleNamespace
    from gnsslab import live, position as po

    def finished():
        return SimpleNamespace(done=lambda: True, result=lambda: {
            "system": "b2a", "compute_time": 100.0, "found": []})

    for healthy, pause in ((4, 200.0), (3, 0.0)):
        rx = _l5_receiver(predict=False)
        _l5_channels(rx, healthy, 0)
        rx._search, rx._peaks, rx.searches = finished(), None, 3
        rx.next_search, rx._next_system, rx._full_noted = 0, 2, False
        rx._searches_of, rx._adopt = {}, lambda res: None
        rx._long_started = True                  # not the choice after the first round
        rx._released = {po.sat_id("l5", 1): 3700.0, po.sat_id("l5", 2): 50.0}
        rx._ring = lambda system: SimpleNamespace(latest=lambda n: (None, 0))
        rx._search_offset = lambda system: (None, "", False)
        sent = []
        rx._executor = lambda: SimpleNamespace(
            submit=lambda fn, iq, start, fs, free, *a: sent.append(free))
        rx._check_search()
        if pause:
            assert not sent and rx.next_search == rx.ring.end + int(pause * rx.fs)
            rx.ring.end = rx.next_search
            rx._check_search()
        # released satellites are left out until their time is up
        assert len(sent) == 1 and 1 not in sent[0] and 2 in sent[0]


def test_weak_satellite_gets_more_attempts_after_a_gap():
    """Live run of 19 Dec 2026: 3 of 7 satellites at 33–36 dB-Hz missed the single
    40-ms search after a gap, the position was gone for over 3 minutes."""
    from types import SimpleNamespace
    weak, lost = po.sat_id("e5a", 21), po.sat_id("b2a", 31)

    def receiver(found_at):
        rx = _l5_receiver()
        rx._next_system, rx.next_search, calls = 2, rx.ring.end + int(300 * rx.fs), []
        rx._reacq = [{"sid": s, "prn": s % 100, "system": y, "doppler": 1234.0, "eph": {"toe": 1},
                      "eph_source": "signal", "week": 2449} for s, y in ((weak, "e5a"), (lost, "b2a"))]

        def refresh(f, quiet=False, span=250.0, ms=None):
            calls.append((f["system"], rx.ring.end / rx.fs, ms))
            n = sum(1 for c in calls if c[0] == f["system"])
            return {**f, "doppler": 1200.0, "cn0": 34.0} if f["system"] == "e5a" and n == found_at \
                else None

        def start(f, target):
            rx.channels[weak] = SimpleNamespace(doppler=f["doppler"], eph=None)
            return rx.channels[weak]
        rx._refresh, rx._start_channel = refresh, start
        while rx._reacq and rx.ring.end < 120 * rx.fs:
            rx._reacquire()
            rx.ring.end += int(0.05 * rx.fs)
        return rx, calls

    rx, calls = receiver(found_at=3)
    assert rx.channels[weak].doppler == 1234.0 and rx.channels[weak].eph == {"toe": 1}
    tries = [c for c in calls if c[0] == "b2a"]
    assert [ms for _, _, ms in tries] == [ms for _, ms in live.REACQ]      # longer each time
    assert tries[-1][1] - tries[0][1] < 8.0          # within the guard's grace time
    assert any("attempt 3" in m for m in rx.messages)
    # given up: the next search comes at once and looks for its system
    assert sum("left to the search" in m for m in rx.messages) == 1
    assert rx._next_system == 1 and rx.next_search < rx.ring.end + 2 * rx.fs


def test_gap_seen_when_the_estimate_finds_no_signal_at_all(monkeypatch):
    """Live run of 19 Dec 2026, gap at 1775 s: of five satellites one had no C/N0 value
    for 4 s, two read 25 and 27 dB-Hz, two held on. The channel without any value was
    left out, 2 of 5 were too few, and the position ran 10 km off."""
    def run(probe=32.0):                             # the one satellite asked is too weak
        rx = _l5_receiver()
        _l5_channels(rx, 5, 0, level=36.0)
        ch = [lc.tracker.data["cn0"] for lc in rx.channels.values()]
        ch[0][-1000:] = np.nan
        ch[1][-1000:], ch[2][-1000:] = 27.0, 25.0
        for c in ch:
            c[-150:] = np.nan                        # the unfinished block
        gaps = []
        rx._gap_start = lambda t, entries, how: gaps.append(how)
        rx._code_shift = lambda sid, lc: 2383.0
        rx._loss_entry = lambda sid, lc: {"prn": sid % 100, "system": "e5a", "doppler": 0.0}
        rx._refresh = lambda f, **kw: {**f, "cn0": probe}
        rx._fade_check()
        return gaps, ch
    gaps, ch = run()
    assert len(gaps) == 1 and "off their code" in gaps[0]
    assert "faded at once" in run(probe=38.0)[0][0]
    assert live._dipped(ch[0], 1000) and live._faded(ch[0], 1000)
    assert not live._faded(ch[4], 1000) and not live._dipped(ch[4], 1000)   # only unfinished
    monkeypatch.setattr(live, "_recent_cn0", lambda c, p: c[-500:][np.isfinite(c[-500:])])
    assert not run()[0]                              # as before


def test_satellites_given_up_just_before_the_gap_are_searched_too():
    """Live run of 19 Dec 2026, 1475 s: two satellites were declared lost 0.1 s before
    the gap was noticed and left out; one stayed away for the rest of the run."""
    from types import SimpleNamespace
    rx = _l5_receiver()
    _l5_channels(rx, 3, 0)
    rx.jumps, rx.data_gaps = 0, []
    rx.estimator = SimpleNamespace(restart=lambda: None)
    rx._loss_entry = lambda sid, lc: {"sid": sid, "t": 100.0}
    known = next(iter(rx.channels))
    rx._recent_losses = [{"sid": po.sat_id("b2a", 32), "t": 99.9}, {"sid": known, "t": 97.0},
                         {"sid": po.sat_id("e5a", 9), "t": 80.0}]      # long ago: not this gap
    # two HackRFs: after samples that nobody counted their tie has to be confirmed
    unsure = []
    rx.tie, rx._gap_dropped = SimpleNamespace(suspend=lambda: unsure.append(1)), 0
    rx.source = SimpleNamespace(dropped=0)
    rx._gap_start(100.0, [], "test")
    assert unsure == [1]
    assert sorted(x["sid"] for x in rx._reacq) == sorted(
        [po.sat_id("e5a", p) for p in (1, 2, 3)] + [po.sat_id("b2a", 32)])
    assert rx._recent_losses == [] and not rx.channels
    rx.source.dropped = 1000                         # counted: the time goes on unchanged
    rx._gap_start(200.0, [], "test")
    assert unsure == [1]


def test_details_for_the_interface(live_file):
    """Details of tabs 2-5: collected only on request; an error while collecting
    them is reported in the state and does not stop the receiver."""
    from gnsslab import livedetail
    path, sz, _ = live_file
    q = live.FileSource(path, sz.fs, speed=0, duration=14.0)
    r = live.LiveReceiver(q, live.LiveParams(fs=sz.fs, wait_for_search=True, guard=False,
                                             research_every_s=1000))
    z = r.run()
    assert "detail" not in z
    r.detail = (("tracking", "navigation"), None)
    d = r.state()["detail"]
    assert set(d) == {"tracking", "navigation"}
    sid = d["tracking"]["sid"]
    c = d["tracking"]["channels"][0]
    start = next(s for s in sz.sats if s.prn == c["sid"])
    assert len(c["t"]) == len(c["cn0"]) == len(c["doppler"]) > 50
    np.testing.assert_allclose(np.diff(c["t"]), livedetail.STEP_S, rtol=1e-3)
    assert abs(np.nanmedian(c["doppler"]) - sz.measured_doppler(start)) < 15
    assert c["pll"] and c["locked"] > 0.9
    tail = d["tracking"]["track"]                       # the last 3 s, on the bit raster
    v = r.channels[sid].tracker
    assert tail.prn == sid and 2900 <= len(tail) <= 3000
    assert (tail.k0 - v.bit_boundary) % 20 == 0
    assert tail.data["ip"].base is not v.data["ip"]
    msgs = d["navigation"]["channels"][0]["messages"]
    assert msgs and all(m["length"] == 6.0 for m in msgs)
    # a subframe cut off by the end of the window is no error
    assert [m["ok"] for m in msgs if m["ok"] is False] == []
    r.detail = (("no such view",), None)
    assert "KeyError" in r.state()["detail"]["error"]


def _long_job(path):
    open(path, "w").close()
    time.sleep(60)


def test_running_search_does_not_hold_up_the_end(tmp_path):
    """19 Dec 2026: after closing the window the program stayed until the running
    L5 search was done (two minutes). The search process is ended at once."""
    rx = live.LiveReceiver(live.Source(2e6), live.LiveParams(guard=False))
    ex = rx._executor()
    begun = tmp_path / "begun"
    job = ex.submit(_long_job, str(begun))
    end = time.time() + 20
    while not begun.exists() and time.time() < end:
        time.sleep(0.02)
    assert begun.exists()
    process = list(ex._processes.values())[0]
    t = time.time()
    live._end_executor(ex)
    process.join(5)
    assert not process.is_alive() and time.time() - t < 5
    end = time.time() + 5
    while not job.done() and time.time() < end:
        time.sleep(0.02)
    assert job.done()


def test_time_is_shared_after_a_gap():
    """After a data gap one satellite with a time mark gives it to the others: exact to
    the code period, only if code and symbols agree, and never from a calculated mark."""
    from types import SimpleNamespace
    from gnsslab import bcnav2, fnav, live, navigation as nv
    from gnsslab.tracking import MODE_PLL
    f, t0, n = po.maidenhead_square("JN58"), 345600.0, 4000
    sz, _ = po.scenario_from_orbits(f["lat"], f["lon"], 75.0, t0, 1.0, fs=10e6, max_sats=2,
                                    seed=4, e5a=True, b2a=True)
    example = {"e5a": fnav.example_ephemeris, "b2a": bcnav2.example_ephemeris}
    pos = po.lla_to_ecef(f["lat"], f["lon"], 75.0)
    sync = {"e5a": 20, "b2a": 5}

    def receiver(move=0.0):
        rx = _l5_receiver()
        rx.ring.end = int(5 * rx.fs)
        rx.ggto = rx.bgto = None
        rx.solutions = [SimpleNamespace(ecef=pos + [3000.0, 0.0, 0.0], sample=0.0, t_gps=t0)]
        truth = {}
        for s in sz.sats:
            sid = po.sat_id(s.system, s.prn)
            eph = example[s.system](s.prn, nv.toe_for(t0), 2448)
            # satellite time at 1 s and 5 s of the recording: code periods in between
            a, b = (po.signal_time(eph, pos, t0 + t)[0] for t in (1.0, 4.99))
            first = int(np.ceil(a * 1000))
            periods = first + np.arange(n)
            sample = (1.0 + (periods / 1000 - a) * 3.99 / (b - a)) * rx.fs
            if s.system == "b2a":
                sample += move * rx.fs
            data = {"sample": sample, "mode": np.full(n, MODE_PLL), "cn0": np.full(n, 40.0)}
            tr = SimpleNamespace(data=data, k0=700, bit_boundary=-first % sync[s.system])
            lc = live.LiveChannel(SimpleNamespace(SYSTEM=s.system, SYNC_PERIOD=sync[s.system],
                                                  prn=s.prn, track=lambda copy, tr=tr: tr), 0, sid)
            lc.eph = dict(eph)
            rx.channels[sid], truth[sid] = lc, (first - 700) / 1000
        return rx, truth

    def offset(lc):
        return lc.time_mark[1] - lc.time_mark[0] / 1000

    rx, truth = receiver()
    ids = list(rx.channels)
    assert len(ids) == 4
    rx._share_time()                                        # nobody has a time mark
    assert all(lc.time_mark is None for lc in rx.channels.values())
    giver = next(i for i in ids if rx.channels[i].system == "b2a")
    rx.channels[giver].time_mark = (800, truth[giver] + 0.8)
    rx._share_time()
    for i in ids:
        assert abs(offset(rx.channels[i]) - truth[i]) < 1e-6, po.sat_label(i)
    assert any("time taken over" in str(m) for m in rx.messages)
    # a calculated mark gives nothing: the only decoded one is gone
    other = next(i for i in ids if i != giver)
    rx.channels[giver].time_mark = rx.channels[other].time_mark = None
    rx._share_time()
    assert rx.channels[giver].time_mark is None and rx.channels[other].time_mark is None
    # the code does not fit the calculated time: nothing taken over
    rx, truth = receiver(move=0.0004)
    rx.channels[giver].time_mark = (800, truth[giver] + 0.8)
    rx._share_time()
    assert all(rx.channels[i].time_mark is None for i in ids
               if rx.channels[i].system == "e5a")
    # whole ms off: the symbols do not fit
    rx, truth = receiver()
    rx.channels[giver].time_mark = (800, truth[giver] + 0.803)
    rx._share_time()
    assert all(rx.channels[i].time_mark is None for i in ids if i != giver)
    # unhealthy satellites neither give nor take; an old position is not used
    rx, truth = receiver()
    rx.channels[giver].time_mark = (800, truth[giver] + 0.8)
    rx.channels[giver].eph["health"] = 1
    rx._share_time()
    rx.channels[giver].eph["health"] = 0
    rx.solutions[0].sample = -(rx.SHARE_AGE_S + 1) * rx.fs
    rx._share_time()
    assert sum(lc.time_mark is not None for lc in rx.channels.values()) == 1


def test_wall_clock_comparison_ignores_start_and_delays(monkeypatch):
    """Live run of 20 Dec 2026: "signal 0.37 s shorter" 2 s after every start. Only a
    deficit that stays counts."""
    from collections import deque
    from types import SimpleNamespace
    from gnsslab import live

    def run(lag):
        rx = _l5_receiver()
        rx.source = live.HackRFSource.__new__(live.HackRFSource)
        rx.source.blocking, rx.source.dropped = False, 0
        monkeypatch.setattr(live.HackRFSource, "backlog", 0, raising=False)
        rx._wall0, rx._short_seen, rx._lag, rx._dropped_seen = None, 0.0, deque(), 0
        said = []
        rx.report = said.append
        for k in range(1, 300):
            t = 0.1 * k
            rx.ring.end = int(t * rx.fs)
            monkeypatch.setattr(live.time, "time", lambda t=t: 1000.0 + t + lag(t))
            rx._behind()
        return said

    assert not run(lambda t: 0.37 if t > 2.0 else 0.0)              # start of the HackRF
    assert not run(lambda t: 0.5 if 12.0 < t < 14.0 else 0.0)       # a delay, caught up
    lost = run(lambda t: 0.5 if t > 15.0 else 0.0)
    assert len(lost) == 1 and "0.50 s shorter" in lost[0]


def test_other_programs_named_when_behind(monkeypatch):
    """Dropped signal: the log says how much of the computer other programs use."""
    from types import SimpleNamespace
    from gnsslab import live
    ps = " 1 0 0.0\n 10 1 90.0\n 11 10 60.0\n 12 11 50.0\n 20 1 150.0\n 21 20 25.5\n"
    monkeypatch.setattr(live.sys, "platform", "darwin")
    monkeypatch.setattr(live.subprocess, "run", lambda *a, **k: SimpleNamespace(stdout=ps))
    assert live.other_programs(10) == pytest.approx(1.755)       # 11 and 12 are helpers of 10
    monkeypatch.setattr(live.subprocess, "run", lambda *a, **k: SimpleNamespace(stdout="?"))
    assert live.other_programs(10) is None

    rx = _l5_receiver()
    rx.source = SimpleNamespace(blocking=False, dropped=0, backlog=0)
    rx._dropped_seen = 0
    monkeypatch.setattr(live, "other_programs", lambda: 4.21)
    said = []
    rx.report = said.append
    rx._behind()
    assert not said
    for k in (1, 2):                              # twice within a minute: asked once
        rx.source.dropped = k * int(rx.fs)
        rx._behind()
        if rx._others is not None:
            rx._others.join(5)
        rx._behind()
    assert sum("behind real time" in m for m in said) == 2
    assert sum("other programs on this computer use 4.2 of" in m for m in said) == 1


def test_quick_searches_after_the_loss_of_all_satellites():
    """All satellites lost, crystal offset known: GPS first, only satellites whose
    Doppler is known, every 2 s; after two minutes the normal searches again."""
    from types import SimpleNamespace
    from gnsslab import live
    sent = []

    class Pool:
        def submit(self, fn, iq, start, fs, free, stages, n, system, *a):
            sent.append((system, list(free), sorted(a[3]), a[0]))
            return SimpleNamespace(done=lambda: True, result=lambda: {
                "system": system, "compute_time": 1.0, "found": []})

    rx = _l5_receiver()
    rx.par.systems = ("gps", "galileo")
    rx._search, rx._peaks, rx.searches, rx.next_search = None, None, 5, 0
    rx._next_system, rx._full_noted, rx._searches_of = 1, False, {"gps": 3, "galileo": 3}
    rx._ring = lambda system: SimpleNamespace(latest=lambda n: (None, 0))
    rx._executor = lambda: Pool()
    rx._adopt = lambda res: None
    rx._predict = lambda system, free: (free, [], "")
    rx._orbit_dopplers = lambda system, prns: {p: 100.0 * p for p in prns if p <= 6}
    rx.gps_offset_hz = None
    rx._kept_offset = (-150.0, rx.ring.end)
    t0 = rx.ring.end / rx.fs
    while rx.ring.end / rx.fs < t0 + 200:
        k = len(sent)
        rx._check_search()
        if len(sent) > k:
            sent[-1] += (rx.ring.end / rx.fs - t0,)
        rx.ring.end += int(0.5 * rx.fs)
    quick = [x for x in sent if x[4] < 120]
    assert [x[0] for x in quick[:4]] == ["gps", "galileo", "gps", "galileo"]
    assert all(x[1] == x[2] == [1, 2, 3, 4, 5, 6] and x[3] == -150.0 for x in quick)
    assert np.diff([x[4] for x in quick]).max() <= 2.5
    later = [x for x in sent if x[4] >= 121]
    assert later and all(len(x[1]) > 6 for x in later)


def _loaded_receiver(monkeypatch, tmp_path):
    """Live receiver at 100 s with four GPS channels, at the load limit, without work."""
    from types import SimpleNamespace
    from gnsslab import live
    p = str(tmp_path / "z.bin")
    np.zeros(8000, np.int8).tofile(p)
    rx = live.LiveReceiver(live.FileSource(p, 4e6, "int8", speed=1.0), live.LiveParams(guard=False))
    rx.ring.end = int(100 * rx.fs)
    rx.channels = {k: SimpleNamespace(prn=k, system="gps") for k in (1, 2, 3, 4)}
    rx._room, rx.load = (lambda: 0), (lambda: 0.9)
    monkeypatch.setattr(rx, "_refresh", lambda f, **kw: dict(f, ms=kw.get("ms")))
    monkeypatch.setattr(rx, "_start_channel", lambda f, target: rx.channels.update({f["prn"]: f}))
    return rx


def _found(*prns):
    return {"found": [{"prn": p, "system": "gps", "cn0": 30.0 + p, "doppler": 0.0,
                       "code_start": 0.0} for p in prns], "compute_time": 1.0, "system": "gps"}


def test_satellites_refused_for_load_are_taken_later(monkeypatch, tmp_path):
    """Live 25 Dec 2026: four satellites found at 86 % compute load were thrown away."""
    rx = _loaded_receiver(monkeypatch, tmp_path)
    rx._adopt(_found(7, 9))
    assert sorted(rx._refused) == [7, 9] and len(rx.channels) == 4
    rx.ring.end += int(11 * rx.fs)
    rx._take_refused()
    assert len(rx.channels) == 4                     # still no room
    rx._room = lambda: 2
    rx._take_refused()
    assert rx.channels[9]["ms"] == 200 and 7 not in rx.channels     # the strongest
    rx._take_refused()
    assert 7 not in rx.channels                      # the load is measured anew first
    rx.ring.end += int(11 * rx.fs)
    rx._take_refused()
    assert 7 in rx.channels and not rx._refused


def test_refused_satellites_expire(monkeypatch, tmp_path):
    rx = _loaded_receiver(monkeypatch, tmp_path)
    rx._adopt(_found(7))
    rx.ring.end += int(200 * rx.fs)
    rx._room = lambda: 2
    rx._take_refused()
    assert len(rx.channels) == 4 and not rx._refused


def test_search_slows_down_only_when_behind(monkeypatch, tmp_path):
    from types import SimpleNamespace
    from gnsslab import live
    rx = _loaded_receiver(monkeypatch, tmp_path)
    calls = []
    monkeypatch.setattr(live, "_background", lambda on, pid=0: calls.append((on, pid)) or True)
    monkeypatch.setattr(live, "ProcessPoolExecutor", SimpleNamespace)
    rx._ex = SimpleNamespace(_processes={4711: None})
    src = rx.source = SimpleNamespace(backlog=0, dropped=0, blocking=False)
    rx._realtime = lambda: True
    rx._search_speed()
    assert calls == []                               # keeps up: fast cores
    src.backlog = int(1.5 * rx.fs)
    rx._search_speed()
    src.backlog = 0
    rx._search_speed()
    assert calls == [(True, 4711)]                   # at once, and for a while
    rx.ring.end += int((live.SLOW_S + 1) * rx.fs)
    rx._search_speed()
    assert calls == [(True, 4711), (False, 4711)]
    src.dropped = 1000                               # lost samples count as well
    rx._search_speed()
    assert calls[-1] == (True, 4711)


@pytest.mark.skipif(sys.platform != "darwin", reason="macOS only")
def test_another_process_moves_to_the_efficiency_cores_and_back():
    import subprocess
    p = subprocess.Popen(["/bin/sleep", "60"])

    def level():
        return int(subprocess.run(["ps", "-o", "pri=", "-p", str(p.pid)], capture_output=True,
                                  text=True).stdout)
    try:
        before = level()
        assert live._background(True, p.pid) and level() < 10 < before
        assert live._background(False, p.pid) and level() == before
    finally:
        p.kill()
        p.wait()


def _own_level():
    import subprocess
    return int(subprocess.run(["ps", "-o", "pri=", "-p", str(os.getpid())], capture_output=True,
                              text=True).stdout)


@pytest.mark.skipif(sys.platform != "darwin", reason="macOS only")
def test_search_process_at_the_priority_of_a_window():
    """Before programs that compute in the background (31 to 37), behind the tracking (97);
    after a stay on the efficiency cores the same again."""
    import multiprocessing as mp
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(1, mp_context=mp.get_context("spawn"),
                             initializer=live._search_process) as ex:
        before = ex.submit(_own_level).result()
        assert 40 < before < 64
        pid, = ex._processes
        assert live._background(True, pid) and ex.submit(_own_level).result() < 10
        assert live._background(False, pid) and ex.submit(_own_level).result() == before
