"""Stage 20: own reception of aircraft (Mode S / ADS-B, 1090 MHz) – synthetic signals as files only."""
import json
import stat
import sys
import threading
import time

import numpy as np
import pytest

from gnsslab import adsb, live, modes as ms


def _me(hexa):
    return ms.decode_me(ms.to_bits(hexa)[32:88])


def test_real_messages():
    """Messages with known content from the literature (J. Sun, The 1090 Megahertz Riddle)."""
    for h in ("8D4840D6202CC371C32CE0576098", "8D40621D58C382D690C8AC2863A7",
              "8D485020994409940838175B284F", "8DA05F219B06B6AF189400CBC33F"):
        b = ms.to_bits(h)
        assert ms.crc(b) == 0 and ms.to_hex(b) == h
        b[40] ^= 1
        assert ms.crc(b) == ms.SYNDROMES[40]
    assert _me("8D4840D6202CC371C32CE0576098")["flight"] == "KLM1023"
    v = _me("8D485020994409940838175B284F")
    assert v["gs"] == pytest.approx(159.2, abs=0.1) and v["track"] == pytest.approx(182.88, abs=0.01)
    assert v["vert_rate"] == -832
    v = _me("8DA05F219B06B6AF189400CBC33F")
    assert v["tas"] == 375 and v["heading"] == pytest.approx(243.98, abs=0.01)
    assert v["vert_rate"] == -2304


def test_position_from_two_messages():
    even, odd = _me("8D40621D58C382D690C8AC2863A7"), _me("8D40621D58C386435CC412692AD6")
    assert even["odd"] == 0 and odd["odd"] == 1 and even["alt_baro"] == 38000
    lat, lon = ms.cpr_global(even["cpr"], odd["cpr"], False)
    assert lat == pytest.approx(52.2572, abs=1e-4) and lon == pytest.approx(3.9194, abs=1e-4)
    assert ms.cpr_local(*even["cpr"], 0, (52.0, 4.5)) == pytest.approx((lat, lon), abs=1e-9)


@pytest.mark.parametrize("lat, lon", [(0.01, 0.01), (51.5, 7.5), (-33.9, 151.2), (64.1, -21.9),
                                      (-54.8, -68.3), (10.0, 179.999), (85.0, 100.0)])
def test_cpr_everywhere(lat, lon):
    e, o = ms.cpr_encode(lat, lon, 0), ms.cpr_encode(lat, lon, 1)
    for last in (False, True):
        a, b = ms.cpr_global(e, o, last)
        assert abs(a - lat) < 1e-4 and abs((b - lon + 180) % 360 - 180) < 1e-3
    assert ms.cpr_nl(0) == 59 and ms.cpr_nl(87) == 2 and ms.cpr_nl(89) == 1
    y, x = ms.cpr_encode(lat, lon, 0, surface=True)
    a, b = ms.cpr_local(y, x, 0, (lat + 0.1, lon), surface=True)
    assert abs(a - lat) < 1e-4 and abs((b - lon + 180) % 360 - 180) < 1e-3


def test_altitude_and_squawk():
    def bits(v, n):
        return np.array([v >> (n - 1 - i) & 1 for i in range(n)], dtype=np.uint8)
    assert ms.altitude(bits(0b110000111000, 12)) == 38000
    assert ms.altitude(np.zeros(12, np.uint8)) is None
    # every code of the old altimeters occurs once, in steps of 100 ft
    known = sorted(a for v in range(1 << 13) if not v & 0x50
                   and (a := ms.altitude(bits(v, 13))) is not None)
    assert known == list(range(-1200, 126800, 100))
    assert ms.squawk(bits(0b0101010101010, 13)) == "7700"
    assert ms.squawk(bits(0b1000000000001, 13)) == "0014"


def _receive(tmp_path, flights, seconds, ref=None, seed=3):
    path = str(tmp_path / "air.bin")
    ms.synth_file(path, flights, seconds, seed=seed)
    rx = ms.Receiver(live.FileSource(path, ms.FS, speed=0), ref)
    rx.run(threading.Event())
    return rx


def test_flights_from_samples(tmp_path):
    """The whole way: call sign, position, course, height and quality of every aircraft."""
    ref = (50.0, 10.0)
    flights = ms.example_flights(*ref, n=8)
    rx = _receive(tmp_path, flights, 12.0, ref)
    sent = ms.schedule(flights, 12.0, seed=3)
    assert set(rx.aircraft.all) == {f.icao for f in flights}
    assert len(rx.log) > 0.9 * len(sent) and rx.aircraft.messages <= len(sent)
    bits = {m.tobytes() for _, _, m in sent}
    assert all(m.bits.tobytes() in bits for m in rx.log)             # nothing invented
    for f in flights:
        a = rx.aircraft.all[f.icao]
        lat, lon, alt = f.at(a.seen_pos)
        assert ms.distance_km(a.lat, a.lon, lat, lon) < 0.05
        assert a.flight == f.flight and abs(a.alt_baro - alt) <= 40
        assert abs(a.gs - f.gs_kt) < 1.5 and abs((a.track - f.track + 180) % 360 - 180) < 0.5
        assert abs(a.vert_rate - f.vert_rate) < 1 and (a.nic, a.nac_p, a.sil) == (8, 9, 3)
        d, az = rx.aircraft.distance_bearing(a)
        assert 10 < d < 205 and 0 <= az < 360


def test_weak_signals_and_noise(tmp_path):
    """At 10 dB many messages come through; noise alone gives none."""
    f = ms.Flight(0xF000AA, "WEAK1", 50.2, 10.2, snr_db=10.0)
    rx = _receive(tmp_path, [f], 20.0)
    n = len(ms.schedule([f], 20.0, seed=3))
    print(f"10 dB: {len(rx.log)} of {n}")
    assert len(rx.log) > 0.5 * n and set(rx.aircraft.all) == {f.icao}
    assert not _receive(tmp_path, [], 20.0).log


def test_replies_only_from_known_aircraft():
    """DF 4 carries its address in the CRC: any noise gives one. Counted only if it is known."""
    icao, noise = 0xF00001, 0.001
    b = np.zeros(56, dtype=np.uint8)
    ms._put(b, 1, 5, 4)
    b[19:32] = [1, 1, 0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0]               # 38000 ft
    ms._put(b, 33, 24, int(ms.crc(b)) ^ icao)
    g = np.random.default_rng(1)
    x = noise * (g.standard_normal(8000) + 1j * g.standard_normal(8000))
    x[5000:5000 + 258] += ms.waveform(b)
    d = ms.Demodulator()
    assert not d.feed(x)
    y = x.copy()
    w = ms.waveform(ms.squitter(icao, ms.me_ident("ABC")))
    y[1000:1000 + w.size] += w
    d = ms.Demodulator()
    found = d.feed(y)
    assert [m.df for m in found] == [17]
    found = d.feed(x)
    assert [m.df for m in found] == [4]
    a = ms.Aircrafts()
    assert a.add(found[0]).alt_baro == 38000


def test_blocks_of_any_size():
    f = ms.example_flights(50.0, 10.0, n=3)
    x = np.concatenate(list(ms.synth(f, 1.0)))
    one = [(m.t, m.hex) for m in ms.Demodulator().feed(np.concatenate([x, np.zeros(1000)]))]
    d, many, k = ms.Demodulator(), [], 0
    g = np.random.default_rng(2)
    y = np.concatenate([x, np.zeros(1000)])
    while k < y.size:
        n = int(g.integers(1, 30000))
        many += d.feed(y[k:k + n], k)
        k += n
    assert one and [(m.t, m.hex) for m in many] == one


def test_impossible_positions():
    a = ms.Aircrafts(ref=(50.0, 10.0))
    t = 0.0

    def send(lat, lon, odd):
        nonlocal t
        t += 0.5
        return a.add(ms.Message(t, ms.squitter(1, ms.me_position(lat, lon, 30000, odd)), 17, 1))
    send(50.5, 10.5, 0)
    x = send(50.5, 10.5, 1)
    assert x.lat == pytest.approx(50.5, abs=1e-3)
    send(50.9, 10.5, 0)                                  # 44 km in half a second
    assert x.lat == pytest.approx(50.5, abs=1e-3)
    for k in range(8):                                   # but it stays there: believed in the end
        send(50.9, 10.5, k % 2)
    assert x.lat == pytest.approx(50.9, abs=1e-3)
    far = ms.Aircrafts(ref=(0.0, 0.0))
    for k in range(4):
        far.add(ms.Message(k, ms.squitter(1, ms.me_position(50.5, 10.5, 30000, k % 2)), 17, 1))
    assert far.all[1].lat is None


def test_guard_can_use_it(tmp_path):
    """The list in the format of the online networks: aircraft without good GNSS are counted."""
    flights = ms.example_flights(50.0, 10.0, n=8)
    for f in flights[:3]:
        f.tc, f.nac_p = 18, 0
    rx = _receive(tmp_path, flights, 8.0, (50.0, 10.0))
    data = rx.aircraft.readsb(rx.now, clock=1.8e9)
    z = adsb.Watch().assess(data)
    assert z.n_adsb == 8 and len(z.degraded) == 3 and z.jam_level == 2
    assert sorted(a.hex for a in z.degraded) == [f"{f.icao:06x}" for f in flights[:3]]


def test_forgotten_after_a_minute():
    a = ms.Aircrafts()
    a.add(ms.Message(5.0, ms.squitter(7, ms.me_ident("ABC")), 17, 7))
    assert len(a.current(60.0)) == 1 and not a.current(70.0)


def test_command(tmp_path, capsys):
    from gnsslab import cli
    path, out = str(tmp_path / "air.bin"), tmp_path / "air.json"
    assert not cli.main(["aircraft", "--synth", path, "--duration", "6", "--place", "50,10"])
    assert not cli.main(["aircraft", path, "--speed", "0", "--place", "50,10", "--json", str(out)])
    text = capsys.readouterr().out
    assert "TEST01" in text and " km" in text
    z = json.loads(out.read_text())
    assert len(adsb.parse(z)[1]) == 8


@pytest.mark.skipif(sys.platform.startswith("win"), reason="stand-in script needs a Unix shebang")
def test_live_with_a_stand_in_for_the_hackrf(tmp_path):
    """The way of the samples as in a live run: own reading process, in real time."""
    path = str(tmp_path / "air.bin")
    flights = ms.example_flights(50.0, 10.0, n=5)
    ms.synth_file(path, flights, 6.0)
    prog = tmp_path / "hackrf_transfer"
    prog.write_text(f"""#!{sys.executable}
# Stand-in for hackrf_transfer: plays a file of 4 MS/s in real time. Transmits nothing.
import sys, time
assert "-t" not in sys.argv and sys.argv[sys.argv.index("-f") + 1] == "1090000000"
assert sys.argv[sys.argv.index("-p") + 1] == "0"
t0 = time.perf_counter()
with open({path!r}, "rb") as f:
    n = 0
    while block := f.read(80000):
        time.sleep(max(0, t0 + n * 0.01 - time.perf_counter()))
        sys.stdout.buffer.write(block)
        sys.stdout.buffer.flush()
        n += 1
""")
    prog.chmod(prog.stat().st_mode | stat.S_IXUSR)
    states = []
    rx = ms.Receiver(live.HackRFSource(ms.record_params(), program=str(prog)), (50.0, 10.0))
    rx.run(threading.Event(), states.append, interval=0.5, duration=5.5)
    z = states[-1]
    assert z["finished"] and not z["error"] and z["dropped_s"] == 0 and len(states) > 5
    assert {a["hex"] for a in z["aircraft"]} == {f"{f.icao:06x}" for f in flights}
    assert all("en" in a and a["distance"] for a in z["aircraft"])


def test_constant_of_the_hackrf(tmp_path):
    """A constant offset of the samples does not hide weak aircraft."""
    f = ms.Flight(0xF000AA, "WEAK1", 50.2, 10.2, snr_db=12.0)
    x = np.concatenate(list(ms.synth([f], 5.0)))
    n = []
    for c in (0.0, 0.1 - 0.05j):
        y = x + c
        v = np.rint(np.stack([y.real, y.imag], axis=1) * 127).astype(np.int8)
        path = tmp_path / "dc.bin"
        path.write_bytes(v.tobytes())
        rx = ms.Receiver(live.FileSource(str(path), ms.FS, speed=0))
        rx.run(threading.Event())
        n.append(rx.aircraft.messages)
    assert n[0] > 15 and abs(n[0] - n[1]) <= 2


def test_aircraft_that_lost_its_gnss():
    """Jamming often ends the positions altogether: the aircraft says so and is counted as lost."""
    flights = ms.example_flights(50.0, 10.0, n=8)
    for f in flights[:3]:
        f.lost_s = 10.0
    a = ms.Aircrafts((50.0, 10.0))
    level = {}
    for t, f, bits in ms.schedule(flights, 40.0):
        a.add(ms.Message(t, bits, 17, f.icao))
        level[int(t)] = adsb.Watch().assess(a.readsb(t, 1.8e9 + t)) if int(t) not in level else level[int(t)]
    assert not level[9].lost and not level[13].lost
    assert {x.hex for x in level[39].lost} == {f"{f.icao:06x}" for f in flights[:3]}
    assert level[39].jam_level == 2 and level[39].spoof_level == 0
    # positions again: good again
    f = flights[0]
    for k in range(3):
        x = a.add(ms.Message(40 + k, ms.squitter(f.icao, ms.me_position(*f.at(40 + k), k % 2)), 17, f.icao))
    assert not a.lost(x, 43.0)


def test_guard_with_both_sources():
    """Online data and own reception: the more serious one counts, a source that ended does not."""
    from gnsslab.guard import Guard
    now = 1.8e9
    g = Guard(4e6)
    g.par.hold_s = 0.0
    online = adsb.Watch().assess(adsb.example_answer(now, 50.0, 10.0, n=20, degraded=0))
    own = adsb.Watch(source="own reception").assess(adsb.example_answer(now, 50.0, 10.0, n=20, degraded=10))
    g.aircraft(10.0, online)
    assert g.p["aircraft"].level == 0
    g.aircraft(20.0, own)
    g.aircraft(30.0, online)
    assert g.p["aircraft"].level == 2 and "own reception" in g.p["aircraft"].text
    assert g.traffic_light()["level"] == 1               # the region alone: suspicious at most
    g.aircraft_ended(40.0, "own reception")
    assert g.p["aircraft"].level == 0
    assert own.as_dict(50.0, 10.0)["credit"] == "own reception"


def test_own_process_and_live_receiver(tmp_path):
    """Reception in a process of its own; the live receiver hands it to the guard without a position."""
    flights = ms.example_flights(50.0, 10.0, n=8)
    for f in flights[:4]:
        f.tc, f.nac_p = 18, 0
    path = str(tmp_path / "air.bin")
    ms.synth_file(path, flights, 12.0)
    quiet = str(tmp_path / "quiet.bin")
    g = np.random.default_rng(1)
    g.integers(-20, 20, int(2 * 2e6 * 16), dtype=np.int8).tofile(quiet)
    own = ms.Reception(live.FileSource(path, ms.FS, speed=1.0), (50.0, 10.0))
    lines = []
    rx = live.LiveReceiver(live.FileSource(quiet, 2e6, speed=1.0),
                           live.LiveParams(fs=2e6, spaceweather=False, cache=None, systems=("gps",)),
                           message=lines.append)
    rx.OWN_AIRCRAFT_S = 1.0
    rx.own_aircraft = lambda: own.data
    own.start()
    try:
        z = rx.run()
    finally:
        own.stop()
        own.wait()
    assert not own.running and not own.proc.is_alive() and own.error is None
    assert not rx.solutions and z["aircraft"]["n_adsb"] == 8 and z["aircraft"]["jam_level"] == 2
    check = {c["key"]: c for c in z["guard"]["checks"]}["aircraft"]
    assert check["active"] and rx.guard.p["aircraft"].max_level == 2
    assert any("own reception): 8 aircraft" in x for x in lines), lines
    assert any("own reception): ended" in x for x in lines)


def test_process_stopped_or_killed(tmp_path):
    path = str(tmp_path / "air.bin")
    ms.synth_file(path, [], 60.0)
    for kill in (False, True):
        own = ms.Reception(live.FileSource(path, ms.FS, speed=1.0))
        own.start()
        t = time.time()
        while own.data is None and time.time() - t < 20:
            time.sleep(0.05)
        assert own.running and own.state["t"] > 0
        own.proc.kill() if kill else own.stop()
        own.wait()
        assert not own.running and own.data is None and bool(own.error) == kill


def test_live_command_with_aircraft(tmp_path, capsys):
    from gnsslab import cli
    path, quiet = str(tmp_path / "air.bin"), str(tmp_path / "quiet.bin")
    ms.synth_file(path, ms.example_flights(50.0, 10.0, n=6), 14.0)
    np.random.default_rng(1).integers(-20, 20, int(2 * 2e6 * 13), dtype=np.int8).tofile(quiet)
    cli.main(["live", "--file", quiet, "--fs", "2M", "--speed", "1", "--aircraft-file", path,
              "--no-spaceweather"])
    text = capsys.readouterr().out
    assert "aircraft (own reception): 6 aircraft" in text
    assert "Aircraft GNSS (ADS-B): normal" in text and "6 aircraft at the end" in text


def test_reach_by_direction():
    a = ms.Aircrafts(ref=(50.0, 10.0))
    for i, (lat, lon) in enumerate(((50.9, 10.01), (50.0, 11.0), (50.5, 10.01))):
        for k in range(3):
            a.add(ms.Message(k, ms.squitter(i + 1, ms.me_position(lat, lon, 30000, k % 2)), 17, i + 1))
    assert a.reach[0] == pytest.approx(100, abs=1) and a.reach[8] == pytest.approx(71.5, abs=1)
    assert (a.reach > 0).sum() == 2 and a.range_km == a.reach.max()


@pytest.mark.parametrize("overlap", [False, True])
def test_unreadable_messages_are_counted(overlap):
    """Clear messages all read: none unreadable. Two equally strong ones at once: counted."""
    g = np.random.default_rng(5)
    n = 40
    x = 0.003 * (g.standard_normal(n * 4000) + 1j * g.standard_normal(n * 4000))
    for k in range(n):
        w = ms.waveform(ms.squitter(0xF00001, ms.me_ident(f"A{k:03d}")), g.uniform())
        x[k * 4000 + 500:][:w.size] += 0.3 * w
        if overlap and k % 2:
            w = ms.waveform(ms.squitter(0xF00002, ms.me_position(50, 10, 30000, k % 2)), g.uniform())
            x[k * 4000 + 500 + 240:][:w.size] += 0.3 * w * np.exp(1j * g.uniform(0, 6))
    d = ms.Demodulator()
    m = [y for a in range(0, x.size, 7000) for y in d.feed(x[a:a + 7000])]
    print(d.good, d.unreadable)
    assert d.good == sum(y.df == 17 for y in m)
    if overlap:
        # the 20 single ones are read; of each pair the first is read or counted
        assert d.good >= 20 and d.unreadable >= 5 and n <= d.good + d.unreadable <= n + 20
    else:
        assert (d.good, d.unreadable) == (n, 0)


def test_comparison_with_the_online_network():
    ref = (50.0, 10.0)
    flights = ms.example_flights(*ref, n=6)
    a, t0 = ms.Aircrafts(ref), 1.8e9
    for t, f, bits in ms.schedule(flights[:4], 20.0):
        a.add(ms.Message(t, bits, 17, f.icao))

    def net(f, t, age, **kw):                            # as the network saw it `age` s before t
        lat, lon, alt = f.at(t - age)
        return {"hex": f"{f.icao:06x}", "type": "adsb_icao", "flight": f.flight, "lat": lat, "lon": lon,
                "alt_geom": alt, "gs": f.gs_kt, "track": f.track, "seen_pos": age, **kw}
    online = {"now": (t0 + 12.0) * 1000, "ac": [net(f, 12.0, 3.0) for f in flights] + [
        net(flights[0], 12.0, 3.0, hex="aaaaaa", type="mlat"),              # not its own position
        net(flights[0], 12.0, 3.0, hex="bbbbbb", lat=54.0, alt_geom=3000),  # below the horizon
        net(flights[0], 12.0, 50.0, hex="cccccc")]}                         # old
    c = ms.compare(a.readsb(20.0, t0 + 20.0), online, ref, t0 + 20.0)
    assert (c["heard"], c["n"]) == (4, 6) and len(c["offsets_km"]) == 4 and max(c["offsets_km"]) < 0.15
    for m, f in zip(c["missing"], flights[4:]):
        assert m["flight"] == f.flight and ms.distance_km(m["lat"], m["lon"], *f.at(20.0)[:2]) < 0.15


def test_paths_as_kml(tmp_path, capsys):
    from xml.etree import ElementTree
    from gnsslab import cli
    path, out = str(tmp_path / "a.bin"), tmp_path / "a.kml"
    assert not cli.main(["aircraft", "--synth", path, "--duration", "12", "--place", "50,10", "--count", "5"])
    assert not cli.main(["aircraft", path, "--speed", "0", "--place", "50,10", "--kml", str(out)])
    assert "Paths of 5 aircraft saved" in capsys.readouterr().out
    ns = "{http://www.opengis.net/kml/2.2}"
    lines = list(ElementTree.parse(out).iter(ns + "LineString"))
    flights = ms.example_flights(50.0, 10.0, n=5)
    assert len(lines) == 5
    for e, f in zip(lines, flights):
        p = [[float(v) for v in x.split(",")] for x in e.find(ns + "coordinates").text.split()]
        assert len(p) >= 2
        for lon, lat, h in p:
            assert min(ms.distance_km(lat, lon, *f.at(t)[:2]) for t in np.arange(0, 12.1, 0.2)) < 0.1
            assert abs(h - f.at(6.0)[2] * ms.FT) < 60


def test_paths_split_where_nothing_was_heard():
    k = ms.Tracks()
    for t in (0, 1, 5, 10, 200, 205):
        k.add({"now": 1.8e9 + t, "aircraft": [{"hex": "abcdef", "flight": "A<B", "lat": 50 + t / 1000,
                                               "lon": 10.0, "alt_baro": 1000, "seen_pos": 0.0},
                                              {"hex": "000001", "seen": 1.0}]})
    s = k.kml()
    assert len(k) == 1 and len(k.all["abcdef"]["points"]) == 5        # one every 4 s at most
    assert s.count("<LineString>") == 2 and "A&lt;B" in s and "305" in s
