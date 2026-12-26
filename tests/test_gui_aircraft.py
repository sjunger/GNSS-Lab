"""Tab "Aircraft" (stage 20) with a synthetic file."""
import os
import sys
import time

import numpy as np
import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PySide6")
from PySide6 import QtCore, QtWidgets      # noqa: E402

from gnsslab import gui, gui_aircraft, hackrf, live, modes      # noqa: E402


@pytest.fixture()
def window(tmp_path):
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = gui.MainWindow(QtCore.QSettings(str(tmp_path / "s.ini"), QtCore.QSettings.IniFormat))
    w.show()
    yield app, w
    w.close()


def _until(app, cond, seconds=20.0):
    t = time.time()
    while not cond() and time.time() - t < seconds:
        app.processEvents()
        time.sleep(0.01)
    return cond()


def test_map_and_table(window, tmp_path):
    app, w = window
    t = w.aircraft_tab
    w.tabs.setCurrentWidget(t)
    flights = modes.example_flights(50.0, 10.0, n=6)
    flights[1].tc, flights[1].nac_p = 18, 0
    path = str(tmp_path / "air.bin")
    modes.synth_file(path, flights, 7.0)
    w.file.setText(path)
    w.fs.setValue(4.0)
    t.source.setCurrentIndex(1)
    t.place.setText("50, 10")
    t.button.click()
    assert t.button.text() == "Stop" and not t.source.isEnabled()
    assert _until(app, lambda: t.worker is None) and t.button.text() == "Start"
    assert t.table.rowCount() == 6 and "6 with position" in t.text.text()
    names = {t.table.item(i, 0).text() for i in range(6)}
    assert names == {f.flight for f in flights}
    d = [float(t.table.item(i, 6).text().split()[0]) for i in range(6)]
    assert d == sorted(d)
    assert sum(a["degraded"] for a in t.last["aircraft"]) == 1
    t.table.selectRow(2)
    assert t.chosen == t.table.item(2, 1).text()
    assert w.settings.value("aircraft/place") == "50, 10"


def test_stopped_when_the_window_closes(window, tmp_path):
    app, w = window
    t = w.aircraft_tab
    path = str(tmp_path / "air.bin")
    modes.synth_file(path, [], 30.0)
    w.file.setText(path)
    t.source.setCurrentIndex(1)
    t.button.click()
    rx = t.worker
    assert _until(app, lambda: t.last is not None, 10.0)
    w.close()
    assert rx.isFinished()


def test_which_hackrf(window, monkeypatch):
    t = window[1].aircraft_tab
    monkeypatch.setattr(hackrf, "serials", lambda program=None: ["00aa11111111", "00bb22222222"])
    with pytest.raises(ValueError, match="Several HackRFs"):
        t._serial()
    t.serial.setText("22222222")
    assert t._serial() == "00bb22222222"
    assert not t.power.isChecked()                       # no supply through the cable unless asked for


def test_symbols():
    a = gui_aircraft.arrow(90).boundingRect()
    assert abs(a.right() - 0.6) < 1e-6                   # points to the east
    assert gui_aircraft.altitude_color(None).name() == "#8a8f94"


def test_hackrf_of_the_other_tabs(window, monkeypatch):
    """While tab 7 receives with one HackRF, tabs 1 and 6 take another one, and its aircraft go to the
    guard."""
    from types import SimpleNamespace
    w = window[1]
    t = w.aircraft_tab
    monkeypatch.setattr(hackrf, "serials", lambda program=None: ["00aa11111111", "00bb22222222"])
    assert w.other_hackrf() is None and w.record_tab.record_params().serial is None and t.own_data() is None
    t.worker, t.live = SimpleNamespace(rx=SimpleNamespace(serial="00aa11111111", data={"aircraft": []})), True
    assert w.record_tab.record_params().serial == "00bb22222222" and t.own_data() == {"aircraft": []}
    monkeypatch.setattr(hackrf, "serials", lambda program=None: ["00aa11111111"])
    with pytest.raises(ValueError, match="only connected"):
        w.other_hackrf()
    t.live = False                                       # a replay needs no HackRF
    assert w.other_hackrf() is None and t.own_data() is None
    t.worker = None


STAND_IN = """#!{python}
# Stand-in for hackrf_transfer: plays a file in real time, another one at 1090 MHz. Transmits nothing.
import sys, time
assert "-t" not in sys.argv
opt = lambda k: sys.argv[sys.argv.index(k) + 1]
air = opt("-f") == "1090000000"
assert opt("-d") == ("00aa11111111" if air else "00bb22222222")
rate = 2 * int(opt("-s"))
t0 = time.perf_counter()
with open({air!r} if air else {gnss!r}, "rb") as f:
    n = 0
    while block := f.read(rate // 50):
        time.sleep(max(0, t0 + n * 0.02 - time.perf_counter()))
        sys.stdout.buffer.write(block)
        sys.stdout.buffer.flush()
        n += 1
"""


@pytest.mark.skipif(sys.platform.startswith("win"), reason="stand-in script needs a Unix shebang")
def test_both_tabs_at_once(window, tmp_path, monkeypatch):
    """Aircraft in tab 7 and GNSS in tab 6, each with a HackRF of its own (stand-ins): the guard
    gets the aircraft."""
    app, w = window
    flights = modes.example_flights(50.0, 10.0, n=7)
    air, gnss = str(tmp_path / "air.bin"), str(tmp_path / "gnss.bin")
    modes.synth_file(air, flights, 25.0)
    np.random.default_rng(1).integers(-20, 20, int(2 * 4e6 * 14), dtype=np.int8).tofile(gnss)
    prog = tmp_path / "hackrf_transfer"
    prog.write_text(STAND_IN.format(python=sys.executable, air=air, gnss=gnss))
    prog.chmod(0o755)
    monkeypatch.setattr(hackrf, "find_program", lambda *a: str(prog))
    monkeypatch.setattr(hackrf, "serials", lambda program=None: ["00aa11111111", "00bb22222222"])
    monkeypatch.setattr(live.satstatus, "default_dir", lambda: str(tmp_path))
    monkeypatch.setattr(live, "default_cache_path", lambda: None)
    w.fs.setValue(4.0)
    t, lt = w.aircraft_tab, w.live_tab
    t.source.setCurrentIndex(0)
    t.serial.setText("11111111")
    w.file.setText(gnss)
    t.capture.setChecked(True)
    t.button.click()
    assert t.worker is not None
    lt.source.setCurrentIndex(0)
    lt.start()
    assert lt.worker is not None and lt.worker.rx.source.par.serial == "00bb22222222"
    rx = lt.worker.rx
    assert _until(app, lambda: rx.guard.p["aircraft"].active, 30.0)
    assert _until(app, lambda: "handed to the guard" in t.text.text(), 10.0)
    assert _until(app, lambda: lt.last_state and lt.last_state.get("aircraft"), 5.0)
    lt.stop()
    t.stop()
    assert _until(app, lambda: lt.worker is None and t.worker is None, 20.0)
    assert t.save.isEnabled() and len(t.tracks) >= 6         # still there after the end
    kml = tmp_path / "paths.kml"
    monkeypatch.setattr(QtWidgets.QFileDialog, "getSaveFileName", lambda *a, **k: (str(kml), ""))
    t.save.click()
    assert kml.read_text(encoding="utf-8").count("<Placemark>") == len(t.tracks)
    assert t.last["dropped_s"] == 0 and len(t.last["aircraft"]) == 7 and not t.last["error"]
    cap = list(tmp_path.glob("aircraft_*.bin"))              # the samples are kept as well, once
    assert len(cap) == 1 and cap[0].stat().st_size > 8e6 * 5 and not t.capture.isChecked()
    with open(air, "rb") as a, open(cap[0], "rb") as b:
        assert a.read(10 ** 6) == b.read(10 ** 6)


def test_online_comparison(window, monkeypatch):
    """Switched on, it asks with the rounded place only; the missing aircraft are shown."""
    from types import SimpleNamespace
    from gnsslab import adsb
    app, w = window
    t = w.aircraft_tab
    asked = []

    def fetch(lat, lon, radius_nm=adsb.DEFAULT_RADIUS_NM, source="adsb.lol", timeout=20.0,
              step=adsb.ROUND_DEG):
        asked.append(adsb.query_url(lat, lon, radius_nm, source, step))
        return adsb.example_answer(time.time(), 50.0, 10.0, n=12)
    monkeypatch.setattr(adsb, "fetch", fetch)
    assert not t.compare.isChecked()                     # off unless wanted
    a = modes.Aircrafts((50.12, 10.17))
    t.worker, t.live, t.ref = SimpleNamespace(rx=SimpleNamespace(
        serial="1", data=a.readsb(0.0))), True, None
    t.compare.setChecked(True)
    assert t.online is None                              # without a place nothing is asked
    t.compare.setChecked(False)
    t.ref = (50.12, 10.17)
    t.compare.setChecked(True)
    assert _until(app, lambda: t.online.data is not None, 5.0)
    assert "/50/10/" in asked[0] and len(asked) == 1
    c, text = t._compared()
    assert c["heard"] == 0 and c["n"] == len(c["missing"]) > 5 and "0 of" in text and "ODbL" in text
    thread = t.online
    t.worker = None
    t._compare()                                         # reception ended: no more queries
    thread.join(5.0)
    assert t.online is None and not thread.is_alive()


def test_ring_labels_of_a_small_radar(window):
    app, w = window
    hp = gui._radar_plot("x")
    hp.show()
    for size, n in ((600, 4), (150, None), (60, 1)):
        hp.resize(size, size)
        app.processEvents()
        gui._radar(hp, np.array([[3.0, 4.0, 0.0]]), np.zeros(1))
        shown = [lab for lab in hp.ring_labels if lab.isVisible()]
        assert hp.ring_labels[-1] in shown and (n is None or len(shown) == n)
    hp.resize(600, 600)                                  # larger again: all of them
    app.processEvents()
    assert all(lab.isVisible() for lab in hp.ring_labels)
