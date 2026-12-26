"""Tab "Aircraft" (stage 20) with a synthetic file."""
import os
import time

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PySide6")
from PySide6 import QtCore, QtWidgets      # noqa: E402

from gnsslab import gui, gui_aircraft, hackrf, modes      # noqa: E402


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
