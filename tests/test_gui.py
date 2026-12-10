"""Smoke test of the Qt user interface (invisible, offscreen) with a synthetic recording."""

import os
import time

import pytest

pytest.importorskip("PySide6")
pytest.importorskip("pyqtgraph")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6 import QtWidgets  # noqa: E402

from gnsslab.signalgen import SatSignal, Scenario, generate_file  # noqa: E402


@pytest.fixture(scope="module")
def app():
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def _wait(app, w, max_s=120):
    t = time.time()
    while w.workers and time.time() - t < max_s:
        app.processEvents()
        time.sleep(0.01)
    for _ in range(10):
        app.processEvents()
    assert not w.workers, "background job hangs"


def test_gui_all_tabs(app, tmp_path):
    from gnsslab.gui import MainWindow
    path = str(tmp_path / "syn.bin")
    sz = Scenario(fs=4e6, ppm=1.0, seed=3, sats=[
        SatSignal(prn=4, doppler=1200, code_phase=100, cn0=44),
        SatSignal(prn=11, doppler=-2500, code_phase=700.5, cn0=42),
        SatSignal(prn=22, doppler=300, code_phase=20, cn0=40, bit_offset_ms=5)])
    for s in sz.sats:
        s.nav_tow_s = 300628.6          # subframe 1 starts after 1.4 s
    generate_file(path, sz, 3.0)
    from PySide6 import QtCore
    settings = QtCore.QSettings(str(tmp_path / "test.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(settings)
    w.file.setText(path)
    w.file_changed()
    w.record_tab.start()
    _wait(app, w)
    assert "dBFS" in w.record_tab.text.text()
    w.acq_tab.refine.setValue(0)
    w.acq_tab.start()
    _wait(app, w)
    assert w.acq_tab.res is not None
    assert [k.prn for k in w.acq_tab.res.found()] == [4, 11, 22]
    assert w.acq_tab.tab.rowCount() == 32
    w.track_tab.start()
    _wait(app, w)
    assert [tr.prn for tr in w.track_tab.tracks] == [4, 11, 22]
    assert all(tr.status == "tracking" for tr in w.track_tab.tracks)
    # start values were taken from the search, no new search
    assert "satellite search for this file" not in w.log_view.toPlainText()
    w.track_tab.subtabs.setCurrentIndex(1)
    w.track_tab.tab.selectRow(2)
    app.processEvents()
    # enlarge a plot and put it back in its place
    g = w.track_tab.p_cn0
    parent = g.parentWidget()
    g.enlarge()
    app.processEvents()
    assert g._large is not None and g.window() is g._large
    g._large.close()
    app.processEvents()
    assert g._large is None and g.parentWidget() is parent
    w.nav_tab.start()
    _wait(app, w)
    chans = w.nav_tab.channels
    assert [k.prn for k in chans] == [4, 11, 22]
    for k in chans:
        assert k.subframes and k.subframes[0].id == 1 and k.subframes[0].tow_s == 300630.0
    w.nav_tab.tab.selectRow(1)
    app.processEvents()
    assert w.nav_tab.tree.topLevelItemCount() >= 2
    w.pos_tab.start()                    # 3 s are not enough for ephemerides
    app.processEvents()
    assert "No position" in w.pos_tab.text.text()
    # live tab: replay as fast as possible
    lt = w.live_tab
    lt.source.setCurrentIndex(2)
    lt.start()
    t = time.time()
    while lt.worker is not None and time.time() - t < 60:
        app.processEvents()
        time.sleep(0.01)
    for _ in range(10):
        app.processEvents()
    assert lt.worker is None and lt.button.text() == "Start"
    assert lt.table.rowCount() == 3
    assert [lt.table.item(i, 0).text() for i in range(3)] == ["4", "11", "22"]
    assert "finished" in lt.status.text() and "No position yet" in lt.text.text()
    from gnsslab.guard import CHECKS
    assert lt.g_table.rowCount() == len(CHECKS) and "Guard:" in lt.light.text()
    assert lt.g_table.item(0, 0).text() == "Level"
    assert "satellite search" in w.log_view.toPlainText()
    w.close()
    assert settings.value("file") == path
    # new window: navigation directly – search and tracking run automatically first
    w2 = MainWindow(settings)
    w2.acq_tab.refine.setValue(0)
    w2.nav_tab.start()
    for _ in range(3):
        _wait(app, w2)
    assert [k.prn for k in w2.nav_tab.channels] == [4, 11, 22]
    w2.close()


def test_gui_live_gps_and_galileo(app, tmp_path):
    """Live replay with GPS + Galileo: Galileo channels appear with their E names."""
    from PySide6 import QtCore
    from gnsslab.gui import MainWindow
    path = str(tmp_path / "mix.bin")
    sz = Scenario(fs=4e6, ppm=0.5, seed=4, sats=[
        SatSignal(prn=4, doppler=1200, code_phase=100, cn0=44),
        SatSignal(prn=19, system="galileo", doppler=-1700, code_phase=2100.5, cn0=45)])
    generate_file(path, sz, 3.0)
    settings = QtCore.QSettings(str(tmp_path / "test.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(settings)
    w.file.setText(path)
    w.file_changed()
    lt = w.live_tab
    lt.source.setCurrentIndex(2)
    lt.systems.setCurrentIndex(2)                  # GPS + Galileo
    lt.start()
    assert not lt.systems.isEnabled()
    t = time.time()
    while lt.worker is not None and time.time() - t < 120:
        app.processEvents()
        time.sleep(0.01)
    for _ in range(10):
        app.processEvents()
    assert lt.worker is None and lt.systems.isEnabled()
    names = sorted(lt.table.item(i, 0).text() for i in range(lt.table.rowCount()))
    assert names == ["4", "E19"]
    log = w.log_view.toPlainText()
    assert "satellite search GPS" in log and "satellite search Galileo" in log
    assert settings.value("live/systems") == 2
    w.close()


def test_settings_of_former_name_taken_over(app, tmp_path):
    from PySide6 import QtCore
    from gnsslab import gui
    ini = QtCore.QSettings.IniFormat
    QtCore.QSettings.setPath(ini, QtCore.QSettings.UserScope, str(tmp_path))
    # never touch the real settings: Ini files in tmp_path only
    old = QtCore.QSettings(ini, QtCore.QSettings.UserScope, "j-lab", "GPS-Lab")
    assert old.fileName().startswith(str(tmp_path))
    old.setValue("live/systems", 2)
    old.sync()
    old.setValue("file", "old.bin")
    old.sync()
    new = QtCore.QSettings(ini, QtCore.QSettings.UserScope, "j-lab", "GNSS-Lab")
    new.setValue("file", "new.bin")          # GNSS-Lab already ran once: its value wins
    new.sync()
    s = gui._settings(ini)
    assert s.fileName().startswith(str(tmp_path)) and "GNSS-Lab" in s.fileName()
    assert int(s.value("live/systems")) == 2 and s.value("file") == "new.bin"
    # only once: later changes of the old settings are not copied again
    old.setValue("format", "int16")
    old.sync()
    assert gui._settings(ini).value("format") is None


def test_german_settings_keys_mapped(app, tmp_path):
    from PySide6 import QtCore
    from gnsslab import gui
    ini = QtCore.QSettings.IniFormat
    QtCore.QSettings.setPath(ini, QtCore.QSettings.UserScope, str(tmp_path))
    new = QtCore.QSettings(ini, QtCore.QSettings.UserScope, "j-lab", "GNSS-Lab")
    assert new.fileName().startswith(str(tmp_path))
    new.setValue("meta/taken_over_from_gps_lab", True)
    new.setValue("aufnahme/lna", 24)
    new.setValue("position/referenz", "JO31jf")
    new.setValue("position/reference", "JO30aa")           # English key wins
    new.setValue("datei", "/x/rec.bin")
    new.setValue("file", "")                               # also an empty value wins
    new.setValue("aufnahme/dauer", 90)
    new.sync()
    s = gui._settings(ini)
    assert int(s.value("record/lna")) == 24 and s.value("position/reference") == "JO30aa"
    assert s.value("file") == "" and float(s.value("record/duration")) == 90
    assert not any(k in s.allKeys() for k in gui.LEGACY_KEYS)
