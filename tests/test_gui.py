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
    assert w.acq_tab.tab.rowCount() == 32 and w.acq_tab.systems() == ("gps",)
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
    lt.sbas_on.setChecked(True)                    # EGNOS on (no SBAS signal in the file)
    lt.start()
    assert not lt.systems.isEnabled() and not lt.sbas_on.isEnabled()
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
    assert settings.value("live/sbas") in (True, "true") and lt.sbas_on.isEnabled()
    assert "EGNOS:" in lt.text.text()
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


def test_missing_recording_marked(app, tmp_path):
    """A stored recording that was deleted meanwhile is reported at start."""
    from PySide6 import QtCore
    from gnsslab.gui import MainWindow
    gone = str(tmp_path / "gone.bin")
    settings = QtCore.QSettings(str(tmp_path / "m.ini"), QtCore.QSettings.IniFormat)
    settings.setValue("file", gone)
    w = MainWindow(settings)
    assert w.file_missing() and "border" in w.file.styleSheet()
    assert f"Recording not found: {gone}" in w.log_view.toPlainText()
    assert w.input(quiet=True) is None
    there = tmp_path / "there.bin"
    there.write_bytes(b"\0" * 16)
    w.file.setText(str(there))                     # typing clears the frame at once
    assert not w.file_missing() and w.file.styleSheet() == ""
    w.file.setText("")                             # empty field: nothing to report
    assert not w.file_missing() and w.file.styleSheet() == ""
    w.close()


def test_about_with_web_link_and_no_footer(app, tmp_path):
    """No copyright in the status bar; About names the web site as a link."""
    from PySide6 import QtCore, QtWidgets
    from gnsslab.gui import MainWindow
    settings = QtCore.QSettings(str(tmp_path / "a.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(settings)
    texts = [lb.text() for lb in w.statusBar().findChildren(QtWidgets.QLabel)]
    assert not any("Copyright" in t for t in texts)
    w.about()
    box = w._about_box
    assert 'href="https://j-lab.io/"' in box.text()
    assert all(lb.openExternalLinks() for lb in box.findChildren(QtWidgets.QLabel)
               if "j-lab.io" in lb.text())
    box.close()
    w.close()


def test_osnma_keys_dialog_creates_and_opens_folder(app, tmp_path, monkeypatch):
    """File → OSNMA keys: the folder exists afterwards, the dialog names it and
    'Open folder' opens it without closing the dialog."""
    from PySide6 import QtCore, QtGui, QtWidgets
    from gnsslab.gui import MainWindow
    folder = tmp_path / "osnma_gui"
    monkeypatch.setenv("GNSSLAB_OSNMA_DIR", str(folder))
    opened = []
    monkeypatch.setattr(QtGui.QDesktopServices, "openUrl",
                        lambda url: opened.append(url.toLocalFile()) or True)
    settings = QtCore.QSettings(str(tmp_path / "a.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(settings)
    assert any(a.text() == "OSNMA keys …" for m in w.menuBar().findChildren(QtWidgets.QMenu)
               for a in m.actions())
    w.osnma_keys()
    box = w._osnma_box
    assert folder.is_dir() and str(folder) in box.text() and "no key files yet" in box.text()
    btn = [b for b in box.buttons() if b.text() == "Open folder"][0]
    btn.click()
    app.processEvents()
    assert opened == [str(folder)] and box.isVisible()
    box.close()
    w.close()


def test_bar_chart_ticks(app):
    from gnsslab import gui
    ticks, div = gui._bar_ticks(["gps", "galileo"])
    assert [t for _, t in ticks] == ["1", "8", "16", "24", "32",
                                     "E01", "E09", "E18", "E27", "E36"]
    assert dict(ticks)[37] == "E01" and div == [34.5]
    assert gui._bar_x("galileo", 1, ["gps", "galileo"]) == 37
    assert gui._bar_x("galileo", 1, ["galileo"]) == 1
    ticks, div = gui._bar_ticks(["galileo"])
    assert div == [] and ticks[0] == (1, "E01") and ticks[-1] == (36, "E36")
    ticks, _ = gui._bar_ticks(["gps"])
    assert [x for x, _ in ticks][:3] == [1, 3, 5] and ticks[-1] == (32, "32")
    # all three: BeiDou C19–C58 after Galileo, again 4 free slots
    ticks, div = gui._bar_ticks(["gps", "galileo", "beidou"])
    assert dict(ticks)[77] == "C19" and dict(ticks)[116] == "C58" and div == [34.5, 74.5]
    ticks, div = gui._bar_ticks(["beidou"])
    assert div == [] and ticks[0] == (1, "C19") and ticks[-1] == (40, "C58")


def test_drift_stored_as_start_value(app, tmp_path):
    from PySide6 import QtCore
    from gnsslab import drift, gui
    from gnsslab.constants import F_L1
    assert gui.stored_offset() == {}
    gui.store_drift(0.351, "live")
    k = gui.stored_offset()
    assert k["offset_hz"] == pytest.approx(-0.351e-6 * F_L1) and k["offset_prior"]
    assert "+0.351 ppm" in k["offset_source"] and "(live)" in k["offset_source"]
    rec = tmp_path / "rec.bin"
    rec.write_bytes(b"\0" * 8)
    gui.store_drift(0.42, str(rec))
    assert drift.load()["origin"] == "rec.bin"
    (tmp_path / "syn.bin.json").write_text("{}")           # synthetic: not stored
    gui.store_drift(1.0, str(tmp_path / "syn.bin"))
    assert drift.load()["drift_ppm"] == pytest.approx(0.42)
    # Galileo prefers the GPS search of the same recording, GPS takes the start value
    gps = type("R", (), {"params": type("P", (), {"system": "gps"}), "offset_reliable": True,
                         "offset_hz": 700.0})
    assert gui._known_offset([], k) == k
    assert gui._known_offset([gps], k) == {"offset_hz": 700.0, "offset_source": "the GPS search"}


def test_drift_moved_from_gui_settings(app, tmp_path):
    """Before the shared file the GUI kept the drift in its settings."""
    from PySide6 import QtCore
    from gnsslab import drift
    from gnsslab.gui import MainWindow
    s = QtCore.QSettings(str(tmp_path / "old.ini"), QtCore.QSettings.IniFormat)
    s.setValue("receiver/drift_ppm", 0.356)
    s.setValue("receiver/drift_time", "2026-12-10 16:56")
    s.setValue("receiver/drift_from", "rec.bin")
    w = MainWindow(s)
    d = drift.load()
    assert d["drift_ppm"] == pytest.approx(0.356) and d["origin"] == "rec.bin"
    assert not any(k.startswith("receiver/") for k in s.allKeys())
    w.close()


def test_gui_steps_gps_and_galileo(app, tmp_path):
    """Step tabs with GPS + Galileo: search, tracking and I/NAV in one run."""
    from PySide6 import QtCore
    from gnsslab.gui import MainWindow
    path = str(tmp_path / "mixed.bin")
    sz = Scenario(fs=4e6, ppm=0.5, seed=5, sats=[
        SatSignal(prn=4, doppler=1200, code_phase=100, cn0=45),
        SatSignal(prn=11, doppler=-2500, code_phase=700.5, cn0=45),
        SatSignal(prn=11, system="galileo", doppler=1830, code_phase=1234.5, cn0=46,
                  nav_tow_s=345001.0, nav_week=2448)])
    sz.sats[0].nav_tow_s = sz.sats[1].nav_tow_s = 300628.6
    generate_file(path, sz, 8.0)
    settings = QtCore.QSettings(str(tmp_path / "test.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(settings)
    w.file.setText(path)
    w.file_changed()
    w.acq_tab.system.setCurrentIndex(2)
    assert settings.value("steps/system") == 2
    w.acq_tab.refine.setValue(0)
    w.acq_tab.start()
    _wait(app, w)
    found = [(r.params.system, k.prn) for r in w.acq_tab.results for k in r.found()]
    assert found == [("gps", 4), ("gps", 11), ("galileo", 11)]
    assert w.acq_tab.tab.rowCount() == 32 + 36
    row = next(i for i in range(w.acq_tab.tab.rowCount())
               if w.acq_tab.tab.item(i, 0).text() == "E11")
    w.acq_tab.tab.selectRow(row)                 # Galileo correlation surface
    app.processEvents()
    assert "E11" in w.acq_tab.p_surface.plotItem.titleLabel.text
    w.nav_tab.start()                            # tracking runs first
    for _ in range(3):
        _wait(app, w)
    assert [(tr.system, tr.prn) for tr in w.track_tab.tracks] == \
        [("gps", 4), ("gps", 11), ("galileo", 11)]
    assert all(tr.status == "tracking" for tr in w.track_tab.tracks)
    assert "satellite search for this file" not in w.log_view.toPlainText()
    assert [w.track_tab.tab.item(i, 0).text() for i in range(3)] == ["4", "11", "E11"]
    w.track_tab.tab.selectRow(2)
    app.processEvents()
    assert "E11" in w.track_tab.p_iq.plotItem.titleLabel.text
    chans = w.nav_tab.channels
    assert [getattr(k, "system", "gps") for k in chans] == ["gps", "gps", "galileo"]
    gal = chans[2]
    assert gal.pages and gal.crc_errors == 0
    w.nav_tab.tab.selectRow(2)
    app.processEvents()
    top = [w.nav_tab.tree.topLevelItem(i).text(0)
           for i in range(w.nav_tab.tree.topLevelItemCount())]
    assert top[0] == "Time mark" and any(t.startswith("Page, word") for t in top)
    assert "GST" in w.nav_tab.tab.item(2, 6).text()
    w.pos_tab.start()                            # 8 s: no ephemerides yet
    app.processEvents()
    assert "No position" in w.pos_tab.text.text()
    w.close()


def test_gui_live_b1i_wideband(app, tmp_path):
    """Checkbox B1I (wideband): a 20 MS/s recording is split live, B1I channels appear."""
    from PySide6 import QtCore
    from gnsslab import wideband
    from gnsslab.gui import MainWindow
    path = str(tmp_path / "wide.bin")
    sz = Scenario(fs=wideband.WIDE_FS, fc=wideband.WIDE_FC, ppm=0.5, seed=7, sats=[
        SatSignal(prn=4, doppler=1200, code_phase=100, cn0=46),
        SatSignal(prn=30, system="b1i", doppler=-900, code_phase=700.5, cn0=46)])
    generate_file(path, sz, 2.5)
    settings = QtCore.QSettings(str(tmp_path / "test.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(settings)
    w.file.setText(path)
    w.file_changed()
    w.fs.setValue(20.0)
    lt = w.live_tab
    lt.source.setCurrentIndex(2)
    lt.systems.setCurrentIndex(0)                  # GPS (+ B1I from the checkbox)
    lt.wide_on.setChecked(True)
    lt.start()
    assert not lt.wide_on.isEnabled()
    t = time.time()
    while lt.worker is not None and time.time() - t < 180:
        app.processEvents()
        time.sleep(0.01)
    for _ in range(10):
        app.processEvents()
    assert lt.worker is None and lt.wide_on.isEnabled()
    names = sorted(lt.table.item(i, 0).text() for i in range(lt.table.rowCount()))
    assert names == ["4", "C30i"]
    log = w.log_view.toPlainText()
    assert "wideband: split live into L1 and B1I" in log
    assert "satellite search BeiDou B1I" in log
    assert settings.value("live/wide") in (True, "true")
    w.close()


def test_gui_b1i_needs_wideband_recording(app, tmp_path, monkeypatch):
    """A 4 MS/s recording with the B1I checkbox gives a clear message, no start."""
    from PySide6 import QtCore
    from gnsslab.gui import MainWindow
    path = str(tmp_path / "l1.bin")
    generate_file(path, Scenario(fs=4e6, seed=1, sats=[SatSignal(prn=4, cn0=44)]), 0.2)
    settings = QtCore.QSettings(str(tmp_path / "test.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(settings)
    w.file.setText(path)
    w.file_changed()
    shown = []
    monkeypatch.setattr(QtWidgets.QMessageBox, "warning", lambda *a: shown.append(a[2]))
    lt = w.live_tab
    lt.source.setCurrentIndex(2)
    lt.wide_on.setChecked(True)
    lt.start()
    assert lt.worker is None
    assert shown and "20 MS/s" in shown[0]
    w.close()


def test_gui_b1i_checkbox_sets_centre(app, tmp_path):
    """The checkbox shows 20 MS/s and 1568.259 MHz; unchecking restores the fields."""
    from PySide6 import QtCore
    from gnsslab.gui import MainWindow
    settings = QtCore.QSettings(str(tmp_path / "test.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(settings)
    w.fs.setValue(8.0)
    w.fc.setValue(1575.42)
    lt = w.live_tab
    lt.wide_on.setChecked(False)
    lt.wide_on.setChecked(True)
    assert w.fs.value() == 20.0 and abs(w.fc.value() - 1568.259) < 1e-6
    lt.wide_on.setChecked(False)
    assert w.fs.value() == 8.0 and abs(w.fc.value() - 1575.42) < 1e-6
    w.close()


def test_gui_takes_centre_from_recording(app, tmp_path):
    """A synthetic wideband file brings its centre along (.json), like NAME.rec.json."""
    from PySide6 import QtCore
    from gnsslab import wideband
    from gnsslab.gui import MainWindow
    path = str(tmp_path / "w.bin")
    generate_file(path, Scenario(fs=wideband.WIDE_FS, fc=wideband.WIDE_FC, seed=2,
                                 sats=[SatSignal(prn=4, cn0=44)]), 0.05)
    settings = QtCore.QSettings(str(tmp_path / "test.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(settings)
    w.file.setText(path)
    w.file_changed()
    assert w.fs.value() == 20.0 and abs(w.fc.value() - 1568.259) < 1e-6
    w.close()


def test_gui_live_l5_band(app, tmp_path):
    """System choice 'L5 band': a 10 MS/s recording on 1176.45 MHz, GPS L5 and
    Galileo E5a channels appear under their names."""
    from PySide6 import QtCore
    from gnsslab import gui
    from gnsslab.gui import MainWindow
    from gnsslab.l5 import F_L5
    path = str(tmp_path / "l5band.bin")
    sz = Scenario(fs=10e6, fc=F_L5, ppm=0.5, seed=7, sats=[
        SatSignal(prn=4, system="l5", doppler=1200, code_phase=1000, cn0=48),
        SatSignal(prn=11, system="e5a", doppler=-900, code_phase=7000.5, cn0=48)])
    generate_file(path, sz, 2.5)
    i = next(n for n, (_, s) in enumerate(gui.STEP_SYSTEMS) if s == ("l5", "e5a", "b2a"))
    assert gui._sat_text("e5a", 11) == "E11 E5a" and gui._sat_text("l5", 4) == "G04 L5"
    assert gui._band_offset("l5", F_L5) == 0.0 and gui._band_offset("b2a", 1575.42e6) == 0.0
    settings = QtCore.QSettings(str(tmp_path / "test.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(settings)
    w.file.setText(path)
    w.file_changed()
    w.fs.setValue(10.0)
    lt = w.live_tab
    lt.source.setCurrentIndex(2)
    lt.systems.setCurrentIndex(i)
    lt.wide_on.setChecked(False)
    lt.start()
    t = time.time()
    while lt.worker is not None and time.time() - t < 300:
        app.processEvents()
        time.sleep(0.01)
    for _ in range(10):
        app.processEvents()
    assert lt.worker is None
    names = sorted(lt.table.item(r, 0).text() for r in range(lt.table.rowCount()))
    assert names == ["E11 E5a", "G04 L5"], names
    log = w.log_view.toPlainText()
    assert "satellite search GPS L5" in log and "satellite search BeiDou B2a" in log
    w.close()


def test_window_and_splitter_sizes_kept(app, tmp_path):
    """Window size and the positions of all splitters survive a restart."""
    from PySide6 import QtCore
    from gnsslab.gui import MainWindow
    settings = QtCore.QSettings(str(tmp_path / "s.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(settings)
    w.resize(1250, 820)
    w.show()
    app.processEvents()
    keys = dict(w._splitters())
    assert len(keys) >= 8 and "splitter/main/0" in keys
    sp = keys["splitter/LiveTab/0"]
    sp.setSizes([300, 700])
    app.processEvents()
    wanted = sp.sizes()
    w.close()
    settings.sync()
    w2 = MainWindow(settings)
    w2.show()
    app.processEvents()
    # the window geometry is stored (the offscreen test screen of 800×800 px
    # clamps the restored window, a real screen keeps 1250×820)
    assert settings.value("geometry") is not None
    assert dict(w2._splitters())["splitter/LiveTab/0"].sizes() == wanted
    w2.close()
    # a changed arrangement ignores the stored sizes
    settings.setValue("splitter/layout", 0)
    w3 = MainWindow(settings)
    w3.show()
    app.processEvents()
    assert dict(w3._splitters())["splitter/LiveTab/0"].sizes() != wanted
    w3.close()


def test_enlarge_again_from_tabs_and_splitters(app, tmp_path):
    """Plots on a tab page (radar) or in a splitter can be enlarged repeatedly
    and return to their place each time."""
    from PySide6 import QtCore
    from gnsslab.gui import MainWindow
    settings = QtCore.QSettings(str(tmp_path / "e.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(settings)
    w.show()
    app.processEvents()
    views = w.live_tab.views
    for plot in (w.live_tab.p_radar, w.pos_tab.p_res, w.acq_tab.p_bars):
        parent = plot.parentWidget()
        for _ in range(3):
            plot.enlarge()
            app.processEvents()
            assert plot._large is not None and plot.window() is plot._large
            plot._large.reject()
            app.processEvents()
            assert plot._large is None and plot.parentWidget() is parent
    assert [views.tabText(i) for i in range(views.count())] == \
        ["Cloud", "Radar", "BeiDou D2 (beta)", "Aircraft", "Satellite status"]
    assert views.indexOf(w.live_tab.p_radar) == 1
    w.close()


def test_osnma_labels_have_known_colours():
    """Every label of the OSNMA/EGNOS column has a colour of the palette."""
    from gnsslab import gui
    assert all(c in gui._TEXT for c, _ in gui.LiveTab.OSNMA_TIPS.values())
    assert "out of service" in gui.LiveTab.OSNMA_TIPS


def test_gui_satellite_status_tab(app, tmp_path):
    """Stage 12: the tab lists the satellites with a status in the signal and those
    the operator lists as not usable; disagreements in red."""
    from PySide6 import QtCore
    from gnsslab import gui
    from gnsslab.gui import MainWindow
    settings = QtCore.QSettings(str(tmp_path / "s.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(settings)
    lt = w.live_tab
    assert not lt.status_on.isChecked()
    d = {"time": "2026-12-13 18:00:00 UTC", "credits": ["GSC"], "notes": ["beidou: none"],
         "disagreements": ["E09: signal says healthy, GSC says not usable (…)"],
         "satellites": {
             "E09": {"signal": {"healthy": True, "text": "healthy", "source": "ephemeris"},
                     "operator": {"status": "not usable", "subject": "UNAVAILABLE"}},
             "E11": {"signal": None, "operator": {"status": "usable"}},
             "E14": {"signal": {"healthy": False, "text": "out of service",
                                "source": "ephemeris"},
                     "operator": {"status": "not usable", "subject": "GSAT0201 AND 0202"}},
             "E22": {"signal": None, "operator": {"status": "not usable"}}}}
    lt._show_satstatus(d)
    t = lt.ss_table
    assert t.rowCount() == 3                                  # E11: no signal, usable
    assert [t.item(i, 0).text() for i in range(3)] == ["E09", "E14", "E22"]
    red = gui.QtGui.QColor(gui._color("red")).name()
    assert t.item(0, 0).foreground().color().name() == red          # disagreement
    assert t.item(1, 0).foreground().color().name() != red
    assert "1 disagreement" in lt.ss_label.text() and "beidou: none" in lt.ss_label.text()
    w.close()


def test_gui_fixed_antenna_setting(app, tmp_path):
    """Stage 13: the check box 'Fixed antenna' is off by default and read from
    the settings."""
    from PySide6 import QtCore
    from gnsslab.gui import MainWindow
    settings = QtCore.QSettings(str(tmp_path / "s.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(settings)
    assert not w.live_tab.fixed_on.isChecked()
    assert "anchor" in w.live_tab.fixed_on.toolTip()
    w.close()
    settings.setValue("live/stationary", True)
    w = MainWindow(settings)
    assert w.live_tab.fixed_on.isChecked()
    w.close()
