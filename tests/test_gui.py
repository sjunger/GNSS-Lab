"""Rauchtest der Qt-Oberfläche (unsichtbar, offscreen) mit einer synthetischen Aufnahme."""

import os
import time

import pytest

pytest.importorskip("PySide6")
pytest.importorskip("pyqtgraph")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6 import QtWidgets  # noqa: E402

from gpslab.signalgen import SatSignal, Szenario, erzeuge_datei  # noqa: E402


@pytest.fixture(scope="module")
def app():
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def _warte(app, w, max_s=120):
    t = time.time()
    while w.arbeiter and time.time() - t < max_s:
        app.processEvents()
        time.sleep(0.01)
    for _ in range(10):
        app.processEvents()
    assert not w.arbeiter, "Hintergrundaufgabe hängt"


def test_oberflaeche_alle_reiter(app, tmp_path):
    from gpslab.gui import Hauptfenster
    datei = str(tmp_path / "syn.bin")
    sz = Szenario(fs=4e6, ppm=1.0, seed=3, sats=[
        SatSignal(prn=4, doppler=1200, code_phase=100, cn0=44),
        SatSignal(prn=11, doppler=-2500, code_phase=700.5, cn0=42),
        SatSignal(prn=22, doppler=300, code_phase=20, cn0=40, bit_offset_ms=5)])
    for s in sz.sats:
        s.nav_tow_s = 300628.6          # Subframe 1 beginnt nach 1,4 s
    erzeuge_datei(datei, sz, 3.0)
    from PySide6 import QtCore
    einst = QtCore.QSettings(str(tmp_path / "test.ini"), QtCore.QSettings.IniFormat)
    w = Hauptfenster(einst)
    w.datei.setText(datei)
    w.datei_geaendert()
    w.aufnahme_reiter.start()
    _warte(app, w)
    assert "dBFS" in w.aufnahme_reiter.text.text()
    w.acq_reiter.nachsuche.setValue(0)
    w.acq_reiter.start()
    _warte(app, w)
    assert w.acq_reiter.erg is not None
    assert [k.prn for k in w.acq_reiter.erg.gefunden()] == [4, 11, 22]
    assert w.acq_reiter.tab.rowCount() == 32
    w.track_reiter.start()
    _warte(app, w)
    assert [sp.prn for sp in w.track_reiter.spuren] == [4, 11, 22]
    assert all(sp.status == "verfolgt" for sp in w.track_reiter.spuren)
    # Startwerte aus der Suche wurden übernommen, nicht erneut gesucht
    assert "Satellitensuche für diese Datei" not in w.protokoll.toPlainText()
    w.track_reiter.unterreiter.setCurrentIndex(1)
    w.track_reiter.tab.selectRow(2)
    app.processEvents()
    # Grafik vergrößern und zurück an ihren Platz
    g = w.track_reiter.p_cn0
    eltern = g.parentWidget()
    g.vergroessern()
    app.processEvents()
    assert g._gross is not None and g.window() is g._gross
    g._gross.close()
    app.processEvents()
    assert g._gross is None and g.parentWidget() is eltern
    w.nav_reiter.start()
    _warte(app, w)
    kan = w.nav_reiter.kanaele
    assert [k.prn for k in kan] == [4, 11, 22]
    for k in kan:
        assert k.subframes and k.subframes[0].id == 1 and k.subframes[0].tow_s == 300630.0
    w.nav_reiter.tab.selectRow(1)
    app.processEvents()
    assert w.nav_reiter.baum.topLevelItemCount() >= 2
    w.pos_reiter.start()                 # 3 s reichen nicht für Ephemeriden
    app.processEvents()
    assert "Keine Position" in w.pos_reiter.text.text()
    # Live-Reiter: Wiedergabe so schnell wie möglich
    lr = w.live_reiter
    lr.quelle.setCurrentIndex(2)
    lr.starte()
    t = time.time()
    while lr.arbeiter is not None and time.time() - t < 60:
        app.processEvents()
        time.sleep(0.01)
    for _ in range(10):
        app.processEvents()
    assert lr.arbeiter is None and lr.knopf.text() == "Start"
    assert lr.tabelle.rowCount() == 3
    assert [lr.tabelle.item(i, 0).text() for i in range(3)] == ["4", "11", "22"]
    assert "beendet" in lr.status.text() and "Noch keine Position" in lr.text.text()
    from gpslab.waechter import PRUEFUNGEN
    assert lr.w_tabelle.rowCount() == len(PRUEFUNGEN) and "Wächter:" in lr.ampel.text()
    assert lr.w_tabelle.item(0, 0).text() == "Pegel"
    assert "Satellitensuche" in w.protokoll.toPlainText()
    w.close()
    assert einst.value("datei") == datei
    # Neues Fenster: Navigation direkt – Suche und Tracking laufen automatisch vorher
    w2 = Hauptfenster(einst)
    w2.acq_reiter.nachsuche.setValue(0)
    w2.nav_reiter.start()
    for _ in range(3):
        _warte(app, w2)
    assert [k.prn for k in w2.nav_reiter.kanaele] == [4, 11, 22]
    w2.close()
