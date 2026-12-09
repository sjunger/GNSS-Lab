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
    erzeuge_datei(datei, sz, 2.5)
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
    w.close()
    assert einst.value("datei") == datei
