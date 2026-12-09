"""Grafische Oberfläche von GPS-Lab (Qt/PySide6 + pyqtgraph).

Start:  gpslab-gui   bzw.   python -m gpslab.gui

Die Oberfläche bedient dieselben Funktionen wie die Kommandozeile:
  Reiter "Aufnahme"         – mit dem HackRF aufnehmen (nur Empfang, gpslab aufnahme),
                              Pegel, Clipping, Spektrum (gpslab info)
  Reiter "Satellitensuche"  – Stufe 1, Acquisition (gpslab acq)
  Reiter "Tracking"         – Stufe 2, Tracking (gpslab track)
  Reiter "Navigation"       – Stufe 3, Navigationsnachricht (gpslab nav)
  Reiter "Position"         – Stufe 4, Positionsbestimmung (gpslab pos)
  Reiter "Live"             – Stufe 5, Live-Betrieb mit dem HackRF (gpslab live)
Rechenintensive Schritte laufen in einem Hintergrund-Thread.
"""

from __future__ import annotations

import json
import os
import sys
import threading
import time
import traceback
from pathlib import Path

import numpy as np

try:
    from PySide6 import QtCore, QtGui, QtWidgets
    import pyqtgraph as pg
except ImportError as e:  # pragma: no cover
    sys.exit(f"Für die Oberfläche fehlen Pakete ({e.name}). Installation: "
             "pip install 'gpslab[gui]'  bzw. das Installationsskript ausführen.")

from . import __version__
from . import iq as iqm
from .acquisition import (AcqParameter, acquire, korrelation, nachsuche, samples_pro_ms,
                          suche_gestuft)
from .konstanten import F_CHIP, F_L1
from . import navigation as nav
from . import hackrf
from . import live
from . import position as po
from .tracking import (MODUS_PLL, TrackParameter, lade, speichere, starts_aus_acq,
                       verfolge_alle)

RESSOURCEN = Path(__file__).parent / "ressourcen"
FARBEN = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2",
          "#7f7f7f", "#bcbd22", "#17becf", "#393b79", "#637939"]

pg.setConfigOptions(antialias=True, background="w", foreground="k")


def icon() -> QtGui.QIcon:
    p = RESSOURCEN / "gpslab.png"
    return QtGui.QIcon(str(p)) if p.exists() else QtGui.QIcon()


# ---------------------------------------------------------------- Hintergrundarbeit

class Arbeiter(QtCore.QThread):
    """Führt fn(meldung) im Hintergrund aus; meldung(text) schreibt ins Protokoll."""
    meldung = QtCore.Signal(str)
    ergebnis = QtCore.Signal(object)
    fehler = QtCore.Signal(str)

    def __init__(self, fn, parent=None):
        super().__init__(parent)
        self.fn = fn

    def run(self):
        try:
            self.ergebnis.emit(self.fn(self.meldung.emit))
        except SystemExit as e:
            self.fehler.emit(str(e))
        except Exception as e:  # noqa: BLE001 – Fehler gehen an die Oberfläche
            self.fehler.emit(f"{type(e).__name__}: {e}\n\n{traceback.format_exc()}")


# ---------------------------------------------------------------- Hilfs-Widgets

def _zahlfeld(wert, minimum, maximum, dezimalen=0, schritt=1.0, suffix=""):
    if dezimalen == 0:
        w = QtWidgets.QSpinBox()
        w.setRange(int(minimum), int(maximum))
        w.setValue(int(wert))
        w.setSingleStep(int(schritt))
    else:
        w = QtWidgets.QDoubleSpinBox()
        w.setDecimals(dezimalen)
        w.setRange(minimum, maximum)
        w.setValue(wert)
        w.setSingleStep(schritt)
    if suffix:
        w.setSuffix(" " + suffix)
    w.setKeyboardTracking(False)
    return w


def _legende(plot):
    return plot.addLegend(offset=(-8, 8), brush=pg.mkBrush(255, 255, 255, 210),
                          pen=pg.mkPen("#bbb"))


class Grafik(pg.PlotWidget):
    """PlotWidget, das sich per Doppelklick in einem großen Fenster öffnet.

    Die Grafik selbst wandert in das Fenster (alle Kurven, Zoom und
    Aktualisierungen bleiben erhalten) und kehrt beim Schließen an ihren
    Platz zurück. Im großen Fenster sind die Schriften größer.
    """

    def __init__(self):
        super().__init__()
        self._gross = None
        self.setToolTip("Doppelklick: groß anzeigen · Mausrad: zoomen · "
                        "Rechtsklick: Ansicht zurücksetzen/exportieren")
        self.scene().sigMouseClicked.connect(self._klick)

    def sizeHint(self):
        # fest, damit die Aufteilung nach dem Vergrößern nicht von der Szenengröße abhängt
        return QtCore.QSize(400, 250)

    def _klick(self, ev):
        if ev.double() and ev.button() == QtCore.Qt.LeftButton:
            ev.accept()
            if self._gross is None:
                self.vergroessern()
            else:
                self._gross.close()

    def _schriften(self, faktor: Optional[float]) -> None:
        """Schriften um faktor vergrößern; None stellt die gesicherten wieder her."""
        pi = self.getPlotItem()
        if faktor is None:
            for name, (tick, label, auto) in self._alt["achsen"].items():
                ax = pi.getAxis(name)
                ax.setStyle(tickFont=tick)
                ax.label.setFont(label)
                ax.setStyle(autoExpandTextSpace=auto)
            pi.titleLabel.setText(pi.titleLabel.text, size=self._alt["titel"])
            return
        self._alt = {"achsen": {}, "titel": pi.titleLabel.opts.get("size", "10pt")}
        for name in ("left", "bottom", "right", "top"):
            ax = pi.getAxis(name)
            self._alt["achsen"][name] = (ax.style.get("tickFont"), QtGui.QFont(ax.label.font()),
                                         ax.style.get("autoExpandTextSpace", True))
            f = QtGui.QFont(ax.style.get("tickFont") or self.font())
            f.setPointSizeF(f.pointSizeF() * faktor)
            ax.setStyle(tickFont=f)
            lf = QtGui.QFont(ax.label.font())
            lf.setPointSizeF(lf.pointSizeF() * faktor)
            ax.label.setFont(lf)
        pi.titleLabel.setText(pi.titleLabel.text, size=f"{10 * faktor:.0f}pt")

    def vergroessern(self) -> None:
        eltern = self.parentWidget()
        platzhalter = QtWidgets.QLabel("vergrößert – Fenster schließen oder doppelklicken")
        platzhalter.setAlignment(QtCore.Qt.AlignCenter)
        if isinstance(eltern, QtWidgets.QSplitter):
            index = eltern.indexOf(self)
            eltern.replaceWidget(index, platzhalter)

            def zurueck():
                eltern.replaceWidget(eltern.indexOf(platzhalter), self)
        elif eltern is not None and eltern.layout() is not None:
            lay = eltern.layout()
            lay.replaceWidget(self, platzhalter)

            def zurueck():
                lay.replaceWidget(platzhalter, self)
        else:
            return
        dlg = QtWidgets.QDialog(self.window())
        dlg.setWindowTitle("GPS-Lab – " + (self.getPlotItem().titleLabel.text or "Grafik"))
        dlg.setAttribute(QtCore.Qt.WA_DeleteOnClose)
        v = QtWidgets.QVBoxLayout(dlg)
        v.addWidget(self)
        hinweis = QtWidgets.QLabel("Doppelklick oder Esc schließt · Mausrad zoomt · "
                                   "Rechtsklick → „View All“ setzt zurück, „Export…“ speichert")
        v.addWidget(hinweis)
        self._schriften(1.5)
        vb = self.getPlotItem().getViewBox()
        kopplung = vb.linkedView(vb.XAxis)
        if kopplung is not None:
            self.setXLink(None)               # eigene Achse, solange vergrößert
        self.show()

        def geschlossen(*_):
            self._schriften(None)
            self.setParent(None)
            zurueck()
            platzhalter.deleteLater()
            self.show()
            self._gross = None
            if kopplung is not None:
                self.setXLink(kopplung)
            else:
                self.getPlotItem().autoRange()

        dlg.finished.connect(geschlossen)
        self._gross = dlg
        bild = QtGui.QGuiApplication.primaryScreen().availableGeometry()
        dlg.resize(int(bild.width() * 0.85), int(bild.height() * 0.85))
        dlg.show()
        QtCore.QTimer.singleShot(0, self.getPlotItem().autoRange)


def _plot(titel, x="", y=""):
    w = Grafik()
    w.setTitle(titel, size="10pt")
    w.setLabel("bottom", x)
    w.setLabel("left", y)
    w.showGrid(x=True, y=True, alpha=0.25)
    return w


def _tabelle(spalten):
    t = QtWidgets.QTableWidget(0, len(spalten))
    t.setHorizontalHeaderLabels(spalten)
    t.verticalHeader().setVisible(False)
    t.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
    t.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
    t.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
    t.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
    t.horizontalHeader().setStretchLastSection(False)
    t.horizontalHeader().setSectionResizeMode(1, QtWidgets.QHeaderView.Stretch)
    return t


def _zelle(text, ausrichtung=QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter):
    it = QtWidgets.QTableWidgetItem(str(text))
    it.setTextAlignment(ausrichtung)
    return it


def _himmel(hp, sats: dict):
    """Himmelsansicht: sats = {PRN: (Azimut, Elevation, Farbe)}; Mitte = Zenit."""
    hp.clear()
    w = np.linspace(0, 2 * np.pi, 181)
    for r in (30, 60, 90):
        hp.plot(r * np.sin(w), r * np.cos(w), pen=pg.mkPen("#bbb"))
    for a in range(0, 360, 45):
        hp.plot([0, 90 * np.sin(np.radians(a))], [0, 90 * np.cos(np.radians(a))],
                pen=pg.mkPen("#ddd"))
    for txt, x, y in (("N", 0, 98), ("O", 98, 0), ("S", 0, -98), ("W", -98, 0)):
        t = pg.TextItem(txt, color="#555", anchor=(0.5, 0.5))
        t.setPos(x, y)
        hp.addItem(t)
    for p, (az, el, farbe) in sats.items():
        r = 90 - max(el, 0.0)
        x, y = r * np.sin(np.radians(az)), r * np.cos(np.radians(az))
        hp.plot([x], [y], pen=None, symbol="o", symbolSize=24, symbolBrush=farbe, symbolPen=None)
        t = pg.TextItem(str(p), color="w", anchor=(0.5, 0.5))
        t.setPos(x, y)
        hp.addItem(t)
    hp.setRange(xRange=(-105, 105), yRange=(-105, 105))


def _dunkel() -> bool:
    """Läuft die Oberfläche im dunklen Erscheinungsbild?"""
    app = QtWidgets.QApplication.instance()
    if app is None:
        return False
    return app.palette().color(QtGui.QPalette.Window).lightness() < 128


# Zeilenfarben je Zustand: (Hintergrund, Schrift) für hell und dunkel
_ZEILEN = {
    "ok":     (("#dff3df", "#000000"), ("#1e4a2a", "#e8f5ea")),
    "teil":   (("#fff6cc", "#000000"), ("#4d4318", "#fbf3d0")),
    "fehler": (("#fde9d6", "#000000"), ("#5a3020", "#fbe6dc")),
}
_TEXT = {"gruen": ("#1a7f37", "#5fd07a"), "rot": ("#c0392b", "#ff7b6e"),
         "grau": ("#555555", "#a8a8a8"), "orange": ("#b26a00", "#ffb347")}


def _farbe(name: str) -> str:
    """Textfarbe (gruen, rot, grau, orange), passend zum hellen oder dunklen Erscheinungsbild."""
    return _TEXT[name][1 if _dunkel() else 0]


def _markiere(it, zustand: str) -> None:
    """Färbt eine Tabellenzelle (ok, teil, fehler) – lesbar in hell und dunkel."""
    hg, vg = _ZEILEN[zustand][1 if _dunkel() else 0]
    it.setBackground(QtGui.QColor(hg))
    it.setForeground(QtGui.QColor(vg))


def _hinweis(text):
    lbl = QtWidgets.QLabel(text)
    lbl.setWordWrap(True)
    lbl.setStyleSheet(f"color: {_farbe('grau')};")
    return lbl


# ---------------------------------------------------------------- Reiter: Aufnahme

class AufnahmeReiter(QtWidgets.QWidget):
    def __init__(self, haupt):
        super().__init__()
        self.haupt = haupt
        self.proc = None
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(self._aufnahme_box())
        oben = QtWidgets.QHBoxLayout()
        self.knopf = QtWidgets.QPushButton("Aufnahme analysieren")
        self.knopf.clicked.connect(self.start)
        oben.addWidget(self.knopf)
        oben.addWidget(_hinweis("Prüft Pegel, Übersteuerung (Clipping), DC-Anteil und Spektrum. "
                                "Für GNSS ist ein Pegel von etwa −35 … −15 dBFS gut."))
        lay.addLayout(oben)
        self.text = QtWidgets.QLabel("–")
        self.text.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        self.text.setWordWrap(True)
        lay.addWidget(self.text)
        plots = QtWidgets.QHBoxLayout()
        self.p_spek = _plot("Spektrum (gemittelt)", "Frequenz relativ zur Mitte [MHz]", "dB")
        self.p_pegel = _plot("Pegelverlauf", "Zeit [s]", "Pegel [dBFS]")
        plots.addWidget(self.p_spek)
        plots.addWidget(self.p_pegel)
        lay.addLayout(plots, 1)

    # ---- Aufnahme mit dem HackRF (nur Empfang)
    def _aufnahme_box(self):
        einst = self.haupt.einst
        box = QtWidgets.QGroupBox("Mit dem HackRF aufnehmen – nur Empfang (hackrf_transfer -r)")
        h = QtWidgets.QHBoxLayout(box)
        self.a_dauer = _zahlfeld(float(einst.value("aufnahme/dauer", 60)), 1, 3600, 0, 10, "s")
        self.a_lna = QtWidgets.QComboBox()
        self.a_lna.addItems([str(v) for v in hackrf.LNA_STUFEN])
        self.a_lna.setCurrentText(str(einst.value("aufnahme/lna", 32)))
        self.a_vga = QtWidgets.QComboBox()
        self.a_vga.addItems([str(v) for v in hackrf.VGA_STUFEN])
        self.a_vga.setCurrentText(str(einst.value("aufnahme/vga", 30)))
        self.a_amp = QtWidgets.QCheckBox("Vorverstärker (+14 dB)")
        self.a_amp.setChecked(str(einst.value("aufnahme/amp", "false")) == "true")
        self.a_bias = QtWidgets.QCheckBox("Antennenspeisung 3,3 V")
        self.a_bias.setChecked(str(einst.value("aufnahme/bias", "true")) == "true")
        self.a_bias.setToolTip("Bias-Tee für eine aktive GPS-Antenne")
        for name, w, tip in (("Dauer", self.a_dauer, "für Ephemeriden mindestens 40 s, besser 60 s"),
                             ("LNA [dB]", self.a_lna, "ZF-Verstärkung, 0–40 dB"),
                             ("VGA [dB]", self.a_vga, "Basisband-Verstärkung, 0–62 dB")):
            v = QtWidgets.QVBoxLayout()
            lbl = QtWidgets.QLabel(name)
            lbl.setToolTip(tip)
            w.setToolTip(tip)
            v.addWidget(lbl)
            v.addWidget(w)
            h.addLayout(v)
        v = QtWidgets.QVBoxLayout()
        v.addWidget(self.a_amp)
        v.addWidget(self.a_bias)
        h.addLayout(v)
        v = QtWidgets.QVBoxLayout()
        self.a_status = QtWidgets.QLabel("Abtastrate und Mitte kommen aus der Zeile oben. "
                                         "Ziel: −35 … −15 dBFS ohne Clipping.")
        self.a_status.setWordWrap(True)
        self.a_status.setStyleSheet(f"color: {_farbe('grau')};")
        self.a_fortschritt = QtWidgets.QProgressBar()
        self.a_fortschritt.setRange(0, 1000)
        self.a_fortschritt.setTextVisible(False)
        v.addWidget(self.a_status)
        v.addWidget(self.a_fortschritt)
        h.addLayout(v, 1)
        self.a_knopf = QtWidgets.QPushButton("Aufnahme starten …")
        self.a_knopf.setMinimumWidth(170)
        self.a_knopf.clicked.connect(self.aufnahme_knopf)
        h.addWidget(self.a_knopf)
        return box

    def aufnahme_parameter(self):
        return hackrf.AufnahmeParameter(
            dauer=self.a_dauer.value(), fs=self.haupt.fs.value() * 1e6,
            fc=self.haupt.fc.value() * 1e6, lna=int(self.a_lna.currentText()),
            vga=int(self.a_vga.currentText()), verstaerker=self.a_amp.isChecked(),
            antennenspeisung=self.a_bias.isChecked())

    def aufnahme_knopf(self):
        if self.proc is not None:
            self.stoppe_aufnahme()
            return
        prog = hackrf.finde_programm()
        if prog is None:
            QtWidgets.QMessageBox.warning(self, "hackrf_transfer fehlt", hackrf.INSTALLATIONSHINWEIS)
            return
        par = self.aufnahme_parameter()
        pfad, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Aufnahme speichern unter",
            str(self.haupt.vorschlag(f"gps_l1_{int(par.dauer)}s.bin")), "IQ-Aufnahmen (*.bin)")
        if pfad:
            self.starte_aufnahme(pfad, par, prog)

    def starte_aufnahme(self, pfad, par, prog):
        try:
            b = hackrf.befehl(pfad, par, prog)       # prüft: nur Empfang
        except ValueError as e:
            QtWidgets.QMessageBox.warning(self, "Aufnahme", str(e))
            return
        einst = self.haupt.einst
        einst.setValue("aufnahme/dauer", par.dauer)
        einst.setValue("aufnahme/lna", par.lna)
        einst.setValue("aufnahme/vga", par.vga)
        einst.setValue("aufnahme/amp", "true" if par.verstaerker else "false")
        einst.setValue("aufnahme/bias", "true" if par.antennenspeisung else "false")
        self.a_pfad, self.a_par = pfad, par
        self.a_pegel_t, self.a_pegel = [], []
        self.a_puffer = ""
        self.a_abgebrochen = False
        self.p_pegel.clear()
        self.haupt.log("Aufnahme (nur Empfang): " + " ".join(b))
        self.proc = QtCore.QProcess(self)
        self.proc.setProcessChannelMode(QtCore.QProcess.MergedChannels)
        self.proc.readyReadStandardOutput.connect(self._aufnahme_ausgabe)
        self.proc.finished.connect(self._aufnahme_ende)
        self.proc.errorOccurred.connect(self._aufnahme_fehler)
        self.a_knopf.setText("Stopp")
        self.a_fortschritt.setValue(0)
        self.a_status.setText("Starte hackrf_transfer …")
        self.proc.start(b[0], b[1:])

    def stoppe_aufnahme(self):
        if self.proc is not None and self.proc.state() != QtCore.QProcess.NotRunning:
            self.a_abgebrochen = True
            self.proc.terminate()
            if not self.proc.waitForFinished(3000):
                self.proc.kill()

    def _aufnahme_ausgabe(self):
        self.a_puffer += bytes(self.proc.readAllStandardOutput()).decode(errors="replace")
        *zeilen, self.a_puffer = self.a_puffer.replace("\r", "\n").split("\n")
        for z in zeilen:
            z = z.strip()
            if not z:
                continue
            w = hackrf.werte_aus_zeile(z)
            if "dbfs" in w:
                try:
                    groesse = os.path.getsize(self.a_pfad)
                except OSError:
                    groesse = 0
                t = groesse / 2 / self.a_par.fs
                self.a_pegel_t.append(t)
                self.a_pegel.append(w["dbfs"])
                self.a_fortschritt.setValue(int(1000 * min(1.0, groesse / self.a_par.bytes)))
                self.a_status.setText(f"Aufnahme läuft: {t:.0f} / {self.a_par.dauer:.0f} s · "
                                      f"Pegel {w['dbfs']:.1f} dBFS")
                self.p_pegel.clear()
                self.p_pegel.plot(self.a_pegel_t, self.a_pegel, pen=pg.mkPen("#d62728", width=2),
                                  symbol="o", symbolSize=5)
            elif not z.startswith("call ") and "MB" not in z:
                self.haupt.log("  " + z)

    def _aufnahme_fehler(self, fehler):
        if fehler == QtCore.QProcess.FailedToStart:
            self.haupt.log("hackrf_transfer konnte nicht gestartet werden.")
            self._aufraeumen()

    def _aufnahme_ende(self, code, _status):
        pfad = self.a_pfad
        try:
            n = os.path.getsize(pfad) // 2
        except OSError:
            n = 0
        self._aufraeumen()
        dauer = n / self.a_par.fs
        if self.a_abgebrochen:
            self.a_status.setText(f"Abgebrochen nach {dauer:.1f} s – {pfad}")
        elif code != 0 or n == 0:
            self.a_status.setText(f"hackrf_transfer meldet Fehler {code}. HackRF angeschlossen, "
                                  "PortaPack im HackRF-Modus?")
            self.haupt.log(f"Aufnahme fehlgeschlagen (Code {code}).")
            return
        else:
            self.a_status.setText(f"Fertig: {dauer:.1f} s in {pfad}")
            self.a_fortschritt.setValue(1000)
        self.haupt.log(f"Aufnahme gespeichert: {pfad} ({dauer:.1f} s)")
        if n:
            self.haupt.format.setCurrentText("int8")
            self.haupt.datei.setText(pfad)
            self.haupt.datei_geaendert()
            self.start()

    def _aufraeumen(self):
        if self.proc is not None:
            self.proc.deleteLater()
        self.proc = None
        self.a_knopf.setText("Aufnahme starten …")

    # ---- Analyse einer vorhandenen Aufnahme
    def start(self):
        e = self.haupt.eingabe()
        if not e:
            return

        def arbeit(meldung):
            n_total = iqm.anzahl_samples(e["datei"], e["format"])
            abschnitt = int(e["fs"] * 0.5)
            zeiten, pegel, clip = [], [], 0.0
            erste = None
            for pos in range(0, n_total, abschnitt):
                n = min(abschnitt, n_total - pos)
                st = iqm.statistik(iqm.read_iq(e["datei"], e["format"], pos, n), e["format"])
                zeiten.append(pos / e["fs"])
                pegel.append(st.dbfs)
                clip = max(clip, st.clipping_anteil)
                erste = erste or st
            n = min(n_total, int(e["fs"] * 0.5))
            freq, psd = iqm.spektrum(iqm.read_iq(e["datei"], e["format"], 0, n), e["fs"])
            return dict(n_total=n_total, zeiten=zeiten, pegel=pegel, clip=clip, erste=erste,
                        freq=freq, psd=psd)

        self.haupt.starte("Analysiere Aufnahme …", arbeit, self.zeige, [self.knopf])

    def zeige(self, r):
        e = self.haupt.eingabe()
        st = r["erste"]
        dauer = r["n_total"] / e["fs"]
        bewertung = []
        if max(r["pegel"]) > -10:
            bewertung.append("Pegel hoch – Übersteuerung möglich, Verstärkung senken.")
        if min(r["pegel"]) < -40:
            bewertung.append("Pegel sehr niedrig – Verstärkung erhöhen.")
        if r["clip"] > 1e-4:
            bewertung.append("Clipping erkannt – Verstärkung senken.")
        if not bewertung:
            bewertung.append("Pegel in Ordnung.")
        self.text.setText(
            f"<b>Länge:</b> {r['n_total']:,} Samples = {dauer:.2f} s &nbsp;&nbsp; "
            f"<b>Pegel:</b> {min(r['pegel']):.1f} … {max(r['pegel']):.1f} dBFS "
            f"(RMS {st.rms:.2f} LSB) &nbsp;&nbsp; <b>Clipping:</b> {100*r['clip']:.3f} % "
            f"&nbsp;&nbsp; <b>DC:</b> {st.dc.real:+.2f}{st.dc.imag:+.2f}j LSB &nbsp;&nbsp; "
            f"<b>I/Q:</b> {st.iq_amplitude_db:+.2f} dB, {st.iq_phase_grad:+.2f}°<br>"
            f"<b>Bewertung:</b> {' '.join(bewertung)}".replace(",", "."))
        self.p_spek.clear()
        self.p_spek.plot(r["freq"] / 1e6, r["psd"], pen=pg.mkPen("#1f77b4", width=1))
        self.p_pegel.clear()
        self.p_pegel.plot(r["zeiten"], r["pegel"], pen=pg.mkPen("#1f77b4", width=2),
                          symbol="o", symbolSize=5)
        self.haupt.log(f"Aufnahme: {dauer:.2f} s, Pegel {np.mean(r['pegel']):.1f} dBFS, "
                       f"Clipping {100*r['clip']:.3f} %")


# ---------------------------------------------------------------- Reiter: Satellitensuche

class AcqReiter(QtWidgets.QWidget):
    SPALTEN = ["PRN", "Status", "Signifikanz", "Peak/Neben", "C/N0 [dB-Hz]",
               "Doppler [Hz]", "Sat-Doppler [Hz]", "Codephase [Chips]", "Hinweis"]

    def __init__(self, haupt):
        super().__init__()
        self.haupt = haupt
        self.erg = None
        self.iq = None
        lay = QtWidgets.QVBoxLayout(self)

        form = QtWidgets.QHBoxLayout()
        self.ms = _zahlfeld(20, 1, 1000, suffix="ms")
        self.doppler = _zahlfeld(10, 1, 50, suffix="kHz")
        self.step = _zahlfeld(250, 25, 1000, schritt=25, suffix="Hz")
        self.skip = _zahlfeld(100, 0, 100000, schritt=100, suffix="ms")
        self.schwelle = _zahlfeld(2.0, 1.1, 20, 1, 0.1)
        self.signif = _zahlfeld(10.0, 3, 100, 1, 0.5, "σ")
        self.nachsuche = _zahlfeld(400, 0, 2000, schritt=50, suffix="ms")
        for name, w, tip in (
                ("Integration", self.ms, "nichtkohärent summierte 1-ms-Blöcke"),
                ("Doppler ±", self.doppler, "Suchbereich; mit TCXO 10 kHz, ohne TCXO 40 kHz"),
                ("Schritt", self.step, "Doppler-Schrittweite"),
                ("Start nach", self.skip, "Anfang überspringen (Einschwingen)"),
                ("Peak/Neben ≥", self.schwelle, "Erkennungsschwelle 1"),
                ("Signifikanz ≥", self.signif, "Erkennungsschwelle 2 (σ über Rauschen)"),
                ("Nachsuche", self.nachsuche, "zweiter, empfindlicher Durchgang (0 = aus)")):
            box = QtWidgets.QVBoxLayout()
            lbl = QtWidgets.QLabel(name)
            lbl.setToolTip(tip)
            w.setToolTip(tip)
            box.addWidget(lbl)
            box.addWidget(w)
            form.addLayout(box)
        self.knopf = QtWidgets.QPushButton("Satelliten suchen")
        self.knopf.setDefault(True)
        self.knopf.clicked.connect(self.start)
        self.speichern = QtWidgets.QPushButton("Ergebnis speichern …")
        self.speichern.setEnabled(False)
        self.speichern.clicked.connect(self.speichere)
        knoepfe = QtWidgets.QVBoxLayout()
        knoepfe.addWidget(self.knopf)
        knoepfe.addWidget(self.speichern)
        form.addStretch(1)
        form.addLayout(knoepfe)
        lay.addLayout(form)

        self.zusammen = QtWidgets.QLabel("Noch keine Suche durchgeführt.")
        self.zusammen.setWordWrap(True)
        lay.addWidget(self.zusammen)

        split = QtWidgets.QSplitter(QtCore.Qt.Vertical)
        oben = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
        self.p_balken = _plot("Signifikanz je Satellit (grün = gefunden)", "PRN", "σ über Rauschen")
        self.tab = _tabelle(self.SPALTEN)
        self.tab.itemSelectionChanged.connect(self.auswahl)
        oben.addWidget(self.p_balken)
        oben.addWidget(self.tab)
        oben.setSizes([500, 700])
        unten = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
        self.p_flaeche = _plot("Korrelationsfläche (Satellit in der Tabelle wählen)",
                               "Codephase [Chips]", "Doppler [kHz]")
        self.bild = pg.ImageItem()
        self.bild.setColorMap(pg.colormap.get("viridis"))
        self.p_flaeche.addItem(self.bild)
        self.p_profil = _plot("Doppler-Profil", "Doppler [kHz]", "Peak / Median")
        unten.addWidget(self.p_flaeche)
        unten.addWidget(self.p_profil)
        split.addWidget(oben)
        split.addWidget(unten)
        lay.addWidget(split, 1)

    def parameter(self, e):
        return AcqParameter(fs=e["fs"], ms=self.ms.value(), doppler_max=self.doppler.value() * 1000,
                            doppler_step=self.step.value(), schwelle=self.schwelle.value(),
                            z_schwelle=self.signif.value(),
                            doppler_mitte=F_L1 - e["fc"])

    def start(self):
        e = self.haupt.eingabe()
        if not e:
            return
        par = self.parameter(e)
        nach = self.nachsuche.value()
        skip = self.skip.value()

        def arbeit(meldung):
            n = samples_pro_ms(e["fs"])
            ms_lesen = max(par.ms, nach)
            start = int(round(skip * e["fs"] / 1000))
            meldung(f"Suche PRN 1–32, Doppler ±{par.doppler_max/1000:g} kHz, {par.ms} ms …")
            iq = iqm.read_iq(e["datei"], e["format"], start, ms_lesen * n, remove_dc=True)
            erg = acquire(iq, par, start_sample=start)
            meldung(f"  fertig in {erg.rechenzeit:.1f} s, gefunden: "
                    f"{', '.join(str(k.prn) for k in erg.gefunden()) or 'keine'}")
            if nach:
                if erg.versatz_sicher:
                    meldung(f"Nachsuche mit {nach} ms …")
                    neu = nachsuche(erg, iq, nach)
                    meldung(f"  neu gefunden: {', '.join(map(str, neu)) or 'keine'}")
                else:
                    meldung("Nachsuche übersprungen (Versatz unsicher, < 3 Satelliten).")
            return erg, iq, e["datei"]

        self.haupt.starte("Satellitensuche …", arbeit, self.zeige, [self.knopf])

    def zeige(self, r):
        self.erg, self.iq, datei = r
        erg = self.erg
        self.speichern.setEnabled(True)
        self.haupt.acq_dict = erg.als_dict()
        self.haupt.acq_dict["_datei"] = datei
        gef = erg.gefunden()
        txt = f"<b>Gefunden: {len(gef)} Satelliten</b> ({', '.join(str(k.prn) for k in gef)})"
        if erg.versatz_hz is not None:
            txt += (f" &nbsp;·&nbsp; Frequenzversatz {erg.versatz_hz:+.0f} Hz ≈ "
                    f"{erg.versatz_ppm:+.2f} ppm" + ("" if erg.versatz_sicher else " (unsicher)"))
        for h in erg.hinweise:
            txt += f"<br>Hinweis: {h}"
        self.zusammen.setText(txt)
        # Balken
        self.p_balken.clear()
        kan = sorted(erg.kanaele, key=lambda k: k.prn)
        farben = [pg.mkBrush("#2ca02c" if k.ok else ("#ff7f0e" if k.gefunden else "#9a9a9a"))
                  for k in kan]
        self.p_balken.addItem(pg.BarGraphItem(x=[k.prn for k in kan], height=[k.signifikanz for k in kan],
                                              width=0.7, brushes=farben, pens=[None] * len(kan)))
        self.p_balken.addItem(pg.InfiniteLine(pos=erg.parameter.z_schwelle, angle=0,
                                              pen=pg.mkPen("r", style=QtCore.Qt.DashLine)))
        self.p_balken.getAxis("bottom").setTicks([[(p, str(p)) for p in range(1, 33, 2)]])
        # Tabelle
        self.tab.setRowCount(0)
        for k in sorted(erg.kanaele, key=lambda k: -k.signifikanz):
            r = self.tab.rowCount()
            self.tab.insertRow(r)
            werte = [k.prn, k.status + (" (Nachsuche)" if k.nachsuche else ""),
                     f"{k.signifikanz:.1f}", f"{k.ratio:.2f}",
                     f"{k.cn0_dbhz:.1f}" if k.gefunden else "–", f"{k.doppler:+.0f}",
                     f"{k.sat_doppler:+.0f}" if k.sat_doppler is not None else "–",
                     f"{k.code_phase_chips:.2f}", k.hinweis]
            for c, w in enumerate(werte):
                it = _zelle(w, QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter if c in (1, 8)
                            else QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
                if k.ok:
                    _markiere(it, "ok")
                elif k.gefunden:
                    _markiere(it, "fehler")
                self.tab.setItem(r, c, it)
        if self.tab.rowCount():
            self.tab.selectRow(0)

    def auswahl(self):
        if self.erg is None or not self.tab.selectedItems():
            return
        prn = int(self.tab.item(self.tab.currentRow(), 0).text())
        par = self.erg.parameter
        k = self.erg.kanal(prn)
        # Fläche nur für diesen Satelliten nachrechnen (schnell, spart Speicher)
        ms = par.ms
        d = par.dopplers()
        roh = korrelation(self.iq, par.fs, ms, d, [prn], par.code_doppler, [prn])
        s = roh["flaechen"][prn]
        n = s.shape[1]
        g = max(1, n // 512)
        m = (n // g) * g
        s_kl = s[:, :m].reshape(s.shape[0], -1, g).max(axis=2)
        db = 10 * np.log10(s_kl / np.mean(s))
        self.bild.setImage(db.T, levels=(0, max(3.0, float(db.max()))))
        chips = m * F_CHIP / par.fs
        self.bild.setRect(QtCore.QRectF(0, d[0] / 1000, chips, (d[-1] - d[0]) / 1000))
        self.p_flaeche.setTitle(f"Korrelationsfläche PRN {prn} [dB über Mittel]", size="10pt")
        prof = roh["profil"][0]
        self.p_profil.clear()
        self.p_profil.plot(d / 1000, prof / np.median(prof), pen=pg.mkPen("#1f77b4", width=1.5),
                           symbol="o", symbolSize=4)
        self.p_profil.addItem(pg.InfiniteLine(pos=k.doppler / 1000, angle=90,
                                              pen=pg.mkPen("r", style=QtCore.Qt.DotLine)))
        if self.erg.versatz_hz is not None:
            self.p_profil.addItem(pg.InfiniteLine(pos=self.erg.versatz_hz / 1000, angle=90,
                                                  pen=pg.mkPen("#777", style=QtCore.Qt.DashLine)))
        self.p_profil.setTitle(f"PRN {prn}: Doppler-Profil, Peak {k.doppler:+.0f} Hz "
                               "(grau: geschätzter Versatz)", size="10pt")

    def speichere(self):
        if self.erg is None:
            return
        pfad, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Acquisition-Ergebnis speichern", str(self.haupt.vorschlag("acq.json")),
            "JSON (*.json)")
        if pfad:
            with open(pfad, "w", encoding="utf-8") as fh:
                json.dump(self.erg.als_dict(), fh, indent=2, ensure_ascii=False)
            self.haupt.log(f"Gespeichert: {pfad}")


# ---------------------------------------------------------------- Reiter: Tracking

class TrackReiter(QtWidgets.QWidget):
    SPALTEN = ["PRN", "Status", "Dauer [s]", "Bitgrenze", "PLL ab [s]", "C/N0 [dB-Hz]",
               "Lock [%]", "Doppler [Hz]", "Rate [Hz/s]"]

    def __init__(self, haupt):
        super().__init__()
        self.haupt = haupt
        self.spuren = []
        self.par = None
        self.quelle = ""
        lay = QtWidgets.QVBoxLayout(self)
        form = QtWidgets.QHBoxLayout()
        self.dauer = _zahlfeld(0, 0, 36000, 1, 1, "s")
        self.dauer.setSpecialValueText("alles")
        self.koh = QtWidgets.QComboBox()
        self.koh.addItems(["1", "2", "4", "5", "10", "20"])
        self.koh.setCurrentText("10")
        self.bn_pll = _zahlfeld(8.0, 1, 50, 1, 1, "Hz")
        self.bn_dll = _zahlfeld(0.5, 0.05, 10, 2, 0.1, "Hz")
        for name, w, tip in (
                ("Dauer", self.dauer, "verfolgte Zeit ab Start (0 = bis Dateiende)"),
                ("kohärent [ms]", self.koh, "Integration der PLL innerhalb eines Bits"),
                ("PLL-Bandbreite", self.bn_pll, "kleiner = ruhiger, größer = folgt schneller"),
                ("DLL-Bandbreite", self.bn_dll, "Code-Regelschleife (trägergestützt)")):
            box = QtWidgets.QVBoxLayout()
            lbl = QtWidgets.QLabel(name)
            lbl.setToolTip(tip)
            w.setToolTip(tip)
            box.addWidget(lbl)
            box.addWidget(w)
            form.addLayout(box)
        form.addWidget(_hinweis("Startwerte kommen aus der Satellitensuche (wird bei Bedarf "
                                "automatisch ausgeführt). Kanäle laufen parallel auf allen Kernen."), 1)
        self.knopf = QtWidgets.QPushButton("Satelliten verfolgen")
        self.knopf.clicked.connect(self.start)
        self.laden = QtWidgets.QPushButton("Spuren laden …")
        self.laden.clicked.connect(self.lade_npz)
        self.speichern = QtWidgets.QPushButton("Spuren speichern …")
        self.speichern.setEnabled(False)
        self.speichern.clicked.connect(self.speichere)
        knoepfe = QtWidgets.QGridLayout()
        knoepfe.addWidget(self.knopf, 0, 0, 1, 2)
        knoepfe.addWidget(self.laden, 1, 0)
        knoepfe.addWidget(self.speichern, 1, 1)
        form.addLayout(knoepfe)
        lay.addLayout(form)

        self.tab = _tabelle(self.SPALTEN)
        self.tab.setMaximumHeight(170)
        self.tab.itemSelectionChanged.connect(self.zeige_kanal)
        lay.addWidget(self.tab)

        self.unterreiter = QtWidgets.QTabWidget()
        # Übersicht
        ueb = QtWidgets.QWidget()
        g = QtWidgets.QGridLayout(ueb)
        self.p_bits = _plot("Prompt I, 20 ms gemittelt (Vorzeichen = Navigationsbits)", "Zeit [s]")
        self.p_cn0 = _plot("Signalstärke", "Zeit [s]", "C/N0 [dB-Hz]")
        self.p_dopp = _plot("Doppler relativ zum Mittelwert", "Zeit [s]", "Hz")
        self.p_lock = _plot("PLL-Lock-Indikator (1 = eingerastet)", "Zeit [s]", "cos 2Δφ")
        _legende(self.p_cn0)
        for i, p in enumerate((self.p_bits, self.p_cn0, self.p_dopp, self.p_lock)):
            g.addWidget(p, i // 2, i % 2)
        for p in (self.p_cn0, self.p_dopp, self.p_lock):
            p.setXLink(self.p_bits)
        self.unterreiter.addTab(ueb, "Übersicht")
        # Kanal
        kan = QtWidgets.QWidget()
        g2 = QtWidgets.QGridLayout(kan)
        self.p_iq = _plot("Prompt I/Q", "I", "Q")
        self.p_iq.setAspectLocked(True)
        self.p_iqzeit = _plot("Prompt I und Q über die Zeit (kohärente Summen)", "Zeit [s]")
        self.p_epl = _plot("|Early|, |Prompt|, |Late| (50 ms gemittelt)", "Zeit [s]")
        self.p_disk = _plot("Diskriminatoren: DLL [Chips], PLL [Zyklen]", "Zeit [s]")
        _legende(self.p_epl)
        _legende(self.p_disk)
        _legende(self.p_iqzeit)
        for i, p in enumerate((self.p_iq, self.p_iqzeit, self.p_epl, self.p_disk)):
            g2.addWidget(p, i // 2, i % 2)
        self.p_epl.setXLink(self.p_iqzeit)
        self.p_disk.setXLink(self.p_iqzeit)
        self.unterreiter.addTab(kan, "Kanal (in der Tabelle wählen)")
        lay.addWidget(self.unterreiter, 1)

    def parameter(self, e):
        return TrackParameter(fs=e["fs"], fmt=e["format"],
                              dauer=self.dauer.value() or None, koh_ms=int(self.koh.currentText()),
                              bn_pll=self.bn_pll.value(), bn_dll=self.bn_dll.value())

    def start(self, danach=None):
        e = self.haupt.eingabe()
        if not e:
            return
        self._danach = danach
        par = self.parameter(e)
        acq = self.haupt.acq_dict
        acq_reiter = self.haupt.acq_reiter
        acq_par = acq_reiter.parameter(e)
        nach = acq_reiter.nachsuche.value()
        skip = acq_reiter.skip.value()
        datei = e["datei"]
        if acq is not None and acq.get("_datei") != datei:
            acq = None

        def arbeit(meldung):
            nonlocal acq
            erg_acq = None
            if acq is None:
                meldung("Keine Satellitensuche für diese Datei – führe sie zuerst aus …")
                erg_acq, iq = suche_gestuft(datei, e["format"], acq_par, skip_ms=skip,
                                            nachsuche_ms=nach, meldung=meldung)
                acq = erg_acq.als_dict()
                erg_acq = (erg_acq, iq, datei)
            starts = starts_aus_acq(acq)
            if not starts:
                raise SystemExit("Keine Satelliten gefunden – nichts zu verfolgen.")
            meldung(f"Verfolge PRN {', '.join(str(s.prn) for s in starts)} …")
            spuren = verfolge_alle(datei, starts, par, fortschritt=lambda sp: meldung(
                f"  PRN {sp.prn:2d}: {len(sp)} ms in {sp.rechenzeit:.1f} s – {sp.status}"))
            return spuren, erg_acq

        self.haupt.starte("Tracking …", arbeit, self.fertig, [self.knopf, self.laden])
        self.par = par

    def fertig(self, r):
        spuren, erg_acq = r
        if erg_acq is not None:
            self.haupt.acq_reiter.zeige(erg_acq)
        self.quelle = (self.haupt.eingabe(stumm=True) or {}).get("datei", "")
        self.zeige(spuren)
        danach, self._danach = getattr(self, "_danach", None), None
        if danach:
            danach()

    def zeige(self, spuren):
        self.spuren = spuren
        self.speichern.setEnabled(bool(spuren))
        self.tab.setRowCount(0)
        for sp in spuren:
            z = sp.zusammenfassung()
            r = self.tab.rowCount()
            self.tab.insertRow(r)
            werte = [sp.prn, sp.status, f"{z.get('dauer_s', 0):.2f}",
                     "–" if z.get("bitgrenze") is None else z["bitgrenze"],
                     "–" if z.get("pll_ab_s") is None else f"{z['pll_ab_s']:.2f}",
                     "–" if z.get("cn0_mittel_dbhz") is None else f"{z['cn0_mittel_dbhz']:.1f}",
                     f"{100*z.get('lock_anteil', 0):.1f}",
                     f"{np.median(sp.daten['f_traeger']):+.0f}" if len(sp) else "–",
                     "–" if z.get("doppler_rate_hz_s") is None else f"{z['doppler_rate_hz_s']:+.2f}"]
            for c, w in enumerate(werte):
                it = _zelle(w, QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter if c == 1
                            else QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
                ok = sp.status == "verfolgt" and z.get("lock_anteil", 0) > 0.8
                _markiere(it, "ok" if ok else "fehler")
                self.tab.setItem(r, c, it)
        for p in (self.p_bits, self.p_cn0, self.p_dopp, self.p_lock):
            p.clear()
        ticks = []
        for i, sp in enumerate(spuren):
            if len(sp) < 40:
                continue
            farbe = FARBEN[i % len(FARBEN)]
            stift = pg.mkPen(farbe, width=1.5)
            d = sp.daten
            t = sp.t
            # Prompt I über 20 ms gemittelt (ab Bitgrenze), normiert und gestapelt
            b0 = sp.bitgrenze or 0
            nb = (len(sp) - b0) // 20
            if nb > 0:
                ib = d["ip"][b0:b0 + nb * 20].reshape(nb, 20).mean(axis=1)
                tb = t[b0:b0 + nb * 20:20]
                norm = np.percentile(np.abs(ib), 90) or 1.0
                self.p_bits.plot(tb, np.clip(ib / norm, -1.5, 1.5) * 0.35 + i,
                                 pen=pg.mkPen(farbe, width=1), stepMode=None)
            ticks.append((i, f"PRN {sp.prn}"))
            self.p_cn0.plot(t, d["cn0"], pen=stift, name=f"PRN {sp.prn}", connect="finite")
            f = d["f_traeger"]
            self.p_dopp.plot(t, f - np.median(f), pen=stift)
            self.p_lock.plot(t, d["lock"], pen=stift, connect="finite")
        self.p_bits.getAxis("left").setTicks([ticks])
        self.p_dopp.setYRange(-30, 30)
        self.p_lock.setYRange(-0.2, 1.05)
        if self.tab.rowCount():
            self.tab.selectRow(0)

    def zeige_kanal(self):
        if not self.spuren or not self.tab.selectedItems():
            return
        prn = int(self.tab.item(self.tab.currentRow(), 0).text())
        sp = next(s for s in self.spuren if s.prn == prn)
        if len(sp) < 2:
            return
        d, t = sp.daten, sp.t
        for p in (self.p_iq, self.p_iqzeit, self.p_epl, self.p_disk):
            p.clear()
        # Kohärente Summen wie in der PLL (koh ms ab Bitgrenze), sonst 1 ms
        koh = self.par.koh_ms if self.par else int(self.koh.currentText())
        b0 = sp.bitgrenze if sp.bitgrenze is not None else 0
        nb = (len(sp) - b0) // koh
        ip = d["ip"][b0:b0 + nb * koh].reshape(nb, koh).sum(axis=1)
        qp = d["qp"][b0:b0 + nb * koh].reshape(nb, koh).sum(axis=1)
        tb = t[b0:b0 + nb * koh:koh]
        pll = d["modus"][b0:b0 + nb * koh:koh] == MODUS_PLL
        self.p_iq.plot(ip[~pll], qp[~pll], pen=None, symbol="o", symbolSize=3,
                       symbolPen=None, symbolBrush=pg.mkBrush(150, 150, 150, 80))
        self.p_iq.plot(ip[pll], qp[pll], pen=None, symbol="o", symbolSize=3,
                       symbolPen=None, symbolBrush=pg.mkBrush(31, 119, 180, 110))
        self.p_iq.setTitle(f"PRN {prn}: Prompt I/Q als {koh}-ms-Summen – eingerastet: "
                           "zwei Wolken auf der I-Achse", size="10pt")
        self.p_iqzeit.plot(tb, ip, pen=pg.mkPen("#1f77b4", width=1), name="I")
        self.p_iqzeit.plot(tb, qp, pen=pg.mkPen("#ff7f0e", width=1), name="Q")

        def glatt(x, n=50):
            return np.convolve(x, np.ones(n) / n, mode="same")
        for (ki, kq, name, farbe) in (("ie", "qe", "Early", "#2ca02c"),
                                      ("ip", "qp", "Prompt", "#1f77b4"),
                                      ("il", "ql", "Late", "#d62728")):
            self.p_epl.plot(t, glatt(np.hypot(d[ki], d[kq])), pen=pg.mkPen(farbe, width=1.5), name=name)
        self.p_disk.plot(t, d["e_dll"], pen=pg.mkPen("#1f77b4", width=1), name="DLL", connect="finite")
        self.p_disk.plot(t, d["e_pll"], pen=pg.mkPen("#ff7f0e", width=1), name="PLL", connect="finite")
        self.p_disk.setYRange(-0.3, 0.3)

    def speichere(self):
        if not self.spuren:
            return
        pfad, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Spuren speichern", str(self.haupt.vorschlag("spur.npz")), "NumPy (*.npz)")
        if pfad:
            e = self.haupt.eingabe(stumm=True) or {}
            speichere(pfad, self.spuren, self.par or TrackParameter(), e.get("datei", ""))
            self.haupt.log(f"Gespeichert: {pfad}")

    def lade_npz(self):
        pfad, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "Spuren laden", str(self.haupt.vorschlag("")), "NumPy (*.npz)")
        if pfad:
            spuren, meta = lade(pfad)
            self.haupt.log(f"Spuren geladen: {pfad} (Quelle {meta.get('quelle')})")
            self.quelle = meta.get("quelle") or ""
            self.zeige(spuren)


# ---------------------------------------------------------------- Reiter: Navigation

class NavReiter(QtWidgets.QWidget):
    SPALTEN = ["PRN", "Status", "Bits", "Subframes", "Wörter ok", "Woche", "erste Sendezeit"]

    def __init__(self, haupt):
        super().__init__()
        self.haupt = haupt
        self.kanaele = []
        self.quelle = ""
        lay = QtWidgets.QVBoxLayout(self)
        kopf = QtWidgets.QHBoxLayout()
        kopf.addWidget(_hinweis(
            "Fasst je 20 Codeperioden zu einem Navigationsbit zusammen, sucht die Präambel "
            "10001011, prüft die Parität jedes Worts und liest Sendezeit (TOW), Woche, "
            "Uhrkorrektur und Ephemeriden. Eine vollständige Ephemeride (Subframe 1–3) "
            "braucht 18 s am Stück – Aufnahmen ab etwa 40 s verwenden. Ohne Tracking-"
            "Ergebnis wird zuerst verfolgt."), 1)
        self.knopf = QtWidgets.QPushButton("Navigationsnachricht dekodieren")
        self.knopf.clicked.connect(self.start)
        self.speichern = QtWidgets.QPushButton("Ergebnis speichern …")
        self.speichern.setEnabled(False)
        self.speichern.clicked.connect(self.speichere)
        kn = QtWidgets.QVBoxLayout()
        kn.addWidget(self.knopf)
        kn.addWidget(self.speichern)
        kopf.addLayout(kn)
        lay.addLayout(kopf)

        self.tab = _tabelle(self.SPALTEN)
        self.tab.setMaximumHeight(170)
        self.tab.itemSelectionChanged.connect(self.zeige_kanal)
        lay.addWidget(self.tab)

        split = QtWidgets.QSplitter(QtCore.Qt.Vertical)
        self.p_bits = _plot("Navigationsbits und erkannte Subframes "
                            "(Farbe = Subframe 1–5, rot = Paritätsfehler)", "Zeit [s]")
        split.addWidget(self.p_bits)
        self.baum = QtWidgets.QTreeWidget()
        self.baum.setHeaderLabels(["Feld", "Wert", "Einheit"])
        self.baum.header().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
        split.addWidget(self.baum)
        split.setSizes([460, 200])
        lay.addWidget(split, 1)

    def start(self):
        tr = self.haupt.track_reiter
        if not tr.spuren:
            self.haupt.log("Noch kein Tracking für diese Datei – verfolge zuerst …")
            tr.start(danach=self.dekodiere)
        else:
            self.dekodiere()

    def dekodiere(self):
        tr = self.haupt.track_reiter
        if not tr.spuren:
            return
        self.quelle = tr.quelle
        self.kanaele = nav.dekodiere(tr.spuren, nav.referenz_aus_datei(self.quelle))
        self.fs = tr.spuren[0].fs
        for k in self.kanaele:
            self.haupt.log(f"  PRN {k.prn:2d}: {len(k.subframes)} Subframes, "
                           f"{k.woerter - k.paritaetsfehler}/{k.woerter} Wörter ok – {k.hinweis}")
        self.zeige()

    def zeige(self):
        self.speichern.setEnabled(bool(self.kanaele))
        self.tab.setRowCount(0)
        for k in self.kanaele:
            r = self.tab.rowCount()
            self.tab.insertRow(r)
            zm = k.zeitmarke()
            werte = [k.prn, k.hinweis, len(k.strom),
                     " ".join(str(sf.id) + ("" if sf.ok else "*") for sf in k.subframes) or "–",
                     f"{k.woerter - k.paritaetsfehler}/{k.woerter}" if k.woerter else "–",
                     "–" if k.woche is None else k.woche,
                     nav.gps_zeit_text(k.woche, zm["tow_s"]) if zm else "–"]
            for c, w in enumerate(werte):
                it = _zelle(w, QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter if c in (1, 3, 6)
                            else QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
                _markiere(it, "ok" if k.ephemeride else ("teil" if k.subframes else "fehler"))
                self.tab.setItem(r, c, it)
        self.zeichne()
        if self.tab.rowCount():
            self.tab.selectRow(0)

    def zeichne(self):
        p = self.p_bits
        p.clear()
        ticks = []
        sf_farben = {1: "#4c9be8", 2: "#59c07a", 3: "#e8b04c", 4: "#b07ad8", 5: "#9aa4ad"}
        for i, k in enumerate(self.kanaele):
            ticks.append((i, f"PRN {k.prn}"))
            st = k.strom
            if len(st) == 0:
                continue
            t = st.sample / self.fs
            dt = 0.02
            for sf in k.subframes:
                n = min(nav.BITS_PRO_WORT * len(sf.paritaet), len(st) - sf.bit)
                farbe = QtGui.QColor(sf_farben[sf.id])
                farbe.setAlpha(70)
                p.addItem(pg.BarGraphItem(x0=[t[sf.bit]], width=[n * dt], y0=[i - 0.45],
                                          height=[0.9], brush=farbe, pen=pg.mkPen(None)))
                for w, ok in enumerate(sf.paritaet):
                    if not ok:
                        a = sf.bit + w * nav.BITS_PRO_WORT
                        p.addItem(pg.BarGraphItem(x0=[t[a]], width=[nav.BITS_PRO_WORT * dt],
                                                  y0=[i - 0.45], height=[0.9],
                                                  brush=pg.mkBrush(230, 60, 60, 110),
                                                  pen=pg.mkPen(None)))
                txt = pg.TextItem(f"SF {sf.id} · TOW {sf.tow_s:.0f}", color="#333", anchor=(0, 0))
                f = txt.textItem.font()
                f.setPointSizeF(8)
                txt.setFont(f)
                txt.setPos(t[sf.bit], i + 0.45)
                p.addItem(txt)
            norm = np.percentile(np.abs(st.weich), 90) or 1.0
            y = np.clip(st.weich / norm, -1.5, 1.5) * 0.22 + i - 0.05
            p.plot(t, y, pen=None, symbol="o", symbolSize=3, symbolBrush="k", symbolPen=None)
        p.getAxis("left").setTicks([ticks])
        p.setYRange(-0.5, max(1, len(self.kanaele)) - 0.5, padding=0.02)

    def zeige_kanal(self):
        self.baum.clear()
        if not self.kanaele or not self.tab.selectedItems():
            return
        prn = int(self.tab.item(self.tab.currentRow(), 0).text())
        k = next(x for x in self.kanaele if x.prn == prn)
        einheiten = {n: t[4] for tab in list(nav.FELDER_SF.values()) +
                     [nav.FELDER_IONO_UTC, nav.FELDER_SEITE] for n, t in tab.items()}

        def zeile(eltern, feld, wert="", einheit=""):
            it = QtWidgets.QTreeWidgetItem([str(feld), str(wert), einheit])
            it.setTextAlignment(1, QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
            (eltern.addChild(it) if eltern else self.baum.addTopLevelItem(it))
            return it

        def wert_text(v):
            return str(v) if isinstance(v, int) else f"{v:.12g}"

        zm = k.zeitmarke()
        if zm:
            z = zeile(None, "Zeitmarke", f"Bit {zm['bit']} bei Sample {zm['sample']:.1f}")
            zeile(z, "gesendet (Sekunde der Woche)", f"{zm['tow_s']:.0f}", "s")
            zeile(z, "GPS-Zeit", nav.gps_zeit_text(k.woche, zm["tow_s"]))
            z.setExpanded(True)
        if k.ephemeride:
            e = k.ephemeride
            z = zeile(None, "Ephemeride (vollständig)", f"IODE {e['iode']}")
            for name, v in e.items():
                zeile(z, name, wert_text(v) if v is not None else "–", einheiten.get(name, ""))
            if zm:
                zeile(z, "Uhrkorrektur Δt_SV bei der Zeitmarke",
                      f"{nav.uhrkorrektur(e, zm['tow_s']) * 1e6:+.3f}", "µs")
            z.setExpanded(True)
        for sf in k.subframes:
            par = "".join("✓" if x else "✗" for x in sf.paritaet)
            z = zeile(None, f"Subframe {sf.id}", f"TOW {sf.tow_s:.0f} s · Parität {par}")
            zeile(z, "erstes Bit", sf.bit)
            zeile(z, "Polarität", "invertiert" if sf.invertiert else "normal")
            for name, v in sf.felder.items():
                zeile(z, name, wert_text(v), einheiten.get(name, ""))
        if not k.subframes:
            zeile(None, k.hinweis)

    def speichere(self):
        if not self.kanaele:
            return
        pfad, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Navigationsdaten speichern", str(self.haupt.vorschlag("nav.json")), "JSON (*.json)")
        if pfad:
            with open(pfad, "w", encoding="utf-8") as fh:
                json.dump(nav.ergebnis_dict(self.kanaele, self.quelle), fh, indent=2,
                          ensure_ascii=False)
            self.haupt.log(f"Gespeichert: {pfad}")


# ---------------------------------------------------------------- Reiter: Position

class PosReiter(QtWidgets.QWidget):
    def __init__(self, haupt):
        super().__init__()
        self.haupt = haupt
        self.loesungen = []
        self.zus = None
        einst = haupt.einst
        lay = QtWidgets.QVBoxLayout(self)
        kopf = QtWidgets.QHBoxLayout()
        self.intervall = _zahlfeld(1.0, 0.1, 10, 1, 0.5, "s")
        self.maske = _zahlfeld(5.0, 0, 40, 0, 5, "°")
        self.referenz = QtWidgets.QLineEdit(str(einst.value("position/referenz", "JO31jf")))
        self.referenz.setMaximumWidth(90)
        self.iono = QtWidgets.QCheckBox("Ionosphäre")
        self.iono.setChecked(True)
        self.tropo = QtWidgets.QCheckBox("Troposphäre")
        self.tropo.setChecked(True)
        for name, w, tip in (("Epochenabstand", self.intervall, "eine Lösung je Intervall"),
                             ("Elevationsmaske", self.maske, "tiefere Satelliten verwerfen"),
                             ("Referenz-Locator", self.referenz,
                              "bekannter Standort für die Plausibilitätsprüfung (leer = keine)")):
            v = QtWidgets.QVBoxLayout()
            lbl = QtWidgets.QLabel(name)
            lbl.setToolTip(tip)
            w.setToolTip(tip)
            v.addWidget(lbl)
            v.addWidget(w)
            kopf.addLayout(v)
        v = QtWidgets.QVBoxLayout()
        v.addWidget(self.iono)
        v.addWidget(self.tropo)
        kopf.addLayout(v)
        kopf.addWidget(_hinweis(
            "Pseudoentfernungen aus Tracking (Codeperioden) und Navigationsdaten (Sendezeit), "
            "Korrekturen für Satellitenuhr, Erddrehung, Ionosphäre und Troposphäre, Lösung nach "
            "kleinsten Quadraten. Braucht ≥ 4 Satelliten mit vollständiger Ephemeride; fehlende "
            "Schritte laufen automatisch vorher."), 1)
        kn = QtWidgets.QVBoxLayout()
        self.knopf = QtWidgets.QPushButton("Position bestimmen")
        self.knopf.clicked.connect(self.start)
        self.speichern = QtWidgets.QPushButton("Ergebnis speichern …")
        self.speichern.setEnabled(False)
        self.speichern.clicked.connect(self.speichere)
        kn.addWidget(self.knopf)
        kn.addWidget(self.speichern)
        kopf.addLayout(kn)
        lay.addLayout(kopf)

        split = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
        self.text = QtWidgets.QLabel("–")
        self.text.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        self.text.setWordWrap(True)
        self.text.setAlignment(QtCore.Qt.AlignTop | QtCore.Qt.AlignLeft)
        rollen = QtWidgets.QScrollArea()
        rollen.setWidgetResizable(True)
        rollen.setWidget(self.text)
        split.addWidget(rollen)
        rechts = QtWidgets.QWidget()
        g = QtWidgets.QGridLayout(rechts)
        g.setContentsMargins(0, 0, 0, 0)
        self.p_himmel = _plot("Himmelsansicht (Mitte = Zenit, Kreise 30°/60°)")
        self.p_himmel.setAspectLocked(True)
        self.p_himmel.hideAxis("bottom")
        self.p_himmel.hideAxis("left")
        self.p_himmel.showGrid(False, False)
        self.p_wolke = _plot("Position je Epoche relativ zum Mittel", "Ost [m]", "Nord [m]")
        self.p_wolke.setAspectLocked(True)
        self.p_res = _plot("Residuen (gemessen − berechnet)", "Zeit [s]", "m")
        _legende(self.p_res)
        g.addWidget(self.p_himmel, 0, 0)
        g.addWidget(self.p_wolke, 0, 1)
        g.addWidget(self.p_res, 1, 0, 1, 2)
        g.setRowStretch(0, 3)
        g.setRowStretch(1, 2)
        split.addWidget(rechts)
        split.setSizes([480, 900])
        lay.addWidget(split, 1)

    def start(self):
        tr, nr = self.haupt.track_reiter, self.haupt.nav_reiter
        if nr.kanaele and tr.spuren and nr.quelle == tr.quelle:
            self.rechne()
        elif tr.spuren:
            nr.dekodiere()
            self.rechne()
        else:
            self.haupt.log("Noch kein Tracking für diese Datei – suche und verfolge zuerst …")
            tr.start(danach=lambda: (nr.dekodiere(), self.rechne()))

    def rechne(self):
        tr, nr = self.haupt.track_reiter, self.haupt.nav_reiter
        if not tr.spuren or not nr.kanaele:
            return
        kan, hinweise = po.kanaele_aus(tr.spuren, nr.kanaele)
        iono = next((k.iono_utc for k in nr.kanaele if k.iono_utc), None)
        if self.iono.isChecked() and iono is None:
            hinweise.append("keine Ionosphärenparameter empfangen – Klobuchar mit Standardwerten")
        for h in hinweise:
            self.haupt.log("  " + h)
        if len(kan) < 4:
            self.text.setText(f"<b>Keine Position:</b> nur {len(kan)} Satellit(en) mit Zeitmarke "
                              "und vollständiger Ephemeride, nötig sind 4.<br>"
                              + "<br>".join(hinweise)
                              + "<br>Tipp: Aufnahme von mindestens 40 s verwenden.")
            self.loesungen, self.zus = [], None
            self.speichern.setEnabled(False)
            return
        kor = po.Korrekturen(ionosphaere=self.iono.isChecked(),
                             troposphaere=self.tropo.isChecked(), iono_parameter=iono)
        self.fs = tr.spuren[0].fs
        self.loesungen = po.positionen(kan, self.fs, self.intervall.value(), kor,
                                       self.maske.value())
        ref = self.referenz.text().strip() or None
        self.haupt.einst.setValue("position/referenz", self.referenz.text().strip())
        if ref:
            try:
                po.maidenhead_feld(ref)
            except (ValueError, IndexError):
                self.haupt.log(f"Referenz-Locator '{ref}' ungültig – keine Prüfung")
                ref = None
        woche = next((k.woche for k in nr.kanaele if k.woche is not None), None)
        self.zus = po.zusammenfassung(self.loesungen, ref, woche,
                                      iono["dt_ls"] if iono else None, kan) if self.loesungen else None
        self.hinweise = hinweise
        self.quelle = tr.quelle
        self.zeige()

    def zeige(self):
        z = self.zus
        self.speichern.setEnabled(bool(z))
        for p in (self.p_himmel, self.p_wolke, self.p_res):
            p.clear()
        if not z:
            self.text.setText("<b>Keine Lösung gefunden.</b>")
            return
        st, d = z["streuung_m"], z["dop"]
        zeilen = [
            f"<span style='font-size:15pt'><b>{z['breite']:.6f}° N &nbsp; {z['laenge']:.6f}° O"
            f"</b></span>",
            f"<span style='font-size:13pt'>Locator <b>{z['locator']}</b> &nbsp; Höhe "
            f"{z['hoehe']:.0f} m (Ellipsoid)</span>",
            f"Mittel über {z['epochen']} Epochen, Satelliten {', '.join(map(str, z['satelliten']))}",
            f"Streuung: Ost {st['ost']:.1f} m · Nord {st['nord']:.1f} m · Höhe {st['oben']:.1f} m",
            f"DOP: PDOP {d['pdop']:.1f} · HDOP {d['hdop']:.1f} · VDOP {d['vdop']:.1f} · "
            f"TDOP {d['tdop']:.1f}",
            f"Zeit: {z['gps_zeit']} = <b>{z['utc']}</b>",
            f"Empfängeruhr-Drift {z['uhrdrift_ppm']:+.3f} ppm" if z.get("uhrdrift_ppm") is not None
            else "",
        ]
        if z.get("pruefung"):
            zeilen.append("<br><b>Plausibilität:</b>")
            for p in z["pruefung"]:
                farbe = _farbe("gruen") if p["ok"] else _farbe("rot")
                zeilen.append(f"<span style='color:{farbe}'>{'✓' if p['ok'] else '✗'}</span> "
                              f"{p['text']}")
        self.text.setText("<br>".join(x for x in zeilen if x))
        self.haupt.log(f"Position: {z['breite']:.6f}° {z['laenge']:.6f}° {z['locator']}, "
                       f"Höhe {z['hoehe']:.0f} m, PDOP {d['pdop']:.1f}")
        # Himmelsansicht
        mitte = self.loesungen[len(self.loesungen) // 2]
        _himmel(self.p_himmel, {p: (az, el, "#1f77b4" if p in mitte.sats else "#d62728")
                                for p, (az, el) in mitte.az_el.items()})
        # Wolke
        mittel = np.array(z["ecef"])
        r = po.enu_matrix(z["breite"], z["laenge"])
        enu = np.array([r @ (l.ecef - mittel) for l in self.loesungen])
        t = np.array([l.sample / self.fs for l in self.loesungen])
        farben = [pg.intColor(int(255 * (x - t[0]) / max(t[-1] - t[0], 1e-9)), 300, maxValue=200)
                  for x in t]
        self.p_wolke.addItem(pg.ScatterPlotItem(enu[:, 0], enu[:, 1], size=7, brush=farben,
                                                pen=None))
        self.p_wolke.plot([0], [0], pen=None, symbol="+", symbolSize=18, symbolBrush="r",
                          symbolPen=pg.mkPen("r", width=2))
        weite = max(30.0, 1.3 * float(np.abs(enu[:, :2]).max()))
        self.p_wolke.setRange(xRange=(-weite, weite), yRange=(-weite, weite))
        # Residuen
        prns = sorted({p for l in self.loesungen for p in l.residuen})
        for i, p in enumerate(prns):
            tt = [l.sample / self.fs for l in self.loesungen if p in l.residuen]
            rr = [l.residuen[p] for l in self.loesungen if p in l.residuen]
            self.p_res.plot(tt, rr, pen=pg.mkPen(FARBEN[i % len(FARBEN)], width=1.5),
                            name=f"PRN {p}")

    def speichere(self):
        if not self.zus:
            return
        pfad, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Position speichern", str(self.haupt.vorschlag("position.json")), "JSON (*.json)")
        if pfad:
            with open(pfad, "w", encoding="utf-8") as fh:
                json.dump(po.ergebnis_dict(self.loesungen, self.zus, self.quelle, self.hinweise),
                          fh, indent=2, ensure_ascii=False)
            self.haupt.log(f"Gespeichert: {pfad}")


# ---------------------------------------------------------------- Reiter: Live

class LiveArbeiter(QtCore.QThread):
    """Führt den Live-Empfänger in einem eigenen Thread aus."""
    zustand = QtCore.Signal(object)

    def __init__(self, empfaenger, eltern=None):
        super().__init__(eltern)
        self.emp = empfaenger
        self.stopp = threading.Event()

    def run(self):
        try:
            self.emp.lauf(self.stopp, self.zustand.emit, takt=0.5)
        except Exception as e:                       # pragma: no cover - Anzeige
            self.zustand.emit({"beendet": True, "fehler": f"{type(e).__name__}: {e}"})


class LiveReiter(QtWidgets.QWidget):
    QUELLEN = ("HackRF (live)", "Aufnahme wiedergeben – Echtzeit",
               "Aufnahme wiedergeben – so schnell wie möglich")
    SPALTEN = ("PRN", "Zustand", "C/N0 [dB-Hz]", "Doppler [Hz]", "Lock", "Subframes",
               "Ephemeride", "Azimut", "Elevation", "Residuum [m]")
    W_SPALTEN = ("Prüfung", "Art", "jetzt", "höchste", "Befund")

    def __init__(self, haupt):
        super().__init__()
        self.haupt = haupt
        self.arbeiter = None
        einst = haupt.einst
        lay = QtWidgets.QVBoxLayout(self)
        kopf = QtWidgets.QHBoxLayout()
        self.quelle = QtWidgets.QComboBox()
        self.quelle.addItems(self.QUELLEN)
        self.quelle.setCurrentIndex(int(einst.value("live/quelle", 0)))
        self.mitschnitt = QtWidgets.QCheckBox("Rohdaten mitschneiden")
        self.mitschnitt.setToolTip("schreibt die IQ-Daten nebenbei in eine Datei "
                                   "(8 MB/s bei 4 MS/s), Ordner wie die gewählte Aufnahme")
        self.speicher = QtWidgets.QCheckBox("Ephemeriden-Zwischenspeicher")
        self.speicher.setChecked(einst.value("live/speicher", "true") in ("true", True))
        self.speicher.setToolTip("Bahndaten speichern und beim nächsten Start verwenden "
                                 "(gültig 2 h) – erste Position nach wenigen Sekunden.\n"
                                 "Bei der Wiedergabe von Aufnahmen nicht verwendet.\n"
                                 + live.standard_speicherpfad())
        self.knopf = QtWidgets.QPushButton("Start")
        self.knopf.setMinimumWidth(110)
        self.knopf.clicked.connect(self.knopf_gedrueckt)
        kopf.addWidget(QtWidgets.QLabel("Quelle"))
        kopf.addWidget(self.quelle)
        self.waechter_an = QtWidgets.QCheckBox("Wächter")
        self.waechter_an.setChecked(einst.value("live/waechter", "true") in ("true", True))
        self.waechter_an.setToolTip("Störungs- und Spoofing-Wächter: Pegel, Spektrum, C/N0, "
                                    "doppelte Korrelationsspitzen, Position, Zeit, Bahndaten")
        kopf.addWidget(self.mitschnitt)
        kopf.addWidget(self.speicher)
        kopf.addWidget(self.waechter_an)
        kopf.addWidget(_hinweis(
            "Live-Betrieb: Suche, Tracking, Navigationsdaten und Position laufen fortlaufend. "
            "HackRF-Verstärkung wie im Reiter „1 · Aufnahme“; nur Empfang. Ohne gespeicherte "
            "Ephemeriden dauert die erste Position 30–40 s."), 1)
        kopf.addWidget(self.knopf)
        lay.addLayout(kopf)
        self.status = QtWidgets.QLabel("–")
        zeile = QtWidgets.QHBoxLayout()
        zeile.addWidget(self.status, 1)
        self.ampel = QtWidgets.QLabel("")
        self.ampel.setToolTip("Gesamtbild des Wächters – Einzelheiten in der Tabelle "
                              "„Wächter“ links unten")
        zeile.addWidget(self.ampel)
        lay.addLayout(zeile)

        split = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
        links = QtWidgets.QWidget()
        ll = QtWidgets.QVBoxLayout(links)
        ll.setContentsMargins(0, 0, 0, 0)
        self.text = QtWidgets.QLabel("Bereit.")
        self.text.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        self.text.setWordWrap(True)
        self.text.setAlignment(QtCore.Qt.AlignTop | QtCore.Qt.AlignLeft)
        ll.addWidget(self.text, 1)
        self.tabelle = QtWidgets.QTableWidget(0, len(self.SPALTEN))
        self.tabelle.setHorizontalHeaderLabels(self.SPALTEN)
        self.tabelle.verticalHeader().hide()
        self.tabelle.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.tabelle.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
        ll.addWidget(self.tabelle, 1)
        ll.addWidget(QtWidgets.QLabel("<b>Wächter</b> – Störung (Jamming) und Täuschung (Spoofing)"))
        self.w_tabelle = QtWidgets.QTableWidget(0, len(self.W_SPALTEN))
        self.w_tabelle.setHorizontalHeaderLabels(self.W_SPALTEN)
        self.w_tabelle.verticalHeader().hide()
        self.w_tabelle.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        kopf_w = self.w_tabelle.horizontalHeader()
        kopf_w.setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
        kopf_w.setStretchLastSection(True)
        ll.addWidget(self.w_tabelle, 1)
        split.addWidget(links)
        rechts = QtWidgets.QWidget()
        g = QtWidgets.QVBoxLayout(rechts)
        g.setContentsMargins(0, 0, 0, 0)
        self.p_himmel = _plot("Himmelsansicht (blau benutzt, grau ohne Ephemeride, rot verworfen)")
        self.p_himmel.setAspectLocked(True)
        self.p_himmel.hideAxis("bottom")
        self.p_himmel.hideAxis("left")
        self.p_himmel.showGrid(False, False)
        self.p_wolke = _plot("Positionen relativ zum gleitenden Mittel", "Ost [m]", "Nord [m]")
        self.p_wolke.setAspectLocked(True)
        g.addWidget(self.p_himmel, 1)
        g.addWidget(self.p_wolke, 1)
        split.addWidget(rechts)
        split.setSizes([800, 500])
        lay.addWidget(split, 1)
        _himmel(self.p_himmel, {})

    # ---- Start/Stopp
    def knopf_gedrueckt(self):
        if self.arbeiter is not None:
            self.stoppe()
        else:
            self.starte()

    def starte(self, programm=None):
        h = self.haupt
        art = self.quelle.currentIndex()
        h.einst.setValue("live/quelle", art)
        h.einst.setValue("live/speicher", self.speicher.isChecked())
        h.einst.setValue("live/waechter", self.waechter_an.isChecked())
        speicher = live.standard_speicherpfad() if self.speicher.isChecked() else None
        try:
            if art == 0:
                par = h.aufnahme_reiter.aufnahme_parameter()
                mit = None
                if self.mitschnitt.isChecked():
                    mit = str(h.vorschlag(time.strftime("gps_live_%Y%m%d_%H%M%S.bin")))
                quelle = live.HackRFQuelle(par, mitschnitt=mit, programm=programm)
                h.log("Live mit HackRF (nur Empfang): " + " ".join(quelle.befehl))
                if mit:
                    h.log(f"  Mitschnitt: {mit}")
            else:
                e = h.eingabe()
                if e is None:
                    return
                quelle = live.DateiQuelle(e["datei"], e["fs"], e["format"],
                                          tempo=1.0 if art == 1 else 0.0)
                speicher = None
                h.log(f"Live-Wiedergabe: {e['datei']}")
        except (FileNotFoundError, ValueError) as ex:
            QtWidgets.QMessageBox.warning(self, "GPS-Lab", str(ex))
            return
        lp = live.LiveParameter(fs=quelle.fs, speicher=speicher,
                                referenz=h.pos_reiter.referenz.text().strip() or None,
                                maske_grad=h.pos_reiter.maske.value(),
                                ionosphaere=h.pos_reiter.iono.isChecked(),
                                troposphaere=h.pos_reiter.tropo.isChecked(),
                                warte_auf_suche=art == 2,
                                waechter=self.waechter_an.isChecked())
        self.arbeiter = LiveArbeiter(live.LiveEmpfaenger(quelle, lp), self)
        self.arbeiter.zustand.connect(self.zeige)
        self.arbeiter.finished.connect(self._beendet)
        self.knopf.setText("Stopp")
        self.quelle.setEnabled(False)
        self.text.setText("Läuft – Satellitensuche …")
        self.arbeiter.start()

    def stoppe(self, warten=False):
        if self.arbeiter is not None:
            self.arbeiter.stopp.set()
            if warten:
                self.arbeiter.wait(8000)

    def _beendet(self):
        self.arbeiter = None
        self.knopf.setText("Start")
        self.quelle.setEnabled(True)

    # ---- Anzeige
    def zeige(self, z: dict):
        h = self.haupt
        for m in z.get("meldungen", []):
            h.log("  " + m.strip())
        if z.get("fehler"):
            h.log("FEHLER: " + z["fehler"])
        if "laufzeit_s" not in z:
            self.status.setText(z.get("fehler") or "beendet")
            return
        teile = [f"{z['quelle']}: {z['laufzeit_s']:.0f} s"]
        if z["pegel_dbfs"] is not None:
            teile.append(f"Pegel {z['pegel_dbfs']:.1f} dBFS")
        if z["auslastung"] is not None:
            teile.append(f"Rechenlast {100 * z['auslastung']:.0f} % eines Kerns")
        if z["verworfen_s"] or z["luecken_s"]:
            rot = _farbe("rot")
            teile.append(f"<span style='color:{rot}'>verworfen {z['verworfen_s']:.1f} s</span>")
        if z["suche_laeuft"]:
            teile.append("Satellitensuche läuft")
        if z.get("beendet"):
            teile.append("<b>beendet</b>")
        self.status.setText(" · ".join(teile))
        self._zeige_waechter(z.get("waechter"))

        # Kanaltabelle
        kan = z["kanaele"]
        self.tabelle.setRowCount(len(kan))
        for i, k in enumerate(kan):
            werte = (str(k["prn"]), k["zustand"],
                     "–" if k["cn0"] is None else f"{k['cn0']:.1f}",
                     "–" if k["doppler"] is None else f"{k['doppler']:+.0f}",
                     "–" if k["lock"] is None else f"{k['lock']:.2f}",
                     str(k["subframes"]), k["ephemeride"] or "–",
                     "–" if k["az"] is None else f"{k['az']:.0f}°",
                     "–" if k["el"] is None else f"{k['el']:.0f}°",
                     "–" if k["residuum"] is None else f"{k['residuum']:+.1f}")
            for j, w in enumerate(werte):
                it = QtWidgets.QTableWidgetItem(w)
                if j != 1:
                    it.setTextAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
                if k["benutzt"]:
                    it.setForeground(QtGui.QColor(_farbe("gruen")))
                self.tabelle.setItem(i, j, it)

        # Position
        l, zz = z["loesung"], z["zusammenfassung"]
        if l is None:
            zeilen = ["<span style='font-size:14pt'>Noch keine Position</span>",
                      z["hinweis"] or ""]
        else:
            d = l["dop"]
            alt = l["alter_s"] > 5
            grau = _farbe("grau")
            kopf = (f"<span style='color:{_farbe('rot')}'><b>Letzte Position vor "
                    f"{l['alter_s']:.0f} s</b> – zurzeit keine Lösung: {z['hinweis']}</span>"
                    if alt else "")
            zeilen = [
                kopf,
                f"<span style='font-size:15pt{'; color:' + grau if alt else ''}'><b>"
                f"{l['breite']:.6f}° N &nbsp; {l['laenge']:.6f}° O</b></span>",
                f"<span style='font-size:13pt'>Locator <b>{l['locator']}</b> &nbsp; Höhe "
                f"{l['hoehe']:.0f} m &nbsp; <b>{l['uhrzeit_utc']} UTC</b></span>",
                f"{len(l['satelliten'])} Satelliten ({', '.join(map(str, l['satelliten']))}) · "
                f"PDOP {d['pdop']:.1f} · HDOP {d['hdop']:.1f} · Residuen {l['rms']:.1f} m",
                f"Erste Position nach {z['erste_position_s']:.1f} s",
            ]
            if zz:
                st = zz["streuung_m"]
                zeilen.append(f"Mittel der letzten {zz['epochen']} Lösungen: {zz['breite']:.6f}° "
                              f"{zz['laenge']:.6f}° {zz['locator']} · Streuung O/N/H "
                              f"{st['ost']:.1f}/{st['nord']:.1f}/{st['oben']:.1f} m")
                if zz.get("uhrdrift_ppm") is not None:
                    zeilen.append(f"Empfängeruhr-Drift {zz['uhrdrift_ppm']:+.3f} ppm")
                for p in zz.get("pruefung", []):
                    farbe = _farbe("gruen") if p["ok"] else _farbe("rot")
                    zeilen.append(f"<span style='color:{farbe}'>{'✓' if p['ok'] else '✗'}</span> "
                                  f"{p['text']}")
        self.text.setText("<br>".join(x for x in zeilen if x))

        # Himmelsansicht
        sats = {}
        for k in kan:
            if k["az"] is None:
                continue
            verworfen = l is not None and k["prn"] in l["verworfen"]
            farbe = "#d62728" if verworfen else ("#1f77b4" if k["benutzt"] else "#999999")
            sats[k["prn"]] = (k["az"], k["el"], farbe)
        _himmel(self.p_himmel, sats)

        # Positionswolke relativ zum gleitenden Mittel
        self.p_wolke.clear()
        if zz and z["punkte"]:
            pkt = np.array(z["punkte"])
            r = po.enu_matrix(zz["breite"], zz["laenge"])
            enu = (pkt[:, :3] - np.array(zz["ecef"])) @ r.T
            t = pkt[:, 3]
            farben = [pg.intColor(int(255 * (x - t[0]) / max(t[-1] - t[0], 1e-9)), 300,
                                  maxValue=200) for x in t]
            self.p_wolke.addItem(pg.ScatterPlotItem(enu[:, 0], enu[:, 1], size=6, brush=farben,
                                                    pen=None))
            self.p_wolke.plot([enu[-1, 0]], [enu[-1, 1]], pen=None, symbol="o", symbolSize=12,
                              symbolBrush=None, symbolPen=pg.mkPen("k", width=2))
            self.p_wolke.plot([0], [0], pen=None, symbol="+", symbolSize=18,
                              symbolPen=pg.mkPen("r", width=2))
            weite = max(30.0, 1.2 * float(np.abs(enu[-120:, :2]).max()))
            self.p_wolke.setRange(xRange=(-weite, weite), yRange=(-weite, weite))


    def _zeige_waechter(self, w):
        from .waechter import STUFEN
        if not w:
            self.ampel.setText("")
            self.w_tabelle.setRowCount(0)
            return
        farbe = (_farbe("gruen"), _farbe("orange"), _farbe("rot"))[w["stufe"]]
        hoechste = w.get("hoechste", w["stufe"])
        nachher = "" if hoechste <= w["stufe"] else \
            f" <span style='color:{_farbe('grau')}'>(zwischendurch {STUFEN[hoechste]})</span>"
        self.ampel.setText(f"<span style='color:{farbe}; font-size:16pt'>●</span> "
                           f"<b>Wächter: {w['text']}</b>{nachher}")
        pr = w["pruefungen"]
        self.w_tabelle.setRowCount(len(pr))
        for i, p in enumerate(pr):
            if p["aktiv"]:
                befund = p["text"]
                if p["max_stufe"] > p["stufe"]:
                    befund += f"  ·  zuvor: {p['max_text']}"
                if p.get("folge"):
                    befund += "  (Folge der Störung)"
                werte = (p["name"], p["art"], STUFEN[p["stufe"]], STUFEN[p["max_stufe"]], befund)
            else:
                werte = (p["name"], p["art"], "–", "–", "noch nicht prüfbar")
            for j, t in enumerate(werte):
                it = QtWidgets.QTableWidgetItem(t)
                if p["aktiv"] and j in (2, 3):
                    st = p["stufe"] if j == 2 else p["max_stufe"]
                    _markiere(it, ("ok", "teil", "fehler")[st])
                elif not p["aktiv"]:
                    it.setForeground(QtGui.QColor(_farbe("grau")))
                self.w_tabelle.setItem(i, j, it)


# ---------------------------------------------------------------- Testsignal-Dialog

class TestsignalDialog(QtWidgets.QDialog):
    def __init__(self, parent):
        super().__init__(parent)
        self.setWindowTitle("Synthetisches Testsignal erzeugen")
        lay = QtWidgets.QFormLayout(self)
        lay.addRow(_hinweis("Erzeugt eine GPS-Aufnahme als Datei – zum Ausprobieren ohne "
                            "Hardware. Solche Signale dürfen niemals ausgesendet werden."))
        self.dauer = _zahlfeld(3.0, 0.1, 120, 1, 1, "s")
        self.anzahl = _zahlfeld(6, 1, 12)
        self.cn0_min = _zahlfeld(32.0, 20, 60, 1, 1, "dB-Hz")
        self.cn0_max = _zahlfeld(46.0, 20, 60, 1, 1, "dB-Hz")
        self.ppm = _zahlfeld(1.5, -30, 30, 2, 0.5, "ppm")
        self.seed = _zahlfeld(1, 0, 10**6)
        self.navnachricht = QtWidgets.QCheckBox("echte Navigationsnachricht (sonst Zufallsbits)")
        self.navnachricht.setChecked(True)
        self.navnachricht.setToolTip("Subframe 1 beginnt nach 2 s; für eine vollständige "
                                     "Ephemeride mindestens 21 s Dauer wählen")
        lay.addRow("Dauer", self.dauer)
        lay.addRow("Satelliten", self.anzahl)
        lay.addRow("C/N0 von", self.cn0_min)
        lay.addRow("C/N0 bis", self.cn0_max)
        lay.addRow("Quarzversatz", self.ppm)
        lay.addRow("Zufallsstartwert", self.seed)
        lay.addRow("", self.navnachricht)
        kn = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok |
                                        QtWidgets.QDialogButtonBox.Cancel)
        kn.accepted.connect(self.accept)
        kn.rejected.connect(self.reject)
        lay.addRow(kn)


# ---------------------------------------------------------------- Hauptfenster

class Hauptfenster(QtWidgets.QMainWindow):
    def __init__(self, einstellungen: QtCore.QSettings | None = None):
        super().__init__()
        self.setWindowTitle(f"GPS-Lab {__version__} – GPS-Empfänger in Software")
        self.setWindowIcon(icon())
        self.einst = einstellungen or QtCore.QSettings("j-lab", "GPS-Lab")
        self.acq_dict = None
        self.arbeiter = []

        zentral = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(zentral)

        # Dateiauswahl
        dbox = QtWidgets.QGroupBox("Aufnahme")
        dl = QtWidgets.QHBoxLayout(dbox)
        self.datei = QtWidgets.QLineEdit(self.einst.value("datei", ""))
        self.datei.setPlaceholderText("IQ-Datei von hackrf_transfer (z. B. gps_l1.bin)")
        self.datei.editingFinished.connect(self.datei_geaendert)
        oeffnen = QtWidgets.QPushButton("Öffnen …")
        oeffnen.clicked.connect(self.oeffne)
        self.format = QtWidgets.QComboBox()
        self.format.addItems(["int8", "uint8", "int16", "float32"])
        self.format.setCurrentText(self.einst.value("format", "int8"))
        self.format.setToolTip("int8 = HackRF (hackrf_transfer), uint8 = RTL-SDR")
        self.fs = _zahlfeld(float(self.einst.value("fs_mhz", 4.0)), 1.1, 40, 3, 0.5, "MS/s")
        self.fc = _zahlfeld(float(self.einst.value("fc_mhz", 1575.42)), 1500, 1700, 6, 0.001, "MHz")
        dl.addWidget(self.datei, 1)
        dl.addWidget(oeffnen)
        for name, w in (("Format", self.format), ("Abtastrate", self.fs), ("Mitte", self.fc)):
            dl.addWidget(QtWidgets.QLabel(name))
            dl.addWidget(w)
        lay.addWidget(dbox)

        self.reiter = QtWidgets.QTabWidget()
        self.aufnahme_reiter = AufnahmeReiter(self)
        self.acq_reiter = AcqReiter(self)
        self.track_reiter = TrackReiter(self)
        self.nav_reiter = NavReiter(self)
        self.pos_reiter = PosReiter(self)
        self.live_reiter = LiveReiter(self)
        self.reiter.addTab(self.aufnahme_reiter, "1 · Aufnahme")
        self.reiter.addTab(self.acq_reiter, "2 · Satellitensuche")
        self.reiter.addTab(self.track_reiter, "3 · Tracking")
        self.reiter.addTab(self.nav_reiter, "4 · Navigation")
        self.reiter.addTab(self.pos_reiter, "5 · Position")
        self.reiter.addTab(self.live_reiter, "6 · Live")

        self.protokoll = QtWidgets.QPlainTextEdit()
        self.protokoll.setReadOnly(True)
        self.protokoll.setFont(QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.FixedFont))
        self.protokoll.setMaximumBlockCount(5000)
        split = QtWidgets.QSplitter(QtCore.Qt.Vertical)
        split.addWidget(self.reiter)
        split.addWidget(self.protokoll)
        split.setSizes([800, 130])
        lay.addWidget(split, 1)
        self.setCentralWidget(zentral)

        # Statuszeile mit Fortschritt und Copyright
        self.fortschritt = QtWidgets.QProgressBar()
        self.fortschritt.setRange(0, 0)
        self.fortschritt.setMaximumWidth(160)
        self.fortschritt.hide()
        self.statusBar().addWidget(self.fortschritt)
        fuss = QtWidgets.QLabel("Copyright Stefan Junger")
        self.statusBar().addPermanentWidget(fuss)

        self._menue()
        geo = self.einst.value("geometrie")
        if geo is not None:
            self.restoreGeometry(geo)
        else:
            self.resize(1400, 950)
        self.log(f"GPS-Lab {__version__} – nur Empfang. Datei wählen, dann Reiter von links "
                 "nach rechts durchgehen.")

    def _menue(self):
        m = self.menuBar().addMenu("&Datei")
        a = m.addAction("Aufnahme öffnen …", self.oeffne)
        a.setShortcut(QtGui.QKeySequence.Open)
        m.addAction("Testsignal erzeugen …", self.testsignal)
        m.addSeparator()
        a = m.addAction("Beenden", self.close)
        a.setShortcut(QtGui.QKeySequence.Quit)
        h = self.menuBar().addMenu("&Hilfe")
        h.addAction("Über GPS-Lab", self.ueber)

    # ---- Hilfen für die Reiter
    def log(self, text):
        self.protokoll.appendPlainText(text)

    def eingabe(self, stumm=False):
        pfad = self.datei.text().strip()
        if not pfad or not os.path.isfile(os.path.expanduser(pfad)):
            if not stumm:
                QtWidgets.QMessageBox.warning(self, "GPS-Lab", "Bitte zuerst eine vorhandene "
                                              "Aufnahme auswählen (Datei → Öffnen).")
            return None
        fs = self.fs.value() * 1e6
        return {"datei": os.path.expanduser(pfad), "format": self.format.currentText(),
                "fs": fs, "fc": self.fc.value() * 1e6}

    def vorschlag(self, name):
        pfad = self.datei.text().strip()
        basis = Path(pfad).expanduser().parent if pfad else Path.home()
        return basis / name if name else basis

    def starte(self, titel, fn, fertig, knoepfe):
        self.log(titel)
        for k in knoepfe:
            k.setEnabled(False)
        self.fortschritt.show()
        self.statusBar().showMessage(titel)
        w = Arbeiter(fn, self)
        w.meldung.connect(self.log)

        def ende():
            for k in knoepfe:
                k.setEnabled(True)
            if not any(a.isRunning() for a in self.arbeiter if a is not w):
                self.fortschritt.hide()
                self.statusBar().clearMessage()
            if w in self.arbeiter:
                self.arbeiter.remove(w)

        def ok(r):
            ende()
            fertig(r)

        def fehler(text):
            ende()
            self.log("FEHLER: " + text.splitlines()[0])
            QtWidgets.QMessageBox.critical(self, "GPS-Lab – Fehler", text)

        w.ergebnis.connect(ok)
        w.fehler.connect(fehler)
        self.arbeiter.append(w)
        w.start()

    # ---- Aktionen
    def oeffne(self):
        pfad, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "Aufnahme öffnen", str(self.vorschlag("")),
            "IQ-Aufnahmen (*.bin *.iq *.cs8 *.cu8 *.cs16 *.cf32 *.raw);;Alle Dateien (*)")
        if pfad:
            self.datei.setText(pfad)
            self.datei_geaendert()

    def datei_geaendert(self):
        self.acq_dict = None
        pfad = self.datei.text().strip()
        tr = getattr(self, "track_reiter", None)
        if tr is not None and tr.quelle and tr.quelle != os.path.expanduser(pfad):
            tr.spuren, tr.quelle = [], ""        # Spuren gehören zur alten Datei
        if pfad and os.path.isfile(os.path.expanduser(pfad)):
            self.log(f"Aufnahme: {pfad}")
            meta = os.path.expanduser(pfad) + ".json"
            if os.path.isfile(meta):
                try:
                    with open(meta, encoding="utf-8") as fh:
                        m = json.load(fh)
                    self.fs.setValue(m["fs"] / 1e6)
                    self.format.setCurrentText(m["format"])
                    self.log("  synthetische Aufnahme – Einstellungen aus .json übernommen")
                except (OSError, ValueError, KeyError):
                    pass

    def testsignal(self):
        dlg = TestsignalDialog(self)
        if dlg.exec() != QtWidgets.QDialog.Accepted:
            return
        pfad, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Testsignal speichern unter", str(self.vorschlag("testsignal.bin")),
            "IQ-Aufnahmen (*.bin)")
        if not pfad:
            return
        from .signalgen import erzeuge_datei, zufalls_szenario
        fs = self.fs.value() * 1e6
        sz = zufalls_szenario(dlg.anzahl.value(), fs=fs, ppm=dlg.ppm.value(), seed=dlg.seed.value(),
                              cn0_bereich=(dlg.cn0_min.value(), dlg.cn0_max.value()),
                              nav_tow_s=300628.0 if dlg.navnachricht.isChecked() else None)
        dauer = dlg.dauer.value()

        def arbeit(meldung):
            for s in sz.sats:
                meldung(f"  PRN {s.prn:2d}: Doppler {sz.gemessener_doppler(s):+6.0f} Hz, "
                        f"Codephase {s.code_phase:7.2f} Chips, C/N0 {s.cn0:.1f} dB-Hz")
            erzeuge_datei(pfad, sz, dauer, "int8")
            return pfad

        def fertig(p):
            self.format.setCurrentText("int8")
            self.datei.setText(p)
            self.datei_geaendert()
            self.log(f"Testsignal geschrieben: {p} (Sollwerte in {p}.json)")

        self.starte("Erzeuge Testsignal …", arbeit, fertig, [])

    def ueber(self):
        QtWidgets.QMessageBox.about(
            self, "Über GPS-Lab",
            f"<h3>GPS-Lab {__version__}</h3>"
            "<p>GPS-L1-Empfänger in Software für IQ-Aufnahmen des HackRF One – ein "
            "Lernprojekt: Satellitensuche, Tracking, Navigationsnachricht und "
            "Positionsbestimmung, Stufe für Stufe.</p>"
            "<p><b>Nur Empfang.</b> Synthetische Signale werden ausschließlich als Datei "
            "erzeugt und dürfen niemals ausgesendet werden.</p>"
            "<p>Copyright Stefan Junger<br>Lizenz: GNU General Public License v3.0 "
            "(GPL-3.0), siehe Datei LICENSE.</p>")

    def closeEvent(self, ev):
        self.aufnahme_reiter.stoppe_aufnahme()
        self.live_reiter.stoppe(warten=True)
        self.einst.setValue("datei", self.datei.text())
        self.einst.setValue("format", self.format.currentText())
        self.einst.setValue("fs_mhz", self.fs.value())
        self.einst.setValue("fc_mhz", self.fc.value())
        self.einst.setValue("geometrie", self.saveGeometry())
        for w in self.arbeiter:
            w.wait(2000)
        super().closeEvent(ev)


def macos_programmname(name: str = "GPS-Lab") -> bool:
    """Setzt unter macOS den Namen in der Menüleiste (sonst steht dort "Python").

    Das Programm läuft im Python-Interpreter; macOS nimmt den Namen aus dessen
    Programmpaket. Vor dem Start von Qt wird CFBundleName im Info-Verzeichnis
    des Pakets ersetzt (über die Objective-C-Laufzeit, ohne Zusatzpaket).
    """
    if sys.platform != "darwin":
        return False
    try:
        import ctypes
        import ctypes.util
        objc = ctypes.cdll.LoadLibrary(ctypes.util.find_library("objc"))
        ctypes.cdll.LoadLibrary(ctypes.util.find_library("Foundation"))
        objc.objc_getClass.restype = ctypes.c_void_p
        objc.objc_getClass.argtypes = [ctypes.c_char_p]
        objc.sel_registerName.restype = ctypes.c_void_p
        objc.sel_registerName.argtypes = [ctypes.c_char_p]
        senden = objc.objc_msgSend
        senden.restype = ctypes.c_void_p

        def nachricht(obj, sel, *args):
            senden.argtypes = [ctypes.c_void_p, ctypes.c_void_p] + [ctypes.c_void_p] * len(args)
            return senden(obj, objc.sel_registerName(sel), *args)

        def text(t):
            senden.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_char_p]
            return senden(objc.objc_getClass(b"NSString"),
                          objc.sel_registerName(b"stringWithUTF8String:"), t.encode())

        paket = nachricht(objc.objc_getClass(b"NSBundle"), b"mainBundle")
        for wahl in (b"localizedInfoDictionary", b"infoDictionary"):
            info = nachricht(paket, wahl)
            if info:
                nachricht(info, b"setObject:forKey:", text(name), text("CFBundleName"))
        return True
    except (OSError, AttributeError, TypeError):
        return False


def main(argv=None):
    import multiprocessing
    multiprocessing.freeze_support()
    macos_programmname("GPS-Lab")
    app = QtWidgets.QApplication(sys.argv if argv is None else argv)
    app.setApplicationName("GPS-Lab")
    app.setOrganizationName("j-lab")
    app.setWindowIcon(icon())
    fenster = Hauptfenster()
    args = app.arguments()[1:]
    if args and os.path.isfile(args[0]):
        fenster.datei.setText(args[0])
        fenster.datei_geaendert()
    fenster.show()
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
