"""Grafische Oberfläche von GPS-Lab (Qt/PySide6 + pyqtgraph).

Start:  gpslab-gui   bzw.   python -m gpslab.gui

Die Oberfläche bedient dieselben Funktionen wie die Kommandozeile:
  Reiter "Aufnahme"         – Pegel, Clipping, Spektrum (gpslab info)
  Reiter "Satellitensuche"  – Stufe 1, Acquisition (gpslab acq)
  Reiter "Tracking"         – Stufe 2, Tracking (gpslab track)
Rechenintensive Schritte laufen in einem Hintergrund-Thread.
"""

from __future__ import annotations

import json
import os
import sys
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
from .acquisition import AcqParameter, acquire, korrelation, nachsuche, samples_pro_ms
from .konstanten import F_CHIP, F_L1
from .tracking import (MODUS_PLL, TrackParameter, lade, speichere, starts_aus_acq,
                       verfolge_alle)

RESSOURCEN = Path(__file__).parent / "ressourcen"
IMPRESSUM_URL = "https://j-lab.io"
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


def _plot(titel, x="", y=""):
    w = pg.PlotWidget()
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


def _hinweis(text):
    lbl = QtWidgets.QLabel(text)
    lbl.setWordWrap(True)
    lbl.setStyleSheet("color: #555;")
    return lbl


# ---------------------------------------------------------------- Reiter: Aufnahme

class AufnahmeReiter(QtWidgets.QWidget):
    def __init__(self, haupt):
        super().__init__()
        self.haupt = haupt
        lay = QtWidgets.QVBoxLayout(self)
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
                    it.setBackground(QtGui.QColor("#dff3df"))
                elif k.gefunden:
                    it.setBackground(QtGui.QColor("#fde9d6"))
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

    def start(self):
        e = self.haupt.eingabe()
        if not e:
            return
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
                n = samples_pro_ms(e["fs"])
                start = int(round(skip * e["fs"] / 1000))
                iq = iqm.read_iq(datei, e["format"], start, max(acq_par.ms, nach) * n,
                                 remove_dc=True)
                erg_acq = acquire(iq, acq_par, start_sample=start)
                if nach and erg_acq.versatz_sicher:
                    nachsuche(erg_acq, iq, nach)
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
        self.zeige(spuren)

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
                it.setBackground(QtGui.QColor("#dff3df" if ok else "#fde9d6"))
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
            self.zeige(spuren)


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
        lay.addRow("Dauer", self.dauer)
        lay.addRow("Satelliten", self.anzahl)
        lay.addRow("C/N0 von", self.cn0_min)
        lay.addRow("C/N0 bis", self.cn0_max)
        lay.addRow("Quarzversatz", self.ppm)
        lay.addRow("Zufallsstartwert", self.seed)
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
        self.reiter.addTab(self.aufnahme_reiter, "1 · Aufnahme")
        self.reiter.addTab(self.acq_reiter, "2 · Satellitensuche")
        self.reiter.addTab(self.track_reiter, "3 · Tracking")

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
        fuss = QtWidgets.QLabel(f'Copyright Stefan Junger – <a href="{IMPRESSUM_URL}">'
                                'Weitere Informationen &amp; Impressum</a>')
        fuss.setOpenExternalLinks(True)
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
        h.addAction("Weitere Informationen & Impressum",
                    lambda: QtGui.QDesktopServices.openUrl(QtCore.QUrl(IMPRESSUM_URL)))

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
                              cn0_bereich=(dlg.cn0_min.value(), dlg.cn0_max.value()))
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
            f'<p>Copyright Stefan Junger – <a href="{IMPRESSUM_URL}">Weitere Informationen '
            "&amp; Impressum</a></p>")

    def closeEvent(self, ev):
        self.einst.setValue("datei", self.datei.text())
        self.einst.setValue("format", self.format.currentText())
        self.einst.setValue("fs_mhz", self.fs.value())
        self.einst.setValue("fc_mhz", self.fc.value())
        self.einst.setValue("geometrie", self.saveGeometry())
        for w in self.arbeiter:
            w.wait(2000)
        super().closeEvent(ev)


def main(argv=None):
    import multiprocessing
    multiprocessing.freeze_support()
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
