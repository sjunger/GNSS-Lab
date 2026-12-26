"""Graphical user interface of GNSS-Lab (Qt/PySide6 + pyqtgraph).

Start:  gnsslab-gui   or   python -m gnsslab.gui

The interface uses the same functions as the command line:
  tab "Recording"         – record with the HackRF (receive only, gnsslab record),
                            level, clipping, spectrum (gnsslab info)
  tab "Satellite search"  – stage 1, acquisition (gnsslab acq)
  tab "Tracking"          – stage 2, tracking (gnsslab track)
  tab "Navigation"        – stage 3, navigation message (gnsslab nav)
  tab "Position"          – stage 4, position (gnsslab pos)
  tab "Live"              – stage 5, live operation with the HackRF (gnsslab live)
                            with the guard of stage 6 (gnsslab guard)
  tab "Aircraft"          – stage 20, aircraft at 1090 MHz (gnsslab aircraft)
Compute-intensive steps run in a background thread.
"""

from __future__ import annotations

import functools
import json
import os
import sys
import threading
import time
import traceback
from pathlib import Path
from typing import Optional

import numpy as np

try:
    from PySide6 import QtCore, QtGui, QtWidgets
    import pyqtgraph as pg
except ImportError as e:  # pragma: no cover
    sys.exit(f"Packages for the user interface are missing ({e.name}). Installation: "
             "pip install 'gnsslab[gui]'  or run the install script.")

from . import __version__
from . import iq as iqm
from .acquisition import AcqParams, acquire, correlate, correlate_for, refine, samples_per_ms, staged_search
from .constants import F_CHIP, F_L1
from . import navigation as nav
from . import hackrf
from . import estimation as es
from . import live
from . import position as po
from . import sbas
from .bands import B3_BAND, E5B_BAND, G2_BAND, L2_BAND, L5_BAND, OWN_BANDS
from .tracking import MODE_PLL, TrackParams, load, save, starts_from_acq, track_all

RESOURCES = Path(__file__).parent / "resources"
COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2",
          "#7f7f7f", "#bcbd22", "#17becf", "#393b79", "#637939"]

pg.setConfigOptions(antialias=True, background="w", foreground="k")


def icon() -> QtGui.QIcon:
    p = RESOURCES / "gnsslab.png"
    return QtGui.QIcon(str(p)) if p.exists() else QtGui.QIcon()


# ---------------------------------------------------------------- background work

class Worker(QtCore.QThread):
    """Runs fn(message) in the background; message(text) writes to the log."""
    message = QtCore.Signal(str)
    result = QtCore.Signal(object)
    error = QtCore.Signal(str)

    def __init__(self, fn, parent=None):
        super().__init__(parent)
        self.fn = fn

    def run(self):
        try:
            self.result.emit(self.fn(self.message.emit))
        except SystemExit as e:
            self.error.emit(str(e))
        except Exception as e:  # noqa: BLE001 – errors go to the user interface
            self.error.emit(f"{type(e).__name__}: {e}\n\n{traceback.format_exc()}")


# ---------------------------------------------------------------- helper widgets

def _number_field(value, minimum, maximum, decimals=0, step=1.0, suffix=""):
    if decimals == 0:
        w = QtWidgets.QSpinBox()
        w.setRange(int(minimum), int(maximum))
        w.setValue(int(value))
        w.setSingleStep(int(step))
    else:
        w = QtWidgets.QDoubleSpinBox()
        w.setDecimals(decimals)
        w.setRange(minimum, maximum)
        w.setValue(value)
        w.setSingleStep(step)
    if suffix:
        w.setSuffix(" " + suffix)
    w.setKeyboardTracking(False)
    return w


def _legend(plot):
    return plot.addLegend(offset=(-8, 8), brush=pg.mkBrush(255, 255, 255, 210),
                          pen=pg.mkPen("#bbb"))


class PlotView(pg.PlotWidget):
    """PlotWidget that opens in a large window on double click.

    The plot itself moves into the window (all curves, zoom and updates are
    kept) and returns to its place when the window is closed. Fonts are
    larger in the large window.
    """

    def __init__(self):
        super().__init__()
        self._large = None
        self.setToolTip("double click: enlarge · mouse wheel: zoom · "
                        "right click: reset view/export")
        self.scene().sigMouseClicked.connect(self._click)

    def sizeHint(self):
        # fixed, so that the layout after enlarging does not depend on the scene size
        return QtCore.QSize(400, 250)

    def _click(self, ev):
        if ev.double() and ev.button() == QtCore.Qt.LeftButton:
            ev.accept()
            if self._large is None:
                self.enlarge()
            else:
                self._large.close()

    def _fonts(self, factor: Optional[float]) -> None:
        """Enlarge fonts by factor; None restores the saved ones."""
        pi = self.getPlotItem()
        if factor is None:
            for name, (tick, label, auto) in self._saved["axes"].items():
                ax = pi.getAxis(name)
                ax.setStyle(tickFont=tick)
                ax.label.setFont(label)
                ax.setStyle(autoExpandTextSpace=auto)
            pi.titleLabel.setText(pi.titleLabel.text, size=self._saved["title"])
            return
        self._saved = {"axes": {}, "title": pi.titleLabel.opts.get("size", "10pt")}
        for name in ("left", "bottom", "right", "top"):
            ax = pi.getAxis(name)
            self._saved["axes"][name] = (ax.style.get("tickFont"), QtGui.QFont(ax.label.font()),
                                         ax.style.get("autoExpandTextSpace", True))
            f = QtGui.QFont(ax.style.get("tickFont") or self.font())
            f.setPointSizeF(f.pointSizeF() * factor)
            ax.setStyle(tickFont=f)
            lf = QtGui.QFont(ax.label.font())
            lf.setPointSizeF(lf.pointSizeF() * factor)
            ax.label.setFont(lf)
        pi.titleLabel.setText(pi.titleLabel.text, size=f"{10 * factor:.0f}pt")

    def enlarge(self) -> None:
        parent = self.parentWidget()
        main = self.window()                       # before the plot leaves its place
        placeholder = QtWidgets.QLabel("enlarged – close the window or double click")
        placeholder.setAlignment(QtCore.Qt.AlignCenter)
        tabs = parent.parentWidget() if isinstance(parent, QtWidgets.QStackedWidget) else None
        if isinstance(tabs, QtWidgets.QTabWidget):           # a page of a tab widget
            index = tabs.indexOf(self)
            text, tip = tabs.tabText(index), tabs.tabToolTip(index)
            tabs.blockSignals(True)                          # keep the stored current tab
            tabs.removeTab(index)
            tabs.insertTab(index, placeholder, text)
            tabs.setCurrentIndex(index)
            tabs.blockSignals(False)

            def back():
                i = tabs.indexOf(placeholder)
                tabs.blockSignals(True)
                tabs.removeTab(i)
                tabs.insertTab(i, self, text)
                tabs.setTabToolTip(i, tip)
                tabs.setCurrentIndex(i)
                tabs.blockSignals(False)
        elif isinstance(parent, QtWidgets.QSplitter):
            index, sizes = parent.indexOf(self), parent.sizes()
            parent.insertWidget(index, placeholder)
            self.setParent(None)
            parent.setSizes(sizes)

            def back():
                sizes_now = parent.sizes()
                parent.insertWidget(parent.indexOf(placeholder), self)
                placeholder.setParent(None)
                parent.setSizes(sizes_now)
        elif parent is not None and parent.layout() is not None:
            lay = parent.layout()
            lay.replaceWidget(self, placeholder)

            def back():
                lay.replaceWidget(placeholder, self)
        else:
            return
        dlg = QtWidgets.QDialog(main)
        dlg.setWindowTitle("GNSS-Lab – " + (self.getPlotItem().titleLabel.text or "Plot"))
        dlg.setAttribute(QtCore.Qt.WA_DeleteOnClose)
        v = QtWidgets.QVBoxLayout(dlg)
        self.setParent(None)                       # out of the splitter/tab first
        v.addWidget(self)
        hint = QtWidgets.QLabel("double click or Esc closes · mouse wheel zooms · "
                                "right click → “View All” resets, “Export…” saves")
        v.addWidget(hint)
        self._fonts(1.5)
        vb = self.getPlotItem().getViewBox()
        link = vb.linkedView(vb.XAxis)
        if link is not None:
            self.setXLink(None)               # own axis while enlarged
        self.show()

        def closed(*_):
            self._large = None                     # first: enlarging must work again
            self._fonts(None)
            self.setParent(None)
            back()
            placeholder.deleteLater()
            self.show()
            if link is not None:
                self.setXLink(link)
            else:
                self.getPlotItem().autoRange()

        dlg.finished.connect(closed)
        self._large = dlg
        screen = QtGui.QGuiApplication.primaryScreen().availableGeometry()
        dlg.resize(int(screen.width() * 0.85), int(screen.height() * 0.85))
        dlg.show()
        QtCore.QTimer.singleShot(0, self.getPlotItem().autoRange)


def _plot(title, x="", y=""):
    w = PlotView()
    w.setTitle(title, size="10pt")
    w.setLabel("bottom", x)
    w.setLabel("left", y)
    w.showGrid(x=True, y=True, alpha=0.25)
    return w


def _table(columns):
    t = QtWidgets.QTableWidget(0, len(columns))
    t.setHorizontalHeaderLabels(columns)
    t.verticalHeader().setVisible(False)
    t.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
    t.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
    t.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
    t.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
    t.horizontalHeader().setStretchLastSection(True)
    t.verticalHeader().setDefaultSectionSize(t.fontMetrics().height() + 8)
    return t


def _cell(text, alignment=QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter):
    it = QtWidgets.QTableWidgetItem(str(text))
    it.setTextAlignment(alignment)
    return it


def _fill_changed(table, rows) -> None:
    """Fills a table with rows of cells (text, style, make); make(item) dresses a new item.
    The items stay and only changed text is set: new items for everything twice per second
    took more computing time than all plots together. The tooltip belongs to the style."""
    head = table.horizontalHeader()
    changed = table.rowCount() != len(rows)
    table.setRowCount(len(rows))
    for i, row in enumerate(rows):
        for j, (text, style, make) in enumerate(row):
            it = table.item(i, j)
            same = it is not None and it.data(CELL_STYLE) == style
            if same and it.text() == text:
                continue
            if not changed:                         # the widths once for all cells
                changed = True
                head.setSectionResizeMode(QtWidgets.QHeaderView.Interactive)
            if same:
                it.setText(text)
                continue
            it = QtWidgets.QTableWidgetItem(text)
            it.setData(CELL_STYLE, style)
            make(it)
            table.setItem(i, j, it)
    if changed:
        head.setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)


CELL_STYLE = QtCore.Qt.UserRole + 1


# new entries only at the end: the settings store the index
STEP_SYSTEMS = (("GPS", ("gps",)), ("Galileo", ("galileo",)),
                ("GPS + Galileo", ("gps", "galileo")), ("BeiDou", ("beidou",)),
                ("GPS + Galileo + BeiDou", ("gps", "galileo", "beidou")),
                ("GLONASS (own band)", ("glonass",)),
                # stage 10: the L5 band at 1176.45 MHz (own recording)
                ("L5 band: GPS L5 + Galileo E5a + BeiDou B2a", ("l5", "e5a", "b2a")),
                ("L5 band: GPS L5", ("l5",)), ("L5 band: Galileo E5a", ("e5a",)),
                ("L5 band: BeiDou B2a", ("b2a",)),
                # stage 14: the E5b band at 1207.14 MHz (own recording)
                ("E5b band: Galileo E5b + BeiDou B2b", ("e5b", "b2b")),
                ("E5b band: Galileo E5b", ("e5b",)), ("E5b band: BeiDou B2b", ("b2b",)),
                # stage 15: 1227.60 MHz (own recording)
                ("L2 band: GPS L2C", ("l2c",)),
                # stage 19: 1268.52 MHz (own recording)
                ("B3 band: BeiDou B3I", ("b3i",)),
                # stage 21: 1246 MHz + k · 437.5 kHz (own recording)
                ("G2 band: GLONASS L2OF", ("g2",)))
# the second HackRF (stage 16) may also receive E6 for the HAS corrections (stage 17);
# E6 keeps its place: the choice is stored as a number
SECOND_SYSTEMS = STEP_SYSTEMS[:-2] + (("E6 band: Galileo HAS corrections", ("e6",)),) \
    + STEP_SYSTEMS[-2:]
GLONASS = ("glonass", "g2")             # the same message on both bands (strings)
SYSTEM_NAMES = {"gps": "GPS", "galileo": "Galileo", "beidou": "BeiDou", "glonass": "GLONASS",
                "l5": "GPS L5", "e5a": "Galileo E5a", "b2a": "BeiDou B2a",
                "e5b": "Galileo E5b", "b2b": "BeiDou B2b", "b1i": "BeiDou B1I",
                "l2c": "GPS L2C", "e6": "Galileo E6", "b3i": "BeiDou B3I", "g2": "GLONASS G2"}
PERIOD_MS = {"gps": 1, "galileo": 4, "beidou": 10, "glonass": 1,
             "l5": 1, "e5a": 1, "b2a": 1, "e5b": 1, "b2b": 1,
             "l2c": 1, "e6": 1, "b3i": 1, "g2": 1}  # code period (L2C: tracking step)
MIN_ACQ_MS = {"gps": 1, "galileo": 40, "beidou": 80, "glonass": 1,
              "l5": 10, "e5a": 10, "b2a": 20, "e5b": 10, "b2b": 20,
              "l2c": 100, "b3i": 20, "g2": 1}     # shortest search
PRN_RANGE = {"gps": (1, 32), "galileo": (1, 36), "beidou": (19, 58), "glonass": (1, 14),
             "l5": (1, 32), "e5a": (1, 36), "b2a": (19, 58), "b1i": (1, 63),
             "e5b": (1, 36), "b2b": (19, 58), "l2c": (1, 32), "e6": (1, 36),
             "b3i": (1, 63), "g2": (1, 14)}


def _band_setup(systems: tuple) -> tuple:
    """(sample rate, centre, filter) of a HackRF receiving these systems live
    (stage 16: the second HackRF; L1 at 4 MS/s)."""
    if systems == ("glonass",):
        from . import glonass as glo
        return glo.FS_BAND, glo.F_CENTER, glo.FILTER_HZ
    if systems == ("e6",):                    # stage 17: HAS pages need no precise ranging
        from . import e6
        return e6.FS_LIVE, e6.F_E6, e6.FILTER_LIVE
    if systems[0] in OWN_BANDS:
        if systems[0] in L2_BAND:
            return 4e6, live.CARRIER[systems[0]], None
        if systems[0] in G2_BAND:
            from . import g2
            return g2.FS_BAND, g2.F_CENTER, g2.FILTER_HZ
        return live.L5_LIVE_FS, live.CARRIER[systems[0]], live.L5_LIVE_FILTER
    return 4e6, F_L1, None


def _live_g2_filter() -> float:
    from .g2 import FILTER_HZ
    return FILTER_HZ


def _band_offset(system: str, fc: float) -> float:
    """Carrier minus centre of the recording. GLONASS: its band file lies on
    1601.71875 MHz; a centre left at L1 is taken to mean exactly that."""
    if system == "glonass":
        from .glonass import F_CENTER
        return 0.0 if abs(fc - F_L1) < 1 else F_CENTER - fc
    if system in L5_BAND:                       # L5 band file: centre left at L1 = on L5
        from .l5 import F_L5
        return 0.0 if abs(fc - F_L1) < 1 else F_L5 - fc
    if system in E5B_BAND:
        from .e5b import F_E5B
        return 0.0 if abs(fc - F_L1) < 1 else F_E5B - fc
    if system in L2_BAND:
        from .l2c import F_L2
        return 0.0 if abs(fc - F_L1) < 1 else F_L2 - fc
    if system in B3_BAND:
        from .b3i import F_B3I
        return 0.0 if abs(fc - F_L1) < 1 else F_B3I - fc
    if system in G2_BAND:
        from .g2 import F_CENTER
        return 0.0 if abs(fc - F_L1) < 1 else F_CENTER - fc
    return F_L1 - fc


def _sat_text(system: str, prn: int) -> str:
    """Satellite name in tables: GPS PRN as number, Galileo as E11, BeiDou as C30."""
    if system == "galileo":
        return f"E{prn:02d}"
    if system == "beidou":
        return f"C{prn:02d}"
    if system == "b1i":
        return f"C{prn:02d}i"
    if system == "glonass":
        from .glonass import label
        return label(prn)
    if system == "g2":
        from .glonass import label
        return label(prn) + " G2"
    if system in OWN_BANDS:                    # as position.sat_label: G05 L5, E11 E5a
        return {"l5": f"G{prn:02d} L5", "e5a": f"E{prn:02d} E5a", "b2a": f"C{prn:02d} B2a",
                "e5b": f"E{prn:02d} E5b", "b2b": f"C{prn:02d} B2b",
                "l2c": f"G{prn:02d} L2C", "b3i": f"C{prn:02d} B3I"}[system]
    return str(prn)


def _sat_long(system: str, prn: int) -> str:
    """Satellite name in titles: 'PRN 5', 'E11', 'C30'."""
    return f"PRN {prn}" if system == "gps" else _sat_text(system, prn)


def _sid_text(sid: int) -> str:
    """Name of a satellite id of the position solution (Galileo 100, BeiDou 400 + PRN)."""
    return str(sid) if po.system_of(sid) == "gps" else po.sat_label(sid)


def _row_key(table) -> tuple:
    """(system, PRN) of the selected table row (stored in column 0)."""
    system, prn = table.item(table.currentRow(), 0).data(QtCore.Qt.UserRole).split(":")
    return system, int(prn)


def _is_gal(channel) -> bool:
    return getattr(channel, "system", "gps") == "galileo"


def _system(channel) -> str:
    return getattr(channel, "system", "gps")


def _bdt_text(week_bdt, tow_gps_s) -> str:
    """BeiDou time as text, from the GPS second of week of a time mark (BDT = GPS − 14 s)."""
    from .bcnav1 import BDT_GPS_S, BDT_WEEK_OFFSET
    week = None if week_bdt is None else week_bdt + BDT_WEEK_OFFSET
    text = nav.gps_time_text(week, (tow_gps_s - BDT_GPS_S) % nav.WEEK_S)
    return text.replace(" GPS", " BDT") if week is not None else text.replace(" (week", " BDT (week")


def _gst_text(week_gst, tow_s) -> str:
    """Galileo system time as text (GST week + 1024 = GPS week count)."""
    from .inav import GST_WEEK_OFFSET
    week = None if week_gst is None else week_gst + GST_WEEK_OFFSET
    text = nav.gps_time_text(week, tow_s)
    return text.replace(" GPS", " GST") if week is not None else text.replace(" (week", " GST (week")


L5_UNIT = {"l5": "CNAV messages", "e5a": "F/NAV pages", "b2a": "B-CNAV2 frames",
           "e5b": "I/NAV pages", "b2b": "B-CNAV3 frames", "l2c": "CNAV messages",
           "b3i": "D1/D2 subframes"}
PAGES = ("e5a", "e5b")                 # Galileo: pages, also kept with a CRC error


def _is_geo(prn: int) -> bool:
    from .b1i import is_geo
    return is_geo(prn)


def _l5_messages(k) -> list:
    """Decoded messages of an L5 or E5b band channel."""
    return list(getattr(k, "messages", None) or getattr(k, "pages", None)
                or getattr(k, "frames", None) or getattr(k, "subframes", None) or [])


def _l5_type(m) -> int:
    if hasattr(m, "fra_id"):                   # B3I: D1/D2 subframe 1–5
        return m.fra_id
    return int(getattr(m, "mt", None) if hasattr(m, "mt") else
               getattr(m, "page_type", None) if hasattr(m, "page_type") else
               getattr(m, "word_type", None) if hasattr(m, "word_type") else m.fields["mt"])


def _l5_fields(m) -> dict:
    if hasattr(m, "fields"):
        return m.fields
    from . import cnav
    return cnav.read_fields(m.bits, m.mt)


def _l5_row(k, tm) -> list:
    """Table row of an L5-band channel in the navigation tab."""
    system = _system(k)
    msgs = _l5_messages(k)
    types = " ".join(str(_l5_type(m)) + ("*" if system in PAGES and not m.crc_ok else "")
                     for m in msgs) or "–"
    ok = sum(1 for m in msgs if system not in PAGES or m.crc_ok)
    if tm is None:
        when = "–"
    elif system in PAGES:
        when = _gst_text(k.week, tm["tow_s"])
    elif system in ("b2a", "b2b", "b3i"):
        when = _bdt_text(k.week, tm["tow_s"])
    else:
        when = nav.gps_time_text(k.week, tm["tow_s"])
    scale = {"l5": "", "e5a": " (GST)", "b2a": " (BDT)", "e5b": " (GST)",
             "b2b": " (BDT)", "l2c": "", "b3i": " (BDT)"}[system]
    return [_sat_text(system, k.prn), k.note or "ephemeris complete",
            k.bits if system == "b3i" else k.symbols, types,
            f"{ok}/{len(msgs)}" if msgs else "–",
            "–" if k.week is None else f"{k.week}{scale}", when]


def take_over_drift(settings) -> None:
    """The clock drift was kept in the GUI settings before it moved to the shared
    file of gnsslab.drift (also used by the command line): move it once."""
    from . import drift
    ppm = settings.value("receiver/drift_ppm")
    if ppm in (None, ""):
        return
    if drift.load() is None:
        try:
            drift.store(float(ppm), str(settings.value("receiver/drift_from", "")))
        except (TypeError, ValueError):
            pass
    for k in ("drift_ppm", "drift_time", "drift_from"):
        settings.remove(f"receiver/{k}")


def store_drift(ppm, path: Optional[str], summary: Optional[dict] = None) -> None:
    """Remember the clock drift of a position fix (not of synthetic recordings,
    not of a fix with weak geometry – see position.drift_usable)."""
    from . import drift
    from . import position as po
    if summary is not None and not po.drift_usable(summary):
        return
    if path == "live" or not drift.is_synthetic(path):
        drift.store(ppm, "live" if path == "live" else os.path.basename(path or ""),
                    serial=None if path == "live" else drift.recording_serial(path))


def stored_offset(path: Optional[str] = None, fmt: str = "int8") -> dict:
    """Start value of the frequency offset from the stored clock drift; for a
    recording only if it is the own HackRF's (drift.for_recording)."""
    from . import drift
    if path is None:
        return drift.start_offset()
    return drift.for_recording(path, fmt)[0]


def _known_offset(results, prior: Optional[dict] = None, system: str = "gps") -> dict:
    """Frequency offset for the next search of the same recording.

    Galileo takes over the offset of an earlier GPS search (≥ 3 satellites or
    confirmed start value): both share the receiver oscillator. Otherwise the
    stored clock drift of the last position fix is the start value (prior);
    the median of the Dopplers of few satellites is often kHz off."""
    if system in OWN_BANDS:      # L5 (E5b) band: the GPS L5 (E5b) search, prior scaled
        from .b3i import F_B3I
        from .e5b import F_E5B
        from .l2c import F_L2
        from .l5 import F_L5
        from .g2 import F_CENTER as F_G2
        lead, what, f = ("g2", "G2", F_G2) if system in G2_BAND else \
            ("l5", "GPS L5", F_L5) if system in L5_BAND else \
            ("l2c", "L2C", F_L2) if system in L2_BAND else \
            ("b3i", "B3I", F_B3I) if system in B3_BAND else ("e5b", "E5b", F_E5B)
        first = next((r for r in results if r.params.system == lead and r.offset_reliable), None)
        if first:
            return {"offset_hz": first.offset_hz, "offset_source": f"the {what} search"}
        if prior and prior.get("offset_hz") is not None:
            return dict(prior, offset_hz=prior["offset_hz"] * f / F_L1)
        return dict(prior or {})
    gps = next((r for r in results if r.params.system == "gps" and r.offset_reliable), None)
    if gps:
        return {"offset_hz": gps.offset_hz, "offset_source": "the GPS search"}
    return dict(prior or {})


BAR_GAP = 4              # free slots between the systems in the bar chart


def _bar_offsets(systems) -> dict:
    """x offset of each system in the bar chart: the systems follow each other."""
    off, x = {}, 0
    for sys_ in systems:
        first, last = PRN_RANGE[sys_]
        off[sys_] = x - first + 1
        x += last - first + 1 + BAR_GAP
    return off


def _bar_x(system: str, prn: int, systems) -> int:
    """x position of a satellite in the bar chart of the search."""
    return prn + _bar_offsets(systems)[system]


def _bar_ticks(systems) -> tuple:
    """Labels of the bar chart: ([(x, text)], [x of the dividers between systems]).

    With several systems up to 108 satellites share the axis; every label would
    overlap, so only a few are written (GPS 1, 8, 16, 24, 32 – Galileo E01, E09,
    E18, E27, E36 – BeiDou C19, C29, C39, C49, C58). The found satellites are
    named in the table and the summary."""
    several = len(systems) > 1
    ticks = []
    for sys_ in systems:
        first, last = PRN_RANGE[sys_]
        if several:
            prns = {"gps": [1, 8, 16, 24, 32], "galileo": [1, 9, 18, 27, 36],
                    "beidou": [19, 29, 39, 49, 58], "glonass": [1, 4, 8, 11, 14],
                    "l5": [1, 8, 16, 24, 32], "e5a": [1, 9, 18, 27, 36],
                    "b2a": [19, 29, 39, 49, 58], "b1i": [1, 16, 32, 48, 63],
                    "e5b": [1, 9, 18, 27, 36], "b2b": [19, 29, 39, 49, 58],
                    "l2c": [1, 8, 16, 24, 32], "b3i": [1, 16, 32, 48, 63],
                    "g2": [1, 4, 8, 11, 14]}[sys_]
            if len(systems) > 2:                   # narrow (live page): two or three each
                prns = prns[::2] if sys_ == systems[-1] else prns[:3:2]
        else:
            prns = list(range(first, last + 1, 2 if sys_ == "gps" else 3))
            if prns[-1] != last:
                prns.append(last)
        # "G08 L2C": beside other systems only "G08", the band stands below (_bar_label)
        ticks += [(_bar_x(sys_, p, systems),
                   _sat_text(sys_, p).split(" ")[0] if several else _sat_text(sys_, p))
                  for p in prns]
    off = _bar_offsets(systems)
    dividers = [off[s] + PRN_RANGE[s][0] - (BAR_GAP + 1) / 2 for s in systems[1:]]
    return ticks, dividers


def _bar_label(systems) -> str:
    """Text below the bar chart: the systems from left to right."""
    return "satellite" if len(systems) < 2 else \
        "satellite: " + " | ".join(SYSTEM_NAMES[s] for s in systems)


def _ms_periods(ms, system: str) -> int:
    """Round up to whole code periods (Galileo 4 ms, BeiDou 10 ms)."""
    per = 20 if system in L2_BAND else PERIOD_MS[system]     # L2C: CM period
    return -(-int(ms) // per) * per


def _ms4(ms) -> int:
    """Round up to whole Galileo code periods (4 ms)."""
    return _ms_periods(ms, "galileo")


def _sat_name(k: dict) -> str:
    """Name of a live channel: GPS PRN as number, Galileo as E11, BeiDou as C30."""
    return str(k["prn"]) if k.get("system", "gps") == "gps" else k.get("name", str(k["prn"]))


def _sky(hp, sats: dict):
    """Sky view: sats = {name: (azimuth, elevation, colour)}; centre = zenith."""
    hp.clear()
    w = np.linspace(0, 2 * np.pi, 181)
    for r in (30, 60, 90):
        hp.plot(r * np.sin(w), r * np.cos(w), pen=pg.mkPen("#bbb"))
    for a in range(0, 360, 45):
        hp.plot([0, 90 * np.sin(np.radians(a))], [0, 90 * np.cos(np.radians(a))],
                pen=pg.mkPen("#ddd"))
    for txt, x, y in (("N", 0, 98), ("E", 98, 0), ("S", 0, -98), ("W", -98, 0)):
        t = pg.TextItem(txt, color="#555", anchor=(0.5, 0.5))
        t.setPos(x, y)
        hp.addItem(t)
    for p, (az, el, color) in sats.items():
        r = 90 - max(el, 0.0)
        x, y = r * np.sin(np.radians(az)), r * np.cos(np.radians(az))
        hp.plot([x], [y], pen=None, symbol="o", symbolSize=24, symbolBrush=color, symbolPen=None)
        t = pg.TextItem(str(p), color="w", anchor=(0.5, 0.5))
        t.setPos(x, y)
        hp.addItem(t)
    hp.setRange(xRange=(-105, 105), yRange=(-105, 105))


def _radar_plot(title: str):
    """Plot for the radar view: black, square, without axes."""
    hp = _plot(title)
    hp.setAspectLocked(True)
    hp.hideAxis("bottom")
    hp.hideAxis("left")
    hp.showGrid(False, False)
    hp.setBackground("k")
    hp.setMouseEnabled(False, False)
    hp.hideButtons()
    hp.getViewBox().sigResized.connect(lambda *_: _ring_labels(hp))
    return hp


def _radar(hp, enu=None, ages=None, tau: float = 4.0, note: str = "", sigmas=None):
    """Radar view of the deviations from the exact receiver position: diffuse
    cloud fading with age, newest fix as a red dot (radar.py)."""
    from . import radar
    hp.clear()
    if enu is None or len(enu) == 0:
        t = pg.TextItem(note or "Enter the exact position in tab 5 · Position (field “Exact position”) to see the deviation.",
                        color="#aaa", anchor=(0.5, 0.5))
        t.setPos(0, 0)
        hp.addItem(t)
        hp.setRange(xRange=(-1, 1), yRange=(-1, 1))
        return None
    enu = np.atleast_2d(enu)
    recent = enu[np.asarray(ages) <= 3 * tau] if ages is not None else enu
    big = float(np.hypot(recent[:, 0], recent[:, 1]).max()) if len(recent) else 0.0
    if sigmas is not None and len(sigmas) and ages is not None:     # the cloud fits inside
        big = max(big, float(np.hypot(*enu[-1, :2]))
                  + radar.cloud_sigma(sigmas, ages, tau))
    rad = radar.nice_radius(1.15 * big)
    img = radar.heat(enu[:, :2], ages, rad, tau=tau, sigmas=sigmas)
    im = pg.ImageItem(img.T)                      # ImageItem: first index = x (east)
    im.setLookupTable(np.repeat(np.arange(256, dtype=np.ubyte)[:, None], 3, axis=1))
    im.setLevels((0.0, 1.0))
    im.setRect(QtCore.QRectF(-rad, -rad, 2 * rad, 2 * rad))
    hp.addItem(im)
    w = np.linspace(0, 2 * np.pi, 181)
    labels = []
    for k, r in enumerate((rad / 4, rad / 2, 3 * rad / 4, rad)):
        hp.plot(r * np.sin(w), r * np.cos(w),
                pen=pg.mkPen("#ddd" if k == 3 else "#666", width=2 if k == 3 else 1))
        lab = pg.TextItem(f"{r:g} m", color="#999", anchor=(0, 1))
        lab.setPos(0.02 * rad, r)
        hp.addItem(lab)
        labels.append(lab)
    for a in range(0, 360, 45):
        s, c = np.sin(np.radians(a)), np.cos(np.radians(a))
        hp.plot([0, rad * s], [0, rad * c], pen=pg.mkPen("#777"))
        t = pg.TextItem(str(a), color="#ddd", anchor=(0.5, 0.5))
        t.setPos(1.09 * rad * s, 1.09 * rad * c)
        hp.addItem(t)
    hp.plot([enu[-1, 0]], [enu[-1, 1]], pen=None, symbol="o", symbolSize=10,
            symbolBrush="#e01b1b", symbolPen=None)
    hp.setRange(xRange=(-1.18 * rad, 1.18 * rad), yRange=(-1.18 * rad, 1.18 * rad),
                padding=0)
    hp.ring_labels = labels
    _ring_labels(hp)
    if sigmas is not None and len(sigmas):               # estimated ±1 σ of the newest fix
        s = float(sigmas[-1])
        hp.plot(enu[-1, 0] + s * np.sin(w), enu[-1, 1] + s * np.cos(w),
                pen=pg.mkPen("#e01b1b", width=1, style=QtCore.Qt.DashLine))
    return radar.summary(enu, sigmas)


def _ring_labels(hp) -> None:
    """In a small plot only every second ring gets its label, or only the outermost."""
    labels = getattr(hp, "ring_labels", None)
    if not labels:
        return
    step = min(hp.getViewBox().width(), hp.getViewBox().height()) / 2 / 1.18 / 4     # pixels
    need = labels[0].boundingRect().height()
    every = 1 if step >= need else 2 if 2 * step >= need else 4
    for k, lab in enumerate(labels, 1):
        lab.setVisible(k % every == 0)


def _radar_text(z) -> str:
    if not z:
        return ""
    est = f" (estimated ±{z['sigma_m']:.1f} m)" if z.get("sigma_m") is not None else ""
    return (f"Deviation from the exact position: <b>{z['distance_m']:.1f} m</b>{est} towards "
            f"{z['bearing_deg']:.0f}°, height {z['up_m']:+.1f} m · median "
            f"{z['cep50_m']:.1f} m, 95 % within {z['r95_m']:.1f} m")


def _dark() -> bool:
    """Is the user interface running in dark mode?"""
    app = QtWidgets.QApplication.instance()
    if app is None:
        return False
    return app.palette().color(QtGui.QPalette.Window).lightness() < 128


# row colours per state: (background, text) for light and dark
_ROWS = {
    "ok":      (("#dff3df", "#000000"), ("#1e4a2a", "#e8f5ea")),
    "partial": (("#fff6cc", "#000000"), ("#4d4318", "#fbf3d0")),
    "error":   (("#fde9d6", "#000000"), ("#5a3020", "#fbe6dc")),
}
_TEXT = {"green": ("#1a7f37", "#5fd07a"), "red": ("#c0392b", "#ff7b6e"),
         "grey": ("#555555", "#a8a8a8"), "orange": ("#b26a00", "#ffb347")}


def _color(name: str) -> str:
    """Text colour (green, red, grey, orange), matching light or dark mode."""
    return _TEXT[name][1 if _dark() else 0]


def _mark(it, state: str) -> None:
    """Colours a table cell (ok, partial, error) – readable in light and dark mode."""
    bg, fg = _ROWS[state][1 if _dark() else 0]
    it.setBackground(QtGui.QColor(bg))
    it.setForeground(QtGui.QColor(fg))


def _note(text, compact=True):
    """Grey help text. compact: only the first sentence, the full text as tooltip
    (hover), so that the help does not take room from tables and plots."""
    shown = text
    if compact:
        cut = text.find(". ")
        if 0 < cut < len(text) - 2:
            shown = text[:cut + 1] + " ⓘ"
    lbl = QtWidgets.QLabel(shown)
    lbl.setWordWrap(True)
    lbl.setToolTip("<p>" + text + "</p>")
    lbl.setStyleSheet(f"color: {_color('grey')};")
    lbl.setSizePolicy(QtWidgets.QSizePolicy.Preferred, QtWidgets.QSizePolicy.Maximum)
    return lbl


def _draw_channel(tr, coh_ms: int, p_iq, p_iqtime, p_epl, p_disc) -> None:
    """Prompt I/Q, early/prompt/late and discriminators of one channel (tab 3)."""
    d, t = tr.data, tr.t
    for p in (p_iq, p_iqtime, p_epl, p_disc):
        p.clear()
    # coherent sums as in the PLL (coh ms from the bit boundary), otherwise 1 ms
    gal = tr.system in ("galileo", "beidou")  # pilot per code period
    coh = 1 if gal else coh_ms
    b0 = 0 if gal or tr.bit_boundary is None else tr.bit_boundary
    nb = (len(tr) - b0) // coh
    ip = d["ip"][b0:b0 + nb * coh].reshape(nb, coh).sum(axis=1)
    qp = d["qp"][b0:b0 + nb * coh].reshape(nb, coh).sum(axis=1)
    tb = t[b0:b0 + nb * coh:coh]
    pll = d["mode"][b0:b0 + nb * coh:coh] == MODE_PLL
    p_iq.plot(ip[~pll], qp[~pll], pen=None, symbol="o", symbolSize=3,
                   symbolPen=None, symbolBrush=pg.mkBrush(150, 150, 150, 80))
    p_iq.plot(ip[pll], qp[pll], pen=None, symbol="o", symbolSize=3,
                   symbolPen=None, symbolBrush=pg.mkBrush(31, 119, 180, 110))
    what = {"galileo": "of the pilot E1-C per 4 ms code period",
            "beidou": "of the pilot B1C_p per 10 ms code period"}
    p_iq.setTitle(f"{tr.name}: prompt I/Q " + what.get(tr.system, f"as {coh} ms sums")
                       + " – locked: two clouds on the I axis", size="10pt")
    p_iqtime.plot(tb, ip, pen=pg.mkPen("#1f77b4", width=1), name="I")
    p_iqtime.plot(tb, qp, pen=pg.mkPen("#ff7f0e", width=1), name="Q")

    def smooth(x, n=50):
        return np.convolve(x, np.ones(n) / n, mode="same")
    for (ki, kq, name, color) in (("ie", "qe", "Early", "#2ca02c"),
                                  ("ip", "qp", "Prompt", "#1f77b4"),
                                  ("il", "ql", "Late", "#d62728")):
        p_epl.plot(t, smooth(np.hypot(d[ki], d[kq])), pen=pg.mkPen(color, width=1.5),
                        name=name)
    p_disc.plot(t, d["e_dll"], pen=pg.mkPen("#1f77b4", width=1), name="DLL",
                     connect="finite")
    p_disc.plot(t, d["e_pll"], pen=pg.mkPen("#ff7f0e", width=1), name="PLL",
                     connect="finite")
    p_disc.setYRange(-0.3, 0.3)


# ---------------------------------------------------------------- tab: recording

class RecordTab(QtWidgets.QWidget):
    def __init__(self, main):
        super().__init__()
        self.main = main
        self.proc = None
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(self._record_box())
        top = QtWidgets.QHBoxLayout()
        self.button = QtWidgets.QPushButton("Analyse recording")
        self.button.clicked.connect(self.start)
        top.addWidget(self.button)
        top.addWidget(_note("Checks level, overload (clipping), DC component and spectrum. "
                            "For GNSS a level of about −35 … −15 dBFS is good."))
        lay.addLayout(top)
        self.text = QtWidgets.QLabel("–")
        self.text.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        self.text.setWordWrap(True)
        lay.addWidget(self.text)
        plots = QtWidgets.QHBoxLayout()
        self.p_spec = _plot("Spectrum (averaged)", "frequency relative to centre [MHz]", "dB")
        self.p_level = _plot("Level over time", "time [s]", "level [dBFS]")
        plots.addWidget(self.p_spec)
        plots.addWidget(self.p_level)
        lay.addLayout(plots, 1)

    # ---- recording with the HackRF (receive only)
    def _record_box(self):
        settings = self.main.settings
        box = QtWidgets.QGroupBox("Record with the HackRF – receive only")
        h = QtWidgets.QHBoxLayout(box)
        self.r_duration = _number_field(float(settings.value("record/duration", 60)), 1, 3600, 0,
                                        10, "s")
        self.r_lna = QtWidgets.QComboBox()
        self.r_lna.addItems([str(v) for v in hackrf.LNA_STEPS])
        self.r_lna.setCurrentText(str(settings.value("record/lna", 32)))
        self.r_vga = QtWidgets.QComboBox()
        self.r_vga.addItems([str(v) for v in hackrf.VGA_STEPS])
        self.r_vga.setCurrentText(str(settings.value("record/vga", 30)))
        self.r_amp = QtWidgets.QCheckBox("Preamplifier (+14 dB)")
        self.r_amp.setChecked(str(settings.value("record/amp", "false")) == "true")
        self.r_bias = QtWidgets.QCheckBox("Antenna power 3.3 V")
        self.r_bias.setChecked(str(settings.value("record/bias", "true")) == "true")
        self.r_bias.setToolTip("bias tee for an active GPS antenna")
        from . import bands
        self.r_band = QtWidgets.QComboBox()
        self.r_band.addItem("as in the row above", None)
        for b in bands.BANDS.values():
            self.r_band.addItem(f"{b.name}: {b.title}" + ("" if b.status == "done"
                                                         else " (record only)"), b.name)
        self.r_band.activated.connect(self._band_chosen)
        for name, w, tip in (("Band", self.r_band,
                              "sets sample rate, centre and filter of the row above "
                              "(gnsslab bands); bands outside 1561–1602 MHz need a "
                              "multi-band antenna"),
                             ("Duration", self.r_duration,
                              "for ephemerides at least 40 s, better 60 s"),
                             ("LNA [dB]", self.r_lna, "IF gain, 0–40 dB"),
                             ("VGA [dB]", self.r_vga, "baseband gain, 0–62 dB")):
            v = QtWidgets.QVBoxLayout()
            lbl = QtWidgets.QLabel(name)
            lbl.setToolTip(tip)
            w.setToolTip(tip)
            v.addWidget(lbl)
            v.addWidget(w)
            h.addLayout(v)
        v = QtWidgets.QVBoxLayout()
        v.addWidget(self.r_amp)
        v.addWidget(self.r_bias)
        h.addLayout(v)
        v = QtWidgets.QVBoxLayout()
        self.r_status = QtWidgets.QLabel("Sample rate and centre come from the row above. "
                                         "Target: −35 … −15 dBFS without clipping.")
        self.r_status.setWordWrap(True)
        self.r_status.setStyleSheet(f"color: {_color('grey')};")
        self.r_progress = QtWidgets.QProgressBar()
        self.r_progress.setRange(0, 1000)
        self.r_progress.setTextVisible(False)
        v.addWidget(self.r_status)
        v.addWidget(self.r_progress)
        h.addLayout(v, 1)
        self.r_button = QtWidgets.QPushButton("Start recording …")
        self.r_button.setMinimumWidth(170)
        self.r_button.clicked.connect(self.record_button)
        h.addWidget(self.r_button)
        return box

    def _band_chosen(self):
        from . import bands
        name = self.r_band.currentData()
        if name is None:
            return
        b = bands.get(name)
        self.main.fs.setValue(b.fs_hz / 1e6)
        self.main.fc.setValue(b.fc_hz / 1e6)
        sigs = ", ".join(s.name for s in b.signals)
        self.r_status.setText(f"{b.title}: {sigs}. "
                              + ("" if b.status == "done" else "Recording and level check only – "
                                 "the processing is a future stage. ")
                              + ("" if b.in_antenna_range() else "Needs a multi-band antenna."))

    def _band_filter(self):
        """Baseband filter of the chosen band, if the row above still matches it."""
        from . import bands
        b = bands.for_frequency(self.main.fc.value() * 1e6)
        if b is not None and abs(b.fs_hz / 1e6 - self.main.fs.value()) < 1e-6:
            return b.filter_hz
        return None

    def record_params(self):
        return hackrf.RecordParams(
            duration=self.r_duration.value(), fs=self.main.fs.value() * 1e6,
            fc=self.main.fc.value() * 1e6, lna=int(self.r_lna.currentText()),
            vga=int(self.r_vga.currentText()), amp=self.r_amp.isChecked(),
            antenna_power=self.r_bias.isChecked(), bandwidth=self._band_filter(),
            serial=self.main.other_hackrf())

    def record_button(self):
        if self.proc is not None:
            self.stop_recording()
            return
        prog = hackrf.find_program()
        if prog is None:
            QtWidgets.QMessageBox.warning(self, "hackrf_transfer missing", hackrf.INSTALL_HINT)
            return
        try:
            par = self.record_params()
        except ValueError as ex:
            QtWidgets.QMessageBox.warning(self, "GNSS-Lab", str(ex))
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Save recording as",
            str(self.main.suggest(f"gps_l1_{int(par.duration)}s.bin")), "IQ recordings (*.bin)")
        if path:
            self.start_recording(path, par, prog)

    def start_recording(self, path, par, prog):
        import queue
        self.r_lines = queue.Queue()
        try:                                          # checks: receive only
            rec = hackrf.Recorder(path, par, prog, output=self.r_lines.put)
        except (ValueError, FileNotFoundError) as e:
            QtWidgets.QMessageBox.warning(self, "Recording", str(e))
            return
        settings = self.main.settings
        settings.setValue("record/duration", par.duration)
        settings.setValue("record/lna", par.lna)
        settings.setValue("record/vga", par.vga)
        settings.setValue("record/amp", "true" if par.amp else "false")
        settings.setValue("record/bias", "true" if par.antenna_power else "false")
        self.r_path, self.r_par = path, par
        self.r_level_t, self.r_level = [], []
        self.r_buffer = ""
        self.r_cancelled = False
        self.p_level.clear()
        self.main.log("Recording (receive only, through a RAM buffer): " + rec.source
                      + f" → {path}")
        self.r_button.setText("Stop")
        self.r_progress.setValue(0)
        self.r_status.setText("Starting the HackRF …")
        try:
            self.proc = rec.start()
        except OSError:
            self.main.log("The reception could not be started.")
            self._clean_up()
            return
        self.r_timer = QtCore.QTimer(self)
        self.r_timer.timeout.connect(self._record_output)
        self.r_timer.start(200)

    def stop_recording(self):
        if self.proc is not None and self.proc.proc.poll() is None:
            self.r_cancelled = True
            self.proc.stop()

    def _record_output(self):
        rec = self.proc
        if rec is None:
            return
        lines = []
        while not self.r_lines.empty():
            lines.append(self.r_lines.get_nowait())
        for z in lines:
            z = z.strip()
            if not z:
                continue
            w = hackrf.parse_status_line(z)
            if "dbfs" in w:
                size = rec.written + rec.buffered
                t = size / 2 / self.r_par.fs
                self.r_level_t.append(t)
                self.r_level.append(w["dbfs"])
                self.r_progress.setValue(int(1000 * min(1.0, size / self.r_par.bytes)))
                self.r_status.setText(f"Recording: {t:.0f} / {self.r_par.duration:.0f} s · "
                                      f"level {w['dbfs']:.1f} dBFS")
                self.p_level.clear()
                self.p_level.plot(self.r_level_t, self.r_level, pen=pg.mkPen("#d62728", width=2),
                                  symbol="o", symbolSize=5)
            elif not z.startswith("call ") and "MB" not in z:
                self.main.log("  " + z)
        if rec.proc.poll() is not None and not rec.running():
            self._record_finished(rec)

    def _record_finished(self, rec):
        path = self.r_path
        try:
            code = rec.wait()
        except OSError as e:
            code = -1
            self.main.log(str(e))
        try:
            n = os.path.getsize(path) // 2
        except OSError:
            n = 0
        self.main.log(f"RAM buffer: at most {rec.peak_mb:.0f} MB used"
                      + (f", full {rec.full} time(s) – samples may be missing" if rec.full
                         else ""))
        self._clean_up()
        duration = n / self.r_par.fs
        if self.r_cancelled:
            self.r_status.setText(f"Cancelled after {duration:.1f} s – {path}")
        elif n == 0 or (code != 0 and n < self.r_par.samples):
            self.r_status.setText(f"The reception ended with error {code}. HackRF connected, "
                                  "PortaPack in HackRF mode?")
            self.main.log(f"Recording failed (code {code}).")
            return
        else:
            self.r_status.setText(f"Done: {duration:.1f} s in {path}")
            self.r_progress.setValue(1000)
        self.main.log(f"Recording saved: {path} ({duration:.1f} s)")
        if n:
            self.main.format.setCurrentText("int8")
            self.main.file.setText(path)
            self.main.file_changed()
            self.start()

    def _clean_up(self):
        if getattr(self, "r_timer", None) is not None:
            self.r_timer.stop()
            self.r_timer.deleteLater()
            self.r_timer = None
        self.proc = None
        self.r_button.setText("Start recording …")

    # ---- analysis of an existing recording
    def start(self):
        e = self.main.input()
        if not e:
            return

        def job(message):
            n_total = iqm.sample_count(e["file"], e["format"])
            section = int(e["fs"] * 0.5)
            times, levels, clip = [], [], 0.0
            first = None
            for pos in range(0, n_total, section):
                n = min(section, n_total - pos)
                st = iqm.stats(iqm.read_iq(e["file"], e["format"], pos, n), e["format"])
                times.append(pos / e["fs"])
                levels.append(st.dbfs)
                clip = max(clip, st.clipping_fraction)
                first = first or st
            n = min(n_total, int(e["fs"] * 0.5))
            freq, psd = iqm.spectrum(iqm.read_iq(e["file"], e["format"], 0, n), e["fs"])
            return dict(n_total=n_total, times=times, levels=levels, clip=clip, first=first,
                        freq=freq, psd=psd)

        self.main.run_job("Analysing recording …", job, self.show_result, [self.button])

    def show_result(self, r):
        e = self.main.input()
        st = r["first"]
        duration = r["n_total"] / e["fs"]
        verdict = []
        if max(r["levels"]) > -10:
            verdict.append("Level high – overload possible, reduce gain.")
        if min(r["levels"]) < -40:
            verdict.append("Level very low – increase gain.")
        if r["clip"] > 1e-4:
            verdict.append("Clipping detected – reduce gain.")
        if not verdict:
            verdict.append("Level fine.")
        self.text.setText(
            f"<b>Length:</b> {r['n_total']:,} samples = {duration:.2f} s &nbsp;&nbsp; "
            f"<b>Level:</b> {min(r['levels']):.1f} … {max(r['levels']):.1f} dBFS "
            f"(RMS {st.rms:.2f} LSB) &nbsp;&nbsp; <b>Clipping:</b> {100*r['clip']:.3f} % "
            f"&nbsp;&nbsp; <b>DC:</b> {st.dc.real:+.2f}{st.dc.imag:+.2f}j LSB &nbsp;&nbsp; "
            f"<b>I/Q:</b> {st.iq_amplitude_db:+.2f} dB, {st.iq_phase_deg:+.2f}°<br>"
            f"<b>Assessment:</b> {' '.join(verdict)}")
        self.p_spec.clear()
        self.p_spec.plot(r["freq"] / 1e6, r["psd"], pen=pg.mkPen("#1f77b4", width=1))
        self.p_level.clear()
        self.p_level.plot(r["times"], r["levels"], pen=pg.mkPen("#1f77b4", width=2),
                          symbol="o", symbolSize=5)
        self.main.log(f"Recording: {duration:.2f} s, level {np.mean(r['levels']):.1f} dBFS, "
                      f"clipping {100*r['clip']:.3f} %")


# ---------------------------------------------------------------- tab: satellite search

class AcqTab(QtWidgets.QWidget):
    COLUMNS = ["Sat", "Status", "Significance", "Peak/side", "C/N0 [dB-Hz]",
               "Doppler [Hz]", "Sat Doppler [Hz]", "Code phase [chips]", "Note"]

    def __init__(self, main):
        super().__init__()
        self.main = main
        self.results = []
        self.iq = None
        lay = QtWidgets.QVBoxLayout(self)

        form = QtWidgets.QHBoxLayout()
        self.system = QtWidgets.QComboBox()
        self.system.addItems([n for n, _ in STEP_SYSTEMS])
        self.system.setCurrentIndex(min(int(main.settings.value("steps/system", 0)),
                                        len(STEP_SYSTEMS) - 1))
        self.system.currentIndexChanged.connect(
            lambda i: self.main.settings.setValue("steps/system", i))
        self.ms = _number_field(20, 1, 1000, suffix="ms")
        self.doppler = _number_field(10, 1, 50, suffix="kHz")
        self.step = _number_field(250, 25, 1000, step=25, suffix="Hz")
        self.skip = _number_field(100, 0, 100000, step=100, suffix="ms")
        self.threshold = _number_field(2.0, 1.1, 20, 1, 0.1)
        self.signif = _number_field(10.0, 3, 100, 1, 0.5, "σ")
        self.refine = _number_field(400, 0, 2000, step=50, suffix="ms")
        for name, w, tip in (
                ("System", self.system, "satellite systems for search, tracking, navigation "
                 "and position\n(Galileo E1, stage 6B: 4 ms code, at least 40 ms integration, "
                 "half the Doppler step;\nBeiDou B1C, stage 7: 10 ms code, at least 80 ms, "
                 "a fifth of the Doppler step)"),
                ("Integration", self.ms, "non-coherently summed 1 ms blocks "
                 "(Galileo: 4 ms blocks, at least 40 ms; BeiDou: 10 ms blocks, at least 80 ms)"),
                ("Doppler ±", self.doppler, "search range; with TCXO 10 kHz, without TCXO 40 kHz"),
                ("Step", self.step, "Doppler step (Galileo: half of it, BeiDou: a fifth)"),
                ("Start after", self.skip, "skip the beginning (settling)"),
                ("Peak/side ≥", self.threshold, "detection threshold 1"),
                ("Significance ≥", self.signif, "detection threshold 2 (σ above noise)"),
                ("Refinement", self.refine, "second, more sensitive pass (0 = off)")):
            box = QtWidgets.QVBoxLayout()
            lbl = QtWidgets.QLabel(name)
            lbl.setToolTip(tip)
            w.setToolTip(tip)
            box.addWidget(lbl)
            box.addWidget(w)
            form.addLayout(box)
        self.button = QtWidgets.QPushButton("Search satellites")
        self.button.setDefault(True)
        self.button.clicked.connect(self.start)
        self.save_button = QtWidgets.QPushButton("Save result …")
        self.save_button.setEnabled(False)
        self.save_button.clicked.connect(self.save)
        buttons = QtWidgets.QVBoxLayout()
        buttons.addWidget(self.button)
        buttons.addWidget(self.save_button)
        form.addStretch(1)
        form.addLayout(buttons)
        lay.addLayout(form)

        self.summary = QtWidgets.QLabel("No search run yet.")
        self.summary.setWordWrap(True)
        lay.addWidget(self.summary)

        split = QtWidgets.QSplitter(QtCore.Qt.Vertical)
        top = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
        self.p_bars = _plot("Significance per satellite (green = found)", "satellite",
                            "σ above noise")
        self.tab = _table(self.COLUMNS)
        self.tab.itemSelectionChanged.connect(self.selection)
        top.addWidget(self.p_bars)
        top.addWidget(self.tab)
        top.setSizes([380, 820])
        bottom = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
        self.p_surface = _plot("Correlation surface (choose a satellite in the table)",
                               "code phase [chips]", "Doppler [kHz]")
        self.image = pg.ImageItem()
        self.image.setColorMap(pg.colormap.get("viridis"))
        self.p_surface.addItem(self.image)
        self.p_profile = _plot("Doppler profile", "Doppler [kHz]", "peak / median")
        bottom.addWidget(self.p_surface)
        bottom.addWidget(self.p_profile)
        split.addWidget(top)
        split.addWidget(bottom)
        split.setSizes([360, 300])
        lay.addWidget(split, 1)

    @property
    def res(self):
        """First search result (GPS if it was searched)."""
        return self.results[0] if self.results else None

    def systems(self) -> tuple:
        return STEP_SYSTEMS[self.system.currentIndex()][1]

    def params(self, e, system: str = "gps"):
        kw = dict(fs=e["fs"], doppler_max=self.doppler.value() * 1000,
                  threshold=self.threshold.value(), z_threshold=self.signif.value(),
                  doppler_center=_band_offset(system, e["fc"]))
        if system == "glonass":
            from .glonass import acq_params as glo_params
            return glo_params(ms=self.ms.value(), doppler_step=self.step.value(), **kw)
        if system in OWN_BANDS:
            from . import b2a, b2b, b3i, e5a, e5b, g2, l2c, l5
            mod = {"g2": g2, "l2c": l2c, "b3i": b3i, "l5": l5, "e5a": e5a, "b2a": b2a, "e5b": e5b, "b2b": b2b}[system]
            return mod.acq_params(ms=max(MIN_ACQ_MS[system], self.ms.value()),
                                  doppler_step=self.step.value(), **kw)
        if system == "galileo":
            from .galileo import acq_params
            return acq_params(ms=_ms4(max(40, self.ms.value())),
                              doppler_step=self.step.value() / 2, **kw)
        if system == "beidou":
            from .beidou import acq_params as bds_params
            return bds_params(ms=_ms_periods(max(80, self.ms.value()), "beidou"),
                              doppler_step=self.step.value() / 5, **kw)
        return AcqParams(ms=self.ms.value(), doppler_step=self.step.value(), **kw)

    def refine_ms(self, system: str) -> int:
        ms = self.refine.value()
        return _ms_periods(ms, system) if ms else ms

    def start(self):
        e = self.main.input()
        if not e:
            return
        systems = self.systems()
        pars = [self.params(e, s) for s in systems]
        skip = self.skip.value()
        prior = stored_offset(e["file"], e["format"])

        def job(message):
            n = samples_per_ms(e["fs"])
            ms_read = max(max(p.ms for p in pars), *(self.refine_ms(s) for s in systems))
            start = int(round(skip * e["fs"] / 1000))
            iq = iqm.read_iq(e["file"], e["format"], start, ms_read * n, remove_dc=True)
            results = []
            for par in pars:
                what = {"galileo": "Galileo E01–E36", "beidou": "BeiDou C19–C58",
                        "glonass": "GLONASS channels R-07…R+06", "l5": "GPS L5 G01–G32",
                        "e5a": "Galileo E5a E01–E36",
                        "b2a": "BeiDou B2a C19–C58", "e5b": "Galileo E5b E01–E36",
                        "b2b": "BeiDou B2b C19–C58", "l2c": "GPS L2C G01–G32",
                        "b3i": "BeiDou B3I C01–C63",
                        "g2": "GLONASS G2 channels R-07…R+06"}.get(par.system, "GPS PRN 1–32")
                message(f"Searching {what}, Doppler "
                        f"±{par.doppler_max/1000:g} kHz, {par.ms} ms …")
                res = acquire(iq, par, start_sample=start,
                              **_known_offset(results, prior, par.system))
                message(f"  done in {res.compute_time:.1f} s, found: "
                        f"{', '.join(_sat_text(par.system, k.prn) for k in res.found()) or 'none'}")
                ref_ms = self.refine_ms(par.system)
                if ref_ms:
                    if res.offset_reliable:
                        message(f"Refinement with {ref_ms} ms …")
                        new = refine(res, iq, ref_ms)
                        message("  newly found: "
                                f"{', '.join(_sat_text(par.system, p) for p in new) or 'none'}")
                    else:
                        message("Refinement skipped (offset uncertain, < 3 satellites).")
                results.append(res)
            return results, iq, e["file"], systems

        self.main.run_job("Satellite search …", job, self.show_result, [self.button])

    def show_result(self, r):
        self.results, self.iq, path, systems = r
        self.main.live_panels.show_recording(self)
        self.save_button.setEnabled(True)
        self.main.acq_dict = {"_file": path, "_systems": tuple(systems),
                              "results": [res.as_dict() for res in self.results]}
        both = len(self.results) > 1
        lines = []
        for res in self.results:
            sys_ = res.params.system
            found = res.found()
            txt = (f"<b>{SYSTEM_NAMES[sys_] + ': ' if both else ''}Found: {len(found)} "
                   f"satellites</b> ({', '.join(_sat_text(sys_, k.prn) for k in found)})")
            if res.offset_hz is not None:
                txt += (f" &nbsp;·&nbsp; frequency offset {res.offset_hz:+.0f} Hz ≈ "
                        f"{res.offset_ppm:+.2f} ppm" + ("" if res.offset_reliable else " (uncertain)"))
            for h in res.notes:
                txt += f"<br>Note: {h}"
            lines.append(txt)
        self.summary.setText("<br>".join(lines))

        all_systems = [res.params.system for res in self.results]

        def xpos(system, prn):
            return _bar_x(system, prn, all_systems)
        # bars
        self.p_bars.clear()
        chans = [(res.params.system, k) for res in self.results
                 for k in sorted(res.channels, key=lambda k: k.prn)]
        brushes = [pg.mkBrush("#2ca02c" if k.ok else ("#ff7f0e" if k.detected else "#9a9a9a"))
                   for _, k in chans]
        self.p_bars.addItem(pg.BarGraphItem(x=[xpos(s, k.prn) for s, k in chans],
                                            height=[k.significance for _, k in chans],
                                            width=0.7, brushes=brushes, pens=[None] * len(chans)))
        self.p_bars.addItem(pg.InfiniteLine(pos=self.results[0].params.z_threshold, angle=0,
                                            pen=pg.mkPen("r", style=QtCore.Qt.DashLine)))
        ticks, dividers = _bar_ticks(all_systems)
        self.p_bars.getAxis("bottom").setTicks([ticks])
        self.p_bars.setLabel("bottom", _bar_label(all_systems))
        for divider in dividers:
            self.p_bars.addItem(pg.InfiniteLine(pos=divider, angle=90,
                                                pen=pg.mkPen("#888888", width=1)))
        # table
        self.tab.setRowCount(0)
        for sys_, k in sorted(chans, key=lambda c: -c[1].significance):
            r = self.tab.rowCount()
            self.tab.insertRow(r)
            values = [_sat_text(sys_, k.prn), k.status + (" (refined)" if k.refined else ""),
                      f"{k.significance:.1f}", f"{k.ratio:.2f}",
                      f"{k.cn0_dbhz:.1f}" if k.detected else "–", f"{k.doppler:+.0f}",
                      f"{k.sat_doppler:+.0f}" if k.sat_doppler is not None else "–",
                      f"{k.code_phase_chips:.2f}", k.note]
            for c, w in enumerate(values):
                it = _cell(w, QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter if c in (1, 8)
                           else QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
                if k.ok:
                    _mark(it, "ok")
                elif k.detected:
                    _mark(it, "error")
                self.tab.setItem(r, c, it)
            self.tab.item(r, 0).setData(QtCore.Qt.UserRole, f"{sys_}:{k.prn}")
        if self.tab.rowCount():
            self.tab.selectRow(0)

    def selection(self):
        if not self.results or not self.tab.selectedItems():
            return
        system, prn = _row_key(self.tab)
        res = next(r for r in self.results if r.params.system == system)
        par = res.params
        k = res.channel(prn)
        name = _sat_long(system, prn)
        # recompute the surface only for this satellite (fast, saves memory)
        d = par.dopplers()
        raw = correlate_for(self.iq, par, [prn], d, surface_prns=[prn])
        s = raw["surfaces"][prn]
        n = s.shape[1]
        g = max(1, n // 512)
        m = (n // g) * g
        s_small = s[:, :m].reshape(s.shape[0], -1, g).max(axis=2)
        db = 10 * np.log10(s_small / np.mean(s))
        self.image.setImage(db.T, levels=(0, max(3.0, float(db.max()))))
        chips = m * F_CHIP / par.fs
        self.image.setRect(QtCore.QRectF(0, d[0] / 1000, chips, (d[-1] - d[0]) / 1000))
        self.p_surface.setTitle(f"Correlation surface {name} [dB above mean]"
                                + ("" if system == "gps" else " – data + pilot, BOC"),
                                size="10pt")
        prof = raw["profile"][0]
        self.p_profile.clear()
        self.p_profile.plot(d / 1000, prof / np.median(prof), pen=pg.mkPen("#1f77b4", width=1.5),
                            symbol="o", symbolSize=4)
        self.p_profile.addItem(pg.InfiniteLine(pos=k.doppler / 1000, angle=90,
                                               pen=pg.mkPen("r", style=QtCore.Qt.DotLine)))
        if res.offset_hz is not None:
            self.p_profile.addItem(pg.InfiniteLine(pos=res.offset_hz / 1000, angle=90,
                                                   pen=pg.mkPen("#777", style=QtCore.Qt.DashLine)))
        self.p_profile.setTitle(f"{name}: Doppler profile, peak {k.doppler:+.0f} Hz "
                                "(grey: estimated offset)", size="10pt")

    def save(self):
        if not self.results:
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Save acquisition result", str(self.main.suggest("acq.json")),
            "JSON (*.json)")
        if path:
            data = (self.results[0].as_dict() if len(self.results) == 1 else
                    {"stage": "acquisition", "systems": [r.as_dict() for r in self.results]})
            with open(path, "w", encoding="utf-8") as fh:
                json.dump(data, fh, indent=2, ensure_ascii=False)
            self.main.log(f"Saved: {path}")


# ---------------------------------------------------------------- tab: tracking

class TrackTab(QtWidgets.QWidget):
    COLUMNS = ["Sat", "Status", "Duration [s]", "Bit boundary", "PLL from [s]", "C/N0 [dB-Hz]",
               "Lock [%]", "Doppler [Hz]", "Rate [Hz/s]"]

    def __init__(self, main):
        super().__init__()
        self.main = main
        self.tracks = []
        self.par = None
        self.source = ""
        lay = QtWidgets.QVBoxLayout(self)
        form = QtWidgets.QHBoxLayout()
        self.duration = _number_field(0, 0, 36000, 1, 1, "s")
        self.duration.setSpecialValueText("all")
        self.coh = QtWidgets.QComboBox()
        self.coh.addItems(["1", "2", "4", "5", "10", "20"])
        self.coh.setCurrentText("10")
        self.bn_pll = _number_field(8.0, 1, 50, 1, 1, "Hz")
        self.bn_dll = _number_field(0.5, 0.05, 10, 2, 0.1, "Hz")
        for name, w, tip in (
                ("Duration", self.duration, "tracked time from the start (0 = to end of file)"),
                ("coherent [ms]", self.coh, "integration of the PLL within one bit"),
                ("PLL bandwidth", self.bn_pll, "smaller = quieter, larger = follows faster"),
                ("DLL bandwidth", self.bn_dll, "code loop (carrier-aided)")):
            box = QtWidgets.QVBoxLayout()
            lbl = QtWidgets.QLabel(name)
            lbl.setToolTip(tip)
            w.setToolTip(tip)
            box.addWidget(lbl)
            box.addWidget(w)
            form.addLayout(box)
        form.addWidget(_note("Start values come from the satellite search (run automatically "
                             "if needed). Channels run in parallel on all cores."), 1)
        self.button = QtWidgets.QPushButton("Track satellites")
        self.button.clicked.connect(self.start)
        self.load_button = QtWidgets.QPushButton("Load tracks …")
        self.load_button.clicked.connect(self.load_npz)
        self.save_button = QtWidgets.QPushButton("Save tracks …")
        self.save_button.setEnabled(False)
        self.save_button.clicked.connect(self.save)
        buttons = QtWidgets.QGridLayout()
        buttons.addWidget(self.button, 0, 0, 1, 2)
        buttons.addWidget(self.load_button, 1, 0)
        buttons.addWidget(self.save_button, 1, 1)
        form.addLayout(buttons)
        lay.addLayout(form)

        self.tab = _table(self.COLUMNS)
        self.tab.itemSelectionChanged.connect(self.show_channel)
        tsplit = QtWidgets.QSplitter(QtCore.Qt.Vertical)
        tsplit.setChildrenCollapsible(False)
        tsplit.addWidget(self.tab)

        self.subtabs = QtWidgets.QTabWidget()
        # overview
        ovw = QtWidgets.QWidget()
        g = QtWidgets.QGridLayout(ovw)
        self.p_bits = _plot("Navigation data: GPS prompt I, 20 ms average · Galileo E1-B, "
                            "4 ms symbols · BeiDou B1C data, 10 ms symbols (sign = bits)",
                            "time [s]")
        self.p_cn0 = _plot("Signal strength", "time [s]", "C/N0 [dB-Hz]")
        self.p_dopp = _plot("Doppler relative to the mean", "time [s]", "Hz")
        self.p_lock = _plot("PLL lock indicator (1 = locked)", "time [s]", "cos 2Δφ")
        _legend(self.p_cn0)
        for i, p in enumerate((self.p_bits, self.p_cn0, self.p_dopp, self.p_lock)):
            g.addWidget(p, i // 2, i % 2)
        for p in (self.p_cn0, self.p_dopp, self.p_lock):
            p.setXLink(self.p_bits)
        self.subtabs.addTab(ovw, "Overview")
        # channel
        chan = QtWidgets.QWidget()
        g2 = QtWidgets.QGridLayout(chan)
        self.p_iq = _plot("Prompt I/Q", "I", "Q")
        self.p_iq.setAspectLocked(True)
        self.p_iqtime = _plot("Prompt I and Q over time (coherent sums)", "time [s]")
        self.p_epl = _plot("|Early|, |Prompt|, |Late| (50 ms average)", "time [s]")
        self.p_disc = _plot("Discriminators: DLL [chips], PLL [cycles]", "time [s]")
        _legend(self.p_epl)
        _legend(self.p_disc)
        _legend(self.p_iqtime)
        for i, p in enumerate((self.p_iq, self.p_iqtime, self.p_epl, self.p_disc)):
            g2.addWidget(p, i // 2, i % 2)
        self.p_epl.setXLink(self.p_iqtime)
        self.p_disc.setXLink(self.p_iqtime)
        self.subtabs.addTab(chan, "Channel (choose in the table)")
        self.subtabs.setMinimumHeight(220)
        tsplit.addWidget(self.subtabs)
        tsplit.setSizes([200, 460])
        lay.addWidget(tsplit, 1)

    def params(self, e):
        return TrackParams(fs=e["fs"], fmt=e["format"],
                           duration=self.duration.value() or None,
                           coh_ms=int(self.coh.currentText()),
                           bn_pll=self.bn_pll.value(), bn_dll=self.bn_dll.value())

    def start(self, then=None):
        e = self.main.input()
        if not e:
            return
        self._then = then
        par = self.params(e)
        acq = self.main.acq_dict
        acq_tab = self.main.acq_tab
        systems = acq_tab.systems()
        acq_pars = {sys_: acq_tab.params(e, sys_) for sys_ in systems}
        refine_ms = {sys_: acq_tab.refine_ms(sys_) for sys_ in systems}
        skip = acq_tab.skip.value()
        prior = stored_offset(e["file"], e["format"])
        path = e["file"]
        if acq is not None and (acq.get("_file") != path
                                or tuple(acq.get("_systems", ())) != tuple(systems)):
            acq = None

        def job(message):
            nonlocal acq
            acq_res = None
            if acq is None:
                message("No satellite search for this file – running it first …")
                results, iq = [], None
                for sys_ in systems:
                    res, iq_s = staged_search(path, e["format"], acq_pars[sys_], skip_ms=skip,
                                              refine_ms=refine_ms[sys_], report=message,
                                              **_known_offset(results, prior, sys_))
                    message(f"  {SYSTEM_NAMES[sys_]}: found "
                            f"{', '.join(_sat_text(sys_, k.prn) for k in res.found()) or 'none'}")
                    results.append(res)
                    if iq is None or iq_s.size > iq.size:
                        iq = iq_s
                acq = {"results": [r.as_dict() for r in results]}
                acq_res = (results, iq, path, systems)
            starts = [st for a in acq["results"] for st in starts_from_acq(a)]
            if not starts:
                raise SystemExit("No satellites found – nothing to track.")
            message(f"Tracking {', '.join(_sat_text(st.system, st.prn) for st in starts)} …")
            tracks = track_all(path, starts, par, progress=lambda tr: message(
                f"  {tr.name}: {len(tr) * PERIOD_MS.get(tr.system, 1)} ms in "
                f"{tr.compute_time:.1f} s – {tr.status}"))
            return tracks, acq_res

        self.main.run_job("Tracking …", job, self.done, [self.button, self.load_button])
        self.par = par

    def done(self, r):
        tracks, acq_res = r
        if acq_res is not None:
            self.main.acq_tab.show_result(acq_res)
        self.source = (self.main.input(quiet=True) or {}).get("file", "")
        self.show_tracks(tracks)
        then, self._then = getattr(self, "_then", None), None
        if then:
            then()

    def show_tracks(self, tracks):
        self.main.live_panels.show_recording(self)
        self.tracks = tracks
        self.save_button.setEnabled(bool(tracks))
        self.tab.setRowCount(0)
        for tr in tracks:
            z = tr.summary()
            r = self.tab.rowCount()
            self.tab.insertRow(r)
            values = [_sat_text(tr.system, tr.prn), tr.status, f"{z.get('duration_s', 0):.2f}",
                      "–" if z.get("bit_boundary") is None else z["bit_boundary"],
                      "–" if z.get("pll_from_s") is None else f"{z['pll_from_s']:.2f}",
                      "–" if z.get("cn0_mean_dbhz") is None else f"{z['cn0_mean_dbhz']:.1f}",
                      f"{100*z.get('lock_fraction', 0):.1f}",
                      f"{np.median(tr.data['f_carrier']):+.0f}" if len(tr) else "–",
                      "–" if z.get("doppler_rate_hz_s") is None else f"{z['doppler_rate_hz_s']:+.2f}"]
            for c, w in enumerate(values):
                it = _cell(w, QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter if c == 1
                           else QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
                ok = tr.status == "tracking" and z.get("lock_fraction", 0) > 0.8
                _mark(it, "ok" if ok else "error")
                self.tab.setItem(r, c, it)
            self.tab.item(r, 0).setData(QtCore.Qt.UserRole, f"{tr.system}:{tr.prn}")
        for p in (self.p_bits, self.p_cn0, self.p_dopp, self.p_lock):
            p.clear()
        ticks = []
        for i, tr in enumerate(tracks):
            if len(tr) < {"galileo": 10, "beidou": 4}.get(tr.system, 40):
                continue
            color = COLORS[i % len(COLORS)]
            pen = pg.mkPen(color, width=1.5)
            d = tr.data
            t = tr.t
            if tr.system == "galileo":
                # E1-B data symbols: one per 4 ms code period (PLL mode only)
                ok = d["mode"] == MODE_PLL
                ib, tb = -d["id"][ok], t[ok]
            elif tr.system == "beidou":
                # B1C data symbols: one per 10 ms period, in quadrature to the pilot
                ok = d["mode"] == MODE_PLL
                ib, tb = -d["qd"][ok], t[ok]
            else:
                # prompt I averaged over 20 ms (from the bit boundary)
                b0 = tr.bit_boundary or 0
                nb = (len(tr) - b0) // 20
                ib = d["ip"][b0:b0 + max(nb, 0) * 20].reshape(max(nb, 0), 20).mean(axis=1)
                tb = t[b0:b0 + max(nb, 0) * 20:20]
            if ib.size:
                norm = np.percentile(np.abs(ib), 90) or 1.0
                self.p_bits.plot(tb, np.clip(ib / norm, -1.5, 1.5) * 0.35 + i,
                                 pen=pg.mkPen(color, width=1), stepMode=None)
            ticks.append((i, tr.name))
            self.p_cn0.plot(t, d["cn0"], pen=pen, name=tr.name, connect="finite")
            f = d["f_carrier"]
            self.p_dopp.plot(t, f - np.median(f), pen=pen)
            self.p_lock.plot(t, d["lock"], pen=pen, connect="finite")
        self.p_bits.getAxis("left").setTicks([ticks])
        self.p_dopp.setYRange(-30, 30)
        self.p_lock.setYRange(-0.2, 1.05)
        if self.tab.rowCount():
            self.tab.selectRow(0)

    def show_channel(self):
        if not self.tracks or not self.tab.selectedItems():
            return
        system, prn = _row_key(self.tab)
        tr = next(s for s in self.tracks if s.prn == prn and s.system == system)
        if len(tr) < 2:
            return
        coh = self.par.coh_ms if self.par else int(self.coh.currentText())
        _draw_channel(tr, coh, self.p_iq, self.p_iqtime, self.p_epl, self.p_disc)

    def save(self):
        if not self.tracks:
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Save tracks", str(self.main.suggest("tracks.npz")), "NumPy (*.npz)")
        if path:
            e = self.main.input(quiet=True) or {}
            save(path, self.tracks, self.par or TrackParams(), e.get("file", ""))
            self.main.log(f"Saved: {path}")

    def load_npz(self):
        path, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "Load tracks", str(self.main.suggest("")), "NumPy (*.npz)")
        if path:
            tracks, meta = load(path)
            self.main.log(f"Tracks loaded: {path} (source {meta.get('source')})")
            self.source = meta.get("source") or ""
            self.show_tracks(tracks)


# ---------------------------------------------------------------- tab: navigation

class NavTab(QtWidgets.QWidget):
    COLUMNS = ["Sat", "Status", "Bits/symbols", "Subframes / words", "Parity/CRC ok", "Week",
               "First transmit time"]

    def __init__(self, main):
        super().__init__()
        self.main = main
        self.channels = []
        self.tracks = {}
        self.source = ""
        lay = QtWidgets.QVBoxLayout(self)
        head = QtWidgets.QHBoxLayout()
        head.addWidget(_note(
            "Combines 20 code periods into one navigation bit, searches for the preamble "
            "10001011, checks the parity of every word and reads transmit time (TOW), week, "
            "clock correction and ephemerides. A complete ephemeris (subframes 1–3) "
            "takes 18 s in a row – use recordings of about 40 s or more. Galileo (I/NAV): "
            "250 symbols/s, sync pattern, deinterleaver, Viterbi decoder and CRC per 2 s page; "
            "the ephemeris (words 1–4) comes once per 30 s. BeiDou (B-CNAV1): 18 s frames "
            "from the pilot's secondary code, BCH, LDPC and CRC; every frame carries the "
            "complete ephemeris. Without a tracking "
            "result, tracking runs first."), 1)
        head.setAlignment(QtCore.Qt.AlignTop)
        self.button = QtWidgets.QPushButton("Decode navigation message")
        self.button.clicked.connect(self.start)
        self.save_button = QtWidgets.QPushButton("Save result …")
        self.save_button.setEnabled(False)
        self.save_button.clicked.connect(self.save)
        head.addWidget(self.button)
        head.addWidget(self.save_button)
        lay.addLayout(head)

        self.tab = _table(self.COLUMNS)
        self.tab.itemSelectionChanged.connect(self.show_channel)
        split = QtWidgets.QSplitter(QtCore.Qt.Vertical)
        split.setChildrenCollapsible(False)
        split.addWidget(self.tab)
        self.p_bits = _plot("Navigation bits and detected subframes (GPS) or pages (Galileo) "
                            "– colour = subframe or word type, red = parity/CRC error", "time [s]")
        split.addWidget(self.p_bits)
        self.tree = QtWidgets.QTreeWidget()
        self.tree.setHeaderLabels(["Field", "Value", "Unit"])
        self.tree.header().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
        self.p_bits.setMinimumHeight(140)
        split.addWidget(self.tree)
        split.setSizes([200, 220, 220])
        lay.addWidget(split, 1)

    def start(self):
        tt = self.main.track_tab
        if not tt.tracks:
            self.main.log("No tracking for this file yet – tracking first …")
            tt.start(then=self.decode)
        else:
            self.decode()

    def decode(self):
        tt = self.main.track_tab
        if not tt.tracks:
            return
        from . import bcnav1, inav
        self.source = tt.source
        gps = [tr for tr in tt.tracks if tr.system == "gps"]
        gal = [tr for tr in tt.tracks if tr.system == "galileo"]
        bds = [tr for tr in tt.tracks if tr.system == "beidou"]
        glo = [tr for tr in tt.tracks if tr.system in GLONASS]
        self.tracks = {(tr.system, tr.prn): tr for tr in tt.tracks}
        from . import bcnav2, bcnav3, cnav, d1nav, fnav, gnav
        band = {s: [tr for tr in tt.tracks if tr.system == s] for s in OWN_BANDS}
        self.channels = ((nav.decode(gps, nav.reference_from_file(self.source)) if gps else [])
                         + inav.decode(gal) + bcnav1.decode(bds) + gnav.decode(glo)
                         + cnav.decode(band["l5"]) + fnav.decode(band["e5a"])
                         + bcnav2.decode(band["b2a"]) + inav.decode(band["e5b"])
                         + bcnav3.decode(band["b2b"]) + cnav.decode(band["l2c"])
                         + d1nav.decode(band["b3i"]))
        self.fs = tt.tracks[0].fs
        for k in self.channels:
            if _system(k) in OWN_BANDS and _system(k) not in GLONASS:
                msgs = _l5_messages(k)
                self.main.log(f"  {_sat_text(_system(k), k.prn)}: {len(msgs)} "
                              f"{L5_UNIT[_system(k)]} – {k.note or 'ephemeris complete'}")
            elif _system(k) in GLONASS:
                self.main.log(f"  {_sat_text(_system(k), k.prn)}: {len(k.strings)} strings "
                              f"– {k.note}")
            elif _system(k) == "beidou":
                self.main.log(f"  C{k.prn:02d}: {len(k.frames)} frames, "
                              f"{2 * len(k.frames) - k.crc_errors}/{2 * len(k.frames)} CRC ok "
                              f"– {k.note}")
            elif _is_gal(k):
                self.main.log(f"  E{k.prn:02d}: {len(k.pages)} pages, "
                              f"{len(k.pages) - k.crc_errors} CRC ok – {k.note}")
            else:
                self.main.log(f"  PRN {k.prn:2d}: {len(k.subframes)} subframes, "
                              f"{k.words - k.parity_errors}/{k.words} words ok – {k.note}")
        self.show_result()

    def show_result(self):
        self.main.live_panels.show_recording(self)
        self.save_button.setEnabled(bool(self.channels))
        self.tab.setRowCount(0)
        for k in self.channels:
            r = self.tab.rowCount()
            self.tab.insertRow(r)
            tm = k.time_mark()
            if _system(k) in OWN_BANDS and _system(k) not in GLONASS:
                values = _l5_row(k, tm)
                some = bool(_l5_messages(k))
            elif _system(k) in GLONASS:
                values = [_sat_text(_system(k), k.prn), k.note, k.bits,
                          " ".join(str(s.m) + ("'" if s.corrected else "")
                                   for s in k.strings) or "–",
                          f"{len(k.strings)} Hamming ok" if k.strings else "–",
                          "–" if k.week is None else k.week,
                          nav.gps_time_text(k.week, tm["tow_s"]) if tm else "–"]
                some = bool(k.strings)
            elif _system(k) == "beidou":
                values = [f"C{k.prn:02d}", k.note, k.symbols,
                          " ".join("F" + ("" if f.sf2_ok and f.sf3_ok else "*")
                                   for f in k.frames) or "–",
                          f"{2 * len(k.frames) - k.crc_errors}/{2 * len(k.frames)}"
                          if k.frames else "–",
                          "–" if k.week is None else f"{k.week} (BDT)",
                          _bdt_text(k.week, tm["tow_s"]) if tm else "–"]
                some = bool(k.frames)
            elif _is_gal(k):
                values = [f"E{k.prn:02d}", k.note, k.symbols,
                          " ".join(str(p.word_type) + ("" if p.crc_ok else "*")
                                   for p in k.pages) or "–",
                          f"{len(k.pages) - k.crc_errors}/{len(k.pages)}" if k.pages else "–",
                          "–" if k.week is None else f"{k.week} (GST)",
                          _gst_text(k.week, tm["tow_s"]) if tm else "–"]
                some = bool(k.pages)
            else:
                values = [k.prn, k.note, len(k.stream),
                          " ".join(str(sf.id) + ("" if sf.ok else "*") for sf in k.subframes) or "–",
                          f"{k.words - k.parity_errors}/{k.words}" if k.words else "–",
                          "–" if k.week is None else k.week,
                          nav.gps_time_text(k.week, tm["tow_s"]) if tm else "–"]
                some = bool(k.subframes)
            for c, w in enumerate(values):
                it = _cell(w, QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter if c in (1, 3, 6)
                           else QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
                _mark(it, "ok" if k.ephemeris else ("partial" if some else "error"))
                self.tab.setItem(r, c, it)
            self.tab.item(r, 0).setData(QtCore.Qt.UserRole, f"{_system(k)}:{k.prn}")
        self.draw()
        if self.tab.rowCount():
            self.tab.selectRow(0)

    def draw(self):
        p = self.p_bits
        p.clear()
        ticks = []
        sf_colors = {1: "#4c9be8", 2: "#59c07a", 3: "#e8b04c", 4: "#b07ad8", 5: "#9aa4ad"}
        for i, k in enumerate(self.channels):
            if _system(k) in OWN_BANDS and _system(k) not in GLONASS:
                ticks.append((i, _sat_text(_system(k), k.prn)))
                self._draw_l5(i, k)
                continue
            if _system(k) in GLONASS:
                ticks.append((i, _sat_text(_system(k), k.prn)))
                self._draw_strings(i, k)
                continue
            if _is_gal(k):
                ticks.append((i, f"E{k.prn:02d}"))
                self._draw_pages(i, k)
                continue
            if _system(k) == "beidou":
                ticks.append((i, f"C{k.prn:02d}"))
                self._draw_frames(i, k)
                continue
            ticks.append((i, f"PRN {k.prn}"))
            st = k.stream
            if len(st) == 0:
                continue
            t = st.sample / self.fs
            dt = 0.02
            for sf in k.subframes:
                n = min(nav.BITS_PER_WORD * len(sf.parity), len(st) - sf.bit)
                color = QtGui.QColor(sf_colors[sf.id])
                color.setAlpha(70)
                p.addItem(pg.BarGraphItem(x0=[t[sf.bit]], width=[n * dt], y0=[i - 0.45],
                                          height=[0.9], brush=color, pen=pg.mkPen(None)))
                for w, ok in enumerate(sf.parity):
                    if not ok:
                        a = sf.bit + w * nav.BITS_PER_WORD
                        p.addItem(pg.BarGraphItem(x0=[t[a]], width=[nav.BITS_PER_WORD * dt],
                                                  y0=[i - 0.45], height=[0.9],
                                                  brush=pg.mkBrush(230, 60, 60, 110),
                                                  pen=pg.mkPen(None)))
                txt = pg.TextItem(f"SF {sf.id} · TOW {sf.tow_s:.0f}", color="#333", anchor=(0, 0))
                f = txt.textItem.font()
                f.setPointSizeF(8)
                txt.setFont(f)
                txt.setPos(t[sf.bit], i + 0.45)
                p.addItem(txt)
            norm = np.percentile(np.abs(st.soft), 90) or 1.0
            y = np.clip(st.soft / norm, -1.5, 1.5) * 0.22 + i - 0.05
            p.plot(t, y, pen=None, symbol="o", symbolSize=3, symbolBrush="k", symbolPen=None)
        p.getAxis("left").setTicks([ticks])
        p.setYRange(-0.5, max(1, len(self.channels)) - 0.5, padding=0.02)

    def _draw_l5(self, i, k):
        """L5 and E5b band: the decoded CNAV messages (6 s, L2C 12 s), F/NAV pages (10 s),
        I/NAV pages (2 s), B-CNAV2 (3 s) or B-CNAV3 frames (1 s), coloured by type, red = CRC error."""
        p = self.p_bits
        system = _system(k)
        length = {"l5": 6.0, "e5a": 10.0, "b2a": 3.0, "e5b": 2.0, "b2b": 1.0,
                  "l2c": 12.0,
                  "b3i": 0.6 if system == "b3i" and _is_geo(k.prn) else 6.0}[system]
        palette = ["#4c9be8", "#59c07a", "#e8b04c", "#b07ad8", "#9aa4ad", "#e87a9a"]
        for m in _l5_messages(k):
            mt = _l5_type(m)
            bad = system in PAGES and not m.crc_ok
            color = QtGui.QColor("#e64646" if bad else palette[hash(mt) % len(palette)])
            color.setAlpha(110 if bad else 70)
            t0 = m.sample / self.fs
            p.addItem(pg.BarGraphItem(x0=[t0], width=[length - 0.05], y0=[i - 0.45],
                                      height=[0.9], brush=color, pen=pg.mkPen(None)))
            txt = pg.TextItem(f"W{mt}" if system == "e5b" else f"SF {mt}" if system == "b3i" else str(mt) if system == "b2b" else
                              f"{'page' if system == 'e5a' else 'type'} {mt}", color="#333",
                              anchor=(0, 0))
            font = txt.textItem.font()
            font.setPointSizeF(8)
            txt.setFont(font)
            txt.setPos(t0, i + 0.45)
            p.addItem(txt)

    def _draw_strings(self, i, k):
        """GLONASS: the decoded 2-s strings (1.7 s data + 0.3 s time mark)."""
        p = self.p_bits
        for s in k.strings:
            color = QtGui.QColor("#4c9be8" if s.m <= 4 else "#9aa4ad")
            color.setAlpha(70)
            p.addItem(pg.BarGraphItem(x0=[s.sample / self.fs], width=[1.7], y0=[i - 0.45],
                                      height=[0.9], brush=color, pen=pg.mkPen(None)))
            p.addItem(pg.BarGraphItem(x0=[s.sample / self.fs + 1.7], width=[0.3],
                                      y0=[i - 0.45], height=[0.9],
                                      brush=pg.mkBrush(232, 176, 76, 110), pen=pg.mkPen(None)))
            txt = pg.TextItem(f"S{s.m}", color="#333", anchor=(0, 0))
            f = txt.textItem.font()
            f.setPointSizeF(8)
            txt.setFont(f)
            txt.setPos(s.sample / self.fs, i + 0.45)
            p.addItem(txt)

    def _draw_pages(self, i, k):
        """Galileo: soft E1-B symbols and the decoded pages (2 s each)."""
        from . import inav
        p = self.p_bits
        colors = {0: "#9aa4ad", 1: "#4c9be8", 2: "#4c9be8", 3: "#4c9be8", 4: "#4c9be8",
                  5: "#59c07a", 6: "#e8b04c", 10: "#b07ad8"}
        for pg_ in k.pages:
            color = QtGui.QColor("#e64646" if not pg_.crc_ok else colors.get(pg_.word_type,
                                                                              "#cccccc"))
            color.setAlpha(110 if not pg_.crc_ok else 70)
            p.addItem(pg.BarGraphItem(x0=[pg_.sample / self.fs], width=[1.96], y0=[i - 0.45],
                                      height=[0.9], brush=color, pen=pg.mkPen(None)))
            txt = pg.TextItem(f"W{pg_.word_type}", color="#333", anchor=(0, 0))
            f = txt.textItem.font()
            f.setPointSizeF(8)
            txt.setFont(f)
            txt.setPos(pg_.sample / self.fs, i + 0.45)
            p.addItem(txt)
        tr = self.tracks.get(("galileo", k.prn))
        if tr is not None:
            soft, _k, samples = inav.soft_symbols(tr)
            if soft.size:
                y = np.clip(soft, -1.5, 1.5) * 0.22 + i - 0.05
                p.plot(samples / self.fs, y, pen=None, symbol="o", symbolSize=2,
                       symbolBrush="k", symbolPen=None)

    def _draw_frames(self, i, k):
        """BeiDou: soft data symbols and the decoded 18 s frames (SF1, SF2, SF3)."""
        from . import bcnav1
        p = self.p_bits
        parts = ((0, bcnav1.SF1_SYMBOLS, "#9aa4ad", None),
                 (bcnav1.SF1_SYMBOLS, bcnav1.FRAME_SYMBOLS - bcnav1.SF1_SYMBOLS, "#4c9be8", None))
        for f in k.frames:
            t0 = f.sample / self.fs
            for a, n, col, _ in parts:
                bad = a > 0 and not (f.sf2_ok and f.sf3_ok)
                color = QtGui.QColor("#e64646" if bad else col)
                color.setAlpha(110 if bad else 70)
                p.addItem(pg.BarGraphItem(x0=[t0 + a * 0.01], width=[n * 0.01 - 0.02],
                                          y0=[i - 0.45], height=[0.9], brush=color,
                                          pen=pg.mkPen(None)))
            txt = pg.TextItem(f"SOH {f.soh} s" + ("" if f.sow is None else
                                                  f" · SOW {f.sow:.0f}"), color="#333",
                              anchor=(0, 0))
            font = txt.textItem.font()
            font.setPointSizeF(8)
            txt.setFont(font)
            txt.setPos(t0, i + 0.45)
            p.addItem(txt)
        tr = self.tracks.get(("beidou", k.prn))
        if tr is not None and len(tr):
            d = tr.data
            ok = d["mode"] == MODE_PLL
            soft = -np.asarray(d["qd"])[ok]
            if soft.size:
                norm = np.percentile(np.abs(soft), 90) or 1.0
                y = np.clip(soft / norm, -1.5, 1.5) * 0.22 + i - 0.05
                p.plot(np.asarray(d["sample"])[ok] / self.fs, y, pen=None, symbol="o",
                       symbolSize=2, symbolBrush="k", symbolPen=None)

    def _show_beidou(self, k, row, value_text):
        tm = k.time_mark()
        if tm:
            z = row(None, "Time mark", f"code period {tm['period']} at sample {tm['sample']:.1f}")
            row(z, "transmitted (GPS second of week)", f"{tm['tow_s']:.3f}", "s")
            row(z, "BeiDou time", _bdt_text(k.week, tm["tow_s"]))
            z.setExpanded(True)
        if k.ephemeris:
            e = k.ephemeris
            z = row(None, "Ephemeris and clock (subframe 2)", f"IODE {e['iode']}")
            for name, v in e.items():
                row(z, name, "–" if v is None else value_text(v))
            z.setExpanded(True)
        for title, d in (("BDGIM ionosphere (page 1)", k.iono), ("BDT–UTC (page 1)", k.utc),
                         ("Earth orientation (page 3)", k.eop)):
            if d:
                z = row(None, title)
                for name, v in d.items():
                    row(z, name, "–" if v is None else value_text(v))
        if k.almanac:
            z = row(None, "Almanac (pages 2 and 4)", f"{len(k.almanac)} satellites")
            for prn, a in sorted(k.almanac.items()):
                row(z, f"C{prn:02d}", f"{a['source']}, √A {a['sqrt_a']:.1f}, "
                    f"i {np.degrees(a['i0']):.2f}°, health {a['health']}")
        for gnss, g in sorted(k.bgto.items()):
            z = row(None, f"Time offset BDT − {({1: 'GPS', 2: 'Galileo', 3: 'GLONASS'}).get(gnss, gnss)} "
                    "(BGTO, page 3)", f"{g['a0'] * 1e9:+.2f} ns")
            for name, v in g.items():
                row(z, name, value_text(v))
        for f in k.frames:
            z = row(None, f"Frame, SOH {f.soh} s",
                    ("–" if f.sow is None else f"SOW {f.sow:.0f} s")
                    + f" · SF2 CRC {'✓' if f.sf2_ok else '✗'} · SF3 CRC {'✓' if f.sf3_ok else '✗'}"
                    + f" · SF1 margin {f.sf1_margin:.2f}")
            row(z, "code period", f.period)
            row(z, "PRN (subframe 1)", f.prn)
            if f.sf3_ok:
                for name, v in f.sf3.items():
                    if not isinstance(v, dict):
                        row(z, f"SF3 {name}", value_text(v))
        if not k.frames:
            row(None, k.note)

    def _show_galileo(self, k, row, value_text):
        tm = k.time_mark()
        if tm:
            z = row(None, "Time mark", f"code period {tm['period']} at sample {tm['sample']:.1f}")
            row(z, "transmitted (GST second of week)", f"{tm['tow_s']:.3f}", "s")
            row(z, "Galileo system time", _gst_text(k.week, tm["tow_s"]))
            z.setExpanded(True)
        for title, d in (("Ephemeris (complete, words 1–4)", k.ephemeris),
                         ("Ionosphere, BGD, health (word 5)", k.iono),
                         ("GST–UTC (word 6)", k.utc), ("GPS–Galileo time offset (word 10)", k.ggto)):
            if d:
                z = row(None, title, f"IODnav {d['iodnav']}" if "iodnav" in d else "")
                for name, v in d.items():
                    row(z, name, "–" if v is None else value_text(v))
                z.setExpanded(title.startswith("Ephemeris"))
        for pg_ in k.pages:
            z = row(None, f"Page, word {pg_.word_type}",
                    ("–" if pg_.tow_s is None else f"TOW {pg_.tow_s:.0f} s")
                    + f" · CRC {'✓' if pg_.crc_ok else '✗'} · Viterbi quality {pg_.quality:.2f}")
            row(z, "code period", pg_.period)
            for name, v in pg_.fields.items():
                row(z, name, value_text(v))
        if not k.pages:
            row(None, k.note)

    def show_channel(self):
        self.tree.clear()
        if not self.channels or not self.tab.selectedItems():
            return
        system, prn = _row_key(self.tab)
        k = next(x for x in self.channels if x.prn == prn and _system(x) == system)
        units = {n: t[4] for tab in list(nav.FIELDS_SF.values()) +
                 [nav.FIELDS_IONO_UTC, nav.FIELDS_PAGE] for n, t in tab.items()}

        def row(parent, name, value="", unit=""):
            it = QtWidgets.QTreeWidgetItem([str(name), str(value), unit])
            it.setTextAlignment(1, QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
            (parent.addChild(it) if parent else self.tree.addTopLevelItem(it))
            return it

        def value_text(v):
            return str(v) if isinstance(v, (int, str)) else f"{v:.12g}"

        if _is_gal(k):
            self._show_galileo(k, row, value_text)
            return
        if _system(k) in OWN_BANDS and _system(k) not in GLONASS:
            tm = k.time_mark()
            if tm:
                z = row(None, "Time mark", f"message start at sample {tm['sample']:.1f}")
                row(z, "transmitted (second of week)", f"{tm['tow_s']:.0f}", "s")
                z.setExpanded(True)
            if k.ephemeris:
                z = row(None, "Ephemeris (complete)", f"t_oe {k.ephemeris['toe']:.0f} s")
                for name, v in k.ephemeris.items():
                    row(z, name, value_text(v) if isinstance(v, (int, float, str)) else "–")
                z.setExpanded(True)
            for m in _l5_messages(k):
                fields = _l5_fields(m)
                z = row(None, f"{'Page' if _system(k) == 'e5a' else 'Word type' if _system(k) == 'e5b' else 'Message type'} "
                        f"{_l5_type(m)}", f"at {m.sample / self.fs:.2f} s")
                for name, v in fields.items():
                    if isinstance(v, (int, float, str)):
                        row(z, name, value_text(v))
            if not _l5_messages(k):
                row(None, k.note)
            return
        if _system(k) == "beidou":
            self._show_beidou(k, row, value_text)
            return
        if _system(k) in GLONASS:
            tm = k.time_mark()
            if tm:
                z = row(None, "Time mark", f"string start at sample {tm['sample']:.1f}")
                row(z, "GPS time", nav.gps_time_text(k.week, tm["tow_s"]))
                z.setExpanded(True)
            if k.ephemeris:
                z = row(None, "Ephemeris (strings 1–4, state vector PZ-90.02)",
                        f"slot {k.ephemeris['slot']}, tb {k.ephemeris['tb'] / 60:.0f} min")
                for name, v in k.ephemeris.items():
                    row(z, name, value_text(v) if v is not None else "–")
                z.setExpanded(True)
            for s in k.strings:
                z = row(None, f"String {s.m}", "Hamming ok" + (f", bit {s.corrected} corrected"
                                                              if s.corrected else ""))
                for name, v in s.fields.items():
                    row(z, name, value_text(v))
            if not k.strings:
                row(None, k.note)
            return

        tm = k.time_mark()
        if tm:
            z = row(None, "Time mark", f"bit {tm['bit']} at sample {tm['sample']:.1f}")
            row(z, "transmitted (second of week)", f"{tm['tow_s']:.0f}", "s")
            row(z, "GPS time", nav.gps_time_text(k.week, tm["tow_s"]))
            z.setExpanded(True)
        if k.ephemeris:
            e = k.ephemeris
            z = row(None, "Ephemeris (complete)", f"IODE {e['iode']}")
            for name, v in e.items():
                row(z, name, value_text(v) if v is not None else "–", units.get(name, ""))
            if tm:
                row(z, "clock correction Δt_SV at the time mark",
                    f"{nav.clock_correction(e, tm['tow_s']) * 1e6:+.3f}", "µs")
            z.setExpanded(True)
        for sf in k.subframes:
            par = "".join("✓" if x else "✗" for x in sf.parity)
            z = row(None, f"Subframe {sf.id}", f"TOW {sf.tow_s:.0f} s · parity {par}")
            row(z, "first bit", sf.bit)
            row(z, "polarity", "inverted" if sf.inverted else "normal")
            for name, v in sf.fields.items():
                row(z, name, value_text(v), units.get(name, ""))
        if not k.subframes:
            row(None, k.note)

    def save(self):
        if not self.channels:
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Save navigation data", str(self.main.suggest("nav.json")), "JSON (*.json)")
        if path:
            with open(path, "w", encoding="utf-8") as fh:
                data = nav.result_dict([k for k in self.channels if _system(k) == "gps"],
                                       self.source)
                for sys_ in ("galileo", "beidou", "glonass") + OWN_BANDS:
                    more = [k.as_dict() for k in self.channels if _system(k) == sys_]
                    if more:
                        data[sys_] = more
                json.dump(data, fh, indent=2, ensure_ascii=False, default=float)
            self.main.log(f"Saved: {path}")


# ---------------------------------------------------------------- tab: position

def _velocity_html(v) -> str:
    if not v:
        return ""
    d = v.get("doppler_drift_ppm")
    return (f"Velocity E/N/U {v['east']:+.2f}/{v['north']:+.2f}/{v['up']:+.2f} m/s · speed "
            f"<b>{v['speed_mean']:.2f} m/s</b> (max {v['speed_max']:.2f})"
            + (f"<br>Clock drift from Doppler {d:+.3f} ppm" if d is not None else ""))


class PosTab(QtWidgets.QWidget):
    def __init__(self, main):
        super().__init__()
        self.main = main
        self.solutions = []
        self.summ = None
        settings = main.settings
        lay = QtWidgets.QVBoxLayout(self)
        head = QtWidgets.QHBoxLayout()
        self.interval = _number_field(1.0, 0.1, 10, 1, 0.5, "s")
        self.mask = _number_field(5.0, 0, 40, 0, 5, "°")
        self.reference = QtWidgets.QLineEdit(str(settings.value("position/reference", "JO31jf")))
        self.reference.setMaximumWidth(90)
        self.exact = QtWidgets.QLineEdit(str(settings.value("position/exact", "")))
        self.exact.setPlaceholderText("lat, lon, height")
        self.exact.setMinimumWidth(170)
        self.exact.editingFinished.connect(self._exact_changed)
        self.exact_level = QtWidgets.QComboBox()
        self.exact_level.addItems(["above sea level", "above ellipsoid"])
        self.exact_level.setCurrentIndex(int(settings.value("position/exact_level", 0)))
        self.exact_level.currentIndexChanged.connect(self._exact_changed)
        self.iono = QtWidgets.QCheckBox("Ionosphere")
        self.iono.setChecked(True)
        self.tropo = QtWidgets.QCheckBox("Troposphere")
        self.tropo.setChecked(True)
        self.solver = QtWidgets.QComboBox()
        self.solver.addItems(["Kalman filter", "Per epoch"])
        self.solver.setCurrentIndex(int(settings.value("position/solver", 0)))
        self.smoothing = QtWidgets.QCheckBox("Carrier smoothing")
        self.smoothing.setChecked(settings.value("position/smoothing", "true") in ("true", True))
        self.smoothing.setToolTip("Hatch filter: smooth the noisy code pseudoranges with the "
                                  "precise carrier phase (window 100 s)")
        for name, w, tip in (("Epoch interval", self.interval, "one solution per interval"),
                             ("Solver", self.solver,
                              "Kalman filter: position, velocity and clock over all epochs "
                              "(stage 6C)\nPer epoch: every epoch solved on its own (stage 4)"),
                             ("Elevation mask", self.mask, "reject lower satellites"),
                             ("Reference locator", self.reference,
                              "known location for the plausibility check (empty = none)"),
                             ("Exact position", self.exact,
                              "exactly known antenna position: latitude, longitude [° decimal] "
                              "and height of the antenna (not of the ground) [m] – "
                              "enables the radar view of the deviation "
                              "(tabs 5 and live). Stored only on this computer."),
                             ("Its height is", self.exact_level,
                              "Maps and phones give the height above sea level, surveyed GNSS "
                              "points often the one above the ellipsoid (WGS 84). The program "
                              "converts with the worldwide geoid model EGM96.")):
            v = QtWidgets.QVBoxLayout()
            lbl = QtWidgets.QLabel(name)
            lbl.setToolTip(tip)
            w.setToolTip(tip)
            v.addWidget(lbl)
            v.addWidget(w)
            head.addLayout(v)
        v = QtWidgets.QVBoxLayout()
        v.addWidget(self.iono)
        v.addWidget(self.tropo)
        v.addWidget(self.smoothing)
        head.addLayout(v)
        head.addStretch(1)
        bt = QtWidgets.QVBoxLayout()
        self.button = QtWidgets.QPushButton("Determine position")
        self.button.clicked.connect(self.start)
        self.save_button = QtWidgets.QPushButton("Save result …")
        self.save_button.setEnabled(False)
        self.save_button.clicked.connect(self.save)
        bt.addWidget(self.button)
        bt.addWidget(self.save_button)
        head.addLayout(bt)
        lay.addLayout(head)
        note = _note(
            "Position from at least 4 satellites with a complete ephemeris; missing steps run "
            "automatically first. Pseudoranges from tracking (code periods) and navigation "
            "data (transmit time), "
            "corrections for satellite clock, Earth rotation, ionosphere and troposphere, "
            "least-squares solution or Kalman filter; velocity from the Doppler. Needs ≥ 4 "
            "satellites with a complete ephemeris; with GPS and Galileo the time offset between "
            "the systems is estimated as a fifth unknown (≥ 2 satellites of each system, ≥ 6 in "
            "all); BeiDou is moved to GPS time with the broadcast offset (BDT = GPS − 14 s − "
            "BGTO); missing steps run automatically first.")
        note.setSizePolicy(QtWidgets.QSizePolicy.Preferred, QtWidgets.QSizePolicy.Maximum)
        lay.addWidget(note)

        split = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
        self.text = QtWidgets.QLabel("–")
        self.text.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        self.text.setWordWrap(True)
        self.text.setAlignment(QtCore.Qt.AlignTop | QtCore.Qt.AlignLeft)
        scroll = QtWidgets.QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(self.text)
        split.addWidget(scroll)
        right = QtWidgets.QWidget()
        g = QtWidgets.QGridLayout(right)
        g.setContentsMargins(0, 0, 0, 0)
        self.p_sky = _plot("Sky view (centre = zenith, circles 30°/60°)")
        self.p_sky.setAspectLocked(True)
        self.p_sky.hideAxis("bottom")
        self.p_sky.hideAxis("left")
        self.p_sky.showGrid(False, False)
        self.p_cloud = _plot("Position per epoch relative to the mean", "east [m]", "north [m]")
        self.p_cloud.setAspectLocked(True)
        self.p_radar = _radar_plot("Deviation from the exact position (newest red, older fading)")
        self.views = QtWidgets.QTabWidget()
        self.views.addTab(self.p_cloud, "Cloud")
        self.views.addTab(self.p_radar, "Radar")
        self.views.setCurrentIndex(int(settings.value("position/view", 0)))
        self.views.currentChanged.connect(
            lambda i: self.main.settings.setValue("position/view", i))
        _radar(self.p_radar)
        self.p_res = _plot("Residuals (measured − computed)", "time [s]", "m")
        _legend(self.p_res)
        upper = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
        upper.addWidget(self.p_sky)
        upper.addWidget(self.views)
        rsplit = QtWidgets.QSplitter(QtCore.Qt.Vertical)
        rsplit.setChildrenCollapsible(False)
        rsplit.addWidget(upper)
        rsplit.addWidget(self.p_res)
        self.p_res.setMinimumHeight(120)
        rsplit.setSizes([380, 240])
        g.addWidget(rsplit, 0, 0)
        split.addWidget(right)
        split.setSizes([480, 900])
        lay.addWidget(split, 1)

    def start(self):
        tt, nt = self.main.track_tab, self.main.nav_tab
        if nt.channels and tt.tracks and nt.source == tt.source:
            self.compute()
        elif tt.tracks:
            nt.decode()
            self.compute()
        else:
            self.main.log("No tracking for this file yet – searching and tracking first …")
            tt.start(then=lambda: (nt.decode(), self.compute()))

    def compute(self):
        tt, nt = self.main.track_tab, self.main.nav_tab
        if not tt.tracks or not nt.channels:
            return
        chans, notes = po.channels_from(tt.tracks, nt.channels)
        iono = next((k.iono_utc for k in nt.channels if getattr(k, "iono_utc", None)), None)
        if self.iono.isChecked() and iono is None:
            notes.append("no ionosphere parameters received – Klobuchar with default values")
        for h in notes:
            self.main.log("  " + h)
        if len(chans) < 4:
            self.text.setText(f"<b>No position:</b> only {len(chans)} satellite(s) with time mark "
                              "and complete ephemeris, 4 are needed.<br>"
                              + "<br>".join(notes)
                              + "<br>Tip: use a recording of at least 40 s.")
            self.solutions, self.summ = [], None
            self.save_button.setEnabled(False)
            return
        bdgim = next((k.iono for k in nt.channels if _system(k) in ("beidou", "b2a", "b2b")
                      and k.iono), None)
        from . import nequick
        neq = next(({x: k.iono[x] for x in ("ai0", "ai1", "ai2")} for k in nt.channels
                    if _system(k) in ("galileo", "e5a", "e5b") and k.iono), None) \
            if nequick.available() else None
        corr = po.Corrections(ionosphere=self.iono.isChecked(),
                              troposphere=self.tropo.isChecked(), iono_params=iono, bdgim=bdgim,
                              nequick=neq,
                              b1i_iono=None if bdgim else
                              next((k.iono for k in nt.channels if _system(k) == "b3i"
                                    and k.iono), None))
        self.fs = tt.tracks[0].fs
        e = self.main.input(quiet=True)
        sys0 = _system(tt.tracks[0])
        est = es.Estimator(self.fs, self.estimator_params(_band_offset(sys0, e["fc"]) if e
                                                          else 0.0),
                           self.interval.value())
        self.solutions = po.positions(chans, self.fs, self.interval.value(), corr,
                                      self.mask.value(), estimator=est)
        ref = self.reference.text().strip() or None
        self.main.settings.setValue("position/reference", self.reference.text().strip())
        if ref:
            try:
                po.maidenhead_square(ref)
            except (ValueError, IndexError):
                self.main.log(f"reference locator '{ref}' invalid – no check")
                ref = None
        from .bcnav1 import BDT_WEEK_OFFSET
        from .inav import GST_WEEK_OFFSET
        offset = {"gps": 0, "galileo": GST_WEEK_OFFSET, "beidou": BDT_WEEK_OFFSET, "glonass": 0,
                  "l5": 0, "e5a": GST_WEEK_OFFSET, "b2a": BDT_WEEK_OFFSET,
                  "e5b": GST_WEEK_OFFSET, "b2b": BDT_WEEK_OFFSET, "l2c": 0,
                  "b3i": BDT_WEEK_OFFSET, "g2": 0}
        week = next((k.week + offset[_system(k)] for sys_ in ("gps", "galileo", "beidou",
                                                               "glonass") + OWN_BANDS
                     for k in nt.channels if _system(k) == sys_ and k.week is not None), None)
        leap, _src = po.leap_seconds_from(nt.channels)
        self.summ = po.summary(self.solutions, ref, week, leap, chans) if self.solutions else None
        if self.summ and e:
            store_drift(self.summ.get("clock_drift_ppm"), e["file"], self.summ)
        self.notes = notes
        self.source = tt.source
        self.show_result()

    def exact_position(self, quiet: bool = True):
        """The exact antenna position (lat, lon, h above the ellipsoid) or None."""
        from . import geoid, radar
        try:
            p = radar.parse_position(self.exact.text())
            if p is not None and self.exact_level.currentIndex() == 0:
                p = (p[0], p[1], geoid.above_ellipsoid(*p))
            return p
        except ValueError as e:
            if not quiet:
                self.main.log(f"exact position invalid: {e}")
            return None

    def _exact_changed(self, *_):
        self.main.settings.setValue("position/exact", self.exact.text().strip())
        self.main.settings.setValue("position/exact_level", self.exact_level.currentIndex())
        self.exact_position(quiet=False)
        if self.solutions:
            self._draw_radar()

    def _draw_radar(self) -> str:
        ref = self.exact_position()
        if ref is None or not self.solutions:
            _radar(self.p_radar, note="" if ref is None else "no solutions yet")
            return ""
        from . import radar
        enu = radar.deviations(np.array([l.ecef for l in self.solutions]), ref)
        t = np.array([l.sample / self.fs for l in self.solutions])
        span = max(t[-1] - t[0], 1.0)
        sig = [radar.horizontal_sigma(l) for l in self.solutions]
        tau = min(max(span / 8, 2.0), 10.0)             # the last fixes dominate
        return _radar_text(_radar(self.p_radar, enu, t[-1] - t, tau=tau, sigmas=sig))

    def estimator_params(self, offset_hz: float = 0.0) -> "es.EstimatorParams":
        self.main.settings.setValue("position/solver", self.solver.currentIndex())
        self.main.settings.setValue("position/smoothing", self.smoothing.isChecked())
        return es.EstimatorParams(solver="ekf" if self.solver.currentIndex() == 0 else "ls",
                                  smoothing=self.smoothing.isChecked(),
                                  carrier_offset_hz=offset_hz)

    def show_result(self):
        self.main.live_panels.show_recording(self)
        z = self.summ
        self.save_button.setEnabled(bool(z))
        for p in (self.p_sky, self.p_cloud, self.p_res):
            p.clear()
        _radar(self.p_radar)
        if not z:
            self.text.setText("<b>No solution found.</b>")
            return
        sp, d = z["spread_m"], z["dop"]
        lines = [
            f"<span style='font-size:15pt'><b>{z['lat']:.6f}° N &nbsp; {z['lon']:.6f}° E"
            f"</b></span>",
            f"<span style='font-size:13pt'>Locator <b>{z['locator']}</b> &nbsp; height "
            f"<b>{z['height_msl']:.0f} m</b> above sea level ({z['height']:.0f} m above "
            f"the ellipsoid)</span>",
            f"Mean over {z['epochs']} epochs, satellites "
            f"{', '.join(_sid_text(p) for p in z['satellites'])}",
            self._isb_text(),
            f"Spread: east {sp['east']:.1f} m · north {sp['north']:.1f} m · up {sp['up']:.1f} m",
            f"DOP: PDOP {d['pdop']:.1f} · HDOP {d['hdop']:.1f} · VDOP {d['vdop']:.1f} · "
            f"TDOP {d['tdop']:.1f}",
            f"Time: {z['gps_time']} = <b>{z['utc']}</b>",
            f"Receiver clock drift {z['clock_drift_ppm']:+.3f} ppm"
            if z.get("clock_drift_ppm") is not None else "",
            _velocity_html(z.get("velocity")),
            f"Solver: {'Kalman filter' if z.get('solver') == 'ekf' else 'per epoch'}"
            + (", carrier-smoothed" if z.get("smoothed") else ""),
        ]
        if z.get("checks"):
            lines.append("<br><b>Plausibility:</b>")
            for p in z["checks"]:
                color = _color("green") if p["ok"] else _color("red")
                lines.append(f"<span style='color:{color}'>{'✓' if p['ok'] else '✗'}</span> "
                             f"{p['text']}")
        lines.append(self._draw_radar())
        self.text.setText("<br>".join(x for x in lines if x))
        self.main.log(f"Position: {z['lat']:.6f}° {z['lon']:.6f}° {z['locator']}, "
                      f"height {z['height_msl']:.0f} m above sea level, PDOP {d['pdop']:.1f}")
        # sky view
        mid = self.solutions[len(self.solutions) // 2]
        _sky(self.p_sky, {_sid_text(p): (az, el, "#1f77b4" if p in mid.sats else "#d62728")
                          for p, (az, el) in mid.az_el.items()})
        # cloud
        mean = np.array(z["ecef"])
        r = po.enu_matrix(z["lat"], z["lon"])
        enu = np.array([r @ (l.ecef - mean) for l in self.solutions])
        t = np.array([l.sample / self.fs for l in self.solutions])
        brushes = [pg.intColor(int(255 * (x - t[0]) / max(t[-1] - t[0], 1e-9)), 300, maxValue=200)
                   for x in t]
        self.p_cloud.addItem(pg.ScatterPlotItem(enu[:, 0], enu[:, 1], size=7, brush=brushes,
                                                pen=None))
        self.p_cloud.plot([0], [0], pen=None, symbol="+", symbolSize=18, symbolBrush="r",
                          symbolPen=pg.mkPen("r", width=2))
        extent = max(30.0, 1.3 * float(np.abs(enu[:, :2]).max()))
        self.p_cloud.setRange(xRange=(-extent, extent), yRange=(-extent, extent))
        # residuals
        prns = sorted({p for l in self.solutions for p in l.residuals})
        for i, p in enumerate(prns):
            tt = [l.sample / self.fs for l in self.solutions if p in l.residuals]
            rr = [l.residuals[p] for l in self.solutions if p in l.residuals]
            self.p_res.plot(tt, rr, pen=pg.mkPen(COLORS[i % len(COLORS)], width=1.5),
                            name=f"PRN {p}" if po.system_of(p) == "gps" else _sid_text(p))

    def _isb_text(self) -> str:
        out = []
        for key, name, off in (("isb_m", "GPS–Galileo", "GGTO"), ("isb_bds_m", "GPS–BeiDou", "BGTO"),
                               ("isb_b2b_m", "E5b–B2b", "GGTO/BGTO"),
                               ("isb_e5b_m", "B2b–E5b", "GGTO/BGTO"),
                               ("isb_b3i_m", "GPS–B3I", "BGTO"),
                               ("isb_g2_m", "GPS–G2", "τGPS")):
            v = [getattr(l, key) for l in self.solutions if getattr(l, key, None) is not None]
            if v:
                out.append(f"{name} bias {np.mean(v):+.1f} m (estimated in {len(v)} of "
                           f"{len(self.solutions)} epochs; receiver delays and {off} residual)")
        return "<br>".join(out)

    def save(self):
        if not self.summ:
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Save position", str(self.main.suggest("position.json")), "JSON (*.json)")
        if path:
            with open(path, "w", encoding="utf-8") as fh:
                json.dump(po.result_dict(self.solutions, self.summ, self.source, self.notes),
                          fh, indent=2, ensure_ascii=False)
            self.main.log(f"Saved: {path}")


# ---------------------------------------------------------------- tab: live

def _live_text(z: dict) -> str:
    """Position, time, accuracy and corrections of a live state as HTML (tabs 5 and 6)."""
    # position
    s, zz = z["solution"], z["summary"]
    if s is None:
        lines = ["<span style='font-size:14pt'>No position yet</span>",
                 z["note"] or ""]
    else:
        d = s["dop"]
        stale = s["age_s"] > 5
        grey = _color("grey")
        head = (f"<span style='color:{_color('red')}'><b>Last position "
                f"{s['age_s']:.0f} s ago</b> – currently no solution: {z['note']}</span>"
                if stale else "")
        weak = po.weak_geometry(d)
        lines = [
            head,
            f"<span style='color:{_color('orange')}'><b>{weak[0].upper()}{weak[1:]}</b></span>"
            if weak else "",
            f"<span style='font-size:15pt{'; color:' + grey if stale else ''}'><b>"
            f"{s['lat']:.6f}° N &nbsp; {s['lon']:.6f}° E</b></span>",
            f"<span style='font-size:13pt'>Locator <b>{s['locator']}</b> &nbsp; height "
            f"<b>{s['height_msl']:.0f} m</b> above sea level ({s['height']:.0f} m above the "
            f"ellipsoid) &nbsp; <b>{s['time_utc']} UTC</b></span>",
            f"{len(s['satellites'])} satellites "
            f"({', '.join(s.get('names') or map(str, s['satellites']))}) · "
            f"PDOP {d['pdop']:.1f} · HDOP {d['hdop']:.1f} · residuals {s['rms']:.1f} m"
            + (f" · GPS–Galileo bias {s['isb_m']:+.1f} m" if s.get("isb_m") is not None
               else "")
            + (f" · GPS–BeiDou bias {s['isb_bds_m']:+.1f} m"
               if s.get("isb_bds_m") is not None else ""),
            f"Speed <b>{s['speed']:.1f} m/s</b> ({3.6 * s['speed']:.0f} km/h)"
            + (f" · clock drift {s['drift_ppm']:+.3f} ppm" if s.get("drift_ppm") is not None
               else "") if s.get("speed") is not None else "",
            f"First position after {z['first_fix_s']:.1f} s",
        ]
        if zz:
            sp = zz["spread_m"]
            lines.append(f"Mean of the last {zz['epochs']} solutions: {zz['lat']:.6f}° "
                         f"{zz['lon']:.6f}° {zz['locator']} · spread E/N/U "
                         f"{sp['east']:.1f}/{sp['north']:.1f}/{sp['up']:.1f} m")
            if zz.get("clock_drift_ppm") is not None:
                lines.append(f"Receiver clock drift {zz['clock_drift_ppm']:+.3f} ppm")
            for p in zz.get("checks", []):
                color = _color("green") if p["ok"] else _color("red")
                lines.append(f"<span style='color:{color}'>{'✓' if p['ok'] else '✗'}</span> "
                             f"{p['text']}")
    if s is not None and s.get("space_weather"):
        lines.append(f"Space weather: {s['space_weather']}")
    o = z.get("osnma")
    if o and o.get("transmitting"):
        lines.append(f"OSNMA: {o['summary']}")
    h = z.get("has")
    if h is not None:                          # stage 17: E6 on the second HackRF
        lines.append(f"HAS (E6): {h['messages']} messages, {h['clocks']} clocks, "
                     f"{h['orbits']} orbits"
                     + (f" · corrected: {', '.join(h['corrected'])}" if h["corrected"]
                        else " · not yet applied"))
    b = z.get("sbas")
    if b is not None:
        sats = ", ".join(f"S{c['prn']} {c['status']}"
                         + (f" ({c['cn0']:.0f} dB-Hz)" if c["cn0"] is not None else "")
                         for c in b["channels"]) or "searching …"
        lines.append(f"EGNOS: {sats}"
                     + (f" · corrected: {len(b['corrected'])} GPS satellites"
                        if b["corrected"] else ""))
        pl = (z.get("solution") or {}).get("integrity")
        if pl and pl.get("available"):
            lines.append(f"EGNOS protection levels: <b>HPL {pl['hpl']:.0f} m</b>, "
                         f"<b>VPL {pl['vpl']:.0f} m</b> ({len(pl['sats'])} GPS satellites"
                         + (f"; not covered: {', '.join(po.sat_label(p) for p in pl['left_out'])}"
                            if pl["left_out"] else "")
                         + (f"; {sbas.grid_note(pl)}" if sbas.grid_note(pl) else "") + ")")
        elif pl:
            lines.append(f"EGNOS protection levels: not available – {pl.get('reason', '')}")
    return "<br>".join(x for x in lines if x)


def _news(plot, content) -> bool:
    """Does the plot have to be drawn anew? Remembers what it shows."""
    if getattr(plot, "shown_content", _news) == content:
        return False
    plot.shown_content = content
    return True


def _draw_live(z: dict, exact, p_sky, p_cloud, p_radar, radar_label) -> None:
    """Sky view, cloud and radar of a live state (tabs 5 and 6)."""
    s, zz, chans = z["solution"], z["summary"], z["channels"]
    # sky view
    sats = {}
    for k in chans:
        if k["az"] is None:
            continue
        rejected = s is not None and k["prn"] in s["rejected"]
        color = "#d62728" if rejected else ("#1f77b4" if k["used"] else "#999999")
        sats[_sat_name(k)] = (k["az"], k["el"], color)
    if _news(p_sky, {n: (round(a), round(e), c) for n, (a, e, c) in sats.items()}):
        _sky(p_sky, sats)

    # A state comes twice per second, a position once: without a new one the plots stay.
    if not _news(p_cloud, (z["points"][-1][3] if zz and z["points"] else None, exact)):
        return
    # position cloud relative to the moving mean
    p_cloud.clear()
    if zz and z["points"]:
        pts = np.array(z["points"])
        r = po.enu_matrix(zz["lat"], zz["lon"])
        enu = (pts[:, :3] - np.array(zz["ecef"])) @ r.T
        t = pts[:, 3]
        brushes = [pg.intColor(int(255 * (x - t[0]) / max(t[-1] - t[0], 1e-9)), 300,
                               maxValue=200) for x in t]
        p_cloud.addItem(pg.ScatterPlotItem(enu[:, 0], enu[:, 1], size=6, brush=brushes,
                                                pen=None))
        p_cloud.plot([enu[-1, 0]], [enu[-1, 1]], pen=None, symbol="o", symbolSize=12,
                          symbolBrush=None, symbolPen=pg.mkPen("k", width=2))
        p_cloud.plot([0], [0], pen=None, symbol="+", symbolSize=18,
                          symbolPen=pg.mkPen("r", width=2))
        extent = max(30.0, 1.2 * float(np.abs(enu[-120:, :2]).max()))
        p_cloud.setRange(xRange=(-extent, extent), yRange=(-extent, extent))
    # radar view: deviation from the exact position, fading (τ = 4 s)
    ref = exact
    if ref is not None and zz and z["points"]:
        from . import radar
        pts = np.array(z["points"])
        enu_x = radar.deviations(pts[:, :3], ref)
        sig = pts[:, 4] if pts.shape[1] > 4 else None
        rz = _radar(p_radar, enu_x, pts[-1, 3] - pts[:, 3], tau=radar.TAU_LIVE,
                    sigmas=sig)
        radar_label.setText(_radar_text(rz))
    else:
        _radar(p_radar, note="" if ref is None else "waiting for the first position")
        radar_label.setText("")

class LiveWorker(QtCore.QThread):
    """Runs the live receiver in its own thread."""
    state = QtCore.Signal(object)

    def __init__(self, receiver, parent=None):
        super().__init__(parent)
        self.rx = receiver
        self.stop = threading.Event()

    def run(self):
        try:
            self.rx.run(self.stop, self.state.emit, interval=0.5)
        except Exception as e:                       # pragma: no cover - display
            self.state.emit({"finished": True, "error": f"{type(e).__name__}: {e}"})


class LiveTab(QtWidgets.QWidget):
    SOURCES = ("HackRF (live)", "Replay recording – real time",
               "Replay recording – as fast as possible")
    COLUMNS = ("Satellite", "State", "C/N0 [dB-Hz]", "Doppler [Hz]", "Lock",
               "Subframes/pages", "Ephemeris", "OSNMA/EGNOS", "Azimuth", "Elevation",
               "Residual [m]")
    SYSTEMS = STEP_SYSTEMS          # new entries only at the end (stored index)
    G_COLUMNS = ("Check", "Kind", "Now", "Highest", "Finding")
    OSNMA_TIPS = {
        "authenticated": ("green", "ephemeris and clock checked with an OSNMA tag"),
        "wrong tag": ("red", "an OSNMA tag does not match the navigation data"),
        "out of service": ("grey", "the satellite flags itself out of service and is not "
                                   "used; its OSNMA tags do not match its data (no finding)"),
        "alert": ("orange", "the Galileo operator sent the OSNMA alert message: "
                            "authentication must not be used"),
        "EGNOS": ("green", "EGNOS fast correction (and long-term correction if its IODE "
                           "matches) applied to this GPS satellite"),
        "HAS": ("green", "Galileo HAS (stage 17, received by the second HackRF on E6): orbit, "
                         "clock and code bias corrections applied to this satellite"),
        "D2 Δt": ("green", "BeiDou D2 (beta, checked with one real recording): the equivalent "
                           "clock correction Δt of the GEOs is applied to this B1I satellite"),
    }

    def __init__(self, main):
        super().__init__()
        self.main = main
        self.worker = None
        self._drift_origin = "live"
        settings = main.settings
        lay = QtWidgets.QVBoxLayout(self)
        head = QtWidgets.QHBoxLayout()
        self.source = QtWidgets.QComboBox()
        self.source.addItems(self.SOURCES)
        self.source.setCurrentIndex(int(settings.value("live/source", 0)))
        self.source.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.source.setMinimumContentsLength(26)
        self.capture = QtWidgets.QCheckBox("Capture raw data")
        self.capture.setToolTip("also writes the IQ data to a file "
                                "(8 MB/s at 4 MS/s), same folder as the chosen recording")
        self.cache = QtWidgets.QCheckBox("Ephemeris cache")
        self.cache.setChecked(settings.value("live/cache", "true") in ("true", True))
        self.cache.setToolTip("save orbit data and use it at the next start "
                              "(valid 2 h) – first position after a few seconds.\n"
                              "Not used when replaying recordings.\n"
                              + live.default_cache_path())
        self.button = QtWidgets.QPushButton("Start")
        self.button.setMinimumWidth(110)
        self.button.clicked.connect(self.button_pressed)
        head.addWidget(QtWidgets.QLabel("Source"))
        head.addWidget(self.source)
        self.systems = QtWidgets.QComboBox()
        self.systems.addItems([n for n, _ in self.SYSTEMS])
        self.systems.setCurrentIndex(int(settings.value("live/systems", 0)))
        self.systems.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.systems.setMinimumContentsLength(30)
        self.systems.setToolTip("satellite systems: GPS L1 C/A, Galileo E1 (stage 6B), "
                                "BeiDou B1C (stage 7) or several – more satellites give a "
                                "better geometry; the receiver's GPS–Galileo bias is "
                                "estimated, BeiDou is moved to GPS time with the broadcast "
                                "offset")
        head.addWidget(self.systems)
        self.guard_on = QtWidgets.QCheckBox("Guard")
        self.guard_on.setChecked(settings.value("live/guard", "true") in ("true", True))
        self.guard_on.setToolTip("jamming and spoofing guard: level, spectrum, C/N0, "
                                 "double correlation peaks, position, time, ephemerides")
        self.sbas_on = QtWidgets.QCheckBox("EGNOS")
        self.sbas_on.setChecked(settings.value("live/sbas", "false") in ("true", True))
        self.sbas_on.setToolTip("stage 6D: receive the EGNOS/SBAS satellites (geostationary, "
                                "low in the south) and apply their corrections to the GPS "
                                "satellites. Satellites in test mode (type 0) are not used.")
        # second row: the options; the first holds source, systems and Start
        opts = QtWidgets.QHBoxLayout()
        opts.addWidget(self.capture)
        opts.addWidget(self.cache)
        opts.addWidget(self.guard_on)
        opts.addWidget(self.sbas_on)
        self.wide_on = QtWidgets.QCheckBox("B1I (wideband)")
        self.wide_on.setChecked(settings.value("live/wide", "false") in ("true", True))
        self.wide_on.setToolTip("adds BeiDou B1I (1561.098 MHz): the HackRF runs at 20 MS/s "
                                "between L1 and B1I, the signal is split live into both bands. "
                                "Replay: a wideband recording (20 MS/s, 'gnsslab record "
                                "--wide'). Needs more computing time. GEO satellites (C01–C05, "
                                "C59–C63, D2 message with corrections and ionosphere grid over China): "
                                "beta, checked with one real recording (Shanghai, 2017).")
        opts.addWidget(self.wide_on)
        self.adsb_on = QtWidgets.QCheckBox("Aircraft (online)")
        self.adsb_on.setChecked(settings.value("live/adsb", "false") in ("true", True))
        self.adsb_on.setToolTip(
            "stage 11: the aircraft in the region as GNSS observers – their ADS-B quality "
            "values (NIC/NACp) from the online network adsb.lol, every 5 minutes, as a "
            "regional jamming and spoofing indicator in the guard. Live with the HackRF only. "
            "Needs internet; the query sends a point rounded to 0.5° (about 55 km) around the "
            "first position fix, nothing else. Aircraft data © adsb.lol contributors, ODbL.")
        opts.addWidget(self.adsb_on)
        self.status_on = QtWidgets.QCheckBox("Operator status (online)")
        self.status_on.setChecked(settings.value("live/satstatus", "false") in ("true", True))
        self.status_on.setToolTip(
            "stage 12: compare the satellite status in the signal with the status pages of "
            "the operators – NAVCEN (US Coast Guard) for GPS and GSC for Galileo – at most "
            "once an hour. A satellite healthy in its own message but not usable for its "
            "operator is a spoofing hint. Live with the HackRF only; needs internet, nothing "
            "about the receiver is sent. The status from the signal is written to "
            "satstatus.json/.txt in the data folder in any case.")
        opts.addWidget(self.status_on)
        self.fixed_on = QtWidgets.QCheckBox("Fixed antenna")
        self.fixed_on.setChecked(settings.value("live/stationary", "false") in ("true", True))
        self.fixed_on.setToolTip(
            "stage 13: the antenna stands still. Once the position has been steady for a "
            "minute the guard takes it as anchor and reports when the position moves away from it "
            "(30 m suspicious, 60 m alarm, more with weak geometry) or drifts at walking "
            "speed (0.5 / 1.5 m/s). A real spoofing attack moved a fixed antenna by 70 m at "
            "3 m/s without any other position finding. Leave it off in a car or when walking.")
        opts.addWidget(self.fixed_on)
        opts.addStretch(1)
        # stage 16: a second HackRF on another band, one position from both
        two = QtWidgets.QHBoxLayout()
        self.second_on = QtWidgets.QCheckBox("Second HackRF")
        self.second_on.setChecked(settings.value("live/second", "false") in ("true", True))
        self.second_on.setToolTip(
            "stage 16: a second HackRF receives another band at the same time (e.g. L2C on "
            "the multi-band antenna and L1/E1 on another one); one position from both. "
            "Each HackRF keeps its own clock: the second stream is tied to the first by the "
            "signals (start offset and crystal difference), no cable needed. The guard "
            "compares a GPS satellite received on both bands.")
        self.second_systems = QtWidgets.QComboBox()
        self.second_systems.addItems([n for n, _ in SECOND_SYSTEMS])
        self.second_systems.setCurrentIndex(int(settings.value("live/second_systems", 2)))
        self.second_systems.setSizeAdjustPolicy(
            QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.second_systems.setMinimumContentsLength(22)
        self.second_systems.setToolTip("band and systems of the second HackRF")
        self.second_serial = QtWidgets.QLineEdit(settings.value("live/second_serial", ""))
        self.second_serial.setPlaceholderText("serial (last digits)")
        self.second_serial.setMinimumWidth(150)
        self.second_serial.setMaximumWidth(190)
        self.second_serial.setToolTip("which HackRF is the second one: its serial number or "
                                      "its last digits (hackrf_info); the first one is the "
                                      "other connected HackRF. Live only.")
        self.second_file = QtWidgets.QLineEdit(settings.value("live/second_file", ""))
        self.second_file.setPlaceholderText("2nd recording (replay)")
        self.second_file.setMinimumWidth(190)
        self.second_file.setToolTip("replay: the recording of the second HackRF, made at the "
                                    "same time as the chosen one (sample rate from its "
                                    ".rec.json, else the band's default)")
        self.second_browse = QtWidgets.QPushButton("…")
        self.second_browse.setMaximumWidth(32)
        self.second_browse.clicked.connect(self._choose_second)
        self.sync_on = QtWidgets.QCheckBox("Common clock (sync)")
        self.sync_on.setChecked(settings.value("live/sync", "false") in ("true", True))
        self.sync_on.setToolTip(
            "both HackRFs run on one clock (CLKOUT of one on CLKIN of the other): only the "
            "start offset is estimated; if the clocks still drift apart the tie says so and "
            "is not used. A PortaPack with TCXO may already use CLKIN – check before "
            "connecting a cable. Without it the crystal difference is estimated.")
        self.ionofree_on = QtWidgets.QCheckBox("Ionosphere-free")
        self.ionofree_on.setChecked(settings.value("live/ionofree", "false") in ("true", True))
        self.ionofree_on.setToolTip(
            "a GPS satellite received on L1 and on L2C or L5 becomes one ionosphere-free "
            "measurement – no model needed, but about 3× the noise. At a window site it "
            "made the position worse (30 m instead of 7 m); try it with a clear sky.")
        for w in (self.second_on, self.second_systems, self.second_serial, self.second_file,
                  self.second_browse, self.sync_on, self.ionofree_on):
            two.addWidget(w)
        two.addStretch(1)
        self.second_on.toggled.connect(self._second_toggled)
        self._second_toggled(self.second_on.isChecked())
        self._narrow = None                    # sample rate and centre before the checkbox
        self.wide_on.toggled.connect(self._wide_toggled)
        head.addStretch(1)
        head.addWidget(self.button)
        lay.addLayout(head)
        lay.addLayout(opts)
        lay.addLayout(two)
        note = _note("Live operation: search, tracking, navigation data and position run "
                     "continuously. HackRF gain as in the tab “1 · Recording”; receive only. "
                     "Without cached ephemerides the first position takes 30–40 s.")
        note.setSizePolicy(QtWidgets.QSizePolicy.Preferred, QtWidgets.QSizePolicy.Maximum)
        lay.addWidget(note)
        self.status = QtWidgets.QLabel("")
        row = QtWidgets.QHBoxLayout()
        row.addWidget(self.status, 1)
        self.light = QtWidgets.QLabel("")
        self.light.setToolTip("overall picture of the guard – details in the table "
                              "“Guard” at the bottom left")
        row.addWidget(self.light)
        lay.addLayout(row)

        split = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
        # left column: result text, satellite table and guard table, each resizable
        left = QtWidgets.QSplitter(QtCore.Qt.Vertical)
        left.setChildrenCollapsible(False)
        self.text = QtWidgets.QLabel("Ready.")
        self.text.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        self.text.setWordWrap(True)
        self.text.setAlignment(QtCore.Qt.AlignTop | QtCore.Qt.AlignLeft)
        scroll = QtWidgets.QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QtWidgets.QFrame.NoFrame)
        scroll.setWidget(self.text)
        scroll.setMinimumHeight(60)
        left.addWidget(scroll)
        self.table = QtWidgets.QTableWidget(0, len(self.COLUMNS))
        self.table.setHorizontalHeaderLabels(self.COLUMNS)
        self.table.verticalHeader().hide()
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
        self.table.setMinimumHeight(90)
        self.table.verticalHeader().setDefaultSectionSize(self.table.fontMetrics().height() + 8)
        left.addWidget(self.table)
        gw = QtWidgets.QWidget()
        ll = QtWidgets.QVBoxLayout(gw)
        ll.setContentsMargins(0, 4, 0, 0)
        ll.addWidget(QtWidgets.QLabel("<b>Guard</b> – jamming and spoofing"))
        self.g_table = QtWidgets.QTableWidget(0, len(self.G_COLUMNS))
        self.g_table.setHorizontalHeaderLabels(self.G_COLUMNS)
        self.g_table.verticalHeader().hide()
        self.g_table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        head_g = self.g_table.horizontalHeader()
        head_g.setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
        head_g.setStretchLastSection(True)
        self.g_table.setMinimumHeight(60)
        self.g_table.verticalHeader().setDefaultSectionSize(self.g_table.fontMetrics().height() + 8)
        ll.addWidget(self.g_table, 1)
        left.addWidget(gw)
        left.setStretchFactor(0, 2)
        left.setStretchFactor(1, 3)
        left.setStretchFactor(2, 1)
        left.setSizes([220, 300, 130])
        split.addWidget(left)
        right = QtWidgets.QWidget()
        g = QtWidgets.QVBoxLayout(right)
        g.setContentsMargins(0, 0, 0, 0)
        self.p_sky = _plot("Sky view (blue used, grey without ephemeris, red rejected)")
        self.p_sky.setAspectLocked(True)
        self.p_sky.hideAxis("bottom")
        self.p_sky.hideAxis("left")
        self.p_sky.showGrid(False, False)
        self.p_cloud = _plot("Positions relative to the moving mean", "east [m]", "north [m]")
        self.p_cloud.setAspectLocked(True)
        self.p_cloud.setRange(xRange=(-5, 5), yRange=(-5, 5), padding=0)    # before the first fix
        self.p_radar = _radar_plot("Deviation from the exact position (newest red, "
                                   "older fading within about 15 s)")
        self.views = QtWidgets.QTabWidget()
        self.views.addTab(self.p_cloud, "Cloud")
        self.views.addTab(self.p_radar, "Radar")
        # BeiDou D2 of the GEOs (beta): corrections per satellite and the ionosphere grid
        d2w = QtWidgets.QWidget()
        d2l = QtWidgets.QVBoxLayout(d2w)
        d2l.setContentsMargins(0, 0, 0, 0)
        self.d2_label = QtWidgets.QLabel("No D2 data – BeiDou GEOs (C01–C05, C59–C63) are "
                                         "received in East Asia and the Pacific; needs the "
                                         "wideband mode (B1I).")
        self.d2_label.setWordWrap(True)
        self.d2_label.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        d2l.addWidget(self.d2_label)
        self.p_d2 = _plot("D2 ionosphere grid: vertical delay on B1I [m]",
                          "longitude [°E]", "latitude [°N]")
        self.p_d2.setXRange(68, 147, padding=0)
        self.p_d2.setYRange(5, 57, padding=0)
        d2l.addWidget(self.p_d2, 1)
        self.views.addTab(d2w, "BeiDou D2 (beta)")
        # stage 11: aircraft in the region (online ADS-B) – positions relative to the
        # rounded centre of the query, coloured by the quality of their GNSS
        acw = QtWidgets.QWidget()
        acl = QtWidgets.QVBoxLayout(acw)
        acl.setContentsMargins(0, 0, 0, 0)
        self.ac_label = QtWidgets.QLabel("No aircraft data – switch on “Aircraft (online)” "
                                         "(live with the HackRF, needs internet).")
        self.ac_label.setWordWrap(True)
        self.ac_label.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        acl.addWidget(self.ac_label)
        self.p_ac = _plot("Aircraft GNSS: green good, orange degraded, red lost, "
                          "purple implausible position", "east [km]", "north [km]")
        self.p_ac.setAspectLocked(True)
        acl.addWidget(self.p_ac, 1)
        self.views.addTab(acw, "Aircraft")
        # stage 12: satellite status – signal and operators
        ssw = QtWidgets.QWidget()
        ssl = QtWidgets.QVBoxLayout(ssw)
        ssl.setContentsMargins(0, 0, 0, 0)
        self.ss_label = QtWidgets.QLabel("No satellite status yet – it is collected from "
                                         "the navigation messages during reception.")
        self.ss_label.setWordWrap(True)
        self.ss_label.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        ssl.addWidget(self.ss_label)
        self.ss_table = QtWidgets.QTableWidget(0, 4)
        self.ss_table.setHorizontalHeaderLabels(["Satellite", "Signal", "Operator", "Reason"])
        self.ss_table.horizontalHeader().setStretchLastSection(True)
        self.ss_table.verticalHeader().setVisible(False)
        self.ss_table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        ssl.addWidget(self.ss_table, 1)
        self.views.addTab(ssw, "Satellite status")
        self.views.setCurrentIndex(int(settings.value("live/view", 0)))
        self.views.currentChanged.connect(lambda i: self.main.settings.setValue("live/view", i))
        _radar(self.p_radar)
        rs = QtWidgets.QSplitter(QtCore.Qt.Vertical)
        rs.setChildrenCollapsible(False)
        self.p_sky.setMinimumHeight(150)
        self.views.setMinimumHeight(150)
        rs.addWidget(self.p_sky)
        rs.addWidget(self.views)
        rs.setSizes([320, 320])
        g.addWidget(rs, 1)
        self.radar_label = QtWidgets.QLabel("")
        self.radar_label.setWordWrap(True)
        g.addWidget(self.radar_label)
        split.addWidget(right)
        split.setSizes([800, 500])
        lay.addWidget(split, 1)
        _sky(self.p_sky, {})

    def _second_toggled(self, on: bool) -> None:
        for w in (self.second_systems, self.second_serial, self.second_file,
                  self.second_browse, self.sync_on, self.ionofree_on):
            w.setEnabled(on)

    def _choose_second(self) -> None:
        start = self.second_file.text().strip() or self.main.file.text().strip()
        path, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "Recording of the second HackRF", os.path.dirname(os.path.expanduser(start))
            if start else str(Path.home()))
        if path:
            self.second_file.setText(path)

    def _second_receiver(self, kind: int, lp, speed: float, fmt: str, par=None):
        """Stage 16: the receiver of the second HackRF (it tracks and decodes; the first
        one computes the joint position). Returns (receiver, serial of the first HackRF
        or None)."""
        import dataclasses
        from . import drift
        chosen = tuple(SECOND_SYSTEMS[self.second_systems.currentIndex()][1])
        fs, fc, bw = _band_setup(chosen)
        first = None
        serial = None
        if kind == 0:
            found = hackrf.serials()
            serial = hackrf.resolve_serial(self.second_serial.text().strip(), found)
            aircraft = self.main.aircraft_tab.busy_serial()
            if serial == aircraft:
                raise ValueError(f"HackRF …{serial[-8:]} receives aircraft in tab 7")
            rest = [x for x in found if x not in (serial, aircraft)]
            if len(rest) != 1:
                raise ValueError("the second HackRF is …" + serial[-8:] + "; the first one "
                                 "must be the only other connected HackRF (found: "
                                 + ", ".join("…" + x[-8:] for x in found) + ")")
            first = rest[0]
            pb = hackrf.RecordParams(**{**par.__dict__, "fs": fs, "fc": fc, "bandwidth": bw,
                                        "serial": serial})
            src = live.HackRFSource(pb)
            self.main.log("Second HackRF (receive only): " + " ".join(src.command))
        else:
            path = os.path.expanduser(self.second_file.text().strip())
            if not path or not os.path.isfile(path):
                raise ValueError("choose the recording of the second HackRF (made at the same "
                                 "time as the first one)")
            fs = self.main.file_fs(path) or fs
            src = live.FileSource(path, fs, fmt, speed=speed)
            self.main.log(f"Second recording: {path} ({fs / 1e6:g} MS/s, {fc / 1e6:.3f} MHz)")
        prior = drift.start_offset(serial=serial) if serial else None
        lpb = dataclasses.replace(
            lp, fs=fs, systems=chosen, guard=False, spaceweather=False, label="B",
            positioning=False, offset_prior=prior or None, osnma=False, sbas=False,
            adsb=False, satstatus_file=None, satstatus_online=False, cache=lp.cache,
            guard_params=dataclasses.replace(lp.guard_params),
            estimator=dataclasses.replace(lp.estimator),
            track=dataclasses.replace(lp.track))
        return live.second_receiver(src, lpb), first

    def _wide_toggled(self, on: bool) -> None:
        """Wideband mode: show the real sample rate and centre (20 MS/s between L1
        and B1I) in the common fields; unchecking restores the previous values."""
        from . import wideband
        m = self.main
        if on:
            if abs(m.fc.value() - wideband.WIDE_FC / 1e6) > 1e-6:
                self._narrow = (m.fs.value(), m.fc.value())
            m.fs.setValue(wideband.WIDE_FS / 1e6)
            m.fc.setValue(wideband.WIDE_FC / 1e6)
        elif self._narrow is not None:
            m.fs.setValue(self._narrow[0])
            m.fc.setValue(self._narrow[1])
            self._narrow = None
        elif abs(m.fc.value() - wideband.WIDE_FC / 1e6) < 1e-6:
            m.fs.setValue(4.0)
            m.fc.setValue(1575.42)

    # ---- start/stop
    def _show_aircraft(self, z: Optional[dict]) -> None:
        """Tab 'Aircraft': summary and map of the aircraft (stage 11)."""
        if not z:
            return
        from .guard import LEVELS
        grey = _color("grey")
        share = "–" if z["share"] is None else f"{100 * z['share']:.0f} %"
        self.ac_label.setText(
            f"<b>{z['summary']}</b><br>jamming indicator {LEVELS[z['jam_level']]}: "
            f"{z['jam_text']}<br>spoofing indicator {LEVELS[z['spoof_level']]}: "
            f"{z['spoof_text']}<br><span style='color:{grey}'>degraded share {share}; "
            f"updated {time.strftime('%H:%M', time.localtime(z['t']))}; "
            f"{z['credit']}</span>")
        self.p_ac.clear()
        r = z["radius_nm"] * 1.852
        w = np.linspace(0, 2 * np.pi, 181)
        self.p_ac.plot(r * np.sin(w), r * np.cos(w), pen=pg.mkPen(grey))
        colours = {"good": "#2a9d3a", "degraded": "#e08a00", "lost": "#d62020",
                   "spoofed": "#8a2be2"}
        for q, c in colours.items():
            pts = [p for p in z["points"] if p["q"] == q]
            if pts:
                self.p_ac.plot([p["e"] for p in pts], [p["n"] for p in pts], pen=None,
                               symbol="t" if q != "good" else "o",
                               symbolSize=11 if q != "good" else 7,
                               symbolBrush=c, symbolPen=None)
        self.p_ac.plot([0], [0], pen=None, symbol="+", symbolSize=14,
                       symbolPen=pg.mkPen(grey, width=2))
        self.p_ac.setRange(xRange=(-1.05 * r, 1.05 * r), yRange=(-1.05 * r, 1.05 * r),
                           padding=0)

    def _show_satstatus(self, d: Optional[dict]) -> None:
        """Tab 'Satellite status': per satellite the status in its signal and at
        its operator; disagreements in red (stage 12)."""
        if not d:
            return
        grey = _color("grey")
        bad = set(x.split(":")[0] for x in d["disagreements"])
        rows = [(n, r) for n, r in d["satellites"].items()
                if r["signal"] is not None or (r["operator"] or {}).get("status") != "usable"]
        self.ss_table.setRowCount(len(rows))
        for i, (name, r) in enumerate(rows):
            s, o = r["signal"], r["operator"] or {}
            sig = "–" if s is None else f"{s['text']} ({s['source']})"
            why = o.get("subject") or ""
            if o.get("outage"):
                why = f"{why} [{o['outage'][0]} – {o['outage'][1]}]".strip()
            for j, w in enumerate((name, sig, o.get("status", "–"), why)):
                it = QtWidgets.QTableWidgetItem(w)
                if name in bad:
                    it.setForeground(QtGui.QColor(_color("red")))
                elif j == 1 and s is not None and not s["healthy"] or \
                        j == 2 and o.get("status") not in (None, "usable"):
                    it.setForeground(QtGui.QColor(_color("grey")))
                self.ss_table.setItem(i, j, it)
        self.ss_table.resizeColumnsToContents()
        parts = [f"<b>{len(d['disagreements'])} disagreement(s)</b>: "
                 + "; ".join(d["disagreements"])] if d["disagreements"] else []
        parts += [f"<span style='color:{grey}'>{n}</span>" for n in d["notes"]]
        parts.append(f"<span style='color:{grey}'>{d['time']}; "
                     f"{'; '.join(d['credits'])}</span>")
        self.ss_label.setText("<br>".join(parts))

    def _show_d2(self, d2: Optional[dict]) -> None:
        """Tab 'BeiDou D2 (beta)': Δt/UDRE/RURA per satellite and the grid map."""
        if not d2:
            return
        grey = _color("grey")
        rows = []
        for s in d2["sats"]:
            dt = "–" if s["dt_m"] is None else f"{s['dt_m']:+.1f} m"
            udre = "–" if s["udre_m"] is None or s["udre_m"] == float("inf") \
                else f"{s['udre_m']:g} m"
            rura = "∞" if s["rura_m"] == float("inf") else f"{s['rura_m']:g} m"
            style = "" if s["usable"] else f" style='color:{grey}'"
            rows.append(f"<tr{style}><td>C{s['prn']:02d}i</td><td align=right>{dt}</td>"
                        f"<td align=right>{udre}</td><td align=right>{rura}</td>"
                        f"<td align=right>{s['age_s']:.0f} s</td></tr>")
        head = (f"<b>{d2['summary']}</b> – "
                + ("applied" if d2.get("applied") else "<i>not applied (switched off)</i>")
                + f"<br><span style='color:{grey}'>Beta, checked with one real recording (Shanghai, 2017). "
                  "Δt is added to the B1I pseudorange; grey = not usable "
                  "(too old, UDRE/RURA not available).</span>")
        table = ("<table cellspacing=6><tr><th>Satellite</th><th>Δt</th><th>UDRE</th>"
                 "<th>RURA</th><th>age</th></tr>" + "".join(rows) + "</table>") if rows else ""
        self.d2_label.setText(head + table)
        p = self.p_d2
        p.clear()
        if d2["grid"]:
            lat, lon, d, _ = (np.array(v, dtype=float) for v in zip(*d2["grid"]))
            top = max(float(d.max()), 1.0)
            cmap = pg.colormap.get("viridis")
            brushes = [pg.mkBrush(*[int(255 * c) for c in cmap.map(v / top, mode="float")[:3]],
                                  220) for v in d]
            p.addItem(pg.ScatterPlotItem(lon, lat, size=11, brush=brushes, pen=None,
                                         symbol="s"))
            p.setTitle(f"D2 ionosphere grid: vertical delay on B1I, 0 … {top:.1f} m "
                       f"({len(d)} valid points)", size="10pt")

    def button_pressed(self):
        if self.worker is not None:
            self.stop()
        else:
            self.start()

    def start(self, program=None):
        m = self.main
        kind = self.source.currentIndex()
        m.settings.setValue("live/source", kind)
        m.settings.setValue("live/cache", self.cache.isChecked())
        m.settings.setValue("live/guard", self.guard_on.isChecked())
        m.settings.setValue("live/sbas", self.sbas_on.isChecked())
        m.settings.setValue("live/adsb", self.adsb_on.isChecked())
        m.settings.setValue("live/satstatus", self.status_on.isChecked())
        m.settings.setValue("live/stationary", self.fixed_on.isChecked())
        m.settings.setValue("live/systems", self.systems.currentIndex())
        second = self.second_on.isChecked()
        m.settings.setValue("live/second", second)
        m.settings.setValue("live/second_systems", self.second_systems.currentIndex())
        m.settings.setValue("live/second_serial", self.second_serial.text().strip())
        m.settings.setValue("live/second_file", self.second_file.text().strip())
        m.settings.setValue("live/sync", self.sync_on.isChecked())
        m.settings.setValue("live/ionofree", self.ionofree_on.isChecked())
        wide = self.wide_on.isChecked()
        if second and wide:
            QtWidgets.QMessageBox.warning(self, "GNSS-Lab", "Second HackRF: switch off "
                                          "wideband (B1I) – the split runs with one HackRF only.")
            return
        if second and tuple(SECOND_SYSTEMS[self.second_systems.currentIndex()][1]) == \
                tuple(self.SYSTEMS[self.systems.currentIndex()][1]):
            QtWidgets.QMessageBox.warning(self, "GNSS-Lab", "Second HackRF: choose another "
                                          "band or other systems than for the first one.")
            return
        m.settings.setValue("live/wide", wide)
        glonass = self.SYSTEMS[self.systems.currentIndex()][1] == ("glonass",)
        chosen = self.SYSTEMS[self.systems.currentIndex()][1]
        e5b_ = chosen[0] in E5B_BAND
        l2_ = chosen[0] in L2_BAND
        l5band = chosen[0] in OWN_BANDS              # L5, E5b or L2 band
        if glonass and (wide or self.sbas_on.isChecked()):
            QtWidgets.QMessageBox.warning(self, "GNSS-Lab", "GLONASS runs alone on its own band "
                                          "(10 MS/s at 1601.71875 MHz): switch off wideband "
                                          "and EGNOS.")
            return
        if l5band and (wide or self.sbas_on.isChecked()):
            QtWidgets.QMessageBox.warning(self, "GNSS-Lab", ("The E5b band (Galileo E5b, "
                                          "BeiDou B2b) has its own recording (10 MS/s at "
                                          "1207.14 MHz)" if e5b_ else
                                          "GPS L2C has its own recording (4 MS/s at "
                                          "1227.60 MHz)" if l2_ else
                                          "BeiDou B3I has its own recording (10 MS/s at "
                                          "1268.52 MHz)" if chosen[0] in B3_BAND else
                                          "GLONASS G2 has its own recording (10 MS/s at "
                                          "1245.78125 MHz)" if chosen[0] in G2_BAND else
                                          "The L5 band (GPS L5, Galileo E5a, "
                                          "BeiDou B2a) has its own recording (10 MS/s at "
                                          "1176.45 MHz)") + ": switch off wideband and EGNOS.")
            return
        cache = live.default_cache_path() if self.cache.isChecked() else None
        e = None
        try:
            if kind == 0:
                par = m.record_tab.record_params()
                if wide:
                    from . import wideband
                    par = hackrf.RecordParams(**{**par.__dict__, "fs": wideband.WIDE_FS,
                                                 "fc": wideband.WIDE_FC,
                                                 "bandwidth": wideband.WIDE_BW})
                if glonass:
                    from . import glonass as glo
                    par = hackrf.RecordParams(**{**par.__dict__, "fs": glo.FS_BAND,
                                                 "fc": glo.F_CENTER,
                                                 "bandwidth": glo.FILTER_HZ})
                if l5band:
                    par = hackrf.RecordParams(**{**par.__dict__, "fs": 4e6 if l2_ else live.L5_LIVE_FS,
                                                 "fc": live.CARRIER[chosen[0]],
                                                 "bandwidth": None if l2_ else
                                                 _live_g2_filter() if chosen[0] in G2_BAND else
                                                 live.L5_LIVE_FILTER})
                cap = None
                if self.capture.isChecked():
                    cap = str(m.suggest(time.strftime("gps_live_%Y%m%d_%H%M%S.bin")))
                source = live.HackRFSource(par, capture=cap, program=program)
                m.log("Live with HackRF (receive only): " + " ".join(source.command))
                if cap:
                    m.log(f"  capture: {cap}")
            else:
                e = m.input()
                if e is None:
                    return
                fs_file = m.file_fs(e["file"])
                if wide and fs_file is None:
                    fs_file = e["fs"]
                if wide and abs(fs_file - 20e6) > 1:
                    raise ValueError("B1I (wideband) needs a wideband recording at 20 MS/s "
                                     f"– the chosen one has {fs_file / 1e6:g} MS/s")
                if wide or ((glonass or l5band) and fs_file):
                    e = dict(e, fs=fs_file)
                source = live.FileSource(e["file"], e["fs"], e["format"],
                                         speed=1.0 if kind == 1 else 0.0)
                cache = None
                m.log(f"Live replay: {e['file']}")
        except (FileNotFoundError, ValueError) as ex:
            QtWidgets.QMessageBox.warning(self, "GNSS-Lab", str(ex))
            return
        systems = tuple(self.SYSTEMS[self.systems.currentIndex()][1])
        if wide:
            source = live.WideSource(source)
            systems += ("b1i",)
            m.log("  wideband: split live into L1 and B1I")
        lp = live.LiveParams(fs=source.fs, cache=cache,
                             reference=m.pos_tab.reference.text().strip() or None,
                             mask_deg=m.pos_tab.mask.value(),
                             ionosphere=m.pos_tab.iono.isChecked(),
                             troposphere=m.pos_tab.tropo.isChecked(),
                             wait_for_search=kind == 2,
                             guard=self.guard_on.isChecked(),
                             sbas=self.sbas_on.isChecked(),
                             adsb=self.adsb_on.isChecked(),
                             satstatus_online=self.status_on.isChecked(),
                             systems=systems,
                             offset_prior=(stored_offset() if kind == 0 else
                                           stored_offset(e["file"], e["format"])) or None,
                             estimator=m.pos_tab.estimator_params(
                                 _band_offset(chosen[0] if glonass or l5band
                                              else "gps", e["fc"])
                                 if kind and e and not wide else 0.0))
        lp.guard_params.stationary = self.fixed_on.isChecked()
        lp.estimator.ionofree = second and self.ionofree_on.isChecked()
        self._drift_origin = "live" if kind == 0 else e["file"]
        rx_b = None
        if second:
            try:
                rx_b, first = self._second_receiver(
                    kind, lp, 1.0 if kind == 1 else 0.0, e["format"] if e else "cs8",
                    par if kind == 0 else None)
                if first is not None:            # the first HackRF: the other device
                    # (nothing started yet: hackrf_transfer only runs from start())
                    par = hackrf.RecordParams(**{**par.__dict__, "serial": first})
                    source = live.HackRFSource(par, capture=cap, program=program)
                    m.log("First HackRF: " + " ".join(source.command))
            except (FileNotFoundError, ValueError) as ex:
                QtWidgets.QMessageBox.warning(self, "GNSS-Lab", str(ex))
                return
        self._two = second
        rx = live.LiveReceiver(source, lp)
        if kind == 0:                            # stage 20: also if tab 7 starts later
            rx.own_aircraft = m.aircraft_tab.own_data
        if rx_b is not None:
            rx.attach(rx_b, sync=self.sync_on.isChecked())
            m.log("Two HackRFs: one position from both"
                  + (" (common clock)" if self.sync_on.isChecked() else
                     " (each with its own clock, tied by the signals)"))
        self.worker = LiveWorker(rx, self)
        self.worker.state.connect(self.show_state)
        self.worker.finished.connect(self._finished)
        self.button.setText("Stop")
        self.source.setEnabled(False)
        self.systems.setEnabled(False)
        self.sbas_on.setEnabled(False)
        self.wide_on.setEnabled(False)
        self.second_on.setEnabled(False)
        self._second_toggled(False)
        self.text.setText("Running – satellite search …")
        self.last_state = None
        m.live_panels.begin(self.worker.rx)
        self.worker.start()

    def stop(self, wait=False):
        if self.worker is not None:
            self.worker.stop.set()
            if wait:
                self.worker.wait(8000)

    def _finished(self):
        self.worker = None
        self.button.setText("Start")
        self.source.setEnabled(True)
        self.systems.setEnabled(True)
        self.sbas_on.setEnabled(True)
        self.wide_on.setEnabled(True)
        self.second_on.setEnabled(True)
        self._second_toggled(self.second_on.isChecked())

    # ---- display
    def show_state(self, z: dict):
        m = self.main
        for msg in z.get("messages", []):
            m.log("  " + msg.strip())
        if z.get("error"):
            m.log("ERROR: " + z["error"])
        if "runtime_s" not in z:
            self.status.setText(z.get("error") or "finished")
            return
        if (z["summary"] or {}).get("clock_drift_ppm") is not None and not \
                getattr(self, "_two", False):
            # (two HackRFs: the drift belongs to one device – the command line stores it
            # per serial; here it is left alone)
            store_drift(z["summary"]["clock_drift_ppm"], self._drift_origin, z["summary"])
        self.last_state = z
        parts = [f"{z['source']}: {z['runtime_s']:.0f} s"]
        if z["level_dbfs"] is not None:
            parts.append(f"level {z['level_dbfs']:.1f} dBFS")
        if z["load"] is not None:
            b = (z.get("second") or {}).get("load")
            parts.append(f"compute load {100 * z['load']:.0f} % of one core"
                         + (f", second HackRF {100 * b:.0f} %" if b is not None else ""))
        if z["dropped_s"] or z["gaps_s"]:
            red = _color("red")
            parts.append(f"<span style='color:{red}'>dropped {z['dropped_s']:.1f} s</span>")
        if (z.get("second") or {}).get("dropped_s"):
            parts.append(f"<span style='color:{_color('red')}'>second HackRF: dropped "
                         f"{z['second']['dropped_s']:.1f} s</span>")
        if z.get("data_gaps"):
            gl = z["data_gaps"]
            times = ", ".join(f"{g['t']:.0f} s" for g in gl)
            tip = ("samples missing in the stream (HackRF USB), satellites re-acquired – "
                   "no guard finding: " + times)
            parts.append(f"<span style='color:{_color('grey')}' title='{tip}'>{len(gl)} data "
                         f"gap{'s' if len(gl) > 1 else ''} bridged ({times})</span>")
        if getattr(self, "_two", False) and z.get("has") is not None:
            h = z["has"]                       # stage 17: E6 for HAS, no tie needed
            parts.append(f"second HackRF: E6, {h['messages']} HAS messages"
                         + (f", {len(h['corrected'])} satellites corrected"
                            if h["corrected"] else ""))
        elif getattr(self, "_two", False):
            tie = z.get("tie")
            parts.append("second HackRF: " + ("waiting for the tie (5 epochs with "
                                              "satellites of both)" if not tie else
                                              ("tied: " if tie["ready"] else "tying: ")
                                              + f"offset {tie['delta0_ms']:+.3f} ms, crystal "
                                              f"{tie['rate_ppm']:+.3f} ppm"
                                              + (f", {tie['restarts']} restart(s)"
                                                 if tie["restarts"] else "")))
        if z["search_running"]:
            parts.append("satellite search running")
        if z.get("finished"):
            parts.append("<b>finished</b>")
        self.status.setText(" · ".join(parts))
        self._show_guard(z.get("guard"))
        m.live_panels.show_state(z)
        if m.on_screen(self) or z.get("finished"):
            self.draw(z)

    def draw(self, z: dict) -> None:
        """Tables and plots of this tab; left out while another tab is on the
        screen (drawing takes computing time from the tracking)."""
        m = self.main
        self._show_d2(z.get("d2"))
        self._show_aircraft(z.get("aircraft"))
        self._show_satstatus(z.get("satstatus"))

        # channel table
        chans = z["channels"]
        rows, dark = [], _dark()
        for k in chans:
            values = (_sat_name(k) + (" (B)" if k.get("device") else ""), k["state"],
                      "–" if k["cn0"] is None else f"{k['cn0']:.1f}",
                      "–" if k["doppler"] is None else f"{k['doppler']:+.0f}",
                      "–" if k["lock"] is None else f"{k['lock']:.2f}",
                      str(k["subframes"]), k["ephemeris"] or "–", k.get("osnma") or "–",
                      "–" if k["az"] is None else f"{k['az']:.0f}°",
                      "–" if k["el"] is None else f"{k['el']:.0f}°",
                      "–" if k["residual"] is None else f"{k['residual']:+.1f}")
            tips = [p for p in values[7].split(" + ") if p in self.OSNMA_TIPS]
            rows.append([(w, f"{bool(k['used'])}{dark}{tips if j == 7 else ''}",
                          functools.partial(self._dress, j, bool(k["used"]),
                                            tips if j == 7 else []))
                         for j, w in enumerate(values)])
        _fill_changed(self.table, rows)

        self.text.setText(_live_text(z))
        _draw_live(z, m.pos_tab.exact_position(), self.p_sky, self.p_cloud, self.p_radar,
                   self.radar_label)

    def _dress(self, j: int, used: bool, tips: list, it) -> None:
        """Look of a new cell of the channel table (tips: OSNMA/EGNOS/HAS column)."""
        if j != 1:
            it.setTextAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        if used:
            it.setForeground(QtGui.QColor(_color("green")))
        if tips:
            it.setForeground(QtGui.QColor(_color(self.OSNMA_TIPS[tips[0]][0])))
            it.setToolTip("\n".join(self.OSNMA_TIPS[p][1] for p in tips))

    def _show_guard(self, g):
        from .guard import LEVELS
        if not g:
            self.light.setText("")
            self.g_table.setRowCount(0)
            return
        color = (_color("green"), _color("orange"), _color("red"))[g["level"]]
        highest = g.get("highest", g["level"])
        before = "" if highest <= g["level"] else \
            f" <span style='color:{_color('grey')}'>(in between {LEVELS[highest]})</span>"
        self.light.setText(f"<span style='color:{color}; font-size:16pt'>●</span> "
                           f"<b>Guard: {g['text']}</b>{before}")
        checks = g["checks"]
        rows, dark = [], _dark()
        for p in checks:
            if p["active"]:
                finding = p["text"]
                if p["max_level"] > p["level"]:
                    finding += f"  ·  before: {p['max_text']}"
                if p.get("consequence"):
                    finding += "  (consequence of the jamming)"
                values = (p["name"], p["kind"], LEVELS[p["level"]], LEVELS[p["max_level"]],
                          finding)
            else:
                values = (p["name"], p["kind"], "–", "–", "not checkable yet")
            looks = ["grey"] * 5
            if p["active"]:
                looks = ["", "", *(("ok", "partial", "error")[lv]
                                   for lv in (p["level"], p["max_level"])), ""]
            rows.append([(t, f"{look}{dark}", functools.partial(self._dress_guard, look))
                         for t, look in zip(values, looks)])
        _fill_changed(self.g_table, rows)

    @staticmethod
    def _dress_guard(look: str, it) -> None:
        if look == "grey":
            it.setForeground(QtGui.QColor(_color("grey")))
        elif look:
            _mark(it, look)


# ---------------------------------------------------------------- test signal dialog

class TestSignalDialog(QtWidgets.QDialog):
    def __init__(self, parent):
        super().__init__(parent)
        self.setWindowTitle("Generate synthetic test signal")
        lay = QtWidgets.QFormLayout(self)
        lay.addRow(_note(compact=False, text="Generates a GPS recording as a file – for trying things out without "
                         "hardware. Such signals must never be transmitted."))
        self.duration = _number_field(3.0, 0.1, 120, 1, 1, "s")
        self.count = _number_field(6, 1, 12)
        self.cn0_min = _number_field(32.0, 20, 60, 1, 1, "dB-Hz")
        self.cn0_max = _number_field(46.0, 20, 60, 1, 1, "dB-Hz")
        self.ppm = _number_field(1.5, -30, 30, 2, 0.5, "ppm")
        self.seed = _number_field(1, 0, 10**6)
        self.nav_message = QtWidgets.QCheckBox("real navigation message (otherwise random bits)")
        self.nav_message.setChecked(True)
        self.nav_message.setToolTip("subframe 1 starts after 2 s; for a complete "
                                    "ephemeris choose a duration of at least 21 s")
        lay.addRow("Duration", self.duration)
        lay.addRow("Satellites", self.count)
        lay.addRow("C/N0 from", self.cn0_min)
        lay.addRow("C/N0 to", self.cn0_max)
        lay.addRow("Crystal offset", self.ppm)
        lay.addRow("Random seed", self.seed)
        lay.addRow("", self.nav_message)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok |
                                        QtWidgets.QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        lay.addRow(bb)


# ---------------------------------------------------------------- main window

LEGACY_KEYS = {
    "aufnahme/amp": "record/amp", "aufnahme/bias": "record/bias",
    "aufnahme/dauer": "record/duration", "aufnahme/lna": "record/lna",
    "aufnahme/vga": "record/vga", "datei": "file", "geometrie": "geometry",
    "position/referenz": "position/reference", "live/quelle": "live/source",
    "live/speicher": "live/cache",
}


def _settings(fmt=None) -> QtCore.QSettings:
    """Settings of GNSS-Lab; those of the former name GPS-Lab are taken over once.

    Keys that GNSS-Lab does not have yet are copied, then a marker is set.
    Fallbacks are switched off: on macOS they add system-wide keys, so a new,
    empty settings file would not look empty.
    fmt: QSettings format (tests use IniFormat in a temporary folder)."""
    def open_(name):
        if fmt is None:
            q = QtCore.QSettings("j-lab", name)
        else:
            q = QtCore.QSettings(fmt, QtCore.QSettings.UserScope, "j-lab", name)
        q.setFallbacksEnabled(False)
        return q
    new = open_("GNSS-Lab")
    if not new.value("meta/taken_over_from_gps_lab"):
        old = open_("GPS-Lab")
        have = set(new.allKeys())
        for key in old.allKeys():
            if key not in have:
                new.setValue(key, old.value(key))
        new.setValue("meta/taken_over_from_gps_lab", True)
        new.sync()
    # keys from the time the interface was German: their values move to the
    # English keys (only where the English key is still missing)
    changed = False
    for old_key, key in LEGACY_KEYS.items():
        if new.contains(old_key):
            if not new.contains(key):
                new.setValue(key, new.value(old_key))
            new.remove(old_key)
            changed = True
    if changed:
        new.sync()
    return new


class MainWindow(QtWidgets.QMainWindow):
    def __init__(self, settings: QtCore.QSettings | None = None):
        super().__init__()
        self.setWindowTitle(f"GNSS-Lab {__version__} – GNSS software receiver "
                            "(GPS, Galileo, BeiDou)")
        self.setWindowIcon(icon())
        self.settings = settings or _settings()
        take_over_drift(self.settings)
        self.acq_dict = None
        self.closing = False
        self.workers = []

        central = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(central)

        # file selection
        fbox = QtWidgets.QGroupBox("Recording")
        fl = QtWidgets.QHBoxLayout(fbox)
        self.file = QtWidgets.QLineEdit(self.settings.value("file", ""))
        self.file.setPlaceholderText("IQ file from hackrf_transfer (e.g. gps_l1.bin)")
        self.file.editingFinished.connect(self.file_changed)
        self.file.textChanged.connect(self._mark_file)
        open_button = QtWidgets.QPushButton("Open …")
        open_button.clicked.connect(self.open_file)
        self.format = QtWidgets.QComboBox()
        self.format.addItems(["int8", "uint8", "int16", "float32"])
        self.format.setCurrentText(self.settings.value("format", "int8"))
        self.format.setToolTip("int8 = HackRF (hackrf_transfer), uint8 = RTL-SDR")
        self.fs = _number_field(float(self.settings.value("fs_mhz", 4.0)), 1.1, 40, 3, 0.5, "MS/s")
        self.fc = _number_field(float(self.settings.value("fc_mhz", 1575.42)), 1000, 1700, 6,
                                0.001, "MHz")
        fl.addWidget(self.file, 1)
        fl.addWidget(open_button)
        for name, w in (("Format", self.format), ("Sample rate", self.fs), ("Centre", self.fc)):
            fl.addWidget(QtWidgets.QLabel(name))
            fl.addWidget(w)
        lay.addWidget(fbox)

        self.tabs = QtWidgets.QTabWidget()
        self.record_tab = RecordTab(self)
        self.acq_tab = AcqTab(self)
        self.track_tab = TrackTab(self)
        self.nav_tab = NavTab(self)
        self.pos_tab = PosTab(self)
        self.live_tab = LiveTab(self)
        self.live_tab.last_state = None
        self.tabs.addTab(self.record_tab, "1 · Recording")
        self.tabs.addTab(self.acq_tab, "2 · Satellite search")
        self.tabs.addTab(self.track_tab, "3 · Tracking")
        self.tabs.addTab(self.nav_tab, "4 · Navigation")
        self.tabs.addTab(self.pos_tab, "5 · Position")
        self.tabs.addTab(self.live_tab, "6 · Live")
        from .gui_aircraft import AircraftTab
        self.aircraft_tab = AircraftTab(self)
        self.tabs.addTab(self.aircraft_tab, "7 · Aircraft")
        from .gui_sky import SkyTab
        self.sky_tab = SkyTab(self)
        self.tabs.addTab(self.sky_tab, "8 · Sky forecast")
        from .gui_live import LivePanels
        self.live_panels = LivePanels(self)         # live pages of tabs 2–5

        self.log_view = QtWidgets.QPlainTextEdit()
        self.log_view.setReadOnly(True)
        self.log_view.setFont(QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.FixedFont))
        self.log_view.setMaximumBlockCount(5000)
        split = QtWidgets.QSplitter(QtCore.Qt.Vertical)
        split.addWidget(self.tabs)
        split.addWidget(self.log_view)
        split.setSizes([800, 130])
        lay.addWidget(split, 1)
        self.setCentralWidget(central)

        # status bar with progress
        self.progress = QtWidgets.QProgressBar()
        self.progress.setRange(0, 0)
        self.progress.setMaximumWidth(160)
        self.progress.hide()
        self.statusBar().addWidget(self.progress)

        self._menu()
        geo = self.settings.value("geometry")
        if geo is not None:
            self.restoreGeometry(geo)
        else:
            self.resize(1400, 950)
        self._restore_splitters()
        self.log(f"GNSS-Lab {__version__} – receive only. Choose a file, then go through the tabs "
                 "from left to right.")
        self.file_changed()                 # a stored file may have been deleted meanwhile

    def _menu(self):
        m = self.menuBar().addMenu("&File")
        a = m.addAction("Open recording …", self.open_file)
        a.setShortcut(QtGui.QKeySequence.Open)
        m.addAction("Generate test signal …", self.test_signal)
        m.addAction("OSNMA keys …", self.osnma_keys)
        m.addSeparator()
        a = m.addAction("Quit", self.close)
        a.setShortcut(QtGui.QKeySequence.Quit)
        h = self.menuBar().addMenu("&Help")
        h.addAction("About GNSS-Lab", self.about)

    # ---- helpers for the tabs
    def other_hackrf(self):
        """While tab 7 receives aircraft with a HackRF: the serial number of another one for tabs 1
        and 6. None: no choice needed."""
        tab = getattr(self, "aircraft_tab", None)
        busy = tab.busy_serial() if tab is not None else None
        if busy is None:
            return None
        rest = [x for x in hackrf.serials() if x != busy]
        if not rest:
            raise ValueError("Tab 7 receives aircraft with the only connected HackRF …" + busy[-8:]
                             + ": stop it there first.")
        return rest[0]

    def on_screen(self, tab) -> bool:
        """Is this tab the one in front?"""
        return self.tabs.currentWidget() is tab

    def log(self, text):
        self.log_view.appendPlainText(text)

    def file_missing(self) -> bool:
        """A path is entered, but there is no such file (e.g. deleted meanwhile)."""
        path = self.file.text().strip()
        return bool(path) and not os.path.isfile(os.path.expanduser(path))

    def _mark_file(self, *_):
        """Red frame around the file field while the entered recording does not exist."""
        if self.file_missing():
            self.file.setStyleSheet(f"QLineEdit {{ border: 2px solid {_color('red')}; "
                                    "border-radius: 4px; }")
            self.file.setToolTip("File not found – choose a recording (File → Open) "
                                 "or record one in tab 1.")
        else:
            self.file.setStyleSheet("")
            self.file.setToolTip("")

    def input(self, quiet=False):
        path = self.file.text().strip()
        if not path or not os.path.isfile(os.path.expanduser(path)):
            self._mark_file()
            if not quiet:
                QtWidgets.QMessageBox.warning(self, "GNSS-Lab", "Please choose an existing "
                                              "recording first (File → Open).")
            return None
        fs = self.fs.value() * 1e6
        return {"file": os.path.expanduser(path), "format": self.format.currentText(),
                "fs": fs, "fc": self.fc.value() * 1e6}

    def file_fs(self, path: str):
        """Sample rate stored beside a recording (.json of a synthetic file or
        .rec.json of 'gnsslab record'), None if unknown."""
        for meta in (path + ".json", path + ".rec.json"):
            try:
                with open(meta, encoding="utf-8") as fh:
                    return float(json.load(fh)["fs"])
            except (OSError, ValueError, KeyError, TypeError):
                continue
        return None

    def suggest(self, name):
        path = self.file.text().strip()
        base = Path(path).expanduser().parent if path else Path.home()
        return base / name if name else base

    def run_job(self, title, fn, done, buttons):
        self.log(title)
        for b in buttons:
            b.setEnabled(False)
        self.progress.show()
        self.statusBar().showMessage(title)
        w = Worker(fn, self)
        w.message.connect(self.log)

        def end():
            for b in buttons:
                b.setEnabled(True)
            if not any(a.isRunning() for a in self.workers if a is not w):
                self.progress.hide()
                self.statusBar().clearMessage()
            if w in self.workers:
                self.workers.remove(w)

        def ok(r):
            end()
            done(r)

        def failed(text):
            end()
            if self.closing:
                return
            self.log("ERROR: " + text.splitlines()[0])
            QtWidgets.QMessageBox.critical(self, "GNSS-Lab – error", text)

        w.result.connect(ok)
        w.error.connect(failed)
        self.workers.append(w)
        w.start()

    # ---- actions
    def open_file(self):
        path, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "Open recording", str(self.suggest("")),
            "IQ recordings (*.bin *.iq *.cs8 *.cu8 *.cs16 *.cf32 *.raw);;All files (*)")
        if path:
            self.file.setText(path)
            self.file_changed()

    def file_changed(self):
        self.acq_dict = None
        path = self.file.text().strip()
        tt = getattr(self, "track_tab", None)
        if tt is not None and tt.source and tt.source != os.path.expanduser(path):
            tt.tracks, tt.source = [], ""        # tracks belong to the old file
        self._mark_file()
        if self.file_missing():
            self.log(f"Recording not found: {path} – choose a file (File → Open) or record "
                     "one in tab 1.")
        elif path:
            self.log(f"Recording: {path}")
            meta = os.path.expanduser(path) + ".json"
            if os.path.isfile(meta):
                try:
                    with open(meta, encoding="utf-8") as fh:
                        m = json.load(fh)
                    self.fs.setValue(m["fs"] / 1e6)
                    if m.get("fc"):
                        self.fc.setValue(m["fc"] / 1e6)
                    self.format.setCurrentText(m["format"])
                    self.log("  synthetic recording – settings taken from .json")
                except (OSError, ValueError, KeyError):
                    pass
            rec = os.path.expanduser(path) + ".rec.json"
            if os.path.isfile(rec):                # written by 'gnsslab record'
                try:
                    with open(rec, encoding="utf-8") as fh:
                        m = json.load(fh)
                    self.fs.setValue(m["fs"] / 1e6)
                    self.fc.setValue(m["fc"] / 1e6)
                    self.log(f"  sample rate {m['fs'] / 1e6:g} MS/s and centre "
                             f"{m['fc'] / 1e6:.6f} MHz from .rec.json")
                except (OSError, ValueError, KeyError, TypeError):
                    pass

    def test_signal(self):
        dlg = TestSignalDialog(self)
        if dlg.exec() != QtWidgets.QDialog.Accepted:
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Save test signal as", str(self.suggest("testsignal.bin")),
            "IQ recordings (*.bin)")
        if not path:
            return
        from .signalgen import generate_file, random_scenario
        fs = self.fs.value() * 1e6
        sz = random_scenario(dlg.count.value(), fs=fs, ppm=dlg.ppm.value(), seed=dlg.seed.value(),
                             cn0_range=(dlg.cn0_min.value(), dlg.cn0_max.value()),
                             nav_tow_s=300628.0 if dlg.nav_message.isChecked() else None)
        duration = dlg.duration.value()

        def job(message):
            for s in sz.sats:
                message(f"  PRN {s.prn:2d}: Doppler {sz.measured_doppler(s):+6.0f} Hz, "
                        f"code phase {s.code_phase:7.2f} chips, C/N0 {s.cn0:.1f} dB-Hz")
            generate_file(path, sz, duration, "int8")
            return path

        def done(p):
            self.format.setCurrentText("int8")
            self.file.setText(p)
            self.file_changed()
            self.log(f"Test signal written: {p} (expected values in {p}.json)")

        self.run_job("Generating test signal …", job, done, [])

    def osnma_keys(self):
        """Folder for the OSNMA public key and Merkle tree of the GSC: path, what
        is there, a button to open it in the Finder / Explorer."""
        from . import osnma
        folder = osnma.ensure_dir(os.environ.get(osnma.ENV) or None)
        mat, notes = osnma.load_material(folder)
        found = "<br>".join(notes) if notes else "no key files yet"
        box = QtWidgets.QMessageBox(self)
        box.setWindowTitle("OSNMA keys")
        box.setTextFormat(QtCore.Qt.RichText)
        box.setText(
            "<p>Galileo OSNMA checks the signature of the TESLA root key with a public "
            "key, and new public keys from the signal with the Merkle tree. Both are "
            "published by the European GNSS Service Centre: register at "
            "<a href=\"https://www.gsc-europa.eu\">gsc-europa.eu</a>, then "
            "<i>GSC Products → OSNMA</i>, and put the files into this folder:</p>"
            f"<p><b>{folder}</b></p>"
            f"<p>Found: {found}</p>"
            "<p>Another folder: environment variable GNSSLAB_OSNMA_DIR, or "
            "<code>--osnma-dir</code> on the command line.</p>")
        for label in box.findChildren(QtWidgets.QLabel):
            label.setOpenExternalLinks(True)
            label.setTextInteractionFlags(QtCore.Qt.TextBrowserInteraction)
        open_btn = box.addButton("Open folder", QtWidgets.QMessageBox.ActionRole)
        box.addButton(QtWidgets.QMessageBox.Close)
        open_btn.clicked.disconnect()          # keep the dialog open after opening
        open_btn.clicked.connect(lambda: QtGui.QDesktopServices.openUrl(
            QtCore.QUrl.fromLocalFile(folder)))
        self._osnma_box = box                  # kept for tests
        box.open()

    def about(self):
        box = QtWidgets.QMessageBox(self)
        box.setWindowTitle("About GNSS-Lab")
        box.setTextFormat(QtCore.Qt.RichText)
        box.setText(
            f"<h3>GNSS-Lab {__version__}</h3>"
            "<p>GNSS software receiver (GPS L1 C/A, Galileo E1, BeiDou B1C/B1I, EGNOS, "
            "GLONASS L1OF and L2OF, the L5 band: GPS L5, Galileo E5a, BeiDou B2a, the E5b "
            "band: Galileo E5b, BeiDou B2b, BeiDou PPP-B2b (synthetic signals only), GPS L2C, "
            "BeiDou B3I, and "
            "Galileo E6 with the HAS "
            "corrections from a second HackRF) for IQ "
            "recordings of the HackRF One – a "
            "learning project: satellite search, tracking, navigation message, "
            "position, live operation, jamming/spoofing guard, OSNMA, space weather, "
            "aircraft as GNSS observers (online ADS-B data or own reception at 1090 MHz), the satellite status of "
            "signal and operators, a sky forecast from the almanacs and checks for a fixed antenna and a second band, "
            "two HackRFs for one position, free-running or synchronised (tab Live), "
            "stage by stage.</p>"
            "<p><b>Receive only.</b> Synthetic signals are generated as files only "
            "and must never be transmitted.</p>"
            "<p>Copyright Stefan Junger<br>"
            "<a href=\"https://j-lab.io/\">https://j-lab.io/</a><br>License: GNU General Public License v3.0 "
            "(GPL-3.0), see the file LICENSE.</p>")
        for label in box.findChildren(QtWidgets.QLabel):
            label.setOpenExternalLinks(True)        # the web link opens in the browser
        self._about_box = box                       # kept for tests
        box.open()

    # raise when the arrangement of splitters changes: stored sizes are then ignored
    SPLITTER_LAYOUT = 1

    def _splitters(self):
        """All splitters with a stable key: the owning tab and the position
        within it (construction order)."""
        owners = [("main", self)] + [(type(self.tabs.widget(i)).__name__, self.tabs.widget(i))
                                     for i in range(self.tabs.count())]
        seen = set()
        for name, owner in reversed(owners):             # tabs before the main window
            for k, sp in enumerate(s for s in owner.findChildren(QtWidgets.QSplitter)
                                   if s not in seen):
                seen.add(sp)
                yield f"splitter/{name}/{k}", sp

    def _save_splitters(self) -> None:
        """Sizes of all splitters (between tables and plots, log pane)."""
        self.settings.setValue("splitter/layout", self.SPLITTER_LAYOUT)
        for key, sp in self._splitters():
            self.settings.setValue(key, sp.saveState())

    def _restore_splitters(self) -> None:
        if int(self.settings.value("splitter/layout", 0) or 0) != self.SPLITTER_LAYOUT:
            return
        for key, sp in self._splitters():
            state = self.settings.value(key)
            if state is not None:
                sp.restoreState(state)

    def closeEvent(self, ev):
        self.record_tab.stop_recording()
        self.live_tab.stop(wait=True)
        self.aircraft_tab.stop(wait=True)
        self.settings.setValue("file", self.file.text())
        self.settings.setValue("format", self.format.currentText())
        self.settings.setValue("fs_mhz", self.fs.value())
        self.settings.setValue("fc_mhz", self.fc.value())
        self.settings.setValue("geometry", self.saveGeometry())
        self._save_splitters()
        self.closing = True
        if self.workers:                            # a step of tabs 1-5 is still running:
            import multiprocessing                  # its processes have no more work to do
            for p in multiprocessing.active_children():
                p.terminate()
        for w in self.workers:
            w.wait(2000)
        super().closeEvent(ev)


def macos_app_name(name: str = "GNSS-Lab") -> bool:
    """Sets the name in the macOS menu bar (otherwise it shows "Python").

    The program runs in the Python interpreter; macOS takes the name from its
    application bundle. Before Qt starts, CFBundleName in the bundle's info
    dictionary is replaced (via the Objective-C runtime, without extra packages).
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
        send = objc.objc_msgSend
        send.restype = ctypes.c_void_p

        def msg(obj, sel, *args):
            send.argtypes = [ctypes.c_void_p, ctypes.c_void_p] + [ctypes.c_void_p] * len(args)
            return send(obj, objc.sel_registerName(sel), *args)

        def nsstring(t):
            send.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_char_p]
            return send(objc.objc_getClass(b"NSString"),
                        objc.sel_registerName(b"stringWithUTF8String:"), t.encode())

        bundle = msg(objc.objc_getClass(b"NSBundle"), b"mainBundle")
        for which in (b"localizedInfoDictionary", b"infoDictionary"):
            info = msg(bundle, which)
            if info:
                msg(info, b"setObject:forKey:", nsstring(name), nsstring("CFBundleName"))
        return True
    except (OSError, AttributeError, TypeError):
        return False


def main(argv=None):
    import multiprocessing
    multiprocessing.freeze_support()
    macos_app_name("GNSS-Lab")
    app = QtWidgets.QApplication(sys.argv if argv is None else argv)
    app.setApplicationName("GNSS-Lab")
    app.setOrganizationName("j-lab")
    app.setWindowIcon(icon())
    window = MainWindow()
    args = app.arguments()[1:]
    if args and os.path.isfile(args[0]):
        window.file.setText(args[0])
        window.file_changed()
    window.show()
    code = app.exec()
    if any(w.isRunning() for w in window.workers):  # a computation that cannot be interrupted:
        window.settings.sync()                      # everything is saved, do not wait for it
        os._exit(code)
    return code


if __name__ == "__main__":
    sys.exit(main())
