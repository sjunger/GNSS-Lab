"""Tab "Sky forecast": satellites and geometry of the next hours from the stored almanacs
(forecast.py) – to choose the time of a live run. Works without HackRF and internet."""

from __future__ import annotations

import datetime as dt

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from . import forecast as fc
from . import gui as g
from . import live
from . import position as po
from . import satstatus
from . import skyview

CHOICES = (("GPS + Galileo + BeiDou", ("gps", "galileo", "beidou")), ("GPS", ("gps",)),
           ("Galileo", ("galileo",)), ("BeiDou", ("beidou",)), ("GLONASS (G1, G2)", ("glonass",)),
           ("GPS + Galileo", ("gps", "galileo")),
           ("All four", ("gps", "galileo", "beidou", "glonass")),
           ("L5 band: E5a + B2a", ("e5a", "b2a")), ("GPS L2C", ("l2c",)),
           ("BeiDou B1I or B3I", ("b1i",)))          # new entries only at the end (stored index)
GOOD_PDOP = 6.0
PDOP_SHOWN = 15.0
STEP_MIN = 10.0


class SkyTab(QtWidgets.QWidget):
    def __init__(self, main):
        super().__init__()
        self.main, self.moments = main, []
        s = main.settings
        lay = QtWidgets.QVBoxLayout(self)
        row = QtWidgets.QHBoxLayout()
        self.systems = QtWidgets.QComboBox()
        for text, sy in CHOICES:
            self.systems.addItem(text, sy)
        self.systems.setCurrentIndex(min(int(s.value("sky/systems", 0)), len(CHOICES) - 1))
        self.hours = self._spin(1, 72, s.value("sky/hours", 24), " h", "How far ahead")
        self.mask = self._spin(0, 60, s.value("sky/mask", 10), "°", "Lowest elevation")
        tip = ("The part of the sky the antenna sees, clockwise: a window to the west 180° to "
               "360°, to the north 270° to 90°. 0° to 360° is the whole sky.")
        self.az0 = self._spin(0, 360, s.value("sky/az0", 0), "°", tip)
        self.az1 = self._spin(0, 360, s.value("sky/az1", 360), "°", tip)
        self.button = QtWidgets.QPushButton("Calculate")
        self.button.clicked.connect(self.calculate)
        for label, w in (("Satellites", self.systems), ("Next", self.hours),
                         ("Elevation from", self.mask), ("Azimuth from", self.az0),
                         ("to", self.az1)):
            row.addWidget(QtWidgets.QLabel(label))
            row.addWidget(w)
        self.learned = QtWidgets.QCheckBox("Learned view")
        self.learned.setToolTip("Only directions from which this antenna has received satellites in "
                                "earlier runs (green in the sky view)")
        self.learn_button = QtWidgets.QToolButton()
        self.learn_button.setText("Learn   ")
        self.learn_button.setPopupMode(QtWidgets.QToolButton.InstantPopup)
        menu = QtWidgets.QMenu(self.learn_button)
        menu.addAction("From results of live runs…", self._choose_runs)
        self.auto_action = menu.addAction("After every live run in tab 6")
        self.auto_action.setCheckable(True)
        self.auto_action.triggered.connect(self._auto)
        self.forget_action = menu.addAction("Forget the learned view", self._forget)
        self.learn_button.setMenu(menu)
        self.view = skyview.SkyView(skyview.default_path())
        self.learned.setChecked(bool(self.view) and s.value("sky/learned", False, type=bool))
        self._view_changed()
        self.learned.clicked.connect(self.calculate)
        row.addWidget(self.learned)
        row.addWidget(self.learn_button)
        row.addWidget(self.button)
        row.addStretch(1)
        lay.addLayout(row)
        self.label = QtWidgets.QLabel("")
        self.label.setWordWrap(True)
        self.label.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        lay.addWidget(self.label)

        split = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
        split.setChildrenCollapsible(False)
        left = QtWidgets.QWidget()
        ll = QtWidgets.QVBoxLayout(left)
        ll.setContentsMargins(0, 0, 0, 0)
        self.p_count = self._time_plot("Satellites in view", "number")
        self.p_pdop = self._time_plot("Geometry: PDOP, green up to 6, no bar above 15 or without a position",
                                      "PDOP")
        self.p_pdop.setXLink(self.p_count)
        ll.addWidget(self.p_count, 1)
        ll.addWidget(self.p_pdop, 1)
        split.addWidget(left)
        right = QtWidgets.QWidget()
        rl = QtWidgets.QVBoxLayout(right)
        rl.setContentsMargins(0, 0, 0, 0)
        self.p_sky = g._plot("Sky (blue in view, grey outside the range or the learned view, green)")
        self.p_sky.setAspectLocked(True)
        self.p_sky.hideAxis("bottom")
        self.p_sky.hideAxis("left")
        self.p_sky.showGrid(False, False)
        rl.addWidget(self.p_sky, 1)
        self.slider = QtWidgets.QSlider(QtCore.Qt.Horizontal)
        self.slider.valueChanged.connect(self._show_moment)
        rl.addWidget(self.slider)
        self.when = QtWidgets.QLabel("")
        rl.addWidget(self.when)
        split.addWidget(right)
        split.setSizes([700, 500])
        lay.addWidget(split, 1)
        self.cursors = []
        g._sky(self.p_sky, {})

    @staticmethod
    def _spin(lo, hi, value, suffix, tip):
        w = QtWidgets.QSpinBox()
        w.setRange(lo, hi)
        w.setValue(int(value))
        w.setSuffix(suffix)
        w.setToolTip(tip)
        return w

    @staticmethod
    def _time_plot(title, y):
        p = pg.PlotWidget(axisItems={"bottom": pg.DateAxisItem()})      # local time
        p.setBackground("w")
        p.setTitle(title, size="10pt")
        p.setLabel("left", y)
        p.showGrid(True, True, 0.3)
        p.setMouseEnabled(False, False)
        p.hideButtons()
        return p

    def showEvent(self, e):
        super().showEvent(e)
        if not self.moments:
            self.calculate()

    def _auto(self, on: bool):
        self.view = skyview.SkyView(self.view.path)            # a live run may have added to it
        self.view.auto = on
        self.view.save()
        self._view_changed()

    def reload_view(self):
        self.view = skyview.SkyView(self.view.path)
        self._view_changed()
        if self.moments and self.learned.isChecked():
            self.calculate()

    def _view_changed(self):
        self.auto_action.setChecked(self.view.auto)
        self.learned.setEnabled(bool(self.view))
        self.forget_action.setEnabled(bool(self.view))
        if not self.view:
            self.learned.setChecked(False)

    def _choose_runs(self):
        paths, _ = QtWidgets.QFileDialog.getOpenFileNames(
            self, "Results of live runs (gnsslab live --json) or of tab 5", "", "Results (*.json)")
        if paths:
            self.learn(paths)

    def learn(self, paths):
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
        try:
            lines = skyview.learn_files(self.view, paths,
                                        live.EphemerisCache(live.default_cache_path()))
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self._view_changed()
        self.learned.setChecked(bool(self.view))
        self.calculate()
        used = sum(x.endswith(" counts") for x in lines)
        self.label.setText(f"Learned from {used} of {len(lines)} files. " + self.label.text())
        self.label.setToolTip("\n".join(lines))

    def _forget(self):
        ask = QtWidgets.QMessageBox.question(
            self, "Forget the learned view", "Forget the view learned from "
            f"{self.view.origin}? The results themselves are not touched.")
        if ask == QtWidgets.QMessageBox.Yes:
            self.view.forget()
            self._view_changed()
            self.calculate()

    def _sky(self, sats):
        g._sky(self.p_sky, sats)
        if not self.learned.isChecked():
            return
        az, el = (x.ravel() for x in np.meshgrid(np.arange(0, 360, 5), np.arange(5, 90, 5)))
        ok = self.view.share(az, el) >= skyview.FREE
        r, a = 90.0 - el[ok], np.radians(az[ok])
        area = pg.ScatterPlotItem(r * np.sin(a), r * np.cos(a), size=8, pen=None,
                                  brush=pg.mkBrush(44, 160, 44, 60))
        area.setZValue(-10)
        self.p_sky.addItem(area)

    def calculate(self):
        s = self.main.settings
        for key, value in (("systems", self.systems.currentIndex()), ("hours", self.hours.value()),
                           ("mask", self.mask.value()), ("az0", self.az0.value()),
                           ("az1", self.az1.value()),
                           ("learned", self.learned.isChecked())):
            s.setValue(f"sky/{key}", value)
        self.moments = []
        for p in (self.p_count, self.p_pdop):
            p.clear()
        self.cursors = []
        self._sky({})
        self.when.setText("")
        systems = self.systems.currentData()
        ref = self.main.pos_tab.reference.text().strip()
        try:
            f = po.maidenhead_square(ref)
        except (ValueError, IndexError):
            self.label.setText("Enter the reference locator in tab 5 (e.g. JO31jf) – the forecast "
                               "needs a rough place.")
            return
        cache = live.EphemerisCache(live.default_cache_path())
        blocks = {**satstatus.gps_blocks(), **cache.gps_blocks}
        almanacs = cache.almanacs
        now = dt.datetime.now(dt.timezone.utc).replace(second=0, microsecond=0)
        n = fc.usable(almanacs, now, systems, blocks)
        if not n:
            self.label.setText("No almanacs of these systems from the last 14 days. They come with "
                               "live runs in tab 6 (GPS takes up to 12.5 minutes).")
            return
        self.moments = fc.forecast(almanacs, po.lla_to_ecef(f["lat"], f["lon"], 0.0), now,
                                   self.hours.value(), STEP_MIN, systems, self.mask.value(),
                                   (self.az0.value(), self.az1.value()),
                                   self.view if self.learned.isChecked() else None, blocks)
        self._draw(n)
        for note in fc.signal_notes(systems, blocks, cache.ephemerides):
            self.label.setText(f"{self.label.text()}. Note: {note}")

    def _draw(self, n: int):
        t = np.array([m.time.timestamp() for m in self.moments])
        self.p_count.plot(t, [len(m.seen) for m in self.moments],
                          pen=pg.mkPen("#1f77b4", width=2))
        self.p_count.setYRange(0, max(4, *(len(m.seen) for m in self.moments)) + 1, padding=0)
        self.p_count.setXRange(t[0], t[-1], padding=0.01)
        pd = np.array([m.pdop for m in self.moments])
        fix = pd <= PDOP_SHOWN                        # no bar: no useful position
        colors = ["#2ca02c" if v <= GOOD_PDOP else "#ff7f0e" for v in pd[fix]]
        if fix.any():
            self.p_pdop.addItem(pg.BarGraphItem(x=t[fix], height=pd[fix], width=STEP_MIN * 54,
                                                brushes=colors, pens=colors))
        self.p_pdop.setYRange(0, PDOP_SHOWN, padding=0)
        for p in (self.p_count, self.p_pdop):
            c = pg.InfiniteLine(t[0], pen=pg.mkPen("#d62728", width=1.5))
            p.addItem(c)
            self.cursors.append(c)
        good = fc.windows(self.moments, GOOD_PDOP)
        text = f"{n} almanacs. "
        if not good:
            text += f"No time with a PDOP up to {GOOD_PDOP:g} – too few satellites or all in a line."
        else:
            def span(w):
                best = "" if w[0] is w[1] else f"best {w[2].time.astimezone():%H:%M}, "
                return f"{fc.span_text(w)} ({best}PDOP {w[2].pdop:.1f})"
            top = sorted(sorted(good, key=lambda w: w[2].pdop)[:4], key=lambda w: w[0].time)
            text += "Good geometry: " + ", ".join(span(w) for w in top)
            text += f" and {len(good) - 4} more" if len(good) > 4 else ""
        self.label.setText(text)
        i = int(np.argmin(pd)) if np.isfinite(pd).any() else 0
        self.slider.setRange(0, len(self.moments) - 1)
        self.slider.setValue(i)
        self._show_moment(i)

    def _show_moment(self, i: int):
        if not 0 <= i < len(self.moments):
            return
        m = self.moments[i]
        sats = {k: (a, e, "#1f77b4") for k, (a, e) in m.seen.items()}
        sats.update({k: (a, e, "#999999") for k, (a, e) in m.hidden.items()})
        self._sky(sats)
        for c in self.cursors:
            c.setValue(m.time.timestamp())
        self.when.setText(f"{m.time.astimezone():%a %d %b %H:%M} local time: {len(m.seen)} satellites, "
                          + (f"PDOP {m.pdop:.1f}" if np.isfinite(m.pdop) else "no position possible"))
