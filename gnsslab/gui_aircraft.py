"""Tab "Aircraft": own reception of aircraft at 1090 MHz (stage 20, modes.py) – receive only.

The guard of tab 6 takes what is received here with a HackRF into account.

Map around the receiver with the tracks flown and a table of all aircraft heard. It needs a
HackRF of its own while tab 6 runs, or a recording made at 1090 MHz with 4 MS/s.
"""

from __future__ import annotations

import os
import threading
import time

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets

from . import gui as g
from . import adsb, hackrf, live, modes, radar

COLUMNS = ("Aircraft", "Address", "Height", "Speed", "Course", "Climb", "Distance", "Direction",
           "Squawk", "NIC/NACp", "Level", "Messages", "Last")
HINT = ("No reception yet. HackRF: antenna for 1090 MHz, best with a preamplifier and filter "
        "(e.g. SAWbird+ ADS-B). Recording: 4 MS/s at 1090 MHz, chosen at the top.")


class Worker(QtCore.QThread):
    state = QtCore.Signal(object)

    def __init__(self, receiver, parent=None):
        super().__init__(parent)
        self.rx, self.stop = receiver, threading.Event()

    def run(self):
        try:
            self.rx.run(self.stop, self.state.emit)
        except Exception as e:                       # pragma: no cover - display
            self.state.emit({"finished": True, "error": f"{type(e).__name__}: {e}"})


class Online(threading.Thread):
    """Asks the online network once a minute while the comparison is switched on."""
    PERIOD_S = 60.0

    def __init__(self, ref):
        super().__init__(daemon=True)
        self.ref, self.stop = ref, threading.Event()
        self.data, self.error = None, ""

    def run(self):
        wait = 0.0
        while not self.stop.wait(wait):
            wait = self.PERIOD_S
            try:
                self.data, self.error = adsb.fetch(*self.ref), ""      # rounds the place to 0.5°
            except adsb.FetchError as e:
                self.error = str(e)
                wait = max(wait, e.retry_after or 0.0)
            except Exception as e:                       # noqa: BLE001 - keep running
                self.error = f"{type(e).__name__}: {e}"


def altitude_color(alt_ft, dark: bool = False) -> QtGui.QColor:
    """Orange near the ground over green and blue to violet at 40 000 ft; grey: unknown."""
    if alt_ft is None:
        return QtGui.QColor("#8a8f94")
    h = 25 + 255 * min(max(alt_ft, 0) / 40000.0, 1.0)
    return QtGui.QColor.fromHsv(int(h), 220, 170)


def arrow(track) -> QtGui.QPainterPath:
    """Symbol pointing along the course (north up)."""
    p = QtGui.QPainterPath()
    p.addPolygon(QtGui.QPolygonF([QtCore.QPointF(*q) for q in
                                  ((0, -0.6), (0.4, 0.5), (0, 0.25), (-0.4, 0.5))]))
    p.closeSubpath()
    return QtGui.QTransform().rotate(track or 0.0).map(p)


class AircraftTab(QtWidgets.QWidget):
    def __init__(self, main):
        super().__init__()
        self.main, self.worker, self.last = main, None, None
        self.live = False                    # running with the HackRF, not a replay
        s = main.settings
        lay = QtWidgets.QVBoxLayout(self)
        top = QtWidgets.QHBoxLayout()
        self.source = QtWidgets.QComboBox()
        self.source.addItems(["HackRF (receive only)", "Recording"])
        self.source.setCurrentIndex(int(s.value("aircraft/source", 0)))
        self.serial = QtWidgets.QLineEdit(str(s.value("aircraft/serial", "")))
        self.serial.setPlaceholderText("serial (last digits)")
        self.serial.setMaximumWidth(170)
        self.serial.setToolTip("which HackRF, if several are connected: the end of its serial number")
        self.lna = g._number_field(int(s.value("aircraft/lna", 24)), 0, 40, 0, 8, "dB")
        self.vga = g._number_field(int(s.value("aircraft/vga", 30)), 0, 62, 0, 2, "dB")
        self.power = QtWidgets.QCheckBox("Antenna power")
        self.power.setChecked(s.value("aircraft/power", "false") in ("true", True))
        self.power.setToolTip("3.3 V through the antenna cable, at most 50 mA. Leave it off if the "
                              "preamplifier has its own supply (micro USB) or needs more.")
        self.place = QtWidgets.QLineEdit(str(s.value("aircraft/place", "")))
        self.place.setPlaceholderText("lat, lon (empty: as in tab 5)")
        self.place.setMinimumWidth(190)
        self.place.setToolTip("Place of the receiver, for distances and the centre of the map. "
                              "Empty: “Exact position” of tab 5. It stays in this computer.")
        self.capture = QtWidgets.QCheckBox("Capture")
        self.capture.setToolTip("Also save the samples next to the recording chosen at the top "
                                "(aircraft_DATE_TIME.bin, 480 MB per minute). Not remembered.")
        self.save = QtWidgets.QPushButton("Save paths …")
        self.save.setToolTip("The paths of all aircraft of this run as a KML file, for Google Earth "
                             "and similar programs")
        self.save.setEnabled(False)
        self.save.clicked.connect(self._save)
        self.tracks = modes.Tracks()
        self.compare = QtWidgets.QCheckBox("Compare online")
        self.compare.setChecked(s.value("aircraft/compare", "false") in ("true", True))
        self.compare.setToolTip(
            "Also shows the aircraft that the network adsb.lol knows but that are not received here "
            "(hollow), and how far our positions are from theirs. Live only, needs the place of "
            "the receiver and internet: once a minute a point rounded to 0.5° (about 55 km) is sent, "
            "nothing else. " + adsb.SOURCES["adsb.lol"]["credit"] + ".")
        self.compare.toggled.connect(self._compare)
        self.online = None
        self.ref = None
        self.button = QtWidgets.QPushButton("Start")
        self.button.clicked.connect(self.button_pressed)
        for name, w in (("Source", self.source), ("HackRF", self.serial), ("LNA", self.lna),
                        ("VGA", self.vga), ("", self.power), ("", self.capture), ("", self.compare), ("Place", self.place)):
            if name:
                top.addWidget(QtWidgets.QLabel(name))
            top.addWidget(w)
        top.addStretch(1)
        top.addWidget(self.save)
        top.addWidget(self.button)
        lay.addLayout(top)
        self.text = QtWidgets.QLabel(HINT)
        self.text.setWordWrap(True)
        self.text.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        lay.addWidget(self.text)
        split = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
        self.map = g._plot("", "east [km]", "north [km]")
        self.map.setAspectLocked(True)
        self.map.setRange(xRange=(-150, 150), yRange=(-150, 150), padding=0)
        split.addWidget(self.map)
        self.table = g._table(COLUMNS)
        self.table.itemSelectionChanged.connect(self._selected)
        split.addWidget(self.table)
        split.setSizes([700, 700])
        lay.addWidget(split, 1)
        self.chosen = None
        self._filling = False
        self._controls()
        self.source.currentIndexChanged.connect(self._controls)

    def _controls(self, *_):
        running = self.worker is not None
        self.source.setEnabled(not running)
        self.place.setEnabled(not running)
        for w in (self.serial, self.lna, self.vga, self.power, self.capture):
            w.setEnabled(not running and self.source.currentIndex() == 0)

    # ---- operation
    def button_pressed(self):
        if self.worker is not None:
            self.stop()
            return
        m, s = self.main, self.main.settings
        for k, v in (("source", self.source.currentIndex()), ("serial", self.serial.text().strip()),
                     ("lna", self.lna.value()), ("vga", self.vga.value()),
                     ("power", self.power.isChecked()), ("place", self.place.text().strip())):
            s.setValue("aircraft/" + k, v)
        try:
            ref = radar.parse_position(self.place.text() or m.pos_tab.exact.text())
            if self.source.currentIndex() == 0:
                serial = self._serial()
                par = modes.record_params(self.lna.value() // 8 * 8, self.vga.value() // 2 * 2,
                                          serial, self.power.isChecked())
                cap = str(m.suggest(time.strftime("aircraft_%Y%m%d_%H%M%S.bin"))) \
                    if self.capture.isChecked() else None
                source = live.HackRFSource(par, capture=cap)
                if cap:
                    m.log(f"  capture: {cap}")
                m.log("Aircraft with HackRF (receive only): " + " ".join(source.command))
            else:
                e = m.input()
                if e is None:
                    return
                fs = m.file_fs(e["file"]) or e["fs"]
                source = live.FileSource(e["file"], fs, e["format"], speed=1.0)
                m.log(f"Aircraft from a recording: {os.path.basename(e['file'])} ({fs / 1e6:g} MS/s)")
            self.ref = ref[:2] if ref else None
            rx = modes.Reception(source, self.ref)
            self.live = self.source.currentIndex() == 0
        except (ValueError, FileNotFoundError) as e:
            QtWidgets.QMessageBox.warning(self, "GNSS-Lab", str(e))
            return
        self.chosen = self.last = None
        self.tracks = modes.Tracks()
        self.save.setEnabled(False)
        self.worker = Worker(rx, self)
        self.worker.state.connect(self.show_state)
        self.worker.finished.connect(self._finished)
        self._compare()
        self.button.setText("Stop")
        self.text.setText("Running – waiting for aircraft …")
        self._controls()
        self.worker.start()

    def _compare(self, *_):
        """Starts or ends the online queries."""
        on = self.compare.isChecked()
        self.main.settings.setValue("aircraft/compare", on)
        if on and self.worker is not None and self.live and self.ref is None:
            self.main.log("Compare online: needs the place of the receiver (field “Place” or tab 5)")
        on = on and self.worker is not None and self.live and self.ref is not None
        if on and self.online is None:
            self.online = Online(self.ref)
            self.online.start()
        elif not on and self.online is not None:
            self.online.stop.set()
            self.online = None

    def _compared(self):
        """(comparison or None, line of text) for the newest data."""
        if self.online is None:
            return None, ""
        own = self.own_data()
        if self.online.data is None or own is None:
            return None, "<br>Online: " + (self.online.error or "waiting for the answer …")
        c = modes.compare(own, self.online.data, self.ref, time.time())
        text = f"<br>Online: {c['heard']} of {c['n']} aircraft above the horizon are received here"
        if c["offsets_km"]:
            text += f", positions differ by {np.median(c['offsets_km']):.1f} km (median)"
        return c, text + (f" · {self.online.error}" if self.online.error else "") + \
            f" <span style='color:{g._color('grey')}'>({adsb.SOURCES['adsb.lol']['credit']})</span>"

    def _serial(self):
        text, found = self.serial.text().strip(), hackrf.serials()
        if text:
            return hackrf.resolve_serial(text, found)
        live_tab = self.main.live_tab
        if live_tab.worker is not None and live_tab.source.currentIndex() == 0:
            raise ValueError("Tab 6 is using a HackRF: enter the last digits of the serial number of "
                             "the one for the aircraft (" + ", ".join("…" + x[-8:] for x in found) + ").")
        if len(found) > 1:
            raise ValueError("Several HackRFs are connected: enter the last digits of the serial number "
                             "(" + ", ".join("…" + x[-8:] for x in found) + ").")
        return found[0] if found else None

    def busy_serial(self):
        """The HackRF in use here, None if none is."""
        return self.worker.rx.serial if self.worker is not None and self.live else None

    def own_data(self):
        """For the guard of tab 6: the aircraft received now with the HackRF, else None."""
        return self.worker.rx.data if self.worker is not None and self.live else None

    def stop(self, wait=False):
        if self.worker is not None:
            self.worker.stop.set()
            if wait:
                self.worker.wait(8000)

    def _finished(self):
        self.worker = None
        self._compare()
        self.capture.setChecked(False)
        self.button.setText("Start")
        self._controls()

    def _guard_runs(self) -> bool:
        w = self.main.live_tab.worker
        return w is not None and w.rx.guard is not None and w.rx.own_aircraft is not None

    def _save(self):
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Save the paths", str(self.main.suggest(time.strftime("aircraft_%Y%m%d_%H%M%S.kml"))),
            "KML (*.kml)")
        if not path:
            return
        try:
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(self.tracks.kml())
        except OSError as e:
            QtWidgets.QMessageBox.warning(self, "GNSS-Lab", str(e))
            return
        self.main.log(f"Paths of {len(self.tracks)} aircraft saved: {path}")

    # ---- display
    def show_state(self, z: dict):
        if z.get("error"):
            self.main.log("ERROR: " + z["error"])
            self.text.setText(f"<b style='color:{g._color('red')}'>{z['error']}</b>")
        if "aircraft" not in z:
            return
        self.last = z
        if self.worker is not None:
            self.tracks.add(self.worker.rx.data)
            self.save.setEnabled(len(self.tracks) > 0)
        acs = z["aircraft"]
        grey = g._color("grey")
        n = z["good"] + z["unreadable"]
        z["compared"], online = self._compared()
        level = f"level {z['noise']:.0f} dBFS"
        if z["clipped"] > 0.001:
            level += (f", <span style='color:{g._color('red')}'>{100 * z['clipped']:.1f} % at full scale – "
                      "lower the gain</span>")
        if not z.get("error"):
            self.text.setText(
                f"<span style='font-size:13pt'><b>{len(acs)}</b> aircraft, "
                f"{sum('en' in a for a in acs)} with position</span> &nbsp; {z['rate']:.0f} messages/s"
                + (f", farthest {z['range_km']:.0f} km" if z["range_km"] else "")
                + (f"<br>GNSS of the aircraft: {z['gnss']}"
                   + (" – handed to the guard" if self.live and self._guard_runs() else "") if z["gnss"] else "") + online
                + f"<br><span style='color:{grey}'>{'finished after' if z['finished'] else 'running'} "
                f"{z['t']:.0f} s · {z['messages']} messages"
                + (f" ({100 * z['unreadable'] / n:.0f} % of the clear ones unreadable)" if n >= 50 else "")
                + f" · {level} · load {z['load']:.0f} % of a core"
                + (f" · lost {z['dropped_s']:.1f} s" if z["dropped_s"] else "") + "</span>")
        self._show_table(acs)
        self._show_map(z)

    def _show_table(self, acs):
        n = lambda v, f, unit="": "–" if v is None else f"{v:{f}}{unit}"      # noqa: E731
        acs = sorted(acs, key=lambda a: (a.get("distance") or (1e9,))[0])
        rows = []
        self._filling = True
        for a in acs:
            d = a.get("distance")
            state = "error" if a["emergency"] else "partial" if a["degraded"] else ""
            values = (a["flight"] or "–", a["hex"],
                      "ground" if a["ground"] else n(a["alt_ft"], ",.0f", " ft"),
                      n(a["gs_kt"], ".0f", " kt"), n(a["track"], "03.0f", "°"),
                      n(a["vert_rate"], "+.0f", " ft/min"), n(d and d[0], ".0f", " km"),
                      n(d and d[1], "03.0f", "°"),
                      (a["squawk"] or "–") + (f" {a['emergency']}" if a["emergency"] else ""),
                      f"{n(a['nic'], 'd')}/{n(a['nac_p'], 'd')}", n(a["level"], ".0f", " dB"),
                      str(a["messages"]), f"{a['age_s']:.0f} s")

            def make(it, state=state, address=a["hex"]):
                it.setTextAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
                it.setData(QtCore.Qt.UserRole, address)
                if state:
                    g._mark(it, state)
            rows.append([(t, state + a["hex"], make) for t in values])
        g._fill_changed(self.table, rows)
        k = next((i for i, a in enumerate(acs) if a["hex"] == self.chosen), None)
        self.table.clearSelection() if k is None else self.table.selectRow(k)
        self._filling = False

    def _selected(self):
        if self._filling:
            return
        it = self.table.selectedItems()
        self.chosen = it[0].data(QtCore.Qt.UserRole) if it else None
        if self.last:
            self._show_map(self.last)

    def _show_map(self, z):
        p, grey = self.map, g._color("grey")
        p.clear()
        w = np.linspace(0, 2 * np.pi, 181)
        for r in (50, 100, 200, 300, 400):
            p.plot(r * np.sin(w), r * np.cos(w), pen=pg.mkPen(grey, width=0.7, style=QtCore.Qt.DotLine))
            t = pg.TextItem(f"{r} km", color=grey, anchor=(0.5, 0.5))
            t.setPos(0, -r)
            p.addItem(t, ignoreBounds=True)
        if z["own_place"]:
            # farthest position heard in each direction, as sectors of 10°
            w = np.radians(np.arange(361))
            d = np.array(z["reach"])[np.arange(361) // 10 % 36]
            p.plot(d * np.sin(w), d * np.cos(w), pen=pg.mkPen("#4c9be8", width=1.2),
                   fillLevel=None)
            p.plot([0], [0], pen=None, symbol="+", symbolSize=14, symbolPen=pg.mkPen(grey, width=2))
        p.setTitle("Colour: height, orange low to violet high" + (
            " · blue line: reach so far" if z["own_place"] else " – place of the receiver unknown, centre: first aircraft"), size="10pt")
        for a in (z.get("compared") or {}).get("missing", ()):        # known online only
            e, n = adsb.east_north_km(a["lat"], a["lon"], *self.ref)
            p.plot([e], [n], pen=None, symbol=arrow(a["track"]), symbolSize=13, symbolBrush=None,
                   symbolPen=pg.mkPen(grey, width=1))
        for a in z["aircraft"]:
            if "en" not in a:
                continue
            c = altitude_color(0 if a["ground"] else a["alt_ft"])
            old = a["age_pos_s"] > 15
            on = a["hex"] == self.chosen
            if len(a["trail"]) > 1:
                e, n = zip(*a["trail"])
                p.plot(e, n, pen=pg.mkPen(c, width=3 if on else 1.3))
            if old:
                c = QtGui.QColor(c)
                c.setAlpha(90)
            p.plot([a["en"][0]], [a["en"][1]], pen=None, symbol=arrow(a["track"]),
                   symbolSize=24 if on else 17, symbolBrush=c,
                   symbolPen=pg.mkPen("#d62020", width=2) if a["degraded"] or a["emergency"] else None)
            t = pg.TextItem(a["flight"] or a["hex"], color=c, anchor=(-0.15, 0.5))
            t.setPos(*a["en"])
            p.addItem(t, ignoreBounds=True)
