"""Screenshots of all tabs of the user interface for the manual.

Runs the GUI invisibly (offscreen) on a synthetic recording and saves one PNG
per tab. Usage:

    gnsslab synth demo.bin --locator JO31jf --duration 45 --count 8 --seed 2
    python tools/manual_screenshots.py demo.bin OUTDIR

The recording is synthetic and exists only as a file – it is never transmitted.
"""

import os
import sys
import tempfile
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("QT_SCALE_FACTOR", "2")      # sharp images in the PDF

from PySide6 import QtCore, QtGui, QtWidgets  # noqa: E402

TABS = ("recording", "search", "tracking", "navigation", "position", "live", "aircraft", "sky")


def _wait(app, w, max_s=900):
    t = time.time()
    while w.workers and time.time() - t < max_s:
        app.processEvents()
        time.sleep(0.02)
    for _ in range(20):
        app.processEvents()


def main(path: str, out: str) -> None:
    from gnsslab import geoid
    from gnsslab import position as po
    from gnsslab.gui import MainWindow
    os.makedirs(out, exist_ok=True)
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    ini = os.path.join(tempfile.mkdtemp(), "manual.ini")
    w = MainWindow(QtCore.QSettings(ini, QtCore.QSettings.IniFormat))
    w.resize(1400, 950)
    w.show()
    w.file.setText(path)
    w.file_changed()

    def shot(i: int, what: str = "") -> None:
        w.tabs.setCurrentIndex(i)
        # a neutral name in the file field instead of the temporary path
        w.file.blockSignals(True)
        w.file.setText("~/recordings/" + os.path.basename(path))
        w.file.blockSignals(False)
        log = w.log_view.toPlainText()
        if path in log:
            w.log_view.setPlainText(log.replace(path, "~/recordings/" + os.path.basename(path)))
            w.log_view.moveCursor(QtGui.QTextCursor.MoveOperation.End)
        for _ in range(30):
            app.processEvents()
            time.sleep(0.01)
        name = os.path.join(out, f"tab{i + 1}_{TABS[i]}{what}.png")
        w.grab().save(name)
        print("saved", name)
        w.file.blockSignals(True)
        w.file.setText(path)
        w.file.blockSignals(False)

    w.record_tab.start()
    _wait(app, w)
    shot(0)
    w.acq_tab.start()
    _wait(app, w)
    shot(1)
    w.track_tab.start()
    _wait(app, w)
    shot(2)
    w.nav_tab.start()
    _wait(app, w)
    if w.nav_tab.tab.rowCount():
        w.nav_tab.tab.selectRow(0)
    shot(3)
    # the synthetic receiver stands in the centre of the locator square, 75 m above the
    # ellipsoid: radar view against it, height entered above sea level
    f = po.maidenhead_square("JO31jf")
    level = geoid.above_sea_level(f["lat"], f["lon"], 75.0)
    w.pos_tab.exact.setText(f"{f['lat']:.4f}, {f['lon']:.4f}, {level:.0f}")
    w.pos_tab.views.setCurrentIndex(1)
    w.pos_tab.start()
    _wait(app, w)
    shot(4)
    lt = w.live_tab
    lt.source.setCurrentIndex(2)          # replay of the file
    lt.start()
    t = time.time()
    while lt.worker is not None and time.time() - t < 900:
        app.processEvents()
        time.sleep(0.02)
    for _ in range(30):
        app.processEvents()
    shot(5)
    shot(3, "_live")                      # live page of tab 4
    sky(w)
    shot(7)
    w.close()


def sky(w) -> None:
    """Tab 8 for GLONASS at a window to the west, with the almanacs kept on this computer."""
    w.pos_tab.reference.setText("JO31jf")
    t = w.sky_tab
    t.systems.setCurrentIndex(4)
    t.az0.setValue(180)
    t.az1.setValue(360)
    t.calculate()


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
