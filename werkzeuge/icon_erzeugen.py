"""Erzeugt das GPS-Lab-Icon (PNG, ICO, ICNS) mit Qt – ohne externe Grafikdateien.

Aufruf:  python werkzeuge/icon_erzeugen.py
Ergebnis: gpslab/ressourcen/gpslab.png (+ .ico für Windows, .icns für macOS)
"""

import math
import sys
from pathlib import Path

from PySide6 import QtCore, QtGui, QtWidgets

ZIEL = Path(__file__).resolve().parent.parent / "gpslab" / "ressourcen"


def zeichne(groesse: int) -> QtGui.QImage:
    img = QtGui.QImage(groesse, groesse, QtGui.QImage.Format_ARGB32)
    img.fill(QtCore.Qt.transparent)
    s = groesse / 1024.0
    p = QtGui.QPainter(img)
    p.setRenderHint(QtGui.QPainter.Antialiasing)
    p.scale(s, s)

    # Hintergrund: abgerundetes Quadrat, Nachthimmel-Verlauf
    grad = QtGui.QLinearGradient(0, 0, 0, 1024)
    grad.setColorAt(0, QtGui.QColor("#0b2545"))
    grad.setColorAt(1, QtGui.QColor("#13315c"))
    p.setPen(QtCore.Qt.NoPen)
    p.setBrush(grad)
    kachel = QtGui.QPainterPath()
    kachel.addRoundedRect(QtCore.QRectF(40, 40, 944, 944), 200, 200)
    p.drawPath(kachel)
    p.setClipPath(kachel)   # alles Weitere bleibt innerhalb der Kachel

    # Erdkugel unten links mit Längen-/Breitenlinien
    erde = QtCore.QRectF(-260, 560, 900, 900)
    eg = QtGui.QRadialGradient(190, 1010, 450)
    eg.setColorAt(0, QtGui.QColor("#2a9d8f"))
    eg.setColorAt(1, QtGui.QColor("#1d6f66"))
    p.setBrush(eg)
    p.drawEllipse(erde)
    p.setBrush(QtCore.Qt.NoBrush)
    p.setPen(QtGui.QPen(QtGui.QColor(255, 255, 255, 70), 10))
    for dy in (0, 140, 280):
        p.drawEllipse(QtCore.QRectF(-260, 560 + dy, 900, 900 - 2 * dy))
    for dx in (0, 160, 320):
        p.drawEllipse(QtCore.QRectF(-260 + dx, 560, 900 - 2 * dx, 900))

    # Signalbögen vom Satelliten zur Erde
    p.setPen(QtGui.QPen(QtGui.QColor("#f4d35e"), 34, QtCore.Qt.SolidLine, QtCore.Qt.RoundCap))
    for r in (170, 290, 410):
        p.drawArc(QtCore.QRectF(700 - r, 300 - r, 2 * r, 2 * r), 200 * 16, 50 * 16)

    # Satellit oben rechts (um 45° gedreht)
    p.save()
    p.translate(700, 300)
    p.rotate(-45)
    p.setPen(QtGui.QPen(QtGui.QColor("#d9e2ec"), 8))
    p.setBrush(QtGui.QColor("#3e7cb1"))
    for sx in (-1, 1):  # Solarflügel
        p.drawRect(QtCore.QRectF(sx * 95 - (150 if sx < 0 else 0), -55, 150, 110))
        p.drawLine(QtCore.QPointF(sx * 95 + (-75 if sx < 0 else 75), -55),
                   QtCore.QPointF(sx * 95 + (-75 if sx < 0 else 75), 55))
    p.setBrush(QtGui.QColor("#e8eef3"))
    p.drawRoundedRect(QtCore.QRectF(-75, -85, 150, 170), 22, 22)
    p.setBrush(QtGui.QColor("#f4d35e"))
    p.setPen(QtCore.Qt.NoPen)
    p.drawEllipse(QtCore.QPointF(0, 0), 28, 28)
    p.restore()

    # Empfangspunkt auf der Erde
    p.setPen(QtCore.Qt.NoPen)
    p.setBrush(QtGui.QColor("#ee6c4d"))
    p.drawEllipse(QtCore.QPointF(330, 700), 46, 46)
    p.setBrush(QtGui.QColor("#ffffff"))
    p.drawEllipse(QtCore.QPointF(330, 700), 16, 16)
    p.end()
    return img


def main():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv)  # noqa: F841
    ZIEL.mkdir(parents=True, exist_ok=True)
    gross = zeichne(1024)
    gross.save(str(ZIEL / "gpslab.png"))
    # Windows-ICO (Qt-Bildformat-Plugin)
    if not zeichne(256).save(str(ZIEL / "gpslab.ico")):
        print("Hinweis: ICO konnte nicht geschrieben werden (Qt-Plugin fehlt).")
    # macOS-ICNS
    if not gross.save(str(ZIEL / "gpslab.icns")):
        print("Hinweis: ICNS konnte nicht geschrieben werden (Qt-Plugin fehlt).")
    for f in sorted(ZIEL.iterdir()):
        print(f"{f.name:20s} {f.stat().st_size:8d} Bytes")


if __name__ == "__main__":
    main()
