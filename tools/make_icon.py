"""Generates the GNSS-Lab icon (PNG, ICO, ICNS) with Qt – without external image files.

Usage:   python tools/make_icon.py
Result:  gnsslab/resources/gnsslab.png (+ .ico for Windows, .icns for macOS)
"""

import math
import sys
from pathlib import Path

from PySide6 import QtCore, QtGui, QtWidgets

TARGET = Path(__file__).resolve().parent.parent / "gnsslab" / "resources"


def draw(size: int) -> QtGui.QImage:
    img = QtGui.QImage(size, size, QtGui.QImage.Format_ARGB32)
    img.fill(QtCore.Qt.transparent)
    s = size / 1024.0
    p = QtGui.QPainter(img)
    p.setRenderHint(QtGui.QPainter.Antialiasing)
    p.scale(s, s)

    # background: rounded square, night-sky gradient
    grad = QtGui.QLinearGradient(0, 0, 0, 1024)
    grad.setColorAt(0, QtGui.QColor("#0b2545"))
    grad.setColorAt(1, QtGui.QColor("#13315c"))
    p.setPen(QtCore.Qt.NoPen)
    p.setBrush(grad)
    tile = QtGui.QPainterPath()
    tile.addRoundedRect(QtCore.QRectF(40, 40, 944, 944), 200, 200)
    p.drawPath(tile)
    p.setClipPath(tile)   # everything else stays inside the tile

    # globe at the bottom left with meridians/parallels
    earth = QtCore.QRectF(-260, 560, 900, 900)
    eg = QtGui.QRadialGradient(190, 1010, 450)
    eg.setColorAt(0, QtGui.QColor("#2a9d8f"))
    eg.setColorAt(1, QtGui.QColor("#1d6f66"))
    p.setBrush(eg)
    p.drawEllipse(earth)
    p.setBrush(QtCore.Qt.NoBrush)
    p.setPen(QtGui.QPen(QtGui.QColor(255, 255, 255, 70), 10))
    for dy in (0, 140, 280):
        p.drawEllipse(QtCore.QRectF(-260, 560 + dy, 900, 900 - 2 * dy))
    for dx in (0, 160, 320):
        p.drawEllipse(QtCore.QRectF(-260 + dx, 560, 900 - 2 * dx, 900))

    # signal arcs from the satellite to the Earth
    p.setPen(QtGui.QPen(QtGui.QColor("#f4d35e"), 34, QtCore.Qt.SolidLine, QtCore.Qt.RoundCap))
    for r in (170, 290, 410):
        p.drawArc(QtCore.QRectF(700 - r, 300 - r, 2 * r, 2 * r), 200 * 16, 50 * 16)

    # satellite at the top right (rotated by 45°)
    p.save()
    p.translate(700, 300)
    p.rotate(-45)
    p.setPen(QtGui.QPen(QtGui.QColor("#d9e2ec"), 8))
    p.setBrush(QtGui.QColor("#3e7cb1"))
    for sx in (-1, 1):  # solar panels
        p.drawRect(QtCore.QRectF(sx * 95 - (150 if sx < 0 else 0), -55, 150, 110))
        p.drawLine(QtCore.QPointF(sx * 95 + (-75 if sx < 0 else 75), -55),
                   QtCore.QPointF(sx * 95 + (-75 if sx < 0 else 75), 55))
    p.setBrush(QtGui.QColor("#e8eef3"))
    p.drawRoundedRect(QtCore.QRectF(-75, -85, 150, 170), 22, 22)
    p.setBrush(QtGui.QColor("#f4d35e"))
    p.setPen(QtCore.Qt.NoPen)
    p.drawEllipse(QtCore.QPointF(0, 0), 28, 28)
    p.restore()

    # receiver point on the Earth
    p.setPen(QtCore.Qt.NoPen)
    p.setBrush(QtGui.QColor("#ee6c4d"))
    p.drawEllipse(QtCore.QPointF(330, 700), 46, 46)
    p.setBrush(QtGui.QColor("#ffffff"))
    p.drawEllipse(QtCore.QPointF(330, 700), 16, 16)
    p.end()
    return img


def main():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv)  # noqa: F841
    TARGET.mkdir(parents=True, exist_ok=True)
    large = draw(1024)
    large.save(str(TARGET / "gnsslab.png"))
    # Windows ICO (Qt image format plugin)
    if not draw(256).save(str(TARGET / "gnsslab.ico")):
        print("Note: ICO could not be written (Qt plugin missing).")
    # macOS ICNS
    if not large.save(str(TARGET / "gnsslab.icns")):
        print("Note: ICNS could not be written (Qt plugin missing).")
    for f in sorted(TARGET.iterdir()):
        print(f"{f.name:20s} {f.stat().st_size:8d} bytes")


if __name__ == "__main__":
    main()
