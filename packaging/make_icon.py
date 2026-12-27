"""Draw the application icon: icon.png (256 px) and icon.ico, next to this file,
icon_small.bmp for the pages of the Windows installer (on white, since a bitmap
has no transparency), and a copy of icon.png in the package for the window.

Run once, or after changing the drawing:  python packaging/make_icon.py
The result is committed; the build does not need this script.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QGuiApplication, QImage, QPainter, QPen, QPolygonF

HERE = Path(__file__).resolve().parent
SIZE = 256
SMALL = 138  # the picture at the top right of the installer pages, at 250 %


def ring(painter: QPainter, centre: QPointF, radius: float) -> list[QPointF]:
    points = [
        QPointF(
            centre.x() + radius * math.cos(math.radians(60 * k)),
            centre.y() + radius * 0.62 * math.sin(math.radians(60 * k)),
        )
        for k in range(6)
    ]
    painter.drawPolygon(QPolygonF(points))
    return points


def main() -> int:
    app = QGuiApplication.instance() or QGuiApplication(sys.argv)
    image = QImage(SIZE, SIZE, QImage.Format.Format_ARGB32)
    image.fill(Qt.GlobalColor.transparent)
    painter = QPainter(image)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    painter.setPen(Qt.PenStyle.NoPen)
    painter.setBrush(QColor("#1f5f8b"))
    painter.drawRoundedRect(QRectF(8, 8, SIZE - 16, SIZE - 16), 44, 44)
    # two sugar rings joined through an oxygen: a disaccharide repeat
    pen = QPen(QColor("white"), 11)
    pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
    pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    painter.setPen(pen)
    painter.setBrush(Qt.BrushStyle.NoBrush)
    left = ring(painter, QPointF(84, 104), 46)
    right = ring(painter, QPointF(172, 152), 46)
    bridge = QPointF(128, 128)
    painter.drawLine(left[0], bridge)
    painter.drawLine(bridge, right[3])
    painter.setPen(Qt.PenStyle.NoPen)
    painter.setBrush(QColor("#e4572e"))
    for point in (bridge, left[5], right[5]):
        painter.drawEllipse(point, 11, 11)
    painter.end()
    small = QImage(SMALL, SMALL, QImage.Format.Format_RGB32)
    small.fill(Qt.GlobalColor.white)
    painter = QPainter(small)
    painter.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform)
    painter.drawImage(QRectF(0, 0, SMALL, SMALL), image)
    painter.end()
    written = (
        (image, HERE / "icon.png"),
        (image, HERE / "icon.ico"),
        (image, HERE.parent / "src" / "polysacc" / "gui" / "icon.png"),
        (small, HERE / "icon_small.bmp"),
    )
    for picture, path in written:
        if not picture.save(str(path)):
            raise SystemExit(f"{path.name} could not be written")
    del app
    return 0


if __name__ == "__main__":
    sys.exit(main())
