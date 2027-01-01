"""The plan of a system: its components as rectangles in the box, seen along
x, y or z, which can be dragged to where they should be.

Each component is drawn as the box around its atoms. A pinned component is
moved with the mouse; the distances to its neighbours are written between the
rectangles while it moves. Nothing here knows what a component is made of:
the window gives the rectangles and takes the new places.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import (
    QColor,
    QContextMenuEvent,
    QFont,
    QMouseEvent,
    QPainter,
    QPaintEvent,
    QPen,
)
from PySide6.QtWidgets import QComboBox, QHBoxLayout, QLabel, QVBoxLayout, QWidget

from polysacc.gui import units

AXES = "xyz"
# the colours of the 3D view's colouring by component, in the same order
COLOURS = (
    (31, 119, 180), (255, 127, 14), (44, 160, 44), (214, 39, 40), (148, 103, 189),
    (140, 86, 75), (227, 119, 194), (188, 189, 34), (23, 190, 207), (127, 127, 127),
)  # fmt: skip
PROBLEM = QColor(200, 30, 30)
MARGIN = 46.0  # pixels around the drawing, for the labels of the axes
# a drag shorter than this (in A) is a click, not a move
SMALLEST_MOVE = 0.05


@dataclass(frozen=True)
class Block:
    """One component in the plan: the box around its atoms, in A."""

    name: str
    low: tuple[float, float, float]
    high: tuple[float, float, float]
    pinned: bool = True  # placed at random otherwise: shown, not moved
    # directions in which it cannot be moved (it is periodic there)
    locked: tuple[bool, bool, bool] = (False, False, False)
    number: int = 0  # its place among the components, for the colour
    flagged: bool = False  # a problem names it
    note: str = ""  # written under the name, for example "4 placed at random"

    def centre(self) -> tuple[float, float, float]:
        return tuple((a + b) / 2.0 for a, b in zip(self.low, self.high))  # type: ignore[return-value]

    def moved(self, shift: tuple[float, float, float]) -> Block:
        return Block(
            self.name,
            tuple(v + s for v, s in zip(self.low, shift)),  # type: ignore[arg-type]
            tuple(v + s for v, s in zip(self.high, shift)),  # type: ignore[arg-type]
            self.pinned, self.locked, self.number, self.flagged, self.note,
        )  # fmt: skip


@dataclass(frozen=True)
class Gap:
    """The free distance between two neighbours along one direction."""

    axis: int
    first: str
    second: str
    distance: float
    start: float  # where the gap begins along the axis
    wraps: bool = False  # through the boundary of the box


def gaps(blocks: list[Block], box: tuple[float, float, float] | None, axis: int) -> list[Gap]:
    """The gaps between pinned components that follow each other along
    ``axis``, and the one through the box boundary from the last to the first."""
    line = sorted((b for b in blocks if b.pinned), key=lambda b: b.low[axis])
    found = []
    for first, second in itertools.pairwise(line):
        distance = second.low[axis] - first.high[axis]
        if distance > 0.0:
            found.append(Gap(axis, first.name, second.name, distance, first.high[axis]))
    if box is not None and len(line) > 1:
        top = max(b.high[axis] for b in line)
        distance = box[axis] - (top - line[0].low[axis])
        last = max(line, key=lambda b: b.high[axis])
        if distance > 0.0 and not all(b.locked[axis] for b in line):
            found.append(Gap(axis, last.name, line[0].name, distance, top, wraps=True))
    return found


class Plan(QWidget):
    """The drawing itself."""

    picked = Signal(str)  # a component was clicked
    placed = Signal(str, object)  # a component was dragged: its name, {axis: centre}
    asked = Signal(str, object)  # a right click: the name under it (or ""), where on the screen

    def __init__(self) -> None:
        super().__init__()
        self.blocks: list[Block] = []
        self.box: tuple[float, float, float] | None = None
        self.selected: str | None = None
        self.look = "y"
        self._drag: tuple[str, QPointF] | None = None
        self._shift = (0.0, 0.0, 0.0)
        self.setMinimumSize(260, 220)
        self.setMouseTracking(True)
        units.on_change(self._unit_changed)

    def _unit_changed(self) -> None:
        self.update()  # the lengths are written in the unit shown

    # --------------------------------------------------------------- the data
    def set_blocks(self, blocks: list[Block], box: tuple[float, float, float] | None) -> None:
        self.blocks, self.box = list(blocks), box
        self._drag, self._shift = None, (0.0, 0.0, 0.0)
        self.update()

    def set_selected(self, name: str | None) -> None:
        self.selected = name
        self.update()

    def set_look(self, axis: str) -> None:
        self.look = axis
        self._drag, self._shift = None, (0.0, 0.0, 0.0)
        self.update()

    def plane(self) -> tuple[int, int]:
        """The directions drawn to the right and upwards."""
        return {"x": (1, 2), "y": (0, 2), "z": (0, 1)}[self.look]

    def block(self, name: str) -> Block | None:
        return next((b for b in self.blocks if b.name == name), None)

    def shown(self) -> list[Block]:
        """The components where they are drawn: the dragged one is shifted."""
        if self._drag is None:
            return self.blocks
        return [b.moved(self._shift) if b.name == self._drag[0] else b for b in self.blocks]

    # ------------------------------------------------------- A and the pixels
    def _frame(self) -> tuple[float, float, float, float]:
        """What is drawn, in A: the box and everything that sticks out of it."""
        h, v = self.plane()
        lows = [(b.low[h], b.low[v]) for b in self.blocks]
        highs = [(b.high[h], b.high[v]) for b in self.blocks]
        if self.box is not None:
            lows.append((0.0, 0.0))
            highs.append((self.box[h], self.box[v]))
        if not lows:
            return 0.0, 0.0, 1.0, 1.0
        left, bottom = min(p[0] for p in lows), min(p[1] for p in lows)
        right, top = max(p[0] for p in highs), max(p[1] for p in highs)
        return left, bottom, max(right - left, 1e-6), max(top - bottom, 1e-6)

    def scale(self) -> float:
        """Pixels for one A."""
        _, _, width, height = self._frame()
        room_w = max(self.width() - 2 * MARGIN, 10.0)
        room_h = max(self.height() - 2 * MARGIN, 10.0)
        return min(room_w / width, room_h / height)

    def _point(self, across: float, up: float) -> QPointF:
        left, bottom, width, height = self._frame()
        scale = self.scale()
        x0 = (self.width() - width * scale) / 2.0
        y0 = (self.height() + height * scale) / 2.0
        return QPointF(x0 + (across - left) * scale, y0 - (up - bottom) * scale)

    def rectangle(self, block: Block) -> QRectF:
        h, v = self.plane()
        return QRectF(
            self._point(block.low[h], block.high[v]), self._point(block.high[h], block.low[v])
        )

    def at(self, position: QPointF) -> Block | None:
        """The pinned component under a point: the selected one first, then the smallest."""
        under = [b for b in self.blocks if b.pinned and self.rectangle(b).contains(position)]
        if not under:
            return None
        chosen = [b for b in under if b.name == self.selected]
        return (chosen or sorted(under, key=lambda b: self.rectangle(b).width()))[0]

    # ------------------------------------------------------------- the mouse
    def drag(self, name: str, across: float, up: float) -> None:
        """Move a pinned component by a distance in A in the plane of the
        drawing (what a drag with the mouse does)."""
        block = self.block(name)
        if block is None or not block.pinned:
            return
        h, v = self.plane()
        shift = [0.0, 0.0, 0.0]
        for axis, distance in ((h, across), (v, up)):
            if not block.locked[axis]:
                shift[axis] = distance
        if max(abs(s) for s in shift) < SMALLEST_MOVE:
            return
        centre = block.centre()
        self.placed.emit(
            name, {AXES[k]: round(centre[k] + shift[k], 2) for k in (h, v) if not block.locked[k]}
        )

    def _shift_for(self, position: QPointF) -> tuple[float, float, float]:
        assert self._drag is not None
        block = self.block(self._drag[0])
        h, v = self.plane()
        scale = self.scale()
        shift = [0.0, 0.0, 0.0]
        if block is not None:
            moved = position - self._drag[1]
            for axis, distance in ((h, moved.x() / scale), (v, -moved.y() / scale)):
                if not block.locked[axis]:
                    shift[axis] = distance
        return shift[0], shift[1], shift[2]

    def mousePressEvent(self, event: QMouseEvent) -> None:
        block = self.at(event.position())
        if event.button() == Qt.MouseButton.LeftButton and block is not None:
            self.picked.emit(block.name)
            self.selected = block.name
            self._drag, self._shift = (block.name, event.position()), (0.0, 0.0, 0.0)
            self.update()

    def contextMenuEvent(self, event: QContextMenuEvent) -> None:
        """A right click: on a component its menu is asked for, elsewhere
        that of the list (the name is empty)."""
        block = self.at(QPointF(event.pos()))
        self.asked.emit("" if block is None else block.name, event.globalPos())

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        if self._drag is not None:
            self._shift = self._shift_for(event.position())
            self.update()
        else:
            movable = self.at(event.position()) is not None
            self.setCursor(Qt.CursorShape.OpenHandCursor if movable else Qt.CursorShape.ArrowCursor)

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        if self._drag is None:
            return
        name, shift = self._drag[0], self._shift_for(event.position())
        h, v = self.plane()
        self._drag = None
        self.drag(name, shift[h], shift[v])
        self.update()

    # ------------------------------------------------------------ the drawing
    def paintEvent(self, event: QPaintEvent) -> None:
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        text = self.palette().text().color()
        painter.fillRect(self.rect(), self.palette().base())
        h, v = self.plane()
        if not self.blocks and self.box is None:
            painter.setPen(text)
            painter.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter, "No component to show yet")
            return
        small = QFont(self.font())
        small.setPointSizeF(max(self.font().pointSizeF() - 1.0, 6.0))
        if self.box is not None:
            frame = QRectF(self._point(0.0, self.box[v]), self._point(self.box[h], 0.0))
            painter.setPen(QPen(text, 1.2))
            painter.drawRect(frame)
            painter.setFont(small)
            # the lengths of the box, clear of components that reach over its edge
            drawn = [self.rectangle(block) for block in self.shown()]
            left = min([frame.left(), *(r.left() for r in drawn)])
            bottom = max([frame.bottom(), *(r.bottom() for r in drawn)])
            painter.drawText(
                QRectF(frame.left(), bottom + 4, frame.width(), 16),
                Qt.AlignmentFlag.AlignCenter,
                f"{AXES[h]}: {units.text(self.box[h], 1)}",
            )
            painter.save()
            painter.translate(left - 8, frame.center().y())
            painter.rotate(-90)
            painter.drawText(
                QRectF(-frame.height() / 2, -14, frame.height(), 14),
                Qt.AlignmentFlag.AlignCenter,
                f"{AXES[v]}: {units.text(self.box[v], 1)}",
            )
            painter.restore()
        blocks = self.shown()
        for block in sorted(blocks, key=lambda b: b.name == self.selected):
            colour = QColor(*COLOURS[block.number % len(COLOURS)])
            fill = QColor(colour)
            fill.setAlpha(70 if block.pinned else 25)
            edge = QPen(PROBLEM if block.flagged else colour, 1.5)
            if block.name == self.selected:
                edge.setWidthF(3.0)
            if not block.pinned:
                edge.setStyle(Qt.PenStyle.DashLine)
            rectangle = self.rectangle(block)
            painter.setPen(edge)
            painter.setBrush(fill)
            painter.drawRect(rectangle)
            painter.setPen(text)
            painter.setFont(self.font())
            label = block.name + (f"\n{block.note}" if block.note else "")
            painter.drawText(rectangle, Qt.AlignmentFlag.AlignCenter, label)
        painter.setFont(small)
        painter.setBrush(Qt.BrushStyle.NoBrush)
        for axis in (h, v):
            for gap in gaps(blocks, self.box, axis):
                self._draw_gap(painter, gap, blocks, text)
        painter.end()

    def _draw_gap(self, painter: QPainter, gap: Gap, blocks: list[Block], colour: QColor) -> None:
        """A line across the gap with its length; for the gap through the box
        boundary only the length, at the edge."""
        h, v = self.plane()
        other = v if gap.axis == h else h
        first = next(b for b in blocks if b.name == gap.first)
        second = next(b for b in blocks if b.name == gap.second)
        # where the two overlap in the other direction, or between them
        # off the middle, where the names of the components are written
        low = max(first.low[other], second.low[other])
        high = min(first.high[other], second.high[other])
        middle = low + 0.82 * (high - low)
        label = units.text(gap.distance, 1)
        painter.setPen(QPen(colour, 1.0, Qt.PenStyle.DotLine))
        if gap.wraps:
            label += " through the box boundary"
            place = (gap.start, middle) if gap.axis == h else (middle, gap.start)
            point = self._point(*place)
            self._label(painter, QRectF(point.x() - 110, point.y() - 20, 220, 16), label)
            return
        end = gap.start + gap.distance
        if gap.axis == h:
            a, b = self._point(gap.start, middle), self._point(end, middle)
        else:
            a, b = self._point(middle, gap.start), self._point(middle, end)
        painter.drawLine(a, b)
        centre = (a + b) / 2.0
        # beside an upright line, over a level one
        aside = 34.0 if gap.axis == v else 0.0
        self._label(painter, QRectF(centre.x() - 60 + aside, centre.y() - 8, 120, 16), label)

    def _label(self, painter: QPainter, where: QRectF, label: str) -> None:
        """A length, on a ground of its own so that it reads over what is drawn."""
        size = painter.fontMetrics().boundingRect(label)
        ground = QRectF(0.0, 0.0, size.width() + 8.0, size.height() + 2.0)
        ground.moveCenter(where.center())
        painter.fillRect(ground, self.palette().base())
        painter.drawText(where, Qt.AlignmentFlag.AlignCenter, label)


class LayoutView(QWidget):
    """The plan with the choice of the direction to look along."""

    picked = Signal(str)
    placed = Signal(str, object)
    # a right click: the name of the component under it (or "") and where on the screen
    asked = Signal(str, object)

    def __init__(self) -> None:
        super().__init__()
        self.plan = Plan()
        self.look = QComboBox()
        for axis, plane in (
            ("y", "x across, z up"),
            ("x", "y across, z up"),
            ("z", "x across, y up"),
        ):
            self.look.addItem(f"along {axis}  ({plane})", axis)
        self.hint = QLabel(
            "Drag a pinned component to move it; the distances to its neighbours are shown. "
            "A component cannot be moved along a direction in which it is periodic. "
            "Components placed at random are drawn with a broken line."
        )
        self.hint.setWordWrap(True)
        top = QHBoxLayout()
        top.addWidget(QLabel("Look"))
        top.addWidget(self.look)
        top.addStretch(1)
        column = QVBoxLayout(self)
        column.addLayout(top)
        column.addWidget(self.plan, 1)
        column.addWidget(self.hint)
        self.look.currentIndexChanged.connect(lambda _: self.plan.set_look(self.look.currentData()))
        self.plan.picked.connect(self.picked)
        self.plan.placed.connect(self.placed)
        self.plan.asked.connect(self.asked)

    def set_blocks(self, blocks: list[Block], box: tuple[float, float, float] | None) -> None:
        self.plan.set_blocks(blocks, box)

    def set_selected(self, name: str | None) -> None:
        self.plan.set_selected(name)
