"""The tab Figure: pictures of the structure for a paper, a poster or a slide.

The tab holds one figure (``polysacc.recipe.Figure``, the same description
``polysacc figure`` draws) and shows it exactly as the file will be. Every
control changes that description; the drawing itself is done by
``polysacc.draw``.
"""

from __future__ import annotations

import os
from collections.abc import Callable
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np
from PySide6.QtCore import QPoint, Qt, QTimer, Signal
from PySide6.QtGui import QColor, QImage, QMouseEvent, QPixmap, QResizeEvent, QWheelEvent
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QColorDialog,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QLineEdit,
    QListWidget,
    QPlainTextEdit,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QSpinBox,
    QSplitter,
    QTabWidget,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from polysacc.draw import Previewer, draw_figure, format_of, write_geometry, write_movie
from polysacc.draw.camera import View, camera_of
from polysacc.recipe import (
    FORMATS,
    GEOMETRY_FORMATS,
    PRESETS,
    SCHEMES,
    STYLES,
    Figure,
    RecipeError,
    add_exposure,
    figure_from_text,
    format_figure,
    load_figure,
    load_source,
    needs_exposure,
    parse_figure,
    save_figure,
    with_changes,
)

CORNERS = ("lower_left", "lower_right", "upper_left", "upper_right")
IMAGE_FILTERS = {
    "png": "PNG image (*.png)",
    "jpeg": "JPEG image (*.jpg *.jpeg)",
    "tiff": "TIFF image (*.tif *.tiff)",
    "pdf": "PDF, vector (*.pdf)",
    "svg": "SVG, vector (*.svg)",
    "eps": "EPS, vector (*.eps)",
}
ENDINGS = {"png": ".png", "jpeg": ".jpg", "tiff": ".tif", "pdf": ".pdf", "svg": ".svg",
           "eps": ".eps"}  # fmt: skip
TURN = 15.0  # degrees of one press of a turn button


def _words(text: str) -> list[str]:
    return [word for word in text.replace(",", " ").split() if word]


class Canvas(QLabel):
    """Shows the picture. Dragging turns the model, dragging with Shift (or
    the middle button) moves it, the wheel changes its size."""

    turned = Signal(float, float)  # pixels to the right and downwards
    moved = Signal(float, float)
    zoomed = Signal(float)
    resized = Signal()

    def __init__(self) -> None:
        super().__init__()
        self.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.setMinimumSize(240, 180)
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Ignored)
        self.setStyleSheet("background: #8a8a8a;")
        self.setToolTip(
            "Drag: turn the model. Shift and drag (or the middle button): move it. "
            "Wheel: larger or smaller."
        )
        self._last: QPoint | None = None

    def mousePressEvent(self, event: QMouseEvent) -> None:
        self._last = event.position().toPoint()

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        if self._last is None:
            return
        now = event.position().toPoint()
        dx, dy = now.x() - self._last.x(), now.y() - self._last.y()
        self._last = now
        move = bool(event.modifiers() & Qt.KeyboardModifier.ShiftModifier) or bool(
            event.buttons() & Qt.MouseButton.MiddleButton
        )
        (self.moved if move else self.turned).emit(float(dx), float(dy))

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        self._last = None

    def wheelEvent(self, event: QWheelEvent) -> None:
        self.zoomed.emit(1.1 if event.angleDelta().y() > 0 else 1.0 / 1.1)
        event.accept()

    def resizeEvent(self, event: QResizeEvent) -> None:
        super().resizeEvent(event)
        self.resized.emit()


class FigureView(QWidget):
    """The tab. ``camera_source`` gives the view of the 3D tab (or None)."""

    changed = Signal()  # the figure is another one
    wrote = Signal(str)  # a line for the log

    def __init__(self, camera_source: Callable[[], View | None] | None = None) -> None:
        super().__init__()
        self.figure = Figure()
        self.path: Path | None = None  # the figure file
        self.recipe_path: Callable[[], Path | None] = lambda: None
        self.scene: Any = None  # the structure of the form
        self.system: Any = None
        self.own_scene: Any = None  # the structure of the source of an opened figure
        self.own_base: Path | None = None
        self._refused: str | None = None
        self.views: list[View] = []
        self.image: Any = None  # the last picture (PIL)
        self.notes: list[str] = []
        self._camera_source = camera_source
        self._drawer = Previewer()
        self._filling = False
        self._fields: list[tuple[str, Callable[[Any], None], str]] = []
        self._stale = True
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(200)
        self._timer.timeout.connect(self.refresh)

        self.canvas = Canvas()
        self.canvas.turned.connect(self._dragged)
        self.canvas.moved.connect(self._pushed)
        self.canvas.zoomed.connect(self.zoom)
        self.canvas.resized.connect(self.schedule)
        self.message = QLabel()
        self.message.setWordWrap(True)
        self.message.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.source_label = QLabel()
        # a long file name is cut short, not allowed to squeeze the pages
        self.source_label.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        bar = QHBoxLayout()
        for text, tip, slot in (
            ("Open figure...", "Read a figure file", self._open),
            ("Save figure...", "Write this figure as a file for 'polysacc figure'", self._save),
            ("Save image...", "Write the picture: PNG, JPEG, TIFF, PDF, SVG or EPS",
             self._save_image),
        ):  # fmt: skip
            button = QPushButton(text)
            button.setToolTip(tip)
            button.clicked.connect(slot)
            bar.addWidget(button)
        self.form_button = QPushButton("Draw the structure of the form")
        self.form_button.setToolTip("Leave the structure of the opened figure file")
        self.form_button.clicked.connect(self.use_form)
        self.form_button.hide()
        bar.addWidget(self.form_button)
        bar.addWidget(self.source_label, 1)

        left = QWidget()
        column = QVBoxLayout(left)
        column.setContentsMargins(0, 0, 0, 0)
        column.addLayout(bar)
        column.addWidget(self.canvas, 1)
        column.addWidget(self.message)

        self.sides = QTabWidget()
        for title, build in (
            ("Layers", self._layers_page),
            ("View", self._view_page),
            ("Look", self._look_page),
            ("Notes", self._notes_page),
            ("Image", self._image_page),
        ):
            scroll = QScrollArea()
            scroll.setWidgetResizable(True)
            scroll.setWidget(build())
            self.sides.addTab(scroll, title)
        self.sides.addTab(self._text_page(), "Text")

        splitter = QSplitter(Qt.Orientation.Horizontal)
        splitter.addWidget(left)
        splitter.addWidget(self.sides)
        splitter.setStretchFactor(0, 1)
        splitter.setStretchFactor(1, 0)
        splitter.setSizes([640, 470])
        outer = QVBoxLayout(self)
        outer.setContentsMargins(4, 4, 4, 4)
        outer.addWidget(splitter)
        self._fill()

    # ------------------------------------------------------------- controls
    def _value(self, place: str, layer: bool = False) -> Any:
        if layer:
            if not 0 <= self.layer_list.currentRow() < len(self.figure.layers):
                return None
            node: Any = self.figure.layers[self.layer_list.currentRow()].model_dump(mode="json")
        else:
            node = self.figure.model_dump(mode="json")
        for part in place.split("."):
            if not isinstance(node, dict):
                return None
            node = node.get(part)
        return node

    def _register(self, place: str, show: Callable[[Any], None], scope: str) -> None:
        self._fields.append((place, show, scope))

    def _changed(self, place: str, value: Any, scope: str) -> None:
        if self._filling:
            return
        if scope == "layer":
            self._edit_layer(place, value)
        else:
            self.edit(place, value)

    def _choice(self, place: str, values: tuple[str, ...], scope: str = "figure",
                none: str | None = None, editable: bool = False) -> QComboBox:  # fmt: skip
        """A box of choices; ``none`` is the entry that stands for no value."""
        box = QComboBox()
        box.setEditable(editable)
        if editable:  # what is typed is a value, not a new entry of the list
            box.setInsertPolicy(QComboBox.InsertPolicy.NoInsert)
        last: list[Any] = [None]
        if none is not None:
            box.addItem(none)
        box.addItems(list(values))

        def show(value: Any) -> None:
            last[0] = None if value is None else str(value)
            text = none if value is None else str(value)
            index = box.findText(text or "")
            if index >= 0:
                box.setCurrentIndex(index)
            elif editable:
                box.setEditText(text or "")

        def read() -> None:
            text = box.currentText().strip()
            value = None if text == none or text == "" else text
            if value != last[0]:
                self._changed(place, value, scope)

        typed = box.lineEdit()
        if editable and typed is not None:
            typed.editingFinished.connect(read)
            box.activated.connect(lambda _index: read())
        else:
            box.currentIndexChanged.connect(lambda _index: read())
        self._register(place, show, scope)
        return box

    def _check(self, place: str, text: str, scope: str = "figure") -> QCheckBox:
        box = QCheckBox(text)
        box.toggled.connect(lambda on: self._changed(place, bool(on), scope))
        self._register(place, lambda value: box.setChecked(bool(value)), scope)
        return box

    def _switch(self, place: str, text: str, scope: str = "figure",
                on: Any = None) -> QCheckBox:  # fmt: skip
        """A part of the figure that is there or not (None)."""
        box = QCheckBox(text)
        start = {} if on is None else on
        box.toggled.connect(lambda checked: self._changed(place, start if checked else None, scope))
        self._register(place, lambda value: box.setChecked(value is not None), scope)
        return box

    def _number(self, place: str, low: float, high: float, step: float = 0.1, decimals: int = 2,
                scope: str = "figure", zero_is_none: str | None = None,
                index: int | None = None) -> QDoubleSpinBox:  # fmt: skip
        """A number; ``index``: one entry of a list of numbers at ``place``."""
        box = QDoubleSpinBox()
        box.setRange(low, high)
        box.setSingleStep(step)
        box.setDecimals(decimals)
        box.setKeyboardTracking(False)
        if zero_is_none is not None:
            box.setSpecialValueText(zero_is_none)

        def show(value: Any) -> None:
            if index is not None:
                value = value[index] if isinstance(value, list | tuple) else None
            box.setValue(low if value is None else float(value))

        def read(value: float) -> None:
            if index is not None:
                whole = list(self._value(place, scope == "layer") or [])
                if index < len(whole):
                    whole[index] = value
                    self._changed(place, whole, scope)
                return
            none = zero_is_none is not None and value <= low
            self._changed(place, None if none else value, scope)

        box.valueChanged.connect(read)
        self._register(place, show, scope)
        return box

    def _whole(self, place: str, low: int, high: int, scope: str = "figure",
               index: int | None = None) -> QSpinBox:  # fmt: skip
        box = QSpinBox()
        box.setRange(low, high)
        box.setKeyboardTracking(False)

        def show(value: Any) -> None:
            if index is not None:
                value = value[index] if isinstance(value, list | tuple) else None
            box.setValue(low if value is None else int(value))

        def read(value: int) -> None:
            if index is not None:
                whole = list(self._value(place, scope == "layer") or [])
                if index < len(whole):
                    whole[index] = value
                    self._changed(place, whole, scope)
                return
            self._changed(place, value, scope)

        box.valueChanged.connect(read)
        self._register(place, show, scope)
        return box

    def _line(self, place: str, scope: str = "figure", kind: str = "text",
              hint: str = "") -> QLineEdit:  # fmt: skip
        """Text (empty: none), ``words`` (a list), or ``numbers`` (a list of whole numbers)."""
        box = QLineEdit()
        box.setPlaceholderText(hint)

        def show(value: Any) -> None:
            if isinstance(value, list | tuple):
                box.setText(" ".join(str(item) for item in value))
            else:
                box.setText("" if value is None else str(value))

        def read() -> None:
            text = box.text().strip()
            value: Any
            if kind == "words":
                value = _words(text)
            elif kind == "numbers":
                try:
                    value = [int(word) for word in _words(text)]
                except ValueError:
                    self.say(f"{text!r}: whole numbers are expected here")
                    self._fill()
                    return
                value = value or None if place.endswith("face") else value
            else:
                value = text or None
            if value != self._value(place, scope == "layer"):
                self._changed(place, value, scope)

        box.editingFinished.connect(read)
        self._register(place, show, scope)
        return box

    def _colour(self, place: str, scope: str = "figure", hint: str = "") -> QWidget:
        """A colour: a name, #RRGGBB, or chosen from the dialog."""
        line = self._line(place, scope, hint=hint)
        button = QToolButton()
        button.setText("...")
        button.setToolTip("Choose a colour")

        def choose() -> None:
            chosen = QColorDialog.getColor(QColor(line.text() or "white"), self, "Colour")
            if chosen.isValid():
                line.setText(chosen.name().upper())
                line.editingFinished.emit()

        button.clicked.connect(choose)
        holder = QWidget()
        row = QHBoxLayout(holder)
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(line, 1)
        row.addWidget(button)
        return holder

    @staticmethod
    def _row(*widgets: QWidget) -> QWidget:
        holder = QWidget()
        row = QHBoxLayout(holder)
        row.setContentsMargins(0, 0, 0, 0)
        for widget in widgets:
            row.addWidget(widget)
        row.addStretch(1)
        return holder

    @staticmethod
    def _group(title: str) -> tuple[QGroupBox, QFormLayout]:
        box = QGroupBox(title)
        form = QFormLayout(box)
        form.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
        return box, form

    def _button(self, text: str, slot: Callable[[], Any], tip: str = "") -> QPushButton:
        button = QPushButton(text)
        button.setToolTip(tip)
        # no wider than its words need: the pages are narrow
        button.setMinimumWidth(button.fontMetrics().horizontalAdvance(text) + 16)
        button.setSizePolicy(QSizePolicy.Policy.Minimum, QSizePolicy.Policy.Fixed)
        button.clicked.connect(lambda _checked=False: slot())
        return button

    # ---------------------------------------------------------------- pages
    def _layers_page(self) -> QWidget:
        page = QWidget()
        column = QVBoxLayout(page)
        hint = QLabel(
            "A layer is a choice of atoms and how they are drawn. An atom that several "
            "layers choose is drawn by the last of them."
        )
        hint.setWordWrap(True)
        column.addWidget(hint)
        self.layer_list = QListWidget()
        self.layer_list.setMaximumHeight(120)
        self.layer_list.currentRowChanged.connect(lambda _row: self._fill(layer_only=True))
        column.addWidget(self.layer_list)
        column.addWidget(
            self._row(
                self._button("Add", self.add_layer, "A new layer of every atom"),
                self._button("Copy", lambda: self.add_layer(copy=True)),
                self._button("Remove", self.remove_layer),
                self._button("Up", lambda: self.move_layer(-1)),
                self._button("Down", lambda: self.move_layer(1)),
            )
        )
        s = "layer"
        box, form = self._group("Layer")
        form.addRow("Name", self._line("name", s))
        form.addRow(self._check("show", "Draw this layer", s))
        form.addRow("Drawn as", self._choice("style", STYLES, s))
        colour = self._choice("colour", SCHEMES, s, editable=True)
        colour.setToolTip("A colour scheme, or one colour for the whole layer (a name or #RRGGBB)")
        form.addRow("Colour by", colour)
        form.addRow("Carbon", self._colour("carbon", s, "with element colours"))
        palette = self._choice(
            "palette",
            ("okabe_ito", "tol_bright", "viridis", "cividis", "blue_white_red", "grey"),
            s,
            none="automatic",
        )
        form.addRow("Palette", palette)
        form.addRow("Opacity", self._number("opacity", 0.0, 1.0, 0.1, scope=s))
        form.addRow("Atom size", self._number("atom_scale", 0.01, 10.0, 0.1, scope=s))
        form.addRow(
            "Bond radius (A)",
            self._number("bond_radius", 0.0, 2.0, 0.02, scope=s, zero_is_none="automatic"),
        )
        form.addRow("Line width (pt)", self._number("line_width", 0.05, 100.0, 0.25, scope=s))
        form.addRow(self._check("rings", "Fill the rings", s))
        form.addRow("Ring colour", self._colour("ring_colour", s, "the colour of the ring atoms"))
        form.addRow("Trace radius (A)", self._number("trace_radius", 0.05, 5.0, 0.1, scope=s))
        column.addWidget(box)

        box, form = self._group("Atoms of the layer")
        kinds = QWidget()
        kinds_row = QHBoxLayout(kinds)
        kinds_row.setContentsMargins(0, 0, 0, 0)
        self.kind_boxes: dict[str, QCheckBox] = {}
        for kind in ("polymer", "ion", "solvent"):
            check = QCheckBox(kind)
            check.toggled.connect(lambda _on: self._kinds_changed())
            self.kind_boxes[kind] = check
            kinds_row.addWidget(check)
        kinds_row.addStretch(1)

        def show_kinds(value: Any) -> None:
            for name, check in self.kind_boxes.items():
                check.setChecked(name in (value or ()))

        self._register("select.kind", show_kinds, s)
        form.addRow("Kind", kinds)
        form.addRow("Hydrogens", self._choice("select.hydrogens", ("all", "polar", "none"), s))
        form.addRow("Components", self._line("select.component", s, "words", "names"))
        form.addRow("Chains", self._line("select.chains", s, "numbers", "numbers from 0"))
        form.addRow("Chain names", self._line("select.chain_names", s, "words"))
        form.addRow("Residues", self._line("select.residues", s, hint="such as 1-4,8"))
        form.addRow("Residue names", self._line("select.residue_names", s, "words"))
        form.addRow(
            "Modifications", self._line("select.modification", s, "words", "names, or: any")
        )
        form.addRow("Positions", self._line("select.position", s, "words", "such as O6"))
        form.addRow("Elements", self._line("select.elements", s, "words", "such as S O"))
        form.addRow("Crystal face", self._line("select.face", s, "numbers", "h k l"))
        form.addRow("Depth from the face (A)", self._number("select.depth", 0.1, 100.0, scope=s))
        form.addRow("Exposure", self._choice("select.exposure", ("surface", "bulk"), s, none="any"))
        self.within_layer = QComboBox()
        self.within_distance = QDoubleSpinBox()
        self.within_distance.setRange(0.1, 100.0)
        self.within_distance.setValue(5.0)
        self.within_distance.setKeyboardTracking(False)
        self.within_layer.currentIndexChanged.connect(lambda _index: self._within_changed())
        self.within_distance.valueChanged.connect(lambda _value: self._within_changed())
        form.addRow("Within (A)", self._row(self.within_distance, QLabel("of"), self.within_layer))
        form.addRow(self._check("select.invert", "Every atom but these", s))
        column.addWidget(box)

        box, form = self._group("Surface")
        form.addRow(self._switch("surface", "Draw the molecular surface of the layer", s))
        form.addRow("Kind", self._choice("surface.kind", ("ses", "sas", "vdw"), s))
        form.addRow("Probe (A)", self._number("surface.probe", 0.1, 5.0, scope=s))
        form.addRow("Opacity", self._number("surface.opacity", 0.0, 1.0, scope=s))
        form.addRow("Colour", self._colour("surface.colour", s, "the colours of the atoms"))
        form.addRow("Grid (A)", self._number("surface.spacing", 0.2, 3.0, scope=s))
        column.addWidget(box)

        box, form = self._group("Labels")
        form.addRow(self._switch("label", "Write labels", s))
        text = self._line("label.text", s)
        text.setToolTip(
            "May use {name} {element} {resname} {resseq} {chain} {component} "
            "{modification} {position} {layer} {number}"
        )
        form.addRow("Text", text)
        form.addRow(
            "One per",
            self._choice("label.per", ("atom", "residue", "chain", "component", "layer"), s),
        )
        form.addRow("Size (pt)", self._number("label.size", 1.0, 72.0, 1.0, 1, scope=s))
        form.addRow("Colour", self._colour("label.colour", s))
        form.addRow(self._row(self._check("label.bold", "Bold", s),
                              self._check("label.halo", "Halo", s)))  # fmt: skip
        column.addWidget(box)
        column.addStretch(1)
        return page

    def _view_page(self) -> QWidget:
        page = QWidget()
        column = QVBoxLayout(page)
        box, form = self._group("Camera")

        def looker(name: str) -> Callable[[], Any]:
            return lambda: self.look_along(name)

        for title, names in (("Look along", ("x", "y", "z", "-x", "-y", "-z")),
                             ("Box vector", ("a", "b", "c", "-a", "-b", "-c"))):  # fmt: skip
            form.addRow(title, self._row(*[self._button(name, looker(name)) for name in names]))
        self.face_box = QComboBox()
        self.face_box.activated.connect(lambda _index: self._look_at_face())
        form.addRow("Crystal face", self.face_box)
        form.addRow(
            "Turn",
            self._row(
                self._button("Left", lambda: self.turn(-TURN, "vertical")),
                self._button("Right", lambda: self.turn(TURN, "vertical")),
                self._button("Up", lambda: self.turn(-TURN, "horizontal")),
                self._button("Down", lambda: self.turn(TURN, "horizontal")),
                self._button("Roll", lambda: self.turn(TURN, "roll")),
            ),
        )
        form.addRow(
            "Size",
            self._row(
                self._button("Larger", lambda: self.zoom(1.2)),
                self._button("Smaller", lambda: self.zoom(1 / 1.2)),
                self._button("Fit", self.fit, "Show everything that is drawn"),
            ),
        )
        form.addRow(
            "Projection", self._choice("camera.projection", ("orthographic", "perspective"))
        )
        form.addRow("Field of view", self._number("camera.field_of_view", 1.0, 179.0, 1.0, 1))
        self.centre_box = QComboBox()
        self.centre_box.activated.connect(
            lambda _index: self.edit(
                "camera", self._fitted(centre=self.centre_box.currentText() or None)
            )
        )
        form.addRow("Centre on", self.centre_box)
        copy = self._button(
            "Take the view of the tab 3D view", self.copy_camera,
            "Look from where the 3D view looks now",
        )  # fmt: skip
        copy.setEnabled(self._camera_source is not None)
        form.addRow(copy)
        self.view_box = QComboBox()
        form.addRow(
            "Kept views",
            self._row(
                self.view_box,
                self._button("Go", self.go_to_view),
                self._button("Keep...", self.keep_view, "Keep this view under a name"),
                self._button("Forget", self.forget_view),
            ),
        )
        column.addWidget(box)

        box, form = self._group("Box and periodic images")
        form.addRow("Box", self._choice("box.show", ("full", "corners", "none")))
        form.addRow("Box colour", self._colour("box.colour"))
        form.addRow("Box line (pt)", self._number("box.width", 0.1, 10.0, 0.25))
        form.addRow(
            "Images along a, b, c",
            self._row(*[self._whole("periodic.images", 0, 3, index=k) for k in range(3)]),
        )
        form.addRow(
            "Molecules", self._choice("periodic.molecules", ("as_built", "whole", "folded"))
        )
        form.addRow(self._check("periodic.bonds_across", "Draw the bonds to the next image"))
        column.addWidget(box)

        box, form = self._group("Hydrogen bonds, ions, crystal")
        form.addRow(self._switch("hydrogen_bonds", "Draw hydrogen bonds as dashed lines"))
        form.addRow("Donor-acceptor (A)", self._number("hydrogen_bonds.distance", 1.0, 6.0, 0.1))
        form.addRow("Angle H-D-A (deg)", self._number("hydrogen_bonds.angle", 1.0, 90.0, 5.0, 0))
        form.addRow("Colour", self._colour("hydrogen_bonds.colour"))
        form.addRow("Line (pt)", self._number("hydrogen_bonds.width", 0.1, 10.0, 0.25))
        form.addRow(self._check("counterion_links", "Link each counterion to its charged group"))
        form.addRow("Ion size", self._number("ion_scale", 0.05, 5.0, 0.1))
        form.addRow(self._check("crystal.faces", "Arrows with the Miller indices of the faces"))
        column.addWidget(box)

        box, form = self._group("Cut")
        self.clip_on = QCheckBox("Leave out the atoms on one side of a plane")
        self.clip_axis = QComboBox()
        self.clip_axis.addItems(["x", "y", "z", "a", "b", "c"])
        self.clip_at = QDoubleSpinBox()
        self.clip_at.setRange(-10000.0, 10000.0)
        self.clip_at.setKeyboardTracking(False)
        self.clip_keep = QComboBox()
        self.clip_keep.addItems(["below", "above"])
        self.clip_on.toggled.connect(lambda _on: self._clip_changed())
        self.clip_axis.currentIndexChanged.connect(lambda _index: self._clip_changed())
        self.clip_at.valueChanged.connect(lambda _value: self._clip_changed())
        self.clip_keep.currentIndexChanged.connect(lambda _index: self._clip_changed())
        form.addRow(self.clip_on)
        form.addRow("Plane along", self._row(self.clip_axis, QLabel("at (A)"), self.clip_at))
        form.addRow("Keep what is", self.clip_keep)
        column.addWidget(box)
        column.addStretch(1)
        return page

    def _look_page(self) -> QWidget:
        page = QWidget()
        column = QVBoxLayout(page)
        box, form = self._group("Preset")
        self.preset_box = QComboBox()
        self.preset_box.addItems(["none", *PRESETS])
        self.preset_box.setToolTip(
            "A whole look. Choosing one replaces layers, light, background and size; "
            "everything else stays."
        )
        self.preset_box.activated.connect(lambda _index: self._preset_chosen())
        form.addRow("Preset", self.preset_box)
        column.addWidget(box)

        box, form = self._group("Background")
        self.background = QLineEdit()
        self.background_top = QLineEdit()
        self.background_top.setPlaceholderText("a second colour makes a gradient")
        self.background.editingFinished.connect(self._background_changed)
        self.background_top.editingFinished.connect(self._background_changed)
        form.addRow("Colour", self.background)
        form.addRow("To (top)", self.background_top)
        form.addRow(self._check("output.transparent", "No background (transparent)"))
        column.addWidget(box)

        box, form = self._group("Light and material")
        form.addRow("Material", self._choice("light.preset", ("soft", "glossy", "flat", "outline")))
        form.addRow(self._check("light.ambient_occlusion", "Ambient occlusion (soft depth)"))
        form.addRow(self._check("light.shadows", "Shadows"))
        form.addRow(
            "Black edges (pt)",
            self._number("light.outline", 0.0, 5.0, 0.25, zero_is_none="by the material"),
        )
        form.addRow(
            "Shine",
            self._number("light.specular", -0.05, 1.0, 0.05, zero_is_none="by the material"),
        )
        self.cue_on = QCheckBox("Fade with depth, between")
        self.cue_start = QDoubleSpinBox()
        self.cue_end = QDoubleSpinBox()
        for spin, value in ((self.cue_start, 0.3), (self.cue_end, 1.0)):
            spin.setRange(0.0, 1.0)
            spin.setSingleStep(0.05)
            spin.setValue(value)
            spin.setKeyboardTracking(False)
            spin.valueChanged.connect(lambda _value: self._cue_changed())
        self.cue_on.toggled.connect(lambda _on: self._cue_changed())
        form.addRow(self._row(self.cue_on, self.cue_start, QLabel("and"), self.cue_end))
        form.addRow("Smoothing", self._choice("light.antialias", ("ssaa", "msaa", "fxaa", "none")))
        column.addWidget(box)
        column.addStretch(1)
        return page

    def _notes_page(self) -> QWidget:
        page = QWidget()
        column = QVBoxLayout(page)
        box, form = self._group("Text")
        form.addRow("Title", self._line("annotations.title"))
        form.addRow("Panel letter", self._line("annotations.letter", hint="such as a"))
        form.addRow("Size (pt)", self._number("annotations.size", 1.0, 72.0, 1.0, 1))
        form.addRow("Colour", self._colour("annotations.colour"))
        form.addRow("Typeface", self._choice("font", ("arial", "times", "courier")))
        column.addWidget(box)

        box, form = self._group("Scale bar")
        form.addRow(self._switch("annotations.scale_bar", "Draw a scale bar"))
        form.addRow(
            "Length",
            self._row(self._number("annotations.scale_bar.length", 0.01, 10000.0, 1.0),
                      self._choice("annotations.scale_bar.unit", ("A", "nm"))),
        )  # fmt: skip
        form.addRow("Corner", self._choice("annotations.scale_bar.position", CORNERS))
        form.addRow("Colour", self._colour("annotations.scale_bar.colour"))
        form.addRow("Size (pt)", self._number("annotations.scale_bar.size", 1.0, 72.0, 1.0, 1))
        form.addRow(self._check("annotations.scale_bar.label", "Write the length"))
        column.addWidget(box)

        box, form = self._group("Colour key")
        form.addRow(self._switch("annotations.legend", "Draw the colour key"))
        form.addRow("Heading", self._line("annotations.legend.title"))
        form.addRow("Corner", self._choice("annotations.legend.position", CORNERS))
        form.addRow("Size (pt)", self._number("annotations.legend.size", 1.0, 72.0, 1.0, 1))
        column.addWidget(box)

        box, form = self._group("More")
        form.addRow(self._check("annotations.axes", "Axes x, y, z in the corner"))
        form.addRow(self._check("annotations.box_lengths", "Lengths of the box at its edges"))
        self.measure_line = QLineEdit()
        self.measure_line.setPlaceholderText("atom numbers, such as  12 15; 3 4 5")
        self.measure_line.setToolTip(
            "Two atoms give a distance, three an angle, four a torsion; several "
            "measurements are separated by ';'. Atoms are numbered from 1."
        )
        self.measure_line.editingFinished.connect(self._measures_changed)
        form.addRow("Measure", self.measure_line)
        more = QLabel(
            "Free text and arrows (annotations.texts, annotations.arrows) and several "
            "views in one picture are written on the page Text."
        )
        more.setWordWrap(True)
        form.addRow(more)
        column.addWidget(box)
        column.addStretch(1)
        return page

    def _image_page(self) -> QWidget:
        page = QWidget()
        column = QVBoxLayout(page)
        box, form = self._group("Size")
        form.addRow(
            "Width, height",
            self._row(self._number("size.width", 0.1, 20000.0, 1.0, 1),
                      self._number("size.height", 0.1, 20000.0, 1.0, 1),
                      self._choice("size.unit", ("mm", "cm", "in", "px"))),
        )  # fmt: skip
        form.addRow("Dots per inch", self._number("size.dpi", 30.0, 2400.0, 50.0, 0))
        self.pixels_label = QLabel()
        form.addRow("Pixels", self.pixels_label)
        form.addRow(
            "Journal widths",
            self._row(
                self._button("One column, 85 mm", lambda: self.set_width(85.0)),
                self._button("Two columns, 170 mm", lambda: self.set_width(170.0)),
            ),
        )
        column.addWidget(box)

        box, form = self._group("File")
        form.addRow("Format", self._choice("output.format", FORMATS))
        form.addRow(self._check(
            "output.raster_model", "PDF, SVG, EPS: the model as a picture, text as shapes"
        ))  # fmt: skip
        form.addRow("JPEG quality", self._whole("output.quality", 1, 100))
        form.addRow(self._button("Save image...", self._save_image))
        column.addWidget(box)

        box, form = self._group("Several views")
        form.addRow(
            self._row(
                self._button("One view", lambda: self.edit("panels", [])),
                self._button("Along x, y and z", lambda: self.set_panels(("x", "y", "z"))),
                self._button("Along a, b and c", lambda: self.set_panels(("a", "b", "c"))),
            )
        )
        form.addRow("Columns", self._whole("columns", 1, 6))
        column.addWidget(box)

        box, form = self._group("Movie of a turn")
        form.addRow("Frames", self._whole("movie.frames", 2, 3600))
        form.addRow("Degrees", self._number("movie.degrees", -3600.0, 3600.0, 15.0, 0))
        form.addRow("About the axis", self._choice("movie.axis", ("vertical", "horizontal")))
        form.addRow("Frames per second", self._number("movie.fps", 1.0, 120.0, 1.0, 0))
        form.addRow(
            "Pixels",
            self._row(self._whole("movie.width", 16, 8192), self._whole("movie.height", 16, 8192)),
        )
        form.addRow(self._button("Save movie...", self._save_movie, "GIF, MP4 or frames"))
        column.addWidget(box)

        box, form = self._group("For other programs")
        form.addRow(
            self._button(
                "Save geometry...",
                self._save_geometry,
                "The model as meshes (glTF, OBJ, VRML, X3D) or a PDB file with the layers",
            )
        )
        column.addWidget(box)
        column.addStretch(1)
        return page

    def _text_page(self) -> QWidget:
        page = QWidget()
        column = QVBoxLayout(page)
        hint = QLabel(
            "The whole figure as it is written to a figure file. Everything can be "
            "changed here, also what has no control on the other pages."
        )
        hint.setWordWrap(True)
        column.addWidget(hint)
        self.text = QPlainTextEdit()
        self.text.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        font = self.text.font()
        font.setFamily("Consolas")
        font.setStyleHint(font.StyleHint.Monospace)
        self.text.setFont(font)
        column.addWidget(self.text, 1)
        column.addWidget(
            self._row(
                self._button("Apply", self.apply_text, "Draw the figure written here"),
                self._button("Undo my typing", lambda: self.text.setPlainText(self._text())),
            )
        )
        return page

    # ------------------------------------------------------------ the figure
    def say(self, text: str, stays: bool = False) -> None:
        """Show a message; one that ``stays`` is not written over by the next
        picture, only by the next change of the figure."""
        self._refused = text if stays else None
        self.message.setText(text)

    def note_problem(self, text: str) -> None:
        """The structure of the form could not be built: the picture is of
        the last one that could."""
        if self.own_scene is None and self.scene is not None:
            self.say(
                f"The structure of the form cannot be built ({text}); the picture shows "
                "the last one that could.",
                stays=True,
            )

    def _text(self) -> str:
        return format_figure(self.figure)

    def _source(self) -> Any:
        return self.own_scene if self.own_scene is not None else self.scene

    def set_figure(self, figure: Figure) -> bool:
        """Take another figure (False and a message when it does not fit)."""
        self._refused = None
        self.figure = figure
        self._fill()
        self.changed.emit()
        self.schedule()
        return True

    def change(self, make: Callable[[Figure], Figure]) -> bool:
        """Replace the figure by a changed one; a change that is not valid is
        refused with a message and the controls show the figure again."""
        try:
            figure = make(self.figure)
        except (RecipeError, ValueError) as error:
            # without the words of the reader that mean nothing here
            text = str(error).replace("<memory>: ", "").replace("the change: ", "")
            self.say(text, stays=True)
            self._fill()
            return False
        return self.set_figure(figure)

    def edit(self, place: str, value: Any) -> bool:
        """Give one place of the figure (such as light.preset) a value."""
        changes: dict[str, Any] = {}
        node = changes
        parts = place.split(".")
        for part in parts[:-1]:
            node = node.setdefault(part, {})
        node[parts[-1]] = value
        return self.change(lambda figure: with_changes(figure, changes))

    def _layers(self) -> list[dict[str, Any]]:
        return [layer.model_dump(mode="json", exclude_defaults=True)
                for layer in self.figure.layers]  # fmt: skip

    def _edit_layer(self, place: str, value: Any) -> bool:
        row = self.layer_list.currentRow()
        layers = self._layers()
        if not 0 <= row < len(layers):
            return False
        node = layers[row]
        parts = place.split(".")
        for part in parts[:-1]:
            node = node.setdefault(part, {})
        if value is None:
            node.pop(parts[-1], None)
        else:
            node[parts[-1]] = value
        old = self.figure.layers[row].name
        new = layers[row].get("name", "structure")

        def make(figure: Figure) -> Figure:
            changes: dict[str, Any] = {"layers": layers}
            if new != old:  # what names the layer follows it
                for layer in layers:
                    within = layer.get("select", {}).get("within")
                    if within and within.get("of") == old:
                        within["of"] = new
                if figure.hydrogen_bonds is not None and old in figure.hydrogen_bonds.between:
                    changes["hydrogen_bonds"] = {
                        "between": [new if n == old else n for n in figure.hydrogen_bonds.between]
                    }
                if figure.camera.centre == old:
                    changes["camera"] = {"centre": new}
                for name, camera in figure.views.items():
                    if camera.centre == old:
                        changes.setdefault("views", {})[name] = {"centre": new}
                if any(panel.camera.centre == old for panel in figure.panels):
                    panels = [panel.model_dump(mode="json", exclude_defaults=True)
                              for panel in figure.panels]  # fmt: skip
                    for panel in panels:
                        if panel.get("camera", {}).get("centre") == old:
                            panel["camera"]["centre"] = new
                    changes["panels"] = panels
            return with_changes(figure, changes)

        return self.change(make)

    def _set_layers(self, layers: list[dict[str, Any]], row: int) -> bool:
        done = self.change(lambda figure: with_changes(figure, {"layers": layers}))
        if done:
            self.layer_list.setCurrentRow(max(0, min(row, len(layers) - 1)))
        return done

    def add_layer(self, copy: bool = False) -> bool:
        layers = self._layers()
        row = self.layer_list.currentRow()
        names = {layer.get("name", "structure") for layer in layers}
        new = dict(layers[row]) if copy and 0 <= row < len(layers) else {}
        number = len(layers) + 1
        while f"layer {number}" in names:
            number += 1
        new["name"] = f"layer {number}"
        layers.append(new)
        return self._set_layers(layers, len(layers) - 1)

    def remove_layer(self) -> bool:
        layers = self._layers()
        row = self.layer_list.currentRow()
        if len(layers) < 2 or not 0 <= row < len(layers):
            self.say("A figure keeps at least one layer.")
            return False
        del layers[row]
        return self._set_layers(layers, row)

    def move_layer(self, by: int) -> bool:
        layers = self._layers()
        row = self.layer_list.currentRow()
        if not (0 <= row < len(layers) and 0 <= row + by < len(layers)):
            return False
        layers[row], layers[row + by] = layers[row + by], layers[row]
        return self._set_layers(layers, row + by)

    def _kinds_changed(self) -> None:
        kinds = [name for name, box in self.kind_boxes.items() if box.isChecked()]
        self._changed("select.kind", kinds, "layer")

    def _within_changed(self) -> None:
        name = self.within_layer.currentText()
        value = {"of": name, "distance": self.within_distance.value()} if name else None
        self._changed("select.within", value, "layer")

    def _clip_changed(self) -> None:
        if self._filling:
            return
        planes = []
        if self.clip_on.isChecked():
            planes.append({"axis": self.clip_axis.currentText(), "at": self.clip_at.value(),
                           "keep": self.clip_keep.currentText()})  # fmt: skip
        self.edit("clip", planes)

    def _cue_changed(self) -> None:
        if self._filling:
            return
        low, high = sorted((self.cue_start.value(), self.cue_end.value()))
        self.edit("light.depth_cue", [low, high] if self.cue_on.isChecked() else None)

    def _background_changed(self) -> None:
        bottom = self.background.text().strip() or "white"
        top = self.background_top.text().strip()
        value: Any = [bottom, top] if top else bottom
        current = self.figure.background
        if value != (current if isinstance(current, str) else list(current)):
            self.edit("background", value)

    def _measures_changed(self) -> None:
        try:
            groups = [[int(word) for word in _words(part)]
                      for part in self.measure_line.text().split(";") if part.strip()]  # fmt: skip
        except ValueError:
            self.say("A measurement is two, three or four atom numbers.")
            return
        kept = [entry.model_dump(mode="json", exclude_defaults=True)
                for entry in self.figure.annotations.measurements]  # fmt: skip
        if groups != [entry["atoms"] for entry in kept]:
            looks = {tuple(entry["atoms"]): entry for entry in kept}
            self.edit(
                "annotations.measurements",
                [looks.get(tuple(atoms), {"atoms": atoms}) for atoms in groups],
            )

    def _preset_chosen(self) -> None:
        """Take the look of a preset: its layers, light, background, size and
        the look of the notes. Everything else of the figure stays."""
        name = self.preset_box.currentText()
        start: dict[str, Any] = {"kind": "figure"}
        if name != "none":
            start["preset"] = name
        layers = {layer.name for layer in parse_figure(start).layers}
        data = dict(start)
        for key, value in self.figure.to_dict().items():
            if key not in ("kind", "preset", "layers", "light", "background", "size"):
                data[key] = value
        notes = data.get("annotations", {})
        notes.pop("colour", None)  # the preset knows what is read on its background

        def known(camera: dict[str, Any]) -> None:
            if camera.get("centre") not in layers:  # a layer the preset does not have
                camera.pop("centre", None)

        known(data.get("camera", {}))
        for camera in data.get("views", {}).values():
            known(camera)
        for panel in data.get("panels", []):
            known(panel.get("camera", {}))
        bonds = data.get("hydrogen_bonds")
        if bonds and not set(bonds.get("between", ())) <= layers:
            bonds.pop("between")
        self.change(lambda _figure: parse_figure(data))
        self.layer_list.setCurrentRow(0)

    def set_width(self, millimetres: float) -> bool:
        """A width in mm; the height follows, the picture keeps its shape."""
        width, height = self.figure.size.inches()
        size = {"width": millimetres, "height": round(millimetres * height / width, 1),
                "unit": "mm"}  # fmt: skip
        return self.edit("size", size)

    def set_panels(self, directions: tuple[str, ...]) -> bool:
        panels = [{"camera": {"along": name}, "letter": "abcdef"[k]}
                  for k, name in enumerate(directions)]  # fmt: skip
        return self.edit("panels", panels)

    # ---------------------------------------------------------------- camera
    def _view(self) -> View | None:
        if self.figure.panels:
            self.say("With several views, each camera is written on the page Text (panels).")
            return None
        if not self.views or self._stale:
            self.refresh()
        return self.views[0] if self.views else None

    def _set_view(self, view: View) -> None:
        camera = camera_of(view, self.figure.camera)
        self.figure = self.figure.model_copy(update={"camera": camera})
        self.changed.emit()
        self._show_text()
        self.refresh()

    def look_along(self, direction: Any) -> bool:
        return self.edit(
            "camera",
            {"along": direction, "up": None, "turn": [0.0, 0.0, 0.0], "zoom": 1.0,
             "position": None, "focus": None, "scale": None},
        )  # fmt: skip

    def _look_at_face(self) -> None:
        text = self.face_box.currentText()
        if text and self.face_box.currentIndex() > 0:
            # the camera looks at the face: against its outward normal
            hkl = [-int(word) for word in text.strip("()").split()]
            self.look_along({"hkl": hkl})

    def _fitted(self, **more: Any) -> dict[str, Any]:
        """The changes that let the camera find its place again, looking the
        way it looks now (after the model was turned by hand, too)."""
        camera = self.figure.camera
        changes: dict[str, Any] = {"scale": None, "position": None, "focus": None, **more}
        if camera.position is not None and camera.focus is not None:
            into = np.array(camera.focus, dtype=float) - np.array(camera.position, dtype=float)
            into = into / float(np.linalg.norm(into))
            changes["along"] = [round(float(v), 5) for v in into]
            changes["turn"] = [0.0, 0.0, 0.0]
        return changes

    def fit(self) -> bool:
        return self.edit("camera", self._fitted(zoom=1.0))

    def turn(self, degrees: float, axis: str) -> None:
        view = self._view()
        if view is None:
            return
        if axis == "roll":
            angle = np.radians(degrees)
            up = view.up * np.cos(angle) + view.right * np.sin(angle)
            self._set_view(replace(view, up=up))
        else:
            self._set_view(view.turned(degrees, axis))

    def _dragged(self, dx: float, dy: float) -> None:
        view = self._view()
        if view is not None:
            self._set_view(view.turned(-0.4 * dx, "vertical").turned(-0.4 * dy, "horizontal"))

    def _pushed(self, dx: float, dy: float) -> None:
        view = self._view()
        if view is None or self.image is None:
            return
        shown = self.canvas.pixmap()
        height = max(shown.height() / max(shown.devicePixelRatio(), 1.0), 1.0)
        per_pixel = 2.0 * view.scale / height
        focus = view.focus - view.right * dx * per_pixel + view.up * dy * per_pixel
        self._set_view(replace(view, focus=focus))

    def zoom(self, factor: float) -> None:
        view = self._view()
        if view is not None:
            self._set_view(replace(view, scale=view.scale / factor))

    def copy_camera(self) -> None:
        view = self._camera_source() if self._camera_source is not None else None
        if view is None:
            self.say("The tab 3D view shows nothing to take the view from.")
        elif self.figure.panels:
            self.say("With several views, each camera is written on the page Text (panels).")
        else:
            self._set_view(view)
            self._fill()  # the projection may have changed with the view

    def keep_view(self, name: str | None = None) -> bool:
        if name is None:
            name, accepted = QInputDialog.getText(self, "Keep the view", "Name of the view")
            if not accepted:
                return False
        name = name.strip()
        if not name:
            return False
        camera = self.figure.camera.model_dump(mode="json", exclude_defaults=True)
        views = {key: value.model_dump(mode="json", exclude_defaults=True)
                 for key, value in self.figure.views.items()}  # fmt: skip
        views[name] = camera
        done = self._set_views(views)
        if done:
            self.view_box.setCurrentText(name)
        return done

    def _set_views(self, views: dict[str, Any]) -> bool:
        data = self.figure.to_dict()
        data["views"] = views  # replaced, not merged: a view can be forgotten
        return self.change(lambda _figure: parse_figure(data))

    def go_to_view(self, name: str | None = None) -> bool:
        name = name or self.view_box.currentText()
        if name not in self.figure.views:
            return False
        data = self.figure.to_dict()
        data["camera"] = self.figure.views[name].model_dump(mode="json", exclude_defaults=True)
        return self.change(lambda _figure: parse_figure(data))

    def forget_view(self) -> bool:
        name = self.view_box.currentText()
        views = {key: value.model_dump(mode="json", exclude_defaults=True)
                 for key, value in self.figure.views.items() if key != name}  # fmt: skip
        return self._set_views(views) if name in self.figure.views else False

    # ------------------------------------------------------------ the fields
    def _show_text(self) -> None:
        self.text.setPlainText(self._text())

    def _fill(self, layer_only: bool = False) -> None:
        """Show the figure in the controls."""
        self._filling = True
        try:
            figure = self.figure
            if not layer_only:
                row = max(self.layer_list.currentRow(), 0)
                self.layer_list.blockSignals(True)
                self.layer_list.clear()
                self.layer_list.addItems(self._layer_titles())
                self.layer_list.setCurrentRow(min(row, len(figure.layers) - 1))
                self.layer_list.blockSignals(False)
            for place, show, scope in self._fields:
                if scope == "layer":
                    show(self._value(place, layer=True))
                elif not layer_only:
                    show(self._value(place))
            row = self.layer_list.currentRow()
            names = [layer.name for layer in figure.layers]
            current = figure.layers[row] if 0 <= row < len(names) else None
            self.within_layer.blockSignals(True)
            self.within_layer.clear()
            self.within_layer.addItems(["", *names[: max(row, 0)]])
            within = current.select.within if current is not None else None
            self.within_layer.setCurrentText(within.of if within else "")
            self.within_layer.blockSignals(False)
            if within:
                self.within_distance.setValue(within.distance)
            if layer_only:
                return
            self.preset_box.setCurrentText(figure.preset or "none")
            if isinstance(figure.background, str):
                self.background.setText(figure.background)
                self.background_top.setText("")
            else:
                self.background.setText(figure.background[0])
                self.background_top.setText(figure.background[1])
            cue = figure.light.depth_cue
            self.cue_on.setChecked(cue is not None)
            if cue is not None:
                self.cue_start.setValue(min(cue))
                self.cue_end.setValue(max(cue))
            self.clip_on.setChecked(bool(figure.clip))
            plain = len(figure.clip) < 2 and all(isinstance(c.axis, str) for c in figure.clip)
            for widget in (self.clip_on, self.clip_axis, self.clip_at, self.clip_keep):
                widget.setEnabled(plain)
                widget.setToolTip(
                    "" if plain else "Several planes, or one along a vector: see the page Text"
                )
            if figure.clip:
                plane = figure.clip[0]
                if isinstance(plane.axis, str):
                    self.clip_axis.setCurrentText(plane.axis)
                self.clip_at.setValue(plane.at)
                self.clip_keep.setCurrentText(plane.keep)
            self.measure_line.setText(
                "; ".join(" ".join(str(atom) for atom in entry.atoms)
                          for entry in figure.annotations.measurements)
            )  # fmt: skip
            self.centre_box.clear()
            self.centre_box.addItems(["", *names])
            self.centre_box.setCurrentText(figure.camera.centre or "")
            chosen = self.view_box.currentText()
            self.view_box.clear()
            self.view_box.addItems(list(figure.views))
            if chosen in figure.views:
                self.view_box.setCurrentText(chosen)
            width, height = figure.size.pixels()
            self.pixels_label.setText(f"{width} x {height}")
            self._show_text()
        finally:
            self._filling = False

    def _layer_titles(self) -> list[str]:
        found = self._drawer.found
        titles = []
        for layer in self.figure.layers:
            title = layer.name if layer.show else f"{layer.name} (not drawn)"
            mask = found.drawing.masks.get(layer.name) if found is not None else None
            if mask is not None:
                title += f"  -  {int(mask.sum()):,} atoms"
            titles.append(title)
        return titles

    def _faces(self) -> None:
        scene = self._source()
        faces = [] if scene is None else sorted(scene.faces)
        wanted = ["look at a face", *(f"({h} {k} {l})" for h, k, l in faces)]  # noqa: E741
        if [self.face_box.itemText(k) for k in range(self.face_box.count())] != wanted:
            self.face_box.clear()
            self.face_box.addItems(wanted)
        self.face_box.setEnabled(bool(faces))

    def apply_text(self) -> bool:
        text = self.text.toPlainText()
        source = self.figure.source
        moved = []

        def make(_figure: Figure) -> Figure:
            figure = figure_from_text(text, "the text")
            if figure.source != source:  # the structure is not chosen on this page
                moved.append(figure.source)
                figure = figure.model_copy(update={"source": source})
            return figure

        done = self.change(make)
        if not done:  # what was typed stays, to be put right
            self.text.setPlainText(text)
        elif moved:
            self.say(
                "The line 'source' was left as it was: another structure is chosen with "
                "Open figure, or in the form.",
                stays=True,
            )
        return done

    # ------------------------------------------------------------- structure
    def set_structure(self, scene: Any, system: Any = None) -> None:
        """The structure of the form was built again."""
        self.scene, self.system = scene, system
        if self.own_scene is None:
            self._stale = True
            if self.isVisible():
                self.schedule()

    def use_form(self) -> None:
        self.own_scene = self.own_base = None
        self.form_button.hide()
        self.figure = self.figure.model_copy(update={"source": None})
        self._fill()
        self.schedule()

    def schedule(self) -> None:
        self._stale = True
        if self.isVisible():
            self._timer.start()

    def showEvent(self, event: Any) -> None:
        super().showEvent(event)
        if self._stale:
            self._timer.start()

    def _ready(self) -> Any:
        """The structure to draw, with what the figure needs of it."""
        scene = self._source()
        if scene is None or scene.n_atoms == 0:
            return None
        if needs_exposure(self.figure) and scene.exposed is None:
            if self.own_scene is None and self.system is not None:
                add_exposure(scene, self.system)
            elif self.own_base is not None:  # read the source again, with the exposure
                self.own_scene = scene = load_source(self.figure, self.own_base)
            if scene.exposed is None:
                raise RecipeError(
                    "the exposure of the atoms is not known for this structure; "
                    "choose another colour scheme"
                )
        return scene

    def refresh(self) -> bool:
        """Draw the figure again (True when a picture is shown)."""
        self._timer.stop()
        self._stale = False
        self._faces()
        named = self.own_base / str(self.figure.source) if self.own_base is not None else None
        self.source_label.setText(
            f"Structure: {named.name}" if named is not None else "Structure: that of the form"
        )
        self.source_label.setToolTip("" if named is None else str(named))
        try:
            scene = self._ready()
            if scene is None:
                self.canvas.setPixmap(QPixmap())
                self.canvas.setText("No structure to draw yet.")
                self.image, self.views = None, []
                return False
            ratio = self.canvas.devicePixelRatioF()
            inches = self.figure.size.inches()
            room_w, room_h = self.canvas.width() - 8, self.canvas.height() - 8
            width = min(room_w, room_h * inches[0] / inches[1])
            width = int(max(min(width * ratio, 2400), 160))
            image, notes, views = self._drawer.picture(scene, self.figure, width)
        except Exception as error:  # the drawing library reports in its own classes
            self.say(f"The figure cannot be drawn: {error}")
            # no picture of an earlier figure or structure under that message
            self.canvas.setPixmap(QPixmap())
            self.canvas.setText("The figure cannot be drawn (see the message below).")
            self.image, self.views = None, []
            for row, layer in enumerate(self.figure.layers):
                if row < self.layer_list.count():
                    self.layer_list.item(row).setText(layer.name)
            return False
        self.image, self.views, self.notes = image, views, notes
        shown = image.convert("RGBA")
        if self.figure.output.transparent or self.figure.background == "transparent":
            from PIL import Image

            under = Image.new("RGBA", shown.size, (255, 255, 255, 255))
            under.alpha_composite(shown)
            shown = under
        data = shown.tobytes("raw", "RGBA")
        picture = QImage(data, shown.width, shown.height, 4 * shown.width,
                         QImage.Format.Format_RGBA8888).copy()  # fmt: skip
        pixmap = QPixmap.fromImage(picture)
        pixmap.setDevicePixelRatio(ratio)
        self.canvas.setPixmap(pixmap)
        size = self.figure.size
        width_px, height_px = size.pixels()
        lines = [f"{size.inches()[0] * 25.4:.1f} x {size.inches()[1] * 25.4:.1f} mm, "
                 f"{width_px} x {height_px} pixels at {size.dpi:g} dpi", *notes]  # fmt: skip
        if self._refused is None:
            self.say("  |  ".join(lines))
        titles = self._layer_titles()
        for row, title in enumerate(titles):
            if row < self.layer_list.count():
                self.layer_list.item(row).setText(title)
        return True

    # ----------------------------------------------------------------- files
    def _folder(self) -> str:
        for path in (self.path, self.recipe_path()):
            if path is not None:
                return str(path.parent)
        return ""

    def open_figure(self, path: Path) -> bool:
        """Read a figure file; its source, when it names one, is built and drawn."""
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            figure = load_figure(path)
            scene = load_source(figure, path.parent) if figure.source is not None else None
        except (RecipeError, ValueError, OSError) as error:
            self.say(str(error))
            return False
        finally:
            QApplication.restoreOverrideCursor()
        self.path = path
        self.own_scene = scene
        self.own_base = path.parent if scene is not None else None
        self.form_button.setVisible(scene is not None)
        self.layer_list.setCurrentRow(0)
        self.set_figure(figure)
        self.wrote.emit(f"Opened the figure {path}")
        return True

    def save_figure(self, path: Path) -> bool:
        """Write the figure file. It names its structure: the source of an
        opened figure, or the recipe of the form when that is saved."""
        figure = self.figure
        source: Path | None = None
        if self.own_base is not None and figure.source is not None:
            source = (self.own_base / figure.source).resolve()
        elif self.recipe_path() is not None:
            source = self.recipe_path()
        note = ""
        if source is not None:
            try:
                named = os.path.relpath(source.resolve(), path.resolve().parent)
            except ValueError:  # another drive
                named = str(source.resolve())
            figure = figure.model_copy(update={"source": Path(named).as_posix()})
        else:
            note = (
                " It names no structure: save the recipe first, then the figure, and "
                "'polysacc figure' can draw it."
            )
        try:
            save_figure(figure, path)
        except OSError as error:
            self.say(f"The figure was not written: {error}")
            return False
        self.path = path
        if self.own_base is not None:
            self.own_base = path.parent
            self.figure = figure
            self._show_text()
        self.say(f"Wrote {path}.{note}")
        self.wrote.emit(f"Wrote the figure {path}")
        return True

    def _write(self, what: str, work: Callable[[Any], Any]) -> bool:
        try:
            scene = self._ready()
        except RecipeError as error:
            self.say(str(error))
            return False
        if scene is None:
            self.say("There is no structure to draw yet.")
            return False
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            drawn = work(scene)
        except Exception as error:  # the drawing library reports in its own classes
            self.say(f"The {what} was not written: {error}")
            return False
        finally:
            QApplication.restoreOverrideCursor()
        where = drawn.files[0] if len(drawn.files) == 1 else drawn.files[0].parent
        self.say("  |  ".join([f"Wrote {where}", *drawn.notes]))
        for path in drawn.files[:3]:
            self.wrote.emit(f"Wrote {path}")
        for note in drawn.notes:
            self.wrote.emit(f"  {note}")
        return True

    def export_image(self, path: Path) -> bool:
        """Write the picture; the ending of the name gives the format."""
        figure = self.figure
        named = format_of(path)
        if named in FORMATS and named != figure.output.format:
            figure = with_changes(figure, {"output": {"format": named}})
        return self._write("image", lambda scene: draw_figure(scene, figure, path))

    def export_movie(self, path: Path) -> bool:
        return self._write("movie", lambda scene: write_movie(scene, self.figure, path))

    def export_geometry(self, path: Path) -> bool:
        return self._write("geometry", lambda scene: write_geometry(scene, self.figure, path))

    def _open(self) -> None:
        chosen, _ = QFileDialog.getOpenFileName(
            self, "Open a figure", self._folder(), "Figure files (*.yaml *.yml)"
        )
        if chosen:
            self.open_figure(Path(chosen))

    def _save(self) -> None:
        start = str(self.path) if self.path else os.path.join(self._folder(), "figure.yaml")
        chosen, _ = QFileDialog.getSaveFileName(
            self, "Save the figure", start, "Figure files (*.yaml)"
        )
        if chosen:
            self.save_figure(Path(chosen))

    def _save_image(self) -> None:
        form = self.figure.output.format
        filters = ";;".join(
            [IMAGE_FILTERS[form], *(IMAGE_FILTERS[f] for f in FORMATS if f != form)]
        )
        stem = self.path.stem if self.path else "figure"
        start = os.path.join(self._folder(), stem + ENDINGS[form])
        chosen, _ = QFileDialog.getSaveFileName(self, "Save the image", start, filters)
        if chosen:
            self.export_image(Path(chosen))

    def _save_movie(self) -> None:
        chosen, _ = QFileDialog.getSaveFileName(
            self, "Save the movie", os.path.join(self._folder(), "turn.gif"),
            "Animated GIF (*.gif);;MP4 video, needs imageio with ffmpeg (*.mp4)",
        )  # fmt: skip
        if chosen:
            self.export_movie(Path(chosen))

    def _save_geometry(self) -> None:
        endings = {"gltf": "*.glb *.gltf", "obj": "*.obj", "vrml": "*.wrl", "x3d": "*.x3d",
                   "pdb": "*.pdb"}  # fmt: skip
        filters = ";;".join(f"{name.upper()} ({endings[name]})" for name in GEOMETRY_FORMATS)
        chosen, _ = QFileDialog.getSaveFileName(
            self, "Save the geometry", os.path.join(self._folder(), "model.glb"), filters
        )
        if chosen:
            self.export_geometry(Path(chosen))

    def shutdown(self) -> None:
        self._timer.stop()
        self._drawer.close()
