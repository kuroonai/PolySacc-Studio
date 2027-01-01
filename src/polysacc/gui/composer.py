"""The page on which a system of several components is put together: the
list of components, where each goes, the box, the region of the solvent and
the ions. It edits the keys ``components``, ``box``, ``placement`` and
``ions`` of a recipe and the region of ``solvate``; nothing is computed here.
"""

from __future__ import annotations

import copy
import functools
import re
from typing import Any

from PySide6.QtCore import QMimeData, Qt, Signal
from PySide6.QtGui import (
    QColor,
    QDragEnterEvent,
    QDragMoveEvent,
    QDropEvent,
    QKeySequence,
    QShortcut,
)
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from polysacc.gui.panels import Number
from polysacc.recipe import bundle_components

# what a dragged kind of component carries, as text
MIME_PREFIX = "polysacc-component:"
KINDS = {
    "slab": "Surface (slab)",
    "crystal": "Crystal",
    "chain": "Chain",
    "polymer": "Polysaccharide",
}
REGIONS = (
    ("all", "The whole box"),
    ("between", "Between two components"),
    ("above", "Above a component"),
    ("below", "Below a component"),
    ("z", "A range of heights (z)"),
)
WARNING = QColor(200, 40, 40)


def dragged_kind(data: QMimeData) -> str | None:
    """The kind of component a drag carries, or ``None`` for another drag."""
    text = data.text() if data.hasText() else ""
    kind = text[len(MIME_PREFIX) :] if text.startswith(MIME_PREFIX) else None
    return kind if kind in KINDS else None


def _number(low: float, high: float, value: float, step: float = 1.0) -> Number:
    box = Number(2)
    box.setRange(low, high)
    box.setSingleStep(step)
    box.setValue(value)
    return box


def _line(*widgets: QWidget) -> QWidget:
    holder = QWidget()
    layout = QHBoxLayout(holder)
    layout.setContentsMargins(0, 0, 0, 0)
    for widget in widgets:
        layout.addWidget(widget)
    layout.addStretch(1)
    return holder


class Palette(QListWidget):
    """The kinds of component, to drag into the list or the 3D view."""

    def __init__(self) -> None:
        super().__init__()
        self.setFlow(QListWidget.Flow.LeftToRight)
        self.setFixedHeight(34)
        self.setDragEnabled(True)
        self.setToolTip(
            "Drag a kind of component into the list below or into the 3D view, or double-click it"
        )
        for kind, label in KINDS.items():
            item = QListWidgetItem("+ " + label)
            item.setData(Qt.ItemDataRole.UserRole, kind)
            self.addItem(item)

    def mimeData(self, items: Any) -> QMimeData:
        data = QMimeData()
        if items:
            data.setText(MIME_PREFIX + str(items[0].data(Qt.ItemDataRole.UserRole)))
        return data


class ComponentList(QListWidget):
    """The components of the system; a kind dropped on it is added."""

    dropped = Signal(str)

    def __init__(self) -> None:
        super().__init__()
        self.setAcceptDrops(True)
        self.setMinimumHeight(110)

    def dragEnterEvent(self, event: QDragEnterEvent) -> None:
        if dragged_kind(event.mimeData()) is not None:
            event.acceptProposedAction()

    def dragMoveEvent(self, event: QDragMoveEvent) -> None:
        if dragged_kind(event.mimeData()) is not None:
            event.acceptProposedAction()

    def dropEvent(self, event: QDropEvent) -> None:
        kind = dragged_kind(event.mimeData())
        if kind is not None:
            event.acceptProposedAction()
            self.dropped.emit(kind)


class RegionEditor(QWidget):
    """A part of the box along its height: all of it, the space between,
    above or below pinned components, or two heights."""

    changed = Signal()

    def __init__(self) -> None:
        super().__init__()
        self.kind = QComboBox()
        for key, label in REGIONS:
            self.kind.addItem(label, key)
        self.first = QComboBox()
        self.second = QComboBox()
        self.low = _number(0.0, 100000.0, 0.0)
        self.high = _number(0.0, 100000.0, 20.0)
        for height in (self.low, self.high):
            height.as_length()
        self.first.setToolTip("A pinned component")
        self.second.setToolTip("A pinned component; the space goes up from the first to this one")
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.kind)
        self._and = QLabel("and")
        self._names = _line(self.first, self._and, self.second)
        self._heights = _line(QLabel("from"), self.low, QLabel("to"), self.high)
        layout.addWidget(self._names)
        layout.addWidget(self._heights)
        self.kind.currentIndexChanged.connect(self._kind_changed)
        for name in (self.first, self.second):
            name.currentIndexChanged.connect(self.changed)
        for number in (self.low, self.high):
            number.valueChanged.connect(self.changed)
        self._kind_changed()

    def _kind_changed(self) -> None:
        kind = self.kind.currentData()
        self._names.setVisible(kind in ("between", "above", "below"))
        self.second.setVisible(kind == "between")
        self._and.setVisible(kind == "between")
        self._heights.setVisible(kind == "z")
        self.changed.emit()

    def set_names(self, names: list[str]) -> None:
        """The pinned components that can be named; a name that is chosen is kept."""
        for box in (self.first, self.second):
            chosen = box.currentText()
            box.blockSignals(True)
            box.clear()
            box.addItems(names)
            if chosen and chosen not in names:
                box.addItem(chosen)
            if chosen:
                box.setCurrentText(chosen)
            box.blockSignals(False)
        if self.second.count() > 1 and self.second.currentText() == self.first.currentText():
            self.second.setCurrentIndex(1 if self.first.currentIndex() == 0 else 0)

    def data(self) -> dict[str, Any] | None:
        kind = self.kind.currentData()
        if kind == "all":
            return None
        if kind == "z":
            return {"z": [self.low.value(), self.high.value()]}
        if kind == "between":
            return {"between": [self.first.currentText(), self.second.currentText()]}
        return {kind: self.first.currentText()}

    def renamed(self, old: str, new: str | None) -> None:
        """A pinned component has another name, or (None) is gone: a region
        that named it follows, or becomes the whole box."""
        region = self.data() or {}
        named = [
            v for value in region.values() for v in (value if isinstance(value, list) else [value])
        ]
        if old not in named:
            return
        for box in (self.first, self.second):
            box.blockSignals(True)
            index = box.findText(old)
            if index >= 0 and new is not None:
                box.setItemText(index, new)
            elif index >= 0:
                box.removeItem(index)
            box.blockSignals(False)
        if new is None:
            self.load(None)

    def load(self, region: dict[str, Any] | None) -> None:
        region = {key: value for key, value in (region or {}).items() if value is not None}
        kind = next(iter(region), "all")
        self.blockSignals(True)
        self.kind.setCurrentIndex(max(self.kind.findData(kind), 0))
        if kind == "z":
            self.low.setValue(region["z"][0])
            self.high.setValue(region["z"][1])
        elif kind == "between":
            for box, name in zip((self.first, self.second), region["between"]):
                if box.findText(name) < 0:
                    box.addItem(name)
                box.setCurrentText(name)
        elif kind in ("above", "below"):
            if self.first.findText(region[kind]) < 0:
                self.first.addItem(region[kind])
            self.first.setCurrentText(region[kind])
        self.blockSignals(False)
        self._kind_changed()


class BundleDialog(QDialog):
    """How many crystals a bundle has, how far apart and in which pattern."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Make a bundle")
        self.count = QSpinBox()
        self.count.setRange(2, 999)
        self.count.setValue(7)
        self.spacing = _number(1.0, 100000.0, 40.0)
        self.spacing.as_length()
        self.spacing.setToolTip("From the centre of one crystal to the centre of the next")
        self.pattern = QComboBox()
        self.pattern.addItem("Hexagonal (seven: one with a ring of six)", "hexagonal")
        self.pattern.addItem("Square (four: two by two)", "square")
        self.pattern.addItem("Row along x", "row")
        self.antiparallel = QCheckBox("every second crystal turned over (antiparallel)")
        note = QLabel(
            "The selected crystal is replaced by this many pinned components with its "
            "structure and groups, named name_1, name_2 and so on. They can be moved one "
            "by one afterwards; crystals that overlap are marked in the tab Layout."
        )
        note.setWordWrap(True)
        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        form = QFormLayout(self)
        form.addRow("Crystals", self.count)
        form.addRow("Centre to centre", self.spacing)
        form.addRow("Pattern", self.pattern)
        form.addRow("", self.antiparallel)
        form.addRow(note)
        form.addRow(buttons)

    def data(self) -> dict[str, Any]:
        return {
            "count": self.count.value(),
            "spacing": self.spacing.value(),
            "pattern": self.pattern.currentData(),
            "antiparallel": self.antiparallel.isChecked(),
        }


class ComposerPanel(QGroupBox):
    """The components of a system and how they are put together."""

    changed = Signal()
    # the component whose design the other pages show: its place in the list, or -1
    selected = Signal(int)
    # a component was added: the kind asked for ("current": the structure the form held)
    added = Signal(str)
    # a component was duplicated: the name of the one it was copied from
    copied = Signal(str)
    # the button that leads to the design of the selected component
    design = Signal()

    def __init__(self, options: dict[str, Any], defaults: Any) -> None:
        super().__init__("Components of the system")
        self._on = False
        self._options = options
        # kind -> (structure, functionalize) of a new component
        self._defaults = defaults
        self.components: list[dict[str, Any]] = []
        self._loading = False
        self._flagged: set[str] = set()

        self.kinds = Palette()
        self.list = ComponentList()
        self.duplicate_button = QPushButton("Duplicate")
        self.bundle_button = QPushButton("Bundle...")
        self.bundle_button.setToolTip(
            "Several of the selected crystal side by side with their chains along z, as "
            "pinned components: a number, a distance from centre to centre and a pattern"
        )
        self.remove_button = QPushButton("Remove")
        self.up_button = QPushButton("Up")
        self.down_button = QPushButton("Down")
        self.design_button = QPushButton("Design this component...")
        self.design_button.setToolTip(
            "Go to the page Structure, which shows the selected component: what it is, "
            "its size, and on the next page its modifications"
        )

        self.name = QLineEdit()
        self.name.setPlaceholderText("a name of your own, such as lower or solute")
        self.name.setToolTip(
            "The name of the component in the list, the plan, the regions and the files "
            "written. Letters, digits, _ . and -; a name that is taken gets a number"
        )
        self.placement = QComboBox()
        self.placement.addItem("Pinned: at the place set here", "pinned")
        self.placement.addItem("Placed at random", "packed")
        self.copies = QSpinBox()
        self.copies.setRange(1, 100000)
        self.identical = QCheckBox("All copies identical")
        self.identical.setToolTip(
            "Off: a coiled chain, a random sequence or a random substitution is built anew "
            "for every copy, so the copies differ"
        )
        self.region = RegionEditor()
        self.position: dict[str, Number] = {}
        self.position_set: dict[str, QCheckBox] = {}
        self.rotation: dict[str, Number] = {}
        for axis in "xyz":
            self.position[axis] = _number(-100000.0, 100000.0, 0.0)
            self.position[axis].as_length()
            self.position_set[axis] = QCheckBox(axis)
            self.position_set[axis].setToolTip(
                "Off: where the component was built, in a direction in which it is "
                "periodic; the middle of the box otherwise"
            )
            self.rotation[axis] = _number(-360.0, 360.0, 0.0, 15.0)
            self.rotation[axis].setSuffix(" deg")
        self.design_note = QLabel(
            "What this component is and its size: page Structure. Its groups: page Modifications."
        )
        self.design_note.setWordWrap(True)

        self.one = QGroupBox("Selected component")
        form = QFormLayout(self.one)
        form.addRow("Name", self.name)
        form.addRow("Placement", self.placement)
        self._pinned_rows = [
            _line(*(w for axis in "xyz" for w in (self.position_set[axis], self.position[axis]))),
            _line(*(w for axis in "xyz" for w in (QLabel(axis), self.rotation[axis]))),
        ]
        self._packed_rows = [_line(self.copies, self.identical), self.region]
        form.addRow("Centre at", self._pinned_rows[0])
        form.addRow("Turned about", self._pinned_rows[1])
        form.addRow("Copies", self._packed_rows[0])
        form.addRow("In", self._packed_rows[1])
        form.addRow(self.design_note)
        self._form = form

        self.box: dict[str, Number] = {}
        self.box_set: dict[str, QCheckBox] = {}
        for axis in "xyz":
            self.box[axis] = _number(1.0, 100000.0, 60.0, 5.0)
            self.box[axis].as_length()
            self.box_set[axis] = QCheckBox(axis)
            self.box_set[axis].setChecked(True)
            self.box_set[axis].setToolTip(
                "Off along a direction in which a pinned component is periodic: the box "
                "has the length of that component there. Off along another direction: "
                "the box is fitted to the pinned components, with the padding below"
            )
        self.padding = _number(0.0, 1000.0, 10.0, 1.0)
        self.padding.as_length()
        self.padding.setToolTip(
            "Free space on each side of the pinned components along a direction whose "
            "box length is not set: the box is what they span there plus twice this"
        )
        self.tolerance = _number(0.1, 10.0, 2.0, 0.1)
        self.tolerance.as_length()
        self.tolerance.setToolTip(
            "No two atoms of different components are closer than this (2.0 A is the "
            "value the Packmol documentation gives as usual)"
        )
        self.attempts = QSpinBox()
        self.attempts.setRange(1, 1000000)
        self.attempts.setValue(1000)
        self.packer = QComboBox()
        self.packer.addItem("Built-in placer", "builtin")
        self.packer.addItem("Packmol (a program you install)", "packmol")
        box_group = QGroupBox("Box and placement")
        box_form = QFormLayout(box_group)
        box_form.addRow(
            "Box lengths",
            _line(*(w for axis in "xyz" for w in (self.box_set[axis], self.box[axis]))),
        )
        box_form.addRow("Padding of a fitted length", self.padding)
        box_form.addRow("Tolerance", self.tolerance)
        box_form.addRow("Tries for a copy", self.attempts)
        box_form.addRow("Placed by", self.packer)

        self.solvent_region = RegionEditor()
        self.neutralize = QCheckBox("Bring the total charge to zero")
        self.salt = QCheckBox("Add salt")
        self.cation = QComboBox()
        self.anion = QComboBox()
        for key, entry in options["ions"].items():
            (self.cation if entry["charge"] > 0 else self.anion).addItem(entry["name"], key)
        self.cation.setCurrentIndex(max(self.cation.findData("sodium"), 0))
        self.anion.setCurrentIndex(max(self.anion.findData("chloride"), 0))
        self.salt_by = QComboBox()
        self.salt_by.addItem("mol/L", "concentration")
        self.salt_by.addItem("formula units", "count")
        self.salt_amount = _number(0.0, 100000.0, 0.15, 0.05)
        wet = QGroupBox("Solvent region and ions")
        wet_form = QFormLayout(wet)
        note = QLabel(
            "Solvent is switched on at the page Force field and files. Ions take the places "
            "of solvent molecules."
        )
        note.setWordWrap(True)
        wet_form.addRow(note)
        wet_form.addRow("Solvent in", self.solvent_region)
        wet_form.addRow(self.neutralize)
        wet_form.addRow(self.salt, _line(self.salt_amount, self.salt_by))
        wet_form.addRow("Ions", _line(self.cation, QLabel("and"), self.anion))

        self.body = QWidget()
        column = QVBoxLayout(self.body)
        column.setContentsMargins(0, 0, 0, 0)
        how = QLabel(
            "Add: double-click a kind or drag it into the list, then type its name.\n"
            "Arrange: tab Layout. What it is: Design this component.\n"
            "More: right-click a component."
        )
        how.setWordWrap(True)
        column.addWidget(how)
        column.addWidget(self.kinds)
        column.addWidget(self.list)
        column.addWidget(
            _line(
                self.design_button,
                self.duplicate_button,
                self.bundle_button,
                self.remove_button,
                self.up_button,
                self.down_button,
            )
        )
        column.addWidget(self.one)
        column.addWidget(box_group)
        column.addWidget(wet)
        outer = QVBoxLayout(self)
        self.intro = QLabel(
            "Choose 'A system of several components' on the page Project to build surfaces, "
            "crystals and chains into one simulation box, with solvent and ions."
        )
        self.intro.setWordWrap(True)
        outer.addWidget(self.intro)
        outer.addWidget(self.body)

        self.toggled.connect(self._toggled)
        self.design_button.clicked.connect(self.design)
        self.kinds.itemDoubleClicked.connect(
            lambda item: self.add(str(item.data(Qt.ItemDataRole.UserRole)))
        )
        self.list.dropped.connect(self.add)
        self.list.currentRowChanged.connect(self._row_changed)
        self.list.itemDoubleClicked.connect(lambda _item: self.rename())
        self.list.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.list.customContextMenuRequested.connect(self._menu_at)
        for keys, slot in (("F2", self.rename), ("Del", self.remove)):
            shortcut = QShortcut(QKeySequence(keys), self.list)
            shortcut.setContext(Qt.ShortcutContext.WidgetShortcut)
            shortcut.activated.connect(slot)
        self.duplicate_button.clicked.connect(self.duplicate)
        self.bundle_button.clicked.connect(lambda: self.bundle())
        self.remove_button.clicked.connect(self.remove)
        self.up_button.clicked.connect(self.move_up)
        self.down_button.clicked.connect(self.move_down)
        self.name.editingFinished.connect(self._edited)
        self.placement.currentIndexChanged.connect(self._edited)
        self.copies.valueChanged.connect(self._edited)
        self.identical.toggled.connect(self._edited)
        self.region.changed.connect(self._edited)
        for axis in "xyz":
            self.position[axis].valueChanged.connect(self._edited)
            self.position_set[axis].toggled.connect(self._edited)
            self.rotation[axis].valueChanged.connect(self._edited)
            self.box[axis].valueChanged.connect(self.changed)
            if axis == "x":
                self.padding.valueChanged.connect(self.changed)
            self.box_set[axis].toggled.connect(self._box_changed)
        for signal in (
            self.tolerance.valueChanged,
            self.attempts.valueChanged,
            self.packer.currentIndexChanged,
            self.solvent_region.changed,
            self.neutralize.toggled,
            self.salt.toggled,
            self.cation.currentIndexChanged,
            self.anion.currentIndexChanged,
            self.salt_by.currentIndexChanged,
            self.salt_amount.valueChanged,
        ):
            signal.connect(self.changed)
        self._toggled(False)
        self._show_selected()

    # ------------------------------------------------------------- the list
    def isChecked(self) -> bool:
        """Whether the form describes a system (chosen on the page Project)."""
        return self._on

    def setChecked(self, on: bool) -> None:
        if on != self._on:
            self._on = on
            self.toggled.emit(on)

    def _toggled(self, on: bool) -> None:
        self.body.setVisible(on)
        self.intro.setVisible(not on)
        if on and not self.components:
            self.add("current")  # the structure the form holds is the first component
            return
        self.selected.emit(self.current() if on else -1)
        self.changed.emit()

    def current(self) -> int:
        return self.list.currentRow() if self.isChecked() else -1

    def names(self, *, pinned: bool = False) -> list[str]:
        return [
            c["name"]
            for c in self.components
            if not pinned or c.get("place", {}).get("pinned") is not None
        ]

    def _label(self, component: dict[str, Any]) -> str:
        structure = component["structure"]
        kind = structure["type"]
        if kind == "crystal" and structure.get("slab"):
            kind = "surface"
        if component.get("place", {}).get("pinned") is not None:
            where = "pinned"
        else:
            where = f"{component.get('copies', 1)} placed at random"
        return f"{component['name']}   ({kind}, {where})"

    def _refresh(self) -> None:
        """The labels of the list and the names the regions can refer to."""
        for row, component in enumerate(self.components):
            item = self.list.item(row)
            item.setText(self._label(component))
            flagged = component["name"] in self._flagged
            item.setForeground(WARNING if flagged else self.palette().text().color())
        pinned = self.names(pinned=True)
        own = self.components[self.list.currentRow()]["name"] if self.current() >= 0 else None
        self.region.set_names([name for name in pinned if name != own])
        self.solvent_region.set_names(pinned)

    def _new_name(self, stem: str) -> str:
        taken = set(self.names())
        if stem not in taken:
            return stem
        number = 2
        while f"{stem}_{number}" in taken:
            number += 1
        return f"{stem}_{number}"

    def add(self, kind: str) -> None:
        """A new component of that kind, selected; a crystal or surface is
        pinned, a chain is placed at random."""
        if not self.isChecked():
            self.blockSignals(True)
            self.setChecked(True)
            self.blockSignals(False)
            self.body.setVisible(True)
            self.intro.setVisible(False)
        structure, functionalize = copy.deepcopy(self._defaults(kind))
        fixed = structure["type"] == "crystal"
        stem = kind
        if kind == "current":
            stem = "slab" if fixed and structure.get("slab") else structure["type"]
        component = {
            "name": self._new_name(stem),
            "structure": structure,
            "functionalize": functionalize,
            "copies": 1,
            "identical": False,
            "place": {"pinned": {"position": [None, None, None], "rotation": [0.0, 0.0, 0.0]}}
            if fixed
            else {},
        }
        self.components.append(component)
        self.list.addItem(self._label(component))
        self.list.setCurrentRow(len(self.components) - 1)
        self._refresh()
        self.changed.emit()
        self.added.emit(kind)
        if kind != "current":
            self.rename()

    def rename(self) -> None:
        """Put the cursor into the name of the selected component, with the
        name selected, so that typing replaces it."""
        if self.current() >= 0:
            self.name.setFocus(Qt.FocusReason.OtherFocusReason)
            self.name.selectAll()

    def menu(self, row: int) -> QMenu:
        """What can be done with the component of a row (or, with -1, with
        the list): the menu of a right click."""
        menu = QMenu(self.list)
        if 0 <= row < len(self.components):
            self.list.setCurrentRow(row)
            menu.addAction("Rename", self.rename)
            menu.addAction("Design this component...", self.design.emit)
            menu.addAction("Duplicate", self.duplicate)
            menu.addAction("Make a bundle of it...", self.bundle).setEnabled(
                self.bundle_problem() is None
            )
            menu.addAction("Move up", self.move_up).setEnabled(row > 0)
            menu.addAction("Move down", self.move_down).setEnabled(row < len(self.components) - 1)
            menu.addAction("Remove", self.remove).setEnabled(len(self.components) > 1)
            menu.addSeparator()
        adding = menu.addMenu("Add")
        for index in range(self.kinds.count()):
            item = self.kinds.item(index)
            kind = str(item.data(Qt.ItemDataRole.UserRole))
            adding.addAction(item.text().lstrip("+ "), functools.partial(self.add, kind))
        return menu

    def _menu_at(self, point: Any) -> None:
        item = self.list.itemAt(point)
        row = -1 if item is None else self.list.row(item)
        self.menu(row).exec(self.list.viewport().mapToGlobal(point))

    def duplicate(self) -> None:
        row = self.current()
        if row < 0:
            return
        component = copy.deepcopy(self.components[row])
        source = component["name"]
        component["name"] = self._new_name(source)
        self.components.append(component)
        self.list.addItem(self._label(component))
        self.list.setCurrentRow(len(self.components) - 1)
        self._refresh()
        self.changed.emit()
        self.copied.emit(source)
        self.rename()

    def bundle_problem(self) -> str | None:
        """Why the selected component cannot be made into a bundle, or ``None``."""
        row = self.current()
        if row < 0:
            return "select a component"
        component = self.components[row]
        structure = component["structure"]
        if structure["type"] != "crystal" or structure.get("slab") or structure.get("up"):
            return (
                "a bundle is made of crystals with their chains along z: not of a chain, a "
                "surface slab or a crystal with a face turned towards z"
            )
        if (component.get("place") or {}).get("pinned") is None:
            return "a bundle is made of a pinned component"
        return None

    def bundle(self, bundle: dict[str, Any] | None = None) -> None:
        """Put several of the selected crystal side by side in its place, as
        pinned components (``bundle``: the keys of a recipe's ``bundle``;
        without it a dialog asks for them)."""
        problem = self.bundle_problem()
        if problem is not None:
            QMessageBox.information(self, "Bundle", problem[0].upper() + problem[1:] + ".")
            return
        if bundle is None:
            dialog = BundleDialog(self)
            if dialog.exec() != QDialog.DialogCode.Accepted:
                return
            bundle = dialog.data()
        row = self.current()
        component = self.components[row]
        position = component["place"]["pinned"].get("position") or [None, None, None]
        # the middle of the bundle: where the crystal is; else the middle of a box
        # length that is set (in a fitted direction only the distances count)
        centre = [
            position[index]
            if position[index] is not None
            else self.box[axis].value() / 2.0
            if self.box_set[axis].isChecked()
            else 0.0
            for index, axis in enumerate("xy")
        ]
        bundle = {**bundle, "center": centre}
        others = [c["name"] for index, c in enumerate(self.components) if index != row]
        try:
            made = bundle_components(component, bundle, others)
        except ValueError as error:
            QMessageBox.warning(self, "Bundle", str(error))
            return
        gone = component["name"]
        for other in self.components:  # a region that named it is the whole box again
            region = (other.get("place") or {}).get("region") or {}
            if any(gone == v or (isinstance(v, list) and gone in v) for v in region.values()):
                other["place"] = {}
        self.solvent_region.renamed(gone, None)
        self.components[row : row + 1] = made
        self._loading = True
        self.list.clear()
        for entry in self.components:
            self.list.addItem(self._label(entry))
        self._loading = False
        self.list.setCurrentRow(row)
        self._row_changed(row)
        self._refresh()
        self.changed.emit()

    def remove(self) -> None:
        row = self.current()
        if row < 0 or len(self.components) < 2:
            return  # a system keeps one component; one structure is chosen on the page Project
        gone = self.components.pop(row)["name"]
        for other in self.components:  # a region that named it is the whole box again
            region = (other.get("place") or {}).get("region") or {}
            if any(gone == v or (isinstance(v, list) and gone in v) for v in region.values()):
                other["place"] = {}
        self.solvent_region.renamed(gone, None)
        self._loading = True
        self.list.takeItem(row)
        self._loading = False
        self.list.setCurrentRow(min(row, len(self.components) - 1))
        self._row_changed(self.list.currentRow())
        self.changed.emit()

    def move_up(self) -> None:
        row = self.current()
        if row < 1:
            return
        self.components[row - 1], self.components[row] = (
            self.components[row],
            self.components[row - 1],
        )
        self._loading = True
        self.list.setCurrentRow(row - 1)
        self._loading = False
        self._refresh()
        self._show_selected()
        self.selected.emit(row - 1)
        self.changed.emit()

    def move_down(self) -> None:
        row = self.current()
        if 0 <= row < len(self.components) - 1:
            self._loading = True
            self.list.setCurrentRow(row + 1)
            self._loading = False
            self.move_up()
            self.list.setCurrentRow(row + 1)

    def select(self, name: str) -> None:
        if name in self.names():
            self.list.setCurrentRow(self.names().index(name))

    def flag(self, names: set[str]) -> None:
        """Mark the components a problem names."""
        self._flagged = set(names)
        if len(self.components) == self.list.count():
            self._refresh()

    # ------------------------------------------------- the selected component
    def _row_changed(self, row: int) -> None:
        if self._loading:
            return
        self._show_selected()
        self._refresh()
        self.selected.emit(row if self.isChecked() else -1)

    def _show_selected(self) -> None:
        row = self.list.currentRow()
        chosen = 0 <= row < len(self.components)
        self.one.setEnabled(chosen)
        for button in (self.design_button, self.duplicate_button):
            button.setEnabled(chosen)
        self.up_button.setEnabled(chosen and row > 0)
        self.down_button.setEnabled(chosen and row < len(self.components) - 1)
        self.remove_button.setEnabled(chosen and len(self.components) > 1)
        if not 0 <= row < len(self.components):
            return
        component = self.components[row]
        place = component.get("place") or {}
        pinned = place.get("pinned")
        self._loading = True
        self.name.setText(component["name"])
        self.placement.setCurrentIndex(0 if pinned is not None else 1)
        self.copies.setValue(component.get("copies", 1))
        self.identical.setChecked(bool(component.get("identical")))
        position = (pinned or {}).get("position") or [None, None, None]
        rotation = (pinned or {}).get("rotation") or [0.0, 0.0, 0.0]
        for index, axis in enumerate("xyz"):
            self.position_set[axis].setChecked(position[index] is not None)
            if position[index] is not None:
                self.position[axis].setValue(position[index])
            self.rotation[axis].setValue(rotation[index])
        own = component["name"]
        self.region.set_names([name for name in self.names(pinned=True) if name != own])
        self.region.load(place.get("region"))
        self._loading = False
        self._rows()

    def _rows(self) -> None:
        pinned = self.placement.currentData() == "pinned"
        for row in self._pinned_rows:
            self._form.setRowVisible(row, pinned)
        for row in self._packed_rows:
            self._form.setRowVisible(row, not pinned)
        for axis in "xyz":
            self.position[axis].setEnabled(self.position_set[axis].isChecked())

    def _edited(self) -> None:
        """The fields of the selected component were changed by hand."""
        row = self.list.currentRow()
        if self._loading or not 0 <= row < len(self.components):
            return
        component = self.components[row]
        old = component["name"]
        # a name as a recipe takes it: letters, digits, _ . -; one of its own
        new = re.sub(r"[^A-Za-z0-9_.-]+", "_", self.name.text().strip()).lstrip(".-") or old
        if new != old and new in self.names():
            new = self._new_name(new)
        if new != self.name.text():
            self.name.setText(new)
        component["name"] = new
        if new != old:  # the regions that named it follow
            for other in self.components:
                region = (other.get("place") or {}).get("region") or {}
                for key, value in list(region.items()):
                    if value == old:
                        region[key] = new
                    elif isinstance(value, list) and old in value:
                        region[key] = [new if v == old else v for v in value]
            self.solvent_region.renamed(old, new)
        if self.placement.currentData() == "pinned":
            component["copies"] = 1
            component["place"] = {
                "pinned": {
                    "position": [
                        self.position[axis].value() if self.position_set[axis].isChecked() else None
                        for axis in "xyz"
                    ],
                    "rotation": [self.rotation[axis].value() for axis in "xyz"],
                }
            }
        else:
            component["copies"] = self.copies.value()
            region = self.region.data()
            component["place"] = {} if region is None else {"region": region}
        component["identical"] = self.identical.isChecked()
        self._rows()
        self._refresh()
        self.changed.emit()

    def set_design(self, structure: dict[str, Any], functionalize: dict[str, Any] | None) -> None:
        """The structure and the modifications of the selected component, as
        the other pages have them now."""
        row = self.current()
        if 0 <= row < len(self.components):
            self.components[row]["structure"] = structure
            self.components[row]["functionalize"] = functionalize
            self._refresh()

    def set_position(self, position: list[float]) -> None:
        """Put the selected pinned component at a place (all three axes)."""
        for axis, value in zip("xyz", position):
            self.position_set[axis].blockSignals(True)
            self.position[axis].blockSignals(True)
            self.position_set[axis].setChecked(True)
            self.position[axis].setValue(value)
            self.position_set[axis].blockSignals(False)
            self.position[axis].blockSignals(False)
        self._edited()

    def move_to(self, name: str, centre: dict[str, float]) -> None:
        """Put a pinned component at a place along the axes given (the others
        stay as they are). The selection and what is being typed are left alone."""
        if name not in self.names():
            return
        row = self.names().index(name)
        pinned = (self.components[row].get("place") or {}).get("pinned")
        if pinned is None:
            return
        position = list(pinned.get("position") or [None, None, None])
        for axis, value in centre.items():
            position["xyz".index(axis)] = float(value)
            if row == self.list.currentRow():
                for widget in (self.position_set[axis], self.position[axis]):
                    widget.blockSignals(True)
                self.position_set[axis].setChecked(True)
                self.position[axis].setValue(value)
                self.position[axis].setEnabled(True)
                for widget in (self.position_set[axis], self.position[axis]):
                    widget.blockSignals(False)
        pinned["position"] = position
        self.changed.emit()

    def set_rotation(self, rotation: list[float] | tuple[float, ...]) -> None:
        for axis, value in zip("xyz", rotation):
            self.rotation[axis].blockSignals(True)
            self.rotation[axis].setValue(value)
            self.rotation[axis].blockSignals(False)
        self._edited()

    def selected_rotation(self) -> list[float]:
        return [self.rotation[axis].value() for axis in "xyz"]

    def movable(self) -> bool:
        """Whether the selected component is pinned, and so can be moved by hand."""
        row = self.current()
        return (
            0 <= row < len(self.components)
            and (self.components[row].get("place") or {}).get("pinned") is not None
        )

    # ---------------------------------------------------------------- the box
    def _box_changed(self) -> None:
        for axis in "xyz":
            self.box[axis].setEnabled(self.box_set[axis].isChecked())
        self.changed.emit()

    def fix_box(self, periodic: tuple[bool, bool, bool] | list[bool]) -> None:
        """Switch off the lengths along which a pinned component is periodic."""
        for axis, fixed in zip("xyz", periodic):
            if fixed and self.box_set[axis].isChecked():
                self.box_set[axis].setChecked(False)

    # ---------------------------------------------------------------- recipe
    def data(self) -> dict[str, Any]:
        """The keys ``components``, ``box``, ``placement`` and ``ions`` of a
        recipe, and under ``within`` the region of the solvent."""
        box = {axis: self.box[axis].value() for axis in "xyz" if self.box_set[axis].isChecked()}
        if self.padding.value() != 10.0:
            box["padding"] = self.padding.value()
        placement = {
            "tolerance": self.tolerance.value(),
            "attempts": self.attempts.value(),
            "packer": self.packer.currentData(),
        }
        ions: dict[str, Any] | None = None
        if self.neutralize.isChecked() or self.salt.isChecked():
            ions = {
                "neutralize": self.neutralize.isChecked(),
                "cation": self.cation.currentData(),
                "anion": self.anion.currentData(),
            }
            if self.salt.isChecked():
                amount: float | int = self.salt_amount.value()
                if self.salt_by.currentData() == "count":
                    amount = round(amount)
                ions["salt"] = {
                    "cation": self.cation.currentData(),
                    "anion": self.anion.currentData(),
                    self.salt_by.currentData(): amount,
                }
        return {
            "components": copy.deepcopy(self.components),
            "box": box or None,
            "placement": None
            if placement == {"tolerance": 2.0, "attempts": 1000, "packer": "builtin"}
            else placement,
            "ions": ions,
            "within": self.solvent_region.data(),
        }

    def load(self, recipe: dict[str, Any]) -> None:
        """Show the system of a recipe; a recipe with one structure switches
        the page off."""
        components = recipe.get("components") or []
        self._loading = True
        self.blockSignals(True)
        self.components = copy.deepcopy(list(components))
        for component in self.components:
            component["place"] = {
                key: value for key, value in (component.get("place") or {}).items() if value
            }
        self._flagged = set()
        self.list.clear()
        for component in self.components:
            self.list.addItem(self._label(component))
        box = recipe.get("box") or {}
        for axis in "xyz":
            self.box_set[axis].setChecked(box.get(axis) is not None or not components)
            # a length the recipe does not give is the usual one, not the last system's
            self.box[axis].setValue(box[axis] if box.get(axis) is not None else 60.0)
            self.box[axis].setEnabled(self.box_set[axis].isChecked())
        self.padding.setValue(box.get("padding", 10.0))
        placement = recipe.get("placement") or {}
        self.tolerance.setValue(placement.get("tolerance", 2.0))
        self.attempts.setValue(placement.get("attempts", 1000))
        self.packer.setCurrentIndex(max(self.packer.findData(placement.get("packer")), 0))
        ions = recipe.get("ions") or {}
        salt = ions.get("salt") or {}
        self.neutralize.setChecked(bool(ions.get("neutralize")))
        self.salt.setChecked(bool(salt))
        for box_, key, usual in (
            (self.cation, "cation", "sodium"),
            (self.anion, "anion", "chloride"),
        ):
            box_.setCurrentIndex(max(box_.findData(salt.get(key) or ions.get(key) or usual), 0))
        if salt.get("count") is not None:
            self.salt_by.setCurrentIndex(1)
            self.salt_amount.setValue(salt["count"])
        else:
            self.salt_by.setCurrentIndex(0)
            self.salt_amount.setValue(salt.get("concentration") or 0.15)
        self.solvent_region.set_names(self.names(pinned=True))
        self.solvent_region.load((recipe.get("solvate") or {}).get("within"))
        self.setChecked(bool(components))
        self.body.setVisible(bool(components))
        self.intro.setVisible(not components)
        self._loading = False
        self.list.setCurrentRow(0 if components else -1)
        self.blockSignals(False)
        self._show_selected()
        if self.components:
            self._refresh()
