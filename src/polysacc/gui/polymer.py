"""The form for a polysaccharide described by its backbone and side chains.

The form holds the ``polymer`` structure of a recipe as plain data. The parts
of a sequence are put together from lists of residues and positions; the
sequence itself is written by ``polysacc.recipe.generate_sequence``.
"""

from __future__ import annotations

from typing import Any

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QGuiApplication, QTextOption
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QMenu,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from polysacc.gui.panels import _combo, _real, _row, _select, _spin
from polysacc.recipe import RecipeError, generate_sequence, parse_recipe, polymer_values

ARRANGEMENTS = {
    "random": "at random, in the ratio of the shares",
    "blocks": "in blocks",
    "alternating": "in turn",
}
AMOUNTS = {
    "fraction": "Fraction of the residues that can carry it",
    "count": "Number of side chains",
    "positions": "Exact residues of the backbone",
}


class UnitEditor(QWidget):
    """A part of a sequence, put together from residues and positions.

    A residue is chosen from the list with the position it is bonded to, and
    added at the end of the text; the text can also be typed.
    """

    changed = Signal()

    def __init__(self, options: dict[str, Any], *, groups: bool = True) -> None:
        super().__init__()
        residues = options["residues"]
        self._tokens = {key: entry["token"] for key, entry in residues.items()}
        self.residue = _combo({key: entry["name"] for key, entry in residues.items()})
        self.residue.setToolTip("The residue to add")
        self.position = QComboBox()
        positions = sorted({p for entry in residues.values() for p in entry["positions"]})
        for position in positions:
            self.position.addItem(f"to position {position}", position)
        self.position.setToolTip(
            "The position of the next residue (to the right) that this residue is bonded to"
        )
        self.text = QLineEdit()
        self.text.setPlaceholderText("add residues from the list, or type, as in DGlcpa1-6")
        add = QPushButton("Add residue")
        add.clicked.connect(self._add)
        back = QPushButton("Remove last")
        back.clicked.connect(self._back)
        buttons: list[QWidget] = [self.residue, self.position, add, back]
        if groups:
            opening = QPushButton("[ side group")
            opening.setToolTip(
                "Start a side group: the residues up to ']' hang on the residue added after it"
            )
            opening.clicked.connect(lambda: self.text.setText(self.text.text() + "["))
            closing = QPushButton("]")
            closing.clicked.connect(lambda: self.text.setText(self.text.text() + "]"))
            buttons += [opening, closing]
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(_row(*buttons))
        layout.addWidget(self.text)
        self.text.textChanged.connect(self.changed)

    def _add(self) -> None:
        token = self._tokens[self.residue.currentData()]
        self.text.setText(f"{self.text.text()}{token}1-{self.position.currentData()}")

    def _back(self) -> None:
        text = self.text.text()
        if text.endswith(("[", "]")):
            self.text.setText(text[:-1])
            return
        # a residue starts with D or L followed by a capital letter
        starts = [
            n
            for n in range(len(text) - 1)
            if text[n] in "DL"
            and text[n + 1].isupper()
            and (n == 0 or text[n - 1] in "[]0123456789")
        ]
        self.text.setText(text[: starts[-1]] if starts else "")

    def value(self) -> str:
        return "".join(self.text.text().split())

    def set_value(self, text: str | None) -> None:
        self.text.setText(text or "")


class _Dialog(QDialog):
    def _buttons(self) -> QDialogButtonBox:
        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        return buttons

    def _needed(self) -> UnitEditor:
        """The field that must not be left empty."""
        raise NotImplementedError

    def accept(self) -> None:
        field = self._needed()
        if not field.value():
            # an entry without it would be a recipe that cannot be read
            field.text.setPlaceholderText("needed: choose a residue, or type the unit")
            field.text.setFocus()
            return
        super().accept()


class UnitDialog(_Dialog):
    """One kind of repeating unit of the backbone, and its share."""

    def __init__(
        self, options: dict[str, Any], unit: dict[str, Any] | None, parent: QWidget | None = None
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("Backbone unit")
        self.unit = UnitEditor(options)
        self.share = _real(0.01, 1000.0, 1.0, step=0.5)
        self.share.setToolTip(
            "The part of this unit among the units of the backbone, relative to the shares "
            "of the other units: 2 and 1 give two of this for one of the other"
        )
        note = QLabel(
            "The repeating unit, from left to right towards the reducing end. One residue "
            "(DGlcpa1-6) or several (DGlcpa1-4DGlcpa1-4DGlcpa1-6); a side group that every "
            "unit carries is written in brackets before its residue ([DXylpa1-6]DGlcpb1-4)."
        )
        note.setWordWrap(True)
        form = QFormLayout(self)
        form.addRow(note)
        form.addRow("Unit", self.unit)
        self.block = _spin(0, 100000, 0)
        self.block.setSpecialValueText("as set for the polymer")
        self.block.setToolTip(
            "Units of this kind in one block, where mixed units are placed in blocks"
        )
        form.addRow("Share", self.share)
        form.addRow("Units per block", self.block)
        form.addRow(self._buttons())
        if unit is not None:
            self.unit.set_value(unit["unit"])
            self.share.setValue(unit.get("share", 1.0))
            self.block.setValue(unit.get("block") or 0)

    def _needed(self) -> UnitEditor:
        return self.unit

    def value(self) -> dict[str, Any]:
        unit: dict[str, Any] = {"unit": self.unit.value(), "share": self.share.value()}
        if self.block.value():
            unit["block"] = self.block.value()
        return unit


class BranchDialog(_Dialog):
    """One kind of side chain: what it is, where it goes and how many."""

    def __init__(
        self, options: dict[str, Any], branch: dict[str, Any] | None, parent: QWidget | None = None
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("Side chain")
        self.link = UnitEditor(options, groups=False)
        self.link.setToolTip(
            "The residue bonded to the chain; its position is the branching position "
            "(DGlcpa1-3: bonded to position 3 of the residue that carries it)"
        )
        self.extension = UnitEditor(options, groups=False)
        self.extension.setToolTip(
            "The unit repeated in front of the first residue in side chains longer than 1"
        )
        self.shortest = _spin(1, 9999, 1)
        self.longest = _spin(1, 9999, 1)
        self.amount = QComboBox()
        for key, label in AMOUNTS.items():
            self.amount.addItem(label, key)
        self.fraction = _real(0.0, 1.0, 0.05, decimals=3, step=0.01)
        self.count = _spin(0, 99999, 1)
        self.positions = QLineEdit()
        self.positions.setPlaceholderText("residue numbers of the backbone, as in 3 9 15")
        self.pattern = QComboBox()
        self.pattern.addItem("at random (with the seed)", "random")
        self.pattern.addItem("evenly along the chain", "uniform")
        self.spacing = _spin(0, 9999, 0)
        self.spacing.setToolTip("Smallest number of residues between two branch points")
        self.generations = _spin(1, 20, 1)
        self.generations.setToolTip(
            "1: side chains on the backbone only. 2: the side chains carry side chains of "
            "the same kind in the same amount, and so on (branches on branches)"
        )
        self.on = QLineEdit()
        self.on.setPlaceholderText("any residue with the position free")
        self.on.setToolTip("Residue ids that may carry the side chain, as in bDManp aDManp")
        form = QFormLayout(self)
        form.addRow("First residue and branching position", self.link)
        form.addRow("Repeated unit of longer side chains", self.extension)
        form.addRow("Units per side chain", _row(self.shortest, QLabel("to"), self.longest))
        form.addRow("Amount given as", self.amount)
        form.addRow("Fraction", self.fraction)
        form.addRow("Number", self.count)
        form.addRow("Residues", self.positions)
        form.addRow("Placed", self.pattern)
        form.addRow("Residues between branch points", self.spacing)
        form.addRow("Generations", self.generations)
        form.addRow("Only on the residues", self.on)
        form.addRow(self._buttons())
        self._form = form
        self.amount.currentIndexChanged.connect(self._amount_changed)
        self.shortest.valueChanged.connect(
            lambda value: self.longest.setValue(max(value, self.longest.value()))
        )
        if branch is not None:
            self._load(branch)
        self._amount_changed()

    def _needed(self) -> UnitEditor:
        return self.link

    def _amount_changed(self) -> None:
        kind = self.amount.currentData()
        for key, widget in (
            ("fraction", self.fraction),
            ("count", self.count),
            ("positions", self.positions),
        ):
            self._form.setRowVisible(widget, key == kind)
        exact = kind == "positions"
        self.pattern.setEnabled(not exact)
        self.spacing.setEnabled(not exact)
        self.generations.setEnabled(not exact)

    def _load(self, branch: dict[str, Any]) -> None:
        self.link.set_value(branch["link"])
        self.extension.set_value(branch.get("extension"))
        length = branch.get("length", 1)
        low, high = (length, length) if isinstance(length, int) else length
        self.longest.setValue(high)
        self.shortest.setValue(low)
        for key in AMOUNTS:
            if branch.get(key) is not None:
                _select(self.amount, key)
        self.fraction.setValue(branch.get("fraction") or 0.0)
        self.count.setValue(branch.get("count") or 0)
        self.positions.setText(" ".join(str(n) for n in branch.get("positions") or ()))
        _select(self.pattern, branch.get("pattern", "random"))
        self.spacing.setValue(branch.get("spacing", 0))
        self.generations.setValue(branch.get("generations", 1))
        self.on.setText(" ".join(branch.get("on") or ()))

    def value(self) -> dict[str, Any]:
        branch: dict[str, Any] = {"link": self.link.value()}
        if self.extension.value():
            branch["extension"] = self.extension.value()
        low, high = self.shortest.value(), max(self.shortest.value(), self.longest.value())
        branch["length"] = low if low == high else [low, high]
        kind = self.amount.currentData()
        if kind == "fraction":
            branch["fraction"] = self.fraction.value()
        elif kind == "count":
            branch["count"] = self.count.value()
        else:
            words = self.positions.text().replace(",", " ").split()
            # what is not a number is taken out of the field, where it can be seen
            numbers = [word for word in words if word.isdigit()]
            if numbers != words:
                self.positions.setText(" ".join(numbers))
            branch["positions"] = [int(word) for word in numbers]
        if kind != "positions":
            branch["pattern"] = self.pattern.currentData()
            branch["spacing"] = self.spacing.value()
            branch["generations"] = self.generations.value()
        if self.on.text().split():
            branch["on"] = self.on.text().replace(",", " ").split()
        return branch


def describe_unit(unit: dict[str, Any]) -> str:
    block = f", blocks of {unit['block']}" if unit.get("block") else ""
    return f"{unit['unit']}    share {unit.get('share', 1.0):g}{block}"


def describe_branch(branch: dict[str, Any]) -> str:
    length = branch.get("length", 1)
    size = f"{length}" if isinstance(length, int) else f"{length[0]} to {length[1]}"
    text = f"{branch['link']}"
    if branch.get("extension"):
        text += f" extended by {branch['extension']}"
    text += f", {size} units"
    if branch.get("fraction") is not None:
        text += f"; on a fraction of {branch['fraction']:g}"
    elif branch.get("count") is not None:
        text += f"; {branch['count']} of them"
    else:
        text += "; on residues " + " ".join(str(n) for n in branch.get("positions") or ())
    if branch.get("generations", 1) > 1:
        text += f"; {branch['generations']} generations"
    if branch.get("on"):
        text += "; only on " + " ".join(branch["on"])
    return text


class _Entries(QWidget):
    """A list of entries with buttons to add, change and remove them."""

    changed = Signal()

    def __init__(self, describe: Any, dialog: Any, options: dict[str, Any], what: str) -> None:
        super().__init__()
        self._describe, self._dialog, self._options = describe, dialog, options
        self.entries: list[dict[str, Any]] = []
        self.list = QListWidget()
        self.list.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.list.setMinimumHeight(70)
        self.list.setWordWrap(True)
        self.list.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.list.setMaximumHeight(110)
        self.list.itemDoubleClicked.connect(lambda _item: self._edit())
        self.list.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.list.customContextMenuRequested.connect(self._menu_at)
        self._what = what
        add = QPushButton(f"Add {what}...")
        edit = QPushButton("Change...")
        remove = QPushButton("Remove")
        add.clicked.connect(self._add)
        edit.clicked.connect(self._edit)
        remove.clicked.connect(self._remove)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.list)
        layout.addWidget(_row(add, edit, remove))

    def set_entries(self, entries: list[dict[str, Any]]) -> None:
        self.entries = [dict(entry) for entry in entries]
        self.list.clear()
        self.list.addItems([self._describe(entry) for entry in self.entries])
        self.changed.emit()

    def ask(self, entry: dict[str, Any] | None) -> dict[str, Any] | None:
        dialog = self._dialog(self._options, entry, self)
        if dialog.exec() != QDialog.DialogCode.Accepted:
            return None
        value: dict[str, Any] = dialog.value()
        return value

    def _add(self) -> None:
        entry = self.ask(None)
        if entry is not None:
            self.set_entries([*self.entries, entry])

    def _edit(self) -> None:
        row = self.list.currentRow()
        if row < 0:
            return
        entry = self.ask(self.entries[row])
        if entry is not None:
            self.set_entries([*self.entries[:row], entry, *self.entries[row + 1 :]])
            self.list.setCurrentRow(row)

    def _remove(self) -> None:
        row = self.list.currentRow()
        if row < 0:
            row = len(self.entries) - 1
        if row >= 0:
            self.set_entries([*self.entries[:row], *self.entries[row + 1 :]])

    def menu(self, row: int) -> QMenu:
        """What can be done with the entry of a row (or, with -1, with the
        list): the menu of a right click."""
        menu = QMenu(self.list)
        if 0 <= row < len(self.entries):
            self.list.setCurrentRow(row)
            menu.addAction("Change...", self._edit)
            menu.addAction("Remove", self._remove)
            menu.addSeparator()
        menu.addAction(f"Add {self._what}...", self._add)
        return menu

    def _menu_at(self, point: Any) -> None:
        item = self.list.itemAt(point)
        row = -1 if item is None else self.list.row(item)
        self.menu(row).exec(self.list.viewport().mapToGlobal(point))


class PolymerForm(QWidget):
    """The backbone, the side chains and the sequence they give."""

    changed = Signal()

    def __init__(self, options: dict[str, Any]) -> None:
        super().__init__()
        self._options = options
        self._seed = 0
        self._loading = False
        named = options["polysaccharides"]
        self.named = _combo(
            {key: entry["name"] for key, entry in named.items()}, none="(own description)"
        )
        self.named.setToolTip(
            "A named polysaccharide fills the form with the numbers of a published analysis; "
            "every one of them can then be changed"
        )
        # a box that scrolls: the description and sources of some are long
        self.about = QPlainTextEdit()
        self.about.setReadOnly(True)
        self.about.setFixedHeight(96)
        self.backbone = _Entries(describe_unit, UnitDialog, options, "unit")
        self.length = _spin(1, 100000, 20)
        self.length.setSuffix(" units")
        self.arrangement = QComboBox()
        for key, label in ARRANGEMENTS.items():
            self.arrangement.addItem(label, key)
        self.block_length = _spin(1, 100000, 4)
        self.block_length.setSuffix(" units per block")
        self.branches = _Entries(describe_branch, BranchDialog, options, "side chain")
        self.end = QComboBox()
        self.end.addItem("free reducing end (-OH)", "OH")
        self.end.addItem("methyl glycoside (-OME)", "OME")
        self.result = QPlainTextEdit()
        self.result.setReadOnly(True)
        self.result.setWordWrapMode(QTextOption.WrapMode.WrapAnywhere)
        self.result.setMaximumHeight(110)
        self.result.setPlaceholderText("the sequence appears here")
        self.sequence: str = ""
        copy = QPushButton("Copy the sequence")
        copy.clicked.connect(lambda: QGuiApplication.clipboard().setText(self.sequence))

        form = QFormLayout(self)
        form.setContentsMargins(0, 0, 0, 0)
        form.addRow("Polysaccharide", self.named)
        form.addRow("About it", self.about)
        form.addRow("Backbone units", self.backbone)
        form.addRow("Length of the backbone", self.length)
        form.addRow("Mixed units are placed", _row(self.arrangement, self.block_length))
        form.addRow("Side chains", self.branches)
        form.addRow("End", self.end)
        form.addRow("Sequence", self.result)
        form.addRow("", copy)

        self.named.currentIndexChanged.connect(self._named_changed)
        for signal in (
            self.backbone.changed,
            self.branches.changed,
            self.length.valueChanged,
            self.arrangement.currentIndexChanged,
            self.block_length.valueChanged,
            self.end.currentIndexChanged,
        ):
            signal.connect(self._changed)
        self._named_changed()

    def set_seed(self, seed: int) -> None:
        """The seed of the project, which decides what is random in the sequence."""
        if seed != self._seed:
            self._seed = seed
            self._show()

    def _named_changed(self) -> None:
        entry = self._options["polysaccharides"].get(self.named.currentData())
        if entry is None:
            self.about.setPlainText(
                "Give the units of the backbone, their number, and the side chains."
            )
        else:
            search = entry["torsion_search"]
            parts = [
                entry["description"],
                entry["note"],
                search
                and "With the starting torsions of its linkages it folds onto itself: it is "
                f"built with a torsion search (clearance {search['clearance']:g} A) unless a "
                "coil or another search is set below.",
                "Source: " + "; ".join(entry["sources"]),
            ]
            self.about.setPlainText("\n".join(part for part in parts if part))
            if not self._loading:
                self._fill(entry["values"])
        if not self._loading:
            self._changed()

    def _fill(self, values: dict[str, Any]) -> None:
        was = self._loading
        self._loading = True
        self.backbone.set_entries(list(values.get("backbone") or []))
        self.branches.set_entries(list(values.get("branches") or []))
        if values.get("length") is not None:
            self.length.setValue(values["length"])
        _select(self.arrangement, values.get("arrangement") or "random")
        self.block_length.setValue(values.get("block_length") or 4)
        self._loading = was

    def _changed(self) -> None:
        mixed = len(self.backbone.entries) > 1
        self.arrangement.setEnabled(mixed)
        self.block_length.setEnabled(mixed and self.arrangement.currentData() == "blocks")
        if self._loading:
            return
        self._show()
        self.changed.emit()

    def _show(self) -> None:
        """Write the sequence of the form as it is, or say why there is none."""
        self.sequence = ""
        try:
            recipe = parse_recipe({"seed": self._seed, "structure": self.data()})
            made = generate_sequence(recipe).record
        except (RecipeError, ValueError) as error:
            self.result.setPlainText(f"No sequence yet: {error}")
            return
        self.sequence = made["sequence"]
        self.result.setPlainText(
            f"{made['residues']} residues, {made['branch_points']} branch points "
            f"({made['degree_of_branching']:.3f} per residue)\n{made['sequence']}"
        )

    def data(self) -> dict[str, Any]:
        polymer: dict[str, Any] = {"type": "polymer"}
        if self.named.currentData() is not None:
            polymer["polysaccharide"] = self.named.currentData()
        polymer["backbone"] = [dict(entry) for entry in self.backbone.entries]
        polymer["length"] = self.length.value()
        if len(self.backbone.entries) > 1:
            polymer["arrangement"] = self.arrangement.currentData()
            if polymer["arrangement"] == "blocks":
                polymer["block_length"] = self.block_length.value()
        polymer["branches"] = [dict(entry) for entry in self.branches.entries]
        polymer["end"] = self.end.currentData()
        if "polysaccharide" not in polymer:
            # what a recipe leaves out: units placed at random, no side chains
            if polymer.get("arrangement") == "random":
                del polymer["arrangement"]
            if not polymer["branches"]:
                del polymer["branches"]
        else:
            # a recipe names only what differs from the named polysaccharide
            try:
                full = polymer_values(parse_recipe({"structure": polymer}))
            except (RecipeError, ValueError):
                return polymer
            for key in ("backbone", "length", "arrangement", "block_length", "branches"):
                rest = {k: v for k, v in polymer.items() if k != key}
                if key in polymer and polymer_values(parse_recipe({"structure": rest})) == full:
                    polymer = rest
        return polymer

    def load(self, structure: dict[str, Any]) -> None:
        self._loading = True
        named = structure.get("polysaccharide")
        _select(self.named, named)
        values: dict[str, Any] = {}
        if named in self._options["polysaccharides"]:
            values = dict(self._options["polysaccharides"][named]["values"])
        # what the recipe gives replaces the value of the named polysaccharide
        for key in ("backbone", "length", "arrangement", "block_length", "branches"):
            if structure.get(key) is not None:
                values[key] = structure[key]
        self._fill(values)
        _select(self.end, structure.get("end", "OH"))
        self._loading = False
        self._changed()
