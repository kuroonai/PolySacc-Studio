"""The form panels of the main window. Each panel holds one part of a recipe as
plain data: ``load`` fills the widgets, ``data`` reads them back. No panel
builds or checks anything; that is the work of ``polysacc.recipe``.
"""

from __future__ import annotations

from typing import Any

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QValidator
from PySide6.QtWidgets import (
    QAbstractItemView,
    QButtonGroup,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QMenu,
    QPushButton,
    QRadioButton,
    QSpinBox,
    QStackedWidget,
    QTableWidget,
    QVBoxLayout,
    QWidget,
)

from polysacc.gui import units
from polysacc.recipe import count_for, size_steps

ENGINE_LABELS = {
    "gromacs": "GROMACS",
    "charmm": "CHARMM and NAMD",
    "amber": "AMBER",
    "lammps": "LAMMPS",
}
AMOUNTS = (
    ("ds", "Degree of substitution"),
    ("surface_ds", "Surface degree of substitution"),
    ("fraction", "Fraction of the sites in scope"),
    ("count", "Number of sites"),
    ("sites", "Exact sites"),
)


def _spin(low: int, high: int, value: int) -> QSpinBox:
    box = QSpinBox()
    box.setRange(low, high)
    box.setValue(value)
    return box


FACES = ((1, 1, 0), (1, -1, 0), (1, 0, 0), (0, 1, 0))
SIZE_TIP = (
    "The size this count stands for, measured on the crystal. Type a size here and the "
    "count becomes the smallest one that reaches it; the recipe keeps the count."
)


class FaceBox(QComboBox):
    """A choice of crystal faces parallel to the chain axis, with their opposites."""

    def __init__(self) -> None:
        super().__init__()
        for h, k, l in FACES:  # noqa: E741
            self._add((h, k, l))
            self._add((-h, -k, -l))

    def _add(self, hkl: tuple[int, int, int]) -> None:
        self.addItem(f"({hkl[0]} {hkl[1]} {hkl[2]})", list(hkl))

    def face(self) -> list[int]:
        return list(self.currentData())

    def set_face(self, hkl: list[int] | tuple[int, ...]) -> None:
        index = self.findText(f"({hkl[0]} {hkl[1]} {hkl[2]})")
        if index < 0:  # a face from a recipe file that is not in the list
            self._add((hkl[0], hkl[1], hkl[2]))
            index = self.count() - 1
        self.setCurrentIndex(index)


def _top(*widgets: QWidget) -> QWidget:
    """The widgets one below the other at the top of a page, the rest left empty."""
    page = QWidget()
    layout = QVBoxLayout(page)
    layout.setContentsMargins(0, 0, 0, 0)
    for widget in widgets:
        layout.addWidget(widget)
    layout.addStretch(1)
    return page


class Number(QDoubleSpinBox):
    """A number field that holds a value of a recipe as the file has it (six
    decimals) and shows no more decimals than the value has, at least ``shown``.

    After :meth:`as_length` it is a field for a length: it still holds
    angstrom, and shows and takes the unit chosen for the window."""

    def __init__(self, shown: int = 2) -> None:
        super().__init__()
        self._shown = shown
        self._length = False
        self._rounded = False
        self._after = ""
        self.setDecimals(max(6, shown))

    def as_length(self, after: str = "") -> None:
        """Make this a field for a length; ``after`` follows the unit."""
        self._length = True
        self._after = after
        units.register(self)
        self.unit_changed()

    def show_rounded(self) -> None:
        """Show the value with the fewest decimals only: for a value that is
        worked out, not typed."""
        self._rounded = True

    def unit_changed(self) -> None:
        self.setSuffix(f" {units.symbol()}{self._after}")  # also writes the value anew

    def _factor(self) -> float:
        return units.factor() if self._length else 1.0

    def textFromValue(self, value: float) -> str:
        value = round(value / self._factor(), 9)
        shown = self._shown + (1 if self._factor() != 1.0 else 0)
        decimals = shown
        if not self._rounded:
            decimals = next(
                (
                    n
                    for n in range(shown, self.decimals() + 1)
                    if abs(round(value, n) - value) < 5e-10
                ),
                self.decimals() + 1,
            )
        return self.locale().toString(value, "f", decimals)

    def _typed(self, text: str) -> float | None:
        text = text.strip()
        if self.suffix().strip() and text.endswith(self.suffix().strip()):
            text = text[: -len(self.suffix().strip())].strip()
        value, ok = self.locale().toDouble(text)
        return round(value * self._factor(), 9) if ok else None

    def valueFromText(self, text: str) -> float:
        if not self._length:
            return float(super().valueFromText(text))
        value = self._typed(text)
        return self.value() if value is None else value

    def validate(self, text: str, pos: int) -> Any:
        if not self._length:
            return super().validate(text, pos)
        value = self._typed(text)
        if value is not None and self.minimum() <= value <= self.maximum():
            return (QValidator.State.Acceptable, text, pos)
        return (QValidator.State.Intermediate, text, pos)


def _real(low: float, high: float, value: float, decimals: int = 2, step: float = 1.0) -> Any:
    box = Number(decimals)
    box.setRange(low, high)
    box.setSingleStep(step)
    box.setValue(value)
    return box


def _combo(entries: dict[str, str], none: str | None = None) -> QComboBox:
    """A list of ids shown with their names; ``none`` adds an empty choice."""
    box = QComboBox()
    if none is not None:
        box.addItem(none, None)
    for key, label in entries.items():
        box.addItem(f"{label}  [{key}]", key)
    return box


def _select(box: QComboBox, key: Any) -> None:
    index = box.findData(key)
    if index < 0 and key is not None:  # an id from the file that is not known here
        box.addItem(f"{key}  (unknown)", key)
        index = box.count() - 1
    box.setCurrentIndex(max(index, 0))


def _row(*widgets: QWidget) -> QWidget:
    holder = QWidget()
    layout = QHBoxLayout(holder)
    layout.setContentsMargins(0, 0, 0, 0)
    for widget in widgets:
        layout.addWidget(widget)
    layout.addStretch(1)
    return holder


class DirectoryField(QWidget):
    """A path with a button that opens a directory chooser."""

    changed = Signal()

    def __init__(self, placeholder: str = "") -> None:
        super().__init__()
        self.edit = QLineEdit()
        self.edit.setPlaceholderText(placeholder)
        button = QPushButton("Browse...")
        button.clicked.connect(self._browse)
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.edit, 1)
        layout.addWidget(button)
        self.edit.textChanged.connect(self.changed)

    def _browse(self) -> None:
        chosen = QFileDialog.getExistingDirectory(self, "Choose a directory", self.edit.text())
        if chosen:
            self.edit.setText(chosen)

    def text(self) -> str | None:
        return self.edit.text().strip() or None

    def set_text(self, text: str | None) -> None:
        self.edit.setText(text or "")


# ------------------------------------------------------------------ structure
class StructurePanel(QGroupBox):
    """A crystal (cross-section and length) or a molecule from a sequence."""

    changed = Signal()

    def __init__(self, options: dict[str, Any]) -> None:
        super().__init__("Structure")
        self._extra: dict[str, Any] = {}
        self.kind = QComboBox()
        self.kind.addItem("Crystal", "crystal")
        self.kind.addItem("Molecule from a sequence", "chain")
        self.kind.addItem("Polysaccharide from backbone and side chains", "polymer")
        self.crystal = _combo({key: entry["name"] for key, entry in options["crystals"].items()})

        self.by_faces = QRadioButton("Bounded by crystal faces")
        self.by_sheets = QRadioButton("Chains in each sheet")
        self.by_sheets.setToolTip(
            "Any cross-section, sheet by sheet: the number of chains in each layer of "
            "chains parallel to a crystal face, for example 3 4 4 4 3."
        )
        self.by_cells = QRadioButton("Block of unit cells")
        self.by_slab = QRadioButton("Surface slab")
        self.by_slab.setToolTip(
            "A slab with one crystal face as its surface: periodic along the surface, "
            "with the surface at right angles to z. For adsorption on a face."
        )
        self.by_faces.setChecked(True)
        self._section_group = QButtonGroup(self)
        self._section_group.addButton(self.by_faces)
        self._section_group.addButton(self.by_sheets)
        self._section_group.addButton(self.by_cells)
        self._section_group.addButton(self.by_slab)
        self.faces = QTableWidget(0, 5)
        self.faces.setHorizontalHeaderLabels(["h", "k", "l", "layers", "thickness"])
        self.faces.horizontalHeader().setStretchLastSection(True)
        # a cross-section the crystal definition names, as its pairs of faces
        # or as its chains in each sheet
        self.named = QComboBox()
        self.named.setToolTip(
            "A ready-made cross-section that the definition of the crystal names: choosing "
            "one fills in its pairs of faces or its chains in each sheet, which can then "
            "be changed"
        )
        self.named.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToContents)
        self.named.setMinimumContentsLength(22)
        self.named.activated.connect(self._named_chosen)
        self.faces.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.faces.setMinimumHeight(120)
        self.add_face_button = QPushButton("Add faces")
        self.remove_face_button = QPushButton("Remove")
        # the button offers the faces the crystal definition describes
        self._options = options
        self.face_menu = QMenu(self)
        self.add_face_button.setMenu(self.face_menu)
        self.remove_face_button.clicked.connect(self._remove_face)
        faces_page = QWidget()
        faces_layout = QVBoxLayout(faces_page)
        faces_layout.setContentsMargins(0, 0, 0, 0)
        faces_note = QLabel(
            "Each row is a pair of opposite faces (hkl) with chain layers between them. "
            "Type a thickness and the layers become the smallest number that reaches it."
        )
        faces_note.setWordWrap(True)
        faces_layout.addWidget(faces_note)
        faces_layout.addWidget(self.faces)
        faces_layout.addWidget(_row(self.add_face_button, self.remove_face_button))

        self.sheet_face = FaceBox()
        self.sheet_chains = QLineEdit()
        self.sheet_chains.setPlaceholderText("for example  3 4 4 4 3")
        self.sheet_chains.setToolTip(
            "The number of chains in each sheet, one sheet after the other along the "
            "normal of the face"
        )
        self.sheet_shift = QLineEdit()
        self.sheet_shift.setPlaceholderText("none;   for example  0 0 1 0 0")
        self.sheet_shift.setToolTip(
            "Whole chains by which each sheet is moved along itself from the middle, one "
            "number for each sheet; empty for none"
        )
        self.sheet_total = QLabel()
        sheets_note = QLabel(
            "Each number is one sheet of chains parallel to the face. Every sheet lies as "
            "near to the middle as the lattice allows; a shift moves it by whole chains."
        )
        sheets_note.setWordWrap(True)
        sheets_page = _top(
            _row(QLabel("Sheets parallel to:"), self.sheet_face),
            _row(QLabel("Chains in each sheet:"), self.sheet_chains, self.sheet_total),
            _row(QLabel("Shift of each sheet:"), self.sheet_shift),
            sheets_note,
        )

        self.na, self.nb = _spin(1, 999, 4), _spin(1, 999, 4)
        self.periodic_a, self.periodic_b = QCheckBox("periodic along a"), QCheckBox("along b")
        cells_page = _top(
            _row(QLabel("a:"), self.na, QLabel("b:"), self.nb, self.periodic_a, self.periodic_b)
        )
        self.slab_face = FaceBox()
        self.slab_width, self.slab_layers = _spin(1, 999, 4), _spin(1, 999, 4)
        self.slab_width.setToolTip("Cells along the surface, across the chains (periodic)")
        self.slab_layers.setToolTip("Lattice planes of the face through the slab")
        slab_note = QLabel(
            "A slab with this crystal face as its surface, looking along +z: periodic "
            "along the surface (width, in cells across the chains) and a number of "
            "lattice planes thick (layers). Use infinite chains for a surface without ends."
        )
        slab_note.setWordWrap(True)
        self.slab_span = self._size_box(self._slab_span_typed)
        self.slab_thickness = self._size_box(self._slab_thickness_typed)
        slab_page = _top(
            _row(
                QLabel("Surface:"), self.slab_face, QLabel("width:"), self.slab_width,
                QLabel("="), self.slab_span,
            ),
            _row(QLabel("layers:"), self.slab_layers, QLabel("="), self.slab_thickness),
            slab_note,
        )  # fmt: skip
        # one below the other, only one of them shown: the place is as high as
        # the page shown, not as the highest of them
        self._sections = (faces_page, cells_page, slab_page, sheets_page)
        self.section = _top(*self._sections)
        self.turn = QCheckBox("Turn this face towards +z:")
        self.turn.setToolTip(
            "The crystal is turned so that the face looks along +z and the chains run "
            "along x. Without it the chains run along z."
        )
        self.up = FaceBox()
        self.up.setEnabled(False)

        self.by_dp = QRadioButton("Residues per chain")
        self.by_repeats = QRadioButton("Unit cells along the chain")
        self.by_dp.setChecked(True)
        self._length_group = QButtonGroup(self)
        self._length_group.addButton(self.by_dp)
        self._length_group.addButton(self.by_repeats)
        self.dp, self.repeats = _spin(1, 100000, 10), _spin(1, 100000, 5)
        self.periodic_chain = QCheckBox("infinite chains (bonded across the box)")
        self.length = self._size_box(self._length_typed)
        self.padding = _real(0.0, 1000.0, 10.0)
        self.padding.as_length()

        crystal_page = QWidget()
        form = QFormLayout(crystal_page)
        form.setContentsMargins(0, 0, 0, 0)
        form.addRow("Crystal", self.crystal)
        form.addRow(
            "Cross-section",
            _top(self.by_faces, self.by_sheets, self.by_cells, self.by_slab, self.named),
        )
        form.addRow(self.section)
        form.addRow("Orientation", _row(self.turn, self.up))
        length_buttons = QWidget()
        length_layout = QVBoxLayout(length_buttons)
        length_layout.setContentsMargins(0, 0, 0, 0)
        length_layout.addWidget(_row(self.by_dp, self.dp))
        length_layout.addWidget(_row(self.by_repeats, self.repeats))
        length_layout.addWidget(self.periodic_chain)
        length_layout.addWidget(_row(QLabel("Length along the chains:"), self.length))
        form.addRow("Length", length_buttons)
        form.addRow("Space around the crystal", self.padding)

        self.sequence = QLineEdit()
        self.sequence.setPlaceholderText("sequence in condensed notation, see docs/BUILDER.md")
        self.allow_overlap = QCheckBox("build even if atoms come too close")
        # a sequence that is typed, or one written from a description; the
        # options for the shape below are the same for both
        from polysacc.gui.polymer import PolymerForm  # the form uses the helpers above

        self.polymer = PolymerForm(options)
        self._typed = typed = QWidget()
        typed_form = QFormLayout(typed)
        typed_form.setContentsMargins(0, 0, 0, 0)
        typed_form.addRow("Sequence", self.sequence)
        self.sources = QStackedWidget()
        self.sources.addWidget(typed)
        self.sources.addWidget(self.polymer)
        chain_page = QWidget()
        chain_form = QFormLayout(chain_page)
        chain_form.setContentsMargins(0, 0, 0, 0)
        chain_form.addRow(self.sources)
        chain_form.addRow("", self.allow_overlap)
        self.coil = QCheckBox("random coil")
        self.coil.setToolTip(
            "Each linkage torsion (phi, psi) is that of the linkage definition changed by a "
            "random angle of at most the spread; the chain avoids itself. The seed of the "
            "project decides the coil."
        )
        self.coil_spread = _real(0.1, 180.0, 30.0)
        self.coil_spread.setSuffix(" degrees")
        self.coil_clearance = _real(0.1, 20.0, 3.5)
        self.coil_clearance.as_length()
        self.coil_note = QLabel(
            "A coil is a starting shape drawn at random, not an equilibrium conformation: "
            "minimize and equilibrate it. A larger spread gives a more compact coil."
        )
        self.coil_note.setWordWrap(True)
        chain_form.addRow("Shape", self.coil)
        chain_form.addRow("Spread of the torsions", self.coil_spread)
        chain_form.addRow("Clearance", self.coil_clearance)
        chain_form.addRow(self.coil_note)
        self.search = QCheckBox("search for torsions without contacts")
        self.search.setToolTip(
            "Where residues come too close with the torsions of the linkage definitions, "
            "they are turned about their linkages in steps, the smallest turn first, until "
            "they are apart. Nothing is random. Not together with a random coil."
        )
        self.search_step = _real(1.0, 180.0, 30.0)
        self.search_step.setSuffix(" degrees")
        self.search_clearance = _real(0.1, 20.0, 3.0)
        self.search_clearance.as_length()
        chain_form.addRow("Contacts", self.search)
        chain_form.addRow("Step of the search", self.search_step)
        chain_form.addRow("Clearance of the search", self.search_clearance)
        self.coil.toggled.connect(self._coil_changed)
        self.search.toggled.connect(self._coil_changed)
        self._coil_changed()

        self.pages = QStackedWidget()
        self.pages.addWidget(crystal_page)
        self.pages.addWidget(chain_page)
        layout = QFormLayout(self)
        layout.addRow("Type", self.kind)
        layout.addRow(self.pages)

        self.kind.currentIndexChanged.connect(self._kind_changed)
        self.crystal.currentIndexChanged.connect(self._fill_face_menu)
        self._fill_face_menu()
        self._section_group.buttonToggled.connect(self._section_changed)
        self.turn.toggled.connect(self.up.setEnabled)
        self.by_dp.toggled.connect(self._length_changed)
        self._length_changed()
        self._section_changed()
        self.load(self.defaults())
        for signal in (
            self.kind.currentIndexChanged,
            self.crystal.currentIndexChanged,
            self.by_faces.toggled,
            self.by_sheets.toggled,
            self.sheet_face.currentIndexChanged,
            self.sheet_chains.textChanged,
            self.sheet_shift.textChanged,
            self.by_slab.toggled,
            self.slab_face.currentIndexChanged,
            self.slab_width.valueChanged,
            self.slab_layers.valueChanged,
            self.turn.toggled,
            self.up.currentIndexChanged,
            self.by_dp.toggled,
            self.na.valueChanged,
            self.nb.valueChanged,
            self.periodic_a.toggled,
            self.periodic_b.toggled,
            self.dp.valueChanged,
            self.repeats.valueChanged,
            self.periodic_chain.toggled,
            self.padding.valueChanged,
            self.sequence.textChanged,
            self.polymer.changed,
            self.allow_overlap.toggled,
            self.coil.toggled,
            self.coil_spread.valueChanged,
            self.coil_clearance.valueChanged,
            self.search.toggled,
            self.search_step.valueChanged,
            self.search_clearance.valueChanged,
        ):
            signal.connect(self.changed)
        self.changed.connect(self._show_sizes)
        self.sheet_chains.textChanged.connect(self._show_sheets)
        self._show_sizes()

    # ------------------------------------------------- sizes next to the counts
    def _size_box(self, typed: Any) -> Number:
        """A field that shows the size a count stands for; a size typed into
        it sets the count (``typed``)."""
        box: Number = _real(0.0, 1.0e6, 0.0)
        box.show_rounded()
        box.as_length()
        box.setKeyboardTracking(False)
        box.setToolTip(SIZE_TIP)
        box.editingFinished.connect(typed)
        return box

    def _steps(self, hkl: list[int] | None = None) -> dict[str, Any]:
        key = None if hkl is None else (hkl[0], hkl[1], hkl[2])
        return size_steps(str(self.crystal.currentData()), key)

    @staticmethod
    def _show(box: Number, count: int, step: float | None) -> None:
        box.blockSignals(True)
        box.setEnabled(step is not None)
        box.setValue(0.0 if step is None else count * step)
        box.blockSignals(False)

    def _chain_step(self) -> float | None:
        steps = self._steps()
        if steps["repeat"] is None:
            return None
        per_cell = 1 if self.by_repeats.isChecked() else steps["residues"]
        return float(steps["repeat"]) / per_cell

    def _show_sizes(self) -> None:
        """Write next to every count the size it stands for."""
        for row in range(self.faces.rowCount()):
            face = self._face(row)
            box = self.faces.cellWidget(row, 4)
            self._show(box, face[3], self._steps(face[:3])["layer"])  # type: ignore[arg-type]
        slab = self._steps(self.slab_face.face())
        self._show(self.slab_span, self.slab_width.value(), slab["along"])
        self._show(self.slab_thickness, self.slab_layers.value(), slab["plane"])
        count = self.repeats.value() if self.by_repeats.isChecked() else self.dp.value()
        self._show(self.length, count, self._chain_step())

    def _thickness_typed(self) -> None:
        for row in range(self.faces.rowCount()):
            box = self.faces.cellWidget(row, 4)
            if box is not self.sender():
                continue
            step = self._steps(self._face(row)[:3])["layer"]
            if step is not None and box.value() > 0.0:  # type: ignore[attr-defined]
                self.faces.cellWidget(row, 3).setValue(count_for(box.value(), step))  # type: ignore[attr-defined]
        self._show_sizes()

    def _slab_span_typed(self) -> None:
        step = self._steps(self.slab_face.face())["along"]
        if step is not None and self.slab_span.value() > 0.0:
            self.slab_width.setValue(count_for(self.slab_span.value(), step))
        self._show_sizes()

    def _slab_thickness_typed(self) -> None:
        step = self._steps(self.slab_face.face())["plane"]
        if step is not None and self.slab_thickness.value() > 0.0:
            self.slab_layers.setValue(count_for(self.slab_thickness.value(), step))
        self._show_sizes()

    def _length_typed(self) -> None:
        step = self._chain_step()
        if step is not None and self.length.value() > 0.0:
            count = count_for(self.length.value(), step)
            (self.repeats if self.by_repeats.isChecked() else self.dp).setValue(count)
        self._show_sizes()

    def _named_chosen(self, index: int) -> None:
        section = self.named.itemData(index)
        self.named.setCurrentIndex(0)
        if not section:
            return
        if section.get("sheets"):
            self.set_sheets(section["sheets"])
        else:
            self.by_faces.setChecked(True)
            self.set_faces(section["faces"])

    def set_sheets(self, sheets: dict[str, Any]) -> None:
        """Show a cross-section given sheet by sheet (the keys of a recipe's ``sheets``)."""
        self.by_sheets.setChecked(True)
        self.sheet_face.set_face(sheets["hkl"])
        self.sheet_chains.setText(" ".join(str(count) for count in sheets["chains"]))
        self.sheet_shift.setText(" ".join(str(move) for move in sheets.get("shift") or []))

    def _sheets(self) -> dict[str, Any]:
        sheets: dict[str, Any] = {
            "hkl": self.sheet_face.face(),
            "chains": _whole_numbers(self.sheet_chains.text()),
        }
        if self.sheet_shift.text().strip():
            sheets["shift"] = _whole_numbers(self.sheet_shift.text())
        return sheets

    def _show_sheets(self) -> None:
        counts = _whole_numbers(self.sheet_chains.text())
        whole = [count for count in counts if isinstance(count, int)]
        self.sheet_total.setText(
            f"{sum(whole)} chains in {len(whole)} sheets" if len(whole) == len(counts) else ""
        )

    def _kind_changed(self) -> None:
        kind = self.kind.currentData()
        self.pages.setCurrentIndex(0 if kind == "crystal" else 1)
        self.sources.setCurrentIndex(1 if kind == "polymer" else 0)
        # the stack is as tall as the page shown, not as the tallest
        shown = self.polymer if kind == "polymer" else self._typed
        self.sources.setMaximumHeight(shown.sizeHint().height())

    def _coil_changed(self) -> None:
        if self.coil.isChecked() and self.search.isChecked():
            # one of the two: the box ticked last stays
            (self.search if self.sender() is self.coil else self.coil).setChecked(False)
            return
        on = self.coil.isChecked()
        self.coil_spread.setEnabled(on)
        self.coil_clearance.setEnabled(on)
        self.coil_note.setVisible(on)
        self.search_step.setEnabled(self.search.isChecked())
        self.search_clearance.setEnabled(self.search.isChecked())

    def known_faces(self) -> list[dict[str, Any]]:
        """The faces the definition of the chosen crystal describes."""
        entry = self._options["crystals"].get(self.crystal.currentData())
        return list(entry["faces"]) if entry else []

    def _fill_face_menu(self) -> None:
        self.face_menu.clear()
        for face in self.known_faces():
            h, k, l = face["hkl"]  # noqa: E741
            label = f"({h} {k} {l})" + (f"  {face['character']}" if face["character"] else "")
            action = self.face_menu.addAction(label)
            action.setToolTip(face["note"] or "")
            action.triggered.connect(lambda _checked=False, hkl=(h, k, l): self.add_face(hkl, 4))
        if self.known_faces():
            self.face_menu.addSeparator()
        other = self.face_menu.addAction("Other faces (set h, k, l in the row)")
        other.triggered.connect(lambda _checked=False: self.add_face((1, 0, 0), 4))
        entry = self._options["crystals"].get(self.crystal.currentData())
        # a cross-section with a name is shown as its pairs of faces; one that is
        # not centred on the first chain cannot be, and is left to the recipe file
        named = [s for s in (entry or {}).get("sections", []) if not any(s["center"])]
        self.named.clear()
        self.named.addItem(
            "Ready-made cross-section..." if named else "No ready-made cross-section", None
        )
        self.named.setEnabled(bool(named))
        for section in named:
            self.named.addItem(f"{section['name']} ({section['chains']} chains)", section)
            self.named.setItemData(
                self.named.count() - 1,
                "; ".join(part for part in (section["layout"], *section["sources"]) if part),
                Qt.ItemDataRole.ToolTipRole,
            )
        with_faces = [section for section in named if section["faces"]]
        if with_faces:
            self.face_menu.addSeparator()
        for section in with_faces:
            action = self.face_menu.addAction(f"All faces of: {section['name']}")
            action.setToolTip(section["layout"] or f"{section['chains']} chains")
            action.triggered.connect(
                lambda _checked=False, faces=section["faces"]: self.set_faces(faces)
            )
        self.face_menu.setToolTipsVisible(True)

    def defaults(self, crystal: str | None = None) -> dict[str, Any]:
        """The structure of a new recipe: a small cross-section bounded by the
        first two faces the crystal definition describes, or by (100) and (010).
        Without a choice it is the crystal with the most described faces."""
        crystals = self._options["crystals"]
        crystal = crystal or max(crystals, key=lambda key: len(crystals[key]["faces"]))
        known = [face["hkl"] for face in self._options["crystals"][crystal]["faces"]][:2]
        pair = known if len(known) == 2 else [[1, 0, 0], [0, 1, 0]]
        return {
            "type": "crystal",
            "crystal": crystal,
            "faces": [{"hkl": list(hkl), "layers": 4} for hkl in pair],
            "dp": 10,
        }

    def _section_changed(self) -> None:
        slab = self.by_slab.isChecked()
        sheets = self.by_sheets.isChecked()
        shown = 0 if self.by_faces.isChecked() else 2 if slab else 3 if sheets else 1
        for index, page in enumerate(self._sections):
            page.setVisible(index == shown)
        # a slab always has its own face upwards
        self.turn.setEnabled(not slab)
        self.up.setEnabled(not slab and self.turn.isChecked())

    def _length_changed(self) -> None:
        by_dp = self.by_dp.isChecked()
        self.dp.setEnabled(by_dp)
        self.repeats.setEnabled(not by_dp)
        self.periodic_chain.setEnabled(not by_dp)

    def add_face(self, hkl: tuple[int, int, int] | list[int], layers: int) -> None:
        row = self.faces.rowCount()
        self.faces.insertRow(row)
        for column, value in enumerate((*hkl, layers)):
            box = _spin(1, 9999, value) if column == 3 else _spin(-99, 99, value)
            box.valueChanged.connect(self.changed)
            self.faces.setCellWidget(row, column, box)
        self.faces.setCellWidget(row, 4, self._size_box(self._thickness_typed))
        self.changed.emit()

    def set_faces(self, faces: list[list[int]]) -> None:
        """Replace the rows by these pairs of faces: h, k, l and layers each."""
        self.faces.setRowCount(0)
        for h, k, l, layers in faces:  # noqa: E741
            self.add_face((h, k, l), layers)

    def _remove_face(self) -> None:
        if not self.faces.rowCount():
            return
        row = self.faces.currentRow()
        self.faces.removeRow(row if row >= 0 else self.faces.rowCount() - 1)
        self.changed.emit()

    def _face(self, row: int) -> list[int]:
        return [self.faces.cellWidget(row, column).value() for column in range(4)]  # type: ignore[attr-defined]

    def crystal_id(self) -> str | None:
        """The crystal chosen, or ``None`` for a molecule."""
        if self.kind.currentData() != "crystal":
            return None
        chosen: str | None = self.crystal.currentData()
        return chosen

    def data(self) -> dict[str, Any]:
        if self.kind.currentData() in ("chain", "polymer"):
            chain: dict[str, Any]
            if self.kind.currentData() == "polymer":
                chain = self.polymer.data()
            else:
                chain = {"type": "chain", "sequence": self.sequence.text().strip()}
            chain["allow_overlap"] = self.allow_overlap.isChecked()
            if self.coil.isChecked():
                chain["coil"] = {
                    "spread": self.coil_spread.value(),
                    "clearance": self.coil_clearance.value(),
                }
            if self.search.isChecked():
                chain["torsion_search"] = {
                    "step": self.search_step.value(),
                    "clearance": self.search_clearance.value(),
                }
            return chain
        structure: dict[str, Any] = {
            **self._extra,
            "type": "crystal",
            "crystal": self.crystal.currentData(),
            "padding": self.padding.value(),
        }
        if self.by_faces.isChecked():
            rows = [self._face(row) for row in range(self.faces.rowCount())]
            structure["faces"] = [{"hkl": face[:3], "layers": face[3]} for face in rows]
        elif self.by_sheets.isChecked():
            structure["sheets"] = self._sheets()
        elif self.by_slab.isChecked():
            structure["slab"] = {
                "hkl": self.slab_face.face(),
                "width": self.slab_width.value(),
                "layers": self.slab_layers.value(),
            }
        else:
            structure["supercell"] = {
                "na": self.na.value(),
                "nb": self.nb.value(),
                "periodic": [self.periodic_a.isChecked(), self.periodic_b.isChecked()],
            }
        if self.turn.isChecked() and not self.by_slab.isChecked():
            structure["up"] = self.up.face()
        if self.by_dp.isChecked():
            structure["dp"] = self.dp.value()
        else:
            structure["repeats"] = self.repeats.value()
            structure["periodic_chain"] = self.periodic_chain.isChecked()
        return structure

    def load(self, structure: dict[str, Any]) -> None:
        self._extra = {}
        _select(self.kind, structure["type"])
        self.sequence.setText(structure.get("sequence", ""))
        self.allow_overlap.setChecked(bool(structure.get("allow_overlap")))
        coil = structure.get("coil")
        self.coil.setChecked(coil is not None)
        if coil is not None:
            self.coil_spread.setValue(coil["spread"])
            self.coil_clearance.setValue(coil.get("clearance", 3.5))
        search = structure.get("torsion_search")
        self.search.setChecked(search is not None)
        if search is not None:
            self.search_step.setValue(search.get("step", 30.0))
            self.search_clearance.setValue(search.get("clearance", 3.0))
        self._kind_changed()
        if structure["type"] == "polymer":
            self.polymer.load(structure)
        if structure["type"] != "crystal":
            return
        if structure.get("center") not in (None, [0.0, 0.0]):
            self._extra["center"] = structure["center"]  # no widget; kept as it is
        _select(self.crystal, structure["crystal"])
        self.padding.setValue(structure.get("padding", 10.0))
        cell = structure.get("supercell")
        slab = structure.get("slab")
        self.by_cells.setChecked(cell is not None)
        self.by_slab.setChecked(slab is not None)
        sheets = structure.get("sheets")
        self.by_sheets.setChecked(sheets is not None)
        self.by_faces.setChecked(cell is None and slab is None and sheets is None)
        if sheets is not None:
            self.set_sheets(sheets)
        up = structure.get("up")
        self.turn.setChecked(up is not None and slab is None)
        if up is not None:
            self.up.set_face(up)
        if slab is not None:
            self.slab_face.set_face(slab["hkl"])
            self.slab_width.setValue(slab["width"])
            self.slab_layers.setValue(slab["layers"])
        self._section_changed()
        if cell is not None:
            self.na.setValue(cell["na"])
            self.nb.setValue(cell["nb"])
            periodic = cell.get("periodic", [False, False])
            self.periodic_a.setChecked(periodic[0])
            self.periodic_b.setChecked(periodic[1])
        elif slab is None and sheets is None:
            self.faces.setRowCount(0)
            for face in structure.get("faces") or []:
                self.add_face(face["hkl"], face["layers"])
        dp = structure.get("dp")
        self.by_dp.setChecked(dp is not None)
        self.by_repeats.setChecked(dp is None)
        if dp is not None:
            self.dp.setValue(dp)
        else:
            self.repeats.setValue(structure["repeats"])
        self.periodic_chain.setChecked(bool(structure.get("periodic_chain")))
        self._show_sizes()


# --------------------------------------------------------------- modifications
def _whole_numbers(text: str) -> list[Any]:
    """The whole numbers of a line, with spaces or commas between them; a part
    that is no number stays as text, which the recipe then refuses."""
    parts = text.replace(",", " ").split()
    return [int(part) if part.lstrip("+-").isdigit() else part for part in parts]


def _faces_text(faces: list[list[int]] | None) -> str:
    return "; ".join(" ".join(str(index) for index in face) for face in faces or [])


def _numbers_text(numbers: list[int] | None) -> str:
    return " ".join(str(number) for number in numbers or [])


def describe_step(step: dict[str, Any]) -> str:
    """One line for the list of steps."""
    amount = next(
        (
            f"{label.lower()} {step[key]}"
            for key, label in AMOUNTS[:-1]
            if step.get(key) is not None
        ),
        f"{len(step.get('sites') or [])} exact sites",
    )
    parts = [f"{step['modification']}: {amount}"]
    if step.get("positions"):
        parts.append("at " + " ".join(step["positions"]))
    if step.get("location", "any") != "any":
        parts.append(step["location"])
    if step.get("faces"):
        parts.append("faces " + ", ".join(f"({' '.join(map(str, f))})" for f in step["faces"]))
    if step.get("end"):
        parts.append(f"{step['end'].replace('_', '-')} end")
    if step.get("pattern", "random") != "random":
        parts.append(step["pattern"])
    return ", ".join(parts)


class StepDialog(QDialog):
    """Edit one modification step."""

    def __init__(
        self,
        options: dict[str, Any],
        positions: list[str],
        step: dict[str, Any] | None = None,
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("Modification step")
        self._step = dict(step or {})
        self.modification = _combo(
            {
                key: f"{entry['name']}, charge {entry['net_charge']:+d}"
                for key, entry in options["modifications"].items()
            }
        )
        self.amount = QComboBox()
        for key, label in AMOUNTS:
            self.amount.addItem(label, key)
        self.value = _real(0.0, 1.0e6, 0.1, decimals=4, step=0.05)
        self.sites = QLineEdit()
        self.sites.setPlaceholderText("chain residue position; ...   for example  0 3 O6; 1 2 O2")
        self.positions = {label: QCheckBox(label) for label in positions}
        self.other_positions = QLineEdit()
        self.other_positions.setPlaceholderText("all positions")
        self.location = QComboBox()
        for key, label in (
            ("any", "Anywhere"),
            ("surface", "Surface chains only"),
            ("bulk", "Interior chains only"),
        ):
            self.location.addItem(label, key)
        self.faces = QLineEdit()
        self.faces.setPlaceholderText("all faces;   for example  1 1 0; -1 -1 0")
        self.chains = QLineEdit()
        self.chains.setPlaceholderText("all chains;   chain indices, counted from 0")
        self.residues = QLineEdit()
        self.residues.setPlaceholderText("all residues;   residue numbers")
        self.end = QComboBox()
        ends: tuple[tuple[str | None, str], ...] = (
            (None, "Whole chain"),
            ("reducing", "Reducing end"),
            ("non_reducing", "Non-reducing end"),
        )
        for end, label in ends:
            self.end.addItem(label, end)
        self.pattern = QComboBox()
        for key, label in (
            ("random", "Random"),
            ("uniform", "Spread evenly"),
            ("blockwise", "In blocks along the chains"),
        ):
            self.pattern.addItem(label, key)
        self.block_length = _spin(1, 10000, 4)

        form = QFormLayout(self)
        form.addRow("Modification", self.modification)
        form.addRow("Amount", _row(self.amount, self.value))
        form.addRow("Exact sites", self.sites)
        position_boxes: list[QWidget] = list(self.positions.values()) or [self.other_positions]
        form.addRow("Positions", _row(*position_boxes))
        form.addRow("Where", self.location)
        form.addRow("Crystal faces", self.faces)
        self.faces_note = QLabel(
            "With crystal faces named, a surface degree of substitution is counted over "
            "the surface residues of those faces only, not over the whole surface."
        )
        self.faces_note.setWordWrap(True)
        form.addRow("", self.faces_note)
        form.addRow("Chains", self.chains)
        form.addRow("Residues", self.residues)
        form.addRow("Chain end", self.end)
        form.addRow("Pattern", _row(self.pattern, QLabel("block length"), self.block_length))
        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        form.addRow(buttons)
        self.amount.currentIndexChanged.connect(self._amount_changed)
        self.faces.textChanged.connect(self._amount_changed)
        self.pattern.currentIndexChanged.connect(self._amount_changed)
        self._load(self._step)
        self._amount_changed()

    def _amount_changed(self) -> None:
        exact = self.amount.currentData() == "sites"
        self.value.setEnabled(not exact)
        self.sites.setEnabled(exact)
        self.block_length.setEnabled(self.pattern.currentData() == "blockwise")
        # shown when it applies: a surface degree of substitution on named faces
        self.faces_note.setVisible(
            self.amount.currentData() == "surface_ds" and bool(self.faces.text().strip())
        )

    def _load(self, step: dict[str, Any]) -> None:
        if not step:
            return
        _select(self.modification, step["modification"])
        for key, _ in AMOUNTS:
            if step.get(key) is not None:
                _select(self.amount, key)
                if key == "sites":
                    self.sites.setText("; ".join(f"{c} {r} {p}" for c, r, p in step["sites"]))
                else:
                    self.value.setValue(float(step[key]))
        chosen = step.get("positions") or []
        for label, box in self.positions.items():
            box.setChecked(label in chosen)
        self.other_positions.setText(" ".join(p for p in chosen if p not in self.positions))
        _select(self.location, step.get("location", "any"))
        self.faces.setText(_faces_text(step.get("faces")))
        self.chains.setText(_numbers_text(step.get("chains")))
        self.residues.setText(_numbers_text(step.get("residue_numbers")))
        _select(self.end, step.get("end"))
        _select(self.pattern, step.get("pattern", "random"))
        self.block_length.setValue(step.get("block_length", 4))

    def step(self) -> dict[str, Any]:
        """The step as recipe data. Text that is not a number raises ``ValueError``."""
        step = dict(self._step)
        step["modification"] = self.modification.currentData()
        for key, _ in AMOUNTS:
            step.pop(key, None)
        amount = self.amount.currentData()
        if amount == "sites":
            entries = [part.split() for part in self.sites.text().split(";") if part.strip()]
            if any(len(entry) != 3 for entry in entries):
                raise ValueError("each exact site is: chain residue position, such as 0 3 O6")
            step["sites"] = [[int(c), int(r), p] for c, r, p in entries]
        elif amount == "count":
            step["count"] = round(self.value.value())
        else:
            step[amount] = self.value.value()
        positions = [label for label, box in self.positions.items() if box.isChecked()]
        positions += self.other_positions.text().split()
        step["positions"] = positions or None
        step["location"] = self.location.currentData()
        if amount == "surface_ds" and step["location"] == "any":
            step["location"] = "surface"  # where a surface degree of substitution goes
        faces = [
            [int(index) for index in part.split()]
            for part in self.faces.text().split(";")
            if part.strip()
        ]
        if any(len(face) != 3 for face in faces):
            raise ValueError("each crystal face is three whole numbers, such as 1 1 0")
        step["faces"] = faces or None
        step["chains"] = [int(text) for text in self.chains.text().split()] or None
        step["residue_numbers"] = [int(text) for text in self.residues.text().split()] or None
        step["end"] = self.end.currentData()
        step["pattern"] = self.pattern.currentData()
        step["block_length"] = self.block_length.value()
        return step


class ModificationsPanel(QGroupBox):
    """The modification steps, in the order they are applied, and counterions."""

    changed = Signal()

    def __init__(self, options: dict[str, Any]) -> None:
        super().__init__("Modifications")
        self._options = options
        self._extra: dict[str, Any] = {}
        self.positions: list[str] = []
        self.steps: list[dict[str, Any]] = []
        self.list = QListWidget()
        self.list.setMinimumHeight(110)
        self.add_button = QPushButton("Add...")
        self.edit_button = QPushButton("Edit...")
        self.remove_button = QPushButton("Remove")
        self.up_button = QPushButton("Move up")
        self.counterion = _combo(
            {
                key: f"{entry['name']}, charge {entry['charge']:+d}"
                for key, entry in options["ions"].items()
            },
            none="No counterions",
        )
        self.min_distance = _real(0.1, 10.0, 1.5, step=0.1)
        self.min_distance.as_length()
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel("Steps are applied from top to bottom."))
        layout.addWidget(self.list)
        layout.addWidget(
            _row(self.add_button, self.edit_button, self.remove_button, self.up_button)
        )
        form = QFormLayout()
        form.addRow("Counterions for charged groups", self.counterion)
        form.addRow("Smallest distance to a new group", self.min_distance)
        self.charge_area = QComboBox()
        self.charge_area.addItem("Solvent-accessible area", "accessible")
        self.charge_area.addItem("Smooth outer shape", "outer")
        self.charge_area.setToolTip(
            "The area the surface charge density is given for. Accessible: what a "
            "water-sized probe reaches, with the roughness of the atoms. Outer shape: "
            "the area from the dimensions of the particle (convex hull; the flat faces "
            "of a slab). Both are in the log."
        )
        form.addRow("Surface charge density per", self.charge_area)
        layout.addLayout(form)
        self.charge_area.currentIndexChanged.connect(self.changed)
        self.add_button.clicked.connect(self._add)
        self.edit_button.clicked.connect(self._edit)
        self.remove_button.clicked.connect(self._remove)
        self.up_button.clicked.connect(self._up)
        self.list.itemDoubleClicked.connect(lambda _item: self._edit())
        self.list.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.list.customContextMenuRequested.connect(self._menu_at)
        self.counterion.currentIndexChanged.connect(self.changed)
        self.min_distance.valueChanged.connect(self.changed)

    def set_steps(self, steps: list[dict[str, Any]]) -> None:
        self.steps = [dict(step) for step in steps]
        row = self.list.currentRow()
        self.list.clear()
        self.list.addItems([describe_step(step) for step in self.steps])
        # a step stays selected, so that Edit and Remove have something to act on
        self.list.setCurrentRow(min(max(row, 0), len(self.steps) - 1))
        self.changed.emit()

    def _dialog(self, step: dict[str, Any] | None) -> dict[str, Any] | None:
        dialog = StepDialog(self._options, self.positions, step, self)
        while dialog.exec() == QDialog.DialogCode.Accepted:
            try:
                return dialog.step()
            except ValueError as error:
                dialog.setWindowTitle(f"Modification step: {error}")
        return None

    def add_from_selection(self, scope: dict[str, Any], *, ask: bool = True) -> None:
        """Use a selection of the 3D view (fields of a step: ``sites``,
        ``faces``, ``chains``, ``residue_numbers``). A picked site is added to
        the step selected in the list if that step is a list of exact sites;
        anything else opens a new step with the selection filled in."""
        row = self.list.currentRow()
        if "sites" in scope and row >= 0 and self.steps[row].get("sites") is not None:
            sites = [list(site) for site in self.steps[row]["sites"]]
            sites += [site for site in scope["sites"] if list(site) not in sites]
            step = {**self.steps[row], "sites": sites}
            self.set_steps([*self.steps[:row], step, *self.steps[row + 1 :]])
            return
        modification = next(iter(self._options["modifications"]), None)
        if modification is None:
            return
        draft: dict[str, Any] = {"modification": modification, **scope}
        if "sites" not in scope:
            draft["fraction"] = 1.0  # every site in the selection, to be changed in the dialog
        made = self._dialog(draft) if ask else draft
        if made is not None:
            self.set_steps([*self.steps, made])
            self.list.setCurrentRow(len(self.steps) - 1)

    def _add(self) -> None:
        step = self._dialog(None)
        if step is not None:
            self.set_steps([*self.steps, step])
            self.list.setCurrentRow(len(self.steps) - 1)

    def _edit(self) -> None:
        row = self.list.currentRow()
        if row < 0:
            return
        step = self._dialog(self.steps[row])
        if step is not None:
            self.set_steps([*self.steps[:row], step, *self.steps[row + 1 :]])

    def _remove(self) -> None:
        row = self.list.currentRow()
        if row >= 0:
            self.set_steps(self.steps[:row] + self.steps[row + 1 :])

    def _up(self) -> None:
        row = self.list.currentRow()
        if row > 0:
            steps = list(self.steps)
            steps[row - 1], steps[row] = steps[row], steps[row - 1]
            self.list.setCurrentRow(row - 1)
            self.set_steps(steps)

    def _down(self) -> None:
        row = self.list.currentRow()
        if 0 <= row < len(self.steps) - 1:
            steps = list(self.steps)
            steps[row + 1], steps[row] = steps[row], steps[row + 1]
            self.list.setCurrentRow(row + 1)
            self.set_steps(steps)

    def _duplicate(self) -> None:
        row = self.list.currentRow()
        if row >= 0:
            self.set_steps([*self.steps[: row + 1], dict(self.steps[row]), *self.steps[row + 1 :]])
            self.list.setCurrentRow(row + 1)

    def menu(self, row: int) -> QMenu:
        """What can be done with the step of a row (or, with -1, with the
        list): the menu of a right click."""
        menu = QMenu(self.list)
        if 0 <= row < len(self.steps):
            self.list.setCurrentRow(row)
            menu.addAction("Edit...", self._edit)
            menu.addAction("Duplicate", self._duplicate)
            menu.addAction("Move up", self._up).setEnabled(row > 0)
            menu.addAction("Move down", self._down).setEnabled(row < len(self.steps) - 1)
            menu.addAction("Remove", self._remove)
            menu.addSeparator()
        menu.addAction("Add...", self._add)
        return menu

    def _menu_at(self, point: Any) -> None:
        item = self.list.itemAt(point)
        row = -1 if item is None else self.list.row(item)
        self.menu(row).exec(self.list.viewport().mapToGlobal(point))

    def data(self) -> dict[str, Any] | None:
        ion = self.counterion.currentData()
        if not self.steps and ion is None:
            return None  # counterions alone are kept: residues can carry the charge
        counterions = None if ion is None else {**self._extra, "ion": ion}
        return {
            "steps": [dict(step) for step in self.steps],
            "counterions": counterions,
            "min_distance": self.min_distance.value(),
            "charge_area": self.charge_area.currentData(),
        }

    def load(self, section: dict[str, Any] | None) -> None:
        section = section or {}
        ions = section.get("counterions")
        self._extra = {key: value for key, value in (ions or {}).items() if key != "ion"}
        _select(self.counterion, ions["ion"] if ions else None)
        self.min_distance.setValue(section.get("min_distance", 1.5))
        _select(self.charge_area, section.get("charge_area", "accessible"))
        self.set_steps(list(section.get("steps") or []))


# ---------------------------------------------------- force field and engines
class ExportPanel(QGroupBox):
    """Solvent, the force field, and the engines to write files for."""

    changed = Signal()

    def __init__(self, options: dict[str, Any]) -> None:
        super().__init__("Solvent, force field and engines")
        self._options = options
        self._extra: dict[str, Any] = {}
        self._entries: dict[str, list[dict[str, Any]]] = {}
        self._cutoff_read: tuple[bool, float] | None = None
        self._order: list[str] = []
        self.solvate = QCheckBox("Fill a box with water, leaving around the structure")
        self.solvent_padding = _real(1.0, 500.0, 12.0)
        self.solvent_padding.as_length()
        self.solvent_density = _real(0.1, 2.0, 0.997, decimals=3, step=0.01)
        self.solvent_density.setSuffix(" g/cm3")
        self.solvent_density.setToolTip(
            "Density of the water in the free volume of the box: the box less the volume "
            "of the structure. It fixes the number of water molecules."
        )
        self.region = QComboBox()
        for key, label in (
            ("all", "Everywhere in the box"),
            ("above", "Only above the structure (along z)"),
            ("below", "Only below the structure (along z)"),
        ):
            self.region.addItem(label, key)
        self.region.setToolTip(
            "Where the water goes. The box is periodic: water that reaches the top of "
            "the box is next to what is at its bottom."
        )
        self.limit_layer = QCheckBox("Limit the layer of water to")
        self.thickness = _real(1.0, 1000.0, 30.0)
        self.thickness.as_length()
        self.thickness.setToolTip(
            "Depth of the water next to the structure; the rest of the box stays empty."
        )
        self.packer = QComboBox()
        self.packer.addItem("The built-in lattice", "lattice")
        self.packer.addItem("Packmol (a separate program; see Tools > Settings)", "packmol")
        self.cell_lengths = {}
        self.cell_checks = {}
        for axis in "xyz":
            self.cell_checks[axis] = QCheckBox(axis)
            self.cell_lengths[axis] = _real(1.0, 10000.0, 80.0)
            self.cell_lengths[axis].as_length()
            self.cell_lengths[axis].setEnabled(False)
            self.cell_checks[axis].toggled.connect(self.cell_lengths[axis].setEnabled)
            self.cell_checks[axis].setToolTip(
                f"Set the length of the box along {axis}. Only for a direction in which "
                "the structure is not periodic."
            )
        self.position = QComboBox()
        for key, label in (
            ("center", "In the middle of the box"),
            ("bottom", "At the bottom of the box"),
            ("top", "At the top of the box"),
        ):
            self.position.addItem(label, key)
        self.gap = _real(0.0, 1000.0, 0.0)
        self.gap.as_length(" from that end")
        self.gap.setEnabled(False)
        self.position.currentIndexChanged.connect(
            lambda: self.gap.setEnabled(self.position.currentData() != "center")
        )
        self.forcefield = _combo(
            {key: entry["name"] for key, entry in options["forcefields"].items()},
            none="None (structure files only)",
        )
        self.directory = DirectoryField("directory of the force-field files")
        self.water = QComboBox()
        self.water_directory = DirectoryField("directory of the water and ion files")
        self.engines = {
            key: QCheckBox(label)
            for key, label in ENGINE_LABELS.items()
            if key in options["engines"]
        }
        self.custom_cutoff = QCheckBox("Set the non-bonded cut-off to")
        self.cutoff = _real(6.0, 100.0, 12.0, step=0.5)
        self.cutoff.as_length()
        self.cutoff_note = QLabel("(otherwise each engine uses the usual one of the force field)")
        self.formats = {key: QCheckBox(key) for key in options["structure_files"]}
        self.formats["pdb"].setChecked(True)

        form = QFormLayout(self)
        form.addRow(_row(self.solvate, self.solvent_padding))
        form.addRow("Water density", self.solvent_density)
        form.addRow("Water goes", self.region)
        form.addRow(_row(self.limit_layer, self.thickness))
        form.addRow("Water placed by", self.packer)
        form.addRow(
            "Box lengths",
            _row(*(w for axis in "xyz" for w in (self.cell_checks[axis], self.cell_lengths[axis]))),
        )
        form.addRow("Structure along z", _row(self.position, self.gap))
        form.addRow("Force field", self.forcefield)
        form.addRow("Force-field files", self.directory)
        form.addRow("Water model", self.water)
        form.addRow("Water and ion files", self.water_directory)
        self.location_note = QLabel()
        self.location_note.setWordWrap(True)
        form.addRow(self.location_note)
        form.addRow("Write files for", _row(*self.engines.values()))
        self.cutoff_note.setWordWrap(True)
        form.addRow(_row(self.custom_cutoff, self.cutoff))
        form.addRow(self.cutoff_note)
        form.addRow("Structure files", _row(*self.formats.values()))

        self._places: dict[str, Any] = {}
        self.forcefield.currentIndexChanged.connect(self._forcefield_changed)
        self.directory.changed.connect(self._show_location)
        self.custom_cutoff.toggled.connect(self.cutoff.setEnabled)
        self.solvate.toggled.connect(self.solvent_padding.setEnabled)
        self.solvate.toggled.connect(self.solvent_density.setEnabled)
        self.cutoff.setEnabled(False)
        self.solvent_padding.setEnabled(False)
        self.solvent_density.setEnabled(False)
        self.thickness.setEnabled(False)
        for widget in (self.region, self.limit_layer, self.packer):
            widget.setEnabled(False)
            self.solvate.toggled.connect(widget.setEnabled)
        self.solvate.toggled.connect(
            lambda on: self.thickness.setEnabled(on and self.limit_layer.isChecked())
        )
        self.limit_layer.toggled.connect(self.thickness.setEnabled)
        self._forcefield_changed()
        for signal in (
            self.solvate.toggled,
            self.solvent_padding.valueChanged,
            self.solvent_density.valueChanged,
            self.region.currentIndexChanged,
            self.limit_layer.toggled,
            self.thickness.valueChanged,
            self.packer.currentIndexChanged,
            *(box.toggled for box in self.cell_checks.values()),
            *(box.valueChanged for box in self.cell_lengths.values()),
            self.position.currentIndexChanged,
            self.gap.valueChanged,
            self.forcefield.currentIndexChanged,
            self.directory.changed,
            self.water.currentIndexChanged,
            self.water_directory.changed,
            self.custom_cutoff.toggled,
            self.cutoff.valueChanged,
            *(box.toggled for box in self.engines.values()),
            *(box.toggled for box in self.formats.values()),
        ):
            signal.connect(self.changed)

    def _forcefield_changed(self) -> None:
        entry = self._options["forcefields"].get(self.forcefield.currentData())
        self.water.blockSignals(True)
        self.water.clear()
        self.water.addItem("The standard model of the force field", None)
        for key, label in (entry or {}).get("water_models", {}).items():
            self.water.addItem(f"{label}  [{key}]", key)
        self.water.blockSignals(False)
        for widget in (self.directory, self.water, self.custom_cutoff):
            widget.setEnabled(entry is not None)
        self.water_directory.setEnabled(bool(entry and entry["separate_water_files"]))
        for key, box in self.engines.items():
            allowed = entry is not None and key in entry["engines"]
            box.setEnabled(allowed)
            if not allowed:
                box.setChecked(False)
        self._show_location()

    def set_places(self, forcefields: dict[str, Any]) -> None:
        """Where the settings and the environment say the files are: the
        ``forcefields`` part of ``polysacc.recipe.installation``."""
        self._places = forcefields
        self._show_location()

    def located(self) -> bool:
        """Whether the files of the chosen force field can be found."""
        key = self.forcefield.currentData()
        if key is None or self.directory.text():
            return True
        place = self._places.get(key, {}).get("directory")
        return bool(place and place["exists"])

    def _show_location(self) -> None:
        key = self.forcefield.currentData()
        places = self._places.get(key, {}) if key is not None else {}
        for field, label, usual in (
            (self.directory, "directory", "directory of the force-field files"),
            (self.water_directory, "water_directory", "directory of the water and ion files"),
        ):
            place = places.get(label)
            text = usual
            if place is not None and place["path"] is not None:
                text = f"{place['path']}  (from the {place['from']})"
            field.edit.setPlaceholderText(text)
        note, style = "", ""
        place = places.get("directory")
        if key is not None and not self.directory.text():
            if place is None or place["path"] is None:
                note = (
                    "The files of this force field have not been located. Choose their "
                    "directory here, or once for every recipe in Tools > Settings."
                )
                style = "color: #9a5b00;"
            elif not place["exists"]:
                note = f"{place['path']} (from the {place['from']}) does not exist."
                style = "color: #9a5b00;"
            else:
                note = f"Using the files in {place['path']} (from the {place['from']})."
        self.location_note.setText(note)
        self.location_note.setStyleSheet(style)
        self.location_note.setVisible(bool(note))

    def data(self) -> dict[str, Any]:
        """The ``cell``, ``solvate``, ``forcefield``, ``export`` and
        ``structure_files`` keys."""
        solvate = None
        if self.solvate.isChecked():
            solvate = {
                **self._extra.get("solvate", {}),
                "padding": self.solvent_padding.value(),
                "density": self.solvent_density.value(),
                "region": self.region.currentData(),
                "thickness": self.thickness.value() if self.limit_layer.isChecked() else None,
                "packer": self.packer.currentData(),
            }
        cell: dict[str, Any] | None = {
            axis: self.cell_lengths[axis].value()
            for axis in "xyz"
            if self.cell_checks[axis].isChecked()
        }
        assert cell is not None
        if self.position.currentData() != "center":
            cell["position"] = self.position.currentData()
            cell["gap"] = self.gap.value()
        cell = cell or None
        forcefield = None
        export: list[dict[str, Any]] = []
        if self.forcefield.currentData() is not None:
            forcefield = {
                **self._extra.get("forcefield", {}),
                "id": self.forcefield.currentData(),
                "directory": self.directory.text(),
                "water": self.water.currentData(),
                "water_directory": self.water_directory.text()
                if self.water_directory.isEnabled()
                else None,
            }
            cutoff = self.cutoff.value() if self.custom_cutoff.isChecked() else None
            as_read = (self.custom_cutoff.isChecked(), self.cutoff.value()) == self._cutoff_read
            for key, box in self.engines.items():
                if box.isChecked():
                    for kept in self._entries.get(key, [{"engine": key}]):
                        own = kept.get("cutoff") if as_read and key in self._entries else cutoff
                        export.append({**kept, "cutoff": own})
            # in the order of the file that was opened, then the order of the boxes
            read = [entry["engine"] for entries in self._entries.values() for entry in entries]
            export.sort(key=lambda e: read.index(e["engine"]) if e["engine"] in read else len(read))
        return {
            "cell": cell,
            "solvate": solvate,
            "forcefield": forcefield,
            "export": export,
            # in the order of the file that was opened, then the order of the boxes
            "structure_files": sorted(
                (key for key, box in self.formats.items() if box.isChecked()),
                key=lambda key: self._order.index(key) if key in self._order else len(self._order),
            ),
        }

    def load(self, recipe: dict[str, Any]) -> None:
        solvate = recipe.get("solvate")
        forcefield = recipe.get("forcefield")
        self._extra = {
            "solvate": {
                k: v
                for k, v in (solvate or {}).items()
                if k not in ("padding", "density", "region", "thickness", "packer")
            },
            "forcefield": {k: v for k, v in (forcefield or {}).items() if k in ("extra_files",)},
        }
        self.solvate.setChecked(solvate is not None)
        self.solvent_padding.setValue((solvate or {}).get("padding", 12.0))
        self.solvent_density.setValue((solvate or {}).get("density", 0.997))
        _select(self.region, (solvate or {}).get("region", "all"))
        thickness = (solvate or {}).get("thickness")
        self.limit_layer.setChecked(thickness is not None)
        if thickness is not None:
            self.thickness.setValue(thickness)
        _select(self.packer, (solvate or {}).get("packer", "lattice"))
        cell = recipe.get("cell") or {}
        for axis in "xyz":
            self.cell_checks[axis].setChecked(cell.get(axis) is not None)
            if cell.get(axis) is not None:
                self.cell_lengths[axis].setValue(cell[axis])
        _select(self.position, cell.get("position", "center"))
        self.gap.setValue(cell.get("gap", 0.0))
        _select(self.forcefield, forcefield["id"] if forcefield else None)
        self.directory.set_text((forcefield or {}).get("directory"))
        _select(self.water, (forcefield or {}).get("water"))
        self.water_directory.set_text((forcefield or {}).get("water_directory"))
        # the two names of one set of files share a box; the name in the file is kept
        self._entries = {}
        for entry in recipe.get("export") or []:
            box = "charmm" if entry["engine"] == "namd" else entry["engine"]
            self._entries.setdefault(box, []).append(dict(entry))
        cutoffs = {
            float(entry["cutoff"])
            for entries in self._entries.values()
            for entry in entries
            if entry.get("cutoff") is not None
        }
        self.custom_cutoff.setChecked(bool(cutoffs))
        if cutoffs:
            self.cutoff.setValue(min(cutoffs))
        # until the field is changed, every entry keeps the cut-off of the file
        self._cutoff_read = (self.custom_cutoff.isChecked(), self.cutoff.value())
        for key, box in self.engines.items():
            box.setChecked(key in self._entries)
        chosen = recipe.get("structure_files")
        if chosen is None:  # an empty list in a recipe means no structure file
            chosen = ["pdb"]
        self._order = list(chosen)
        for key, box in self.formats.items():
            box.setChecked(key in chosen)
