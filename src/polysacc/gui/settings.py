"""The settings dialog: where force-field files and simulation programs are.

It edits the settings of ``polysacc.recipe`` and nothing else; the command
``polysacc config`` reads and writes the same file.
"""

from __future__ import annotations

from typing import Any

from PySide6.QtGui import QFontDatabase
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QScrollArea,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from polysacc.gui.panels import DirectoryField
from polysacc.recipe import (
    PROGRAMS,
    ForceFieldLocation,
    Settings,
    find_program,
    format_installation,
    installation,
    locate,
    settings_path,
)

FOUND_STYLE = "color: #1b6e2d;"
MISSING_STYLE = "color: #9a5b00;"
ENGINE_NAMES = {
    "gromacs": "GROMACS",
    "lammps": "LAMMPS",
    "amber": "AMBER",
    "charmm": "CHARMM",
    "namd": "NAMD",
}


class ProgramField(QWidget):
    """The command that starts one program, with Browse and Find."""

    def __init__(self, engine: str) -> None:
        super().__init__()
        self.engine = engine
        self.edit = QLineEdit()
        usual = ", ".join(PROGRAMS.get(engine, ()))
        self.edit.setPlaceholderText(f"a command or the path of the program; usually {usual}")
        self.browse_button = QPushButton("Browse...")
        self.find_button = QPushButton("Find")
        self.find_button.setToolTip(f"Look for {usual} on the search path")
        self.note = QLabel()
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(self.edit, 1)
        row.addWidget(self.browse_button)
        row.addWidget(self.find_button)
        column = QVBoxLayout(self)
        column.setContentsMargins(0, 0, 0, 0)
        column.addLayout(row)
        column.addWidget(self.note)
        self.browse_button.clicked.connect(self._browse)
        self.find_button.clicked.connect(self.search)
        self.edit.textChanged.connect(self._check)
        self._check()

    def _browse(self) -> None:
        chosen, _ = QFileDialog.getOpenFileName(self, "Choose the program", self.edit.text())
        if chosen:
            self.edit.setText(f'"{chosen}"' if " " in chosen else chosen)

    def search(self) -> bool:
        found = find_program(self.engine)
        if found is not None:
            self.edit.setText(found)
        else:
            self.note.setText("none of the usual programs is on the search path")
            self.note.setStyleSheet(MISSING_STYLE)
        return found is not None

    def _check(self) -> None:
        command = self.edit.text().strip()
        if not command:
            self.note.setText("not set")
            self.note.setStyleSheet("")
            return
        found = locate(command)
        self.note.setText(f"found: {found}" if found else "this program cannot be found")
        self.note.setStyleSheet(FOUND_STYLE if found else MISSING_STYLE)

    def text(self) -> str | None:
        return self.edit.text().strip() or None


class SettingsDialog(QDialog):
    def __init__(
        self, options: dict[str, Any], settings: Settings, parent: QWidget | None = None
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("Settings")
        self.resize(820, 620)
        self._settings = settings
        report = installation(settings)

        # ---- force fields
        self.directories: dict[str, DirectoryField] = {}
        self.water_directories: dict[str, DirectoryField] = {}
        page = QWidget()
        column = QVBoxLayout(page)
        intro = QLabel(
            "The files of a force field are not part of this program: get the release from "
            "the address shown and say here where it is. A recipe that names no directory "
            "uses these; the environment variables POLYSACC_FF_<ID> come before them."
        )
        intro.setWordWrap(True)
        column.addWidget(intro)
        for key, entry in options["forcefields"].items():
            box = QGroupBox(f"{entry['name']}  [{key}]")
            form = QFormLayout(box)
            source = QLabel(f"Files from: {entry['source']}")
            source.setWordWrap(True)
            source.setTextInteractionFlags(source.textInteractionFlags().TextSelectableByMouse)
            form.addRow(source)
            stored = settings.forcefields.get(key, ForceFieldLocation())
            field = DirectoryField("directory of the force-field files")
            field.set_text(stored.directory)
            self.directories[key] = field
            form.addRow("Force-field files", field)
            if entry["separate_water_files"]:
                water = DirectoryField("directory of the water and ion files")
                water.set_text(stored.water_directory)
                self.water_directories[key] = water
                form.addRow("Water and ion files", water)
            place = report["forcefields"][key]["directory"]
            if place["from"] == "environment":
                form.addRow(QLabel(f"The environment variable names {place['path']}"))
            column.addWidget(box)
        column.addStretch(1)

        # ---- programs
        self.programs: dict[str, ProgramField] = {}
        programs = QWidget()
        form = QFormLayout(programs)
        note = QLabel(
            "The command that starts each simulation program on this computer, for example "
            "gmx, a full path, or 'wsl gmx' for a program inside the Windows Subsystem for "
            "Linux. They are used by Build > Run the minimization; the files written do not "
            "depend on them."
        )
        note.setWordWrap(True)
        form.addRow(note)
        for key in report["engines"]:
            field_ = ProgramField(key)
            field_.edit.setText(settings.engines.get(key, ""))
            self.programs[key] = field_
            form.addRow(ENGINE_NAMES.get(key, key), field_)
        self.find_all = QPushButton("Find all on the search path")
        self.find_all.clicked.connect(self._find_all)
        form.addRow(self.find_all)
        tools_note = QLabel(
            "Other programs, which are optional. Packmol can place the water molecules "
            "in place of the built-in lattice."
        )
        tools_note.setWordWrap(True)
        form.addRow(tools_note)
        self.tools: dict[str, QLineEdit] = {}
        for key in report.get("tools", {}):
            edit = QLineEdit(settings.tools.get(key, ""))
            edit.setPlaceholderText(f"{key}, a full path, or 'wsl {key}'")
            self.tools[key] = edit
            form.addRow(key.capitalize(), edit)

        # ---- installation
        self.report = QPlainTextEdit()
        self.report.setReadOnly(True)
        self.report.setFont(QFontDatabase.systemFont(QFontDatabase.SystemFont.FixedFont))
        self.report.setPlainText(format_installation(report))

        self.tabs = QTabWidget()
        for widget, title in ((page, "Force fields"), (programs, "Simulation programs")):
            scroll = QScrollArea()
            scroll.setWidgetResizable(True)
            scroll.setWidget(widget)
            self.tabs.addTab(scroll, title)
        self.tabs.addTab(self.report, "Installation")
        self.tabs.currentChanged.connect(self._refresh_report)

        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout = QVBoxLayout(self)
        layout.addWidget(self.tabs, 1)
        self.length_unit = QComboBox()
        self.length_unit.addItem("angstrom (A)", "angstrom")
        self.length_unit.addItem("nanometres (nm)", "nm")
        self.length_unit.setCurrentIndex(max(self.length_unit.findData(settings.length_unit), 0))
        self.length_unit.setToolTip(
            "The unit in which the window shows and takes lengths. Recipe files and the "
            "files written stay in angstrom (GROMACS files in nanometres, as GROMACS has them)."
        )
        unit_row = QHBoxLayout()
        unit_row.addWidget(QLabel("Lengths in the window in"))
        unit_row.addWidget(self.length_unit)
        unit_row.addStretch(1)
        layout.addLayout(unit_row)
        self.reopen_last = QCheckBox("Open the project worked on last when the window starts")
        self.reopen_last.setChecked(settings.reopen_last)
        layout.addWidget(self.reopen_last)
        layout.addWidget(QLabel(f"Kept in {settings_path()}"))
        layout.addWidget(buttons)

    def _find_all(self) -> None:
        for field in self.programs.values():
            if field.text() is None:
                field.search()

    def _refresh_report(self) -> None:
        if self.tabs.currentWidget() is self.report:
            self.report.setPlainText(format_installation(installation(self.settings())))

    def settings(self) -> Settings:
        """The settings as edited; what the dialog has no fields for is kept."""
        forcefields: dict[str, ForceFieldLocation] = {}
        for key, field in self.directories.items():
            water = self.water_directories.get(key)
            location = ForceFieldLocation(
                directory=field.text(), water_directory=water.text() if water else None
            )
            if location.directory or location.water_directory:
                forcefields[key] = location
        engines = {key: text for key, field in self.programs.items() if (text := field.text())}
        tools = {key: text for key, edit in self.tools.items() if (text := edit.text().strip())}
        return self._settings.model_copy(
            update={
                "forcefields": forcefields,
                "engines": engines,
                "tools": tools,
                "length_unit": self.length_unit.currentData(),
                "reopen_last": self.reopen_last.isChecked(),
            }
        )
