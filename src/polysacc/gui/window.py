"""The main window: the form on the left, the log of the last run on the right.

The window keeps no structure and does no chemistry. It turns the form into a
recipe (``recipe_data``), and Check, Export, Open and Save call
``polysacc.recipe`` with it, which is exactly what the command line does.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import Any

from PySide6.QtCore import Qt, QThread, QTimer, Signal
from PySide6.QtGui import QAction, QCloseEvent, QFontDatabase
from PySide6.QtWidgets import (
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QScrollArea,
    QSpinBox,
    QSplitter,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from polysacc import __version__
from polysacc.gui.panels import (
    DirectoryField,
    ExportPanel,
    ModificationsPanel,
    StructurePanel,
    _row,
)
from polysacc.gui.status import StatusPanel
from polysacc.recipe import (
    Recipe,
    load_recipe,
    options,
    parse_recipe,
    preview,
    run,
    save_recipe,
)

RECIPE_FILTER = "Recipe files (*.yaml *.yml);;All files (*)"
ERRORS = (ValueError, OSError, NotImplementedError)
PREVIEW_DELAY = 500  # milliseconds without a change before the live display is rebuilt


class Task(QThread):
    """Runs one function off the window's thread and reports how it ended."""

    done = Signal(object)
    failed = Signal(str)

    def __init__(self, function: Callable[[], Any], parent: QWidget) -> None:
        super().__init__(parent)
        self._function = function

    def run(self) -> None:
        try:
            result = self._function()
        except ERRORS as error:
            self.failed.emit(str(error))
        else:
            self.done.emit(result)


class MainWindow(QMainWindow):
    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.result: Any = None
        self.error: str | None = None
        self._task: Task | None = None
        self._preview: Task | None = None
        self._stale = False
        self.preview_error: str | None = None
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(PREVIEW_DELAY)
        self._timer.timeout.connect(self.update_status)
        self._modified = False
        self._options = options()
        # keys of a recipe the form has no widgets for; kept as they are
        self._kept: dict[str, Any] = {}

        self.name = QLineEdit("system")
        self.seed = QSpinBox()
        self.seed.setRange(0, 2**31 - 1)
        self.output = DirectoryField("where the files are written")
        general = QGroupBox("Project")
        form = QFormLayout(general)
        form.addRow("Name of the files", self.name)
        form.addRow("Random seed", self.seed)
        form.addRow("Output directory", self.output)

        self.structure = StructurePanel(self._options)
        self.modifications = ModificationsPanel(self._options)
        self.export = ExportPanel(self._options)
        self.check_button = QPushButton("Check")
        self.check_button.setToolTip("Check the recipe and list the files; write nothing")
        self.export_button = QPushButton("Build and export")
        self.export_button.setDefault(True)

        panels = QWidget()
        column = QVBoxLayout(panels)
        for panel in (general, self.structure, self.modifications, self.export):
            column.addWidget(panel)
        column.addStretch(1)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(panels)
        left = QWidget()
        left_column = QVBoxLayout(left)
        left_column.setContentsMargins(0, 0, 0, 0)
        left_column.addWidget(scroll, 1)
        left_column.addWidget(_row(self.check_button, self.export_button))

        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setFont(QFontDatabase.systemFont(QFontDatabase.SystemFont.FixedFont))
        self.log.setPlaceholderText(
            "The log of each run appears here: counts, charges, the achieved degree of "
            "substitution, warnings, citations and the files written."
        )
        splitter = QSplitter(Qt.Orientation.Horizontal)
        splitter.addWidget(left)
        self.status = StatusPanel()
        self.status.refresh.connect(self.update_status)
        self.status.live.toggled.connect(lambda on: self.update_status() if on else None)
        right = QWidget()
        right_column = QVBoxLayout(right)
        right_column.setContentsMargins(0, 0, 0, 0)
        right_column.addWidget(self.status)
        self.tabs = QTabWidget()
        self.view: Any = None
        try:
            from polysacc.gui.view import StructureView
        except ImportError:  # PySide6 alone: the form works without the 3D view
            missing = QLabel("The 3D view needs PyVista:  pip install polysacc[gui]")
            missing.setAlignment(Qt.AlignmentFlag.AlignCenter)
            self.tabs.addTab(missing, "3D view")
        else:
            self.view = StructureView()
            self.view.use.connect(self._use_selection)
            self.tabs.addTab(self.view, "3D view")
        self.tabs.addTab(self.log, "Log")
        right_column.addWidget(self.tabs, 1)
        splitter.addWidget(right)
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 1)
        self.setCentralWidget(splitter)
        self.resize(1400, 900)
        splitter.setSizes([700, 700])

        menu = self.menuBar().addMenu("&File")
        for text, shortcut, slot in (
            ("&New", "Ctrl+N", self.new_recipe),
            ("&Open recipe...", "Ctrl+O", self._open),
            ("&Save recipe", "Ctrl+S", self._save),
            ("Save recipe &as...", "Ctrl+Shift+S", self._save_as),
            ("&Quit", "Ctrl+Q", self.close),
        ):
            action = QAction(text, self)
            action.setShortcut(shortcut)
            action.triggered.connect(slot)
            menu.addAction(action)

        self.check_button.clicked.connect(lambda: self.start(dry_run=True))
        self.export_button.clicked.connect(lambda: self.start(dry_run=False))
        self.structure.changed.connect(self._structure_changed)
        for signal in (
            self.name.textChanged,
            self.seed.valueChanged,
            self.output.changed,
            self.structure.changed,
            self.modifications.changed,
            self.export.changed,
        ):
            signal.connect(self._touched)
        self._structure_changed()
        self._set_modified(False)
        self.statusBar().showMessage("Ready")
        self._timer.start()

    # ------------------------------------------------------------- the recipe
    def recipe_data(self) -> dict[str, Any]:
        """The form as recipe data, not yet checked."""
        return {
            **self._kept,
            "name": self.name.text().strip(),
            "seed": self.seed.value(),
            "structure": self.structure.data(),
            "functionalize": self.modifications.data(),
            **self.export.data(),
            "output": self.output.text() or ".",
        }

    def recipe(self) -> Recipe:
        """The checked recipe of the form; raises ``RecipeError`` with what to change."""
        return parse_recipe(self.recipe_data(), "the form")

    def set_recipe(self, recipe: Recipe) -> None:
        data = recipe.model_dump(mode="json")
        self._kept = {key: data[key] for key in ("definitions", "sweep") if data[key]}
        self.name.setText(data["name"])
        self.seed.setValue(data["seed"])
        self.output.set_text(None if data["output"] == "." else data["output"])
        self.structure.load(data["structure"])
        self._structure_changed()
        self.modifications.load(data["functionalize"])
        self.export.load(data)
        self._set_modified(False)

    def _structure_changed(self) -> None:
        crystal = self._options["crystals"].get(self.structure.crystal_id() or "")
        self.modifications.positions = list(crystal["positions"]) if crystal else []

    def _base(self) -> Path:
        """Relative paths are taken from the directory of the recipe file."""
        return self.path.parent if self.path is not None else Path.cwd()

    # ------------------------------------------------------------------ files
    def _touched(self) -> None:
        self._set_modified(True)
        self.status.show_pending()
        if self.status.live.isChecked():
            self._timer.start()

    # ----------------------------------------------------------- live display
    def previewing(self) -> bool:
        return self._preview is not None or self._timer.isActive() or self._stale

    def update_status(self) -> None:
        """Build the recipe of the form in memory, off the window's thread, and
        show its counts, charge, degree of substitution and warnings. Only one
        build runs at a time; a change made meanwhile starts another after it."""
        self._timer.stop()
        if self._preview is not None or self._task is not None:
            self._stale = True
            return
        self._stale = False
        self.preview_error = None
        try:
            recipe = self.recipe().model_copy(update={"sweep": ()})
        except ERRORS as error:
            self._preview_failed(str(error))
            return
        base = self._base()
        self.status.state.setText("updating...")
        self._preview = Task(lambda: preview(recipe, base), self)
        self._preview.done.connect(self._preview_done)
        self._preview.failed.connect(self._preview_failed)
        self._preview.finished.connect(self._preview_finished)
        self._preview.start()

    def _preview_done(self, result: Any) -> None:
        if not self._stale:
            self.status.show_summary(result.summary())
            if self.view is not None:
                self.view.set_scene(result.scene)

    def _use_selection(self, scope: dict[str, Any]) -> None:
        """What was picked in the 3D view becomes where a modification step goes."""
        self.modifications.add_from_selection(scope)

    def _preview_failed(self, message: str) -> None:
        self.preview_error = message
        self.status.show_problem(message)

    def _preview_finished(self) -> None:
        task, self._preview = self._preview, None
        if task is not None:
            task.deleteLater()
        if self._stale and self._task is None:
            self.update_status()

    def _set_modified(self, modified: bool) -> None:
        self._modified = modified
        name = self.path.name if self.path is not None else "new recipe"
        self.setWindowTitle(f"{name}{' *' if modified else ''} - PolySacc Studio {__version__}")

    def new_recipe(self) -> None:
        self.path = None
        self._kept = {}
        self.name.setText("system")
        self.seed.setValue(0)
        self.output.set_text(None)
        self.structure.load(self.structure.defaults())
        self._structure_changed()
        self.modifications.load(None)
        self.export.load({})
        self.log.clear()
        self._set_modified(False)

    def open_recipe(self, path: Path) -> bool:
        try:
            recipe = load_recipe(path)
        except ERRORS as error:
            self._failed(str(error))
            return False
        self.path = Path(path)
        self.set_recipe(recipe)
        self.statusBar().showMessage(f"Opened {path}")
        return True

    def save_recipe(self, path: Path) -> bool:
        try:
            save_recipe(self.recipe(), path)
        except ERRORS as error:
            self._failed(str(error))
            return False
        self.path = Path(path)
        self._set_modified(False)
        self.statusBar().showMessage(f"Saved {path}")
        return True

    def _open(self) -> None:
        chosen, _ = QFileDialog.getOpenFileName(
            self, "Open a recipe", str(self._base()), RECIPE_FILTER
        )
        if chosen:
            self.open_recipe(Path(chosen))

    def _save(self) -> None:
        if self.path is None:
            self._save_as()
        else:
            self.save_recipe(self.path)

    def _save_as(self) -> None:
        start = str(self.path or self._base() / "recipe.yaml")
        chosen, _ = QFileDialog.getSaveFileName(self, "Save the recipe", start, RECIPE_FILTER)
        if chosen:
            self.save_recipe(Path(chosen))

    # ---------------------------------------------------------------- running
    def busy(self) -> bool:
        return self._task is not None

    def start(self, *, dry_run: bool) -> bool:
        """Check (dry run) or build and export the recipe of the form, off the
        window's thread. Returns whether a run was started."""
        if self.busy():
            return False
        if self._preview is not None:  # one build at a time: let the preview end
            self._preview.wait()
        self._timer.stop()
        self.error = self.result = None
        try:
            recipe = self.recipe()
            if recipe.sweep:
                raise ValueError(
                    "this recipe has a sweep; run it from the command line with 'polysacc run'"
                )
        except ERRORS as error:
            self._failed(str(error))
            return False
        if not dry_run and self.output.text() is None:
            chosen = QFileDialog.getExistingDirectory(self, "Choose the output directory")
            if not chosen:
                return False
            self.output.set_text(chosen)
            recipe = self.recipe()
        base = self._base()
        self._task = Task(lambda: run(recipe, base, dry_run=dry_run), self)
        self._task.done.connect(self._done)
        self._task.failed.connect(self._failed)
        self._task.finished.connect(self._finished)
        for button in (self.check_button, self.export_button):
            button.setEnabled(False)
        self.statusBar().showMessage("Checking..." if dry_run else "Building and exporting...")
        self._task.start()
        return True

    def _done(self, result: Any) -> None:
        self.result = result
        self.log.setPlainText(result.log)
        self.tabs.setCurrentWidget(self.log)
        notes = len(result.warnings)
        if result.dry_run:
            message = "The recipe is valid; nothing was written"
        else:
            message = f"Written to {result.directory}"
            self.status.show_summary(result.summary())
        if notes:
            message += f" - {notes} warning{'s' if notes > 1 else ''}, see the log"
        self.statusBar().showMessage(message)

    def _failed(self, message: str) -> None:
        self.error = message
        self.log.setPlainText(f"error: {message}")
        self.tabs.setCurrentWidget(self.log)
        self.statusBar().showMessage("Not done: see the message in the log")

    def _finished(self) -> None:
        task, self._task = self._task, None
        if task is not None:
            task.deleteLater()
        for button in (self.check_button, self.export_button):
            button.setEnabled(True)
        if self._stale:
            self.update_status()

    def closeEvent(self, event: QCloseEvent) -> None:
        self._timer.stop()
        for task in (self._task, self._preview):
            if task is not None:
                task.wait()
        if self._modified and self.isVisible():
            answer = QMessageBox.question(
                self, "PolySacc Studio", "The recipe has changes that are not saved. Quit anyway?"
            )
            if answer != QMessageBox.StandardButton.Yes:
                event.ignore()
                return
        if self.view is not None:
            self.view.shutdown()
        event.accept()
