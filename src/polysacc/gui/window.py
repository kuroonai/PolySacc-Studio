"""The main window: the form on the left, the log of the last run on the right.

The window keeps no structure and does no chemistry. It turns the form into a
recipe (``recipe_data``), and Check, Export, Open and Save call
``polysacc.recipe`` with it, which is exactly what the command line does.
"""

from __future__ import annotations

import traceback
from collections.abc import Callable
from functools import partial
from pathlib import Path
from typing import Any

from PySide6.QtCore import QEvent, QObject, Qt, QThread, QTimer, QUrl, Signal
from PySide6.QtGui import (
    QAction,
    QActionGroup,
    QCloseEvent,
    QDesktopServices,
    QFontDatabase,
    QKeySequence,
)
from PySide6.QtWidgets import (
    QAbstractSpinBox,
    QApplication,
    QComboBox,
    QDialog,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMenu,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QRadioButton,
    QScrollArea,
    QSizePolicy,
    QSpinBox,
    QSplitter,
    QStyle,
    QTabBar,
    QTabWidget,
    QToolBar,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from polysacc import __version__
from polysacc.gui import units
from polysacc.gui.composer import ComposerPanel
from polysacc.gui.layout import Block, LayoutView
from polysacc.gui.panels import (
    DirectoryField,
    ExportPanel,
    ModificationsPanel,
    StructurePanel,
    _row,
)
from polysacc.gui.status import StatusPanel
from polysacc.recipe import (
    Cancelled,
    Recipe,
    Settings,
    available,
    catalog,
    format_installation,
    installation,
    load_recipe,
    load_settings,
    minimize,
    options,
    parse_recipe,
    preview,
    preview_layout,
    run,
    save_recipe,
    save_settings,
    stoppable,
    turned_rotation,
    written_out,
)

RECIPE_FILTER = "Projects: recipe files (*.yaml *.yml);;All files (*)"
ERRORS = (ValueError, OSError, NotImplementedError)
PREVIEW_DELAY = 500  # milliseconds without a change before the live display is rebuilt


DOCUMENTS = {"User guide of the window": "GUI.md", "Command-line reference": "CLI.md"}


class WheelGuard(QObject):
    """Keeps the mouse wheel for scrolling the form. A box with choices or a
    number changes with the wheel only after it was clicked; otherwise the
    wheel event goes on to the page behind it."""

    def eventFilter(self, watched: QObject, event: QEvent) -> bool:
        if not isinstance(watched, QComboBox | QAbstractSpinBox):
            return False
        if event.type() == QEvent.Type.Show:
            # the default lets a turn of the wheel give the box the focus
            watched.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        elif event.type() == QEvent.Type.Wheel and not watched.hasFocus():
            event.ignore()
            return True
        return False


class EngineTask(QThread):
    """Runs simulation programs off the window's thread and passes on what they print."""

    line = Signal(str)
    done = Signal(object)
    failed = Signal(str)

    def __init__(self, directory: Path, engines: list[str], settings: Settings, parent: QWidget):
        super().__init__(parent)
        self._directory, self._engines, self._settings = directory, engines, settings
        self.stop = False

    def run(self) -> None:
        results = []
        try:
            for engine in self._engines:
                self.line.emit(f"--- {engine}")
                result = minimize(
                    self._directory, engine, settings=self._settings,
                    on_output=self.line.emit, stop=lambda: self.stop,
                )  # fmt: skip
                self.line.emit(result.summary())
                results.append(result)
                if self.stop:
                    break
        except ERRORS as error:
            self.failed.emit(str(error))
        else:
            self.done.emit(results)


class Task(QThread):
    """Runs one function off the window's thread and reports how it ended."""

    done = Signal(object)
    failed = Signal(str)

    def __init__(self, function: Callable[[], Any], parent: QWidget) -> None:
        super().__init__(parent)
        self._function = function
        self._stopped = False

    def stop(self) -> None:
        """The result is no longer wanted: a build ends at its next checkpoint,
        and nothing is reported."""
        self._stopped = True

    def run(self) -> None:
        try:
            with stoppable(lambda: self._stopped):
                result = self._function()
        except Cancelled:
            return
        except ERRORS as error:
            self.failed.emit(str(error))
        except Exception:  # a fault of the program: said, not swallowed
            self.failed.emit(
                "the program met a fault it did not expect; please report it with "
                "this text:\n" + traceback.format_exc()
            )
        else:
            self.done.emit(result)


# changes of the form that follow each other within this time (ms) are one step of undo
RECORD_DELAY = 400
# the number of steps that can be taken back
HISTORY_LIMIT = 100
# the free distance (A) a new pinned component is given above the others
STACK_GAP = 10.0
# the pages of the form, in the order of the work; "system" only for a system
PAGE_TITLES = {
    "project": "Project",
    "system": "System",
    "structure": "Structure",
    "modifications": "Modifications",
    "export": "Force field and files",
}


class MainWindow(QMainWindow):
    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.result: Any = None
        self.error: str | None = None
        self._task: Task | EngineTask | None = None
        self.engine_runs: list[Any] = []
        self._preview: Task | None = None
        self._stale = False
        self.preview_error: str | None = None
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(PREVIEW_DELAY)
        self._timer.timeout.connect(self.update_status)
        # undo: the recipes the form has held, the newest last, and those taken back
        self._history: list[Recipe] = []
        self._future: list[Recipe] = []
        self._restoring = False
        self._recorder = QTimer(self)
        self._recorder.setSingleShot(True)
        self._recorder.setInterval(RECORD_DELAY)
        self._recorder.timeout.connect(self._record)
        self._modified = False
        self._options = options()
        # keys of a recipe the form has no widgets for; kept as they are
        self._kept: dict[str, Any] = {}

        self.name = QLineEdit("system")
        self.seed = QSpinBox()
        self.seed.setRange(0, 2**31 - 1)
        self.output = DirectoryField("where the files are written")
        project = QGroupBox("Project")
        form = QFormLayout(project)
        form.addRow("Name of the files", self.name)
        form.addRow("Random seed", self.seed)
        form.addRow("Output directory", self.output)
        # the first decision: one structure, or several put together
        self.kind_one = QRadioButton("One structure: a crystal, a surface or a molecule")
        self.kind_system = QRadioButton("A system of several components in one box")
        self.kind_one.setChecked(True)
        kind_note = QLabel(
            "A system holds several structures, for example two surfaces with chains and "
            "water between them, or a number of chains in salt water. Each component is "
            "designed like one structure; the page System lists them and says where each goes."
        )
        kind_note.setWordWrap(True)
        what = QGroupBox("What is built")
        what_column = QVBoxLayout(what)
        what_column.addWidget(self.kind_one)
        what_column.addWidget(self.kind_system)
        what_column.addWidget(kind_note)
        general = QWidget()
        general_column = QVBoxLayout(general)
        general_column.setContentsMargins(0, 0, 0, 0)
        general_column.addWidget(what)
        general_column.addWidget(project)

        self.structure = StructurePanel(self._options)
        self.modifications = ModificationsPanel(self._options)
        self.export = ExportPanel(self._options)
        self.composer = ComposerPanel(self._options, self._new_component)
        # the component of a system that the pages Structure and Modifications show
        self._component = -1
        self._switching = False
        # a pinned component that was just added and has no place yet
        # pinned components that were added and are to be put above the others
        self._stack: list[dict[str, Any]] = []
        self._selecting = False
        # counts the changes of the form, to know whether what is shown is of the form as it is
        self._changes = 0
        self._shown_of = 0
        self._refused: list[str] = []
        self.check_button = QPushButton("Check")
        self.check_button.setToolTip("Check the recipe and list the files; write nothing")
        self.export_button = QPushButton("Build and export")
        self.export_button.setDefault(True)

        # one page for each stage of the work, so that no page is long
        self.pages = QTabWidget()
        self.pages.setDocumentMode(True)
        # the pages by name; their order and numbers depend on what is built
        self._page: dict[str, QScrollArea] = {}
        # on the two design pages of a system: which component they show
        self.component_pick: dict[str, QComboBox] = {}
        self._pick_rows: list[QWidget] = []
        for key, panel in (
            ("project", general),
            ("system", self.composer),
            ("structure", self.structure),
            ("modifications", self.modifications),
            ("export", self.export),
        ):
            page = QWidget()
            column = QVBoxLayout(page)
            if key in ("structure", "modifications"):
                pick = QComboBox()
                pick.setToolTip("The component of the system that this page shows")
                pick.activated.connect(self.composer.list.setCurrentRow)
                back = QPushButton("All components...")
                back.setToolTip("Go to the page System")
                back.clicked.connect(partial(self.show_named, "system"))
                row = _row(QLabel("Component"), pick, back)
                self.component_pick[key] = pick
                self._pick_rows.append(row)
                column.addWidget(row)
            column.addWidget(panel)
            column.addStretch(1)
            scroll = QScrollArea()
            scroll.setWidgetResizable(True)
            scroll.setFrameShape(QScrollArea.Shape.NoFrame)
            scroll.verticalScrollBar().setSingleStep(24)
            scroll.setWidget(page)
            self._page[key] = scroll
            self.pages.addTab(scroll, PAGE_TITLES[key])
        self._guard = WheelGuard(self)
        application = QApplication.instance()
        if application is not None:
            application.installEventFilter(self._guard)
        left = QWidget()
        left_column = QVBoxLayout(left)
        left_column.setContentsMargins(0, 0, 0, 0)
        left_column.addWidget(self.pages, 1)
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
        self.form, self.splitter = left, splitter
        self.status = StatusPanel()
        self.status.refresh.connect(self.update_status)
        self.status.live.toggled.connect(lambda on: self.update_status() if on else None)
        # arrows that fold the form and the summary away, for a larger 3D view
        self.form_toggle = QToolButton()
        self.form_toggle.setAutoRaise(True)
        self.form_toggle.setFixedWidth(16)
        self.form_toggle.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Expanding)
        self.form_toggle.clicked.connect(lambda: self.set_form_visible(self.form.isHidden()))
        self.summary_toggle = QToolButton()
        self.summary_toggle.setAutoRaise(True)
        self.summary_toggle.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.summary_toggle.setText("Summary")
        self.summary_toggle.clicked.connect(
            lambda: self.set_summary_visible(self.status.isHidden())
        )
        right = QWidget()
        right_row = QHBoxLayout(right)
        right_row.setContentsMargins(0, 0, 0, 0)
        right_row.setSpacing(2)
        right_row.addWidget(self.form_toggle)
        right_column = QVBoxLayout()
        right_column.setContentsMargins(0, 0, 0, 0)
        right_row.addLayout(right_column, 1)
        right_column.addWidget(self.summary_toggle)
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
            self.view.component_clicked.connect(self.composer.select)
            self.view.dropped.connect(self.composer.add)
            self.view.moved.connect(self._component_moved)
            self.view.turned.connect(self._component_turned)
            self.tabs.addTab(self.view, "3D view")
        # pictures for a paper: the figure, drawn as its file will be
        self.figure_view: Any = None
        try:
            from polysacc.gui.figure import FigureView
        except ImportError:  # the drawing needs Pillow and PyVista
            missing = QLabel("Figures need PyVista and Pillow:  pip install polysacc[gui]")
            missing.setAlignment(Qt.AlignmentFlag.AlignCenter)
            self.tabs.addTab(missing, "Figure")
        else:
            self.figure_view = FigureView(self._view_of_the_display)
            self.figure_view.recipe_path = lambda: self.path
            self.figure_view.wrote.connect(self.log.appendPlainText)
            self.tabs.addTab(self.figure_view, "Figure")
            if self.view is not None:
                self.view.image_asked.connect(self.show_figure)
        # the plan of a system: its components as rectangles that can be dragged
        self.layout_view = LayoutView()
        self.layout_view.picked.connect(self.composer.select)
        self.layout_view.placed.connect(self.composer.move_to)
        self.layout_view.asked.connect(self._plan_menu)
        self.tabs.addTab(self.layout_view, "Layout")
        self.tabs.addTab(self.log, "Log")
        right_column.addWidget(self.tabs, 1)
        splitter.addWidget(right)
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 1)
        # the names of the pages stay in sight while the form is folded away:
        # a click on one brings the form back at that page
        self.page_bar = QTabBar()
        self.page_bar.setDocumentMode(True)
        self.page_bar.setExpanding(False)
        self.page_bar.setToolTip("Show the form at this page")
        self.pages.currentChanged.connect(self.page_bar.setCurrentIndex)
        self.page_bar.tabBarClicked.connect(self.show_page)
        central = QWidget()
        central_column = QVBoxLayout(central)
        central_column.setContentsMargins(0, 0, 0, 0)
        central_column.setSpacing(0)
        central_column.addWidget(self.page_bar)
        central_column.addWidget(splitter, 1)
        self.setCentralWidget(central)
        self.resize(1400, 900)
        splitter.setSizes([620, 780])
        self._folded: tuple[bool, bool] | None = None
        self.set_form_visible(True)
        self.set_summary_visible(True)

        try:
            self.settings = load_settings()
            problem = None
        except ERRORS as error:
            self.settings, problem = Settings(), str(error)
        # a settings file that could not be read is not written over by this window
        self._settings_unread = problem is not None
        units.set_unit(self.settings.length_unit)
        self.actions_by_name: dict[str, QAction] = {}
        self._menus()
        self._apply_settings()
        self.export.forcefield.currentIndexChanged.connect(self._locate_hint)

        self.check_button.clicked.connect(lambda: self.start(dry_run=True))
        self.export_button.clicked.connect(lambda: self.start(dry_run=False))
        self.structure.changed.connect(self._structure_changed)
        self.structure.changed.connect(self._design_changed)
        self.modifications.changed.connect(self._design_changed)
        self.composer.selected.connect(self._component_selected)
        self.composer.toggled.connect(self._arrange_pages)
        self.composer.added.connect(self._component_added)
        self.composer.copied.connect(self._component_copied)
        self.composer.changed.connect(self._design_title)
        self.composer.design.connect(partial(self.show_named, "structure"))
        self.kind_system.toggled.connect(self._kind_chosen)
        self.seed.valueChanged.connect(self.structure.polymer.set_seed)
        for signal in (
            self.name.textChanged,
            self.seed.valueChanged,
            self.output.changed,
            self.structure.changed,
            self.modifications.changed,
            self.export.changed,
            self.composer.changed,
        ):
            signal.connect(self._touched)
        self._structure_changed()
        self._arrange_pages()
        self._set_modified(False)
        self._history_start()
        self.statusBar().showMessage(problem or "Ready")
        self._timer.start()

    # ------------------------------------------------------ menus and toolbar
    def _view_of_the_display(self) -> Any:
        """Where the 3D view looks from, for the figure (None: it shows nothing)."""
        if self.view is None or self.view.renderer.scene is None:
            return None
        from polysacc.draw.solid import view_from

        return view_from(self.view.plotter)

    def show_figure(self) -> None:
        """Bring the tab Figure to the front, looking as the 3D view looks."""
        if self.figure_view is None:
            return
        self.tabs.setCurrentWidget(self.figure_view)
        if not self.figure_view.figure.panels:
            self.figure_view.copy_camera()

    def set_form_visible(self, visible: bool) -> None:
        """Show the form on the left, or fold it away for a wider 3D view."""
        self.form.setVisible(visible)
        self.page_bar.setVisible(not visible)
        self.form_toggle.setArrowType(
            Qt.ArrowType.LeftArrow if visible else Qt.ArrowType.RightArrow
        )
        self.form_toggle.setToolTip(("Hide" if visible else "Show") + " the form (F9)")

    def set_summary_visible(self, visible: bool) -> None:
        """Show the summary above the 3D view, or fold it away."""
        self.status.setVisible(visible)
        self.summary_toggle.setArrowType(
            Qt.ArrowType.DownArrow if visible else Qt.ArrowType.RightArrow
        )
        self.summary_toggle.setToolTip(("Hide" if visible else "Show") + " the summary (F10)")

    def show_page(self, index: int) -> None:
        """Bring the form back, at this page (a click on the names above a large view)."""
        if index < 0:
            return
        if self._folded is not None:
            self.maximize_view()  # gives back the summary as it was
        self.pages.setCurrentIndex(index)
        self.set_form_visible(True)

    def maximize_view(self) -> None:
        """Fold the form and the summary away; called again, bring back what was shown.

        The names of the pages stay above the view while the form is away.
        """
        if self._folded is None:
            self._folded = (not self.form.isHidden(), not self.status.isHidden())
            self.set_form_visible(False)
            self.set_summary_visible(False)
        else:
            form, summary = self._folded
            self._folded = None
            self.set_form_visible(form)
            self.set_summary_visible(summary)
        self.tabs.setCurrentIndex(0)

    def _action(
        self, menu: QMenu, name: str, text: str, slot: Callable[[], Any], shortcut: str = "",
        tip: str = "",
    ) -> QAction:  # fmt: skip
        action = QAction(text, self)
        if shortcut:
            action.setShortcut(QKeySequence(shortcut))
        if tip:
            action.setStatusTip(tip)
            action.setToolTip(tip)
        action.triggered.connect(lambda _checked=False: slot())
        menu.addAction(action)
        self.actions_by_name[name] = action
        return action

    def _menus(self) -> None:
        bar = self.menuBar()
        file = bar.addMenu("&File")
        new = self._action(file, "new", "&New", self._new, "Ctrl+N", "Start a new project")
        open_ = self._action(file, "open", "&Open project...", self._open, "Ctrl+O",
                             "Open a project: a recipe file, as 'polysacc run' takes")  # fmt: skip
        self.recent_menu = file.addMenu("Open &recent")
        save = self._action(file, "save", "&Save project", self._save, "Ctrl+S",
                            "Save the project as a recipe file, to go on later")  # fmt: skip
        self._action(file, "save_as", "Save project &as...", self._save_as, "Ctrl+Shift+S")
        file.addSeparator()
        self._action(file, "folder", "Open the output &folder", self.open_output_folder, "",
                     "Show the files of the last export")  # fmt: skip
        file.addSeparator()
        self._action(file, "quit", "&Quit", self.close, "Ctrl+Q")

        edit = bar.addMenu("&Edit")
        self._action(edit, "undo", "&Undo", self.undo, "Ctrl+Z",
                     "Take back the last change of the recipe")  # fmt: skip
        self._action(edit, "redo", "&Redo", self.redo, "Ctrl+Y",
                     "Make the change that was taken back again")  # fmt: skip
        edit.addSeparator()
        self._action(edit, "add_step", "&Add a modification step...", self._add_step, "Ctrl+M")
        edit.addSeparator()
        settings = self._action(
            edit, "settings", "&Settings...", self.open_settings, "Ctrl+,",
            "Where the force-field files and the simulation programs are",
        )  # fmt: skip

        view = bar.addMenu("&View")
        for index in range(len(PAGE_TITLES)):
            self._action(view, f"page{index}", f"Page {index + 1}",
                         partial(self._show_number, index),
                         f"Ctrl+{index + 1}")  # fmt: skip
        view.addSeparator()
        self._action(
            view, "toggle_form", "Show or hide the &form",
            lambda: self.set_form_visible(self.form.isHidden()), "F9",
            "Fold the form on the left away, or bring it back",
        )  # fmt: skip
        self._action(
            view, "toggle_summary", "Show or hide the s&ummary",
            lambda: self.set_summary_visible(self.status.isHidden()), "F10",
            "Fold the summary above the 3D view away, or bring it back",
        )  # fmt: skip
        self._action(
            view, "maximize_view", "&Largest 3D view", self.maximize_view, "F11",
            "Fold the form and the summary away; again to bring them back",
        )  # fmt: skip
        lengths = view.addMenu("Lengths &in")
        self.unit_actions: dict[str, QAction] = {}
        unit_group = QActionGroup(self)
        for key, label in (("angstrom", "&Angstrom (A)"), ("nm", "&Nanometres (nm)")):
            action = QAction(label, self, checkable=True)
            action.setChecked(key == self.settings.length_unit)
            action.setStatusTip(
                "The unit in which the window shows and takes lengths; the files stay as they are"
            )
            action.triggered.connect(lambda _checked=False, key=key: self.set_length_unit(key))
            unit_group.addAction(action)
            lengths.addAction(action)
            self.unit_actions[key] = action
            self.actions_by_name[f"lengths_{key}"] = action
        view.addSeparator()
        self._action(view, "show_view", "&3D view", lambda: self.tabs.setCurrentIndex(0), "F3")
        self._action(view, "show_log", "&Log", lambda: self.tabs.setCurrentWidget(self.log), "F4")
        if self.figure_view is not None:
            self._action(
                view, "show_figure", "&Figure",
                lambda: self.tabs.setCurrentWidget(self.figure_view), "F6",
                "The tab for pictures: image files at a stated size",
            )  # fmt: skip
        if self.view is not None:
            view.addSeparator()
            for label, box in (
                ("&Style", self.view.style_box),
                ("&Colour by", self.view.colour_box),
            ):
                menu = view.addMenu(label)
                group = QActionGroup(self)
                for index in range(box.count()):
                    action = QAction(box.itemText(index), self, checkable=True)
                    action.setChecked(index == box.currentIndex())
                    action.triggered.connect(
                        lambda _checked=False, box=box, index=index: box.setCurrentIndex(index)
                    )
                    group.addAction(action)
                    menu.addAction(action)
                box.currentIndexChanged.connect(
                    lambda index, group=group: group.actions()[index].setChecked(True)
                )
            for label, box_ in (
                ("Show &hydrogens", self.view.hydrogens),
                ("Show sol&vent", self.view.solvent),
                ("Show the &box", self.view.box),
            ):
                action = QAction(label, self, checkable=True)
                action.setChecked(box_.isChecked())
                action.toggled.connect(box_.setChecked)
                box_.toggled.connect(action.setChecked)
                view.addAction(action)
            view.addSeparator()
            self._action(view, "reset", "&Reset the view", self.view.reset_button.click, "Ctrl+R")
            self._action(
                view, "image", "Make a figure of this &view...", self.view.image_button.click
            )

        build = bar.addMenu("&Build")
        update = self._action(build, "update", "&Update the preview", self.update_status, "F5",
                              "Build the structure in memory and show it")  # fmt: skip
        live = QAction("Update &while editing", self, checkable=True)
        live.setChecked(self.status.live.isChecked())
        live.toggled.connect(self.status.live.setChecked)
        self.status.live.toggled.connect(live.setChecked)
        build.addAction(live)
        build.addSeparator()
        check = self._action(build, "check", "&Check the recipe",
                             lambda: self.start(dry_run=True), "Ctrl+T",
                             "Check the recipe and list the files; write nothing")  # fmt: skip
        export = self._action(build, "export", "&Build and export",
                              lambda: self.start(dry_run=False), "Ctrl+B",
                              "Build the structure and write the files")  # fmt: skip

        build.addSeparator()
        self.engine_menu = build.addMenu("Run the &minimization in")
        self._action(self.engine_menu, "minimize_all", "&Every exported engine",
                     self.run_engines, "Ctrl+Shift+M",
                     "Start each program that is set up, on the last export")  # fmt: skip
        self.engine_menu.addSeparator()
        for key in ("gromacs", "lammps", "amber", "charmm", "namd"):
            self._action(self.engine_menu, f"minimize_{key}", key.upper(),
                         partial(self.run_engines, [key]))  # fmt: skip
        self._action(build, "stop", "&Stop the running program", self.stop_engines, "",
                     "End the simulation program that is running")  # fmt: skip
        self.actions_by_name["stop"].setEnabled(False)

        tools = bar.addMenu("&Tools")
        tools.addAction(settings)
        self._action(tools, "installation", "&Installation report", self.show_installation, "",
                     "Packages, force-field files and programs on this computer")  # fmt: skip
        self._action(tools, "catalog", "What can be &named in a recipe", self.show_catalog, "",
                     "Crystals, modifications, force fields, water models and engines")  # fmt: skip

        help_ = bar.addMenu("&Help")
        for title, name in DOCUMENTS.items():
            self._action(help_, name, title, partial(self.open_document, name),
                         "F1" if name == "GUI.md" else "")  # fmt: skip
        help_.addSeparator()
        self._action(help_, "about", "&About PolySacc Studio", self._about)

        style = self.style()
        for action, icon in (
            (new, QStyle.StandardPixmap.SP_FileIcon),
            (open_, QStyle.StandardPixmap.SP_DialogOpenButton),
            (save, QStyle.StandardPixmap.SP_DialogSaveButton),
            (update, QStyle.StandardPixmap.SP_BrowserReload),
            (check, QStyle.StandardPixmap.SP_DialogApplyButton),
            (export, QStyle.StandardPixmap.SP_MediaPlay),
            (settings, QStyle.StandardPixmap.SP_FileDialogDetailedView),
        ):
            action.setIcon(style.standardIcon(icon))
        bar_ = QToolBar("Main")
        bar_.setObjectName("main")
        bar_.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        bar_.setMovable(False)
        for group_ in ((new, open_, save), (update, check, export), (settings,)):
            for action in group_:
                bar_.addAction(action)
            bar_.addSeparator()
        self.addToolBar(bar_)
        self.toolbar = bar_

    def _recent(self) -> None:
        self.recent_menu.clear()
        for text in self.settings.recent:
            action = self.recent_menu.addAction(text)
            action.triggered.connect(partial(self._open_recent, text))
        self.recent_menu.setEnabled(bool(self.settings.recent))

    def _open_recent(self, text: str, _checked: bool = False) -> None:
        if not self._may_discard("opening another project"):
            return
        if not self.open_recipe(Path(text)) and not Path(text).is_file():
            # a file that is gone leaves the list
            self.settings.recent = [entry for entry in self.settings.recent if entry != text]
            self._recent()

    def _remember(self, path: Path) -> None:
        self.settings.remember(path)
        try:
            if not self._settings_unread:
                save_settings(self.settings)
        except OSError:
            pass  # the list of recent files is a convenience
        self._recent()

    def set_length_unit(self, unit: str) -> None:
        """Show and take lengths in angstrom or in nanometres (``nm``) from
        now on; kept in the settings. Nothing that is built or written changes."""
        if unit != self.settings.length_unit:
            self.settings = self.settings.model_copy(update={"length_unit": unit})
            if not self._settings_unread:
                try:
                    save_settings(self.settings)
                except OSError as error:
                    self._failed(f"the settings could not be saved: {error}")
        self._apply_unit()

    def _apply_unit(self) -> None:
        # the form is not changed by this: every field holds angstrom
        units.set_unit(self.settings.length_unit)
        for key, action in self.unit_actions.items():
            action.setChecked(key == self.settings.length_unit)

    def _apply_settings(self) -> None:
        self._apply_unit()
        self.export.set_places(installation(self.settings)["forcefields"])
        self._recent()

    def _locate_hint(self) -> None:
        if not self.export.located():
            self.statusBar().showMessage(
                "The files of this force field have not been located: see Tools > Settings"
            )

    def open_settings(self, dialog: Any = None) -> bool:
        """Edit the settings of this computer; returns whether they were changed."""
        from polysacc.gui.settings import SettingsDialog

        dialog = dialog or SettingsDialog(self._options, self.settings, self)
        if dialog.exec() != QDialog.DialogCode.Accepted:
            return False
        self.settings = dialog.settings()
        try:
            path = save_settings(self.settings)
        except OSError as error:
            self._failed(f"the settings could not be saved: {error}")
            return False
        self._apply_settings()
        self.statusBar().showMessage(f"Settings saved in {path}")
        self._touched_settings()
        return True

    def _touched_settings(self) -> None:
        """Where the files are may change what can be built: build again."""
        self.status.show_pending()
        if self.status.live.isChecked():
            self._timer.start()

    def _add_step(self) -> None:
        self.show_named("modifications")
        self.modifications.add_button.click()

    # ------------------------------------------------- simulation programs
    def export_directory(self) -> Path | None:
        """Where the files of the last export are, or of the output directory."""
        directory = None
        if self.result is not None and not getattr(self.result, "dry_run", True):
            directory = getattr(self.result, "directory", None)
        chosen = self.output.text()
        if directory is None and chosen is not None:
            directory = self._base() / chosen
        return Path(directory) if directory is not None and Path(directory).is_dir() else None

    def run_engines(self, engines: list[str] | None = None) -> bool:
        """Run the starter minimization of the exported files in the simulation
        programs of the settings; what they print goes to the log. Returns
        whether a run was started."""
        if self.busy():
            return False
        directory = self.export_directory()
        if directory is None:
            self._failed("nothing has been exported yet: use Build and export first")
            return False
        if engines is None:
            there = available(directory)
            engines = [e for e in there if self.settings.engines.get(e)]
            if not engines:
                self._failed(
                    f"nothing to run in {directory}. Files are there for: "
                    f"{', '.join(there) or 'no engine'}; programs are set for: "
                    f"{', '.join(self.settings.engines) or 'none'}. "
                    "Set the programs in Tools > Settings."
                )
                return False
        self.error = None
        self.engine_runs = []
        self.log.clear()
        self.tabs.setCurrentWidget(self.log)
        task = EngineTask(directory, list(engines), self.settings, self)
        task.line.connect(self.log.appendPlainText)
        task.done.connect(self._engines_done)
        task.failed.connect(self._engines_failed)
        task.finished.connect(self._finished)
        self._task = task
        self._set_busy(True)
        self.actions_by_name["stop"].setEnabled(True)
        self.statusBar().showMessage(f"Running {', '.join(engines)}...")
        task.start()
        return True

    def stop_engines(self) -> None:
        if isinstance(self._task, EngineTask):
            self._task.stop = True
            self.statusBar().showMessage("Stopping...")

    def _engines_done(self, results: list[Any]) -> None:
        self.engine_runs = results
        failed = [run.engine for run in results if not run.ok]
        self.statusBar().showMessage(
            f"Not done in {', '.join(failed)}: see the log"
            if failed
            else f"The minimization ended without an error in {len(results)} "
            f"program{'s' if len(results) != 1 else ''}"
        )

    def _engines_failed(self, message: str) -> None:
        self.error = message
        self.log.appendPlainText(f"error: {message}")
        self.statusBar().showMessage("Not done: see the message in the log")

    def show_installation(self) -> None:
        self.log.setPlainText(format_installation(installation(self.settings)))
        self.tabs.setCurrentWidget(self.log)

    def show_catalog(self) -> None:
        lines: list[str] = []
        for kind, entries in catalog(tuple(self._kept.get("definitions", ()))).items():
            lines.append(f"{kind}:")
            lines += [f"  {entry}" for entry in entries]
        self.log.setPlainText("\n".join(lines))
        self.tabs.setCurrentWidget(self.log)

    def open_output_folder(self) -> None:
        directory = getattr(self.result, "directory", None)
        chosen = self.output.text()
        if directory is None and chosen is not None:
            directory = self._base() / chosen
        if directory is None or not Path(directory).is_dir():
            self.statusBar().showMessage("Nothing has been written yet")
            return
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(directory)))

    def document(self, name: str) -> Path | None:
        """A document of the source tree, when the program runs from one."""
        path = Path(__file__).resolve().parents[3] / "docs" / name
        return path if path.is_file() else None

    def open_document(self, name: str) -> None:
        path = self.document(name)
        if path is None:
            self.statusBar().showMessage(f"{name} is in the docs directory of the source")
        else:
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(path)))

    def _about(self) -> None:
        QMessageBox.about(
            self,
            "About PolySacc Studio",
            f"PolySacc Studio {__version__}\n\n"
            "Builds polysaccharide structures, functionalizes them and writes the "
            "structure and parameter files of simulation programs.\n\n"
            "The window edits a recipe; 'polysacc run' gives the same files from it. "
            "The log of every run cites the structures and force fields used.",
        )

    # ------------------------------------------------------------- the recipe
    def _new_component(self, kind: str) -> tuple[dict[str, Any], dict[str, Any] | None]:
        """Structure and modifications of a component that is added to a system;
        for "current" what the form holds, which becomes the first component."""
        if kind == "current":
            return self.structure.data(), self.modifications.data()
        return self._new_structure(kind), None

    def _kind_chosen(self, system: bool) -> None:
        """One structure or a system. The structure worked on alone is the
        selected component: what was changed there goes back into it."""
        row = self.composer.list.currentRow()
        if system and not self.composer.isChecked() and 0 <= row < len(self.composer.components):
            self.composer.components[row]["structure"] = self.structure.data()
            self.composer.components[row]["functionalize"] = self.modifications.data()
        self.composer.setChecked(system)

    def _component_added(self, kind: str) -> None:
        """Stay on the page System while the system is put together; what a
        component is, is set later with "Design this component". A new system
        is shown as its plan."""
        self._arrange_pages()
        self.show_named("system")
        if kind == "current":
            self.tabs.setCurrentWidget(self.layout_view)
        elif self.composer.movable() and len(self.composer.components) > 1:
            # a new pinned component is put above the others, not into them
            self._stack.append(self.composer.components[self.composer.current()])

    def _arrange_pages(self) -> None:
        """The pages in the order of the work: for a system the page System
        comes second, for one structure it is not shown."""
        system = self.composer.isChecked()
        order = [key for key in PAGE_TITLES if system or key != "system"]
        shown = self.pages.currentWidget()
        self.pages.blockSignals(True)
        while self.pages.count():
            self.pages.removeTab(0)
        while self.page_bar.count():
            self.page_bar.removeTab(0)
        for number, key in enumerate(order, start=1):
            title = f"{number}  {PAGE_TITLES[key]}"
            self.pages.addTab(self._page[key], title)
            self.page_bar.addTab(title)
        index = max(self.pages.indexOf(shown), 0)
        self.pages.setCurrentIndex(index)
        self.pages.blockSignals(False)
        self.page_bar.setCurrentIndex(index)
        for slot in range(len(PAGE_TITLES)):
            action = self.actions_by_name.get(f"page{slot}")
            if action is not None:
                action.setVisible(slot < len(order))
                if slot < len(order):
                    action.setText(f"{slot + 1} {PAGE_TITLES[order[slot]]}")
        self.tabs.setTabVisible(self.tabs.indexOf(self.layout_view), system)
        for button, on in ((self.kind_system, system), (self.kind_one, not system)):
            button.blockSignals(True)
            button.setChecked(on)
            button.blockSignals(False)
        self._design_title()

    def show_named(self, key: str) -> None:
        """Show the page with this name (project, system, structure, modifications, export)."""
        index = self.pages.indexOf(self._page[key])
        if index >= 0:
            self.pages.setCurrentIndex(index)

    def _show_number(self, index: int) -> None:
        if index < self.pages.count():
            self.show_page(index)  # also brings a folded form back

    def _new_structure(self, kind: str) -> dict[str, Any]:
        """The structure of a component that is added to a system."""
        crystal = self.structure.defaults()
        if kind == "crystal":
            return crystal
        if kind == "slab":
            return {
                "type": "crystal",
                "crystal": crystal["crystal"],
                "slab": {"hkl": crystal["faces"][0]["hkl"], "width": 4, "layers": 4},
                "repeats": 4,
                "periodic_chain": True,
            }
        polysaccharides = self._options["polysaccharides"]
        if kind == "polymer" and polysaccharides:
            return {"type": "polymer", "polysaccharide": next(iter(polysaccharides)), "length": 10}
        return {"type": "chain", "sequence": self._options["crystals"][crystal["crystal"]]["chain"]}

    def composing(self) -> bool:
        """Whether the form describes a system of several components."""
        return self.composer.isChecked() and bool(self.composer.components)

    def _component_selected(self, row: int) -> None:
        """Show the design of another component on the pages Structure and
        Modifications (or, with -1, leave the system for one structure)."""
        self._component = row if self.composer.isChecked() else -1
        if 0 <= row < len(self.composer.components) and self.composer.isChecked():
            component = self.composer.components[row]
            # showing another component changes nothing in the recipe
            self._switching = self._selecting = True
            self.structure.load(component["structure"])
            self._structure_changed()
            self.modifications.load(component.get("functionalize"))
            self._switching = self._selecting = False
        self._design_title()
        self._movable()

    def _show_layout(self, scene: Any) -> None:
        """Give the plan the box around each component of what was built."""
        blocks: list[Block] = []
        lengths: tuple[float, float, float] | None = None
        if scene is not None and scene.box is not None:
            lengths = (float(scene.box[0][0]), float(scene.box[1][1]), float(scene.box[2][2]))
        if scene is not None and self.composing():
            for number, name in enumerate(self.composer.names()):
                if name not in scene.component_names:
                    continue
                xyz = scene.xyz[scene.component == scene.component_names.index(name)]
                if not len(xyz):
                    continue
                low, high = xyz.min(axis=0), xyz.max(axis=0)
                component = self.composer.components[number]
                pinned = (component.get("place") or {}).get("pinned") is not None
                copies = component.get("copies", 1)
                blocks.append(
                    Block(
                        name,
                        (float(low[0]), float(low[1]), float(low[2])),
                        (float(high[0]), float(high[1]), float(high[2])),
                        pinned,
                        # a component that fills the box along a direction is periodic there
                        tuple(  # type: ignore[arg-type]
                            pinned and lengths is not None and high[k] - low[k] > lengths[k] - 3.0
                            for k in range(3)
                        ),
                        number,
                        name in self.composer._flagged,
                        "" if pinned else f"{copies} placed at random",
                    )
                )
        self.layout_view.set_blocks(blocks, lengths)
        # the components that were added are put above the others, in the
        # order they came; one that is not built yet waits for the next build
        self._stack = [c for c in self._stack if any(c is o for o in self.composer.components)]
        waiting = {c["name"] for c in self._stack}
        if lengths is not None:
            for component in list(self._stack):
                new = next((b for b in blocks if b.name == component["name"]), None)
                if new is None:
                    continue
                self._stack = [c for c in self._stack if c is not component]
                waiting.discard(new.name)
                settled = [b for b in blocks if b.name not in waiting and b.name != new.name]
                size = tuple(top - low for top, low in zip(new.high, new.low))
                put = self._put_above(new.name, size, new.locked, settled, lengths)  # type: ignore[arg-type]
                if put is not None:
                    k, centre = put
                    shift = [0.0, 0.0, 0.0]
                    shift[k] = centre - new.centre()[k]
                    blocks[blocks.index(new)] = new.moved(tuple(shift))  # type: ignore[arg-type]
                    grown = list(lengths)
                    grown[k] = max(grown[k], self.composer.box["xyz"[k]].value())
                    lengths = tuple(grown)  # type: ignore[assignment]

    def _put_above(
        self,
        name: str,
        size: tuple[float, float, float],
        locked: tuple[bool, bool, bool],
        blocks: list[Block],
        lengths: tuple[float, float, float],
    ) -> tuple[int, float] | None:
        """Move a pinned component clear of the other pinned ones, with a gap,
        and let the box grow to hold it: above them along z, or beside them
        along x or y where a component is periodic along z and leaves no room
        above it. Returns the direction and the place of its centre there, or
        None where nothing is done: it is alone, or no direction is free."""
        names = self.composer.names()
        others = [b for b in blocks if b.pinned and b.name != name and b.name in names]
        if not others:
            return None
        free = [k for k in (2, 0, 1) if not locked[k] and not any(b.locked[k] for b in others)]
        if not free:
            self.statusBar().showMessage(
                f"{name} lies in another component, and the components are periodic "
                "along every direction: design one of them"
            )
            return None
        k = free[0]
        axis = "xyz"[k]
        for other in others:
            # one left at the middle of the box would follow the box as it grows
            place = self.composer.components[names.index(other.name)].get("place") or {}
            if ((place.get("pinned") or {}).get("position") or [None] * 3)[k] is None:
                self.composer.move_to(other.name, {axis: round(other.centre()[k], 2)})
        bottom = max(b.high[k] for b in others) + STACK_GAP
        if bottom + size[k] + STACK_GAP > lengths[k]:
            self.composer.box_set[axis].setChecked(True)
            self.composer.box[axis].setValue(round(bottom + size[k] + STACK_GAP, 1))
        centre = round(bottom + size[k] / 2.0, 2)
        self.composer.move_to(name, {axis: centre})
        if k != 2:
            self.statusBar().showMessage(
                f"{name} was put beside the others along {axis}: a component is periodic along z"
            )
        return k, centre

    def _layout_of_the_form(self) -> None:
        """What cannot be built at all (a component reaches outside the box,
        say) is still shown: the last plan, with the pinned components where
        the form puts them now, so that they can be dragged back."""
        plan = self.layout_view.plan
        names = self.composer.names()
        blocks = []
        for block in plan.blocks:
            if block.name not in names:
                continue
            place = self.composer.components[names.index(block.name)].get("place") or {}
            position = (place.get("pinned") or {}).get("position") or [None] * 3
            centre = block.centre()
            shift = tuple(0.0 if p is None else p - c for p, c in zip(position, centre))
            blocks.append(block.moved(shift))  # type: ignore[arg-type]
        box = plan.box
        if box is not None:
            ticks = self.composer.box_set
            box = tuple(  # type: ignore[assignment]
                self.composer.box[axis].value() if ticks[axis].isChecked() else old
                for axis, old in zip("xyz", box)
            )
        self.layout_view.set_blocks(blocks, box)

    def _plan_menu(self, name: str, where: Any) -> None:
        """A right click on the plan: the menu of that component, as in the list."""
        names = self.composer.names()
        self.composer.menu(names.index(name) if name in names else -1).exec(where)

    def _component_copied(self, source: str) -> None:
        """A copy of a pinned component would lie in the one it was copied
        from: it is put above the others."""
        plan = self.layout_view.plan
        block = next((b for b in plan.blocks if b.name == source), None)
        copy_ = self.composer.components[self.composer.current()]["name"]
        if block is None or plan.box is None or not self.composer.movable():
            return
        size = tuple(top - low for top, low in zip(block.high, block.low))
        self._put_above(copy_, size, block.locked, list(plan.blocks), plan.box)  # type: ignore[arg-type]

    def _repair_box(self, message: str) -> bool:
        """A box length that a periodic component fixes is not asked for, and
        one that nothing fixes is: set the ticks instead of reporting it."""
        for axis in "xyz":
            tick = self.composer.box_set[axis]
            if f"the box length along {axis} is fixed by" in message and tick.isChecked():
                tick.setChecked(False)
                return True
            if f"the box needs a length along {axis}" in message and not tick.isChecked():
                tick.setChecked(True)
                return True
        return False

    def _design_title(self) -> None:
        """Say on the two pages whose design they show."""
        name = None
        if self.composing() and 0 <= self._component < len(self.composer.components):
            name = self.composer.components[self._component]["name"]
        self.layout_view.set_selected(name)
        for panel, title in ((self.structure, "Structure"), (self.modifications, "Modifications")):
            panel.setTitle(title + (f" of the component {name}" if name else ""))
        names = self.composer.names() if name else []
        for pick in self.component_pick.values():
            pick.blockSignals(True)
            pick.clear()
            pick.addItems(names)
            pick.setCurrentIndex(self._component if name else -1)
            pick.blockSignals(False)
        for row in self._pick_rows:
            row.setVisible(bool(name))

    def _design_changed(self) -> None:
        if self._switching or not self.composing():
            return
        self.composer.set_design(self.structure.data(), self.modifications.data())

    def _movable(self) -> None:
        """Tell the view which component a drag moves: the selected one, if it
        is pinned and the view shows the system."""
        if self.view is None:
            return
        scene = self.view.scene
        number = None
        if self.composing() and self.composer.movable() and scene is not None:
            name = self.composer.components[self.composer.current()]["name"]
            if name in getattr(scene, "component_names", []):
                number = scene.component_names.index(name)
        self.view.set_movable(number)

    def _component_centre(self) -> list[float] | None:
        """Where the selected component is in the view: the centre of its box."""
        scene = self.view.scene if self.view is not None else None
        if scene is None or self.view.movable is None:
            return None
        xyz = scene.xyz[scene.component == self.view.movable]
        return [float(v) for v in (xyz.min(axis=0) + xyz.max(axis=0)) / 2.0]

    def _component_moved(self, dx: float, dy: float, dz: float) -> None:
        """A drag in the 3D view: the place of the form moves by that much
        (the view may show an older build), along the directions of the drag."""
        centre = self._component_centre()
        row = self.composer.current()
        if centre is None or row < 0:
            return
        component = self.composer.components[row]
        position = ((component.get("place") or {}).get("pinned") or {}).get("position")
        moved = {
            axis: round((centre[k] if not position or position[k] is None else position[k]) + d, 2)
            for k, (axis, d) in enumerate(zip("xyz", (dx, dy, dz)))
            if abs(d) > 1e-3
        }
        if moved:
            self.composer.move_to(component["name"], moved)

    def _component_turned(self, axis: list[float], degrees: float) -> None:
        if self._component_centre() is None:
            return
        try:
            rotation = turned_rotation(self.composer.selected_rotation(), axis, degrees)
        except ERRORS as error:
            self._failed(str(error))
            return
        self.composer.set_rotation(list(rotation))

    def recipe_data(self) -> dict[str, Any]:
        """The form as recipe data, not yet checked."""
        if self.composing():
            self._design_changed()
            system = self.composer.data()
            files = self.export.data()
            files.pop("cell", None)
            if files.get("solvate") is not None:
                solvate = dict(files["solvate"])
                solvate.pop("region", None)
                solvate.pop("thickness", None)
                solvate["within"] = system["within"]
                files["solvate"] = solvate
            return {
                **{key: value for key, value in self._kept.items() if key != "ions"},
                "name": self.name.text().strip(),
                "seed": self.seed.value(),
                "components": system["components"],
                "box": system["box"],
                "placement": system["placement"],
                **files,
                "ions": system["ions"] if files.get("solvate") is not None else None,
                "output": self.output.text() or ".",
            }
        files = self.export.data()
        if files.get("solvate") is not None:  # the region of a system is not for one structure
            files["solvate"] = {k: v for k, v in files["solvate"].items() if k != "within"}
        return {
            **self._kept,
            "name": self.name.text().strip(),
            "seed": self.seed.value(),
            "structure": self.structure.data(),
            "functionalize": self.modifications.data(),
            **files,
            "output": self.output.text() or ".",
        }

    def recipe(self) -> Recipe:
        """The checked recipe of the form; raises ``RecipeError`` with what to change."""
        return parse_recipe(self.recipe_data(), "the form")

    def set_recipe(self, recipe: Recipe) -> None:
        self.result = None
        self._stack = []
        data = recipe.model_dump(mode="json")
        self._kept = {key: data[key] for key in ("definitions", "sweep") if data[key]}
        if not data["components"] and data["ions"]:
            self._kept["ions"] = data["ions"]  # salt for one structure: no widgets, kept
        self.name.setText(data["name"])
        self.seed.setValue(data["seed"])
        self.output.set_text(None if data["output"] == "." else data["output"])
        self.export.load(data)
        self._switching = True
        self.composer.load(data)
        self._switching = False
        self._arrange_pages()
        if data["components"]:
            self._component_selected(self.composer.current())
        else:
            self._component = -1
            self.structure.load(data["structure"])
            self._structure_changed()
            self.modifications.load(data["functionalize"])
            self._design_title()
        self._set_modified(False)
        self._history_start()

    def _structure_changed(self) -> None:
        crystal = self._options["crystals"].get(self.structure.crystal_id() or "")
        self.modifications.positions = list(crystal["positions"]) if crystal else []

    def _base(self) -> Path:
        """Relative paths are taken from the directory of the recipe file."""
        return self.path.parent if self.path is not None else Path.cwd()

    # ------------------------------------------------------------------ files
    def _touched(self) -> None:
        if self._selecting:
            return
        self._changes += 1
        if not self._restoring:
            self._recorder.start()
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
            if self._preview is not None:
                self._preview.stop()  # what it builds is no longer the form
            return
        self._stale = False
        self._shown_of = self._changes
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
            self.composer.flag(set())
            if self.view is not None:
                self.view.set_scene(result.scene)
            if self.figure_view is not None:
                self.figure_view.set_structure(result.scene, result.system)
            box = result.system.box if result.system is not None else None
            if result.components and box is not None:
                # the lengths the periodic components fix are shown, not asked for
                for axis, length in zip("xyz", box.parameters[:3]):
                    if not self.composer.box_set[axis].isChecked():
                        self.composer.box[axis].blockSignals(True)
                        self.composer.box[axis].setValue(length)
                        self.composer.box[axis].blockSignals(False)
            self._movable()
            self._show_layout(result.scene)
            if self._shown_of != self._changes and not self._timer.isActive():
                self.status.show_pending()  # the form was changed while this was built

    def _use_selection(self, scope: dict[str, Any]) -> None:
        """What was picked in the 3D view becomes where a modification step goes."""
        self.modifications.add_from_selection(scope)

    def _preview_failed(self, message: str) -> None:
        self.preview_error = message
        self.status.show_problem(message)
        if self.figure_view is not None:
            self.figure_view.note_problem(message)
        if not self.composing():
            return
        if self._repair_box(message):
            return  # the change of the tick starts the preview again
        # components that cannot be put together yet (they overlap, or a copy
        # finds no place): mark those the message names and show the pinned
        # ones where they are, so that they can be moved apart
        words = set(message.replace(":", " ").replace(",", " ").split())
        self.composer.flag({name for name in self.composer.names() if name in words})
        try:
            shown = preview_layout(self.recipe().model_copy(update={"sweep": ()}), self._base())
        except ERRORS:
            self._layout_of_the_form()
            return
        if self.view is not None:
            self.view.set_scene(shown.scene)
            self._movable()
        self._show_layout(shown.scene)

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

    # ------------------------------------------------------------------- undo
    def _history_start(self) -> None:
        """A recipe was opened or started: it is where undo ends."""
        if self._restoring:
            return
        self._recorder.stop()
        self._future = []
        try:
            self._history = [self.recipe()]
        except ERRORS:
            self._history = []
        self._undo_actions()

    def _record(self) -> None:
        """Keep the recipe of the form as a step of undo. A form that is not a
        recipe at the moment (a sequence half typed) is no step."""
        self._recorder.stop()
        try:
            recipe = self.recipe()
        except ERRORS:
            return
        if self._history and self._history[-1] == recipe:
            return
        self._history = [*self._history, recipe][-HISTORY_LIMIT:]
        self._future = []
        self._undo_actions()

    def _undo_actions(self) -> None:
        for name, possible in (("undo", len(self._history) > 1), ("redo", bool(self._future))):
            action = self.actions_by_name.get(name)
            if action is not None:
                action.setEnabled(possible)

    def undo(self) -> None:
        """Take back the last change: the form shows the recipe before it."""
        if self._recorder.isActive():
            self._record()
        if len(self._history) < 2 or self.busy():
            return
        self._future.append(self._history.pop())
        self._restore(self._history[-1])

    def redo(self) -> None:
        if not self._future or self.busy():
            return
        self._history.append(self._future.pop())
        self._restore(self._history[-1])

    def _restore(self, recipe: Recipe) -> None:
        """Show a recipe of the history; the file, the page and the selected
        component stay as they are."""
        page, tab, row = (
            self.pages.currentWidget(),
            self.tabs.currentWidget(),
            self.composer.current(),
        )
        self._restoring = True
        try:
            self.set_recipe(recipe)
            if 0 <= row < len(self.composer.components):
                self.composer.list.setCurrentRow(row)
            if self.pages.indexOf(page) >= 0:
                self.pages.setCurrentWidget(page)
            if self.tabs.isTabVisible(self.tabs.indexOf(tab)):
                self.tabs.setCurrentWidget(tab)
        finally:
            self._restoring = False
        self._recorder.stop()
        self._changes += 1
        self._set_modified(True)
        self.status.show_pending()
        if self.status.live.isChecked():
            self._timer.start()
        self._undo_actions()
        left = len(self._history) - 1
        self.statusBar().showMessage(f"{left} step{'' if left == 1 else 's'} can be taken back")

    def _may_discard(self, before: str) -> bool:
        """With changes that are not saved, ask before they are lost: save
        them, discard them, or stay. Returns whether to go on."""
        if not self._modified or not self.isVisible():
            return True
        buttons = QMessageBox.StandardButton
        answer = QMessageBox.question(
            self,
            "PolySacc Studio",
            f"The project has changes that are not saved. Save them before {before}?",
            buttons.Save | buttons.Discard | buttons.Cancel,
            buttons.Save,
        )
        if answer == buttons.Save:
            self._save()
            return not self._modified  # not saved after all: stay
        return bool(answer == buttons.Discard)

    def _new(self) -> None:
        if self._may_discard("starting a new project"):
            self.new_recipe()

    def new_recipe(self) -> None:
        self.path = None
        self.result = None
        self._stack = []
        self._kept = {}
        self.name.setText("system")
        self.seed.setValue(0)
        self.output.set_text(None)
        self._switching = True
        self.composer.load({})
        self._switching = False
        self._arrange_pages()
        self._component = -1
        self.structure.load(self.structure.defaults())
        self._structure_changed()
        self.modifications.load(None)
        self.export.load({})
        self._design_title()
        self.log.clear()
        self.layout_view.set_blocks([], None)
        self._set_modified(False)
        self._history_start()

    def reopen_last(self) -> bool:
        """Open the project worked on last, when the settings ask for it and
        its file is still there: what a start without a file does."""
        if not self.settings.reopen_last or not self.settings.recent:
            return False
        last = Path(self.settings.recent[0])
        return last.is_file() and self.open_recipe(last)

    def open_recipe(self, path: Path) -> bool:
        try:
            asked = load_recipe(path)
            # the form has counts, pairs of faces and pinned components only
            recipe = written_out(asked, Path(path).parent)
        except ERRORS as error:
            self._failed(str(error))
            return False
        if recipe.seed > self.seed.maximum():
            self._failed(
                f"{path}: the window takes a seed up to {self.seed.maximum()}; this recipe "
                f"has {recipe.seed}. Run it with 'polysacc run', or give it a smaller seed"
            )
            return False
        self.set_recipe(recipe)
        self.path = Path(path)
        self._set_modified(False)
        self._remember(self.path)
        self.statusBar().showMessage(
            f"Opened {path}"
            + (
                ""
                if recipe == asked
                else "; its sizes in angstrom, named cross-sections and bundles are shown "
                "written out"
            )
        )
        try:
            shown = self.recipe().model_dump(mode="json")
        except ERRORS:
            return True
        read = recipe.model_dump(mode="json")
        changed = sorted(key for key in read if read[key] != shown.get(key))
        if changed:
            # a value outside what a field of the form takes, or two entries one box shows
            self._set_modified(True)
            self.log.setPlainText(
                "The form cannot show every value of this recipe as the file has it "
                f"(under: {', '.join(changed)}); saving from the window would change them. "
                "Run the file itself with 'polysacc run' to use it as written."
            )
            self.tabs.setCurrentWidget(self.log)
            self.statusBar().showMessage(
                f"Opened {path}; some values are shown changed, see the log"
            )
        return True

    def save_recipe(self, path: Path) -> bool:
        try:
            save_recipe(self.recipe(), path)
        except ERRORS as error:
            self._failed(str(error))
            return False
        self.path = Path(path)
        self._set_modified(False)
        self._remember(self.path)
        self.statusBar().showMessage(f"Saved {path}")
        return True

    def _open(self) -> None:
        if not self._may_discard("opening another project"):
            return
        chosen, _ = QFileDialog.getOpenFileName(
            self, "Open a project (recipe file)", str(self._base()), RECIPE_FILTER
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
        chosen, _ = QFileDialog.getSaveFileName(self, "Save the project", start, RECIPE_FILTER)
        if chosen:
            self.save_recipe(Path(chosen))

    # ---------------------------------------------------------------- running
    def busy(self) -> bool:
        return self._task is not None

    def _set_busy(self, busy: bool) -> None:
        """While a check, an export or a simulation program runs, what would
        start another run or replace the recipe cannot be chosen."""
        for button in (self.check_button, self.export_button):
            button.setEnabled(not busy)
        for name, action in self.actions_by_name.items():
            if name in ("new", "open", "check", "export") or name.startswith("minimize_"):
                action.setEnabled(not busy)
        self.recent_menu.setEnabled(not busy and bool(self.settings.recent))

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
        self._shown_of = self._changes
        refused: list[str] = []
        self._refused = refused

        def work() -> Any:
            result = run(recipe, base, dry_run=dry_run)
            if dry_run and recipe.forcefield is not None and recipe.export:
                # a check only reads the recipe; whether the files can be written
                # shows when the force field is assigned, as the live display does
                built = preview(recipe, base)
                lenient = any(entry.allow_incomplete for entry in recipe.export)
                if built.topology is None:
                    refused.extend(w for w in built.warnings if "force field" in w)
                elif not built.topology.complete and not lenient:
                    refused.append("the force field does not cover this structure:")
                    refused.extend("  " + line for line in built.topology.report().splitlines())
            return result

        self._task = Task(work, self)
        self._task.done.connect(self._done)
        self._task.failed.connect(self._failed)
        self._task.finished.connect(self._finished)
        self._set_busy(True)
        self.statusBar().showMessage("Checking..." if dry_run else "Building and exporting...")
        self._task.start()
        return True

    def _done(self, result: Any) -> None:
        self.result = result
        self.log.setPlainText(result.log)
        self.tabs.setCurrentWidget(self.log)
        notes = len(result.warnings)
        if result.dry_run and self._refused:
            message = "The recipe can be read, but its files cannot be written: see the log"
            self.log.setPlainText(
                "Build and export would stop here:\n"
                + "\n".join(self._refused)
                + "\n\n"
                + result.log
            )
        elif result.dry_run:
            message = "The recipe is valid; nothing was written"
        else:
            message = f"Written to {result.directory}"
            self.status.show_summary(result.summary())
            if self._shown_of != self._changes:
                self.status.show_pending()  # the form was changed while this ran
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
        self._set_busy(False)
        self.actions_by_name["stop"].setEnabled(False)
        if self._stale:
            self.update_status()

    def closeEvent(self, event: QCloseEvent) -> None:
        if not self._may_discard("closing"):
            event.ignore()  # cancelled, or the recipe was not saved after all
            return
        self._timer.stop()
        if self._preview is not None:
            self._preview.stop()  # the display's build ends at its next step
        self.hide()  # an export that still writes is waited for out of sight
        for task in (self._task, self._preview):
            if task is not None:
                task.wait()
        if self.figure_view is not None:
            self.figure_view.shutdown()
        if self.view is not None:
            self.view.shutdown()
        application = QApplication.instance()
        if application is not None:
            application.removeEventFilter(self._guard)
        event.accept()
