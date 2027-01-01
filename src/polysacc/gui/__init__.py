"""The graphical interface: widgets only. It edits a recipe and hands it to
``polysacc.recipe``; anything it does can be done with the same recipe file
from the command line.

Needs the optional packages: ``pip install polysacc[gui]``.
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

INSTALL_HINT = (
    "the graphical interface needs PySide6, which is not installed: "
    "install it with  pip install polysacc[gui]"
)
LOAD_HINT = (
    "the graphical interface could not load Qt: {error}. A library of the system is "
    "missing; on Linux install the one named (a desktop has them: glib, libGL, libEGL, "
    "libxkbcommon, D-Bus, fontconfig). The command line works without it."
)


def launch(recipe: Path | str | None = None, argv: Sequence[str] = ()) -> int:
    """Open the main window, with a recipe file if one is given, else with the
    project worked on last (a setting); returns the
    exit status. Raises ``RuntimeError`` when the optional packages are missing."""
    try:
        from PySide6.QtWidgets import QApplication
    except ModuleNotFoundError as error:
        raise RuntimeError(INSTALL_HINT) from error
    except ImportError as error:
        # PySide6 is there but Qt did not load: a library of the system is missing
        raise RuntimeError(LOAD_HINT.format(error=error)) from error
    from PySide6.QtGui import QIcon

    from polysacc.gui.window import MainWindow

    application = QApplication.instance() or QApplication(["polysacc studio", *argv])
    # the icon of the title bar and of the task bar or dock; on Wayland the desktop
    # shows the icon of the desktop file of this name (the AppImage has one)
    QApplication.setWindowIcon(QIcon(str(Path(__file__).with_name("icon.png"))))
    QApplication.setDesktopFileName("polysacc-studio")
    window = MainWindow()
    if recipe is not None:
        window.open_recipe(Path(recipe))
    else:
        window.reopen_last()
    window.show()
    return int(application.exec())


__all__ = ["INSTALL_HINT", "LOAD_HINT", "launch"]
