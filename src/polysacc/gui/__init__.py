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


def launch(recipe: Path | str | None = None, argv: Sequence[str] = ()) -> int:
    """Open the main window, with a recipe file if one is given; returns the
    exit status. Raises ``RuntimeError`` when the optional packages are missing."""
    try:
        from PySide6.QtWidgets import QApplication
    except ImportError as error:
        raise RuntimeError(INSTALL_HINT) from error
    from polysacc.gui.window import MainWindow

    application = QApplication.instance() or QApplication(["polysacc studio", *argv])
    window = MainWindow()
    if recipe is not None:
        window.open_recipe(Path(recipe))
    window.show()
    return int(application.exec())


__all__ = ["INSTALL_HINT", "launch"]
