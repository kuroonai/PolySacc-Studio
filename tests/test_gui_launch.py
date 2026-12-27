"""Starting the window when it cannot load. Runs without PySide6."""

from __future__ import annotations

import builtins

import pytest

import polysacc.gui


def test_window_that_cannot_load_says_why(monkeypatch):
    """A missing package and a missing system library are different faults: the
    first is answered with the install hint, the second names what failed."""
    real_import = builtins.__import__

    def refuse(error):
        def fake(name, *args, **kwargs):
            if name.startswith("PySide6"):
                raise error
            return real_import(name, *args, **kwargs)

        return fake

    missing = ModuleNotFoundError("No module named 'PySide6'")
    monkeypatch.setattr(builtins, "__import__", refuse(missing))
    with pytest.raises(RuntimeError, match="pip install"):
        polysacc.gui.launch()
    broken = ImportError("libglib-2.0.so.0: cannot open shared object file")
    monkeypatch.setattr(builtins, "__import__", refuse(broken))
    with pytest.raises(RuntimeError, match=r"libglib-2\.0\.so\.0.*library of the system"):
        polysacc.gui.launch()


def test_the_icon_of_the_window_is_in_the_package():
    """The window takes its icon from a file beside the package (drawn by
    packaging/make_icon.py), so it is there after an install from the wheel."""
    gui = pytest.importorskip("PySide6.QtGui")
    from pathlib import Path

    path = Path(polysacc.gui.__file__).with_name("icon.png")
    image = gui.QImage(str(path))
    assert not image.isNull()
    assert image.width() == image.height() == 256
