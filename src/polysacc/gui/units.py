"""The unit in which the window shows and takes lengths.

The recipe, the files and every number behind the form are in angstrom. A
field for a length holds angstrom too; only what is shown and what is typed
is in the unit chosen here (angstrom or nanometres).
"""

from __future__ import annotations

import weakref
from collections.abc import Callable
from typing import Any

from polysacc.recipe import ANGSTROM_PER, SYMBOL, length_text

_unit = "angstrom"
# the fields that show a length, and what else is to be told of a change
_fields: weakref.WeakSet[Any] = weakref.WeakSet()
_listeners: list[weakref.WeakMethod[Callable[[], None]]] = []


def unit() -> str:
    """The unit shown: ``angstrom`` or ``nm``."""
    return _unit


def symbol() -> str:
    return SYMBOL[_unit]


def factor() -> float:
    """How many angstrom one of the unit shown is."""
    return ANGSTROM_PER[_unit]


def text(value: float, decimals: int = 2) -> str:
    """A length in angstrom, written in the unit shown."""
    return length_text(value, _unit, decimals)


def register(field: Any) -> None:
    _fields.add(field)


def on_change(listener: Callable[[], None]) -> None:
    """Call ``listener``, a method of a widget, whenever another unit is
    chosen, for as long as the widget lives."""
    _listeners.append(weakref.WeakMethod(listener))


def set_unit(chosen: str) -> None:
    """Show lengths in this unit from now on, in every field and label."""
    global _unit
    if chosen not in ANGSTROM_PER:
        raise ValueError(f"unknown unit of length: {chosen!r}")
    if chosen == _unit:
        return
    _unit = chosen
    for field in list(_fields):
        try:
            field.unit_changed()
        except RuntimeError:  # the widget has been deleted
            _fields.discard(field)
    for reference in list(_listeners):
        listener = reference()
        if listener is None:
            _listeners.remove(reference)
            continue
        try:
            listener()
        except RuntimeError:  # the widget behind it has been deleted
            _listeners.remove(reference)
