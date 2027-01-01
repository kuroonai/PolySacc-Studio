"""Lengths with a unit.

Every length the program works with is in angstrom: the files of the force
fields and the coordinate files are. A length may be *written* in nanometres
(in a recipe, on the command line, in the window) and *shown* in nanometres;
it is converted here, at the edge, and nowhere else.
"""

from __future__ import annotations

import re
from typing import Any, Literal

LengthUnit = Literal["angstrom", "nm"]

# how many angstrom one of the unit is (1 nm = 10 angstrom, exactly)
ANGSTROM_PER: dict[str, float] = {"angstrom": 1.0, "nm": 10.0}
# how the unit is written after a number
SYMBOL: dict[str, str] = {"angstrom": "A", "nm": "nm"}
_WRITTEN = {
    "": "angstrom",
    "a": "angstrom",
    "å": "angstrom",
    "ang": "angstrom",
    "angstrom": "angstrom",
    "angstroms": "angstrom",
    "nm": "nm",
    "nanometer": "nm",
    "nanometers": "nm",
    "nanometre": "nm",
    "nanometres": "nm",
}
_LENGTH = re.compile(r"^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*([A-Za-zÅå]*)\s*$")


def parse_length(value: Any) -> Any:
    """A length in angstrom from a number (angstrom) or from text with a
    unit: ``35``, ``35A``, ``35 angstrom``, ``3.5nm``, ``3.5 nm``. Anything
    else that is not text is returned as it is, for the caller to refuse."""
    if not isinstance(value, str):
        return value
    match = _LENGTH.match(value)
    unit = _WRITTEN.get(match.group(2).lower()) if match else None
    if match is None or unit is None:
        raise ValueError(
            f"{value!r} is not a length: write a number, in angstrom, or a number with "
            "its unit, such as 35 A or 3.5 nm"
        )
    # the product is rounded so that 3.5 nm is 35 and not 35.00000000000001
    return round(float(match.group(1)) * ANGSTROM_PER[unit], 9)


def in_unit(value: float, unit: str = "angstrom") -> float:
    """A length in angstrom as a number of ``unit``."""
    return value / ANGSTROM_PER[unit]


def from_unit(value: float, unit: str = "angstrom") -> float:
    """A number of ``unit`` as a length in angstrom."""
    return round(value * ANGSTROM_PER[unit], 9)


def length_text(value: float, unit: str = "angstrom", decimals: int = 2) -> str:
    """A length in angstrom written in ``unit`` with its symbol; ``decimals``
    are those of the value in angstrom, a value in nanometres gets one more."""
    if unit == "nm":
        return f"{value / 10.0:.{decimals + 1}f} nm"
    return f"{value:.{decimals}f} A"
