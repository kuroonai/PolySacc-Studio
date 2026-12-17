"""Helpers shared by the coordinate readers and writers."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from numpy.typing import NDArray

from polysacc.core.elements import ATOMIC_WEIGHTS
from polysacc.core.system import Box, System, SystemBuilder

CHAIN_CHARS = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"


def write_text(path: Path | str, text: str) -> None:
    """Write with LF line endings on every operating system."""
    Path(path).write_text(text, encoding="utf-8", newline="\n")


def guess_element(atom_name: str, single_atom_residue: bool = False) -> str:
    """Element from an atom name, for formats that do not store it."""
    letters = "".join(ch for ch in atom_name if ch.isalpha())
    if not letters:
        raise ValueError(f"cannot guess the element of atom {atom_name!r}")
    two = letters[:2].capitalize()
    one = letters[0].upper()
    if single_atom_residue and len(letters) >= 2 and two in ATOMIC_WEIGHTS:
        return two
    if one in ATOMIC_WEIGHTS:
        return one
    if two in ATOMIC_WEIGHTS:
        return two
    raise ValueError(f"cannot guess the element of atom {atom_name!r}")


class Rows:
    """Collects parsed atom rows and builds a System from them."""

    def __init__(self) -> None:
        self.builder = SystemBuilder()
        self._chain_key: object = None
        self._res_key: object = None
        self._chain = -1
        self._res = -1

    def add(
        self,
        chain_key: object,
        res_key: object,
        chain_id: str,
        resname: str,
        resseq: int,
        name: str,
        element: str,
        xyz: tuple[float, float, float],
    ) -> int:
        if chain_key != self._chain_key or self._chain < 0:
            self._chain = self.builder.add_chain(chain_id)
            self._chain_key = chain_key
            self._res_key = None
        if res_key != self._res_key:
            self._res = self.builder.add_residue(resname, resname, self._chain, resseq)
            self._res_key = res_key
        return self.builder.add_atom(name, element, xyz, self._res)

    def build(self, box: Box | None, source: str) -> System:
        return self.builder.build(box=box, provenance={"read_from": source})


def box_from_parameters(
    a: float, b: float, c: float, alpha: float, beta: float, gamma: float
) -> Box:
    from polysacc.core.cell import cell_matrix

    return Box(cell_matrix(a, b, c, alpha, beta, gamma))


def zero_image_bonds(system: System) -> NDArray[np.int64]:
    """Bonds that do not cross a periodic boundary."""
    if not system.n_bonds:
        return system.bonds
    kept: NDArray[np.int64] = system.bonds[~np.any(system.bond_image != 0, axis=1)]
    return kept
