"""What the exporters share: checks, 1-4 pairs, molecules, unit factors."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

from polysacc.core.system import System
from polysacc.core.topology import Topology

IntArray = NDArray[np.int64]

KJ_PER_KCAL = 4.184  # exact, thermochemical calorie
# AMBER's defaults for the 1-4 scaling divisors, used where a dihedral names
# none (AMBER Reference Manual, "scee" and "scnb" of the &cntrl namelist).
AMBER_SCEE = 1.2
AMBER_SCNB = 2.0


class ExportError(ValueError):
    """A structure cannot be written for the chosen engine."""


def write_text(path: Path, text: str) -> None:
    """Write with LF line endings on every operating system."""
    path.write_text(text, encoding="utf-8", newline="\n")


def check(system: System, topology: Topology, allow_incomplete: bool) -> None:
    """Refuse a topology that is incomplete or does not belong to the structure."""
    if len(topology.types) != system.n_atoms or not np.array_equal(topology.bonds, system.bonds):
        raise ExportError("the topology was not made from this structure; run assign() again")
    if not topology.complete and not allow_incomplete:
        raise ExportError(
            "the topology is incomplete and would not give a correct simulation:\n"
            + topology.report()
        )


def is_periodic_molecule(system: System) -> bool:
    """True if a bond crosses the box, as in a chain bonded to its own image."""
    return bool(system.n_bonds and np.any(system.bond_image != 0))


@dataclass(frozen=True)
class Pairs14:
    """The 1-4 pairs and the scaling divisors each asks for (None: engine default)."""

    atoms: IntArray  # (n, 2), first index smaller
    scee: list[float | None]
    scnb: list[float | None]

    def uniform_scaling(self) -> tuple[float | None, float | None]:
        """The one (scee, scnb) all pairs share; raises if they differ."""
        found = set(zip(self.scee, self.scnb))
        if len(found) > 1:
            raise ExportError(
                "the 1-4 interactions of this topology use different scaling factors "
                f"({sorted(found, key=str)}); writing mixed scaling is not supported yet"
            )
        return next(iter(found)) if found else (None, None)


def pairs_14(topology: Topology) -> Pairs14:
    """Atoms three bonds apart that are not also one or two bonds apart.

    Each pair appears once. Its scaling is that of the first dihedral that
    spans it, which is how AMBER attributes the scaling of a dihedral to the
    1-4 pair of its end atoms.
    """
    closer = {(min(i, j), max(i, j)) for i, j in topology.bonds.tolist()}
    closer |= {(min(i, k), max(i, k)) for i, _, k in topology.angles.tolist()}
    seen: dict[tuple[int, int], tuple[float | None, float | None]] = {}
    for (i, _, _, m), index in zip(topology.dihedrals.tolist(), topology.dihedral_index.tolist()):
        pair = (min(i, m), max(i, m))
        if i == m or pair in closer or pair in seen:
            continue
        terms = topology.dihedral_parameters[index][1] if index >= 0 else []
        seen[pair] = (terms[0].scee, terms[0].scnb) if terms else (None, None)
    return Pairs14(
        np.array(list(seen), dtype=np.int64).reshape(-1, 2),
        [s[0] for s in seen.values()],
        [s[1] for s in seen.values()],
    )


@dataclass(frozen=True)
class Block:
    """A run of consecutive atoms that is one molecule, or several bonded ones."""

    start: int
    stop: int


def molecule_blocks(topology: Topology) -> list[Block]:
    """Molecules as runs of consecutive atoms, in atom order.

    If the atoms of some molecule are not consecutive, the whole structure is
    returned as a single block, which every engine accepts.
    """
    molecule = topology.molecule_of_atom
    n = len(molecule)
    if n == 0:
        return []
    change = np.nonzero(np.diff(molecule) != 0)[0] + 1
    starts = np.concatenate([[0], change])
    if len(starts) != len(np.unique(molecule)):
        return [Block(0, n)]
    stops = np.concatenate([change, [n]])
    return [Block(int(a), int(b)) for a, b in zip(starts, stops)]


def residue_serial(system: System, topology: Topology) -> IntArray:
    """A running residue number that also separates the force-field residues
    (for example a group that the AMBER family keeps as its own residue)."""
    if system.n_atoms == 0:
        return np.zeros(0, dtype=np.int64)
    names = topology.atom_residue_names
    new = (np.diff(system.resindex) != 0) | (names[1:] != names[:-1])
    return np.concatenate([[1], 1 + np.cumsum(new)]).astype(np.int64)


def arrange_residues(system: System, topology: Topology) -> tuple[System, Topology]:
    """Reorder atoms so that every force-field residue is one run of atoms.

    In the AMBER family a residue of the structure can hold several
    force-field residues (the carbohydrate, the hydroxyl group of the
    reducing end, added groups), whose atoms may be interleaved. Engines and
    analysis tools expect each residue as consecutive atoms: within each
    residue of the structure the carbohydrate comes first, then the others in
    their order of first appearance. Nothing changes when the atoms are
    already arranged this way.
    """
    n = system.n_atoms
    if n == 0:
        return system, topology
    unit = topology.atom_residue_names
    rank = np.zeros(n, dtype=np.int64)
    starts = np.searchsorted(system.resindex, np.arange(system.n_residues + 1))
    for res in range(system.n_residues):
        seen = {str(topology.residue_names[res]): 0}
        for a in range(int(starts[res]), int(starts[res + 1])):
            rank[a] = seen.setdefault(str(unit[a]), len(seen))
    order = np.lexsort((np.arange(n), rank, system.resindex)).astype(np.int64)
    if np.array_equal(order, np.arange(n)):
        return system, topology
    return system.reordered(order), topology.reordered(order)
