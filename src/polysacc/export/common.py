"""What the exporters share: checks, 1-4 pairs, molecules, unit factors."""

from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

from polysacc.core.system import Box, System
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


# Width of the region in which the CHARMM-family Lennard-Jones force is
# switched off, and how far the pair list reaches beyond the cut-off: 10, 12
# and 14 A in the CHARMM36 parameter files (par_all36_carb.prm, NONBONDED).
SWITCH_WIDTH = 2.0
LIST_MARGIN = 2.0
MIN_CUTOFF = 6.0


def check_cutoff(cutoff: float | None) -> None:
    """Refuse a cut-off (angstrom) too short for any of the starter files."""
    if cutoff is not None and not cutoff >= MIN_CUTOFF:
        raise ExportError(f"a cut-off of {cutoff} A is too short; give at least {MIN_CUTOFF} A")


# The cut-off of the starter files of each force-field family, in angstrom,
# where the recipe gives none.
USUAL_CUTOFF = {"charmm": 12.0, "amber": 8.0}
USUAL_CUTOFF_BY_ENGINE = {("amber", "gromacs"): 10.0, ("amber", "lammps"): 10.0}


def usual_cutoff(family: str, engine: str) -> float:
    return USUAL_CUTOFF_BY_ENGINE.get((family, engine), USUAL_CUTOFF[family])


def box_widths(system: System) -> tuple[float, float, float] | None:
    """Distance between opposite faces of the box, per box vector."""
    if system.box is None:
        return None
    matrix = np.asarray(system.box.matrix, dtype=float)
    volume = abs(float(np.linalg.det(matrix)))
    widths = [
        volume / float(np.linalg.norm(np.cross(matrix[(i + 1) % 3], matrix[(i + 2) % 3])))
        for i in range(3)
    ]
    return widths[0], widths[1], widths[2]


def minimum_image_problem(system: System, cutoff: float) -> str | None:
    """What is wrong with the box for a cut-off, or None.

    With the minimum-image convention an atom interacts with the nearest
    image of every other atom only. That is right when no atom can be within
    the cut-off of two images of the same atom: every width of the box must
    be at least twice the cut-off (Allen and Tildesley, Computer Simulation
    of Liquids, 2nd ed., Oxford University Press 2017, section 1.6.3,
    doi:10.1093/oso/9780198803195.001.0001).
    """
    widths = box_widths(system)
    if widths is None:
        return None
    assert system.box is not None
    short = [
        f"{name} {width:.2f} A"
        for name, width, periodic in zip("abc", widths, system.box.periodic)
        if periodic and width < 2.0 * cutoff - 1e-6
    ]
    if not short:
        return None
    return (
        f"the box is narrower than twice the cut-off of {cutoff:.1f} A ({2.0 * cutoff:.1f} A) "
        f"along {', '.join(short)}: the minimum-image convention does not hold there. "
        "Make the structure or the box larger in that direction, or lower the cut-off"
    )


# A bond drawn longer than this (A) without an image belongs to a molecule
# that was folded into the box: its extent cannot be read from the coordinates.
_WHOLE_BOND = 4.0
# The smallest molecule looked at: water and ions cannot reach their own image.
_SMALLEST_MOLECULE = 10


def molecule_image_problems(
    system: System,
    cutoff: float,
    mobile: NDArray[np.bool_] | None = None,
    most: int = 5,
) -> list[str]:
    """Molecules that come within the cut-off of their own periodic image.

    ``minimum_image_problem`` compares the box with the cut-off. A box that
    passes can still be too small for what is in it: a molecule whose extent
    along a periodic direction plus the cut-off exceeds the width of the box
    there has atoms within the cut-off of its own image, so it interacts
    with itself (a long chain across a narrow box). A molecule bonded to its
    own image along a direction is meant to be endless there and is not
    looked at in that direction.

    ``mobile`` marks the atoms of molecules that are free to turn (chains in
    a solvent, not the chains of a crystal). Such a molecule that fits as it
    lies, but whose length exceeds the smallest periodic width less the
    cut-off, meets its image once it turns; that is reported as well. The
    ``most`` largest cases are returned, largest first.
    """
    widths = box_widths(system)
    if widths is None or system.n_bonds == 0:
        return []
    assert system.box is not None
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    n = system.n_atoms
    first, second = system.bonds[:, 0], system.bonds[:, 1]
    graph = coo_matrix((np.ones(len(first)), (first, second)), shape=(n, n))
    count, label = connected_components(graph, directed=False)
    size = np.bincount(label, minlength=count)
    # a molecule is endless along the directions in which one of its bonds crosses the box
    endless = np.zeros((count, 3), dtype=bool)
    np.logical_or.at(endless, label[first], system.bond_image != 0)
    within = np.all(system.bond_image == 0, axis=1)
    drawn = np.linalg.norm(system.xyz[second] - system.xyz[first], axis=1)
    folded = np.zeros(count, dtype=bool)
    np.logical_or.at(folded, label[first], within & (drawn > _WHOLE_BOND))

    matrix = np.asarray(system.box.matrix, dtype=float)
    fractional = system.xyz @ np.linalg.inv(matrix)
    low = np.full((count, 3), np.inf)
    high = np.full((count, 3), -np.inf)
    np.minimum.at(low, label, fractional)
    np.maximum.at(high, label, fractional)
    extent = (high - low) * np.asarray(widths)  # along each box vector, in A
    # the length of a molecule: the diagonal of the box around it
    corner_low = np.full((count, 3), np.inf)
    corner_high = np.full((count, 3), -np.inf)
    np.minimum.at(corner_low, label, system.xyz)
    np.maximum.at(corner_high, label, system.xyz)
    length = np.linalg.norm(corner_high - corner_low, axis=1)

    periodic = np.asarray(system.box.periodic, dtype=bool)
    looked = (size >= _SMALLEST_MOLECULE) & ~folded
    atom_of = np.full(count, n, dtype=np.int64)
    np.minimum.at(atom_of, label, np.arange(n))  # the first atom of each molecule

    parts = system.provenance.get("components", ())

    def named(molecule: int) -> str:
        residue = int(system.resindex[atom_of[molecule]])
        chain = int(system.res_chain[residue])
        where = f"chain {system.chain_ids[chain]}"
        for part in parts:  # a system of several components: the component says more
            if part["chains"][0] <= chain < part["chains"][1]:
                where = f"the component {part['name']}"
        return f"a molecule of {size[molecule]} atoms in {where}"

    found: list[tuple[float, str]] = []
    for molecule in np.flatnonzero(looked):
        name = named(int(molecule))
        lies: list[tuple[float, str]] = []
        free = [k for k in range(3) if periodic[k] and not endless[molecule, k]]
        for k in free:
            excess = extent[molecule, k] + cutoff - widths[k]
            if excess <= 1e-6:
                continue
            span, width, axis = extent[molecule, k], widths[k], "abc"[k]
            if span >= width:
                how = "it is longer than the box and lies beside its own periodic image"
            else:
                how = (
                    f"it comes within {width - span:.1f} A of its own periodic image, "
                    f"closer than the cut-off of {cutoff:.1f} A"
                )
            lies.append(
                (
                    excess,
                    f"{name} spans {span:.1f} A along {axis} of a box {width:.1f} A wide "
                    f"there: {how}. Make the box at least {span + cutoff:.1f} A wide along "
                    f"{axis}, or the molecule shorter",
                )
            )
        if lies:
            found.append(max(lies))
        elif (
            free
            and mobile is not None
            and mobile[atom_of[molecule]]
            and not endless[molecule].any()
        ):
            narrow = min(free, key=lambda k: widths[k])
            excess = length[molecule] + cutoff - widths[narrow]
            if excess > 1e-6:
                found.append(
                    (
                        excess - 1e6,  # after every molecule that reaches its image as it lies
                        f"{name} is about {length[molecule]:.1f} A long and the box is "
                        f"{widths[narrow]:.1f} A wide along {'abc'[narrow]}: it fits as it lies, "
                        f"but can come within the cut-off of {cutoff:.1f} A of its own periodic "
                        f"image when it turns or stretches (a box of "
                        f"{length[molecule] + cutoff:.1f} A leaves room in every position)",
                    )
                )
    found.sort(reverse=True)
    texts = [text for _, text in found[:most]]
    if len(found) > most:
        texts.append(f"and {len(found) - most} more molecules like these")
    return texts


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
    if len(topology.atom_unit):
        new |= np.diff(topology.atom_unit) != 0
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
    number = topology.atom_unit if len(topology.atom_unit) else np.zeros(n, dtype=np.int64)
    rank = np.zeros(n, dtype=np.int64)
    starts = np.searchsorted(system.resindex, np.arange(system.n_residues + 1))
    for res in range(system.n_residues):
        seen: dict[tuple[str, int], int] = {}
        first, last = int(starts[res]), int(starts[res + 1])
        for a in range(first, last):  # the carbohydrate itself comes first
            if str(unit[a]) == str(topology.residue_names[res]):
                seen[(str(unit[a]), int(number[a]))] = 0
                break
        for a in range(first, last):
            rank[a] = seen.setdefault((str(unit[a]), int(number[a])), len(seen))
    order = np.lexsort((np.arange(n), rank, system.resindex)).astype(np.int64)
    if np.array_equal(order, np.arange(n)):
        return system, topology
    return system.reordered(order), topology.reordered(order)


def with_reduced_box(system: System) -> System:
    """The same structure with its box in reduced form.

    The engines require a lower-triangular box whose off-diagonal elements are
    at most half the diagonal element of their column (GROMACS manual,
    "Periodic boundary conditions"; LAMMPS manual, "Triclinic simulation
    boxes"). Adding a whole lattice vector to another describes the same
    lattice, so nothing physical changes; atoms are not moved.
    """
    if system.box is None:
        return system
    m = np.array(system.box.matrix, dtype=float)
    m[2] -= np.round(m[2, 1] / m[1, 1]) * m[1]
    m[2] -= np.round(m[2, 0] / m[0, 0]) * m[0]
    m[1] -= np.round(m[1, 0] / m[0, 0]) * m[0]
    if np.allclose(m, system.box.matrix):
        return system
    # bond images refer to the lattice vectors, which have changed; the
    # exporters only ask whether a bond crosses the box at all
    return replace(system, box=Box(m, system.box.periodic))


@dataclass(frozen=True)
class Waters:
    """The three-site water molecules of a structure.

    ``atoms`` holds oxygen, hydrogen, hydrogen for each molecule. ``oh`` and
    ``hh`` are the distances of the rigid model, in angstrom, taken from the
    bond length and angle of the force field. Engines hold these molecules
    rigid during dynamics; how that is asked for differs per engine.
    """

    atoms: IntArray
    oh: float = 0.0
    hh: float = 0.0
    hydrogen_type: str = ""

    def __len__(self) -> int:
        return len(self.atoms)


def find_waters(system: System, topology: Topology) -> Waters:
    """Molecules made of one oxygen bonded to two hydrogens and nothing else."""
    molecule = topology.molecule_of_atom
    n = system.n_atoms
    if n == 0:
        return Waters(np.zeros((0, 3), dtype=np.int64))
    size = np.bincount(molecule)
    elements = system.elements.tolist()  # a list: read once for every bond below
    small = size[molecule] == 3
    bonded: dict[int, list[int]] = {}
    for i, j in topology.bonds[small[topology.bonds[:, 0]]].tolist() if system.n_bonds else []:
        for a, b in ((i, j), (j, i)):
            if elements[a] == "O" and elements[b] == "H":
                bonded.setdefault(a, []).append(b)
    found = [[o, *sorted(hs)] for o, hs in sorted(bonded.items()) if len(hs) == 2]
    if not found:
        return Waters(np.zeros((0, 3), dtype=np.int64))
    atoms = np.array(found, dtype=np.int64)
    types = topology.types.tolist()
    kinds = {(str(types[o]), str(types[h1]), str(types[h2])) for o, h1, h2 in found}
    if len(kinds) != 1 or len({k[1:] for k in kinds} | {k[1:][::-1] for k in kinds}) != 1:
        raise ExportError("the structure holds water molecules of more than one model")
    o, h1, _ = found[0]
    bond = next(
        p for (i, j), p in (
            (row, topology.bond_parameters[index][1])
            for row, index in zip(topology.bonds.tolist(), topology.bond_index.tolist())
        ) if {i, j} == {o, h1}
    )  # fmt: skip
    angle = next(
        topology.angle_parameters[index][1]
        for row, index in zip(topology.angles.tolist(), topology.angle_index.tolist())
        if row[1] == o
    )
    hh = 2.0 * bond.b0 * float(np.sin(np.radians(angle.theta0) / 2.0))
    for (i, j), parameter in zip(topology.rigid_bonds.tolist(), topology.rigid_bond_parameters):
        if {i, j} == set(found[0][1:]):  # the distance the force field itself lists
            hh = parameter.b0
    return Waters(atoms, bond.b0, hh, str(types[h1]))
