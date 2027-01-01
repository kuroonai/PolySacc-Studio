"""Build crystals from a crystal definition.

The unit cell is generated from the asymmetric unit and the symmetry
operations. Chains are found by following the glycosidic linkage from residue
to residue; nothing here knows which polysaccharide it is building.

A crystal is described by its cross-section (which chains are present) and by
its length along the chain axis (finite chains or chains bonded to themselves
across the box).

Built as it is described, a crystal has its chain axis along z. With ``up``
it is turned so that a chosen crystal face looks along +z and the chains run
along x, the usual set-up for a surface in contact with something above it.
"""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass
from typing import Any

import numpy as np
from numpy.typing import NDArray

from polysacc.build.chain import assemble
from polysacc.core.cancel import checkpoint
from polysacc.core.cell import cell_matrix, parse_symmetry_operation, reciprocal
from polysacc.core.geometry import unit
from polysacc.core.system import Box, System
from polysacc.defs.loader import Registry
from polysacc.defs.models import CrystalDef, LinkageDef, ResidueDef

Array = NDArray[np.float64]

BOND_SEARCH_MAX = 1.7  # angstrom, upper limit for a glycosidic C-O bond
LEVEL_TOLERANCE = 1e-3  # angstrom, chains closer than this are in one layer


@dataclass(frozen=True)
class Supercell:
    """A block of ``na`` x ``nb`` unit cells, optionally periodic sideways.

    ``basis`` gives the two lateral vectors of the cell that is repeated, in
    units of the lattice vectors a and b of the crystal. It must describe the
    same lattice (determinant +1 or -1). A basis other than the usual one is
    how a slab with a face other than (100) or (010) is cut; see
    :func:`slab`.
    """

    na: int
    nb: int
    periodic: tuple[bool, bool] = (False, False)
    basis: tuple[tuple[int, int], tuple[int, int]] = ((1, 0), (0, 1))


def _primitive(hkl: tuple[int, int, int]) -> tuple[int, int, int]:
    """The face with indices that have no common factor: (200) is (100)."""
    if len(hkl) != 3 or hkl[2] != 0 or not any(hkl):
        raise ValueError(
            f"face {tuple(hkl)}: a face parallel to the chain axis is needed (l = 0, and h "
            "and k not both zero)"
        )
    factor = math.gcd(abs(hkl[0]), abs(hkl[1]))
    return hkl[0] // factor, hkl[1] // factor, 0


def slab(hkl: tuple[int, int, int], width: int, layers: int) -> Supercell:
    """A slab whose two surfaces are the crystal face ``hkl`` and its opposite.

    The slab is periodic along the surface (``width`` cells, at right angles
    to the chains) and ``layers`` lattice planes of that face thick. The cell
    that is repeated has one vector in the face and one that leads from one
    lattice plane to the next; it holds the same chains as the unit cell.
    Build it with ``up=hkl``, which puts the surface at right angles to z.
    """
    h, k, _ = _primitive(hkl)
    # (p, q) with h*p + k*q = 1: one step from a lattice plane to the next
    p, q = next(
        (p, q)
        for reach in itertools.count(1)
        for p in range(-reach, reach + 1)
        for q in range(-reach, reach + 1)
        if h * p + k * q == 1
    )
    return Supercell(width, layers, (True, False), ((k, -h), (p, q)))


@dataclass(frozen=True)
class Face:
    """A pair of opposite crystal faces and the number of chain layers between them.

    ``hkl`` are Miller indices of a plane parallel to the chain axis. Faces
    with proportional indices, such as (100) and (200), have the same
    orientation and select the same layers.
    """

    hkl: tuple[int, int, int]
    layers: int


@dataclass(frozen=True)
class Faces:
    """A cross-section bounded by crystal faces.

    ``center`` moves the middle of the cross-section, in fractions of the two
    lateral cell vectors, away from the first chain of the unit cell.
    """

    faces: tuple[Face, ...]
    center: tuple[float, float] = (0.0, 0.0)


@dataclass(frozen=True)
class Sheets:
    """A cross-section given sheet by sheet: the number of chains in each of
    the layers of chains parallel to the face ``hkl``, one layer after the
    other in the direction of the normal of that face.

    Every sheet is as near to the middle of the cross-section as the lattice
    allows. ``shift`` moves a sheet from there by whole chains, one number for
    each sheet; a positive number moves it in the direction c x n (c along the
    chains, n the normal of the face). ``center`` is as for :class:`Faces`.
    """

    hkl: tuple[int, int, int]
    chains: tuple[int, ...]
    shift: tuple[int, ...] = ()
    center: tuple[float, float] = (0.0, 0.0)


@dataclass(frozen=True)
class _CellChain:
    """One chain of the unit cell: its residues in order and their cell shifts."""

    members: tuple[tuple[int, tuple[int, int, int]], ...]
    period: tuple[int, int, int]
    center: Array


def _unit_cell(
    crystal: CrystalDef, registry: Registry
) -> tuple[list[ResidueDef], list[dict[str, Array]]]:
    defs: list[ResidueDef] = []
    frac: list[dict[str, Array]] = []
    for op in crystal.symmetry:
        rot, trans = parse_symmetry_operation(op)
        for entry in crystal.asymmetric_unit:
            defs.append(registry.residue(entry.residue))
            frac.append({n: rot @ np.array(x, dtype=float) + trans for n, x in entry.atoms.items()})
    return defs, frac


def _find_chains(
    crystal: CrystalDef,
    defs: list[ResidueDef],
    frac: list[dict[str, Array]],
    link: LinkageDef,
    matrix: Array,
) -> list[_CellChain]:
    """Follow donor-atom to acceptor-oxygen bonds through the unit cell."""
    shifts = [np.array(s, dtype=float) for s in itertools.product((-1, 0, 1), repeat=3)]
    nxt: list[tuple[int, tuple[int, int, int]]] = []
    for p, (pdef, patoms) in enumerate(zip(defs, frac)):
        if link.donor.atom not in patoms:
            raise ValueError(
                f"crystal {crystal.id}: residue {pdef.id} has no atom {link.donor.atom}"
            )
        donor = patoms[link.donor.atom]
        found: list[tuple[int, tuple[int, int, int]]] = []
        for q, (qdef, qatoms) in enumerate(zip(defs, frac)):
            oxygen_name = qdef.sites[link.acceptor.site].oxygen
            if oxygen_name not in qatoms:
                continue
            base = -np.round(qatoms[oxygen_name] - donor)
            for s in shifts:
                delta = (qatoms[oxygen_name] + base + s - donor) @ matrix
                if float(np.linalg.norm(delta)) < BOND_SEARCH_MAX:
                    total = base + s
                    found.append((q, (int(total[0]), int(total[1]), int(total[2]))))
        if len(found) != 1:
            raise ValueError(
                f"crystal {crystal.id}: expected one {link.id} bond from residue {p}, "
                f"found {len(found)}"
            )
        nxt.append(found[0])

    chains: list[_CellChain] = []
    visited: set[int] = set()
    for start in range(len(defs)):
        if start in visited:
            continue
        members: list[tuple[int, tuple[int, int, int]]] = []
        current, cum = start, np.zeros(3, dtype=int)
        while True:
            members.append((current, (int(cum[0]), int(cum[1]), int(cum[2]))))
            visited.add(current)
            current, step = nxt[current][0], np.array(nxt[current][1])
            cum = cum + step
            if current == start:
                break
            if current in visited:
                raise ValueError(f"crystal {crystal.id}: chains do not close on themselves")
        if abs(int(cum[2])) != 1 or cum[0] != 0 or cum[1] != 0:
            raise ValueError(
                f"crystal {crystal.id}: a chain repeats after a shift of {cum.tolist()} "
                "cells; it must repeat after exactly one cell along the chain axis"
            )
        ring_points = [
            (frac[p][name] + np.array(shift, dtype=float)) @ matrix
            for p, shift in members
            for name in defs[p].ring
        ]
        chains.append(
            _CellChain(
                members=tuple(members),
                period=(int(cum[0]), int(cum[1]), int(cum[2])),
                center=np.mean(ring_points, axis=0),
            )
        )
    return chains


def _select_by_faces(
    section: Faces, chains: list[_CellChain], matrix: Array
) -> list[tuple[int, int, int]]:
    """Chains (cell i, cell j, chain k) inside the given faces."""
    if len(section.faces) < 2:
        raise ValueError("a cross-section needs at least two faces")
    c_hat = unit(matrix[2])
    recip = reciprocal(matrix)
    normals = []
    for face in section.faces:
        if face.layers < 1:
            raise ValueError(f"face {face.hkl}: the number of layers must be at least 1")
        if face.hkl[2] != 0 or face.hkl == (0, 0, 0):
            raise ValueError(
                f"face {face.hkl}: only faces parallel to the chain axis (l = 0) can bound "
                "a cross-section"
            )
        normals.append(unit(np.array(face.hkl, dtype=float) @ recip))
    if all(abs(float(np.dot(normals[0], n))) > 1 - 1e-9 for n in normals[1:]):
        raise ValueError("the faces are all parallel; they do not enclose a cross-section")

    def perpendicular(v: Array) -> Array:
        return np.asarray(v - np.dot(v, c_hat) * c_hat, dtype=float)

    middle = perpendicular(
        chains[0].center + section.center[0] * matrix[0] + section.center[1] * matrix[1]
    )
    reach = 2 * max(face.layers for face in section.faces) + 4
    while True:
        keys = [
            (i, j, k)
            for i in range(-reach, reach + 1)
            for j in range(-reach, reach + 1)
            for k in range(len(chains))
        ]
        centers = np.array(
            [perpendicular(chains[k].center + i * matrix[0] + j * matrix[1]) for i, j, k in keys]
        )
        keep = np.ones(len(keys), dtype=bool)
        too_small = False
        for face, normal in zip(section.faces, normals):
            proj = centers @ normal
            levels = np.unique(np.round(proj / LEVEL_TOLERANCE).astype(np.int64)) * LEVEL_TOLERANCE
            layer = np.searchsorted(levels, proj + LEVEL_TOLERANCE / 2) - 1
            target = float(np.dot(middle, normal))
            n = face.layers
            if n > len(levels) - 2:
                too_small = True
                break
            means = np.array([levels[s : s + n].mean() for s in range(len(levels) - n + 1)])
            start = int(np.argmin(np.round(np.abs(means - target), 6)))
            if start == 0 or start + n == len(levels):
                too_small = True
                break
            keep &= (layer >= start) & (layer < start + n)
        if not too_small:
            chosen = [key for key, k in zip(keys, keep) if k]
            if chosen and all(abs(i) < reach and abs(j) < reach for i, j, _ in chosen):
                return sorted(chosen)
            if not chosen:
                raise ValueError("the chosen faces enclose no chains")
        reach *= 2
        if reach > 512:
            raise ValueError("the chosen faces do not enclose a finite cross-section")


def _rows_of_sheets(
    rows: list[NDArray[np.int64]],
    place: Array,
    target: float,
    counts: tuple[int, ...],
    shifts: tuple[int, ...],
    keys: list[tuple[int, int, int]],
) -> list[tuple[int, int, int]] | None:
    """The chains of each sheet: ``count`` neighbours in the row, as near to
    ``target`` as the row allows. Where two choices are equally near (a row
    whose chains lie half a step off the middle), the one on the side to
    which the other sheets lean is taken, else the first. None when the block
    of chains searched is too small."""
    ordered, starts, ties = [], [], []
    for members, count in zip(rows, counts):
        members = members[np.argsort(place[members], kind="stable")]
        if count > len(members) - 2:
            return None
        means = np.array(
            [place[members[s : s + count]].mean() for s in range(len(members) - count + 1)]
        )
        off = np.round(np.abs(means - target), 6)
        start = int(np.argmin(off))
        ordered.append((members, means))
        starts.append(start)
        ties.append(start + 1 < len(off) and off[start + 1] == off[start])
    settled = [
        means[start] - target for (_, means), start, tie in zip(ordered, starts, ties) if not tie
    ]
    lean = float(np.mean(settled)) if settled else 0.0
    chosen: list[tuple[int, int, int]] = []
    for (members, _), start, tie, count, move in zip(ordered, starts, ties, counts, shifts):
        start += move + (1 if tie and lean > 1e-6 else 0)
        if start < 1 or start + count > len(members) - 1:
            return None
        chosen += [keys[m] for m in members[start : start + count]]
    return chosen


def _select_by_sheets(
    section: Sheets, chains: list[_CellChain], matrix: Array
) -> list[tuple[int, int, int]]:
    """Chains (cell i, cell j, chain k) of a cross-section given sheet by sheet."""
    _primitive(section.hkl)
    counts = section.chains
    shifts = section.shift or (0,) * len(counts)
    if not counts:
        raise ValueError("a cross-section of sheets needs at least one sheet")
    if any(count < 1 for count in counts):
        raise ValueError("every sheet needs at least one chain")
    if len(shifts) != len(counts):
        raise ValueError(
            f"shift needs one number for each sheet ({len(counts)}), not {len(shifts)}"
        )
    c_hat = unit(matrix[2])
    normal = unit(np.array(section.hkl, dtype=float) @ reciprocal(matrix))
    along = unit(np.cross(c_hat, normal))

    def perpendicular(v: Array) -> Array:
        return np.asarray(v - np.dot(v, c_hat) * c_hat, dtype=float)

    middle = perpendicular(
        chains[0].center + section.center[0] * matrix[0] + section.center[1] * matrix[1]
    )
    reach = 2 * (max(len(counts), max(counts)) + max(abs(move) for move in shifts)) + 4
    while reach <= 512:
        keys = [
            (i, j, k)
            for i in range(-reach, reach + 1)
            for j in range(-reach, reach + 1)
            for k in range(len(chains))
        ]
        centers = np.array(
            [perpendicular(chains[k].center + i * matrix[0] + j * matrix[1]) for i, j, k in keys]
        )
        height = centers @ normal
        levels = np.unique(np.round(height / LEVEL_TOLERANCE).astype(np.int64)) * LEVEL_TOLERANCE
        layer = np.searchsorted(levels, height + LEVEL_TOLERANCE / 2) - 1
        n = len(counts)
        chosen: list[tuple[int, int, int]] | None = None
        if n <= len(levels) - 2:
            means = np.array([levels[s : s + n].mean() for s in range(len(levels) - n + 1)])
            first = int(np.argmin(np.round(np.abs(means - float(middle @ normal)), 6)))
            if 0 < first and first + n < len(levels):
                chosen = _rows_of_sheets(
                    [np.nonzero(layer == first + row)[0] for row in range(n)],
                    centers @ along,
                    float(middle @ along),
                    counts,
                    shifts,
                    keys,
                )
        if chosen and all(abs(i) < reach and abs(j) < reach for i, j, _ in chosen):
            return sorted(chosen)
        reach *= 2
    raise ValueError("the sheets do not fit a finite cross-section")


def _cell_chains(crystal: str, registry: Registry | None) -> tuple[list[_CellChain], Array]:
    """The chains of the unit cell of a crystal, and its cell matrix."""
    registry = registry or Registry.default()
    cdef = registry.crystal(crystal)
    matrix = cell_matrix(**cdef.cell.model_dump())
    defs, frac = _unit_cell(cdef, registry)
    return _find_chains(cdef, defs, frac, registry.linkage(cdef.linkage), matrix), matrix


def chain_repeat(crystal: str, registry: Registry | None = None) -> tuple[float, int]:
    """The length of the unit cell along the chains, in angstrom, and the
    number of residues of one chain in it."""
    chains, matrix = _cell_chains(crystal, registry)
    return float(np.linalg.norm(matrix[2])), len(chains[0].members)


def layer_spacing(
    crystal: str, hkl: tuple[int, int, int], registry: Registry | None = None
) -> float:
    """The distance, in angstrom, from one layer of chains to the next along
    the normal of the face ``hkl``: the mean over one period of the lattice.
    ``n`` layers between a pair of faces take up ``n`` times this."""
    _primitive(hkl)
    chains, matrix = _cell_chains(crystal, registry)
    normal = unit(np.array(hkl, dtype=float) @ reciprocal(matrix))
    reach = 6
    heights = [
        float((chain.center + i * matrix[0] + j * matrix[1]) @ normal)
        for i in range(-reach, reach + 1)
        for j in range(-reach, reach + 1)
        for chain in chains
    ]
    levels = np.unique(np.round(np.array(heights) / LEVEL_TOLERANCE).astype(np.int64))
    # the outermost levels are not complete rows of the block; the middle ones are
    middle = levels[len(levels) // 4 : -(len(levels) // 4)] * LEVEL_TOLERANCE
    return float((middle[-1] - middle[0]) / (len(middle) - 1))


def slab_lengths(
    crystal: str, hkl: tuple[int, int, int], registry: Registry | None = None
) -> tuple[float, float]:
    """For a slab with the face ``hkl``: the length, in angstrom, of one cell
    along the surface (across the chains), and the distance between two
    lattice planes of the face."""
    h, k, _ = _primitive(hkl)
    registry = registry or Registry.default()
    matrix = cell_matrix(**registry.crystal(crystal).cell.model_dump())
    along = k * matrix[0] - h * matrix[1]
    plane = np.array([h, k, 0], dtype=float) @ reciprocal(matrix)
    return float(np.linalg.norm(along)), float(1.0 / np.linalg.norm(plane))


def section(crystal: str, name: str, registry: Registry | None = None) -> Faces | Sheets:
    """The cross-section that the definition of the crystal gives under ``name``."""
    registry = registry or Registry.default()
    cdef = registry.crystal(crystal)
    for entry in cdef.sections:
        if entry.id == name:
            if entry.sheets is not None:
                sheets = entry.sheets
                return Sheets(sheets.hkl, tuple(sheets.chains), tuple(sheets.shift), entry.center)
            return Faces(tuple(Face(face.hkl, face.layers) for face in entry.faces), entry.center)
    known = ", ".join(entry.id for entry in cdef.sections) or "none"
    raise ValueError(f"crystal {cdef.id} has no cross-section named {name!r}; it has: {known}")


def _face_up(
    coords: list[dict[str, Array]],
    links: list[tuple[int, int, Any, tuple[int, int, int]]],
    vectors: dict[int, Array],
    axis: Array,
    normal: Array,
    padding: float,
    up: tuple[int, int, int],
    chain_of: list[int],
) -> tuple[list[Array], list[tuple[int, int, Any, tuple[int, int, int]]], Any, Array]:
    """Turn the structure so that ``normal`` looks along +z and ``axis`` along +x.

    ``vectors`` holds the box vectors of the periodic directions by their
    index (0 and 1 sideways, 2 along the chains). Returns the shift of every
    residue after the rotation, the links with their periodic images in terms
    of the new box, the new box (``None`` when nothing is periodic) and the
    rotation matrix. The coordinates themselves are not changed here: the
    structure is finished where it was built and moved afterwards, so that
    turning it changes nothing inside it.
    """
    ex = unit(axis)
    ez = unit(normal - float(np.dot(normal, ex)) * ex)
    rotation = np.array([ex, np.cross(ez, ex), ez])
    coords = [{name: x @ rotation.T for name, x in xyz.items()} for xyz in coords]
    shifts = [np.zeros(3) for _ in coords]
    if not vectors:
        return shifts, links, None, rotation
    sideways = [index for index in (0, 1) if index in vectors]
    if len(sideways) == 2:
        raise ValueError(
            "a crystal that is periodic in both sideways directions has no free face to "
            "turn upwards; make one of them finite"
        )
    everything = np.array([x for xyz in coords for x in xyz.values()])
    low, high = everything.min(axis=0), everything.max(axis=0)
    size = high - low + 2.0 * padding
    offset = padding - low
    rows = np.diag(size)
    sign, along_chain = 1, 0
    if 2 in vectors:
        rows[0] = [float(np.linalg.norm(vectors[2])), 0.0, 0.0]
        offset[0] = 0.0
    if sideways:
        vector = vectors[sideways[0]] @ rotation.T
        if abs(vector[2]) > 1e-6 * float(np.linalg.norm(vector)):
            name = "ab"[sideways[0]]
            raise ValueError(
                f"face ({up[0]} {up[1]} {up[2]}) is not a free face of this structure, which "
                f"is periodic along {name}: only a face that contains {name} can be turned "
                "upwards. Use a slab of that face, or a cross-section that is finite sideways"
            )
        sign = 1 if vector[1] > 0 else -1
        vector = sign * vector
        if 2 in vectors:  # keep the box as upright as the lattice allows
            along_chain = -round(float(vector[0] / rows[0, 0]))
            vector = vector + along_chain * rows[0]
        rows[1] = [vector[0], vector[1], 0.0]
        offset[1] = 0.0
    # whole chains are moved by box vectors so that each lies inside the box
    inverse = np.linalg.inv(rows)
    members: dict[int, list[int]] = {}
    for residue, chain in enumerate(chain_of):
        members.setdefault(chain, []).append(residue)
    for residues in members.values():
        middle = np.mean([x for r in residues for x in coords[r].values()], axis=0) + offset
        fraction = middle @ inverse
        move = offset.copy()
        if 2 in vectors:
            move = move - math.floor(float(fraction[0])) * rows[0]
        if sideways:
            move = move - math.floor(float(fraction[1])) * rows[1]
        for r in residues:
            shifts[r] = move
    moved = []
    for first, second, link, image in links:
        lateral = sign * image[sideways[0]] if sideways else 0
        moved.append((first, second, link, (image[2] - along_chain * lateral, lateral, 0)))
    box = Box(rows, (2 in vectors, bool(sideways), False))
    return shifts, moved, box, rotation


def build_crystal(
    crystal: str,
    cross_section: Supercell | Faces | Sheets,
    *,
    dp: int | None = None,
    repeats: int | None = None,
    periodic_chain: bool = False,
    padding: float = 10.0,
    up: tuple[int, int, int] | None = None,
    registry: Registry | None = None,
) -> System:
    """Build a crystal.

    Parameters
    ----------
    crystal
        Id of a crystal definition.
    cross_section
        :class:`Supercell` (a block of unit cells), :class:`Faces` (chains
        enclosed by crystal faces) or :class:`Sheets` (so many chains in each
        sheet).
    dp
        Residues per chain, for finite chains.
    repeats
        Unit cells along the chain axis. Required for ``periodic_chain``.
    periodic_chain
        Bond each chain to its own image across the box (infinite chains).
    padding
        Empty space, in angstrom, added on each side of a non-periodic
        direction when the system has a box.
    up
        A crystal face parallel to the chain axis, such as ``(1, 1, 0)``. The
        structure is turned so that this face looks along +z (its opposite
        along -z) and the chains run along x. The box, when there is one, has
        its first vector along the chains and its third along z. Without
        ``up`` the chains run along z.
    """
    registry = registry or Registry.default()
    cdef = registry.crystal(crystal)
    if cdef.chain_axis != "c":
        raise NotImplementedError(
            f"crystal {cdef.id}: the builder needs the chain axis along c; "
            "re-index the crystal definition"
        )
    link = registry.linkage(cdef.linkage)
    matrix = cell_matrix(**cdef.cell.model_dump())
    defs, frac = _unit_cell(cdef, registry)
    chains = _find_chains(cdef, defs, frac, link, matrix)
    per_repeat = len(chains[0].members)
    if any(len(c.members) != per_repeat for c in chains):
        raise NotImplementedError(
            f"crystal {cdef.id}: chains with different repeat lengths are not supported"
        )

    if (dp is None) == (repeats is None):
        raise ValueError("give exactly one of dp (residues per chain) or repeats (cells)")
    if periodic_chain:
        if repeats is None:
            raise ValueError("a periodic chain is sized with repeats, not dp")
        if repeats < 1:
            raise ValueError("repeats must be at least 1")
        n_res = repeats * per_repeat
    else:
        n_res = dp if dp is not None else int(repeats or 0) * per_repeat
        if n_res < 1:
            raise ValueError("chains need at least one residue")

    basis = np.eye(2)
    if isinstance(cross_section, Supercell):
        if cross_section.na < 1 or cross_section.nb < 1:
            raise ValueError("a supercell needs at least one cell in each direction")
        basis = np.array(cross_section.basis, dtype=float)
        if basis.shape != (2, 2) or round(abs(float(np.linalg.det(basis)))) != 1:
            raise ValueError(
                "the basis of a supercell must be two vectors of whole numbers that "
                "describe the same lattice (determinant 1 or -1)"
            )
        if up is None and not np.array_equal(basis, np.eye(2)):
            raise ValueError(
                "a supercell with its own basis is built with up, the face to turn upwards"
            )
        lateral_periodic = cross_section.periodic
        selected = [
            (i, j, k)
            for i in range(cross_section.na)
            for j in range(cross_section.nb)
            for k in range(len(chains))
        ]
    elif isinstance(cross_section, Sheets):
        lateral_periodic = (False, False)
        selected = _select_by_sheets(cross_section, chains, matrix)
    else:
        lateral_periodic = (False, False)
        selected = _select_by_faces(cross_section, chains, matrix)

    # ---- place every residue
    residues: list[ResidueDef] = []
    coords: list[dict[str, Array]] = []
    removed: list[set[str]] = []
    chain_of: list[int] = []
    label_of: list[str] = []
    units = len(cdef.asymmetric_unit)
    links: list[tuple[int, int, LinkageDef, tuple[int, int, int]]] = []
    inverse = np.linalg.inv(matrix)
    reference_height: float | None = None
    # In a cell with its own basis every chain is moved by whole cells to
    # where it lies within the first cell of that basis (from -1/4 to 3/4 of
    # each vector, so that chains in a lattice plane stay together). Each
    # layer of a slab is then a complete lattice plane of chains.
    home = np.zeros((len(chains), 2))
    if not np.array_equal(basis, np.eye(2)):
        for k, cell_chain in enumerate(chains):
            lateral = (cell_chain.center @ inverse)[:2] @ np.linalg.inv(basis)
            home[k] = -np.floor(lateral + 0.25)
    for chain_index, (i, j, k) in enumerate(selected):
        checkpoint()
        cell_chain = chains[k]
        period = np.array(cell_chain.period, dtype=float)
        base = np.array([*((i + home[k, 0]) * basis[0] + (j + home[k, 1]) * basis[1]), 0.0])

        def shift_of(
            m: int, cell_chain: _CellChain = cell_chain, period: Array = period, base: Array = base
        ) -> tuple[int, Array]:
            p, cum = cell_chain.members[m % per_repeat]
            return p, base + np.array(cum, dtype=float) + (m // per_repeat) * period

        first = len(residues)
        for m in range(n_res):
            p, shift = shift_of(m)
            rdef = defs[p]
            xyz = {name: (x + shift) @ matrix for name, x in frac[p].items()}
            gone: set[str] = set()
            leaving = rdef.sites[link.donor.leaving_site]
            acceptor_site = rdef.sites[link.acceptor.site]
            has_next = periodic_chain or m < n_res - 1
            has_prev = periodic_chain or m > 0
            if has_next:
                gone.update((leaving.oxygen, leaving.hydrogen))
            elif leaving.oxygen not in xyz:
                # free reducing end: its oxygen sits where the next residue's
                # acceptor oxygen would be in the crystal
                q, q_shift = shift_of(m + 1)
                q_oxygen = defs[q].sites[link.acceptor.site].oxygen
                xyz[leaving.oxygen] = (frac[q][q_oxygen] + q_shift) @ matrix
            if has_prev:
                gone.add(acceptor_site.hydrogen)
            residues.append(rdef)
            coords.append(xyz)
            removed.append(gone)
            chain_of.append(chain_index)
            label_of.append(cdef.asymmetric_unit[p % units].label)
            if m > 0:
                links.append((first + m - 1, first + m, link, (0, 0, 0)))
        if periodic_chain:
            links.append((first + n_res - 1, first, link, (0, 0, cell_chain.period[2])))
        else:
            # A chain that runs down the chain axis (antiparallel packings) is
            # built downwards from its first residue. Move it by whole cells
            # so that every finite chain covers the same stretch of the axis.
            middle = np.mean([x for xyz in coords[first:] for x in xyz.values()], axis=0)
            height = float((middle @ inverse)[2])
            if reference_height is None:
                reference_height = height
            lift = float(np.round(reference_height - height))
            if lift:
                for xyz in coords[first:]:
                    for name in xyz:
                        xyz[name] = xyz[name] + lift * matrix[2]

    # ---- box
    box: Box | None = None
    any_periodic = periodic_chain or any(lateral_periodic)
    orientation: dict[str, Any] = {}
    placement: tuple[Array, list[Array]] | None = None
    built_lattice: Array | None = None
    built_periodic = (False, False, False)
    if up is not None:
        up = _primitive(up)
        vectors: dict[int, Array] = {}
        if periodic_chain:
            vectors[2] = matrix[2] * (n_res // per_repeat)
        if isinstance(cross_section, Supercell):
            for index, count in enumerate((cross_section.na, cross_section.nb)):
                if lateral_periodic[index]:
                    vectors[index] = (basis[index] @ matrix[:2]) * count
        normal = np.array(up, dtype=float) @ reciprocal(matrix)
        # the periodic vectors of the structure as it was built
        built_lattice = np.array([vectors.get(index, np.eye(3)[index]) for index in range(3)])
        built_periodic = (0 in vectors, 1 in vectors, 2 in vectors)

        shifts, links, box, rotation = _face_up(
            coords, links, vectors, matrix[2], normal, padding, up, chain_of
        )
        placement = (rotation, shifts)
        orientation = {"up": list(up), "rotation": rotation.tolist()}
    elif any_periodic:
        c_vec = matrix[2] * (n_res // per_repeat) if periodic_chain else None
        everything = np.array([x for xyz in coords for x in xyz.values()])
        if c_vec is None:
            along = everything @ np.linalg.inv(matrix)
            span = float(along[:, 2].max() - along[:, 2].min()) * float(np.linalg.norm(matrix[2]))
            c_vec = unit(matrix[2]) * (span + 2.0 * padding)
        if isinstance(cross_section, Supercell):
            rows = []
            for axis, count, periodic in zip(
                (0, 1), (cross_section.na, cross_section.nb), lateral_periodic
            ):
                vec = matrix[axis] * count
                if not periodic:
                    vec = unit(vec) * (float(np.linalg.norm(vec)) + 2.0 * padding)
                rows.append(vec)
            box_matrix = np.array([rows[0], rows[1], c_vec])
        else:
            # orthogonal lateral vectors around the cross-section
            sheared = everything - np.outer(everything[:, 2] / c_vec[2], c_vec)
            low = sheared[:, :2].min(axis=0)
            size = sheared[:, :2].max(axis=0) - low + 2.0 * padding
            offset = np.array([padding - low[0], padding - low[1], 0.0])
            coords = [{n: x + offset for n, x in xyz.items()} for xyz in coords]
            box_matrix = np.array([[size[0], 0.0, 0.0], [0.0, size[1], 0.0], c_vec])
        box = Box(box_matrix, (lateral_periodic[0], lateral_periodic[1], periodic_chain))

    acceptor_names = (
        [cdef.hydroxyl_orientation.donors_for(label) for label in label_of]
        if cdef.hydroxyl_orientation is not None
        else None
    )
    sources = [cdef.source.doi or cdef.source.url or cdef.source.citation]
    if cdef.hydroxyl_orientation is not None:
        ho = cdef.hydroxyl_orientation.source
        sources.append(ho.doi or ho.url or ho.citation)
    return assemble(
        residues=residues,
        coords=coords,
        removed=removed,
        chain_of=chain_of,
        chain_ids=[str(n + 1) for n in range(len(selected))],
        chain_periodic=[periodic_chain] * len(selected),
        links=links,
        acceptor_names=acceptor_names,
        lattice=built_lattice if placement else box.matrix if box is not None else None,
        periodic=built_periodic if placement else box.periodic if box else (False, False, False),
        box=box,
        placement=placement,
        provenance={
            "builder": "build_crystal",
            "crystal": cdef.id,
            "cross_section": repr(cross_section),
            "residues_per_chain": n_res,
            "periodic_chain": periodic_chain,
            "chains": len(selected),
            **({"orientation": orientation} if orientation else {}),
            "sources": sorted({s for s in sources if s}),
        },
    )
