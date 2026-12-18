"""Build crystals from a crystal definition.

The unit cell is generated from the asymmetric unit and the symmetry
operations. Chains are found by following the glycosidic linkage from residue
to residue; nothing here knows which polysaccharide it is building.

A crystal is described by its cross-section (which chains are present) and by
its length along the chain axis (finite chains or chains bonded to themselves
across the box).
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from polysacc.build.chain import assemble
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
    """A block of ``na`` x ``nb`` unit cells, optionally periodic sideways."""

    na: int
    nb: int
    periodic: tuple[bool, bool] = (False, False)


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


def build_crystal(
    crystal: str,
    cross_section: Supercell | Faces,
    *,
    dp: int | None = None,
    repeats: int | None = None,
    periodic_chain: bool = False,
    padding: float = 10.0,
    registry: Registry | None = None,
) -> System:
    """Build a crystal.

    Parameters
    ----------
    crystal
        Id of a crystal definition.
    cross_section
        :class:`Supercell` (a block of unit cells) or :class:`Faces` (chains
        enclosed by crystal faces).
    dp
        Residues per chain, for finite chains.
    repeats
        Unit cells along the chain axis. Required for ``periodic_chain``.
    periodic_chain
        Bond each chain to its own image across the box (infinite chains).
    padding
        Empty space, in angstrom, added on each side of a non-periodic
        direction when the system has a box.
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

    if isinstance(cross_section, Supercell):
        if cross_section.na < 1 or cross_section.nb < 1:
            raise ValueError("a supercell needs at least one cell in each direction")
        lateral_periodic = cross_section.periodic
        selected = [
            (i, j, k)
            for i in range(cross_section.na)
            for j in range(cross_section.nb)
            for k in range(len(chains))
        ]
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
    for chain_index, (i, j, k) in enumerate(selected):
        cell_chain = chains[k]
        period = np.array(cell_chain.period, dtype=float)
        base = np.array([i, j, 0], dtype=float)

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
    if any_periodic:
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
        lattice=box.matrix if box is not None else None,
        periodic=box.periodic if box is not None else (False, False, False),
        box=box,
        provenance={
            "builder": "build_crystal",
            "crystal": cdef.id,
            "cross_section": repr(cross_section),
            "residues_per_chain": n_res,
            "periodic_chain": periodic_chain,
            "chains": len(selected),
            "sources": sorted({s for s in sources if s}),
        },
    )
