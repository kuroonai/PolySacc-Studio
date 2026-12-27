"""Geometry that a picture of a structure needs beyond atoms and bonds: the
rings of the bond graph, hydrogen bonds by a geometric criterion, and the
scalar field whose level surface is a molecular surface.

Nothing here knows a residue or a force field; the functions take arrays.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray
from scipy.spatial import cKDTree

Array = NDArray[np.float64]
Index = NDArray[np.int64]

# Hydrogen bonds: the defaults of the program ``gmx hbond`` of GROMACS
# (GROMACS reference manual, "Hydrogen bonds": donor-acceptor distance at
# most 0.35 nm, hydrogen-donor-acceptor angle at most 30 degrees).
HBOND_DISTANCE = 3.5
HBOND_ANGLE = 30.0
# Probe radius of water for solvent surfaces: Shrake and Rupley, J. Mol. Biol.
# 1973, 79, 351 (doi:10.1016/0022-2836(73)90011-9).
PROBE_RADIUS = 1.4


def find_rings(n_atoms: int, bonds: NDArray[np.int64], largest: int = 7) -> list[Index]:
    """The rings of up to ``largest`` atoms in a bond graph, each as its atoms
    in order around the ring. Atoms that end a branch (hydrogens, hydroxyl
    oxygens) are taken away first, so the search walks the ring atoms and the
    links between rings only."""
    neighbours: list[set[int]] = [set() for _ in range(n_atoms)]
    for a, b in np.asarray(bonds, dtype=np.int64).reshape(-1, 2).tolist():
        if a != b:
            neighbours[a].add(b)
            neighbours[b].add(a)
    leaves = [atom for atom in range(n_atoms) if len(neighbours[atom]) == 1]
    while leaves:
        atom = leaves.pop()
        if len(neighbours[atom]) != 1:
            continue
        (other,) = neighbours[atom]
        neighbours[atom].clear()
        neighbours[other].discard(atom)
        if len(neighbours[other]) == 1:
            leaves.append(other)

    rings: dict[frozenset[int], list[int]] = {}
    for start in range(n_atoms):
        if len(neighbours[start]) < 2:
            continue
        # paths that leave the atom of lowest number and come back to it
        stack = [[start, other] for other in neighbours[start] if other > start]
        while stack:
            path = stack.pop()
            for other in neighbours[path[-1]]:
                if other == start and len(path) > 2:
                    rings.setdefault(frozenset(path), path)
                elif other > start and other not in path and len(path) < largest:
                    stack.append([*path, other])
    # a ring made of two smaller rings (fused rings) is not a ring of its own
    smallest = sorted(rings.values(), key=len)
    kept: list[list[int]] = []
    for ring in smallest:
        members = set(ring)
        inside = [other for other in kept if set(other) < members]
        if not inside:
            kept.append(ring)
    return [np.array(ring, dtype=np.int64) for ring in sorted(kept)]


def ring_frames(xyz: Array, rings: list[Index]) -> tuple[Array, Array]:
    """Centre and unit normal of each ring (the normal of the plane that fits
    its atoms best)."""
    centres = np.zeros((len(rings), 3))
    normals = np.zeros((len(rings), 3))
    for n, ring in enumerate(rings):
        points = np.asarray(xyz, dtype=float)[ring]
        centres[n] = points.mean(axis=0)
        normals[n] = np.linalg.svd(points - centres[n])[2][-1]
    return centres, normals


def hydrogen_bonds(
    xyz: Array,
    elements: NDArray[np.str_],
    bonds: NDArray[np.int64],
    distance: float = HBOND_DISTANCE,
    angle: float = HBOND_ANGLE,
    box: Array | None = None,
    polar: tuple[str, ...] = ("N", "O"),
) -> NDArray[np.int64]:
    """Hydrogen bonds as rows (donor, hydrogen, acceptor).

    A donor is an atom of an element in ``polar`` that carries a hydrogen, an
    acceptor any other atom of those elements. A bond is counted when the
    donor-acceptor distance is at most ``distance`` (angstrom) and the angle
    hydrogen-donor-acceptor at most ``angle`` (degrees). With ``box`` (rows
    are the box vectors) the nearest periodic image of the acceptor is used;
    so is that of the hydrogen, which may lie across the box from its donor.
    """
    xyz = np.asarray(xyz, dtype=float)
    elements = np.asarray(elements)
    pairs = np.asarray(bonds, dtype=np.int64).reshape(-1, 2)
    is_polar = np.isin(elements, polar)
    is_h = elements == "H"
    forward = pairs[is_polar[pairs[:, 0]] & is_h[pairs[:, 1]]]
    backward = pairs[is_polar[pairs[:, 1]] & is_h[pairs[:, 0]]][:, ::-1]
    donor_h = np.concatenate([forward, backward])
    acceptors = np.nonzero(is_polar)[0]
    if not len(donor_h) or not len(acceptors):
        return np.zeros((0, 3), dtype=np.int64)

    points = xyz[acceptors]
    owner = acceptors
    if box is not None:
        cell = np.asarray(box, dtype=float)
        shifts = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
        images = (shifts @ cell)[:, None, :] + points[None, :, :]
        points = images.reshape(-1, 3)
        owner = np.tile(acceptors, len(shifts))
    else:
        cell = None
    tree = cKDTree(points)
    limit = np.cos(np.radians(angle))
    found: set[tuple[int, int, int]] = set()
    donors = donor_h[:, 0]
    for row, near in enumerate(tree.query_ball_point(xyz[donors], distance)):
        donor, hydrogen = int(donor_h[row, 0]), int(donor_h[row, 1])
        to_h = xyz[hydrogen] - xyz[donor]
        if cell is not None:
            to_h = to_h - np.round(to_h @ np.linalg.inv(cell)) @ cell
        to_h /= max(float(np.linalg.norm(to_h)), 1e-12)
        for k in near:
            acceptor = int(owner[k])
            if acceptor == donor:
                continue
            to_a = points[k] - xyz[donor]
            length = float(np.linalg.norm(to_a))
            if length > 1e-9 and float(to_h @ to_a) / length >= limit:
                found.add((donor, hydrogen, acceptor))
    return np.array(sorted(found), dtype=np.int64).reshape(-1, 3)


def surface_field(
    xyz: Array,
    radii: Array,
    kind: str = "vdw",
    probe: float = PROBE_RADIUS,
    spacing: float = 0.5,
    most_points: int = 6_000_000,
) -> tuple[Array, Array, float]:
    """A scalar field on a regular grid whose zero level is a molecular surface.

    ``kind``: ``vdw`` (the union of the atom spheres), ``sas`` (the
    solvent-accessible surface: the spheres grown by ``probe``, Lee and
    Richards, J. Mol. Biol. 1971, 55, 379) or ``ses`` (the solvent-excluded
    surface of Richards, Annu. Rev. Biophys. Bioeng. 1977, 6, 151: what a probe
    sphere that rolls over the atoms cannot enter, found here on the grid as
    the points farther than ``probe`` from where the centre of the probe can
    be). The field is negative inside. Returns the field (indexed x, y, z), the
    position of its first point and the grid spacing, which is made coarser
    than ``spacing`` when the grid would have more than ``most_points`` points.
    """
    if kind not in ("vdw", "sas", "ses"):
        raise ValueError(f"unknown surface kind {kind!r}; choose vdw, sas or ses")
    xyz = np.asarray(xyz, dtype=float)
    radii = np.asarray(radii, dtype=float)
    if not len(xyz):
        raise ValueError("a surface needs at least one atom")
    grown = radii + (probe if kind in ("sas", "ses") else 0.0)
    margin = float(np.max(grown)) + 2.0 * spacing
    low = xyz.min(axis=0) - margin
    extent = xyz.max(axis=0) + margin - low
    volume = float(np.prod(extent))
    spacing = max(spacing, (volume / most_points) ** (1.0 / 3.0))
    shape = np.ceil(extent / spacing).astype(int) + 1
    field = np.full(tuple(shape), margin)
    # each atom lowers the field in the block of grid points around it
    reach = np.ceil((grown + 2.0 * spacing) / spacing).astype(int)
    index = np.round((xyz - low) / spacing).astype(int)
    for atom in range(len(xyz)):
        r = int(reach[atom])
        start = np.maximum(index[atom] - r, 0)
        stop = np.minimum(index[atom] + r + 1, shape)
        axes = [low[d] + spacing * np.arange(start[d], stop[d]) - xyz[atom, d] for d in range(3)]
        distance = np.sqrt(
            axes[0][:, None, None] ** 2 + axes[1][None, :, None] ** 2 + axes[2][None, None, :] ** 2
        )
        block = field[start[0] : stop[0], start[1] : stop[1], start[2] : stop[2]]
        np.minimum(block, distance - grown[atom], out=block)
    if kind == "ses":
        # The excluded surface is where the distance to the accessible surface
        # is the probe radius. Below the surface of one sphere that distance
        # is minus the field; in a crevice between spheres it is more. For
        # every grid point p outside the accessible surface (field f >= 0),
        # the distance from x is at most |x - p| - f, since the way from x to
        # p crosses the surface at least f before p; the least of these over
        # the grid points just outside is taken, which is exact to a small
        # part of the grid step.
        inside = field < 0.0
        shallow = inside & (field > -(probe + 2.0 * spacing))
        rim = ~inside & (field < 1.5 * spacing)
        excluded = probe + field  # right outside, and deep inside where only the sign counts
        if shallow.any() and rim.any():
            spot = np.argwhere(shallow) * spacing
            edge = np.argwhere(rim) * spacing
            far, which = cKDTree(edge).query(spot, k=min(8, len(edge)))
            far, which = far.reshape(len(spot), -1), which.reshape(len(spot), -1)
            depth = np.min(far - field[rim][which], axis=1)
            excluded[shallow] = probe - np.maximum(depth, -field[shallow])
        field = excluded
    return field, low, float(spacing)
