"""Solvent exposure of atoms, by the Shrake-Rupley point test.

Reference: Shrake and Rupley, J. Mol. Biol. 1973, 79, 351-371
(doi:10.1016/0022-2836(73)90011-9). An atom is surrounded by test points on a
sphere of radius (van der Waals radius + probe radius). A point is accessible
when it lies outside the same kind of sphere around every other atom.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray
from scipy.spatial import ConvexHull, QhullError, cKDTree

from polysacc.core.elements import vdw_radius
from polysacc.core.neighbors import Cloud
from polysacc.core.system import System

Array = NDArray[np.float64]

PROBE_RADIUS = 1.4  # angstrom, the customary radius of a water molecule
N_POINTS = 64
EXPOSURE_BATCH = 20_000  # atoms whose test points are examined together


def sphere_points(n: int = N_POINTS) -> Array:
    """Evenly spread unit vectors (golden-spiral construction)."""
    k = np.arange(n) + 0.5
    polar = np.arccos(1.0 - 2.0 * k / n)
    azimuth = np.pi * (1.0 + 5.0**0.5) * k
    return np.column_stack(
        [np.cos(azimuth) * np.sin(polar), np.sin(azimuth) * np.sin(polar), np.cos(polar)]
    )


def exposure(
    system: System, atoms: NDArray[np.int64], probe: float = PROBE_RADIUS
) -> tuple[Array, Array]:
    """Accessible fraction and outward direction of the given atoms.

    Returns ``(fraction, direction)``: the share of test points that are
    accessible, and the unit vector towards the accessible side (zero where
    nothing is accessible). Periodic images are taken into account.
    """
    symbols, inverse = np.unique(system.elements, return_inverse=True)
    radii = np.array([vdw_radius(str(s)) for s in symbols])[inverse]
    reach_max = float(np.max(radii)) + probe if system.n_atoms else probe
    lattice = system.box.matrix if system.box is not None else None
    periodic = system.box.periodic if system.box is not None else (False, False, False)
    cloud = Cloud(system.xyz, lattice, periodic, margin=2.0 * reach_max + 1.0)
    unit_sphere = sphere_points()
    fraction = np.zeros(len(atoms))
    direction = np.zeros((len(atoms), 3))
    # One tree per kind of atom, so that each has a single reach. The test
    # points of many atoms are asked at once. An atom never hides its own
    # points: they lie at its reach exactly, and "inside" is less than that.
    kinds = radii[cloud.owner]
    trees = [
        (float(radius) + probe, cKDTree(cloud.points[kinds == radius]))
        for radius in np.unique(kinds).tolist()
    ]
    for start in range(0, len(atoms), EXPOSURE_BATCH):
        batch = atoms[start : start + EXPOSURE_BATCH]
        reach = radii[batch] + probe
        points = (
            system.xyz[batch][:, None, :] + reach[:, None, None] * unit_sphere[None, :, :]
        ).reshape(-1, 3)
        hidden = np.zeros(len(points), dtype=bool)
        for limit, tree in trees:
            distance, _ = tree.query(points[~hidden], distance_upper_bound=limit)
            hidden[np.nonzero(~hidden)[0][distance < limit - 1e-9]] = True
        free = ~hidden.reshape(len(batch), len(unit_sphere))
        fraction[start : start + len(batch)] = free.mean(axis=1)
        count = free.sum(axis=1)
        mean = (free @ unit_sphere) / np.maximum(count, 1)[:, None]
        norm = np.linalg.norm(mean, axis=1)
        some = norm > 1e-9
        direction[start : start + len(batch)][some] = mean[some] / norm[some, None]
    return fraction, direction


def accessible_area(
    system: System, atoms: NDArray[np.int64], fraction: Array, probe: float = PROBE_RADIUS
) -> float:
    """Solvent-accessible surface area of the given atoms, in square angstrom.

    ``fraction`` is their accessible fraction from :func:`exposure` with the
    same probe. Each atom contributes that share of the sphere of radius
    (van der Waals radius + probe radius), the surface of Lee and Richards,
    J. Mol. Biol. 1971, 55, 379-400 (doi:10.1016/0022-2836(71)90324-X).
    """
    reach = np.array([vdw_radius(str(e)) for e in system.elements[atoms]]) + probe
    return float(np.sum(fraction * 4.0 * np.pi * reach**2))


def envelope_area(system: System, atoms: NDArray[np.int64]) -> float:
    """Area of the smooth outer shape of the given atoms, in square angstrom.

    This is the area of a particle as it is estimated from its dimensions,
    without the roughness of its atoms:

    - a finite particle: the area of the convex hull of the atom centres;
    - periodic in one direction (a rod of infinite chains): the outline of
      the convex hull of the cross-section times the length of the box in
      that direction, so the sides without ends;
    - periodic in two directions (a slab): its two flat faces, twice the area
      of the box in those directions.

    It is zero for a structure that is periodic in all three directions,
    which has no surface of this kind, and where the atoms have no extent.
    """
    xyz = system.xyz[atoms]
    periodic = [] if system.box is None else [i for i in range(3) if system.box.periodic[i]]
    try:
        if not periodic:
            return float(ConvexHull(xyz).area) if len(atoms) >= 4 else 0.0
        assert system.box is not None
        matrix = np.asarray(system.box.matrix, dtype=float)
        if len(periodic) == 1:
            along = matrix[periodic[0]]
            length = float(np.linalg.norm(along))
            axis = along / length
            # two directions at right angles to the periodic one
            first = np.cross(axis, np.eye(3)[int(np.argmin(np.abs(axis)))])
            first /= np.linalg.norm(first)
            second = np.cross(axis, first)
            section = np.stack([xyz @ first, xyz @ second], axis=1)
            # of a hull in two dimensions, "area" is the length of the outline
            return float(ConvexHull(section).area) * length if len(atoms) >= 3 else 0.0
        if len(periodic) == 2:
            face = np.cross(matrix[periodic[0]], matrix[periodic[1]])
            return 2.0 * float(np.linalg.norm(face))
    except QhullError:
        return 0.0
    return 0.0


# A part of the outer shape belongs to a face when its outward normal is
# within this angle of the normal of the face. The hull of atom centres on a
# flat crystal face is uneven by the height of its atoms, which turns the
# normals of its parts by a few degrees; faces of a crystal are tens of
# degrees apart.
FACE_ANGLE = 20.0  # degrees


def face_area(system: System, atoms: NDArray[np.int64], normal: Array) -> float:
    """Area, in square angstrom, of the part of the smooth outer shape of the
    given atoms that looks along ``normal`` (a unit vector).

    The outer shape is that of :func:`envelope_area`. Of a slab, a face that
    is one of its two flat faces has the area of the box in the periodic
    directions; of a rod of infinite chains and of a finite particle, the
    parts of the convex hull within ``FACE_ANGLE`` of the normal are added.
    It is zero where the structure has no such face.
    """
    xyz = system.xyz[atoms]
    limit = float(np.cos(np.radians(FACE_ANGLE)))
    periodic = [] if system.box is None else [i for i in range(3) if system.box.periodic[i]]
    try:
        if not periodic:
            if len(atoms) < 4:
                return 0.0
            hull = ConvexHull(xyz)
            corners = xyz[hull.simplices]
            areas = 0.5 * np.linalg.norm(
                np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1
            )
            return float(areas[hull.equations[:, :3] @ normal >= limit].sum())
        assert system.box is not None
        matrix = np.asarray(system.box.matrix, dtype=float)
        if len(periodic) == 1:
            if len(atoms) < 3:
                return 0.0
            along = matrix[periodic[0]]
            length = float(np.linalg.norm(along))
            axis = along / length
            first = np.cross(axis, np.eye(3)[int(np.argmin(np.abs(axis)))])
            first /= np.linalg.norm(first)
            second = np.cross(axis, first)
            section = np.stack([xyz @ first, xyz @ second], axis=1)
            hull = ConvexHull(section)
            ends = section[hull.simplices]
            lengths = np.linalg.norm(ends[:, 1] - ends[:, 0], axis=1)
            flat = np.array([normal @ first, normal @ second])
            size = float(np.linalg.norm(flat))
            if size < limit:  # the face is not parallel to the periodic direction
                return 0.0
            return float(lengths[hull.equations[:, :2] @ (flat / size) >= limit].sum()) * length
        if len(periodic) == 2:
            face = np.cross(matrix[periodic[0]], matrix[periodic[1]])
            size = float(np.linalg.norm(face))
            return size if abs(float(face @ normal)) / size >= limit else 0.0
    except QhullError:
        return 0.0
    return 0.0
