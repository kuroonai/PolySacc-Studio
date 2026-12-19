"""Solvent exposure of atoms, by the Shrake-Rupley point test.

Reference: Shrake and Rupley, J. Mol. Biol. 1973, 79, 351-371
(doi:10.1016/0022-2836(73)90011-9). An atom is surrounded by test points on a
sphere of radius (van der Waals radius + probe radius). A point is accessible
when it lies outside the same kind of sphere around every other atom.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray
from scipy.spatial import ConvexHull, QhullError

from polysacc.core.elements import vdw_radius
from polysacc.core.neighbors import Cloud
from polysacc.core.system import System

Array = NDArray[np.float64]

PROBE_RADIUS = 1.4  # angstrom, the customary radius of a water molecule
N_POINTS = 64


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
    for row, atom in enumerate(atoms.tolist()):
        centre = system.xyz[atom]
        reach = float(radii[atom]) + probe
        points = centre + reach * unit_sphere
        hits = np.array(cloud.near(centre, reach + reach_max), dtype=np.int64)
        hits = hits[hits != atom]
        if hits.size:
            gap = np.linalg.norm(points[:, None, :] - cloud.points[hits][None, :, :], axis=2)
            limit = radii[cloud.owner[hits]] + probe
            free = ~np.any(gap < limit[None, :] - 1e-9, axis=1)
        else:
            free = np.ones(len(points), dtype=bool)
        fraction[row] = free.mean()
        if free.any():
            mean = unit_sphere[free].mean(axis=0)
            norm = float(np.linalg.norm(mean))
            if norm > 1e-9:
                direction[row] = mean / norm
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
    """Area of the convex hull of the given atom centres, in square angstrom.

    This is the area of the smooth outer shape of a particle, as it is
    estimated from the dimensions of a nanocrystal. It is zero for a
    structure that is periodic in any direction, which has no closed outer
    shape, and for atoms that lie in one plane.
    """
    if system.box is not None and any(system.box.periodic):
        return 0.0
    if len(atoms) < 4:
        return 0.0
    try:
        return float(ConvexHull(system.xyz[atoms]).area)
    except QhullError:
        return 0.0
