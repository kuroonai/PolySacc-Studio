"""Fill the empty space of a structure's box with solvent molecules.

The number of molecules is the requested density times the free volume of the
box: the volume of the box less the volume of the structure. The volume of
the structure is its solvent-excluded volume, the space that the surface of a
solvent-sized probe sphere cannot enter (Richards, Annu. Rev. Biophys. Bioeng.
1977, 6, 151-176, doi:10.1146/annurev.bb.06.060177.001055; Connolly, J. Appl.
Cryst. 1983, 16, 548-558, doi:10.1107/S0021889883010985), counted on a grid.

The molecules are placed on a regular lattice, each with a random
orientation, and those that come too close to the structure are left out. The
lattice is made a little denser than the liquid until enough molecules are
left, and the surplus is removed at random. If the densest lattice allowed is
not enough, the molecules are let nearer to the structure. This gives a starting
configuration with the requested amount of solvent, not an equilibrated
liquid: minimize, then equilibrate before production runs.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
from numpy.typing import NDArray
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from polysacc.core.elements import AVOGADRO, atomic_weight, vdw_radius
from polysacc.core.neighbors import Cloud
from polysacc.core.system import Box, System
from polysacc.defs.loader import Registry

# Density of liquid water at 25 C and 1 atm, g/cm^3 (CRC Handbook of Chemistry
# and Physics, "Standard density of water"; 0.99705).
WATER_DENSITY = 0.997


PROBE_RADIUS = 1.4  # angstrom, the customary radius of a water molecule
GRID_SPACING = 0.5  # angstrom
MAX_GRID_POINTS = 3_000_000
# The lattice may be at most this much denser than the liquid. At the limit
# the molecules of water are 2.8 A apart, the distance of neighbours in the
# liquid; a denser lattice would start with overlapping molecules.
MAX_COMPRESSION = 1.35
# The clearance is never lowered below this, in angstrom: about the distance
# between a hydrogen atom and the oxygen atom it is hydrogen-bonded to in
# liquid water (1.8 to 1.9 A), the closest contact of atoms of two molecules.
MIN_CLEARANCE = 1.8


def excluded_volume(
    xyz: NDArray[np.float64],
    elements: NDArray[np.str_],
    matrix: NDArray[np.float64],
    *,
    probe: float = PROBE_RADIUS,
    spacing: float = GRID_SPACING,
) -> float:
    """Solvent-excluded volume, in cubic angstrom, of atoms in a periodic box.

    A grid point belongs to the structure when it lies inside the van der
    Waals sphere of an atom, or when no probe sphere that stays clear of all
    atoms can cover it (the gaps between atoms that a solvent molecule cannot
    enter). The grid has about ``spacing`` between points, coarser for a box
    so large that it would need more than ``MAX_GRID_POINTS`` points.
    """
    matrix = np.asarray(matrix, dtype=float)
    volume = float(abs(np.linalg.det(matrix)))
    if not len(xyz):
        return 0.0
    spacing = max(spacing, (volume / MAX_GRID_POINTS) ** (1.0 / 3.0))
    counts = [max(1, round(float(np.linalg.norm(matrix[axis])) / spacing)) for axis in range(3)]
    fractions = np.stack(
        np.meshgrid(*[(np.arange(n) + 0.5) / n for n in counts], indexing="ij"), axis=-1
    ).reshape(-1, 3)
    points = fractions @ matrix
    symbols, inverse = np.unique(elements, return_inverse=True)
    radii = np.array([vdw_radius(str(symbol)) for symbol in symbols])
    everywhere = (True, True, True)
    cloud = Cloud(xyz, matrix, everywhere, margin=float(radii.max()) + probe + spacing)
    kind = inverse[cloud.owner]
    inside = np.zeros(len(points), dtype=bool)
    blocked = np.zeros(len(points), dtype=bool)  # a probe centred here touches an atom
    for index, radius in enumerate(radii.tolist()):
        tree = cKDTree(cloud.points[kind == index])
        distance, _ = tree.query(points, distance_upper_bound=radius + probe)
        inside |= distance < radius
        blocked |= distance < radius + probe
    between = blocked & ~inside
    if blocked.all():
        return volume
    if between.any():
        centres = Cloud(points[~blocked], matrix, everywhere, margin=probe + spacing)
        distance, _ = centres.tree.query(points[between], distance_upper_bound=probe)
        covered = np.isfinite(distance)
        inside[np.nonzero(between)[0][~covered]] = True
    return volume * float(inside.mean())


def solvate(
    system: System,
    *,
    solvent: str = "water",
    padding: float = 12.0,
    density: float = WATER_DENSITY,
    clearance: float = 2.4,
    seed: int = 0,
    chain_id: str = "W",
    registry: Registry | None = None,
) -> System:
    """Return the structure with solvent added and a fully periodic box.

    Parameters
    ----------
    solvent
        Id of the residue definition of the solvent molecule.
    padding
        For a structure without a box: the distance, in angstrom, between the
        structure and each face of the new rectangular box. A structure that
        has a box keeps it, including any empty space it was built with.
    density
        Density of the solvent, in g/cm^3, in the free volume of the box (the
        box less the solvent-excluded volume of the structure). It fixes the
        number of molecules.
    clearance
        A solvent molecule is left out if any of its atoms is closer than
        this, in angstrom, to an atom of the structure. It only shapes the
        starting configuration and is not a force-field parameter.
    seed
        Seed of the random orientations; the same seed gives the same result.

    ``provenance["solvent"]`` of the result records the volumes, the number of
    molecules wanted and placed, the clearance used and the density reached.
    Where the molecules do not fit at ``MAX_COMPRESSION`` times the density of
    the liquid (a thin layer of solvent, of which a large part lies within the
    clearance of the structure), the clearance is lowered step by step, to
    ``MIN_CLEARANCE`` at most. Fewer molecules than wanted are placed only if
    that is not enough; ``shortfall`` is then above zero.
    """
    if density <= 0.0:
        raise ValueError("the solvent density must be above zero")
    registry = registry or Registry.default()
    definition = registry.residue(solvent)
    names = [name for name, _ in definition.atoms]
    elements = [element for _, element in definition.atoms]
    template = np.array([definition.template.coordinates[name] for name in names], dtype=float)
    weights = np.array([atomic_weight(e) for e in elements])
    template = template - (weights[:, None] * template).sum(axis=0) / weights.sum()

    if system.box is None:
        if system.n_atoms:
            low, high = system.xyz.min(axis=0), system.xyz.max(axis=0)
        else:
            low = high = np.zeros(3)
        box = Box(np.diag(high - low + 2.0 * padding))
        system = replace(system, xyz=system.xyz - low + padding, box=box)
    else:
        box = Box(system.box.matrix)
        system = replace(system, box=box)
    matrix = np.asarray(box.matrix, dtype=float)

    per_volume = density * 1e-24 * AVOGADRO / float(weights.sum())  # molecules per A^3
    solute_volume = excluded_volume(system.xyz, system.elements, matrix)
    free_volume = box.volume - solute_volume
    wanted = round(per_volume * free_volume)

    cloud = None
    if system.n_atoms:
        # every periodic image that can reach into the box is kept
        reach = float(np.linalg.norm(matrix, axis=1).max())
        cloud = Cloud(system.xyz, matrix, box.periodic, margin=reach)

    def lattice(compression: float, clearance: float) -> NDArray[np.float64]:
        """Molecules on a lattice of that many times the density, clashes left out."""
        spacing = (per_volume * compression) ** (-1.0 / 3.0)
        counts = [max(1, round(float(np.linalg.norm(matrix[axis])) / spacing)) for axis in range(3)]
        fractions = np.stack(
            np.meshgrid(*[(np.arange(n) + 0.5) / n for n in counts], indexing="ij"), axis=-1
        ).reshape(-1, 3)
        centres = fractions @ matrix
        turns = Rotation.random(len(centres), random_state=np.random.default_rng(seed))
        placed: NDArray[np.float64] = centres[:, None, :] + np.einsum(
            "mij,aj->mai", turns.as_matrix(), template
        )
        if cloud is None:
            return placed
        distance, _ = cloud.tree.query(placed.reshape(-1, 3), distance_upper_bound=clearance)
        kept: NDArray[np.float64] = placed[
            np.all(np.isinf(distance).reshape(len(centres), -1), axis=1)
        ]
        return kept

    # first a denser lattice at the clearance asked for; then, at the densest
    # lattice, molecules nearer to the structure
    used = clearance
    compression = 1.0
    molecules = lattice(compression, used)
    while len(molecules) < wanted and compression < MAX_COMPRESSION:
        compression = min(compression * 1.02, MAX_COMPRESSION)
        molecules = lattice(compression, used)
    while len(molecules) < wanted and used > MIN_CLEARANCE:
        used = round(max(used - 0.1, MIN_CLEARANCE), 6)
        molecules = lattice(compression, used)
    if len(molecules) > wanted:
        keep = np.random.default_rng(seed).choice(len(molecules), size=wanted, replace=False)
        molecules = molecules[np.sort(keep)]

    index = {name: i for i, name in enumerate(names)}
    bonds = [(index[a], index[b]) for a, b in definition.bonds]
    solvated = system.with_molecules(
        definition.id, definition.resname, names, elements, molecules, bonds, chain_id
    )
    mass = len(molecules) * float(weights.sum())
    solvated.provenance["solvent"] = {
        "definition": definition.id,
        "molecules": len(molecules),
        "wanted": wanted,
        "shortfall": wanted - len(molecules),
        "density": density,
        "achieved_density": mass / (free_volume * 1e-24 * AVOGADRO) if free_volume > 0 else 0.0,
        "box_volume": box.volume,
        "solute_volume": solute_volume,
        "free_volume": free_volume,
        "compression": compression,
        "clearance": used,
        "seed": seed,
    }
    return solvated
