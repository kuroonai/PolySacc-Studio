"""Fill the empty space of a structure's box with solvent molecules.

The molecules are placed on a regular lattice at the requested density, each
with a random orientation, and those that come too close to the structure are
left out. This gives a starting configuration, not an equilibrated liquid:
minimize, then equilibrate at constant pressure before production runs.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
from scipy.spatial.transform import Rotation

from polysacc.core.elements import AVOGADRO, atomic_weight
from polysacc.core.neighbors import Cloud
from polysacc.core.system import Box, System
from polysacc.defs.loader import Registry

# Density of liquid water at 25 C and 1 atm, g/cm^3 (CRC Handbook of Chemistry
# and Physics, "Standard density of water"; 0.99705).
WATER_DENSITY = 0.997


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
        Density of the solvent lattice in g/cm^3.
    clearance
        A solvent molecule is left out if any of its atoms is closer than
        this, in angstrom, to an atom of the structure. It only shapes the
        starting configuration and is not a force-field parameter.
    seed
        Seed of the random orientations; the same seed gives the same result.
    """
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

    # lattice with the spacing of the requested density
    per_volume = density * 1e-24 * AVOGADRO / float(weights.sum())  # molecules per A^3
    spacing = per_volume ** (-1.0 / 3.0)
    counts = [max(1, round(float(np.linalg.norm(matrix[axis])) / spacing)) for axis in range(3)]
    fractions = np.stack(
        np.meshgrid(*[(np.arange(n) + 0.5) / n for n in counts], indexing="ij"), axis=-1
    ).reshape(-1, 3)
    centres = fractions @ matrix
    rng = np.random.default_rng(seed)
    turns = Rotation.random(len(centres), random_state=rng).as_matrix()
    molecules = centres[:, None, :] + np.einsum("mij,aj->mai", turns, template)

    if system.n_atoms:
        # every periodic image that can reach into the box is kept
        reach = float(np.linalg.norm(matrix, axis=1).max())
        cloud = Cloud(system.xyz, matrix, box.periodic, margin=reach)
        distance, _ = cloud.tree.query(molecules.reshape(-1, 3), distance_upper_bound=clearance)
        keep = np.all(np.isinf(distance).reshape(len(centres), -1), axis=1)
        molecules = molecules[keep]

    index = {name: i for i, name in enumerate(names)}
    bonds = [(index[a], index[b]) for a, b in definition.bonds]
    solvated = system.with_molecules(
        definition.id, definition.resname, names, elements, molecules, bonds, chain_id
    )
    solvated.provenance["solvent"] = {
        "definition": definition.id,
        "molecules": len(molecules),
        "density": density,
        "clearance": clearance,
        "seed": seed,
    }
    return solvated
