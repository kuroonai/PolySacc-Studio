"""Salt in the solvent, and ions that bring the total charge to zero.

Ions take the places of solvent molecules chosen at random, as the tools of
the simulation programs do (gmx genion, the addIons of tleap). Which
molecules are replaced shapes the starting configuration only.
"""

from __future__ import annotations

from math import gcd

import numpy as np
from numpy.typing import NDArray

from polysacc.core.elements import AVOGADRO
from polysacc.core.neighbors import Cloud, Grid, image_vectors
from polysacc.core.system import System
from polysacc.defs import Registry

# An ion is put no nearer than this, in angstrom, to an atom that is neither
# solvent nor ion, and to another ion that is added. It only shapes the
# starting configuration and is not a force-field parameter.
DISTANCE = 4.0
CHAIN = "ION"


class IonError(ValueError):
    """The ions asked for cannot be added."""


def _single(registry: Registry, ion: str, sign: int) -> int:
    definition = registry.residue(ion)
    if len(definition.atoms) != 1 or definition.charge * sign <= 0:
        word = "cation" if sign > 0 else "anion"
        raise IonError(f"{ion} is not a single-atom {word}")
    return int(definition.charge)


def neutralizing(charge: int, cation: int, anion: int) -> tuple[int, int]:
    """The fewest cations and anions (of these charges) that cancel ``charge``."""
    if charge % gcd(cation, -anion):
        raise IonError(
            f"a charge of {charge:+d} cannot be brought to zero with ions of charge "
            f"{cation:+d} and {anion:+d}"
        )
    for total in range(abs(charge) + cation - anion + 1):
        for cations in range(total + 1):
            if cations * cation + (total - cations) * anion == -charge:
                return cations, total - cations
    raise IonError(f"no number of ions cancels a charge of {charge:+d}")  # pragma: no cover


def add_ions(
    system: System,
    registry: Registry,
    *,
    cation: str = "sodium",
    anion: str = "chloride",
    charge: int = 0,
    neutralize: bool = False,
    concentration: float | None = None,
    count: int | None = None,
    distance: float = DISTANCE,
    seed: int = 0,
) -> System:
    """Return the solvated system with ions in the place of solvent molecules.

    Parameters
    ----------
    charge
        Formal charge of the system as it is; used with ``neutralize``.
    neutralize
        Add the fewest ions of the two species that bring the charge to zero.
    concentration, count
        Salt in addition: formula units per litre of the volume the solvent
        fills (mol/L), or a number of formula units. A formula unit of
        calcium and chloride is one cation and two anions.
    distance
        Smallest distance of an ion to an atom that is neither solvent nor
        ion, and between two ions that are added.
    """
    if concentration is not None and count is not None:
        raise IonError("salt is given by a concentration or by a count, not both")
    wet = system.provenance.get("solvent")
    box = system.box
    if not wet or box is None:
        raise IonError("ions take the places of solvent molecules: the system needs solvent")
    q_cation, q_anion = _single(registry, cation, +1), _single(registry, anion, -1)
    cations, anions = neutralizing(charge, q_cation, q_anion) if neutralize else (0, 0)
    balancing = (cations, anions)
    per_unit = (-q_anion // gcd(q_cation, -q_anion), q_cation // gcd(q_cation, -q_anion))
    units = 0
    if concentration is not None:
        # mol/L times litres: 1 A^3 = 1e-27 L
        units = round(concentration * AVOGADRO * float(wet["free_volume"]) * 1e-27)
    elif count is not None:
        units = count
    cations += units * per_unit[0]
    anions += units * per_unit[1]
    record = {
        "cation": cation,
        "anion": anion,
        "cations": cations,
        "anions": anions,
        "neutralizing": list(balancing),
        "salt_units": units,
        "volume": float(wet["free_volume"]),
        "concentration": units / (AVOGADRO * float(wet["free_volume"]) * 1e-27)
        if wet["free_volume"] > 0
        else 0.0,
        "asked_concentration": concentration,
        "charge_before": charge,
        "distance": distance,
        "seed": seed,
    }
    if cations + anions == 0:
        system = system.select(np.ones(system.n_atoms, dtype=bool))
        system.provenance["ions"] = record
        return system

    solvent = str(wet["definition"])
    heavy = next(
        name for name, element in registry.residue(solvent).atoms if element.upper() != "H"
    )
    is_solvent = (system.res_defs == solvent)[system.resindex]
    anchors = np.nonzero(is_solvent & (system.names == heavy))[0]
    matrix = np.asarray(box.matrix, dtype=float)
    others = system.xyz[~is_solvent]
    eligible = np.ones(len(anchors), dtype=bool)
    if len(others):
        cloud = Cloud(others, matrix, box.periodic, margin=distance + 1.0)
        near, _ = cloud.tree.query(system.xyz[anchors], distance_upper_bound=distance)
        eligible = np.isinf(near)
    order = np.random.default_rng(seed).permutation(np.nonzero(eligible)[0])
    grid = Grid(image_vectors(matrix, box.periodic), cell=max(distance, 5.0))
    chosen: list[int] = []
    for candidate in order.tolist():
        if len(chosen) == cations + anions:
            break
        position = system.xyz[anchors[candidate]]
        if grid.near(position, distance):
            continue
        grid.add(position)
        chosen.append(int(anchors[candidate]))
    if len(chosen) < cations + anions:
        raise IonError(
            f"{cations + anions} ions are asked for ({cations} {cation}, {anions} {anion}) but "
            f"only {len(chosen)} solvent molecules can be replaced: of {len(anchors)}, "
            f"{int(eligible.sum())} are at least {distance:g} A from the structure, and the "
            f"ions keep {distance:g} A from each other. Use more solvent or less salt"
        )
    positions: NDArray[np.float64] = system.xyz[chosen].copy()
    replaced = np.zeros(system.n_residues, dtype=bool)
    replaced[system.resindex[chosen]] = True
    result = system.select(~replaced[system.resindex])
    for ion, number, start in ((cation, cations, 0), (anion, anions, cations)):
        if number:
            definition = registry.residue(ion)
            name, element = definition.atoms[0]
            result = result.with_single_atom_residues(
                definition.id, definition.resname, name, element,
                positions[start : start + number], CHAIN,
            )  # fmt: skip
    result.provenance["solvent"] = {**wet, "molecules": int(wet["molecules"]) - len(chosen)}
    result.provenance["ions"] = record
    return result
