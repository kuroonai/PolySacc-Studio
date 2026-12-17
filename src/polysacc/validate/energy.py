"""Reference single-point energy.

A plain NumPy evaluation of the force-field energy, used to check exported
files: an MD engine that reads our files must reproduce these numbers. It is
the CPU reference, written for clarity.

For a finite structure in vacuum it gives every term, with no cut-off; it
computes every atom pair, so it is meant for small structures. For a periodic
structure it gives the bonded terms only, each taken between nearest periodic
images (which is what the engines do, and requires that no bonded atoms are
more than half a box apart); lattice sums are left to the engines.

Energies are in kcal/mol. The functional forms are those of the force-field
families (see :mod:`polysacc.core.topology`).
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from polysacc.core.system import System
from polysacc.core.topology import ImproperParameter, Topology

FloatArray = NDArray[np.float64]
IntArray = NDArray[np.int64]

# e^2 / (4 pi eps0) in kcal A / mol, from the CODATA 2018 constants
# (the value GROMACS and OpenMM use, 138.935458 kJ nm / mol). CHARMM uses
# 332.0716 and AMBER 332.0522; pass the engine's value to compare closely.
COULOMB = 138.935458 / 4.184 * 10.0
AMBER_SCEE = 1.2
AMBER_SCNB = 2.0


def _between(
    xyz: FloatArray, first: IntArray, second: IntArray, box: FloatArray | None
) -> FloatArray:
    """Vectors from atoms ``second`` to atoms ``first``, by the nearest image."""
    delta = xyz[first] - xyz[second]
    if box is not None:
        for axis in (2, 1, 0):  # lower-triangular box: reduce c first, then b, then a
            delta -= np.round(delta[:, axis] / box[axis, axis])[:, None] * box[axis]
    return np.asarray(delta, dtype=float)


def _angle(xyz: FloatArray, table: IntArray, box: FloatArray | None) -> FloatArray:
    u = _between(xyz, table[:, 0], table[:, 1], box)
    v = _between(xyz, table[:, 2], table[:, 1], box)
    cos = np.einsum("ij,ij->i", u, v) / np.linalg.norm(u, axis=1) / np.linalg.norm(v, axis=1)
    return np.asarray(np.arccos(np.clip(cos, -1.0, 1.0)), dtype=float)


def _dihedral(xyz: FloatArray, table: IntArray, box: FloatArray | None) -> FloatArray:
    b1 = _between(xyz, table[:, 1], table[:, 0], box)
    b2 = _between(xyz, table[:, 2], table[:, 1], box)
    b3 = _between(xyz, table[:, 3], table[:, 2], box)
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    m = np.cross(n1, b2 / np.linalg.norm(b2, axis=1)[:, None])
    return np.asarray(
        np.arctan2(np.einsum("ij,ij->i", m, n2), np.einsum("ij,ij->i", n1, n2)), dtype=float
    )


def single_point_energy(
    system: System, topology: Topology, coulomb: float = COULOMB
) -> dict[str, float]:
    """Energy terms in kcal/mol.

    Keys: bond, angle, urey_bradley, dihedral, improper, lj, coulomb (both
    without the 1-4 pairs), lj14, coulomb14, and total. For a structure with
    a box the four non-bonded terms are not computed and are zero: the total
    is then the bonded energy.
    """
    box = None if system.box is None else np.asarray(system.box.matrix, dtype=float)
    if not topology.complete:
        raise ValueError("the topology is incomplete")
    xyz = np.asarray(system.xyz, dtype=float)
    n = system.n_atoms
    energy = dict.fromkeys(
        ("bond", "angle", "urey_bradley", "dihedral", "improper", "lj", "coulomb", "lj14",
         "coulomb14"), 0.0,
    )  # fmt: skip

    bonds = topology.bonds
    if len(bonds):
        p = [topology.bond_parameters[i][1] for i in topology.bond_index.tolist()]
        r = np.linalg.norm(_between(xyz, bonds[:, 0], bonds[:, 1], box), axis=1)
        k, b0 = np.array([q.k for q in p]), np.array([q.b0 for q in p])
        energy["bond"] = float(np.sum(k * (r - b0) ** 2))

    angles = topology.angles
    if len(angles):
        found = [topology.angle_parameters[i][1] for i in topology.angle_index.tolist()]
        theta = _angle(xyz, angles, box)
        k = np.array([q.k for q in found])
        theta0 = np.radians([q.theta0 for q in found])
        energy["angle"] = float(np.sum(k * (theta - theta0) ** 2))
        k_ub, s0 = np.array([q.k_ub for q in found]), np.array([q.s0 for q in found])
        s = np.linalg.norm(_between(xyz, angles[:, 0], angles[:, 2], box), axis=1)
        energy["urey_bradley"] = float(np.sum(k_ub * (s - s0) ** 2))

    dihedrals = topology.dihedrals
    if len(dihedrals):
        phi = _dihedral(xyz, dihedrals, box)
        total = 0.0
        for row, index in enumerate(topology.dihedral_index.tolist()):
            for term in topology.dihedral_parameters[index][1]:
                total += term.k * (1.0 + np.cos(term.n * phi[row] - np.radians(term.delta)))
        energy["dihedral"] = float(total)

    impropers = topology.impropers
    if len(impropers):
        psi = _dihedral(xyz, impropers, box)
        total = 0.0
        for row, index in enumerate(topology.improper_index.tolist()):
            i = topology.improper_parameters[index][1]
            if isinstance(i, ImproperParameter):
                delta = psi[row] - np.radians(i.psi0)
                delta = (delta + np.pi) % (2.0 * np.pi) - np.pi
                total += i.k * delta**2
            else:
                total += i.k * (1.0 + np.cos(i.n * psi[row] - np.radians(i.delta)))
        energy["improper"] = float(total)

    if box is not None:
        energy["total"] = float(sum(energy.values()))
        return energy

    # non-bonded: pair matrices of the Lennard-Jones parameters
    names = sorted(topology.nonbonded)
    number = {name: i for i, name in enumerate(names)}
    kind = np.array([number[t] for t in topology.types.tolist()], dtype=np.int64)
    eps = np.array([abs(topology.nonbonded[t].epsilon) for t in names])
    half = np.array([topology.nonbonded[t].rmin_half for t in names])
    eps14 = np.array(
        [abs(e) if (e := topology.nonbonded[t].epsilon_14) is not None else eps[number[t]]
         for t in names]
    )  # fmt: skip
    half14 = np.array(
        [r14 if (r14 := topology.nonbonded[t].rmin_half_14) is not None else half[number[t]]
         for t in names]
    )  # fmt: skip
    well, rmin = np.sqrt(np.outer(eps, eps)), half[:, None] + half[None, :]
    well14, rmin14 = np.sqrt(np.outer(eps14, eps14)), half14[:, None] + half14[None, :]
    for (first, second), pair in topology.pairs.items():
        i, j = number[first], number[second]
        well[i, j] = well[j, i] = abs(pair.epsilon)
        rmin[i, j] = rmin[j, i] = pair.rmin
        e14 = pair.epsilon_14 if pair.epsilon_14 is not None else pair.epsilon
        well14[i, j] = well14[j, i] = abs(e14)
        rmin14[i, j] = rmin14[j, i] = pair.rmin_14 if pair.rmin_14 is not None else pair.rmin

    # classify pairs: 1-2 and 1-3 excluded, 1-4 special, the rest full
    excluded = np.eye(n, dtype=bool)
    for i, j in bonds.tolist():
        excluded[i, j] = excluded[j, i] = True
    for i, _, k in angles.tolist():
        excluded[i, k] = excluded[k, i] = True
    amber = topology.family != "charmm"
    scee = np.ones((n, n))
    scnb = np.ones((n, n))
    is14 = np.zeros((n, n), dtype=bool)
    for (i, _, _, m), index in zip(dihedrals.tolist(), topology.dihedral_index.tolist()):
        if excluded[i, m] or is14[i, m]:
            continue
        is14[i, m] = is14[m, i] = True
        if amber:
            term = topology.dihedral_parameters[index][1][0]
            scee[i, m] = scee[m, i] = term.scee if term.scee is not None else AMBER_SCEE
            scnb[i, m] = scnb[m, i] = term.scnb if term.scnb is not None else AMBER_SCNB

    upper = np.triu(np.ones((n, n), dtype=bool), 1)
    distance = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=2)
    np.fill_diagonal(distance, 1.0)
    charges = topology.charges
    qq = coulomb * np.outer(charges, charges) / distance
    ti, tj = kind[:, None], kind[None, :]

    def lennard_jones(depth: FloatArray, minimum: FloatArray) -> FloatArray:
        ratio = (minimum[ti, tj] / distance) ** 6
        return np.asarray(depth[ti, tj] * (ratio**2 - 2.0 * ratio))

    full = upper & ~excluded & ~is14
    near = upper & is14
    energy["lj"] = float(np.sum(lennard_jones(well, rmin)[full]))
    energy["coulomb"] = float(np.sum(qq[full]))
    energy["lj14"] = float(np.sum((lennard_jones(well14, rmin14) / scnb)[near]))
    energy["coulomb14"] = float(np.sum((qq / scee)[near]))
    energy["total"] = float(sum(energy.values()))
    return energy
