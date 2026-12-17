"""Reference single-point energy of a finite structure in vacuum.

A plain NumPy evaluation of the force-field energy with no cut-off, used to
check exported files: an MD engine that reads our files must reproduce these
numbers. It is the CPU reference, written for clarity, and computes every
atom pair, so it is meant for small structures.

Energies are in kcal/mol. The functional forms are those of the force-field
families (see :mod:`polysacc.core.topology`).
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from polysacc.core.system import System
from polysacc.core.topology import ImproperParameter, Topology

FloatArray = NDArray[np.float64]

# e^2 / (4 pi eps0) in kcal A / mol, from the CODATA 2018 constants
# (the value GROMACS and OpenMM use, 138.935458 kJ nm / mol). CHARMM uses
# 332.0716 and AMBER 332.0522; pass the engine's value to compare closely.
COULOMB = 138.935458 / 4.184 * 10.0
AMBER_SCEE = 1.2
AMBER_SCNB = 2.0


def _angle(xyz: FloatArray, table: NDArray[np.int64]) -> FloatArray:
    u = xyz[table[:, 0]] - xyz[table[:, 1]]
    v = xyz[table[:, 2]] - xyz[table[:, 1]]
    cos = np.einsum("ij,ij->i", u, v) / np.linalg.norm(u, axis=1) / np.linalg.norm(v, axis=1)
    return np.asarray(np.arccos(np.clip(cos, -1.0, 1.0)), dtype=float)


def _dihedral(xyz: FloatArray, table: NDArray[np.int64]) -> FloatArray:
    b1 = xyz[table[:, 1]] - xyz[table[:, 0]]
    b2 = xyz[table[:, 2]] - xyz[table[:, 1]]
    b3 = xyz[table[:, 3]] - xyz[table[:, 2]]
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    m = np.cross(n1, b2 / np.linalg.norm(b2, axis=1)[:, None])
    return np.asarray(
        np.arctan2(np.einsum("ij,ij->i", m, n2), np.einsum("ij,ij->i", n1, n2)), dtype=float
    )


def single_point_energy(
    system: System, topology: Topology, coulomb: float = COULOMB
) -> dict[str, float]:
    """Energy terms of a non-periodic structure, in kcal/mol.

    Keys: bond, angle, urey_bradley, dihedral, improper, lj, coulomb (both
    without the 1-4 pairs), lj14, coulomb14, and total.
    """
    if system.box is not None or (system.n_bonds and np.any(system.bond_image != 0)):
        raise ValueError("the reference energy is for non-periodic structures only")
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
        r = np.linalg.norm(xyz[bonds[:, 0]] - xyz[bonds[:, 1]], axis=1)
        k, b0 = np.array([q.k for q in p]), np.array([q.b0 for q in p])
        energy["bond"] = float(np.sum(k * (r - b0) ** 2))

    angles = topology.angles
    if len(angles):
        found = [topology.angle_parameters[i][1] for i in topology.angle_index.tolist()]
        theta = _angle(xyz, angles)
        k = np.array([q.k for q in found])
        theta0 = np.radians([q.theta0 for q in found])
        energy["angle"] = float(np.sum(k * (theta - theta0) ** 2))
        k_ub, s0 = np.array([q.k_ub for q in found]), np.array([q.s0 for q in found])
        s = np.linalg.norm(xyz[angles[:, 0]] - xyz[angles[:, 2]], axis=1)
        energy["urey_bradley"] = float(np.sum(k_ub * (s - s0) ** 2))

    dihedrals = topology.dihedrals
    if len(dihedrals):
        phi = _dihedral(xyz, dihedrals)
        total = 0.0
        for row, index in enumerate(topology.dihedral_index.tolist()):
            for term in topology.dihedral_parameters[index][1]:
                total += term.k * (1.0 + np.cos(term.n * phi[row] - np.radians(term.delta)))
        energy["dihedral"] = float(total)

    impropers = topology.impropers
    if len(impropers):
        psi = _dihedral(xyz, impropers)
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
        [r if (r := topology.nonbonded[t].rmin_half_14) is not None else half[number[t]]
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
