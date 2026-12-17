"""Placement of hydroxyl hydrogens that have no experimental coordinates.

The hydrogen lies on a cone around the C-O bond fixed by the O-H length and
the C-O-H angle of the residue definition. Its position on the cone is chosen
either to point at a named hydrogen-bond acceptor (when the crystal definition
gives a published pattern) or, failing that, to stay as far as possible from
all other atoms, including hydroxyl hydrogens placed before it. Hydrogens that
follow the published pattern are placed first. These positions are modelled,
not measured.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray
from scipy.spatial import cKDTree

from polysacc.core.geometry import unit

Array = NDArray[np.float64]

N_ROTAMERS = 36
ACCEPTOR_CUTOFF = 3.5  # angstrom, donor O to acceptor distance
STERIC_CUTOFF = 4.0  # angstrom


def cone_positions(carbon: Array, oxygen: Array, bond_length: float, angle_deg: float) -> Array:
    """Candidate hydrogen positions, evenly spaced around the C-O axis."""
    axis = unit(oxygen - carbon)
    helper = np.array([1.0, 0.0, 0.0]) if abs(axis[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = unit(np.cross(axis, helper))
    v = np.cross(axis, u)
    theta = np.radians(angle_deg)
    along = -bond_length * np.cos(theta)
    radial = bond_length * np.sin(theta)
    turns = 2.0 * np.pi * np.arange(N_ROTAMERS) / N_ROTAMERS
    ring = np.cos(turns)[:, None] * u + np.sin(turns)[:, None] * v
    return np.asarray(oxygen + along * axis + radial * ring, dtype=float)


class Environment:
    """Known atom positions, with periodic images, for neighbour queries."""

    def __init__(
        self,
        xyz: Array,
        names: NDArray[np.str_],
        residue: NDArray[np.int64],
        lattice: Array | None = None,
        periodic: tuple[bool, bool, bool] = (False, False, False),
    ) -> None:
        points, index = [xyz], [np.arange(len(xyz))]
        if lattice is not None and any(periodic):
            lo = xyz.min(axis=0) - STERIC_CUTOFF
            hi = xyz.max(axis=0) + STERIC_CUTOFF
            ranges = [(-1, 0, 1) if p else (0,) for p in periodic]
            for i in ranges[0]:
                for j in ranges[1]:
                    for k in ranges[2]:
                        if (i, j, k) == (0, 0, 0):
                            continue
                        shifted = xyz + np.array([i, j, k], dtype=float) @ lattice
                        near = np.all((shifted >= lo) & (shifted <= hi), axis=1)
                        points.append(shifted[near])
                        index.append(np.nonzero(near)[0])
        self.points = np.vstack(points)
        self.index = np.concatenate(index)
        self.names = names
        self.residue = residue
        self.tree = cKDTree(self.points)
        self._images = [np.zeros(3)]
        if lattice is not None and any(periodic):
            ranges = [(-1, 0, 1) if p else (0,) for p in periodic]
            self._images = [
                np.array([i, j, k], dtype=float) @ lattice
                for i in ranges[0]
                for j in ranges[1]
                for k in ranges[2]
            ]
        self._placed: dict[tuple[int, int, int], list[Array]] = {}

    def _cell(self, xyz: Array) -> tuple[int, int, int]:
        key = np.floor(xyz / (STERIC_CUTOFF + 1.0)).astype(int)
        return int(key[0]), int(key[1]), int(key[2])

    def register(self, hydrogen: Array) -> None:
        """Make a placed hydrogen visible to later steric placements."""
        for image in self._images:
            position = hydrogen + image
            self._placed.setdefault(self._cell(position), []).append(position)

    def _placed_near(self, xyz: Array) -> list[Array]:
        ci, cj, ck = self._cell(xyz)
        found: list[Array] = []
        for i in (ci - 1, ci, ci + 1):
            for j in (cj - 1, cj, cj + 1):
                for k in (ck - 1, ck, ck + 1):
                    found.extend(self._placed.get((i, j, k), ()))
        return found

    def acceptor(self, oxygen: int, acceptor_name: str) -> Array | None:
        """Position of the nearest atom called ``acceptor_name`` in another residue."""
        o_xyz = self.points[oxygen]
        best: tuple[float, int] | None = None
        for hit in self.tree.query_ball_point(o_xyz, ACCEPTOR_CUTOFF):
            atom = int(self.index[hit])
            if self.names[atom] != acceptor_name or self.residue[atom] == self.residue[oxygen]:
                continue
            dist = float(np.linalg.norm(self.points[hit] - o_xyz))
            if best is None or dist < best[0] - 1e-9:
                best = (dist, hit)
        return None if best is None else np.asarray(self.points[best[1]], dtype=float)

    def place(
        self,
        carbon: int,
        oxygen: int,
        bond_length: float,
        angle_deg: float,
        target: Array | None,
    ) -> Array:
        """Hydrogen position: towards ``target`` if given, else least crowded."""
        o_xyz = self.points[oxygen]
        candidates = cone_positions(self.points[carbon], o_xyz, bond_length, angle_deg)
        if target is not None:
            gaps = np.linalg.norm(candidates - target, axis=1)
            return np.asarray(candidates[int(np.argmin(np.round(gaps, 6)))], dtype=float)
        hits = [
            h
            for h in self.tree.query_ball_point(o_xyz, STERIC_CUTOFF + bond_length)
            if int(self.index[h]) != oxygen
        ]
        others = [self.points[hits]] if hits else []
        placed = self._placed_near(o_xyz)
        if placed:
            others.append(np.array(placed))
        if not others:
            return np.asarray(candidates[0], dtype=float)
        crowd = np.vstack(others)
        gaps = np.linalg.norm(candidates[:, None, :] - crowd[None, :, :], axis=2).min(axis=1)
        return np.asarray(candidates[int(np.argmax(np.round(gaps, 6)))], dtype=float)
