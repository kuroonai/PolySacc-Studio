"""Neighbour search that sees periodic images."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray
from scipy.spatial import cKDTree

Array = NDArray[np.float64]


def image_vectors(lattice: Array | None, periodic: tuple[bool, bool, bool]) -> list[Array]:
    """Translation vectors of the 3x3x3 block of images, the zero vector first."""
    vectors = [np.zeros(3)]
    if lattice is None or not any(periodic):
        return vectors
    ranges = [(-1, 0, 1) if p else (0,) for p in periodic]
    for i in ranges[0]:
        for j in ranges[1]:
            for k in ranges[2]:
                if (i, j, k) != (0, 0, 0):
                    vectors.append(np.array([i, j, k], dtype=float) @ lattice)
    return vectors


class Cloud:
    """Atom positions plus the periodic images that lie near the system.

    ``points[k]`` is a position and ``owner[k]`` the index of the atom it
    belongs to. The first ``n`` points are the atoms themselves.
    """

    def __init__(
        self,
        xyz: Array,
        lattice: Array | None = None,
        periodic: tuple[bool, bool, bool] = (False, False, False),
        margin: float = 6.0,
    ) -> None:
        points = [np.asarray(xyz, dtype=float)]
        owner = [np.arange(len(xyz))]
        self.images = image_vectors(lattice, periodic)
        if len(xyz):
            lo, hi = xyz.min(axis=0) - margin, xyz.max(axis=0) + margin
            for vector in self.images[1:]:
                shifted = xyz + vector
                near = np.all((shifted >= lo) & (shifted <= hi), axis=1)
                points.append(shifted[near])
                owner.append(np.nonzero(near)[0])
        self.points: Array = np.vstack(points)
        self.owner: NDArray[np.int64] = np.concatenate(owner)
        self.tree = cKDTree(self.points)

    def near(self, position: Array, radius: float) -> list[int]:
        """Indices into ``points`` within ``radius`` of ``position``."""
        return list(self.tree.query_ball_point(position, radius))


class Grid:
    """A growing set of points with periodic images, for incremental placement."""

    def __init__(self, images: list[Array], cell: float = 5.0) -> None:
        self._images = images
        self._cell = cell
        self._bins: dict[tuple[int, int, int], list[Array]] = {}

    def _key(self, xyz: Array) -> tuple[int, int, int]:
        key = np.floor(np.asarray(xyz) / self._cell).astype(int)
        return int(key[0]), int(key[1]), int(key[2])

    def add(self, xyz: Array) -> None:
        for vector in self._images:
            position = np.asarray(xyz, dtype=float) + vector
            self._bins.setdefault(self._key(position), []).append(position)

    def near(self, xyz: Array, radius: float) -> list[Array]:
        """Stored points within ``radius`` of ``xyz`` (radius up to the cell size)."""
        if radius > self._cell:
            raise ValueError("search radius exceeds the grid cell size")
        ci, cj, ck = self._key(xyz)
        found: list[Array] = []
        for i in (ci - 1, ci, ci + 1):
            for j in (cj - 1, cj, cj + 1):
                for k in (ck - 1, ck, ck + 1):
                    for point in self._bins.get((i, j, k), ()):
                        if float(np.linalg.norm(point - xyz)) <= radius:
                            found.append(point)
        return found
