"""Unit-cell mathematics.

Convention used everywhere in PolySacc: lattice vectors are the *rows* of a
3x3 matrix, with a along +x, b in the xy plane, and c with positive z. This is
the lower-triangular form GROMACS and LAMMPS require. Lengths are in angstrom
and angles in degrees.
"""

from __future__ import annotations

import re
from fractions import Fraction

import numpy as np
from numpy.typing import NDArray

Array = NDArray[np.float64]


def cell_matrix(a: float, b: float, c: float, alpha: float, beta: float, gamma: float) -> Array:
    """Build the lattice matrix (rows a, b, c) from cell parameters."""
    al, be, ga = np.radians([alpha, beta, gamma])
    cx = c * np.cos(be)
    cy = c * (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)
    cz2 = c * c - cx * cx - cy * cy
    if cz2 <= 0:
        raise ValueError("cell angles do not describe a valid unit cell")
    m = np.array(
        [
            [a, 0.0, 0.0],
            [b * np.cos(ga), b * np.sin(ga), 0.0],
            [cx, cy, np.sqrt(cz2)],
        ]
    )
    m[np.abs(m) < 1e-12] = 0.0
    return m


def cell_parameters(matrix: Array) -> tuple[float, float, float, float, float, float]:
    """Return (a, b, c, alpha, beta, gamma) for a lattice matrix."""
    va, vb, vc = np.asarray(matrix, dtype=float)
    a, b, c = (float(np.linalg.norm(v)) for v in (va, vb, vc))

    def ang(u: Array, v: Array) -> float:
        cosine = float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v)))
        return float(np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0))))

    return a, b, c, ang(vb, vc), ang(va, vc), ang(va, vb)


def cell_volume(matrix: Array) -> float:
    """Volume of the cell in cubic angstrom."""
    return float(abs(np.linalg.det(np.asarray(matrix, dtype=float))))


def reciprocal(matrix: Array) -> Array:
    """Reciprocal lattice vectors as rows (a*, b*, c*), without the 2*pi factor."""
    return np.linalg.inv(np.asarray(matrix, dtype=float)).T


def frac_to_cart(frac: Array, matrix: Array) -> Array:
    """Convert fractional coordinates (n, 3) to Cartesian."""
    out: Array = np.asarray(frac, dtype=float) @ np.asarray(matrix, dtype=float)
    return out


def cart_to_frac(cart: Array, matrix: Array) -> Array:
    """Convert Cartesian coordinates (n, 3) to fractional."""
    out: Array = np.asarray(cart, dtype=float) @ np.linalg.inv(np.asarray(matrix, dtype=float))
    return out


_TERM = re.compile(r"([+-]?)\s*(\d+(?:\.\d+)?(?:/\d+)?)?\s*\*?\s*([xyz])?", re.IGNORECASE)


def parse_symmetry_operation(text: str) -> tuple[Array, Array]:
    """Parse a CIF-style operation such as ``"-x, -y, z+1/2"``.

    Returns ``(rotation, translation)`` so that ``new = rotation @ old +
    translation`` in fractional coordinates.
    """
    parts = [p.strip() for p in text.split(",")]
    if len(parts) != 3:
        raise ValueError(f"symmetry operation needs three components: {text!r}")
    rot = np.zeros((3, 3))
    trans = np.zeros(3)
    for row, part in enumerate(parts):
        compact = part.replace(" ", "")
        if not compact:
            raise ValueError(f"empty component in symmetry operation {text!r}")
        pos = 0
        while pos < len(compact):
            match = _TERM.match(compact, pos)
            if match is None or match.end() == pos:
                raise ValueError(f"cannot parse symmetry operation {text!r}")
            sign = -1.0 if match.group(1) == "-" else 1.0
            number, axis = match.group(2), match.group(3)
            value = float(Fraction(number)) if number else 1.0
            if axis:
                rot[row, "xyz".index(axis.lower())] += sign * value
            elif number:
                trans[row] += sign * value
            else:
                raise ValueError(f"cannot parse symmetry operation {text!r}")
            pos = match.end()
    return rot, trans
