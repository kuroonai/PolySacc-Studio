"""Small geometry helpers shared by the builders."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

Array = NDArray[np.float64]


def unit(v: Array) -> Array:
    """Return ``v`` scaled to unit length."""
    norm = float(np.linalg.norm(v))
    if norm < 1e-12:
        raise ValueError("cannot normalise a zero-length vector")
    return np.asarray(np.asarray(v, dtype=float) / norm, dtype=np.float64)


def angle(p0: Array, p1: Array, p2: Array) -> float:
    """Angle p0-p1-p2 in degrees."""
    u, v = unit(np.subtract(p0, p1)), unit(np.subtract(p2, p1))
    return float(np.degrees(np.arccos(np.clip(np.dot(u, v), -1.0, 1.0))))


def dihedral(p0: Array, p1: Array, p2: Array, p3: Array) -> float:
    """Dihedral p0-p1-p2-p3 in degrees, IUPAC sign convention, in (-180, 180]."""
    b0 = np.subtract(p0, p1)
    b1 = unit(np.subtract(p2, p1))
    b2 = np.subtract(p3, p2)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = float(np.dot(v, w))
    y = float(np.dot(np.cross(b1, v), w))
    return float(np.degrees(np.arctan2(y, x)))


def place_atom(
    a: Array, b: Array, c: Array, distance: float, angle_deg: float, torsion_deg: float
) -> Array:
    """Position of atom d given three placed atoms and internal coordinates.

    ``|c-d| = distance``, angle b-c-d = ``angle_deg``, dihedral a-b-c-d =
    ``torsion_deg``.
    """
    a, b, c = (np.asarray(p, dtype=float) for p in (a, b, c))
    theta, phi = np.radians(angle_deg), np.radians(torsion_deg)
    bc = unit(c - b)
    n = unit(np.cross(b - a, bc))
    m = np.cross(n, bc)
    local = np.array(
        [
            -distance * np.cos(theta),
            distance * np.sin(theta) * np.cos(phi),
            distance * np.sin(theta) * np.sin(phi),
        ]
    )
    return np.asarray(c + local[0] * bc + local[1] * m + local[2] * n, dtype=float)


def kabsch(mobile: Array, target: Array) -> tuple[Array, Array]:
    """Best rigid superposition of ``mobile`` onto ``target``.

    Returns ``(rotation, translation)`` so that ``mobile @ rotation.T +
    translation`` approximates ``target``. Reflections are excluded.
    """
    p = np.asarray(mobile, dtype=float)
    q = np.asarray(target, dtype=float)
    pc, qc = p.mean(axis=0), q.mean(axis=0)
    h = (p - pc).T @ (q - qc)
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    return rot, qc - rot @ pc
