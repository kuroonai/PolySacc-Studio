from __future__ import annotations

import numpy as np
import pytest
from hypothesis import given
from hypothesis import strategies as st

from polysacc.core.geometry import angle, dihedral, kabsch, place_atom, unit


@given(
    st.floats(min_value=0.8, max_value=2.0),
    st.floats(min_value=60.0, max_value=170.0),
    st.floats(min_value=-179.0, max_value=179.0),
)
def test_place_atom_reproduces_internal_coordinates(distance, bend, torsion):
    a = np.array([0.3, 1.2, -0.4])
    b = np.array([1.1, 0.2, 0.5])
    c = np.array([2.4, 0.9, 0.1])
    d = place_atom(a, b, c, distance, bend, torsion)
    assert np.linalg.norm(d - c) == pytest.approx(distance)
    assert angle(b, c, d) == pytest.approx(bend, abs=1e-6)
    assert dihedral(a, b, c, d) == pytest.approx(torsion, abs=1e-6)


def test_dihedral_sign_convention():
    # looking along b->c, d is clockwise from a: positive torsion
    a, b, c = np.array([1.0, 0, 0]), np.zeros(3), np.array([0, 0, 1.0])
    assert dihedral(a, b, c, np.array([0, 1.0, 1.0])) == pytest.approx(90.0)
    assert dihedral(a, b, c, np.array([0, -1.0, 1.0])) == pytest.approx(-90.0)


def test_kabsch_recovers_rigid_motion():
    rng = np.random.default_rng(7)
    points = rng.normal(size=(6, 3))
    axis = unit(np.array([1.0, 2.0, 3.0]))
    theta = 0.7
    k = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    rotation = np.eye(3) + np.sin(theta) * k + (1 - np.cos(theta)) * (k @ k)
    moved = points @ rotation.T + np.array([3.0, -1.0, 2.0])
    rot, trans = kabsch(points, moved)
    assert np.allclose(points @ rot.T + trans, moved, atol=1e-10)
    assert np.linalg.det(rot) == pytest.approx(1.0)


def test_unit_rejects_zero():
    with pytest.raises(ValueError):
        unit(np.zeros(3))


def test_place_atoms_matches_place_atom():
    from polysacc.core.geometry import place_atoms

    a, b, c = np.array([0.3, 1.0, 0.0]), np.array([0.0, 0.0, 0.2]), np.array([1.4, 0.1, 0.0])
    torsions = np.array([-170.0, -60.0, 0.0, 35.5, 180.0])
    many = place_atoms(a, b, c, 1.43, 112.0, torsions)
    for row, torsion in zip(many, torsions):
        assert np.allclose(row, place_atom(a, b, c, 1.43, 112.0, float(torsion)))
    # references may differ per placement
    moved = place_atoms(a, b, many, 1.1, 109.5, torsions)
    for row, ref, torsion in zip(moved, many, torsions):
        assert np.allclose(row, place_atom(a, b, ref, 1.1, 109.5, float(torsion)))
