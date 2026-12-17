from __future__ import annotations

import numpy as np
import pytest
from hypothesis import given
from hypothesis import strategies as st

from polysacc.core.cell import (
    cart_to_frac,
    cell_matrix,
    cell_parameters,
    cell_volume,
    frac_to_cart,
    parse_symmetry_operation,
    reciprocal,
)

lengths = st.floats(min_value=2.0, max_value=50.0)
angles = st.floats(min_value=70.0, max_value=110.0)


@given(lengths, lengths, lengths, angles, angles, angles)
def test_parameters_round_trip(a, b, c, alpha, beta, gamma):
    matrix = cell_matrix(a, b, c, alpha, beta, gamma)
    assert np.allclose(cell_parameters(matrix), (a, b, c, alpha, beta, gamma), atol=1e-8)
    assert matrix[0, 1] == 0 and matrix[0, 2] == 0 and matrix[1, 2] == 0
    assert matrix[2, 2] > 0


def test_orthorhombic_volume():
    assert cell_volume(cell_matrix(2, 3, 4, 90, 90, 90)) == pytest.approx(24.0)


def test_reciprocal_is_dual():
    matrix = cell_matrix(6.717, 5.962, 10.4, 118.08, 114.8, 80.37)
    assert np.allclose(matrix @ reciprocal(matrix).T, np.eye(3), atol=1e-12)


def test_fractional_round_trip():
    matrix = cell_matrix(7.784, 8.201, 10.38, 90, 90, 96.55)
    frac = np.array([[0.1, 0.2, 0.3], [-0.4, 1.5, 0.0]])
    assert np.allclose(cart_to_frac(frac_to_cart(frac, matrix), matrix), frac)


@pytest.mark.parametrize(
    ("text", "rotation", "translation"),
    [
        ("x, y, z", np.eye(3), [0, 0, 0]),
        ("-x, -y, z+1/2", np.diag([-1.0, -1.0, 1.0]), [0, 0, 0.5]),
        ("1/2-x, y+0.25, -z", np.diag([-1.0, 1.0, -1.0]), [0.5, 0.25, 0]),
        ("x-y, x, z+1/3", [[1, -1, 0], [1, 0, 0], [0, 0, 1]], [0, 0, 1 / 3]),
    ],
)
def test_symmetry_operations(text, rotation, translation):
    rot, trans = parse_symmetry_operation(text)
    assert np.allclose(rot, rotation)
    assert np.allclose(trans, translation)


@pytest.mark.parametrize("text", ["x, y", "x, y, q", "x, , z", "x, y, z+"])
def test_bad_symmetry_operations(text):
    with pytest.raises(ValueError):
        parse_symmetry_operation(text)


def test_impossible_cell():
    with pytest.raises(ValueError):
        cell_matrix(5, 5, 5, 150, 150, 150)
