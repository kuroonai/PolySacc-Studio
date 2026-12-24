from __future__ import annotations

import numpy as np
import pytest

from polysacc.core import Box, SystemBuilder, combine
from polysacc.core.cell import cell_matrix


def water_pair(box=None):
    b = SystemBuilder()
    chain = b.add_chain("A")
    for seq, x in enumerate((0.0, 3.0), start=1):
        res = b.add_residue("water", "HOH", chain, seq)
        o = b.add_atom("O", "O", (x, 0, 0), res)
        h1 = b.add_atom("H1", "H", (x + 0.96, 0, 0), res)
        h2 = b.add_atom("H2", "H", (x - 0.24, 0.93, 0), res)
        b.add_bond(o, h1)
        b.add_bond(o, h2)
    return b.build(box=box)


def test_builder_counts_and_mass():
    system = water_pair()
    assert (system.n_atoms, system.n_residues, system.n_chains, system.n_bonds) == (6, 2, 1, 4)
    assert system.formula() == {"H": 4, "O": 2}
    assert system.mass() == pytest.approx(2 * (15.999 + 2 * 1.008))
    assert np.all(np.isnan(system.charges))
    assert np.allclose(system.bond_lengths(), 0.96, atol=0.01)


def test_select_renumbers_everything():
    system = water_pair()
    kept = system.select(system.resindex == 1)
    kept.validate()
    assert (kept.n_atoms, kept.n_residues, kept.n_bonds) == (3, 1, 2)
    assert kept.bonds.max() == 2
    assert kept.res_seq.tolist() == [2]
    hydrogens_gone = system.select(system.elements == "O")
    assert hydrogens_gone.n_bonds == 0 and hydrogens_gone.n_residues == 2


def test_density_needs_full_periodic_box():
    system = water_pair()
    with pytest.raises(ValueError):
        system.density()
    boxed = water_pair(Box(cell_matrix(10, 10, 10, 90, 90, 90)))
    expected = 2 * 18.015 / 6.02214076e23 / 1e-21
    assert boxed.density() == pytest.approx(expected, rel=1e-6)


def test_box_must_be_lower_triangular():
    with pytest.raises(ValueError):
        Box(np.array([[10.0, 1.0, 0], [0, 10.0, 0], [0, 0, 10.0]]))
    with pytest.raises(ValueError):
        Box(np.zeros((3, 3)))


def test_periodic_bond_uses_the_image():
    b = SystemBuilder()
    chain = b.add_chain("A", periodic=True)
    res = b.add_residue("x", "X", chain, 1)
    first = b.add_atom("C1", "C", (0.5, 0, 0), res)
    last = b.add_atom("C2", "C", (9.0, 0, 0), res)
    b.add_bond(last, first, (1, 0, 0))
    system = b.build(box=Box(cell_matrix(10, 10, 10, 90, 90, 90)))
    assert system.bond_lengths()[0] == pytest.approx(1.5)


def test_validation_catches_broken_systems():
    b = SystemBuilder()
    chain = b.add_chain("A")
    res = b.add_residue("x", "X", chain, 1)
    b.add_atom("C1", "C", (0, 0, 0), res)
    b.add_atom("C1", "C", (1, 0, 0), res)
    with pytest.raises(ValueError, match="duplicate atom names"):
        b.build()

    b = SystemBuilder()
    chain = b.add_chain("A")
    res = b.add_residue("x", "X", chain, 1)
    i = b.add_atom("C1", "C", (0, 0, 0), res)
    j = b.add_atom("C2", "C", (1, 0, 0), res)
    b.add_bond(i, j, (1, 0, 0))
    with pytest.raises(ValueError, match="no box"):
        b.build()

    system = water_pair()
    system.xyz[0, 0] = np.nan
    with pytest.raises(ValueError, match="NaN"):
        system.validate()


def test_combine_keeps_each_part_whole():
    first, second = water_pair(), water_pair()
    second.xyz[:] += (0.0, 0.0, 10.0)
    second.charges[:] = 0.5
    box = Box(np.diag([20.0, 20.0, 20.0]))
    both = combine([first, second], ["a", "b"], box)
    both.validate()
    assert (both.n_atoms, both.n_residues, both.n_chains, both.n_bonds) == (12, 4, 2, 8)
    assert both.box is box
    assert np.all(both.bonds[4:] >= 6)
    assert np.allclose(both.bond_lengths(), 0.96, atol=0.01)
    assert np.all(np.isnan(both.charges[:6])) and np.all(both.charges[6:] == 0.5)
    assert both.res_chain.tolist() == [0, 0, 1, 1]
    assert both.provenance["components"] == [
        {"name": "a", "atoms": [0, 6], "residues": [0, 2], "chains": [0, 1]},
        {"name": "b", "atoms": [6, 12], "residues": [2, 4], "chains": [1, 2]},
    ]
    with pytest.raises(ValueError, match="one label"):
        combine([first], ["a", "b"])
