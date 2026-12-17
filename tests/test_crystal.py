from __future__ import annotations

import numpy as np
import pytest

from polysacc.build import Face, Faces, Supercell, build_crystal
from polysacc.core.cell import cell_matrix, reciprocal
from polysacc.core.elements import AVOGADRO, atomic_weight
from polysacc.core.geometry import unit
from polysacc.validate import check_residues, closest_contact

CRYSTALS = ["cellulose_Ibeta", "cellulose_Ialpha"]
BULK = Supercell(2, 2, (True, True))


def layer_profile(system, registry, crystal, hkl):
    """Number of chains in each layer parallel to the face ``hkl``."""
    cdef = registry.crystal(crystal)
    normal = unit(np.array(hkl, dtype=float) @ reciprocal(cell_matrix(**cdef.cell.model_dump())))
    ring = np.isin(system.names, registry.residue(cdef.asymmetric_unit[0].residue).ring)
    chain = system.res_chain[system.resindex]
    centers = np.array(
        [system.xyz[ring & (chain == c)].mean(axis=0) for c in range(system.n_chains)]
    )
    levels = np.round(centers @ normal / 0.5).astype(int)
    return [int((levels == v).sum()) for v in np.unique(levels)]


@pytest.mark.parametrize("crystal", CRYSTALS)
def test_bulk_crystal_reproduces_the_published_cell(registry, crystal):
    cdef = registry.crystal(crystal)
    system = build_crystal(crystal, BULK, repeats=3, periodic_chain=True, registry=registry)
    a, b, c, alpha, beta, gamma = system.box.parameters
    cell = cdef.cell
    assert (a / 2, b / 2, c / 3) == pytest.approx((cell.a, cell.b, cell.c), abs=1e-9)
    assert (alpha, beta, gamma) == pytest.approx((cell.alpha, cell.beta, cell.gamma), abs=1e-9)
    published_volume = cdef.reference_values["cell_volume"].value
    assert system.box.volume / 12 == pytest.approx(published_volume, abs=0.1)


@pytest.mark.parametrize("crystal", CRYSTALS)
def test_bulk_density_follows_from_cell_and_composition(registry, crystal):
    # Each unit cell holds whole anhydroglucose units, C6H10O5.
    cdef = registry.crystal(crystal)
    system = build_crystal(crystal, BULK, repeats=2, periodic_chain=True, registry=registry)
    per_cell = system.n_residues / 8
    assert per_cell == int(per_cell)
    assert system.formula() == {
        "C": 6 * system.n_residues, "H": 10 * system.n_residues, "O": 5 * system.n_residues
    }  # fmt: skip
    agu = 6 * atomic_weight("C") + 10 * atomic_weight("H") + 5 * atomic_weight("O")
    volume_cm3 = cdef.reference_values["cell_volume"].value * 1e-24
    expected = per_cell * agu / AVOGADRO / volume_cm3
    assert system.density() == pytest.approx(expected, rel=2e-4)


def test_ibeta_density_matches_the_published_value(registry):
    # The CIF density (1.605 g/cm3) is for the formula without hydroxyl hydrogens.
    reference = registry.crystal("cellulose_Ibeta").reference_values[
        "density_without_hydroxyl_hydrogens"
    ]
    system = build_crystal(
        "cellulose_Ibeta", BULK, repeats=2, periodic_chain=True, registry=registry
    )
    hydroxyl_h = np.isin(system.names, ["HO2", "HO3", "HO6"])
    assert system.select(~hydroxyl_h).density() == pytest.approx(reference.value, abs=0.001)
    assert system.density() == pytest.approx(1.636, abs=0.001)


@pytest.mark.parametrize("crystal", CRYSTALS)
def test_periodic_chains_are_bonded_across_the_box(registry, crystal):
    system = build_crystal(crystal, BULK, repeats=2, periodic_chain=True, registry=registry)
    crossing = np.any(system.bond_image != 0, axis=1)
    assert int(crossing.sum()) == system.n_chains
    assert np.all(system.chain_periodic)
    lengths = system.bond_lengths()
    assert lengths.min() > 0.9 and lengths.max() < 1.6
    assert check_residues(system, registry) == []
    contact = closest_contact(system)
    assert contact is None or contact.distance > 1.5


def test_published_hydrogen_bond_pattern_is_used_in_bulk_ibeta(registry):
    system = build_crystal(
        "cellulose_Ibeta", BULK, repeats=2, periodic_chain=True, registry=registry
    )
    modelled = system.provenance["modelled_hydroxyl_hydrogens"]
    assert modelled == {"hydrogen-bond pattern": 3 * system.n_residues, "steric": 0}
    # every modelled hydroxyl hydrogen sits within hydrogen-bond distance of its acceptor
    from polysacc.build.hydroxyl import Environment

    env = Environment(
        system.xyz, system.names, system.resindex, system.box.matrix, system.box.periodic
    )
    for donor_h, acceptor in (("HO3", "O5"), ("HO2", "O6"), ("HO6", "O3")):
        targets = env.points[np.isin(env.names[env.index], [acceptor])]
        for h in system.xyz[system.names == donor_h]:
            assert np.linalg.norm(targets - h, axis=1).min() < 2.3


def test_ialpha_uses_experimental_hydroxyl_hydrogens(registry):
    system = build_crystal(
        "cellulose_Ialpha", BULK, repeats=2, periodic_chain=True, registry=registry
    )
    assert system.provenance["modelled_hydroxyl_hydrogens"] == {
        "hydrogen-bond pattern": 0, "steric": 0
    }  # fmt: skip


def test_finite_crystal_has_capped_ends(registry):
    system = build_crystal("cellulose_Ibeta", Supercell(2, 1), dp=5, registry=registry)
    assert system.box is None
    assert system.n_chains == 4 and system.n_residues == 20
    assert system.formula() == {"C": 4 * 30, "H": 4 * 52, "O": 4 * 26}
    assert not np.any(system.bond_image)
    assert check_residues(system, registry) == []
    for chain in range(4):
        residues = np.nonzero(system.res_chain == chain)[0]
        first = set(system.names[system.resindex == residues[0]])
        last = set(system.names[system.resindex == residues[-1]])
        assert "HO4" in first and {"O1", "HO1"} <= last
    lengths = system.bond_lengths()
    assert lengths.min() > 0.9 and lengths.max() < 1.6


@pytest.mark.parametrize(
    ("faces", "chains", "profile_100"),
    [
        ((((1, 1, 0), 6), ((1, -1, 0), 6)), 36, [1, 2, 3, 4, 5, 6, 5, 4, 3, 2, 1]),
        ((((1, 1, 0), 4), ((1, -1, 0), 5), ((1, 0, 0), 6)), 18, [2, 3, 4, 4, 3, 2]),
        ((((1, 1, 0), 5), ((1, -1, 0), 6), ((1, 0, 0), 6)), 24, [3, 4, 5, 5, 4, 3]),
        ((((1, 0, 0), 6), ((0, 1, 0), 6)), 18, [3, 3, 3, 3, 3, 3]),
    ],
)
def test_cross_sections_bounded_by_faces(registry, faces, chains, profile_100):
    section = Faces(tuple(Face(hkl, n) for hkl, n in faces))
    system = build_crystal("cellulose_Ibeta", section, dp=4, registry=registry)
    assert system.n_chains == chains
    assert layer_profile(system, registry, "cellulose_Ibeta", (1, 0, 0)) == profile_100
    for hkl, n in faces:
        assert len(layer_profile(system, registry, "cellulose_Ibeta", hkl)) == n
    assert check_residues(system, registry) == []
    contact = closest_contact(system)
    assert contact is None or contact.distance > 1.5


def test_parallel_faces_select_the_same_layers(registry):
    one = build_crystal(
        "cellulose_Ibeta", Faces((Face((1, 0, 0), 4), Face((0, 1, 0), 4))), dp=2, registry=registry
    )
    two = build_crystal(
        "cellulose_Ibeta", Faces((Face((2, 0, 0), 4), Face((0, 2, 0), 4))), dp=2, registry=registry
    )
    assert np.array_equal(one.xyz, two.xyz)


def test_faces_with_infinite_chains_get_a_padded_box(registry):
    section = Faces((Face((1, 0, 0), 3), Face((0, 1, 0), 3)))
    system = build_crystal(
        "cellulose_Ialpha", section, repeats=2, periodic_chain=True, padding=8.0, registry=registry
    )
    assert system.box.periodic == (False, False, True)
    assert int(np.any(system.bond_image != 0, axis=1).sum()) == system.n_chains == 9
    assert system.bond_lengths().max() < 1.6
    assert np.linalg.norm(system.box.matrix[2]) == pytest.approx(2 * 10.4)


def test_slab_periodic_in_one_lateral_direction(registry):
    system = build_crystal(
        "cellulose_Ibeta",
        Supercell(3, 2, (False, True)),
        repeats=2,
        periodic_chain=True,
        padding=12.0,
        registry=registry,
    )
    a, b, _, _, _, gamma = system.box.parameters
    assert system.box.periodic == (False, True, True)
    assert a == pytest.approx(3 * 7.784 + 24.0) and b == pytest.approx(2 * 8.201)
    assert gamma == pytest.approx(96.55)


def test_build_is_deterministic(registry):
    section = Faces((Face((1, 1, 0), 3), Face((1, -1, 0), 3)))
    one = build_crystal("cellulose_Ibeta", section, dp=6, registry=registry)
    two = build_crystal("cellulose_Ibeta", section, dp=6, registry=registry)
    assert np.array_equal(one.xyz, two.xyz) and np.array_equal(one.bonds, two.bonds)
    assert one.provenance == two.provenance
    assert "10.1021/ja0257319" in one.provenance["sources"]


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"cross_section": BULK}, "exactly one"),
        ({"cross_section": BULK, "dp": 4, "repeats": 2}, "exactly one"),
        ({"cross_section": BULK, "dp": 4, "periodic_chain": True}, "repeats, not dp"),
        ({"cross_section": Supercell(0, 1), "dp": 4}, "at least one cell"),
        ({"cross_section": Faces((Face((1, 1, 0), 3),)), "dp": 4}, "at least two faces"),
        ({"cross_section": Faces((Face((1, 0, 0), 3), Face((2, 0, 0), 3))), "dp": 4}, "parallel"),
        ({"cross_section": Faces((Face((1, 0, 1), 3), Face((0, 1, 0), 3))), "dp": 4}, "l = 0"),
        ({"cross_section": Faces((Face((1, 0, 0), 0), Face((0, 1, 0), 3))), "dp": 4}, "at least 1"),
    ],
)
def test_bad_input(registry, kwargs, message):
    with pytest.raises(ValueError, match=message):
        build_crystal("cellulose_Ibeta", registry=registry, **kwargs)
