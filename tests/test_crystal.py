from __future__ import annotations

import numpy as np
import pytest

from polysacc.build import Face, Faces, Supercell, build_crystal
from polysacc.core.cell import cell_matrix, reciprocal
from polysacc.core.elements import AVOGADRO, atomic_weight
from polysacc.core.geometry import unit
from polysacc.validate import check_residues, closest_contact

CRYSTALS = ["cellulose_Ibeta", "cellulose_Ialpha", "cellulose_II", "cellulose_III_I"]
BULK = Supercell(2, 2, (True, True))


def published_volume(cdef) -> float:
    """Cell volume printed in the source, or the volume of the printed cell."""
    if "cell_volume" in cdef.reference_values:
        return float(cdef.reference_values["cell_volume"].value)
    return float(abs(np.linalg.det(cell_matrix(**cdef.cell.model_dump()))))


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
    assert system.box.volume / 12 == pytest.approx(published_volume(cdef), abs=0.1)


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
    volume_cm3 = published_volume(cdef) * 1e-24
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


# ------------------------------------------------- cellulose II and III_I
def hydrogen_bond_lengths(system, donor_hydrogen, acceptor, residues):
    """Distance from each given hydroxyl hydrogen to the nearest acceptor atom."""
    from polysacc.build.hydroxyl import Environment

    env = Environment(
        system.xyz, system.names, system.resindex, system.box.matrix, system.box.periodic
    )
    targets = env.points[env.names[env.index] == acceptor]
    picked = (system.names == donor_hydrogen) & np.isin(system.resindex, residues)
    return [float(np.linalg.norm(targets - h, axis=1).min()) for h in system.xyz[picked]]


def test_cellulose_iii_reproduces_the_published_cell_and_density(registry):
    """Wada et al. 2004, Table 1: V = 347.7 A^3, crystalline density 1.54 g/cm^3."""
    system = build_crystal(
        "cellulose_III_I", BULK, repeats=2, periodic_chain=True, registry=registry
    )
    reference = registry.crystal("cellulose_III_I").reference_values
    cells = 2 * 2 * 2
    assert system.box.volume / cells == pytest.approx(reference["cell_volume"].value, abs=0.1)
    assert system.density() == pytest.approx(reference["density"].value, abs=0.015)
    assert system.n_chains == 4 and system.n_residues == 16  # one chain per cell
    # hydroxyl hydrogens are the neutron positions; the paper's Table 3 lists
    # O2-H...O6 (H...O 1.642), O3-H...O5 (1.979) and O6-H...O2 (1.706)
    assert system.provenance["modelled_hydroxyl_hydrogens"] == {
        "hydrogen-bond pattern": 0, "steric": 0
    }  # fmt: skip
    everything = np.arange(system.n_residues)
    for hydrogen, acceptor, published in (
        ("HO2", "O6", 1.642),
        ("HO3", "O5", 1.979),
        ("HO6", "O2", 1.706),
    ):
        for length in hydrogen_bond_lengths(system, hydrogen, acceptor, everything):
            assert length == pytest.approx(published, abs=0.05)


def test_cellulose_ii_has_antiparallel_chains(registry):
    system = build_crystal("cellulose_II", Supercell(2, 2), dp=6, registry=registry)
    assert system.n_chains == 8
    direction = []
    for chain in range(system.n_chains):
        residues = np.nonzero(system.res_chain == chain)[0]
        first = system.xyz[(system.resindex == residues[0]) & (system.names == "C1")][0]
        last = system.xyz[(system.resindex == residues[-1]) & (system.names == "C1")][0]
        direction.append(float(np.sign(last[2] - first[2])))
        # every chain is stored from its non-reducing end to its reducing end
        assert "O1" in system.names[system.resindex == residues[-1]]
        assert "HO4" in system.names[system.resindex == residues[0]]
    assert direction == [1.0, -1.0] * 4  # origin chains up, center chains down
    # up and down chains lie side by side: each covers the same stretch of the
    # chain axis to within one cell, and chains inside the block are buried
    low = [system.xyz[system.res_chain[system.resindex] == c][:, 2].min() for c in range(8)]
    high = [system.xyz[system.res_chain[system.resindex] == c][:, 2].max() for c in range(8)]
    assert max(low) - min(low) < 10.4 and max(high) - min(high) < 10.4
    from polysacc.chem.exposure import exposure

    block = build_crystal("cellulose_II", Supercell(3, 3), dp=8, registry=registry)
    inner = np.nonzero(
        (block.res_chain[block.resindex] == 8) & np.isin(block.res_seq[block.resindex], [4, 5])
    )[0]
    assert exposure(block, inner)[0].max() == 0.0
    assert check_residues(system, registry) == []
    contact = closest_contact(system)
    assert contact is not None and contact.distance > 1.5


def test_cellulose_ii_follows_the_published_hydrogen_bonds(registry):
    """Langan et al. 1999, Table 3: the scheme differs between the two chains."""
    system = build_crystal("cellulose_II", BULK, repeats=2, periodic_chain=True, registry=registry)
    assert system.provenance["modelled_hydroxyl_hydrogens"] == {
        "hydrogen-bond pattern": 3 * system.n_residues, "steric": 0
    }  # fmt: skip
    assert system.provenance["sources"] == ["10.1021/bm005612q", "10.1021/ja9916254"]
    chain = system.res_chain
    origin, center = np.nonzero(chain % 2 == 0)[0], np.nonzero(chain % 2 == 1)[0]
    scheme = (
        (origin, "HO2", "O6"), (origin, "HO3", "O5"), (origin, "HO6", "O6"),
        (center, "HO2", "O2"), (center, "HO3", "O5"), (center, "HO6", "O2"),
    )  # fmt: skip
    for residues, hydrogen, acceptor in scheme:
        lengths = hydrogen_bond_lengths(system, hydrogen, acceptor, residues)
        assert len(lengths) == len(residues) and max(lengths) < 2.3


@pytest.mark.parametrize("crystal", ["cellulose_II", "cellulose_III_I"])
def test_new_allomorphs_can_be_cut_and_functionalized(registry, crystal):
    from polysacc.chem import Counterions, Scope, Step, Target, functionalize

    section = Faces((Face((1, 0, 0), 3), Face((0, 1, 0), 3)))
    system = build_crystal(crystal, section, dp=8, registry=registry)
    assert check_residues(system, registry) == []
    assert closest_contact(system).distance > 1.5
    step = Step("sulfate", Target(ds=0.1), Scope(positions=("O6",), location="surface"))
    modified, report = functionalize(
        system, [step], seed=1, registry=registry, counterions=Counterions()
    )
    assert report.degree_of_substitution == pytest.approx(0.1, abs=0.5 / system.n_residues)
    assert report.net_charge == 0 and check_residues(modified, registry) == []
    assert closest_contact(modified).distance >= 1.5


def _ring_normals(system):
    """The unit normal of the pyranose ring plane of every residue."""
    ring = np.isin(system.names, ["C1", "C2", "C3", "C4", "C5", "O5"])
    normals = []
    for residue in range(system.n_residues):
        xyz = system.xyz[ring & (system.resindex == residue)]
        assert len(xyz) == 6
        normals.append(np.linalg.svd(xyz - xyz.mean(axis=0))[2][2])
    return np.array(normals)


@pytest.mark.parametrize(
    ("crystal", "sheet"), [("cellulose_Ibeta", (1, 0, 0)), ("cellulose_Ialpha", (1, 1, 0))]
)
def test_described_sheet_plane_is_the_plane_of_the_rings(registry, crystal, sheet):
    """Nishiyama et al. 2003: the hydrogen-bonded sheets lie along (100) in
    I-beta and along (110) in I-alpha. The definition says so, and the built
    crystal agrees: the rings lie flat in that plane."""
    from polysacc.chem import face_normal

    described = {face.hkl: face for face in registry.crystal(crystal).faces}
    assert "hydrogen-bonded sheets" in described[sheet].note
    assert all(face.sources for face in described.values())
    system = build_crystal(crystal, Supercell(2, 2), dp=4, registry=registry)
    cosine = np.abs(_ring_normals(system) @ face_normal(system, sheet, registry))
    assert np.degrees(np.arccos(cosine)).max() < 10.0
    # no other described face is parallel to the rings
    for hkl in described:
        if hkl != sheet:
            other = np.abs(_ring_normals(system) @ face_normal(system, hkl, registry))
            assert np.degrees(np.arccos(other)).min() > 30.0


def test_described_faces_of_ibeta(registry):
    faces = {face.hkl: face.character for face in registry.crystal("cellulose_Ibeta").faces}
    assert faces == {
        (1, 1, 0): "hydrophilic",
        (1, -1, 0): "hydrophilic",
        (1, 0, 0): "hydrophobic",
        (0, 1, 0): "hydrophilic",
    }
    # nothing is claimed where no source was found
    assert registry.crystal("cellulose_II").faces == []
    assert registry.crystal("cellulose_III_I").faces == []
