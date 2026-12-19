from __future__ import annotations

import numpy as np
import pytest

from polysacc.build import Face, Faces, Supercell, build_crystal, slab
from polysacc.chem import Scope, Step, Target, face_normal, functionalize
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


ROD = Faces((Face((1, 1, 0), 3), Face((1, -1, 0), 3)))


def _internal(system):
    """Bond lengths with images, and the distances between the first atoms."""
    lengths = np.linalg.norm(system.bond_vectors(), axis=1)
    first = system.xyz[:40]
    return lengths, np.linalg.norm(first[:, None, :] - first[None, :, :], axis=2)


@pytest.mark.parametrize("up", [(1, 1, 0), (1, -1, 0), (1, 0, 0), (0, 1, 0), (-1, -1, 0)])
def test_a_chosen_face_looks_along_z(registry, up):
    """The crystal is turned as a rigid body: the face normal becomes +z and
    the chain axis x; nothing inside the crystal changes."""
    plain = build_crystal("cellulose_Ibeta", ROD, dp=6, registry=registry)
    turned = build_crystal("cellulose_Ibeta", ROD, dp=6, up=up, registry=registry)
    assert turned.box is None and turned.n_atoms == plain.n_atoms
    assert np.array_equal(turned.names, plain.names)
    for ours, theirs in zip(_internal(turned), _internal(plain)):
        assert np.allclose(ours, theirs, atol=1e-4)
    assert np.allclose(face_normal(turned, up, registry), [0.0, 0.0, 1.0], atol=1e-9)
    opposite = tuple(-v for v in up)
    assert np.allclose(face_normal(turned, opposite, registry), [0.0, 0.0, -1.0], atol=1e-9)
    assert turned.provenance["orientation"]["up"] == list(up)
    # the chains run along x: C1 to C4 of every residue lies along it
    c1, c4 = turned.xyz[turned.names == "C1"], turned.xyz[turned.names == "C4"]
    assert np.all(np.abs((c4 - c1)[:, 0]) > 2.5)
    # the longest extent of a chain of six residues is along x
    extent = np.ptp(turned.xyz, axis=0)
    assert extent[0] == pytest.approx(np.ptp(plain.xyz[:, 2]), abs=0.3)
    # the residues that carry the face are those at the top
    step = Step("sulfate", Target(fraction=1.0), Scope(positions=("O6",), faces=(up,)))
    modified, report = functionalize(turned, [step], seed=1, registry=registry)
    sulfur = modified.xyz[modified.elements == "S"]
    assert report.substituents > 0 and sulfur[:, 2].min() > turned.xyz[:, 2].max() - 3.0


def test_proportional_indices_are_the_same_face(registry):
    first = build_crystal("cellulose_Ibeta", ROD, dp=4, up=(1, 0, 0), registry=registry)
    second = build_crystal("cellulose_Ibeta", ROD, dp=4, up=(2, 0, 0), registry=registry)
    assert np.allclose(first.xyz, second.xyz)
    assert second.provenance["orientation"]["up"] == [1, 0, 0]


def test_infinite_chains_turned_keep_their_bonds_across_the_box(registry):
    plain = build_crystal(
        "cellulose_Ibeta", ROD, repeats=3, periodic_chain=True, padding=8.0, registry=registry
    )
    turned = build_crystal(
        "cellulose_Ibeta", ROD, repeats=3, periodic_chain=True, padding=8.0, up=(1, 1, 0),
        registry=registry,
    )  # fmt: skip
    assert turned.box.periodic == (True, False, False)
    assert turned.box.matrix[0, 0] == pytest.approx(plain.box.matrix[2, 2])
    assert np.allclose(turned.box.matrix, np.diag(np.diag(turned.box.matrix)))
    assert np.allclose(
        np.sort(np.linalg.norm(turned.bond_vectors(), axis=1)),
        np.sort(np.linalg.norm(plain.bond_vectors(), axis=1)),
        atol=1e-4,
    )
    crossing = turned.bond_image[np.any(turned.bond_image != 0, axis=1)]
    assert len(crossing) == turned.n_chains and np.all(crossing[:, 1:] == 0)
    # 8 A of empty space on each open side, measured before the hydroxyl
    # hydrogens are placed
    low, high = turned.xyz.min(axis=0), turned.xyz.max(axis=0)
    for axis in (1, 2):
        assert low[axis] == pytest.approx(8.0, abs=1.0)
        assert turned.box.matrix[axis, axis] - high[axis] == pytest.approx(8.0, abs=1.0)
    assert closest_contact(turned).distance == pytest.approx(closest_contact(plain).distance)


@pytest.mark.parametrize("crystal", ["cellulose_Ibeta", "cellulose_Ialpha", "cellulose_II"])
@pytest.mark.parametrize("hkl", [(1, 1, 0), (1, -1, 0), (1, 0, 0), (0, 1, 0)])
def test_slab_of_any_face_is_the_same_crystal(registry, crystal, hkl):
    """A slab is periodic along the chains and along its surface, with the
    face at right angles to z; inside, it is the published crystal."""
    cdef = registry.crystal(crystal)
    cell = cell_matrix(**cdef.cell.model_dump())
    system = build_crystal(
        crystal, slab(hkl, 3, 4), repeats=2, periodic_chain=True, padding=12.0, up=hkl,
        registry=registry,
    )  # fmt: skip
    box = system.box.matrix
    assert system.box.periodic == (True, True, False)
    assert np.allclose(face_normal(system, hkl, registry), [0.0, 0.0, 1.0], atol=1e-9)
    assert box[0, 0] == pytest.approx(2 * np.linalg.norm(cell[2])) and box[2, 2] > 24.0
    assert box[0, 1] == box[0, 2] == box[1, 2] == box[2, 0] == box[2, 1] == 0.0
    assert abs(box[1, 0]) <= box[0, 0] / 2 + 1e-9
    # the area of the surface cell times the plane spacing is the cell volume
    spacing = 1.0 / np.linalg.norm(np.array(hkl, dtype=float) @ reciprocal(cell))
    area = box[0, 0] * box[1, 1]
    assert area * spacing == pytest.approx(2 * 3 * abs(np.linalg.det(cell)), rel=1e-9)
    # 3 x 4 cells of the same chains as the unit cell, each complete
    chains_per_cell = build_crystal(crystal, Supercell(1, 1), dp=2, registry=registry).n_chains
    assert system.n_chains == 3 * 4 * chains_per_cell
    assert check_residues(system, registry) == []
    assert closest_contact(system).distance > 1.5
    lengths = np.linalg.norm(system.bond_vectors(), axis=1)
    assert lengths.max() < 1.7
    # every chain lies inside the box along the surface
    fractional = system.xyz @ np.linalg.inv(box)
    chain = system.res_chain[system.resindex]
    for c in range(system.n_chains):
        middle = fractional[chain == c].mean(axis=0)
        assert -0.02 < middle[0] < 1.02 and -0.02 < middle[1] < 1.02
    # 12 A of empty space above and below
    assert system.xyz[:, 2].min() == pytest.approx(12.0, abs=1.0)
    assert box[2, 2] - system.xyz[:, 2].max() == pytest.approx(12.0, abs=1.0)


def test_slab_has_the_density_of_the_crystal(registry):
    """Thick enough, a slab holds the mass of the unit cells it is made of."""
    cdef = registry.crystal("cellulose_Ibeta")
    cell = cell_matrix(**cdef.cell.model_dump())
    system = build_crystal(
        "cellulose_Ibeta", slab((1, 1, 0), 2, 6), repeats=2, periodic_chain=True,
        up=(1, 1, 0), registry=registry,
    )  # fmt: skip
    plain = build_crystal(
        "cellulose_Ibeta", Supercell(2, 6, (True, True)), repeats=2, periodic_chain=True,
        registry=registry,
    )  # fmt: skip
    assert system.n_atoms == plain.n_atoms and system.n_residues == plain.n_residues
    spacing = 1.0 / np.linalg.norm(np.array([1.0, 1.0, 0.0]) @ reciprocal(cell))
    volume = system.box.matrix[0, 0] * system.box.matrix[1, 1] * 6 * spacing
    assert volume == pytest.approx(plain.box.volume, rel=1e-9)


def test_faces_that_cannot_be_turned_upwards(registry):
    with pytest.raises(ValueError, match="not a free face of this structure"):
        build_crystal(
            "cellulose_Ibeta", Supercell(3, 3, (True, False)), repeats=2, periodic_chain=True,
            up=(1, 1, 0), registry=registry,
        )  # fmt: skip
    with pytest.raises(ValueError, match="no free face"):
        build_crystal(
            "cellulose_Ibeta", Supercell(3, 3, (True, True)), repeats=2, periodic_chain=True,
            up=(1, 0, 0), registry=registry,
        )  # fmt: skip
    with pytest.raises(ValueError, match="parallel to the chain axis"):
        build_crystal("cellulose_Ibeta", ROD, dp=4, up=(0, 0, 1), registry=registry)
    with pytest.raises(ValueError, match="built with up"):
        build_crystal("cellulose_Ibeta", slab((1, 1, 0), 2, 2), dp=4, registry=registry)
    # a block periodic along a has (010) as its free face
    block = build_crystal(
        "cellulose_Ibeta", Supercell(3, 3, (True, False)), repeats=2, periodic_chain=True,
        up=(0, 1, 0), registry=registry,
    )  # fmt: skip
    assert block.box.periodic == (True, True, False)
    assert np.allclose(face_normal(block, (0, 1, 0), registry), [0.0, 0.0, 1.0], atol=1e-9)


@pytest.mark.parametrize(
    ("crystal", "hkl", "sheets"),
    [
        ("cellulose_Ibeta", (1, 1, 0), 1),
        ("cellulose_Ibeta", (1, -1, 0), 1),
        ("cellulose_Ibeta", (1, 0, 0), 2),
        ("cellulose_Ibeta", (0, 1, 0), 2),
        ("cellulose_Ialpha", (1, 1, 0), 1),
    ],
)
def test_every_layer_of_a_slab_is_a_complete_plane_of_chains(registry, crystal, hkl, sheets):
    """Seen along the chains, the chains of a slab lie in flat sheets parallel
    to the surface, each with the same number of chains: no half-filled plane
    is left at the top or the bottom."""
    width, layers = 3, 4
    built = build_crystal(
        crystal, slab(hkl, width, layers), repeats=2, periodic_chain=True, up=hkl,
        registry=registry,
    )  # fmt: skip
    chain_of = built.res_chain[built.resindex]
    heights = np.array([built.xyz[chain_of == c, 2].mean() for c in range(built.n_chains)])
    levels = np.unique(np.round(np.sort(heights) / 1.5).astype(int), return_counts=True)[1]
    per_cell = built.n_chains // (width * layers)
    assert len(levels) == layers * sheets
    assert set(levels) == {width * per_cell // sheets}
