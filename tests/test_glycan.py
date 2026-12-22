"""The general builder: sequences, branching, the residues and linkages
generated from the CHARMM36 internal-coordinate tables."""

from __future__ import annotations

import itertools
import warnings
from pathlib import Path

import numpy as np
import pytest
from scipy.spatial import cKDTree

from polysacc.build import (
    Coil,
    CoilError,
    EndGroupWarning,
    TorsionSearch,
    TorsionSearchError,
    Unit,
    build_chain,
    build_glycan,
    find_linkage,
    parse_sequence,
)
from polysacc.build.glycan import (
    CloseContactWarning,
    OverlapError,
    SequenceError,
    site_orientation,
)
from polysacc.chem import Step, Target, add_end_group, functionalize
from polysacc.core.geometry import angle, dihedral
from polysacc.ff import IncompleteTopologyError, assign, forcefield_directory, load_forcefield
from polysacc.validate.energy import single_point_energy

REPO = Path(__file__).resolve().parents[1]
REAL = {
    "charmm36": REPO / "reference/forcefields/charmm36/toppar",
    "glycam06": REPO / "reference/forcefields/glycam06/leaprc_GLYCAM_06j-1_2014-03-14",
}
GENERATED = ["aDGlcp", "aDGalp", "bDGalp", "aDManp", "bDManp", "aDXylp", "bDXylp"]


def _xyz(residue):
    return {n: np.array(v, dtype=float) for n, v in residue.template.coordinates.items()}


def _handedness(residue, carbon: str) -> float:
    """Sign of the arrangement of the oxygen and the two ring neighbours of a
    ring carbon: it changes when the carbon is inverted."""
    xyz, ring = _xyz(residue), residue.ring
    at = ring.index(carbon)
    before, after = ring[at - 1], ring[(at + 1) % len(ring)]
    outside = "C6" if carbon == "C5" else f"O{carbon[1:]}"
    vectors = [xyz[n] - xyz[carbon] for n in (outside, before, after)]
    return float(np.sign(np.linalg.det(np.array(vectors))))


# ------------------------------------------------------------ definitions
def test_generated_residues_have_the_stereochemistry_of_their_names(registry):
    """Each sugar differs from beta-D-glucose (from the cellulose crystal) at
    the carbons its name says, and nowhere else."""
    glucose = registry.residue("bDGlcp")
    inverted = {"Glc": set(), "Gal": {"C4"}, "Man": {"C2"}, "Xyl": set()}
    for key in GENERATED:
        residue = registry.residue(key)
        expected = set(inverted[key[2:5]]) | ({"C1"} if key[0] == "a" else set())
        carbons = ["C1", "C2", "C3", "C4"] + (["C5"] if "C6" in residue.atom_names else [])
        found = {c for c in carbons if _handedness(residue, c) != _handedness(glucose, c)}
        assert found == expected, key
        # a closed ring with ordinary bond lengths
        xyz = _xyz(residue)
        for a, b in residue.bonds:
            assert 0.9 < np.linalg.norm(xyz[a] - xyz[b]) < 1.6, (key, a, b)
        assert residue.forcefields["charmm36"].residue == {"a": "A", "b": "B"}[key[0]] + {
            "Glc": "GLC", "Gal": "GAL", "Man": "MAN", "Xyl": "XYL"}[key[2:5]]  # fmt: skip
    assert "C6" not in registry.residue("bDXylp").atom_names


def test_site_orientation_follows_the_chair(registry):
    expected = {
        "bDGlcp": {"O1": "equatorial", "O2": "equatorial", "O4": "equatorial", "O6": "exocyclic"},
        "aDGlcp": {"O1": "axial", "O4": "equatorial"},
        "bDGalp": {"O1": "equatorial", "O4": "axial"},
        "aDManp": {"O1": "axial", "O2": "axial", "O3": "equatorial"},
        "bDXylp": {"O1": "equatorial", "O4": "equatorial"},
    }
    for key, sites in expected.items():
        for site, stands in sites.items():
            assert site_orientation(registry.residue(key), site) == stands, (key, site)


def test_linkage_is_chosen_from_the_stereochemistry(registry):
    cases = [
        ("aDGlcp", "aDGlcp", "O4", "l14_ax_eq", "14ab"),  # maltose
        ("bDGalp", "bDGlcp", "O4", "l14_eq_eq", "14bb"),  # lactose
        ("bDGlcp", "bDGalp", "O4", "l14_eq_ax", "14ba"),
        ("aDManp", "aDManp", "O2", "l12_ax_ax", "12aa"),
        ("bDGlcp", "bDGlcp", "O3", "l13_eq_eq", "13bb"),  # laminaribiose
        ("aDGlcp", "aDGlcp", "O6", "l16_ax_ex", "16AT"),  # isomaltose
        ("bDGlcp", "bDGlcp", "O6", "l16_eq_ex", "16BT"),  # gentiobiose
    ]
    for donor, acceptor, site, expected, patch in cases:
        link = find_linkage(registry, registry.residue(donor), registry.residue(acceptor), site)
        assert link.id == expected and link.forcefields["charmm36"].patch == patch
    with pytest.raises(SequenceError, match="no site 'O6'"):
        find_linkage(registry, registry.residue("bDGlcp"), registry.residue("bDXylp"), "O6")
    # the linkage measured on the cellulose crystal is used only when it is named
    assert registry.linkage("b14").donor.orientation is None


# ---------------------------------------------------------------- sequence
def test_parse_sequence(registry):
    assert parse_sequence("DGlcpb1-4DGlcpb1-OH", registry) == [
        Unit("bDGlcp", 1, "O4"),
        Unit("bDGlcp"),
    ]
    branched = parse_sequence("DManpa1-6[DManpa1-3]DManpb1-4DGlcpb1-OH", registry)
    assert branched == [
        Unit("aDManp", 2, "O6"),
        Unit("aDManp", 2, "O3"),
        Unit("bDManp", 3, "O4"),
        Unit("bDGlcp"),
    ]
    chain = parse_sequence("{DGlcpa1-4}9 DGlcpa1-OH", registry)
    assert len(chain) == 10 and [u.parent for u in chain] == [*range(1, 10), None]
    # a branch that is itself a chain, and a branch inside a repeat
    nested = parse_sequence("DGlcpa1-6[{DGlcpa1-4}2]DGlcpa1-OH", registry)
    assert [u.parent for u in nested] == [3, 2, 3, None]
    assert [u.site for u in nested] == ["O6", "O4", "O4", None]
    comb = parse_sequence("{DXylpa1-6[DGlcpb1-4]}0DGlcpb1-OH", registry)
    assert comb == [Unit("bDGlcp")]


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("DGlcpb1-4DGlcpb1-4", "must end with the reducing-end residue"),
        ("DGlcpb1-OHDGlcpb1-OH", "only the last residue may end in -OH"),
        ("DTalpb1-OH", "no residue 'bDTalp' is defined"),
        ("glucose", "cannot read the sequence"),
        ("DGlcpb2-4DGlcpb1-OH", "only linkages from position 1"),
        ("DGlcpb1-4]DGlcpb1-OH", "has no matching"),
        ("[DGlcpb1-4DGlcpb1-OH", "has no matching"),
    ],
)
def test_parse_sequence_errors(registry, text, message):
    with pytest.raises(SequenceError, match=message):
        parse_sequence(text, registry)


# ------------------------------------------------------------------- build
def _position(system, residue: int, name: str):
    first = int(np.searchsorted(system.resindex, residue))
    last = int(np.searchsorted(system.resindex, residue, side="right"))
    index = first + system.names[first:last].tolist().index(name)
    return system.xyz[index]


def test_built_linkage_has_the_torsions_of_its_definition(registry):
    for text, site in (
        ("DGlcpa1-4DGlcpa1-OH", "O4"),
        ("DGlcpb1-4DGalpb1-OH", "O4"),
        ("DManpa1-2DManpa1-OH", "O2"),
        ("DGlcpb1-3DGlcpb1-OH", "O3"),
        ("DGlcpa1-6DGlcpa1-OH", "O6"),
    ):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", CloseContactWarning)  # tested below
            system = build_glycan(text, registry)
        geo = registry.linkage(system.provenance["linkages"][0]).geometry
        carbon = f"C{site[1:]}"
        c1, o5 = _position(system, 0, "C1"), _position(system, 0, "O5")
        oxygen, c_n = _position(system, 1, site), _position(system, 1, carbon)
        reference = _position(system, 1, geo.psi_ref)
        assert angle(c1, oxygen, c_n) == pytest.approx(geo.angle, abs=1e-3)
        assert dihedral(o5, c1, oxygen, c_n) == pytest.approx(geo.phi, abs=1e-3)
        assert dihedral(c1, oxygen, c_n, reference) == pytest.approx(geo.psi, abs=1e-3)
        assert 1.3 < np.linalg.norm(c1 - oxygen) < 1.5
        # two hydroxyl groups became one ether oxygen: O1, HO1 and HOn are gone
        names0 = system.names[system.resindex == 0].tolist()
        names1 = system.names[system.resindex == 1].tolist()
        assert "O1" not in names0 and "HO1" not in names0 and f"H{site}" not in names1
        assert site in names1 and "O1" in names1


def test_a_chain_is_the_same_from_either_builder(registry):
    """``build_chain`` places each residue after its donor, ``build_glycan``
    places each donor on its acceptor: the same internal geometry."""
    chain = build_chain(["bDGlcp"] * 4, "b14", registry)
    units = [Unit("bDGlcp", k + 1, "O4", "b14") for k in range(3)] + [Unit("bDGlcp")]
    tree = build_glycan(units, registry)
    assert tree.names.tolist() == chain.names.tolist() and tree.n_bonds == chain.n_bonds
    heavy = chain.elements != "H"

    def distances(system):
        xyz = system.xyz[heavy]
        return np.linalg.norm(xyz[:, None] - xyz[None], axis=2)

    assert np.allclose(distances(tree), distances(chain), atol=1e-4)


def test_branched_structure(registry):
    with warnings.catch_warnings():
        warnings.simplefilter("error", CloseContactWarning)
        system = build_glycan("DManpa1-6[DManpa1-3]DManpb1-4DGlcpb1-OH", registry)
    assert system.n_residues == 4 and system.n_chains == 1
    assert system.provenance["linkages"] == ["l16_ax_ex", "l13_ax_eq", "l14_eq_eq", None]
    assert system.provenance["closest_contact"] > 2.0
    branch = system.names[system.resindex == 2].tolist()
    assert "HO3" not in branch and "HO6" not in branch and "HO2" in branch and "HO4" in branch
    # one molecule: every atom is reached from the first through the bonds
    reached, frontier = {0}, [0]
    neighbours: dict[int, list[int]] = {}
    for a, b in system.bonds.tolist():
        neighbours.setdefault(a, []).append(b)
        neighbours.setdefault(b, []).append(a)
    while frontier:
        for other in neighbours[frontier.pop()]:
            if other not in reached:
                reached.add(other)
                frontier.append(other)
    assert len(reached) == system.n_atoms
    # four hexoses less three waters
    assert system.n_atoms == 4 * 24 - 3 * 3
    # no two atoms on top of each other
    pairs = itertools.combinations(range(system.n_atoms), 2)
    assert min(np.linalg.norm(system.xyz[a] - system.xyz[b]) for a, b in pairs) > 0.85


def test_build_errors(registry):
    with pytest.raises(SequenceError, match="two residues are attached to O4"):
        build_glycan([Unit("bDGlcp", 2, "O4"), Unit("bDGlcp", 2, "O4"), Unit("bDGlcp")], registry)
    with pytest.raises(SequenceError, match="one reducing end"):
        build_glycan([Unit("bDGlcp"), Unit("bDGlcp")], registry)
    with pytest.raises(SequenceError, match="in a loop"):
        loop = [Unit("bDGlcp", 1, "O4"), Unit("bDGlcp", 0, "O4"), Unit("bDGlcp")]
        build_glycan(loop, registry)
    with pytest.raises(SequenceError, match="bonds to site O4, not O3"):
        build_glycan([Unit("bDGlcp", 1, "O3", "b14"), Unit("bDGlcp")], registry)


def test_close_contacts_are_reported_and_overlaps_refused(registry):
    """The starting torsions of the patch for an equatorial C1 on an axial O4
    bring two hydroxyl oxygens to 1.9 A, and fold a chain of such linkages
    onto itself."""
    with pytest.warns(CloseContactWarning, match="1.88 A apart"):
        pair = build_glycan("DGlcpb1-4DGalpb1-OH", registry)
    assert pair.provenance["closest_contact"] == pytest.approx(1.882, abs=1e-3)
    with pytest.raises(OverlapError, match="folds onto itself"):
        build_glycan("{DGalpb1-4}5DGalpb1-OH", registry)
    with pytest.warns(CloseContactWarning):
        chain = build_glycan("{DGalpb1-4}5DGalpb1-OH", registry, allow_overlap=True)
    assert chain.n_residues == 6 and chain.provenance["closest_contact"] < 1.0


def test_same_sequence_same_structure(registry):
    text = "DGalpa1-6[DManpb1-4]DManpb1-4DManpb1-OH"
    first, second = build_glycan(text, registry), build_glycan(text, registry)
    assert np.array_equal(first.xyz, second.xyz) and first.provenance == second.provenance


# ---------------------------------------------------- real force-field files
SEQUENCES = [
    "DGlcpa1-4DGlcpa1-OH",
    "DGalpb1-4DGlcpb1-OH",
    "DGalpa1-3DGalpb1-OH",
    "DManpa1-2DManpa1-OH",
    "DManpa1-6[DManpa1-3]DManpb1-4DGlcpb1-OH",
    "{DXylpb1-4}3DXylpb1-OH",
    "DGlcpa1-6[{DGlcpa1-4}2]DGlcpa1-4DGlcpa1-OH",
    "DGalpa1-6[DManpb1-4]DManpb1-4DManpb1-OH",
    "DXylpa1-6DGlcpb1-4DGlcpb1-OH",
    "DGlcpb1-3DGlcpb1-6DGlcpb1-OH",
]


@pytest.mark.parametrize("forcefield_id", ["charmm36", "glycam06"])
def test_built_sequences_get_a_complete_topology(registry, forcefield_id):
    """Every residue and linkage of the generated set has parameters in both
    force fields: no missing term, no net charge."""
    directory = forcefield_directory(forcefield_id) or REAL[forcefield_id]
    if not directory.is_dir():
        pytest.skip(f"the files of {forcefield_id} are not available")
    forcefield = load_forcefield(forcefield_id, directory, registry=registry)
    for text in SEQUENCES:
        try:
            system, topology = assign(build_glycan(text, registry), forcefield, registry=registry)
        except IncompleteTopologyError as error:
            pytest.fail(f"{text}: {error}")
        assert topology.complete, text
        assert topology.net_charge == pytest.approx(0.0, abs=1e-6), text
        assert np.allclose(topology.residue_charges, 0.0, atol=0.25), text
        energy = single_point_energy(system, topology)
        # a starting structure, not a minimized one, but nothing overlaps
        assert energy["total"] < 200.0 * system.n_residues, (text, energy["total"])


# ------------------------------------- amino sugars and uronates (Phase 6)
def test_acetamido_and_uronate_residues(registry):
    nag = registry.residue("bDGlcpNAc")
    assert "O2" not in nag.sites and set(nag.sites) == {"O1", "O3", "O4", "O6"}
    assert {"N", "HN", "C", "O", "CT"} <= set(nag.atom_names) and nag.charge == 0
    assert nag.forcefields["charmm36"].residue == "BGLCNA"
    assert nag.forcefields["glycam06"].residue == "YB"
    assert nag.forcefields["glycam06"].atoms["CT"] == "CME"
    glucose = registry.residue("bDGlcp")
    for carbon in ("C1", "C3", "C4", "C5"):  # the gluco configuration is kept
        assert _handedness(nag, carbon) == _handedness(glucose, carbon)
    assert _handedness(registry.residue("aDGlcpNAc"), "C1") != _handedness(glucose, "C1")

    for key, charmm, glycam in (
        ("bDGlcpA", "BGLCA", "ZB"),
        ("aDGlcpA", "AGLCA", "ZA"),
        ("aDGalpA", "AGALA", "OA"),
        ("bDManpA", "BMANA", None),
        ("aLGulpA", "ALGULA", None),
    ):
        acid = registry.residue(key)
        assert acid.charge == -1 and acid.charged_atoms == ["C6", "O61", "O62"], key
        assert "O6" not in acid.sites and {"O2", "O3", "O4"} <= set(acid.sites), key
        assert acid.forcefields["charmm36"].residue == charmm
        # no unit is claimed where the GLYCAM06j-1 files have none
        assert ("glycam06" in acid.forcefields) == (glycam is not None), key
        if glycam:
            assert acid.forcefields["glycam06"].residue == glycam
    galacturonate = registry.residue("aDGalpA")
    assert _handedness(galacturonate, "C4") != _handedness(registry.residue("aDGlcpA"), "C4")


def test_a_mirror_image_ring_takes_mirrored_torsions(registry):
    """alpha-L-guluronate has the ring of the other handedness: its (1->4)
    linkage is built with the torsions of the definition, sign reversed, and
    the chain does not fold onto itself."""
    system = build_glycan("{LGulpAa1-4}5LGulpAa1-OH", registry)  # no overlap error
    geo = registry.linkage(system.provenance["linkages"][0]).geometry
    c1, o5 = _position(system, 0, "C1"), _position(system, 0, "O5")
    oxygen, c4 = _position(system, 1, "O4"), _position(system, 1, "C4")
    reference = _position(system, 1, geo.psi_ref)
    assert dihedral(o5, c1, oxygen, c4) == pytest.approx(-geo.phi, abs=1e-3)
    assert dihedral(c1, oxygen, c4, reference) == pytest.approx(-geo.psi, abs=1e-3)
    # in a mixed chain each torsion follows the ring it turns about
    mixed = build_glycan("DManpAb1-4LGulpAa1-4DManpAb1-OH", registry)
    first, second = (registry.linkage(key).geometry for key in mixed.provenance["linkages"][:2])
    phi = dihedral(_position(mixed, 0, "O5"), _position(mixed, 0, "C1"),
                   _position(mixed, 1, "O4"), _position(mixed, 1, "C4"))  # fmt: skip
    psi = dihedral(_position(mixed, 0, "C1"), _position(mixed, 1, "O4"),
                   _position(mixed, 1, "C4"), _position(mixed, 1, first.psi_ref))  # fmt: skip
    assert phi == pytest.approx(first.phi, abs=1e-3)  # the donor is a D ring
    assert psi == pytest.approx(-first.psi, abs=1e-3)  # the acceptor an L ring
    assert second.phi != 0.0


CHARGED = [  # sequence, net charge
    ("{DGlcpNAcb1-4}5DGlcpNAcb1-OH", 0),  # chitin
    ("{DGlcpAb1-3DGlcpNAcb1-4}2DGlcpAb1-3DGlcpNAcb1-OH", -3),  # hyaluronan
    ("{DGalpAa1-4}5DGalpAa1-OH", -6),  # homogalacturonan (pectin)
    ("DGlcpAa1-2DXylpb1-4DXylpb1-OH", -1),  # a glucuronoxylan branch
]
ALGINATE = "{DManpAb1-4LGulpAa1-4}2DManpAb1-4LGulpAa1-OH"


@pytest.mark.parametrize("forcefield_id", ["charmm36", "glycam06"])
def test_amino_sugars_and_uronates_get_a_complete_topology(registry, forcefield_id):
    directory = forcefield_directory(forcefield_id) or REAL[forcefield_id]
    if not directory.is_dir():
        pytest.skip(f"the files of {forcefield_id} are not available")
    forcefield = load_forcefield(forcefield_id, directory, registry=registry)
    for text, charge in CHARGED:
        try:
            system, topology = assign(build_glycan(text, registry), forcefield, registry=registry)
        except IncompleteTopologyError as error:
            pytest.fail(f"{text}: {error}")
        assert topology.complete, text
        assert topology.net_charge == pytest.approx(charge, abs=1e-6), text
        whole = np.round(topology.residue_charges)
        assert np.allclose(topology.residue_charges, whole, atol=0.25), text
        assert single_point_energy(system, topology)["total"] < 400.0 * system.n_residues, text
    alginate = build_glycan(ALGINATE, registry)
    if forcefield_id == "charmm36":
        _, topology = assign(alginate, forcefield, registry=registry)
        assert topology.complete and topology.net_charge == pytest.approx(-6.0, abs=1e-6)
    else:  # GLYCAM06j-1 has no mannuronate or guluronate: refused, not approximated
        with pytest.raises(IncompleteTopologyError, match="no entry for force field glycam06"):
            assign(alginate, forcefield, registry=registry)


def test_deoxy_sugars_galactosamine_and_iduronate(registry):
    """The residues added after 0.1.0: L-fucose and L-rhamnose (C6 is a
    methyl group), N-acetylgalactosamine and alpha-L-iduronate."""
    glucose = registry.residue("bDGlcp")
    for key, charmm, glycam in (
        ("aLFucp", "AFUC", "fA"),
        ("bLFucp", "BFUC", "fB"),
        ("aLRhap", "ARHM", "hA"),
        ("bLRhap", "BRHM", "hB"),
    ):
        sugar = registry.residue(key)
        assert set(sugar.sites) == {"O1", "O2", "O3", "O4"}, key  # no hydroxyl on C6
        assert {"C6", "H61", "H62", "H63"} <= set(sugar.atom_names) and sugar.charge == 0, key
        assert "O6" not in sugar.atom_names, key
        assert sugar.forcefields["charmm36"].residue == charmm
        assert sugar.forcefields["glycam06"].residue == glycam
        # an L sugar: every ring carbon is the mirror image of the D sugar of the same name
        assert _handedness(sugar, "C5") != _handedness(glucose, "C5"), key
    # fucose has the galacto configuration (O4 axial), rhamnose the manno one (O2 axial)
    assert site_orientation(registry.residue("aLFucp"), "O4") == "axial"
    assert site_orientation(registry.residue("aLFucp"), "O2") == "equatorial"
    assert site_orientation(registry.residue("aLRhap"), "O2") == "axial"
    assert site_orientation(registry.residue("aLRhap"), "O4") == "equatorial"
    assert site_orientation(registry.residue("aLFucp"), "O1") == "axial"
    assert site_orientation(registry.residue("bLRhap"), "O1") == "equatorial"
    # GLYCAM06j-1 names the methyl group of beta-L-rhamnose differently from the others
    assert registry.residue("bLRhap").forcefields["glycam06"].atoms["C6"] == "C6M"
    assert "C6" not in registry.residue("aLRhap").forcefields["glycam06"].atoms

    for key, charmm, glycam in (("aDGalpNAc", "AGALNA", "VA"), ("bDGalpNAc", "BGALNA", "VB")):
        sugar = registry.residue(key)
        assert set(sugar.sites) == {"O1", "O3", "O4", "O6"} and sugar.charge == 0, key
        assert sugar.forcefields["charmm36"].residue == charmm
        assert sugar.forcefields["glycam06"].residue == glycam
        assert sugar.forcefields["glycam06"].atoms["CT"] == "CME"
        assert site_orientation(sugar, "O4") == "axial", key  # galacto
        assert _handedness(sugar, "C4") != _handedness(registry.residue("bDGlcpNAc"), "C4")
    iduronate = registry.residue("aLIdopA")
    assert iduronate.charge == -1 and iduronate.charged_atoms == ["C6", "O61", "O62"]
    assert iduronate.forcefields["charmm36"].residue == "AIDOA"
    assert iduronate.forcefields["glycam06"].residue == "uA"


NEWER = [  # sequence, net charge
    ("DGalpNAca1-3DGalpb1-OH", 0),
    ("DGlcpAb1-3DGalpNAcb1-OH", -1),  # the repeat of chondroitin
    ("DGlcpb1-4LIdopAa1-OH", -1),
    ("LFucpb1-4DGlcpb1-OH", 0),
    ("DGlcpb1-3LFucpa1-OH", 0),
    ("LRhapa1-2LRhapa1-3LRhapa1-OH", 0),
    ("LRhapb1-4DGlcpb1-OH", 0),
]


@pytest.mark.parametrize("forcefield_id", ["charmm36", "glycam06"])
def test_newer_residues_get_a_complete_topology(registry, forcefield_id):
    directory = forcefield_directory(forcefield_id) or REAL[forcefield_id]
    if not directory.is_dir():
        pytest.skip(f"the files of {forcefield_id} are not available")
    forcefield = load_forcefield(forcefield_id, directory, registry=registry)
    for text, charge in NEWER:
        try:
            system, topology = assign(build_glycan(text, registry), forcefield, registry=registry)
        except IncompleteTopologyError as error:
            pytest.fail(f"{text}: {error}")
        assert topology.complete, text
        assert topology.net_charge == pytest.approx(charge, abs=1e-6), text
        whole = np.round(topology.residue_charges)
        assert np.allclose(topology.residue_charges, whole, atol=0.25), text
        assert single_point_energy(system, topology)["total"] < 400.0 * system.n_residues, text


def test_newer_sequences_that_start_too_close_say_so(registry):
    """The starting torsions do not suit every sequence: these are reported,
    not built silently."""
    with pytest.warns(CloseContactWarning):
        build_glycan("LFucpa1-2DGalpb1-4DGlcpb1-OH", registry)
    with pytest.raises(OverlapError):
        build_glycan("LIdopAa1-3DGalpNAcb1-4LIdopAa1-3DGalpNAcb1-OH", registry)


def test_templates_have_sound_bonds_and_no_contacts(registry):
    """Every residue template: bond lengths in the range of covalent bonds,
    and no two atoms three or more bonds apart on top of each other. (The IC
    table of alpha-GlcNAc holds placeholders of 1.0 A for its acetyl group.)"""
    for key, residue in registry.residues.items():
        xyz = {name: np.array(v) for name, v in residue.template.coordinates.items()}
        elements = dict(residue.atoms)
        bonds = [(a, b) for a, b in residue.bonds if a in xyz and b in xyz]
        partners = {name: set() for name in xyz}
        for a, b in bonds:
            length = float(np.linalg.norm(xyz[a] - xyz[b]))
            low, high = (0.9, 1.2) if "H" in (elements[a], elements[b]) else (1.15, 1.65)
            assert low < length < high, (key, a, b, length)
            partners[a].add(b)
            partners[b].add(a)
        for a, b in itertools.combinations(xyz, 2):
            if b in partners[a] or partners[a] & partners[b]:
                continue
            light = "H" in (elements[a], elements[b])
            gap = float(np.linalg.norm(xyz[a] - xyz[b]))
            assert gap > (1.3 if light else 2.3), (key, a, b, gap)
    acetyl = registry.residue("aDGlcpNAc").template.coordinates
    assert np.linalg.norm(np.array(acetyl["N"]) - np.array(acetyl["C"])) == pytest.approx(
        1.3365, abs=1e-3
    )


def test_methyl_glycoside_ending(registry):
    units = parse_sequence("DGlcpb1-4DGlcpb1-OME", registry)
    assert [u.end for u in units] == ["OH", "OME"] and units[1].parent is None
    with pytest.raises(SequenceError, match="no ending -XYZ"):
        parse_sequence("DGlcpb1-XYZ", registry)
    with pytest.raises(SequenceError, match="only the last residue may end in -OME"):
        parse_sequence("DGlcpb1-OMEDGlcpb1-OH", registry)
    plain = build_glycan("DGlcpb1-4DGlcpb1-OH", registry)
    assert "end_group" not in plain.provenance and add_end_group(plain, registry) is plain
    # the builder records the ending and says that it did not add the group
    with pytest.warns(EndGroupWarning, match="add_end_group"):
        built = build_glycan("DGlcpb1-4DGlcpb1-OME", registry)
    assert np.array_equal(built.xyz, plain.xyz)
    assert built.provenance["end_group"] == {
        "ending": "OME", "modification": "methyl", "residue": 1, "site": "O1", "added": False,
    }  # fmt: skip
    ended = add_end_group(built, registry)
    assert ended.n_atoms == plain.n_atoms + 3  # CH3 for the hydrogen of O1
    assert ended.res_mods[1] == {"O1": "methyl"} and ended.res_mods[0] == {}
    assert ended.provenance["end_group"]["added"]
    assert "functionalization" not in ended.provenance
    assert add_end_group(ended, registry) is ended
    names = ended.names[ended.resindex == 1].tolist()
    assert "HO1" not in names and {"CM1", "HM11", "HM12", "HM13"} <= set(names)
    i, j = np.nonzero(ended.names == "O1")[0][-1], np.nonzero(ended.names == "CM1")[0][0]
    assert np.linalg.norm(ended.xyz[i] - ended.xyz[j]) == pytest.approx(1.4222, abs=1e-3)
    # the end group is part of the molecule, not of its degree of substitution
    _, report = functionalize(ended, [Step("methyl", Target(count=1))], seed=1, registry=registry)
    assert report.substituents == 1 and report.degree_of_substitution == pytest.approx(0.5)
    assert "O1" not in report.ds_by_position


@pytest.mark.parametrize("ff_id", ["charmm36", "glycam06"])
def test_methyl_glycosides_get_a_complete_topology(registry, ff_id):
    if not REAL[ff_id].is_dir():
        pytest.skip("the force-field files are not here")
    forcefield = load_forcefield(ff_id, REAL[ff_id])
    cases = [
        ("DGlcpb1-OME", "1BOME", 0),
        ("DGlcpa1-OME", "1AOME", 0),
        ("DManpa1-6[DManpa1-3]DManpa1-OME", "1AOME", 0),
        ("LFucpa1-OME", "1AOME", 0),
        ("DGlcpAb1-3DGlcpNAcb1-OME", "1BOME", -1),
    ]
    for text, patch, charge in cases:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", EndGroupWarning)
            built = add_end_group(build_glycan(text, registry), registry)
        system, topology = assign(built, forcefield, registry=registry)
        assert topology.complete, text
        assert float(topology.charges.sum()) == pytest.approx(charge, abs=1e-6), text
        root = built.provenance["end_group"]["residue"]
        atoms = np.nonzero(system.resindex == root)[0]
        methyl = {system.names[a]: a for a in atoms if system.names[a] in ("O1", "CM1", "HM11")}
        if ff_id == "charmm36":
            # one patch for the axial and one for the equatorial O1
            assert (patch, (root,)) in topology.patches, text
            assert topology.types[methyl["CM1"]] == "CC331", text
        else:
            # the residue OME holds the methyl group and the glycosidic oxygen
            assert topology.types[methyl["O1"]] == "Os" and topology.types[methyl["CM1"]] == "Cg"
            assert topology.charges[methyl["O1"]] == pytest.approx(-0.458)
            assert topology.charges[methyl["CM1"]] == pytest.approx(0.264)
        assert single_point_energy(system, topology)["total"] < 400.0 * system.n_residues, text


SEARCHED = [
    # sequence, residues whose linkage is turned
    ("{DGlcpAb1-3DGalpNAcb1-4}4DGlcpAb1-3DGalpNAcb1-OH", {"bDGalpNAc"}),  # chondroitin
    ("{LIdopAa1-3DGalpNAcb1-4}4LIdopAa1-3DGalpNAcb1-OH", {"bDGalpNAc"}),  # dermatan
    ("LFucpa1-2DGalpb1-4DGlcpb1-OH", {"aLFucp", "bDGalp"}),  # 2'-fucosyllactose
    ("{DGalpb1-4}19DGalpb1-OH", {"bDGalp"}),  # a helix that runs into itself
]


@pytest.mark.parametrize("sequence, turned", SEARCHED)
def test_torsion_search_clears_the_contacts(registry, sequence, turned):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", CloseContactWarning)
        plain = build_glycan(sequence, registry, allow_overlap=True)
    assert plain.provenance["closest_contact"] < 2.0
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # no contact is left to warn about
        found = build_glycan(sequence, registry, search=TorsionSearch())
    again = build_glycan(sequence, registry, search=TorsionSearch())
    assert np.array_equal(found.xyz, again.xyz)  # nothing is random
    assert found.names.tolist() == plain.names.tolist()
    assert np.array_equal(found.bonds, plain.bonds)
    assert found.provenance["closest_contact"] >= 2.0
    assert len(cKDTree(found.xyz).query_pairs(0.9)) == 0
    record = found.provenance["torsion_search"]
    assert {entry["donor"] for entry in record["turned"]} == turned
    assert record["linkages_turned"] == sum(entry["count"] for entry in record["turned"])
    # a repeating chain stays regular: one turn for each kind of linkage
    assert len(record["turned"]) == len(turned)
    for entry in record["turned"]:
        assert max(abs(entry["phi"]), abs(entry["psi"])) <= 90.0


@pytest.mark.parametrize(
    "sequence",
    [
        "{DGlcpb1-4}19DGlcpb1-OH",
        "{DGlcpa1-4}19DGlcpa1-OH",
        "{DGlcpNAcb1-4}9DGlcpNAcb1-OH",
        "{DGlcpAb1-3DGlcpNAcb1-4}4DGlcpAb1-3DGlcpNAcb1-OH",
        "DManpa1-6[DManpa1-3]DManpb1-OH",
    ],
)
def test_torsion_search_leaves_a_sound_structure_as_it_is(registry, sequence):
    plain = build_glycan(sequence, registry)
    found = build_glycan(sequence, registry, search=TorsionSearch())
    assert np.array_equal(found.xyz, plain.xyz)
    record = found.provenance["torsion_search"]
    assert record["linkages_turned"] == 0 and record["turned"] == [] and record["passes"] == 1


def test_torsion_search_limits(registry):
    with pytest.raises(ValueError, match="step"):
        TorsionSearch(step=0.0)
    with pytest.raises(ValueError, match="clearance"):
        TorsionSearch(clearance=0.0)
    with pytest.raises(ValueError, match="not both"):
        build_glycan("DGlcpb1-4DGlcpb1-OH", registry, coil=Coil(30.0), search=TorsionSearch())
    with pytest.raises(TorsionSearchError, match="no torsions without contacts"):
        build_glycan("{DGlcpb1-4}9DGlcpb1-OH", registry, search=TorsionSearch(clearance=40.0))
    with pytest.raises(OverlapError, match="--torsion-search"):
        build_glycan("LIdopAa1-3DGalpNAcb1-4LIdopAa1-3DGalpNAcb1-OH", registry)


@pytest.mark.parametrize("ff_id", ["charmm36", "glycam06"])
def test_torsion_search_lowers_the_starting_energy(registry, ff_id):
    """Chondroitin, whose plain start has a contact of 1.56 A: the searched
    start has a far lower energy in both force fields."""
    if not REAL[ff_id].is_dir():
        pytest.skip("the force-field files are not here")
    forcefield = load_forcefield(ff_id, REAL[ff_id])
    sequence = "{DGlcpAb1-3DGalpNAcb1-4}2DGlcpAb1-3DGalpNAcb1-OH"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", CloseContactWarning)
        plain = build_glycan(sequence, registry, allow_overlap=True)
    found = build_glycan(sequence, registry, search=TorsionSearch())
    before = single_point_energy(*assign(plain, forcefield, registry=registry))
    after = single_point_energy(*assign(found, forcefield, registry=registry))
    assert after["total"] < before["total"] - 1000.0  # kcal/mol
    assert after["lj"] < 0.1 * before["lj"]


COIL_SEQUENCE = "{DGlcpb1-4}59DGlcpb1-OH"


def _torsions(chain, registry):
    """phi and psi of every linkage of a linear chain, as built."""
    link = registry.linkage("l14_eq_eq")
    found = []
    for r in range(chain.n_residues - 1):  # residue r gives its C1 to O4 of residue r + 1
        donor = {chain.names[i]: chain.xyz[i] for i in np.nonzero(chain.resindex == r)[0]}
        acceptor = {chain.names[i]: chain.xyz[i] for i in np.nonzero(chain.resindex == r + 1)[0]}
        geo = link.geometry
        found.append(
            (
                dihedral(donor[geo.phi_ref], donor["C1"], acceptor["O4"], acceptor["C4"]),
                dihedral(donor["C1"], acceptor["O4"], acceptor["C4"], acceptor[geo.psi_ref]),
            )
        )
    return np.array(found)


def test_coil_is_reproducible_and_within_its_spread(registry):
    straight = build_glycan(COIL_SEQUENCE, registry)
    coil = build_glycan(COIL_SEQUENCE, registry, coil=Coil(spread=40.0, seed=3))
    again = build_glycan(COIL_SEQUENCE, registry, coil=Coil(spread=40.0, seed=3))
    other = build_glycan(COIL_SEQUENCE, registry, coil=Coil(spread=40.0, seed=4))
    assert np.array_equal(coil.xyz, again.xyz)
    assert not np.allclose(coil.xyz, other.xyz)
    # the same molecule: atoms and bonds as in the straight chain
    assert coil.names.tolist() == straight.names.tolist()
    assert np.array_equal(coil.bonds, straight.bonds)
    # every torsion within the spread of the value the straight chain has
    difference = _torsions(coil, registry) - _torsions(straight, registry)
    difference = (difference + 180.0) % 360.0 - 180.0
    assert np.abs(difference).max() <= 40.0 + 1e-3
    assert np.abs(difference).max() > 20.0
    record = coil.provenance["coil"]
    assert record["spread"] == 40.0 and record["seed"] == 3 and record["clearance"] == 3.5
    # a coil is more compact than the straight chain
    centre = straight.xyz.mean(axis=0)
    straight_rg = float(np.sqrt(((straight.xyz - centre) ** 2).sum(axis=1).mean()))
    assert record["radius_of_gyration"] < 0.9 * straight_rg


def test_coil_avoids_itself(registry):
    """With free torsions the walk crosses itself unless it is checked."""
    coil = build_glycan(COIL_SEQUENCE, registry, coil=Coil(spread=180.0, seed=1))
    heavy = coil.elements != "H"
    xyz, residue = coil.xyz[heavy], coil.resindex[heavy]
    pairs = cKDTree(xyz).query_pairs(3.5, output_type="ndarray")
    apart = np.abs(residue[pairs[:, 0]] - residue[pairs[:, 1]]) > 1  # not linked
    assert not apart.any()
    # no atom on top of another, the hydrogen atoms included
    assert len(cKDTree(coil.xyz).query_pairs(0.9)) == 0
    assert coil.provenance["closest_contact"] >= 2.0


def test_coil_of_a_branched_molecule_and_its_limits(registry):
    branched = "DGlcpb1-4[DGlcpb1-6]DGlcpb1-4DGlcpb1-4[DGlcpb1-6]DGlcpb1-4DGlcpb1-OH"
    plain = build_glycan(branched, registry, allow_overlap=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        coil = build_glycan(branched, registry, coil=Coil(spread=60.0, seed=2))
    assert coil.n_atoms == plain.n_atoms and np.array_equal(coil.bonds, plain.bonds)
    with pytest.raises(ValueError, match="spread"):
        Coil(spread=0.0)
    with pytest.raises(ValueError, match="spread"):
        Coil(spread=200.0)
    with pytest.raises(CoilError, match="no coil without contacts"):
        build_glycan(COIL_SEQUENCE, registry, coil=Coil(spread=1.0, clearance=40.0))
