"""Phase 3: the functionalization engine.

The three exit criteria are tested directly: the same seed gives the same
structure, the achieved degree of substitution matches the request within the
limit set by the number of sites, and modified structures have no contact
shorter than the set threshold.
"""

from __future__ import annotations

import itertools
import json

import numpy as np
import pytest

from polysacc.build import Face, Faces, Supercell, build_chain, build_crystal, slab
from polysacc.chem import (
    Counterions,
    Scope,
    Step,
    Target,
    exposure,
    face_normal,
    formal_charge,
    functionalize,
)
from polysacc.core.geometry import angle, dihedral
from polysacc.defs import DefinitionError, parse_definition
from polysacc.io.pdb import format_pdb, read_pdb, write_pdb
from polysacc.validate import check_residues, closest_contact

RES, LINK = "bDGlcp", "b14"
HEXAGON = Faces((Face((1, 1, 0), 4), Face((1, -1, 0), 5), Face((1, 0, 0), 6)))
ALPHA = Faces((Face((1, 0, 0), 4), Face((0, 1, 0), 4), Face((1, 1, 0), 6)))
O6_SURFACE = Scope(positions=("O6",), location="surface")


@pytest.fixture(scope="module")
def crystal(registry):
    """An 18-chain crystal with finite chains of 8 residues."""
    return build_crystal("cellulose_Ibeta", HEXAGON, dp=8, registry=registry)


@pytest.fixture(scope="module")
def chain(registry):
    return build_chain([RES] * 6, LINK, registry)


def atom(system, residue, name):
    hits = np.nonzero((system.resindex == residue) & (system.names == name))[0]
    assert hits.size == 1
    return int(hits[0])


def same(a, b) -> bool:
    return (
        a.names.tolist() == b.names.tolist()
        and a.elements.tolist() == b.elements.tolist()
        and np.array_equal(a.xyz, b.xyz)
        and np.array_equal(a.bonds, b.bonds)
        and a.res_mods == b.res_mods
    )


# ------------------------------------------------------------ exit criteria
def test_same_seed_gives_the_same_structure(crystal, registry):
    steps = [
        Step("sulfate", Target(ds=0.2), O6_SURFACE),
        Step("carboxylate", Target(ds=0.1), Scope(location="surface"), pattern="uniform"),
    ]
    one, report_one = functionalize(
        crystal, steps, seed=7, registry=registry, counterions=Counterions()
    )
    two, report_two = functionalize(
        crystal, steps, seed=7, registry=registry, counterions=Counterions()
    )
    assert same(one, two)
    assert format_pdb(one) == format_pdb(two)
    assert report_one.to_dict() == report_two.to_dict()
    _other, report_other = functionalize(crystal, steps, seed=8, registry=registry)
    assert report_other.steps[0].sites != report_one.steps[0].sites


@pytest.mark.parametrize("ds", [0.0, 0.01, 0.05, 0.1, 0.25, 0.3333, 0.5])
def test_degree_of_substitution_matches_the_request(crystal, registry, ds):
    system, report = functionalize(
        crystal,
        [Step("sulfate", Target(ds=ds), Scope(location="surface"))],
        seed=3,
        registry=registry,
    )
    residues = crystal.n_residues
    assert report.residues == residues
    assert report.steps[0].shortfall == 0
    # The best any builder can do is the nearest whole number of sites.
    assert abs(report.degree_of_substitution - ds) <= 0.5 / residues + 1e-12
    counted = sum(len(m) for m in system.res_mods)
    assert counted == report.substituents == round(report.degree_of_substitution * residues)
    assert int(np.sum(system.elements == "S")) == counted


def test_request_beyond_the_available_sites_is_reported(crystal, registry):
    _system, report = functionalize(
        crystal, [Step("sulfate", Target(ds=3.0), O6_SURFACE)], seed=1, registry=registry
    )
    step = report.steps[0]
    assert step.target_count == 3 * crystal.n_residues
    assert step.placed == step.candidates - step.skipped_for_clashes
    assert step.shortfall == step.target_count - step.placed > 0
    assert report.degree_of_substitution == pytest.approx(step.placed / crystal.n_residues)


@pytest.mark.parametrize("seed", [1, 2, 3])
def test_no_contacts_below_the_threshold(crystal, registry, seed):
    threshold = 1.5
    steps = [
        Step("sulfate", Target(fraction=1.0), Scope(positions=("O2", "O3"), location="surface")),
        Step("carboxylate", Target(fraction=1.0), Scope(location="surface")),
    ]
    system, report = functionalize(
        crystal,
        steps,
        seed=seed,
        registry=registry,
        counterions=Counterions(),
        min_distance=threshold,
    )
    assert report.substituents > 100
    contact = closest_contact(system, cutoff=3.0)
    assert contact is not None and contact.distance >= threshold
    assert check_residues(system, registry) == []


def test_stricter_threshold_skips_more_sites(crystal, registry):
    def run(threshold):
        step = Step("sulfate", Target(fraction=1.0), Scope(positions=("O3",)))
        system, report = functionalize(
            crystal, [step], seed=1, registry=registry, min_distance=threshold
        )
        contact = closest_contact(system, cutoff=4.0)
        assert contact is not None and contact.distance >= min(threshold, 1.5)
        return report.steps[0]

    loose, strict = run(1.5), run(2.2)
    assert strict.skipped_for_clashes > loose.skipped_for_clashes > 0
    assert strict.placed < loose.placed


# ------------------------------------------------------------------ chemistry
def test_sulfate_geometry_and_composition(chain, registry):
    step = Step("sulfate", Target(sites=((0, 3, "O6"),)))
    system, report = functionalize(chain, [step], seed=0, registry=registry)
    before, after = chain.formula(), system.formula()
    assert after["S"] == 1 and after["O"] == before["O"] + 3 and after["H"] == before["H"] - 1
    residue = 2
    assert system.res_mods[residue] == {"O6": "sulfate"}
    names = system.names[system.resindex == residue].tolist()
    assert names[-4:] == ["S6", "OS62", "OS63", "OS64"] and "HO6" not in names
    c6, o6, s = (atom(system, residue, n) for n in ("C6", "O6", "S6"))
    bonded = {frozenset(b) for b in system.bonds.tolist()}
    assert frozenset((o6, s)) in bonded
    for name in ("OS62", "OS63", "OS64"):
        assert frozenset((s, atom(system, residue, name))) in bonded
    # values of the cited geometry source
    assert np.linalg.norm(system.xyz[s] - system.xyz[o6]) == pytest.approx(1.632, abs=1e-4)
    assert angle(system.xyz[c6], system.xyz[o6], system.xyz[s]) == pytest.approx(116.093, abs=1e-2)
    assert report.net_charge == formal_charge(system, registry) == -1
    assert check_residues(system, registry) == []


def test_carboxylate_replaces_the_primary_alcohol(chain, registry):
    step = Step("carboxylate", Target(fraction=1.0))
    system, report = functionalize(chain, [step], seed=0, registry=registry)
    # Only a carbon with two hydrogens qualifies: one site per residue.
    assert report.steps[0].candidates == chain.n_residues
    assert report.ds_by_position == {"O6": 1.0}
    before, after = chain.formula(), system.formula()
    n = chain.n_residues
    assert after["C"] == before["C"]
    assert after["O"] == before["O"] + n and after["H"] == before["H"] - 3 * n
    names = system.names[system.resindex == 0].tolist()
    assert not {"O6", "HO6", "H61", "H62"} & set(names)
    c5, c6, oa, ob = (atom(system, 0, name) for name in ("C5", "C6", "O61", "O62"))
    xyz = system.xyz
    assert np.linalg.norm(xyz[oa] - xyz[c6]) == pytest.approx(1.252, abs=1e-4)
    assert np.linalg.norm(xyz[ob] - xyz[c6]) == pytest.approx(1.258, abs=1e-4)
    total = (
        angle(xyz[c5], xyz[c6], xyz[oa])
        + angle(xyz[c5], xyz[c6], xyz[ob])
        + angle(xyz[oa], xyz[c6], xyz[ob])
    )
    assert total == pytest.approx(360.0, abs=0.1)  # planar group
    assert report.net_charge == -n
    assert check_residues(system, registry) == []


def test_a_site_is_never_substituted_twice(chain, registry):
    first = Step("sulfate", Target(fraction=1.0), Scope(positions=("O6",)))
    again = Step("sulfate", Target(fraction=1.0), Scope(positions=("O6",)))
    other = Step("carboxylate", Target(fraction=1.0))
    system, report = functionalize(chain, [first, again, other], seed=0, registry=registry)
    assert [s.candidates for s in report.steps] == [6, 0, 0]
    assert report.substituents == 6
    with pytest.raises(ValueError, match="not available"):
        functionalize(
            system, [Step("sulfate", Target(sites=((0, 1, "O6"),)))], seed=0, registry=registry
        )
    with pytest.raises(ValueError, match="not available"):  # O4 of residue 1 is a linkage
        functionalize(
            chain, [Step("sulfate", Target(sites=((0, 2, "O4"),)))], seed=0, registry=registry
        )


def test_mixed_modifications(crystal, registry):
    steps = [
        Step("carboxylate", Target(ds=0.15), Scope(location="surface")),
        Step("sulfate", Target(ds=0.10), Scope(positions=("O2", "O3", "O6"), location="surface")),
    ]
    system, report = functionalize(crystal, steps, seed=5, registry=registry)
    assert report.ds_by_modification == pytest.approx(
        {"carboxylate": 0.15, "sulfate": 0.10}, abs=0.5 / crystal.n_residues
    )
    assert sum(report.ds_by_position.values()) == pytest.approx(report.degree_of_substitution)
    taken = set(report.steps[0].sites)
    assert not taken & set(report.steps[1].sites)
    assert check_residues(system, registry) == []


def test_the_input_is_not_changed(chain, registry):
    names, xyz = chain.names.copy(), chain.xyz.copy()
    functionalize(chain, [Step("sulfate", Target(count=2))], seed=0, registry=registry)
    assert chain.names.tolist() == names.tolist() and np.array_equal(chain.xyz, xyz)
    assert all(not m for m in chain.res_mods) and "functionalization" not in chain.provenance


# ------------------------------------------------------------- site selection
def test_selection_by_position_chain_and_residue(crystal, registry):
    scope = Scope(positions=("O2",), chains=(0, 3), residue_numbers=(2, 3, 4))
    _, report = functionalize(
        crystal,
        [Step("sulfate", Target(fraction=1.0), scope)],
        seed=0,
        registry=registry,
        min_distance=0.0,
    )
    assert sorted(report.steps[0].sites) == sorted((c, r, "O2") for c in (0, 3) for r in (2, 3, 4))


def test_selection_of_chain_ends(crystal, registry):
    def sites(end):
        step = Step("sulfate", Target(fraction=1.0), Scope(end=end), pattern="random")
        _, report = functionalize(crystal, [step], seed=0, registry=registry, min_distance=0.0)
        return report.steps[0].sites

    reducing, non_reducing = sites("reducing"), sites("non_reducing")
    assert {r for _, r, _ in reducing} == {8} and {r for _, r, _ in non_reducing} == {1}
    # The anomeric hydroxyl is free only at the reducing end, O4 only at the other.
    assert sum(label == "O1" for _, _, label in reducing) == crystal.n_chains
    assert not any(label == "O4" for _, _, label in reducing)
    assert sum(label == "O4" for _, _, label in non_reducing) == crystal.n_chains
    assert not any(label == "O1" for _, _, label in non_reducing)


def test_infinite_chains_have_no_ends(registry):
    system = build_crystal(
        "cellulose_Ibeta", Supercell(2, 2), repeats=2, periodic_chain=True, registry=registry
    )
    step = Step("sulfate", Target(fraction=1.0), Scope(end="reducing"))
    _, report = functionalize(system, [step], seed=0, registry=registry)
    assert report.steps[0].candidates == 0


def test_surface_and_bulk_partition_the_sites(crystal, registry):
    def sites(location):
        scope = Scope(positions=("O2", "O3", "O6"), location=location)
        step = Step("sulfate", Target(fraction=1.0), scope)
        _, report = functionalize(crystal, [step], seed=0, registry=registry, min_distance=0.0)
        return set(report.steps[0].sites)

    surface, bulk, everything = sites("surface"), sites("bulk"), sites("any")
    assert surface and bulk and not surface & bulk
    assert surface | bulk == everything
    assert len(everything) == 3 * crystal.n_residues
    # The six chains inside the hexagon have no exposed hydroxyl away from the ends.
    interior = {c for c in range(crystal.n_chains)} - {c for c, r, _ in surface if 2 <= r <= 7}
    assert len(interior) == 6


def test_fully_periodic_crystal_has_no_surface(registry):
    system = build_crystal(
        "cellulose_Ibeta",
        Supercell(2, 2, (True, True)),
        repeats=2,
        periodic_chain=True,
        registry=registry,
    )
    _, report = functionalize(
        system,
        [Step("sulfate", Target(ds=0.5), Scope(location="surface"))],
        seed=0,
        registry=registry,
    )
    assert report.steps[0].candidates == 0 and report.steps[0].shortfall == 16


@pytest.mark.parametrize(
    "hkl", [(1, 1, 0), (-1, -1, 0), (1, -1, 0), (-1, 1, 0), (1, 0, 0), (-1, 0, 0)]
)
def test_selection_by_crystal_face(crystal, registry, hkl):
    scope = Scope(faces=(hkl,))
    step = Step("sulfate", Target(fraction=1.0), scope)
    _system, report = functionalize(crystal, [step], seed=0, registry=registry)
    sites = report.steps[0].sites
    assert len(sites) >= 20
    normal = face_normal(crystal, hkl, registry)
    atom_chain = crystal.res_chain[crystal.resindex]
    height = np.array(
        [crystal.xyz[atom_chain == c].mean(axis=0) @ normal for c in range(crystal.n_chains)]
    )
    chains = {c for c, _, _ in sites}
    assert chains == set(np.nonzero(height >= height.max() - 1.5)[0].tolist())
    # no selected hydroxyl points back into the crystal
    centre = np.array(
        [crystal.xyz[crystal.resindex == r].mean(axis=0) for r in range(crystal.n_residues)]
    )
    for chain_index, number, label in sites:
        residue = int(
            np.nonzero((crystal.res_chain == chain_index) & (crystal.res_seq == number))[0][0]
        )
        oxygen = crystal.xyz[atom(crystal, residue, label)]
        assert (oxygen - centre[residue]) @ normal >= -1.0


@pytest.mark.parametrize(
    "crystal_id, cut, hkl, chains",
    [
        ("cellulose_Ibeta", HEXAGON, (1, 1, 0), 4),
        ("cellulose_Ibeta", HEXAGON, (1, -1, 0), 3),
        ("cellulose_Ialpha", ALPHA, (1, 0, 0), 3),
        ("cellulose_Ialpha", ALPHA, (0, -1, 0), 4),
    ],
)
def test_hydrophilic_faces_present_every_second_residue(registry, crystal_id, cut, hkl, chains):
    """Two-fold screw chains: on these faces half of the residues point out."""
    system = build_crystal(crystal_id, cut, dp=8, registry=registry)
    scope = Scope(positions=("O2", "O3", "O6"), faces=(hkl,))
    step = Step("sulfate", Target(fraction=1.0), scope)
    _, report = functionalize(system, [step], seed=0, registry=registry, min_distance=0.0)
    labels = [label for _, _, label in report.steps[0].sites]
    assert {label: labels.count(label) for label in set(labels)} == {
        "O2": 4 * chains,
        "O3": 4 * chains,
        "O6": 4 * chains,
    }


def test_opposite_faces_share_no_sites(crystal, registry):
    def sites(hkl):
        step = Step("sulfate", Target(fraction=1.0), Scope(faces=(hkl,)))
        _, report = functionalize(crystal, [step], seed=0, registry=registry, min_distance=0.0)
        return set(report.steps[0].sites)

    front, back = sites((1, 1, 0)), sites((-1, -1, 0))
    assert front and back and not front & back
    both = Scope(faces=((1, 1, 0), (-1, -1, 0)))
    _, report = functionalize(
        crystal,
        [Step("sulfate", Target(fraction=1.0), both)],
        seed=0,
        registry=registry,
        min_distance=0.0,
    )
    assert set(report.steps[0].sites) == front | back


def test_faces_need_a_crystal(chain, registry):
    step = Step("sulfate", Target(count=1), Scope(faces=((1, 1, 0),)))
    with pytest.raises(ValueError, match="crystal builder"):
        functionalize(chain, [step], seed=0, registry=registry)


# ------------------------------------------------------------------- patterns
def test_exact_site_list_and_replay(crystal, registry):
    wanted = ((0, 2, "O6"), (4, 5, "O2"), (17, 8, "O3"))
    _system, report = functionalize(
        crystal,
        [Step("sulfate", Target(sites=wanted))],
        seed=0,
        registry=registry,
        min_distance=0.0,
    )
    assert tuple(report.steps[0].sites) == wanted and report.steps[0].pattern == "exact"
    # The site list of a report reproduces a random build exactly.
    step = Step("sulfate", Target(ds=0.2), O6_SURFACE)
    random_build, random_report = functionalize(crystal, [step], seed=11, registry=registry)
    replay = Step("sulfate", Target(sites=tuple(random_report.steps[0].sites)))
    assert same(random_build, functionalize(crystal, [replay], seed=0, registry=registry)[0])


def test_uniform_pattern_spreads_the_groups(crystal, registry):
    def nearest(pattern):
        step = Step("sulfate", Target(count=20), O6_SURFACE, pattern=pattern)
        system, _ = functionalize(crystal, [step], seed=2, registry=registry)
        xyz = system.xyz[system.elements == "S"]
        gaps = np.linalg.norm(xyz[:, None] - xyz[None, :], axis=2)
        np.fill_diagonal(gaps, np.inf)
        return float(gaps.min(axis=1).mean()), float(gaps.min())

    uniform, random = nearest("uniform"), nearest("random")
    assert uniform[0] > 1.15 * random[0] and uniform[1] > random[1]


def test_blockwise_pattern_makes_runs(registry):
    long_chain = build_chain([RES] * 40, LINK, registry)
    scope = Scope(positions=("O6",))
    step = Step("sulfate", Target(count=12), scope, pattern="blockwise", block_length=4)
    _, report = functionalize(long_chain, [step], seed=4, registry=registry)
    numbers = sorted(r for _, r, _ in report.steps[0].sites)
    assert len(numbers) == 12
    breaks = sum(b - a != 1 for a, b in itertools.pairwise(numbers))
    assert breaks <= 3  # at most four runs
    step = Step("sulfate", Target(count=12), scope, pattern="random")
    _, report = functionalize(long_chain, [step], seed=4, registry=registry)
    numbers = sorted(r for _, r, _ in report.steps[0].sites)
    assert sum(b - a != 1 for a, b in itertools.pairwise(numbers)) > 3


def test_fraction_and_count_targets(crystal, registry):
    scope = Scope(positions=("O6",), faces=((1, 1, 0),))
    _, full = functionalize(
        crystal, [Step("sulfate", Target(fraction=1.0), scope)], seed=0, registry=registry
    )
    _, half = functionalize(
        crystal, [Step("sulfate", Target(fraction=0.5), scope)], seed=0, registry=registry
    )
    assert half.steps[0].placed == round(full.steps[0].candidates / 2)
    _, five = functionalize(
        crystal, [Step("sulfate", Target(count=5), scope)], seed=0, registry=registry
    )
    assert five.steps[0].placed == 5


# ---------------------------------------------------------------- counterions
@pytest.mark.parametrize("ion, per_ion", [("sodium", 1), ("potassium", 1), ("calcium", 2)])
def test_counterions_neutralize(crystal, registry, ion, per_ion):
    step = Step("sulfate", Target(count=30), O6_SURFACE)
    spec = Counterions(ion=ion)
    system, report = functionalize(crystal, [step], seed=1, registry=registry, counterions=spec)
    assert report.charge_before_counterions == -30
    assert report.counterions == {ion: 30 // per_ion}
    assert report.net_charge == formal_charge(system, registry) == 0
    ions = np.nonzero(system.res_defs[system.resindex] == ion)[0]
    assert len(ions) == 30 // per_ion
    assert system.n_chains == crystal.n_chains + 1
    rest = np.setdiff1d(np.arange(system.n_atoms), ions)
    gaps = np.linalg.norm(system.xyz[ions][:, None] - system.xyz[rest][None, :], axis=2)
    assert gaps.min() >= spec.clearance
    assert gaps.min(axis=1).max() <= spec.distance + 4.0  # each ion stays by a group
    ion_gaps = np.linalg.norm(system.xyz[ions][:, None] - system.xyz[ions][None, :], axis=2)
    np.fill_diagonal(ion_gaps, np.inf)
    assert ion_gaps.min() >= spec.clearance
    assert check_residues(system, registry) == []


def test_counterions_that_cannot_neutralize_are_refused(crystal, registry):
    odd = Step("sulfate", Target(count=3), O6_SURFACE)
    with pytest.raises(ValueError, match="cannot be neutralized exactly"):
        functionalize(crystal, [odd], seed=1, registry=registry, counterions=Counterions("calcium"))
    with pytest.raises(ValueError, match="cannot neutralize"):
        functionalize(
            crystal, [odd], seed=1, registry=registry, counterions=Counterions("chloride")
        )
    with pytest.raises(ValueError, match="not a single-atom ion"):
        functionalize(crystal, [odd], seed=1, registry=registry, counterions=Counterions(RES))


def test_no_charged_groups_means_no_ions(chain, registry):
    system, report = functionalize(
        chain,
        [Step("sulfate", Target(count=0))],
        seed=1,
        registry=registry,
        counterions=Counterions(),
    )
    assert report.counterions == {} and report.net_charge == 0
    assert system.n_atoms == chain.n_atoms


# ------------------------------------------------------------ periodic models
def test_infinite_crystal_surface(registry):
    """Chains bonded across the box: groups see their periodic images."""
    system = build_crystal(
        "cellulose_Ibeta", HEXAGON, repeats=2, periodic_chain=True, registry=registry
    )
    steps = [Step("sulfate", Target(fraction=1.0), Scope(location="surface"))]
    out, report = functionalize(system, steps, seed=1, registry=registry, counterions=Counterions())
    assert report.steps[0].placed > 60
    assert out.box is not None and np.any(out.bond_image != 0)
    contact = closest_contact(out, cutoff=3.0)
    assert contact is not None and contact.distance >= 1.5
    assert check_residues(out, registry) == []
    assert report.net_charge == 0


# --------------------------------------------------------------------- report
def test_report_contents(crystal, registry):
    steps = [Step("sulfate", Target(ds=0.1), O6_SURFACE, pattern="uniform")]
    system, report = functionalize(
        crystal, steps, seed=9, registry=registry, counterions=Counterions()
    )
    data = json.loads(json.dumps(report.to_dict()))
    assert data["seed"] == 9 and data["residues"] == crystal.n_residues
    step = data["steps"][0]
    assert step["modification"] == "sulfate" and step["pattern"] == "uniform"
    assert step["requested"] == {"ds": 0.1} and step["placed"] == len(step["sites"])
    assert step["achieved_ds"] == pytest.approx(0.1, abs=0.5 / crystal.n_residues)
    for chain_index, number, label in step["sites"]:
        residue = int(
            np.nonzero((crystal.res_chain == chain_index) & (crystal.res_seq == number))[0][0]
        )
        assert system.res_mods[residue][label] == "sulfate"
    text = report.summary()
    assert "sulfate" in text and "net charge +0" in text
    history = system.provenance["functionalization"]
    assert history[0]["seed"] == 9 and history[0]["steps"][0]["modification"] == "sulfate"
    json.dumps(history)


def test_modified_structure_survives_a_pdb_round_trip(chain, registry, tmp_path):
    system, _ = functionalize(
        chain,
        [Step("sulfate", Target(count=2))],
        seed=1,
        registry=registry,
        counterions=Counterions(),
    )
    write_pdb(system, tmp_path / "modified.pdb")
    again = read_pdb(tmp_path / "modified.pdb")
    assert again.names.tolist() == system.names.tolist()
    assert again.elements.tolist() == system.elements.tolist()
    assert np.allclose(again.xyz, system.xyz, atol=1e-3)


# ------------------------------------------------------------------- requests
def test_bad_requests_are_rejected(chain, registry):
    with pytest.raises(ValueError, match="exactly one"):
        Target()
    with pytest.raises(ValueError, match="exactly one"):
        Target(ds=0.1, count=3)
    with pytest.raises(ValueError):
        Target(fraction=1.5)
    with pytest.raises(ValueError):
        Target(ds=-0.1)
    with pytest.raises(ValueError, match="twice"):
        Target(sites=((0, 1, "O6"), (0, 1, "O6")))
    with pytest.raises(ValueError, match="bulk"):
        Scope(location="bulk", faces=((1, 0, 0),))
    with pytest.raises(ValueError, match="not a crystal face"):
        Scope(faces=((0, 0, 0),))
    with pytest.raises(ValueError, match="pattern"):
        Step("sulfate", Target(count=1), pattern="striped")  # type: ignore[arg-type]
    with pytest.raises(DefinitionError, match="nitrate"):
        functionalize(chain, [Step("nitrate", Target(count=1))], seed=0, registry=registry)


# ---------------------------------------------------------------- definitions
def modification(**changes):
    raw = {
        "kind": "modification",
        "id": "test_group",
        "name": "test group",
        "source": {"citation": "synthetic test fixture"},
        "geometry_source": {"citation": "synthetic test fixture"},
        "net_charge": 0,
        "removes": ["hydrogen"],
        "atoms": [
            {
                "name": "X{p}",
                "element": "C",
                "refs": ["oxygen", "carbon", "anchor"],
                "distance": 1.4,
                "angle": 110.0,
                "torsion": {"rotor": 0},
            }
        ],
    }
    raw.update(changes)
    return raw


def test_a_modification_is_added_by_a_definition_only(chain, registry, tmp_path):
    """A new group needs a definition file and no code."""
    import yaml

    from polysacc.defs import Registry

    (tmp_path / "group.yaml").write_text(yaml.safe_dump(modification()), encoding="utf-8")
    extended = Registry.default()
    extended.add_directory(tmp_path)
    system, report = functionalize(
        chain,
        [Step("test_group", Target(fraction=1.0), Scope(positions=("O2",)))],
        seed=0,
        registry=extended,
    )
    assert report.substituents == 6
    assert sorted(system.names[system.elements == "C"].tolist()).count("X2") == 6
    assert check_residues(system, extended) == []


@pytest.mark.parametrize(
    "changes, message",
    [
        ({"removes": ["oxygen"]}, "hydroxyl hydrogen must be removed"),
        ({"removes": ["hydrogen", "oxygen"]}, "neither a site role"),
        ({"atoms": []}, "no atoms"),
        ({"source": {}}, "source"),
    ],
)
def test_inconsistent_modification_is_rejected(changes, message):
    with pytest.raises(DefinitionError, match=message):
        parse_definition(modification(**changes))


def test_modification_with_unknown_reference_is_rejected():
    raw = modification()
    raw["atoms"][0]["refs"] = ["oxygen", "carbon", "nowhere"]
    with pytest.raises(DefinitionError, match="nowhere"):
        parse_definition(raw)


# ------------------------------------------------------------------- exposure
def test_exposure_of_simple_cases(chain, crystal):
    everything = np.arange(chain.n_atoms)
    fraction, direction = exposure(chain, everything)
    assert fraction.max() <= 1.0 and fraction[chain.elements == "O"].max() > 0.1
    lengths = np.linalg.norm(direction[fraction > 0], axis=1)
    assert np.allclose(lengths, 1.0)
    # ring carbons in the middle of a crystal are fully buried
    inner = np.nonzero((crystal.names == "C3") & (crystal.res_seq[crystal.resindex] == 4))[0]
    buried, _ = exposure(crystal, inner)
    assert np.sum(buried == 0.0) >= 6


# ------------------------------------------------------- neutral substituents
def test_methyl_ether(chain, crystal, registry):
    system, report = functionalize(
        chain, [Step("methyl", Target(sites=((0, 2, "O2"),)))], seed=0, registry=registry
    )
    before, after = chain.formula(), system.formula()
    assert after["C"] == before["C"] + 1 and after["H"] == before["H"] + 2
    assert after["O"] == before["O"] and report.net_charge == 0
    c2, o2, cm = (atom(system, 1, name) for name in ("C2", "O2", "CM2"))
    xyz = system.xyz
    assert np.linalg.norm(xyz[cm] - xyz[o2]) == pytest.approx(1.4222, abs=1e-4)
    assert angle(xyz[c2], xyz[o2], xyz[cm]) == pytest.approx(112.11, abs=1e-2)
    hydrogens = [atom(system, 1, name) for name in ("HM21", "HM22", "HM23")]
    for i, h in enumerate(hydrogens):
        assert 1.05 < np.linalg.norm(xyz[h] - xyz[cm]) < 1.16
        for other in hydrogens[i + 1 :]:
            assert 100.0 < angle(xyz[h], xyz[cm], xyz[other]) < 120.0
    assert check_residues(system, registry) == []

    surface = Scope(positions=("O2", "O3", "O6"), location="surface")
    big, big_report = functionalize(
        crystal, [Step("methyl", Target(ds=0.5), surface)], seed=3, registry=registry
    )
    assert big_report.degree_of_substitution == pytest.approx(0.5)
    contact = closest_contact(big, cutoff=3.0)
    assert contact is not None and contact.distance >= 1.5


def test_acetate_ester(chain, crystal, registry):
    system, report = functionalize(
        chain, [Step("acetyl", Target(sites=((0, 3, "O6"),)))], seed=0, registry=registry
    )
    before, after = chain.formula(), system.formula()
    assert after["C"] == before["C"] + 2 and after["H"] == before["H"] + 2
    assert after["O"] == before["O"] + 1 and report.net_charge == 0
    c6, o6, cx, ox, cy = (atom(system, 2, name) for name in ("C6", "O6", "CX6", "OX6", "CY6"))
    xyz = system.xyz
    assert np.linalg.norm(xyz[cx] - xyz[o6]) == pytest.approx(1.3318, abs=1e-4)
    assert np.linalg.norm(xyz[ox] - xyz[cx]) == pytest.approx(1.2093, abs=1e-4)
    assert np.linalg.norm(xyz[cy] - xyz[cx]) == pytest.approx(1.5147, abs=1e-4)
    # the carbonyl carbon is planar, and the carbonyl oxygen is on the side of C6
    around = (
        angle(xyz[o6], xyz[cx], xyz[ox])
        + angle(xyz[o6], xyz[cx], xyz[cy])
        + angle(xyz[ox], xyz[cx], xyz[cy])
    )
    assert around == pytest.approx(360.0, abs=2.5)
    assert dihedral(xyz[c6], xyz[o6], xyz[cx], xyz[ox]) == pytest.approx(1.15, abs=1e-2)
    assert abs(dihedral(xyz[c6], xyz[o6], xyz[cx], xyz[cy])) > 165.0
    bonded = {frozenset(b) for b in system.bonds.tolist()}
    for pair in ((o6, cx), (cx, ox), (cx, cy), (cy, atom(system, 2, "HY61"))):
        assert frozenset(pair) in bonded
    assert check_residues(system, registry) == []

    surface = Scope(positions=("O2", "O3", "O6"), location="surface")
    big, big_report = functionalize(
        crystal, [Step("acetyl", Target(ds=0.3), surface)], seed=3, registry=registry
    )
    assert big_report.degree_of_substitution == pytest.approx(0.3, abs=0.5 / crystal.n_residues)
    contact = closest_contact(big, cutoff=3.0)
    assert contact is not None and contact.distance >= 1.5


def test_surface_residues_of_a_crystal(registry):
    """In a crystal cut along (110) and (1-10) the surface residues are those
    of the outer chains plus the two end residues of every inner chain."""
    from polysacc.chem import surface_residues

    section = Faces((Face((1, 1, 0), 6), Face((1, -1, 0), 6)))
    system = build_crystal("cellulose_Ibeta", section, dp=12, registry=registry)
    surface = surface_residues(system, registry)
    assert system.n_chains == 36 and int(surface.sum()) == 20 * 12 + 16 * 2
    per_chain = np.bincount(system.res_chain[surface], minlength=36)
    assert sorted(set(per_chain.tolist())) == [2, 12]
    # a molecule on its own is all surface; a crystal without faces has none
    single = build_chain([RES] * 6, LINK, registry)
    assert surface_residues(single, registry).all()
    bulk = build_crystal(
        "cellulose_Ibeta", Supercell(2, 2, (True, True)), repeats=2, periodic_chain=True,
        registry=registry,
    )  # fmt: skip
    assert not surface_residues(bulk, registry).any()


def test_surface_degree_of_substitution(crystal, registry):
    """Eyley and Thielemans 2014: substituents per surface residue. About one
    hydroxyl of each kind points out for every two surface residues, so one
    position alone cannot go far beyond 0.5."""
    from polysacc.chem import surface_residues
    from polysacc.core.elements import atomic_weight

    n_surface = int(surface_residues(crystal, registry).sum())
    step = Step("sulfate", Target(surface_ds=0.2), O6_SURFACE)
    system, report = functionalize(crystal, [step], seed=3, registry=registry)
    wanted = round(0.2 * n_surface)
    assert report.surface_residues == n_surface and report.steps[0].target_count == wanted
    assert report.substituents == wanted and report.steps[0].shortfall == 0
    assert report.surface_ds == pytest.approx(wanted / n_surface)
    assert report.surface_ds_by_modification == {"sulfate": report.surface_ds}
    assert report.surface_ds > report.degree_of_substitution
    assert 0.35 < report.surface_sites["O6"] / n_surface < 0.6
    assert report.surface_sites["O6"] == report.steps[0].candidates
    # content per mass of the modified polymer
    mass = sum(atomic_weight(str(e)) for e in system.elements)
    assert report.content_mmol_per_kg["sulfate"] == pytest.approx(1.0e6 * wanted / mass)
    sulfur = 100.0 * wanted * atomic_weight("S") / mass
    assert report.element_wt_percent == {"S": pytest.approx(sulfur)}
    assert "surface degree of substitution" in report.summary()

    # more than the surface holds: reported, not hidden
    step = Step("sulfate", Target(surface_ds=1.0), O6_SURFACE)
    _, report = functionalize(crystal, [step], seed=3, registry=registry)
    assert report.steps[0].shortfall > 0 and report.surface_ds < 0.6

    with pytest.raises(ValueError, match="limit the scope to the surface"):
        Step("sulfate", Target(surface_ds=0.2), Scope(positions=("O6",)))
    with pytest.raises(ValueError, match="cannot be negative"):
        Target(surface_ds=-0.1)


def test_counterions_answer_charged_residues(registry):
    """A chain of uronate residues is charged as built: counterions are placed
    for its residues as for added groups, next to the carboxylate."""
    from polysacc.build import build_glycan

    pectin = build_glycan("{DGalpAa1-4}5DGalpAa1-OH", registry)
    assert formal_charge(pectin, registry) == -6
    system, report = functionalize(
        pectin, [], seed=1, registry=registry, counterions=Counterions("sodium")
    )
    assert report.charge_before_counterions == -6 and report.counterions == {"sodium": 6}
    assert report.net_charge == 0 and formal_charge(system, registry) == 0
    ions = system.xyz[-6:]
    carbons = pectin.xyz[pectin.names == "C6"]
    nearest = np.linalg.norm(ions[:, None, :] - carbons[None, :, :], axis=2).min(axis=1)
    assert nearest.max() < 9.0 and closest_contact(system).distance > 1.5
    # calcium takes two residues each; a sulfate added on top is counted with them
    _, report = functionalize(
        pectin, [], seed=1, registry=registry, counterions=Counterions("calcium")
    )
    assert report.counterions == {"calcium": 3}
    step = Step("sulfate", Target(count=2), Scope(positions=("O2",)))
    _, report = functionalize(
        pectin, [step], seed=1, registry=registry, counterions=Counterions("sodium")
    )
    assert report.counterions == {"sodium": 8} and report.net_charge == 0


def test_surface_charge_density(registry):
    """Charge of the polymer per solvent-accessible area and per area of the
    convex hull, both taken on the structure before the run."""
    from scipy.spatial import ConvexHull

    from polysacc.chem.exposure import accessible_area, exposure
    from polysacc.core.elements import vdw_radius

    crystal = build_crystal("cellulose_Ibeta", HEXAGON, dp=6, registry=registry)
    step = Step("sulfate", Target(count=10), O6_SURFACE)
    _, report = functionalize(
        crystal, [step], seed=2, registry=registry, counterions=Counterions("sodium")
    )
    atoms = np.arange(crystal.n_atoms)
    fraction, _ = exposure(crystal, atoms)
    area = accessible_area(crystal, atoms, fraction) / 100.0
    hull = ConvexHull(crystal.xyz).area / 100.0
    assert report.charge_before_counterions == -10 and report.net_charge == 0
    assert report.surface_area_nm2 == pytest.approx(area)
    assert report.surface_charge_e_per_nm2 == pytest.approx(-10 / area)
    assert report.envelope_area_nm2 == pytest.approx(hull)
    assert report.envelope_charge_e_per_nm2 == pytest.approx(-10 / hull)
    # the accessible surface lies outside the atoms and follows their roughness
    assert hull < area < 2.0 * hull
    assert "e/nm2" in report.summary() and "smooth outer shape" in report.summary()
    # one isolated atom exposes its whole sphere
    lone = crystal.select(np.arange(crystal.n_atoms) == 0)
    fraction, _ = exposure(lone, np.array([0]))
    radius = 1.4 + vdw_radius(str(lone.elements[0]))
    assert accessible_area(lone, np.array([0]), fraction) == pytest.approx(4 * np.pi * radius**2)


def test_outer_shape_of_periodic_structures(registry):
    """A rod of infinite chains has its sides, a slab its two faces, and a
    crystal that fills space no outer shape at all."""
    from scipy.spatial import ConvexHull

    from polysacc.chem.exposure import envelope_area

    rod = build_crystal(
        "cellulose_Ibeta", HEXAGON, repeats=3, periodic_chain=True, registry=registry
    )
    step = Step("sulfate", Target(count=4), O6_SURFACE)
    _, report = functionalize(rod, [step], seed=2, registry=registry)
    assert report.surface_area_nm2 > 0 and report.surface_charge_e_per_nm2 < 0
    # the outline of the cross-section times the length along the chains
    length = float(np.linalg.norm(rod.box.matrix[2]))
    outline = ConvexHull(rod.xyz[:, :2]).area
    assert report.envelope_area_nm2 == pytest.approx(outline * length / 100.0, rel=1e-6)
    assert report.envelope_charge_e_per_nm2 == pytest.approx(-4 / report.envelope_area_nm2)
    # a finite rod of the same cross-section has its two ends as well
    finite = build_crystal("cellulose_Ibeta", HEXAGON, repeats=3, registry=registry)
    sides = (
        envelope_area(finite, np.arange(finite.n_atoms)) - 2 * ConvexHull(finite.xyz[:, :2]).volume
    )
    assert sides == pytest.approx(outline * length, rel=0.1)

    sheet = build_crystal(
        "cellulose_Ibeta", slab((1, 1, 0), 3, 3), repeats=3, periodic_chain=True,
        up=(1, 1, 0), registry=registry,
    )  # fmt: skip
    matrix = sheet.box.matrix
    faces = 2 * matrix[0, 0] * matrix[1, 1]  # a along x, b in the xy plane
    assert envelope_area(sheet, np.arange(sheet.n_atoms)) == pytest.approx(faces)
    # rougher than flat: the accessible area of the slab is larger
    _, report = functionalize(sheet, [step], seed=2, registry=registry)
    assert report.surface_area_nm2 > report.envelope_area_nm2 > 0

    bulk = build_crystal(
        "cellulose_Ibeta", Supercell(2, 2, (True, True)), repeats=2, periodic_chain=True,
        registry=registry,
    )  # fmt: skip
    assert envelope_area(bulk, np.arange(bulk.n_atoms)) == 0.0


def test_charge_density_per_the_faces_that_carry_the_groups(registry):
    """Where every step names crystal faces, the outer area is that of those
    faces: one face of a slab, both when both are named, the sides of a rod."""
    from polysacc.chem.exposure import face_area

    sheet = build_crystal(
        "cellulose_Ibeta", slab((1, 1, 0), 3, 3), repeats=3, periodic_chain=True,
        up=(1, 1, 0), registry=registry,
    )  # fmt: skip
    one_face = sheet.box.matrix[0, 0] * sheet.box.matrix[1, 1] / 100.0

    def report(faces, system=sheet):
        scope = Scope(positions=("O6",), faces=faces, location="surface" if not faces else "any")
        return functionalize(
            system, [Step("sulfate", Target(fraction=0.5), scope)], seed=1, registry=registry
        )[1]

    top, both, anywhere = report(((1, 1, 0),)), report(((1, 1, 0), (-1, -1, 0))), report(None)
    assert top.envelope_faces == [[1, 1, 0]]
    assert top.envelope_area_nm2 == pytest.approx(one_face)
    assert top.envelope_charge_e_per_nm2 == pytest.approx(top.charge_before_counterions / one_face)
    assert both.envelope_faces == [[1, 1, 0], [-1, -1, 0]]
    assert both.envelope_area_nm2 == pytest.approx(2 * one_face)
    assert both.charge_before_counterions == 2 * top.charge_before_counterions
    assert both.envelope_charge_e_per_nm2 == pytest.approx(top.envelope_charge_e_per_nm2)
    assert anywhere.envelope_faces == [] and anywhere.envelope_area_nm2 == pytest.approx(
        2 * one_face
    )
    assert "per area of the faces (1 1 0) that the groups were put on" in top.summary()
    # a face the slab does not have: nothing is placed and the whole shape is kept
    side = report(((1, -1, 0),))
    assert side.substituents == 0 and side.envelope_faces == []

    faces = Faces((Face((1, 1, 0), 5), Face((1, -1, 0), 5)))
    for rod in (
        build_crystal("cellulose_Ibeta", faces, repeats=3, periodic_chain=True, registry=registry),
        build_crystal("cellulose_Ibeta", faces, dp=6, registry=registry),
    ):
        atoms = np.arange(rod.n_atoms)
        whole = report(None, rod).envelope_area_nm2
        four = [(1, 1, 0), (-1, -1, 0), (1, -1, 0), (-1, 1, 0)]
        areas = [face_area(rod, atoms, face_normal(rod, hkl, registry)) / 100.0 for hkl in four]
        # an estimate for a small crystal, whose corners are rounded: opposite
        # faces are alike, and the four sides are most of the shape
        assert areas[0] == pytest.approx(areas[1], rel=0.3)
        assert areas[2] == pytest.approx(areas[3], rel=0.3)
        assert 0.5 * whole < sum(areas) < whole
        assert report(((1, 1, 0),), rod).envelope_area_nm2 == pytest.approx(areas[0])
