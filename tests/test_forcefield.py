"""Phase 4: force-field import and assignment.

Two kinds of tests. Those marked "synthetic" use a small made-up force field
written out below, so that the reader and the assignment logic are tested
everywhere, including CI. ITS NUMBERS ARE INVENTED FOR TESTING AND MEAN
NOTHING PHYSICALLY. Those that take the ``charmm36`` fixture use the real
CHARMM36 files and are skipped where the files are not installed (they are
not part of the repository; see README).
"""

from __future__ import annotations

from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np
import pytest
import yaml

from polysacc.build import Face, Faces, Supercell, build_chain, build_crystal
from polysacc.chem import Counterions, Scope, Step, Target, formal_charge, functionalize
from polysacc.defs import ModificationDef, Registry
from polysacc.ff import (
    ForceField,
    ForceFieldFileError,
    IncompleteTopologyError,
    assign,
    forcefield_directory,
    load_forcefield,
    read_amber_file,
    read_charmm_file,
)

RES, LINK = "bDGlcp", "b14"
REPO = Path(__file__).resolve().parents[1]
HEXAGON = Faces((Face((1, 1, 0), 4), Face((1, -1, 0), 5), Face((1, 0, 0), 6)))

# ----------------------------------------------------------------- synthetic
SYNTHETIC_RTF = """* synthetic test force field - invented numbers, not for simulation
*
36 1
MASS -1 CT 12.011 C ! carbon
MASS -1 HC 1.008 H
MASS -1 OH 15.999 O
MASS -1 HO 1.008 H
MASS -1 OE 15.999 O
MASS -1 SU 32.06 S
MASS -1 OS 15.999 O
MASS -1 SOD 22.98977 NA
AUTO ANGLE DIHE

RESI BGLC 0.000 ! same atom names as the residue definition
GROUP
ATOM C1 CT 0.2
ATOM H1 HC 0.1
ATOM O1 OH -0.6
ATOM HO1 HO 0.4
ATOM C5 CT 0.1
ATOM H5 HC 0.1
ATOM O5 OE -0.4
ATOM C2 CT 0.1
ATOM H2 HC 0.1
ATOM O2 OH -0.6
ATOM HO2 HO 0.4
ATOM C3 CT 0.1
ATOM H3 HC 0.1
ATOM O3 OH -0.6
ATOM HO3 HO 0.4
ATOM C4 CT 0.1
ATOM H4 HC 0.1
ATOM O4 OH -0.6
ATOM HO4 HO 0.4
ATOM C6 CT 0.1
ATOM H61 HC 0.1
ATOM H62 HC 0.1
ATOM O6 OH -0.6
ATOM HO6 HO 0.4
BOND C1 O1 C1 H1 O1 HO1 C1 O5 C1 C2
BOND C2 H2 C2 O2 O2 HO2 C2 C3 C3 H3 -
     C3 O3 O3 HO3 C3 C4 C4 H4 C4 O4
BOND O4 HO4 C4 C5 C5 H5 C5 C6 C6 H61
BOND C6 H62 C6 O6 O6 HO6 C5 O5
IC O1 C2 *C1 H1 1.39 110.9 120.1 104.6 1.08
PATCHING FIRST NONE LAST NONE

RESI SOD 1.00
GROUP
ATOM SOD SOD 1.00

PRES 14bb 0.00 ! two-residue patch
dele atom 1HO4
dele atom 2HO1
dele atom 2O1
ATOM 1C4 CT 0.1
ATOM 1O4 OE -0.4
ATOM 2C1 CT 0.2
BOND 1O4 2C1

PRES 6TSUF -1.00
dele atom HO6
ATOM C6 CT 0.1
ATOM O6 OE -0.4
ATOM S6 SU 1.6
ATOM OS62 OS -0.8
ATOM OS63 OS -0.8
ATOM OS64 OS -0.8
BOND O6 S6 OS62 S6 OS63 S6 OS64 S6
IMPR S6 O6 OS62 OS63

PRES 6TBAD -1.00 ! charges do not add up to -1
dele atom HO6
ATOM C6 CT 0.1
ATOM O6 OE -0.4
ATOM S6 SU 1.5
ATOM OS62 OS -0.8
ATOM OS63 OS -0.8
ATOM OS64 OS -0.8
BOND O6 S6 OS62 S6 OS63 S6 OS64 S6
END
"""

SYNTHETIC_PRM = """* synthetic test parameters - invented numbers, not for simulation
*
ATOMS
MASS -1 CT 12.011
BONDS
CT CT 200.0 1.53 ! comment
CT HC 300.0 1.10
CT OH 350.0 1.42
OH HO 500.0 0.96
CT OE 350.0 1.43
OE SU 250.0 1.60
SU OS 500.0 1.45
ANGLES
CT CT CT 50.0 110.0
CT CT HC 35.0 110.0 20.0 2.18
CT CT OH 60.0 110.0
CT CT OE 60.0 110.0
HC CT HC 35.0 109.0
HC CT OH 45.0 109.0
HC CT OE 45.0 109.0
OH CT OE 80.0 108.0
OE CT OE 80.0 108.0
CT OH HO 55.0 108.0
CT OE CT 90.0 112.0
CT OE SU 15.0 109.0
OE SU OS 85.0 98.0
OS SU OS 130.0 109.5
DIHEDRALS
X CT CT X 0.2 3 0.0
X CT OH X 0.15 3 0.0
X CT OE X 0.3 3 0.0
OE CT CT OH 1.0 1 180.0
OE CT CT OH 0.5 2 0.0
OE CT CT OH 0.1 3 0.0
IMPROPER
SU X X OS 10.0 0 0.0
NONBONDED nbxmod 5 atom cdiel fshift vatom vdistance vfswitch -
cutnb 14.0 ctofnb 12.0 ctonnb 10.0 eps 1.0 e14fac 1.0 wmin 1.5
CT 0.0 -0.03 2.0 0.0 -0.01 1.9
HC 0.0 -0.03 1.3
OH 0.0 -0.19 1.76
HO 0.0 -0.04 0.22
OE 0.0 -0.10 1.65
SU 0.0 -0.47 2.1
OS 0.0 -0.12 1.7
SOD 0.0 -0.04 1.4
NBFIX
SOD OS -0.07 3.2
SOD XX -0.07 3.2
END
"""

# X OE SU X is left out of the standard files on purpose; a user file adds it.
USER_STR = """* user parameters for the test
*
read param card flex append
* title
*
DIHEDRALS
X OE SU X 0.25 3 0.0
END
return
"""


@pytest.fixture
def synthetic(tmp_path) -> ForceField:
    """The made-up force field, registered under the id the definitions map to."""
    (tmp_path / "test.rtf").write_text(SYNTHETIC_RTF, encoding="utf-8")
    (tmp_path / "test.prm").write_text(SYNTHETIC_PRM, encoding="utf-8")
    (tmp_path / "user.str").write_text(USER_STR, encoding="utf-8")
    forcefield = ForceField("charmm36", "charmm")
    read_charmm_file(forcefield, tmp_path / "test.rtf")
    read_charmm_file(forcefield, tmp_path / "test.prm")
    forcefield.extra = tmp_path / "user.str"  # type: ignore[attr-defined]
    return forcefield


@pytest.fixture(scope="module")
def chain(registry):
    return build_chain([RES] * 4, LINK, registry)


def test_reader_understands_the_file_format(synthetic):
    ff = synthetic
    assert set(ff.types) == {"CT", "HC", "OH", "HO", "OE", "SU", "OS", "SOD"}
    assert ff.types["SOD"].element == "Na" and ff.types["CT"].mass == 12.011
    glucose = ff.residues["BGLC"]
    assert len(glucose.atoms) == 24 and glucose.atoms["O5"] == ("OE", -0.4)
    assert len(glucose.bonds) == 24  # a continuation line is joined
    link = ff.patches["14BB"]
    assert link.is_patch and link.deletes == ["1HO4", "2HO1", "2O1"]
    assert link.bonds == [("1O4", "2C1")]
    assert ff.patches["6TSUF"].impropers == [("S6", "O6", "OS62", "OS63")]
    # parameters are found in either direction
    assert ff.bond("HC", "CT") == ff.bond("CT", "HC") and ff.bond("CT", "HC").b0 == 1.10
    assert ff.angle("HC", "CT", "CT").k_ub == 20.0 and ff.angle("CT", "CT", "CT").k_ub == 0.0
    # lines with different multiplicity add up; a full match beats a wildcard
    assert [t.n for t in ff.dihedral("OH", "CT", "CT", "OE")] == [1, 2, 3]
    assert [t.k for t in ff.dihedral("HC", "CT", "CT", "HC")] == [0.2]
    assert ff.dihedral("CT", "OE", "SU", "OS") is None
    assert ff.improper("SU", "OE", "OS", "OS").k == 10.0
    assert ff.nonbonded["CT"].epsilon_14 == -0.01 and ff.nonbonded["HC"].epsilon_14 is None
    assert ff.pair("OS", "SOD").rmin == 3.2
    assert [f.name for f in ff.files] == ["test.rtf", "test.prm"]
    assert all(len(f.sha1) == 40 and not f.user_supplied for f in ff.files)


def test_reader_rejects_what_it_cannot_read(tmp_path):
    ff = ForceField("x", "charmm")
    with pytest.raises(ForceFieldFileError, match="not found"):
        read_charmm_file(ff, tmp_path / "missing.rtf")
    bad = tmp_path / "bad.rtf"
    bad.write_text("RESI A 0.0\nATOM C1 CT\n", encoding="utf-8")
    with pytest.raises(ForceFieldFileError, match="line 2"):
        read_charmm_file(ff, bad)
    bad.write_text("RESI A 0.0\nFROB C1\n", encoding="utf-8")
    with pytest.raises(ForceFieldFileError, match="FROB"):
        read_charmm_file(ff, bad)
    prm = tmp_path / "bad.prm"
    prm.write_text("BONDS\nCT CT abc 1.5\n", encoding="utf-8")
    with pytest.raises(ForceFieldFileError, match="bonds line"):
        read_charmm_file(ff, prm)
    other = tmp_path / "file.txt"
    other.write_text("", encoding="utf-8")
    with pytest.raises(ForceFieldFileError, match="unknown file type"):
        read_charmm_file(ff, other)


def test_unsupported_residue_features_are_recorded(tmp_path):
    path = tmp_path / "lp.rtf"
    path.write_text(
        "MASS -1 CT 12.011 C\nRESI LP 0.0\nATOM C1 CT 0.0\nLONEPAIR bisector LP1 C1 C2 C3\n",
        encoding="utf-8",
    )
    ff = ForceField("x", "charmm")
    read_charmm_file(ff, path)
    assert ff.residues["LP"].unsupported == ["lone pairs"]


def test_plain_chain_gets_a_complete_topology(synthetic, chain, registry):
    typed, topology = assign(chain, synthetic, registry=registry)
    assert topology.complete and "complete" in topology.report()
    assert not np.any(typed.types == "") and not np.any(np.isnan(typed.charges))
    assert np.all(np.isnan(chain.charges))  # the input is unchanged
    assert typed.provenance["forcefield"]["complete"] is True
    assert topology.patches == [("14BB", (1, 0)), ("14BB", (2, 1)), ("14BB", (3, 2))]
    assert topology.net_charge == pytest.approx(0.0, abs=1e-9)
    assert topology.formal_charge == 0 and len(topology.molecule_charges) == 1
    # the glycosidic oxygen takes the type and charge of the patch
    o4 = np.nonzero((typed.resindex == 1) & (typed.names == "O4"))[0][0]
    assert typed.types[o4] == "OE" and typed.charges[o4] == pytest.approx(-0.4)
    free = np.nonzero((typed.resindex == 0) & (typed.names == "O4"))[0][0]
    assert typed.types[free] == "OH"
    # every angle and dihedral of the bond graph is there, once
    neighbors = chain.neighbors()
    assert len(topology.angles) == sum(len(n) * (len(n) - 1) // 2 for n in neighbors)
    expected = sum(
        (len(neighbors[i]) - 1) * (len(neighbors[j]) - 1) for i, j in chain.bonds.tolist()
    )
    assert len(topology.dihedrals) == expected  # no three-membered rings here
    assert len({tuple(d) for d in topology.dihedrals.tolist()}) == expected
    assert np.all(topology.bond_index >= 0) and np.all(topology.dihedral_index >= 0)
    types, bond = topology.bond_parameters[int(topology.bond_index[0])]
    assert bond == synthetic.bond(*types)
    assert set(topology.nonbonded) == {"CT", "HC", "OH", "HO", "OE"}
    assert topology.masses.sum() == pytest.approx(chain.mass(), rel=1e-3)


@pytest.mark.parametrize("crystal", ["cellulose_Ibeta", "cellulose_II"])
def test_periodic_crystal_gets_a_complete_topology(synthetic, registry, crystal):
    system = build_crystal(
        crystal, Supercell(2, 2, (True, True)), repeats=2, periodic_chain=True, registry=registry
    )
    _typed, topology = assign(system, synthetic, registry=registry)
    assert topology.complete
    assert len(topology.patches) == system.n_residues  # one linkage per residue
    assert len(topology.molecule_charges) == system.n_chains
    assert np.allclose(topology.residue_charges, 0.0)  # every residue donates and accepts
    assert topology.net_charge == pytest.approx(0.0, abs=1e-9)


def test_missing_parameters_are_reported_with_their_atoms(synthetic, chain, registry):
    step = Step("sulfate", Target(sites=((0, 2, "O6"),)))
    system, _ = functionalize(chain, [step], seed=0, registry=registry, counterions=Counterions())
    with pytest.raises(IncompleteTopologyError) as caught:
        assign(system, synthetic, registry=registry)
    topology = caught.value.topology
    assert not topology.complete and topology.problems == []
    assert [(m.kind, m.types) for m in topology.missing] == [("dihedral", ("CT", "OE", "SU", "OS"))]
    atoms = topology.missing[0].atoms
    assert len(atoms) == 3  # C6-O6-S6-OS62/63/64
    assert {str(system.names[a]) for quad in atoms for a in quad} == {
        "C6", "O6", "S6", "OS62", "OS63", "OS64"
    }  # fmt: skip
    text = str(caught.value)
    assert "INCOMPLETE" in text and "no dihedral parameters for CT-OE-SU-OS" in text
    assert "S6 (chain A, residue 2 BGC" in text
    # the caller may accept the incomplete topology explicitly
    typed, same = assign(system, synthetic, registry=registry, allow_incomplete=True)
    assert not same.complete and typed.provenance["forcefield"]["complete"] is False
    assert int(np.sum(same.dihedral_index < 0)) == 3


def test_user_supplied_parameters_complete_the_topology(synthetic, chain, registry):
    step = Step("sulfate", Target(sites=((0, 2, "O6"),)))
    system, report = functionalize(
        chain, [step], seed=0, registry=registry, counterions=Counterions()
    )
    read_charmm_file(synthetic, synthetic.extra, user_supplied=True)  # type: ignore[attr-defined]
    typed, topology = assign(system, synthetic, registry=registry)
    assert topology.complete
    assert "USER-SUPPLIED parameter files: user.str" in topology.report()
    assert [f.name for f in topology.files if f.user_supplied] == ["user.str"]
    # charges: the group carries -1, the sodium +1
    assert topology.formal_charge == formal_charge(system, registry) == report.net_charge == 0
    assert sorted(np.round(topology.molecule_charges, 6).tolist()) == [-1.0, 1.0]
    sodium = np.nonzero(typed.elements == "Na")[0][0]
    assert typed.types[sodium] == "SOD" and topology.atom_names[sodium] == "SOD"
    assert topology.residue_names[typed.resindex[sodium]] == "SOD"
    assert topology.pairs == {("SOD", "OS"): synthetic.pair("SOD", "OS")}
    assert len(topology.impropers) == 1
    assert [str(typed.names[a]) for a in topology.impropers[0]] == ["S6", "O6", "OS62", "OS63"]
    assert topology.improper_parameters[0][1].k == 10.0


def test_modification_without_parameters_is_refused(synthetic, chain, registry):
    """The synthetic force field has no patch for acetyl or for sulfate at O2."""
    for modification, site, message in (
        ("acetyl", "O6", "patch 6TAC (modification acetyl at O6) is not in the files"),
        ("sulfate", "O2", "patch 2BSUF (modification sulfate at O2) is not in the files"),
        ("acetyl", "O1", "modification acetyl at site O1 has no parameters in force field"),
    ):
        number = 4 if site == "O1" else 2
        step = Step(modification, Target(sites=((0, number, site),)))
        system, _ = functionalize(chain, [step], seed=0, registry=registry)
        with pytest.raises(IncompleteTopologyError) as caught:
            assign(system, synthetic, registry=registry)
        text = str(caught.value)
        assert message in text and f"chain A, residue {number} BGC" in text
        assert "no atom type for" in text  # the atoms of the group stay untyped
        assert "sites with parameters: O2, O3, O4, O6" in text or site != "O1"


def test_wrong_charges_and_elements_are_caught(synthetic, chain, registry, tmp_path):
    raw = yaml.safe_load(
        (REPO / "src/polysacc/data/modifications/sulfate.yaml").read_text(encoding="utf-8")
    )
    raw["id"] = "badsulfate"
    raw["forcefields"] = {"charmm36": {"O6": {"patch": "6TBAD"}}}
    (tmp_path / "bad.yaml").write_text(yaml.safe_dump(raw), encoding="utf-8")
    extended = Registry.default()
    extended.add_directory(tmp_path)
    step = Step("badsulfate", Target(sites=((0, 2, "O6"),)))
    system, _ = functionalize(chain, [step], seed=0, registry=extended)
    read_charmm_file(synthetic, synthetic.extra, user_supplied=True)  # type: ignore[attr-defined]
    with pytest.raises(IncompleteTopologyError, match=r"has charge -1\.1000 in the force field"):
        assign(system, synthetic, registry=extended)

    synthetic.patches["6TBAD"].atoms["S6"] = ("OS", 1.6)  # an oxygen type on sulfur
    with pytest.raises(IncompleteTopologyError, match="element S but atom type OS is for O"):
        assign(system, synthetic, registry=extended)


def test_structure_and_force_field_must_agree_on_the_atoms(synthetic, chain, registry):
    # a hydrogen the linkage patch removes is still there
    broken = build_chain([RES] * 2, LINK, registry)
    del synthetic.patches["14BB"].deletes[:]
    synthetic.patches["14BB"].deletes.append("1O6")
    with pytest.raises(IncompleteTopologyError, match="removes atom O6, but the structure has it"):
        assign(broken, synthetic, registry=registry)
    # a residue atom the force field does not know
    del synthetic.residues["BGLC"].atoms["H62"]
    with pytest.raises(IncompleteTopologyError, match="no atom type for H62"):
        assign(chain, synthetic, registry=registry)
    # a residue the force field does not have at all
    del synthetic.residues["BGLC"]
    with pytest.raises(IncompleteTopologyError, match="residue BGLC is not in the files"):
        assign(chain, synthetic, registry=registry)


def test_force_field_files_are_checked_against_the_release(tmp_path, registry):
    with pytest.raises(ForceFieldFileError, match="not found in"):
        load_forcefield("charmm36", tmp_path, registry=registry)
    definition = registry.forcefield("charmm36")
    standard_water = next(m for m in definition.water_models if m.status == "standard")
    for entry in [*definition.files, *standard_water.files]:
        target = tmp_path / entry.path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text("* another release\n*\n", encoding="utf-8")
    with pytest.raises(ForceFieldFileError, match="is not the file of release"):
        load_forcefield("charmm36", tmp_path, registry=registry)
    unchecked = load_forcefield("charmm36", tmp_path, registry=registry, verify=False)
    assert len(unchecked.files) == 5 and not unchecked.residues


def test_missing_files_explain_how_to_get_them(registry, monkeypatch):
    monkeypatch.delenv("POLYSACC_FF_CHARMM36", raising=False)
    with pytest.raises(ForceFieldFileError, match="POLYSACC_FF_CHARMM36"):
        load_forcefield("charmm36", registry=registry)


# --------------------------------------------------------------- real files
@pytest.fixture(scope="module")
def charmm36(registry) -> ForceField:
    directory = forcefield_directory("charmm36") or REPO / "reference/forcefields/charmm36/toppar"
    if not (directory / "top_all36_carb.rtf").is_file():
        pytest.skip("CHARMM36 files are not installed (set POLYSACC_FF_CHARMM36)")
    return load_forcefield("charmm36", directory, registry=registry)


def test_charmm36_release_is_the_recorded_one(charmm36, registry):
    definition = registry.forcefield("charmm36")
    standard_water = next(m for m in definition.water_models if m.status == "standard")
    recorded = {Path(f.path).name: f.sha1 for f in [*definition.files, *standard_water.files]}
    assert {f.name: f.sha1 for f in charmm36.files} == recorded
    assert "BGLC" in charmm36.residues and "14BB" in charmm36.patches
    assert not charmm36.residues["BGLC"].unsupported


@pytest.mark.parametrize(
    "crystal", ["cellulose_Ibeta", "cellulose_Ialpha", "cellulose_II", "cellulose_III_I"]
)
def test_charmm36_cellulose(charmm36, registry, crystal):
    """Coverage table: cellulose = BGLC + 14bb."""
    bulk = build_crystal(
        crystal, Supercell(2, 2, (True, True)), repeats=2, periodic_chain=True, registry=registry
    )
    typed, topology = assign(bulk, charmm36, registry=registry)
    assert topology.complete and topology.net_charge == pytest.approx(0.0, abs=1e-9)
    assert np.allclose(topology.residue_charges, 0.0)
    assert set(topology.residue_names.tolist()) == {"BGLC"}
    assert {name for name, _ in topology.patches} == {"14BB"}
    finite = build_crystal(crystal, Supercell(2, 2), dp=5, registry=registry)
    typed, topology = assign(finite, charmm36, registry=registry)
    assert topology.complete and np.allclose(topology.molecule_charges, 0.0)
    # interior residues follow the linkage patch, chain ends keep the residue values
    patch, residue = charmm36.patches["14BB"].atoms, charmm36.residues["BGLC"].atoms
    for name, residue_number, expected in (
        ("O4", 3, patch["1O4"]), ("C4", 3, patch["1C4"]), ("C1", 3, patch["2C1"]),
        ("O4", 1, residue["O4"]), ("HO4", 1, residue["HO4"]),
        ("O1", 5, residue["O1"]), ("C1", 5, residue["C1"]),
    ):  # fmt: skip
        atom = np.nonzero(
            (typed.names == name) & (typed.res_seq[typed.resindex] == residue_number)
        )[0][0]
        assert (str(typed.types[atom]), float(typed.charges[atom])) == expected


@pytest.mark.parametrize(
    "modification, sites",
    [
        ("sulfate", ("O2", "O3", "O6")),
        ("acetyl", ("O2", "O3", "O6")),
        ("methyl", ("O2", "O3", "O6")),
        ("carboxylate", ("O6",)),
        ("phosphate", ("O2", "O3")),
        ("phosphate_dianion", ("O2", "O3")),
        ("phosphate_acid", ("O2", "O3")),
        ("amine", ("O6",)),
    ],
)
def test_charmm36_functional_groups(charmm36, registry, modification, sites):
    """Coverage table: every group at every site listed as supported."""
    chain = build_chain([RES] * 4, LINK, registry)
    for site in sites:
        step = Step(modification, Target(fraction=1.0), Scope(positions=(site,)))
        system, report = functionalize(
            chain, [step], seed=1, registry=registry, counterions=Counterions()
        )
        assert report.substituents == 4
        _typed, topology = assign(system, charmm36, registry=registry)
        assert topology.complete, topology.report()
        assert topology.net_charge == pytest.approx(0.0, abs=1e-9)
        expected = registry.modification(modification).forcefields["charmm36"][site].patch
        assert [name for name, _ in topology.patches].count(expected.upper()) == 4
        charged = registry.modification(modification).net_charge
        assert np.round(topology.molecule_charges, 6).min() == 4 * charged


def test_charmm36_mixed_groups_on_a_crystal(charmm36, registry):
    crystal = build_crystal("cellulose_Ibeta", HEXAGON, dp=8, registry=registry)
    surface = Scope(positions=("O2", "O3", "O6"), location="surface")
    steps = [
        Step("carboxylate", Target(ds=0.1), Scope(location="surface")),
        Step("sulfate", Target(ds=0.1), surface),
        Step("acetyl", Target(ds=0.1), surface),
        Step("methyl", Target(ds=0.1), surface),
    ]
    system, _report = functionalize(
        crystal, steps, seed=4, registry=registry, counterions=Counterions()
    )
    _typed, topology = assign(system, charmm36, registry=registry)
    assert topology.complete, topology.report()
    assert topology.formal_charge == 0 and topology.net_charge == pytest.approx(0.0, abs=1e-8)
    charges = np.round(topology.molecule_charges, 6)
    assert np.allclose(charges, np.round(charges))  # every molecule has a whole charge
    assert charges.sum() == 0 and charges.min() < 0 and charges.max() == 1


@pytest.mark.parametrize("ion", ["sodium", "potassium", "calcium", "chloride"])
def test_charmm36_ions(charmm36, registry, ion):
    chain = build_chain([RES] * 2, LINK, registry)
    definition = registry.residue(ion)
    system = chain.with_single_atom_residues(
        ion, definition.resname, definition.atoms[0][0], definition.atoms[0][1],
        np.array([[20.0, 0.0, 0.0]]), "ION",
    )  # fmt: skip
    _typed, topology = assign(system, charmm36, registry=registry)
    assert topology.complete
    assert topology.net_charge == pytest.approx(definition.charge)
    assert topology.atom_names[-1] == definition.forcefields["charmm36"].residue


@pytest.mark.parametrize(
    "modification, site, number",
    [
        ("sulfate", "O1", 4), ("sulfate", "O4", 1), ("methyl", "O1", 4), ("methyl", "O4", 1),
        ("acetyl", "O4", 1), ("phosphate", "O1", 4), ("phosphate_dianion", "O1", 4),
        ("phosphate_acid", "O1", 4),
    ],
)  # fmt: skip
def test_charmm36_groups_on_the_chain_ends(charmm36, registry, modification, site, number):
    """O1 is free on the reducing end and O4 on the non-reducing end only."""
    chain = build_chain([RES] * 4, LINK, registry)
    step = Step(modification, Target(sites=((0, number, site),)))
    system, report = functionalize(
        chain, [step], seed=1, registry=registry, counterions=Counterions()
    )
    assert report.substituents == 1
    _typed, topology = assign(system, charmm36, registry=registry)
    assert topology.complete, topology.report()
    assert topology.net_charge == pytest.approx(0.0, abs=1e-9)
    charged = registry.modification(modification).net_charge
    assert np.round(topology.molecule_charges, 6).min() == charged
    # the same site in the middle of the chain is part of the linkage
    step = Step(modification, Target(sites=((0, 2, site),)))
    with pytest.raises(ValueError):
        functionalize(chain, [step], seed=1, registry=registry)


@pytest.mark.parametrize("site, number, missing", [("O6", 2, "angle"), ("O4", 1, "dihedral")])
def test_charmm36_refuses_groups_it_has_no_parameters_for(
    charmm36, registry, site, number, missing
):
    """The phosphate patches exist at O6 and O4, but terms they need are not in the files."""
    chain = build_chain([RES] * 4, LINK, registry)
    step = Step("phosphate", Target(sites=((0, number, site),)))
    system, _ = functionalize(chain, [step], seed=1, registry=registry)
    with pytest.raises(IncompleteTopologyError) as caught:
        assign(system, charmm36, registry=registry)
    text = str(caught.value)
    assert (
        f"modification phosphate at site {site} has no parameters in force field charmm36" in text
    )
    assert "sites with parameters: O1, O2, O3" in text
    assert f"no atom type for P{site[1]}" in text
    # with the patch named, the report lists exactly the terms that are missing
    raw = yaml.safe_load(
        (REPO / "src/polysacc/data/modifications/phosphate.yaml").read_text(encoding="utf-8")
    )
    raw["id"] = "trial"
    raw["forcefields"]["charmm36"][site] = {
        "patch": f"{site[1]}{'T' if site == 'O6' else 'B'}PH1",
        "atoms": {f"HP{site[1]}2": "H63" if site == "O6" else "H42"},
    }
    trial = Registry.default()
    trial.add(ModificationDef.model_validate(raw))
    step = Step("trial", Target(sites=((0, number, site),)))
    system, _ = functionalize(chain, [step], seed=1, registry=trial)
    with pytest.raises(IncompleteTopologyError) as caught:
        assign(system, charmm36, registry=trial)
    assert f"no {missing} parameters for" in str(caught.value) and "-OC30P-PC" in str(caught.value)


# ------------------------------------------------- AMBER family, synthetic
# A made-up force field in the AMBER file formats with the GLYCAM naming
# scheme. Every number is invented; it only exercises the reader and the
# assignment.
AMBER_TYPES = {"Cg": 12.01, "H1": 1.008, "Oh": 16.0, "Ho": 1.008, "Os": 16.0, "S": 32.06,
               "O2": 16.0, "C": 12.01}  # fmt: skip


def _prep_residue(name: str, atoms: list[tuple[str, str, str | None, float]]) -> str:
    """One prep residue from (name, type, name of the atom it is bonded to, charge)."""
    lines = [f"invented residue {name}", "", f"{name}  INT 0", "CORRECT OMIT DU BEG", " 0.0000"]
    lines += [f" {i} DUMM DU  M  0 0 0  0.000   0.000    0.00     0.0000" for i in (1, 2, 3)]
    number = {atom[0]: i for i, atom in enumerate(atoms, start=4)}
    for atom, kind, parent, charge in atoms:
        bonded = number[parent] if parent else 3
        lines.append(
            f"{number[atom]:2d} {atom:<4s} {kind:<2s}  M {bonded:2d}  2  1  1.500 110.000  "
            f"60.00 {charge:10.4f}"
        )
    return "\n".join([*lines, "", "LOOP", "C2 C1" if "C2" in number else "", "", "DONE"])


def _sugar(first: str, linked: tuple[str, ...], uronate: bool = False) -> str:
    """A glucose-like residue whose hydroxyl oxygens in ``linked`` carry no hydrogen."""
    atoms: list[tuple[str, str, str | None, float]] = [
        ("C1", "Cg", None, 0.384), ("H1", "H1", "C1", 0.0), ("O5", "Os", "C1", -0.471),
        ("C5", "Cg", "O5", 0.225), ("H5", "H1", "C5", 0.0),
    ]  # fmt: skip
    if uronate:
        atoms += [("C6", "C", "C5", 0.9), ("O6A", "O2", "C6", -0.8), ("O6B", "O2", "C6", -0.8)]
    else:
        atoms += [("C6", "Cg", "C5", 0.3), ("H61", "H1", "C6", 0.0), ("H62", "H1", "C6", 0.0)]
    atoms += [("C4", "Cg", "C5", 0.3), ("H4", "H1", "C4", 0.0), ("C3", "Cg", "C4", 0.3),
              ("H3", "H1", "C3", 0.0), ("C2", "Cg", "C3", 0.3), ("H2", "H1", "C2", 0.0)]  # fmt: skip  # noqa: E501
    for position in "2346" if not uronate else "234":
        oxygen = f"O{position}"
        if oxygen in linked:
            atoms.append((oxygen, "Os", f"C{position}", -0.494))
        else:
            atoms.append((oxygen, "Oh", f"C{position}", -0.7))
            atoms.append((f"H{position}O", "Ho", oxygen, 0.4))
    total = sum(a[3] for a in atoms)
    wanted = (-0.806 if uronate else 0.194) - 0.194 * len(linked)
    atoms[3] = ("C5", "Cg", "O5", 0.225 + wanted - total)  # make the residue charge exact
    return _prep_residue(first + ("ZB" if uronate else "GB"), atoms)


def _amber_files(tmp_path: Path, leave_out: tuple[str, str] | None = None) -> Path:
    residues = [
        _sugar("0", ()), _sugar("4", ("O4",)), _sugar("6", ("O6",)), _sugar("U", ("O4", "O6")),
        _sugar("0", (), True), _sugar("4", ("O4",), True),
        _prep_residue("ROH", [("HO1", "Ho", None, 0.445), ("O1", "Oh", "HO1", -0.639)]),
        _prep_residue("SO3", [("S1", "S", None, 1.245), ("O1", "O2", "S1", -0.694),
                              ("O2", "O2", "S1", -0.694), ("O3", "O2", "S1", -0.694)]),
    ]  # fmt: skip
    (tmp_path / "GLYCAM_06j-1.prep").write_text(
        "    0    0    2\n\n" + "\n".join(residues) + "\nSTOP\n", encoding="utf-8"
    )
    names = sorted(AMBER_TYPES)
    lines = ["invented parameters, not for simulation"]
    lines += [f"{t:<2s} {AMBER_TYPES[t]:6.3f}   comment" for t in names] + ["", "Oh  Os"]
    lines += [
        f"{a:<2s}-{b:<2s}  300.0    1.500" for a, b in combinations_with_replacement(names, 2)
    ]
    lines.append("")
    lines += [
        f"{a:<2s}-{b:<2s}-{c:<2s}   60.0     109.5"
        for b in names
        for a, c in combinations_with_replacement(names, 2)
    ]
    lines.append("")
    lines += [
        f"X -{b:<2s}-{c:<2s}-X    9    1.80          0.0             3."
        for b, c in combinations_with_replacement(names, 2)
        if leave_out is None or {b, c} != set(leave_out)
    ]
    lines += [
        "Os-Cg-Cg-Oh   1   -1.10          0.0            -1.         SCEE=1.0 SCNB=1.0 note",
        "              1    0.25          0.0            -2.         SCEE=1.0 SCNB=1.0",
        "              2    0.50        180.0             3.         SCEE=1.0 SCNB=1.0",
        "",
        "Cg-O2-C -O2         10.5         180.          2.           invented",
        "",
        "  HW  OW  0000.     0000.                                4.  flag for fast water",
        "",
        "Oh  Os",
        "",
        "MOD4      RE",
    ]
    lines += [f"  {t:<2s}          1.7000  0.1500" for t in names if t != "Os"]
    lines += ["", "END", "", "Notes: free text after the end"]
    (tmp_path / "GLYCAM_06j.dat").write_text("\n".join(lines) + "\n", encoding="utf-8")
    table = "\n".join(
        f'        {{ "{t}"  "{"".join(c for c in t if c.isupper())}" "sp3" }}' for t in names
    )
    (tmp_path / "leaprc.GLYCAM_06j-1").write_text(
        f"# invented\naddAtomTypes {{\n{table}\n}}\nglycam_06 = loadamberparams GLYCAM_06j.dat\n",
        encoding="utf-8",
    )
    return tmp_path


@pytest.fixture
def amber(tmp_path, registry) -> ForceField:
    return load_forcefield("glycam06", _amber_files(tmp_path), registry=registry, verify=False)


def test_amber_reader(amber):
    assert amber.family == "amber" and len(amber.files) == 3
    assert set(amber.residues) == {"0GB", "4GB", "6GB", "UGB", "0ZB", "4ZB", "ROH", "SO3"}
    residue = amber.residues["4GB"]
    assert residue.atoms["O4"] == ("Os", -0.494) and "H4O" not in residue.atoms
    assert residue.declared_charge == pytest.approx(0.0)
    assert ("C1", "O5") in residue.bonds and ("C2", "C1") in residue.bonds  # tree and LOOP
    assert len(residue.bonds) == len(residue.atoms)  # one ring
    assert amber.types["Cg"].mass == 12.01 and amber.types["Cg"].element == "C"
    assert amber.types["Ho"].element == "H" and amber.types["S"].element == "S"
    assert amber.bond("Os", "Cg") == amber.bond("Cg", "Os") is not None
    assert amber.angle("Oh", "Cg", "Cg") is not None
    generic = amber.dihedral("H1", "Cg", "Cg", "H1")
    assert [(t.k, t.n, t.scee) for t in generic] == [(pytest.approx(0.2), 3, None)]  # 1.8 / 9
    specific = amber.dihedral("Oh", "Cg", "Cg", "Os")
    assert [(t.k, t.n, t.delta) for t in specific] == [
        (-1.1, 1, 0.0),
        (0.25, 2, 0.0),
        (0.25, 3, 180.0),
    ]
    assert all(t.scee == 1.0 and t.scnb == 1.0 for t in specific)
    # well depth stored negative; Os takes the values of the equivalent type Oh
    assert amber.nonbonded["Cg"].epsilon == -0.15 and amber.nonbonded["Cg"].rmin_half == 1.7
    assert amber.nonbonded["Os"] == amber.nonbonded["Oh"]
    key, parameter = amber.central_improper("C", ("O2", "Cg", "O2"))
    assert key == ("Cg", "O2", "C", "O2") and (parameter.k, parameter.n) == (10.5, 2)
    assert amber.central_improper("Cg", ("Cg", "H1", "Os")) is None


def test_amber_reader_reports_the_line(tmp_path):
    forcefield = ForceField("x", "amber")
    bad = tmp_path / "bad.prep"
    bad.write_text("\n\nt\n\nABC INT 0\nCORRECT\n 0.0\n 4 C1 Cg M x\n\nDONE\nSTOP\n")
    with pytest.raises(ForceFieldFileError, match=r"bad.prep, line 8: cannot read atom line"):
        read_amber_file(forcefield, bad)
    with pytest.raises(ForceFieldFileError, match="unknown file type"):
        read_amber_file(forcefield, bad.rename(tmp_path / "bad.xyz"))


def test_amber_chain_is_built_from_complete_residues(amber, registry):
    chain = build_chain([RES] * 4, LINK, registry)
    typed, topology = assign(chain, amber, registry=registry)
    assert topology.complete and topology.net_charge == pytest.approx(0.0, abs=1e-9)
    # the residue name follows from which hydroxyl groups are substituted
    assert topology.residue_names.tolist() == ["0GB", "4GB", "4GB", "4GB"]
    assert np.round(topology.residue_charges, 6).tolist() == [0.194, 0.0, 0.0, -0.194]
    reducing_end = topology.atom_residue_names == "ROH"
    assert typed.names[reducing_end].tolist() == ["O1", "HO1"]
    hydroxyl = np.nonzero(typed.names == "HO2")[0][0]
    assert topology.atom_names[hydroxyl] == "H2O" and typed.types[hydroxyl] == "Ho"
    assert len(topology.impropers) == 0 and not topology.patches


def test_amber_periodic_crystal(amber, registry):
    crystal = build_crystal(
        "cellulose_Ibeta", Supercell(2, 2, (True, True)), repeats=2, periodic_chain=True,
        registry=registry,
    )  # fmt: skip
    _typed, topology = assign(crystal, amber, registry=registry)
    assert topology.complete and set(topology.residue_names.tolist()) == {"4GB"}
    assert np.allclose(topology.residue_charges, 0.0)


def test_amber_group_is_a_residue_with_a_charge_adjustment(amber, registry):
    chain = build_chain([RES] * 3, LINK, registry)
    step = Step("sulfate", Target(fraction=1.0), Scope(positions=("O6",)))
    system, _ = functionalize(chain, [step], seed=1, registry=registry)
    typed, topology = assign(system, amber, registry=registry)
    assert topology.complete, topology.report()
    assert topology.residue_names.tolist() == ["6GB", "UGB", "UGB"]
    assert topology.net_charge == pytest.approx(-3.0, abs=1e-9)
    sulfur = np.nonzero(typed.names == "S6")[0]
    assert topology.atom_names[sulfur].tolist() == ["S1"] * 3
    assert topology.atom_residue_names[sulfur].tolist() == ["SO3"] * 3
    adjust = registry.modification("sulfate").forcefields["glycam06"]["O6"].adjust
    oxygen = np.nonzero(typed.names == "O6")[0]
    assert typed.charges[oxygen] == pytest.approx(
        amber.residues["UGB"].atoms["O6"][1] + adjust.charge
    )
    assert topology.patches == [("SO3 at O6", (r,)) for r in range(3)]


def test_amber_modification_can_change_the_residue(amber, registry):
    chain = build_chain([RES] * 3, LINK, registry)
    step = Step("carboxylate", Target(fraction=1.0))
    system, _ = functionalize(chain, [step], seed=1, registry=registry)
    typed, topology = assign(system, amber, registry=registry)
    assert topology.complete, topology.report()
    assert topology.residue_names.tolist() == ["0ZB", "4ZB", "4ZB"]
    assert topology.net_charge == pytest.approx(-3.0, abs=1e-9)
    # every carboxylate carbon has three bonds and a matching improper entry
    assert len(topology.impropers) == 3
    assert [key for key, _ in topology.improper_parameters] == [("Cg", "O2", "C", "O2")]
    for quad in topology.impropers.tolist():
        assert typed.names[quad[2]] == "C6"
        assert sorted(typed.names[[quad[0], quad[1], quad[3]]].tolist()) == ["C5", "O61", "O62"]


def test_amber_substitution_pattern_without_a_residue_is_refused(amber, registry):
    chain = build_chain([RES] * 3, LINK, registry)
    step = Step("sulfate", Target(fraction=1.0), Scope(positions=("O2",)))
    system, _ = functionalize(chain, [step], seed=1, registry=registry)
    with pytest.raises(IncompleteTopologyError) as caught:
        assign(system, amber, registry=registry)
    text = str(caught.value)
    assert "0 of the 4 residues named ?GB" in text
    assert "this substitution pattern has no parameters" in text
    # acetyl has no residue ACX in the synthetic files
    step = Step("acetyl", Target(fraction=1.0), Scope(positions=("O6",)))
    system, _ = functionalize(chain, [step], seed=1, registry=registry)
    with pytest.raises(IncompleteTopologyError, match=r"residue ACX .* is not in the files"):
        assign(system, amber, registry=registry)


def test_amber_frcmod_adds_user_parameters(tmp_path, registry):
    directory = _amber_files(tmp_path, leave_out=("Os", "S"))
    chain = build_chain([RES] * 2, LINK, registry)
    step = Step("sulfate", Target(fraction=1.0), Scope(positions=("O6",)))
    system, _ = functionalize(chain, [step], seed=1, registry=registry)
    plain = load_forcefield("glycam06", directory, registry=registry, verify=False)
    _typed, topology = assign(system, plain, registry=registry, allow_incomplete=True)
    assert [(m.kind, m.types) for m in topology.missing] == [("dihedral", ("Cg", "Os", "S", "O2"))]
    assert len(topology.missing[0].atoms) == 6 and "S6" in topology.report()
    frcmod = tmp_path / "user.frcmod"
    frcmod.write_text(
        "user parameters, invented\nMASS\n\nBOND\n\nDIHE\n"
        "Cg-Os-S -O2   1    0.18          0.0             3.\n\nNONBON\n\n",
        encoding="utf-8",
    )
    extended = load_forcefield(
        "glycam06", directory, registry=registry, verify=False, extra_files=[frcmod]
    )
    _typed, topology = assign(system, extended, registry=registry)
    assert topology.complete and "USER-SUPPLIED parameter files: user.frcmod" in topology.report()


def test_amber_has_no_ions_without_the_water_files(amber, registry):
    assert amber.water_model is None  # read from the GLYCAM release alone
    chain = build_chain([RES] * 2, LINK, registry)
    step = Step("sulfate", Target(fraction=1.0), Scope(positions=("O6",)))
    system, _ = functionalize(chain, [step], seed=1, registry=registry, counterions=Counterions())
    with pytest.raises(IncompleteTopologyError, match=r"no residue named NA\+ is in the files"):
        assign(system, amber, registry=registry)


# ---------------------------------------------------- GLYCAM06, real files
@pytest.fixture(scope="module")
def glycam06(registry) -> ForceField:
    directory = forcefield_directory("glycam06") or (
        REPO / "reference/forcefields/glycam06/leaprc_GLYCAM_06j-1_2014-03-14"
    )
    if not directory.is_dir():
        pytest.skip("GLYCAM06 files are not available (set POLYSACC_FF_GLYCAM06)")
    return load_forcefield("glycam06", directory, registry=registry)


@pytest.mark.parametrize(
    "crystal", ["cellulose_Ibeta", "cellulose_Ialpha", "cellulose_II", "cellulose_III_I"]
)
def test_glycam06_cellulose(glycam06, registry, crystal):
    """Coverage table: cellulose = 4GB, 0GB, ROH."""
    bulk = build_crystal(
        crystal, Supercell(2, 2, (True, True)), repeats=2, periodic_chain=True, registry=registry
    )
    _typed, topology = assign(bulk, glycam06, registry=registry)
    assert topology.complete and set(topology.residue_names.tolist()) == {"4GB"}
    assert np.allclose(topology.residue_charges, 0.0)
    finite = build_crystal(crystal, Supercell(2, 2), dp=5, registry=registry)
    typed, topology = assign(finite, glycam06, registry=registry)
    assert topology.complete and np.allclose(topology.molecule_charges, 0.0)
    assert set(topology.atom_residue_names.tolist()) == {"0GB", "4GB", "ROH"}
    for name, residue, expected in (
        ("O4", "4GB", "O4"),
        ("HO4", "0GB", "H4O"),
        ("O1", "ROH", "O1"),
    ):
        atom = np.nonzero((typed.names == name) & (topology.atom_residue_names == residue))[0][0]
        assert (str(typed.types[atom]), float(typed.charges[atom])) == (
            glycam06.residues[residue].atoms[expected]
        )
    # every dihedral of the carbohydrate asks for unscaled 1-4 interactions
    assert all(
        term.scee == 1.0 and term.scnb == 1.0
        for _, terms in topology.dihedral_parameters
        for term in terms
    )


@pytest.mark.parametrize(
    "modification, sites, impropers",
    [
        ("sulfate", ("O2", "O3", "O6"), 0),
        ("acetyl", ("O2", "O3", "O6"), 4),
        ("methyl", ("O2", "O3", "O6"), 0),
        ("carboxylate", ("O6",), 4),
    ],
)
def test_glycam06_functional_groups(glycam06, registry, modification, sites, impropers):
    """Coverage table: every group at every site listed as supported."""
    chain = build_chain([RES] * 4, LINK, registry)
    charged = registry.modification(modification).net_charge
    for site in sites:
        step = Step(modification, Target(fraction=1.0), Scope(positions=(site,)))
        system, _report = functionalize(chain, [step], seed=1, registry=registry)
        _typed, topology = assign(system, glycam06, registry=registry)
        assert topology.complete, topology.report()
        assert topology.net_charge == pytest.approx(4 * charged, abs=1e-9)
        assert len(topology.impropers) == impropers


def test_glycam06_mixed_groups_on_a_crystal(glycam06, registry):
    crystal = build_crystal("cellulose_Ibeta", HEXAGON, dp=8, registry=registry)
    surface = Scope(positions=("O2", "O3", "O6"), location="surface")
    steps = [
        Step("carboxylate", Target(ds=0.1), Scope(location="surface")),
        Step("sulfate", Target(ds=0.1), surface),
        Step("acetyl", Target(ds=0.1), surface),
        Step("methyl", Target(ds=0.1), surface),
    ]
    system, _report = functionalize(crystal, steps, seed=4, registry=registry)
    _typed, topology = assign(system, glycam06, registry=registry)
    assert topology.complete, topology.report()
    charges = np.round(topology.molecule_charges, 6)
    assert np.allclose(charges, np.round(charges)) and charges.min() < 0
    assert topology.net_charge == pytest.approx(topology.formal_charge, abs=1e-8)


@pytest.mark.parametrize("site, number", [("O1", 4), ("O4", 1)])
def test_glycam06_refuses_groups_it_has_no_parameters_for(glycam06, registry, site, number):
    chain = build_chain([RES] * 4, LINK, registry)
    step = Step("sulfate", Target(sites=((0, number, site),)))
    system, _ = functionalize(chain, [step], seed=1, registry=registry)
    with pytest.raises(IncompleteTopologyError) as caught:
        assign(system, glycam06, registry=registry)
    assert f"modification sulfate at site {site} has no parameters in force field glycam06" in str(
        caught.value
    )
    assert str(caught.value).count("problem:") == 1
