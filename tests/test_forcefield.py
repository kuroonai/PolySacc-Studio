"""Phase 4: force-field import and assignment.

Two kinds of tests. Those marked "synthetic" use a small made-up force field
written out below, so that the reader and the assignment logic are tested
everywhere, including CI. ITS NUMBERS ARE INVENTED FOR TESTING AND MEAN
NOTHING PHYSICALLY. Those that take the ``charmm36`` fixture use the real
CHARMM36 files and are skipped where the files are not installed (they are
not part of the repository; see README).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
import yaml

from polysacc.build import Face, Faces, Supercell, build_chain, build_crystal
from polysacc.chem import Counterions, Scope, Step, Target, formal_charge, functionalize
from polysacc.defs import Registry
from polysacc.ff import (
    ForceField,
    ForceFieldFileError,
    IncompleteTopologyError,
    assign,
    forcefield_directory,
    load_forcefield,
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
        ("sulfate", "O1", "modification sulfate at site O1 has no parameters in force field"),
    ):
        number = 4 if site == "O1" else 2
        step = Step(modification, Target(sites=((0, number, site),)))
        system, _ = functionalize(chain, [step], seed=0, registry=registry)
        with pytest.raises(IncompleteTopologyError) as caught:
            assign(system, synthetic, registry=registry)
        text = str(caught.value)
        assert message in text and f"chain A, residue {number} BGC" in text
        assert "no atom type for" in text  # the atoms of the group stay untyped
        assert "sites with parameters: O2, O3, O6" in text or site != "O1"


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
    for entry in registry.forcefield("charmm36").files:
        target = tmp_path / entry.path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text("* another release\n*\n", encoding="utf-8")
    with pytest.raises(ForceFieldFileError, match="is not the file of release"):
        load_forcefield("charmm36", tmp_path, registry=registry)
    unchecked = load_forcefield("charmm36", tmp_path, registry=registry, verify=False)
    assert len(unchecked.files) == 4 and not unchecked.residues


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
    recorded = {Path(f.path).name: f.sha1 for f in registry.forcefield("charmm36").files}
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


@pytest.mark.parametrize("site, number", [("O1", 4), ("O4", 1)])
def test_charmm36_refuses_groups_it_has_no_parameters_for(charmm36, registry, site, number):
    chain = build_chain([RES] * 4, LINK, registry)
    step = Step("sulfate", Target(sites=((0, number, site),)))
    system, _ = functionalize(chain, [step], seed=1, registry=registry)
    with pytest.raises(IncompleteTopologyError) as caught:
        assign(system, charmm36, registry=registry)
    text = str(caught.value)
    assert f"modification sulfate at site {site} has no parameters in force field charmm36" in text
    assert "sites with parameters: O2, O3, O6" in text
    assert f"no atom type for S{site[1]}" in text
