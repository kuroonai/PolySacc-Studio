"""Exporters.

Three kinds of checks:

- structure of the files (counts, units, refusals), with the made-up force
  fields of ``test_forcefield.py``, so they run everywhere;
- the LAMMPS files re-read by a small evaluator written here from the
  formulas in the LAMMPS manual, compared with the reference energy;
- the GROMACS, CHARMM and AMBER files read by OpenMM, an independent
  program, compared with the reference energy. These need OpenMM
  (``pip install openmm``) and are skipped without it.
"""

from __future__ import annotations

import itertools
import os
import re
import warnings
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from polysacc import __version__
from polysacc.build import Supercell, build_chain, build_crystal, solvate
from polysacc.chem import Counterions, Scope, Step, Target, functionalize
from polysacc.export import (
    ExportError,
    format_mdp,
    format_prmtop,
    format_top,
    write_amber,
    write_charmm,
    write_gromacs,
    write_lammps,
)
from polysacc.export.charmm import charmm_orientation, format_crd, image_patches
from polysacc.export.common import (
    arrange_residues,
    find_waters,
    molecule_blocks,
    pairs_14,
    residue_serial,
    with_reduced_box,
)
from polysacc.export.gromacs import EMPTY_BOX_MARGIN
from polysacc.ff import (
    ForceField,
    ForceFieldFileError,
    IncompleteTopologyError,
    WaterModelWarning,
    assign,
    forcefield_directory,
    load_forcefield,
    read_charmm_file,
    water_files_directory,
    water_models,
)
from polysacc.validate.energy import COULOMB, single_point_energy
from test_forcefield import SYNTHETIC_PRM, SYNTHETIC_RTF, USER_STR, _amber_files

RES, LINK = "bDGlcp", "b14"
STATUSES = ("standard", "alternative", "unsupported")
REPO = Path(__file__).resolve().parents[1]
AMBERTOOLS = REPO / "reference/forcefields/ambertools26/ambertools26_src/dat/leap"
REAL = {
    "charmm36": REPO / "reference/forcefields/charmm36/toppar",
    "glycam06": REPO / "reference/forcefields/glycam06/leaprc_GLYCAM_06j-1_2014-03-14",
}


def _modified_chain(registry, groups):
    chain = build_chain([RES] * 3, LINK, registry)
    steps = [Step(name, Target(sites=((0, number, site),))) for name, number, site in groups]
    system, _ = functionalize(chain, steps, seed=1, registry=registry)
    return system


@pytest.fixture
def charmm_case(tmp_path, registry):
    """A sulfated chain typed with the made-up CHARMM-format force field."""
    forcefield = ForceField("charmm36", "charmm")
    for name, text in (("t.rtf", SYNTHETIC_RTF), ("t.prm", SYNTHETIC_PRM), ("u.str", USER_STR)):
        (tmp_path / name).write_text(text, encoding="utf-8")
        read_charmm_file(forcefield, tmp_path / name)
    return assign(_modified_chain(registry, [("sulfate", 2, "O6")]), forcefield, registry=registry)


@pytest.fixture
def amber_case(tmp_path, registry):
    """A sulfated and oxidized chain typed with the made-up AMBER-format force field."""
    forcefield = load_forcefield(
        "glycam06", _amber_files(tmp_path), registry=registry, verify=False
    )
    system = _modified_chain(registry, [("sulfate", 2, "O6"), ("carboxylate", 3, "O6")])
    return assign(system, forcefield, registry=registry)


def _sections(text: str) -> dict[str, list[list[str]]]:
    """Lines of each [ section ] of a GROMACS topology, in order of appearance."""
    found: dict[str, list[list[str]]] = {}
    current = None
    for line in text.splitlines():
        line = line.split(";")[0].strip()
        if line.startswith("["):
            current = line.strip("[] ")
            found.setdefault(current, [])
        elif line and current:
            found[current].append(line.split())
    return found


# ----------------------------------------------------------------- common
def test_pairs_14_are_unique_and_exclude_closer_atoms(charmm_case):
    system, topology = charmm_case
    pairs = pairs_14(topology)
    as_set = {tuple(p) for p in pairs.atoms.tolist()}
    assert len(as_set) == len(pairs.atoms) and all(i < j for i, j in as_set)
    bonded = {(min(i, j), max(i, j)) for i, j in topology.bonds.tolist()}
    one_three = {(min(i, k), max(i, k)) for i, _, k in topology.angles.tolist()}
    assert not as_set & (bonded | one_three)
    # in a six-membered ring, opposite atoms are joined by two dihedrals but are one pair
    c1, c4 = (int(np.nonzero(system.names == n)[0][0]) for n in ("C1", "C4"))
    spanning = [d for d in topology.dihedrals.tolist() if {d[0], d[3]} == {c1, c4}]
    assert len(spanning) == 2 and (c1, c4) in as_set


def test_arranging_residues_keeps_the_energy(amber_case):
    system, topology = amber_case
    arranged, moved = arrange_residues(system, topology)
    assert not np.array_equal(arranged.names, system.names)
    assert sorted(arranged.names.tolist()) == sorted(system.names.tolist())
    # every force-field residue is now one run of atoms
    names = moved.atom_residue_names.tolist()
    runs = [names[0]] + [b for a, b in itertools.pairwise(names) if a != b]
    assert runs == ["0GB", "UGB", "SO3", "4ZB", "ROH"]
    assert np.array_equal(moved.bonds, arranged.bonds)
    before, after = single_point_energy(system, topology), single_point_energy(arranged, moved)
    assert after["total"] == pytest.approx(before["total"], abs=1e-9)
    again, same = arrange_residues(arranged, moved)
    assert again is arranged and same is moved


def test_export_refuses_incomplete_or_foreign_topologies(charmm_case, amber_case, tmp_path):
    system, topology = charmm_case
    other_system, _ = amber_case
    with pytest.raises(ExportError, match="not made from this structure"):
        write_gromacs(other_system, topology, tmp_path)
    topology.problems.append("made incomplete for the test")
    for write in (write_gromacs, write_charmm, write_lammps):
        with pytest.raises(ExportError, match="incomplete"):
            write(system, topology, tmp_path)
    files = write_gromacs(system, topology, tmp_path, allow_incomplete=True)
    assert "INCOMPLETE TOPOLOGY" in files["top"].read_text()


def test_families_are_not_mixed_with_foreign_formats(charmm_case, amber_case, tmp_path):
    with pytest.raises(ExportError, match="AMBER-family force fields only"):
        write_amber(*charmm_case, tmp_path)
    with pytest.raises(ExportError, match="CHARMM-family force fields only"):
        write_charmm(*amber_case, tmp_path)


# ---------------------------------------------------------------- GROMACS
def test_gromacs_topology_charmm(charmm_case, tmp_path):
    system, topology = charmm_case
    files = write_gromacs(system, topology, tmp_path)
    text = files["top"].read_text()
    sections = _sections(text)
    assert sections["defaults"] == [["1", "2", "yes", "1", "1"]]  # no 1-4 scaling in CHARMM
    assert len(sections["atoms"]) == system.n_atoms
    assert len(sections["bonds"]) == system.n_bonds
    assert len(sections["angles"]) == len(topology.angles)
    assert len(sections["pairs"]) == len(pairs_14(topology).atoms)
    assert sum(float(row[6]) for row in sections["atoms"]) == pytest.approx(-1.0, abs=1e-5)
    # units: CT-CT bond 200 kcal/mol/A^2 at 1.53 A -> 2 * 200 * 418.4 kJ/mol/nm^2 at 0.153 nm
    types = topology.types.tolist()
    row = next(r for r in sections["bonds"] if types[int(r[0]) - 1] == types[int(r[1]) - 1] == "CT")
    assert float(row[3]) == pytest.approx(0.153) and float(row[4]) == pytest.approx(167360.0)
    # CT has special 1-4 parameters, so its 1-4 pairs are tabulated
    assert ["CT", "CT"] == sections["pairtypes"][0][:2]
    assert float(sections["pairtypes"][0][4]) == pytest.approx(0.01 * 4.184)
    assert float(sections["pairtypes"][0][3]) == pytest.approx(2 * 1.9 / 2 ** (1 / 6) / 10)
    assert all(row[3] == "5" for row in sections["angles"])  # Urey-Bradley form
    impropers = [row for row in sections["dihedrals"] if row[4] == "2"]
    assert len(impropers) == len(topology.impropers) == 1
    assert sections["molecules"] == [["M1", "1"]]
    gro = files["gro"].read_text().splitlines()
    assert int(gro[1]) == system.n_atoms and len(gro) == system.n_atoms + 3
    assert "periodic-molecules" not in files["em"].read_text()
    assert "force-switch" in files["nvt"].read_text()
    # no box: an empty one around the structure, plain cut-off, no pressure coupling
    extent = (system.xyz.max(axis=0) - system.xyz.min(axis=0)) / 10.0
    box = np.array([float(v) for v in gro[-1].split()])
    assert box == pytest.approx(extent + EMPTY_BOX_MARGIN / 10.0, abs=1e-5)
    inside = np.array([[float(v) for v in line[20:].split()] for line in gro[2:-1]])
    assert inside.min() > 1.0 and np.all(inside.max(axis=0) < box - 1.0)
    assert "npt" not in files and not (tmp_path / "npt.mdp").exists()
    em = files["em"].read_text()
    assert "coulombtype              = Cut-off" in em and "PME" not in em
    with pytest.raises(ExportError, match="solvate"):
        format_mdp("npt", topology, False, empty_box=True)


def _uniform_amber_case(tmp_path, registry):
    """As ``amber_case``, with one 1-4 scaling: the made-up force field loses its
    only dihedral that names SCEE and SCNB (in the real one all sugar dihedrals do)."""
    directory = _amber_files(tmp_path)
    parameters = directory / "GLYCAM_06j.dat"
    text = parameters.read_text()
    start = text.index("Os-Cg-Cg-Oh")
    parameters.write_text(text[:start] + text[text.index("\n\n", start) + 1 :])
    forcefield = load_forcefield("glycam06", directory, registry=registry, verify=False)
    system = _modified_chain(registry, [("sulfate", 2, "O6"), ("carboxylate", 3, "O6")])
    return assign(system, forcefield, registry=registry)


def test_gromacs_topology_amber(tmp_path, registry):
    system, topology = _uniform_amber_case(tmp_path, registry)
    sections = _sections(write_gromacs(system, topology, tmp_path)["top"].read_text())
    assert sections["defaults"] == [["1", "2", "yes", "0.5", "0.8333333333"]]  # AMBER defaults
    assert all(row[3] == "1" for row in sections["angles"])
    assert sum(row[4] == "4" for row in sections["dihedrals"]) == len(topology.impropers) == 1
    residues = [row[3] for row in sections["atoms"]]
    assert [r for i, r in enumerate(residues) if i == 0 or residues[i - 1] != r] == [
        "0GB", "UGB", "SO3", "4ZB", "ROH",
    ]  # fmt: skip


def test_mixed_14_scaling_is_refused_where_it_cannot_be_written(tmp_path, registry):
    forcefield = load_forcefield(
        "glycam06", _amber_files(tmp_path), registry=registry, verify=False
    )
    chain = build_chain([RES] * 2, LINK, registry)
    system, topology = assign(chain, forcefield, registry=registry)
    with pytest.raises(ExportError, match="different scaling factors"):
        write_gromacs(system, topology, tmp_path)
    with pytest.raises(ExportError, match="different scaling factors"):
        write_lammps(system, topology, tmp_path)
    assert "SCEE_SCALE_FACTOR" in format_prmtop(system, topology)  # AMBER stores it per dihedral


def test_gromacs_identical_chains_share_a_molecule_type(charmm_case, tmp_path, registry):
    _, topology = charmm_case
    forcefield = ForceField("charmm36", "charmm")
    for name, text in (("t.rtf", SYNTHETIC_RTF), ("t.prm", SYNTHETIC_PRM)):
        (tmp_path / name).write_text(text, encoding="utf-8")
        read_charmm_file(forcefield, tmp_path / name)
    crystal = build_crystal(
        "cellulose_Ibeta", Supercell(2, 2, (True, True)), repeats=2, periodic_chain=True,
        registry=registry,
    )  # fmt: skip
    system, topology = assign(crystal, forcefield, registry=registry)
    assert len(molecule_blocks(topology)) == system.n_chains == 8
    files = write_gromacs(system, topology, tmp_path / "out")
    text = files["top"].read_text()
    assert text.count("[ moleculetype ]") == 1
    assert _sections(text)["molecules"] == [["M1", "8"]]
    # chains bonded across the box
    assert "periodic-molecules       = yes" in files["em"].read_text()
    assert "anisotropic" in files["npt"].read_text()
    # c-rescale has no anisotropic form in GROMACS; the shear components are left alone
    assert "pcoupl                   = Parrinello-Rahman" in files["npt"].read_text()
    assert "ref-p                    = 1.0 1.0 1.0 0 0 0" in files["npt"].read_text()
    assert "compressibility          = 4.5e-5 4.5e-5 4.5e-5 0 0 0" in files["npt"].read_text()
    # a surface slab is asked for separately: the box changes along z only
    slab = format_mdp("npt", topology, True, only_z=True)
    assert "pcoupltype               = semiisotropic" in slab and "c-rescale" in slab
    assert (
        "compressibility          = 0 4.5e-5" in slab
        and "ref-p                    = 1.0 1.0" in slab
    )
    assert "compressibility          = 4.5e-5\n" in format_mdp("npt", topology, False)
    box = files["gro"].read_text().splitlines()[-1].split()
    assert len(box) == 9 and float(box[0]) == pytest.approx(system.box.matrix[0, 0] / 10, abs=1e-5)


# ----------------------------------------------------------------- CHARMM
def test_charmm_files(charmm_case, tmp_path):
    system, topology = charmm_case
    files = write_charmm(system, topology, tmp_path)
    psf = files["psf"].read_text()
    counts = {m[2]: int(m[1]) for m in re.finditer(r"^\s*(\d+) !(N\w+)", psf, re.MULTILINE)}
    assert counts["NATOM"] == system.n_atoms and counts["NBOND"] == system.n_bonds
    assert counts["NTHETA"] == len(topology.angles) and counts["NPHI"] == len(topology.dihedrals)
    assert counts["NIMPHI"] == 1
    atom = psf.splitlines()[psf.splitlines().index(f"{system.n_atoms:10d} !NATOM") + 1].split()
    assert atom[:6] == ["1", "A", "1", "BGLC", "C1", "CT"]
    crd = files["crd"].read_text().splitlines()
    assert crd[3].split() == [str(system.n_atoms), "EXT"] and len(crd) == system.n_atoms + 4
    prm = files["prm"].read_text()
    assert "CT     CT        200.00000    1.53000" in prm
    assert re.search(
        r"^CT +0\.0 +-0\.03000 +2\.00000 0\.0 +-0\.01000 +1\.90000$", prm, re.MULTILINE
    )
    # every entry names its types in full: no wildcard is left to the reader
    body = prm.split("BONDS")[1].split("NONBONDED")[0]
    assert not re.search(r"^X |\sX\s", body, re.MULTILINE)
    script = files["charmm"].read_text()
    assert "read psf card name system.psf" in script
    # CHARMM wants the atom types declared before the parameters, with the
    # same numbers in both files
    assert script.index("read rtf card name system.rtf") < script.index("read para card flex")
    rtf = files["rtf"].read_text()
    masses = re.findall(r"^MASS .*$", rtf, re.MULTILINE)
    assert masses and masses == re.findall(r"^MASS .*$", prm, re.MULTILINE)
    assert rtf.rstrip().endswith("END") and "RESI" not in rtf
    # a section with no entries still holds one empty record, which CHARMM reads
    lines = psf.splitlines()
    for label in ("!NDON", "!NACC"):
        at = next(i for i, line in enumerate(lines) if label in line)
        assert lines[at + 1] == "" and lines[at + 2] == "" and "!" in lines[at + 3]
    assert "1-4scaling         1.0" in files["namd"].read_text()
    assert files["pdb"].read_text().count("ATOM") == system.n_atoms
    # NAMD takes full-precision coordinates from its binary file
    assert "binCoordinates     system.coor" in files["namd"].read_text()
    raw = files["coor"].read_bytes()
    assert int.from_bytes(raw[:4], "little") == system.n_atoms
    assert np.array_equal(np.frombuffer(raw[4:], dtype="<f8").reshape(-1, 3), system.xyz)


def test_charmm_files_patch_bonds_across_the_box(tmp_path, registry):
    """CHARMM does not take the nearest image for bonded terms: the terms that
    cross the box leave its PSF and come back as image patches. In CHARMM
    c51b1 this gives the bonded energy of the reference; without it the bond
    energy of a small crystal was 19 million kcal/mol."""
    forcefield = ForceField("charmm36", "charmm")
    for name, text in (("t.rtf", SYNTHETIC_RTF), ("t.prm", SYNTHETIC_PRM)):
        (tmp_path / name).write_text(text, encoding="utf-8")
        read_charmm_file(forcefield, tmp_path / name)
    crystal = build_crystal(
        "cellulose_Ibeta", Supercell(1, 1, (True, True)), repeats=2, periodic_chain=True,
        registry=registry,
    )  # fmt: skip
    system, topology = assign(crystal, forcefield, registry=registry)
    files = write_charmm(system, topology, tmp_path / "out")
    patches = image_patches(system, topology)
    assert patches is not None

    def count(text: str, label: str) -> int:
        return int(re.search(rf"^\s*(\d+) !{label}", text, re.MULTILINE)[1])

    # one bond per chain crosses the box, with the angles and dihedrals around it
    full, reduced = files["psf"].read_text(), files["charmm_psf"].read_text()
    assert count(full, "NBOND") - count(reduced, "NBOND") == system.n_chains == 2
    rtf = files["rtf"].read_text()
    block = rtf[rtf.index("PRES IM01") :]
    moved = {k: len(re.findall(rf"^{k} ", block, re.MULTILINE)) for k in ("BOND", "ANGL", "DIHE")}
    assert moved["BOND"] == 1 and "PRES IM02" not in rtf  # the same linkage in both chains
    assert count(full, "NTHETA") - count(reduced, "NTHETA") == 2 * moved["ANGL"] > 0
    assert count(full, "NPHI") - count(reduced, "NPHI") == 2 * moved["DIHE"] > 0
    assert re.search(r"^BOND 1C1 2O4$", block, re.MULTILINE)
    # every atom of a patch term is in the residue or in its image
    assert all(
        w[0] in "12" for line in block.splitlines()[1:] for w in line.split()[1:] if w != "END"
    )
    script = files["charmm"].read_text()
    assert "read psf card name system_charmm.psf" in script
    commands = re.findall(
        r"^impatch IM01 prim (\S+) (\S+) (\S+) (\S+) (\S+) noautogen$", script, re.M
    )
    assert len(commands) == 2
    for segment, resid, image, other_segment, other_resid in commands:
        assert segment == other_segment and resid != other_resid
        assert image in ("Z0Z0P1R1", "Z0Z0N1R1")  # one box length along the chain
    # the image atoms are made (update) before the patches name them
    assert (
        script.index("crystal build") < script.index("cutim 999.0 imall") < script.index("impatch")
    )
    assert script.index("impatch") < script.index("energy atom") < script.index("mini sd")
    assert "cellBasisVector3" in files["namd"].read_text()
    assert "structure          system.psf" in files["namd"].read_text()
    # a structure without such bonds has no patches and no second PSF
    assert image_patches(*_finite(tmp_path, registry, forcefield)) is None


def _finite(tmp_path, registry, forcefield):
    crystal = build_crystal("cellulose_Ibeta", Supercell(1, 1), dp=2, registry=registry)
    return assign(crystal, forcefield, registry=registry)


def test_charmm_coordinates_are_turned_to_a_symmetric_cell(tmp_path, registry):
    """CHARMM builds a crystal with a symmetric matrix of lattice vectors, so
    the CRD file of a box without right angles is turned to match it."""
    forcefield = ForceField("charmm36", "charmm")
    for name, text in (("t.rtf", SYNTHETIC_RTF), ("t.prm", SYNTHETIC_PRM)):
        (tmp_path / name).write_text(text, encoding="utf-8")
        read_charmm_file(forcefield, tmp_path / name)
    crystal = build_crystal(
        "cellulose_Ibeta", Supercell(1, 1, (True, True)), repeats=2, periodic_chain=True,
        registry=registry,
    )  # fmt: skip
    system, topology = assign(crystal, forcefield, registry=registry)
    system = with_reduced_box(system)
    turned = charmm_orientation(system)
    cell = np.asarray(system.box.matrix)
    assert not np.allclose(cell, cell.T)  # gamma is 96.55 degrees
    # the same rotation makes the cell symmetric, and it keeps every distance
    rotation = np.linalg.lstsq(system.xyz, turned.xyz, rcond=None)[0]
    assert np.allclose(rotation @ rotation.T, np.eye(3), atol=1e-9)
    assert np.linalg.det(rotation) == pytest.approx(1.0)
    new_cell = cell @ rotation
    assert np.allclose(new_cell, new_cell.T, atol=1e-9)
    assert np.all(np.linalg.eigvalsh(new_cell) > 0)
    crd = format_crd(system, topology).splitlines()
    assert any("turned to the orientation CHARMM gives a crystal" in line for line in crd[:6])
    first = next(line for line in crd if not line.startswith("*") and "EXT" not in line).split()
    assert [float(v) for v in first[4:7]] == pytest.approx(turned.xyz[0], abs=1e-9)
    # a box with right angles is left as it is
    assert charmm_orientation(replace(system, box=None)).xyz is system.xyz


# ------------------------------------------------------------------ AMBER
def _prmtop(text: str) -> dict[str, list[str]]:
    found: dict[str, list[str]] = {}
    name = ""
    for line in text.splitlines():
        if line.startswith("%FLAG"):
            name = line.split()[1]
            found[name] = []
        elif not line.startswith("%"):
            width = 4 if name in ("ATOM_NAME", "RESIDUE_LABEL", "AMBER_ATOM_TYPE", "TITLE") else 0
            if width:
                found[name] += [line[i : i + 4].strip() for i in range(0, len(line), 4)]
            else:
                found[name] += line.split()
    return found


def test_amber_prmtop(amber_case, tmp_path):
    system, topology = amber_case
    files = write_amber(system, topology, tmp_path)
    top = _prmtop(files["prmtop"].read_text())
    pointers = [int(v) for v in top["POINTERS"]]
    assert len(pointers) == 32
    natom, ntypes, nbonh, nbona, ntheth, ntheta, nphih, nphia = pointers[:8]
    assert natom == system.n_atoms and ntypes == len(topology.nonbonded)
    assert nbonh + nbona == system.n_bonds and ntheth + ntheta == len(topology.angles)
    assert len(top["BONDS_INC_HYDROGEN"]) == 3 * nbonh
    terms = sum(len(topology.dihedral_parameters[i][1]) for i in topology.dihedral_index.tolist())
    assert nphih + nphia == terms + len(topology.impropers)
    assert pointers[11] == len(top["RESIDUE_LABEL"]) == 5 and pointers[27] == 0
    assert top["RESIDUE_LABEL"] == ["0GB", "UGB", "SO3", "4ZB", "ROH"]
    charges = np.array([float(v) for v in top["CHARGE"]]) / 18.2223
    assert charges.sum() == pytest.approx(topology.net_charge, abs=1e-5)
    # each 1-4 pair is switched on in exactly one dihedral entry
    entries = np.array(
        [int(v) for v in top["DIHEDRALS_INC_HYDROGEN"] + top["DIHEDRALS_WITHOUT_HYDROGEN"]]
    ).reshape(-1, 5)
    active = entries[(entries[:, 2] >= 0) & (entries[:, 3] >= 0)]
    found = {(min(i, m) // 3, max(i, m) // 3) for i, _, _, m, _ in active.tolist()}
    assert len(active) == len(found) == len(pairs_14(topology).atoms)
    assert (entries[:, 3] < 0).sum() == len(topology.impropers)
    assert int(top["NUMBER_EXCLUDED_ATOMS"][-1]) == 1 and top["EXCLUDED_ATOMS_LIST"][-1] == "0"
    acoef = [float(v) for v in top["LENNARD_JONES_ACOEF"]]
    assert len(acoef) == ntypes * (ntypes + 1) // 2
    assert acoef[0] == pytest.approx(0.15 * 3.4**12, rel=1e-7)  # eps (2 Rmin/2)^12
    inpcrd = files["inpcrd"].read_text().splitlines()
    assert int(inpcrd[1]) == natom and len(inpcrd) == 2 + -(-natom // 2)
    assert "imin = 1" in files["min"].read_text() and "nvt" not in files


def test_amber_refuses_chains_bonded_across_the_box(tmp_path, registry):
    forcefield = load_forcefield(
        "glycam06", _amber_files(tmp_path), registry=registry, verify=False
    )
    crystal = build_crystal(
        "cellulose_Ibeta", Supercell(1, 1, (True, True)), repeats=1, periodic_chain=True,
        registry=registry,
    )  # fmt: skip
    system, topology = assign(crystal, forcefield, registry=registry)
    with pytest.raises(ExportError, match="bonded to their own periodic images"):
        write_amber(system, topology, tmp_path / "out")
    files = write_amber(system, topology, tmp_path / "out", allow_periodic_bonds=True)
    top = _prmtop(files["prmtop"].read_text())
    assert int(top["POINTERS"][27]) == 3 and len(top["BOX_DIMENSIONS"]) == 4  # triclinic
    assert {"nvt", "npt"} <= set(files)
    assert len(files["inpcrd"].read_text().splitlines()[-1].split()) == 6


# ----------------------------------------------------------------- LAMMPS
def _torsion(xyz, i, j, k, m):
    b1, b2, b3 = xyz[j] - xyz[i], xyz[k] - xyz[j], xyz[m] - xyz[k]
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    return np.arctan2(np.cross(n1, b2 / np.linalg.norm(b2)) @ n2, n1 @ n2)


def _lammps_energy(files: dict[str, Path]) -> float:
    """Energy of the written LAMMPS files, from the formulas of the LAMMPS manual
    for the styles named in the input file. No cut-off."""
    script = files["input"].read_text()
    style = {line.split()[0]: line.split()[1:] for line in script.splitlines() if "_style" in line}
    special = next(line.split() for line in script.splitlines() if line.startswith("special"))
    charmm = special[1] == "charmm"
    lj14, coul14 = (0.0, 0.0) if charmm else (float(special[4]), float(special[8]))
    coefficients: dict[str, dict[tuple[int, ...], list[float]]] = {}
    for line in files["settings"].read_text().splitlines():
        words = line.split("#")[0].split()
        if not words:
            continue
        kind = words[0].removesuffix("_coeff")
        count = 2 if kind == "pair" else 1
        key = tuple(int(w) for w in words[1 : 1 + count])
        coefficients.setdefault(kind, {})[key] = [float(w) for w in words[1 + count :]]
    rows: dict[str, list[list[str]]] = {}
    section = "header"
    for line in files["data"].read_text().splitlines()[1:]:
        words = line.split("#")[0].split()
        if words and words[0] in ("Masses", "Atoms", "Bonds", "Angles", "Dihedrals", "Impropers"):
            section = words[0]
        elif words:
            rows.setdefault(section, []).append(words)
    atoms = sorted(rows["Atoms"], key=lambda r: int(r[0]))
    kind = np.array([int(r[2]) for r in atoms])
    charge = np.array([float(r[3]) for r in atoms])
    xyz = np.array([[float(v) for v in r[4:7]] for r in atoms])
    n = len(atoms)

    def pair(a: int, b: int, near: bool) -> tuple[float, float]:
        """epsilon and sigma, mixed arithmetically unless given for the pair."""
        key = (min(kind[a], kind[b]), max(kind[a], kind[b]))
        pick = slice(2, 4) if near else slice(0, 2)
        if key in coefficients["pair"] and key[0] != key[1]:
            values = coefficients["pair"][key]
            return tuple(values[pick] if len(values) == 4 else values[:2])  # type: ignore[return-value]
        first, second = (coefficients["pair"][(t, t)] for t in key)
        first = first[pick] if len(first) == 4 else first[:2]
        second = second[pick] if len(second) == 4 else second[:2]
        return float(np.sqrt(first[0] * second[0])), (first[1] + second[1]) / 2

    def nonbonded(a: int, b: int, near: bool) -> tuple[float, float]:
        r = float(np.linalg.norm(xyz[a] - xyz[b]))
        epsilon, sigma = pair(a, b, near)
        return 4 * epsilon * ((sigma / r) ** 12 - (sigma / r) ** 6), COULOMB * charge[a] * charge[
            b
        ] / r

    energy = 0.0
    neighbors: list[set[int]] = [set() for _ in range(n)]
    for _, t, i, j in ((int(v) for v in r) for r in rows["Bonds"]):
        k, r0 = coefficients["bond"][(t,)]
        energy += k * (np.linalg.norm(xyz[i - 1] - xyz[j - 1]) - r0) ** 2
        neighbors[i - 1].add(j - 1)
        neighbors[j - 1].add(i - 1)
    for _, t, i, j, k in ((int(v) for v in r) for r in rows["Angles"]):
        c = coefficients["angle"][(t,)]
        u, v = xyz[i - 1] - xyz[j - 1], xyz[k - 1] - xyz[j - 1]
        theta = np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v))
        energy += c[0] * (theta - np.radians(c[1])) ** 2
        if style["angle_style"][0] == "charmm":
            energy += c[2] * (np.linalg.norm(xyz[i - 1] - xyz[k - 1]) - c[3]) ** 2
    for _, t, i, j, k, m in ((int(v) for v in r) for r in rows["Dihedrals"]):
        c = coefficients["dihedral"][(t,)]
        phi = _torsion(xyz, i - 1, j - 1, k - 1, m - 1)
        energy += c[0] * (1 + np.cos(c[1] * phi - np.radians(c[2])))
        if c[3]:  # the dihedral carries the 1-4 interaction of its end atoms
            lj, coulomb = nonbonded(i - 1, m - 1, near=True)
            energy += c[3] * (lj + coulomb)
    for _, t, i, j, k, m in ((int(v) for v in r) for r in rows.get("Impropers", [])):
        c = coefficients["improper"][(t,)]
        chi = _torsion(xyz, i - 1, j - 1, k - 1, m - 1)
        if style["improper_style"][0] == "harmonic":
            energy += c[0] * (chi - np.radians(c[1])) ** 2
        else:
            energy += c[0] * (1 + c[1] * np.cos(c[2] * chi))
    for a in range(n):
        second = set().union(*(neighbors[b] for b in neighbors[a])) - {a} - neighbors[a]
        third = set().union(*(neighbors[b] for b in second)) - {a} - neighbors[a] - second
        for b in range(a + 1, n):
            if b in neighbors[a] or b in second:
                continue
            lj, coulomb = nonbonded(a, b, near=False)
            if b in third:
                energy += lj14 * lj + coul14 * coulomb
            else:
                energy += lj + coulomb
    return float(energy)


def test_lammps_files_charmm(charmm_case, tmp_path):
    system, topology = charmm_case
    files = write_lammps(system, topology, tmp_path)
    data = files["data"].read_text()
    assert f"{system.n_atoms} atoms" in data and f"{system.n_bonds} bonds" in data
    assert "xy xz yz" not in data
    script = files["input"].read_text()
    assert "special_bonds   charmm" in script and "boundary        f f f" in script
    assert "angle_style     charmm" in script and "improper_style  harmonic" in script
    assert ("pair ij" in script) == bool(topology.pairs)
    # exactly one dihedral per 1-4 pair carries the interaction
    weights = [
        float(line.split()[5])
        for line in files["settings"].read_text().splitlines()
        if line.startswith("dihedral_coeff")
    ]
    assert set(weights) == {0.0, 1.0}
    reference = single_point_energy(system, topology)["total"]
    assert _lammps_energy(files) == pytest.approx(reference, abs=1e-3)


def test_lammps_files_amber(tmp_path, registry):
    system, topology = _uniform_amber_case(tmp_path, registry)
    files = write_lammps(system, topology, tmp_path / "out")
    script = files["input"].read_text()
    assert "special_bonds   lj 0.0 0.0 0.5 coul 0.0 0.0 0.8333333333" in script
    assert "improper_style  cvff" in script and "angle_style     harmonic" in script
    # no box: the cut-off covers the whole structure
    cutoff = float(re.search(r"lj/cut/coul/cut (\S+)", script).group(1))
    assert cutoff > np.linalg.norm(system.xyz.max(axis=0) - system.xyz.min(axis=0))
    arranged, moved = arrange_residues(system, topology)
    reference = single_point_energy(arranged, moved)["total"]
    assert _lammps_energy(files) == pytest.approx(reference, abs=1e-3)


def test_lammps_periodic_box(tmp_path, registry):
    forcefield = ForceField("charmm36", "charmm")
    for name, text in (("t.rtf", SYNTHETIC_RTF), ("t.prm", SYNTHETIC_PRM)):
        (tmp_path / name).write_text(text, encoding="utf-8")
        read_charmm_file(forcefield, tmp_path / name)
    crystal = build_crystal(
        "cellulose_Ibeta", Supercell(1, 1, (True, True)), repeats=1, periodic_chain=True,
        registry=registry,
    )  # fmt: skip
    system, topology = assign(crystal, forcefield, registry=registry)
    files = write_lammps(system, topology, tmp_path / "out")
    data = files["data"].read_text()
    tilt = next(line.split() for line in data.splitlines() if line.endswith("xy xz yz"))
    assert float(tilt[0]) == pytest.approx(system.box.matrix[1, 0], abs=1e-6)
    script = files["input"].read_text()
    assert "boundary        p p p" in script and "kspace_style    pppm" in script


# ---------------------------------------------- independent reader: OpenMM
def _openmm_energy(openmm_system, positions_nm) -> float:
    import openmm
    from openmm import unit

    context = openmm.Context(
        openmm_system,
        openmm.VerletIntegrator(0.001),
        openmm.Platform.getPlatformByName("Reference"),
    )
    context.setPositions(positions_nm)
    energy = context.getState(getEnergy=True).getPotentialEnergy()
    return float(energy.value_in_unit(unit.kilocalorie_per_mole))


def _read_with_openmm(kind: str, files: dict[str, Path]) -> float:
    from openmm import app

    options = {"nonbondedMethod": app.NoCutoff, "constraints": None, "removeCMMotion": False}
    if kind == "gromacs":
        system = app.GromacsTopFile(str(files["top"])).createSystem(**options)
        positions = app.GromacsGroFile(str(files["gro"])).positions
    elif kind == "charmm":
        parameters = app.CharmmParameterSet(str(files["prm"]))
        system = app.CharmmPsfFile(str(files["psf"])).createSystem(parameters, **options)
        positions = app.CharmmCrdFile(str(files["crd"])).positions
    else:
        system = app.AmberPrmtopFile(str(files["prmtop"])).createSystem(**options)
        positions = app.AmberInpcrdFile(str(files["inpcrd"])).positions
    return _openmm_energy(system, positions)


@pytest.mark.parametrize("kind", ["gromacs", "charmm"])
def test_openmm_reproduces_the_energy_of_charmm_family_files(charmm_case, tmp_path, kind):
    pytest.importorskip("openmm")
    system, topology = charmm_case
    write = write_gromacs if kind == "gromacs" else write_charmm
    files = write(system, topology, tmp_path)
    reference = single_point_energy(system, topology)["total"]
    if kind == "charmm":
        assert _read_with_openmm(kind, files) == pytest.approx(reference, abs=1e-3)
        return
    # a GRO file holds 3 decimals (0.01 A): enough to run, too coarse to compare
    # energies closely, so the close comparison uses the positions of the structure
    from openmm import app

    assert _read_with_openmm(kind, files) == pytest.approx(reference, abs=5.0)
    top = app.GromacsTopFile(str(files["top"]))
    openmm_system = top.createSystem(
        nonbondedMethod=app.NoCutoff, constraints=None, removeCMMotion=False
    )
    assert _openmm_energy(openmm_system, system.xyz / 10.0) == pytest.approx(reference, abs=1e-3)


def test_openmm_reproduces_the_energy_of_amber_family_gromacs_files(tmp_path, registry):
    pytest.importorskip("openmm")
    from openmm import app

    system, topology = _uniform_amber_case(tmp_path, registry)
    arranged, moved = arrange_residues(system, topology)
    top = app.GromacsTopFile(str(write_gromacs(system, topology, tmp_path)["top"]))
    openmm_system = top.createSystem(
        nonbondedMethod=app.NoCutoff, constraints=None, removeCMMotion=False
    )
    reference = single_point_energy(arranged, moved)["total"]
    assert _openmm_energy(openmm_system, arranged.xyz / 10.0) == pytest.approx(reference, abs=1e-3)


def test_openmm_reproduces_the_energy_of_amber_files(amber_case, tmp_path):
    pytest.importorskip("openmm")
    system, topology = amber_case
    reference = single_point_energy(*arrange_residues(system, topology))["total"]
    files = write_amber(system, topology, tmp_path)  # mixed 1-4 scaling, held per dihedral
    assert _read_with_openmm("amber", files) == pytest.approx(reference, abs=1e-3)


def _check_every_format(system, topology, tmp_path) -> None:
    """Every format of a structure without a box gives the reference energy
    within 0.01 kcal/mol (coordinates written with 6 decimals)."""
    forcefield_id = "charmm36" if topology.family == "charmm" else "glycam06"
    arranged, moved = arrange_residues(system, topology)
    reference = single_point_energy(arranged, moved)["total"]
    native = "charmm" if forcefield_id == "charmm36" else "amber"
    write_native = write_charmm if native == "charmm" else write_amber
    energies = {
        native: _read_with_openmm(native, write_native(system, topology, tmp_path / native)),
        "lammps": _lammps_energy(write_lammps(system, topology, tmp_path / "lammps")),
    }
    # OpenMM reads GRO files with 3 decimals only: take the topology from the
    # written file and the positions from the structure
    from openmm import app

    top = app.GromacsTopFile(str(write_gromacs(system, topology, tmp_path / "gmx")["top"]))
    openmm_system = top.createSystem(
        nonbondedMethod=app.NoCutoff, constraints=None, removeCMMotion=False
    )
    energies["gromacs"] = _openmm_energy(openmm_system, arranged.xyz / 10.0)
    for kind, energy in energies.items():
        assert energy == pytest.approx(reference, abs=0.01), kind
    assert format_top(arranged, moved).count("[ moleculetype ]") >= 1


@pytest.mark.parametrize("forcefield_id", ["charmm36", "glycam06"])
def test_real_force_field_energies_agree_across_formats(tmp_path, registry, forcefield_id):
    """Functionalized chain, real force-field files: every format gives the
    reference energy within 0.01 kcal/mol (coordinates written with 6 decimals)."""
    pytest.importorskip("openmm")
    directory = forcefield_directory(forcefield_id) or REAL[forcefield_id]
    if not directory.is_dir():
        pytest.skip(f"the files of {forcefield_id} are not available")
    forcefield = load_forcefield(forcefield_id, directory, registry=registry)
    chain = build_chain([RES] * 4, LINK, registry)
    steps = [
        Step("methyl", Target(sites=((0, 1, "O3"),))),
        Step("sulfate", Target(sites=((0, 2, "O6"),))),
        Step("acetyl", Target(sites=((0, 3, "O2"),))),
        Step("carboxylate", Target(sites=((0, 4, "O6"),))),
    ]
    ions = Counterions() if forcefield_id == "charmm36" else None
    modified, _ = functionalize(chain, steps, seed=1, registry=registry, counterions=ions)
    system, topology = assign(modified, forcefield, registry=registry)
    _check_every_format(system, topology, tmp_path)


@pytest.mark.parametrize("forcefield_id", ["charmm36", "glycam06"])
def test_real_force_field_functionalized_crystal(tmp_path, registry, forcefield_id):
    """Reference system "functionalized crystal", real files: a finite crystal
    with sulfate and methyl groups on its surface (and sodium with CHARMM36)."""
    pytest.importorskip("openmm")
    directory = forcefield_directory(forcefield_id) or REAL[forcefield_id]
    if not directory.is_dir():
        pytest.skip(f"the files of {forcefield_id} are not available")
    forcefield = load_forcefield(forcefield_id, directory, registry=registry)
    crystal = build_crystal("cellulose_Ibeta", Supercell(2, 2), dp=4, registry=registry)
    surface = Scope(positions=("O2", "O3", "O6"), location="surface")
    steps = [Step("sulfate", Target(ds=0.2), surface), Step("methyl", Target(ds=0.2), surface)]
    ions = Counterions() if forcefield_id == "charmm36" else None
    modified, report = functionalize(crystal, steps, seed=2, registry=registry, counterions=ions)
    assert all(report.ds_by_modification[name] > 0 for name in ("sulfate", "methyl"))
    system, topology = assign(modified, forcefield, registry=registry)
    assert topology.complete and system.box is None
    _check_every_format(system, topology, tmp_path)


# ------------------------------------------------- water and periodic boxes
# A made-up three-site water in CHARMM format (invented numbers except the
# geometry), so that the solvent paths run without the real force field.
SYNTHETIC_WATER = """* invented water for the tests
*
read rtf card append
* water
*
36 1
MASS -1 OT 15.9994 O
MASS -1 HT 1.008 H

RESI TIP3 0.000 NOANG NODIH
GROUP
ATOM OH2 OT -0.8
ATOM H1 HT 0.4
ATOM H2 HT 0.4
BOND OH2 H1 OH2 H2 H1 H2
ANGLE H1 OH2 H2
END

read para card flex append
* water
*
BONDS
HT HT 0.0 1.5139
HT OT 450.0 0.9572
ANGLES
HT OT HT 55.0 104.52
NONBONDED nbxmod 5 atom cdiel fshift vatom vdistance vfswitch -
cutnb 14.0 ctofnb 12.0 ctonnb 10.0 eps 1.0 e14fac 1.0 wmin 1.5
HT 0.0 -0.046 0.2245
OT 0.0 -0.15 1.77
END
"""


def _synthetic_charmm(tmp_path) -> ForceField:
    forcefield = ForceField("charmm36", "charmm")
    for name, text in (
        ("t.rtf", SYNTHETIC_RTF), ("t.prm", SYNTHETIC_PRM), ("u.str", USER_STR),
        ("w.str", SYNTHETIC_WATER),
    ):  # fmt: skip
        (tmp_path / name).write_text(text, encoding="utf-8")
        read_charmm_file(forcefield, tmp_path / name)
    return forcefield


@pytest.fixture
def wet_case(tmp_path, registry):
    """A sulfated chain with its counterion in water, made-up force field."""
    chain = build_chain([RES] * 2, LINK, registry)
    step = Step("sulfate", Target(sites=((0, 2, "O6"),)))
    system, _ = functionalize(chain, [step], seed=1, registry=registry, counterions=Counterions())
    system = solvate(system, padding=7.0, seed=5, registry=registry)
    return assign(system, _synthetic_charmm(tmp_path), registry=registry)


def test_water_is_assigned_and_found(wet_case):
    system, topology = wet_case
    waters = find_waters(system, topology)
    assert len(waters) == system.provenance["solvent"]["molecules"] > 100
    assert set(topology.atom_residue_names[waters.atoms[:, 0]].tolist()) == {"TIP3"}
    assert waters.oh == 0.9572 and waters.hh == pytest.approx(1.5139, abs=1e-4)
    assert waters.hydrogen_type == "HT"
    # the H-H distance of the force-field residue is a constraint, not a bond or an angle
    assert system.n_bonds == len(topology.bonds)
    water_angles = np.isin(topology.angles[:, 1], waters.atoms[:, 0]).sum()
    assert water_angles == len(waters)
    assert topology.net_charge == pytest.approx(0.0, abs=1e-6)


def test_gromacs_writes_rigid_water_with_a_flexible_alternative(wet_case, tmp_path):
    system, topology = wet_case
    files = write_gromacs(system, topology, tmp_path)
    text = files["top"].read_text()
    waters = len(find_waters(system, topology))
    assert _sections(text)["molecules"] == [["M1", "1"], ["M2", "1"], ["SOL", str(waters)]]
    water = text[text.index("  SOL  3") : text.index("[ system ]")]
    assert water.index("#ifndef FLEXIBLE") < water.index("[ settles ]") < water.index("#else")
    assert water.index("#else") < water.index("[ bonds ]") < water.index("#endif")
    settles = water.split("[ settles ]")[1].splitlines()[2].split()
    assert float(settles[2]) == pytest.approx(0.09572) and float(settles[3]) == pytest.approx(
        0.15139, abs=1e-5
    )
    assert (
        files["gro"].read_text().splitlines()[-1].split()[0]
        == f"{system.box.matrix[0, 0] / 10:.5f}"
    )


def test_charmm_and_lammps_files_hold_water_rigid(wet_case, tmp_path):
    system, topology = wet_case
    waters = len(find_waters(system, topology))
    files = write_charmm(system, topology, tmp_path / "charmm")
    psf = files["psf"].read_text()
    assert f"{system.n_bonds + waters:10d} !NBOND" in psf  # the H-H bond of each water
    assert re.search(r"^HT +HT +0\.00000 +1\.5139\d ! rigid water", files["prm"].read_text(), re.M)
    assert "rigidBonds         water" in files["namd"].read_text()
    # CHARMM re-centres water and ions by residue, and leaves the chain whole
    charmm = files["charmm"].read_text()
    assert "image byres select segid W end" in charmm and "select all" not in charmm
    assert "! 1 segment(s) of molecules with several residues: not re-centred" in charmm
    assert "crystal define" in charmm and "mini abnr" in charmm
    script = write_lammps(system, topology, tmp_path / "lammps")["input"].read_text()
    assert re.search(r"fix rigid_water all shake 1\.0e-6 200 0 b \d+ a \d+", script)
    assert "boundary        p p p" in script


def test_box_is_written_in_reduced_form(tmp_path, registry):
    crystal = build_crystal(
        "cellulose_II", Supercell(2, 2, (True, True)), repeats=2, periodic_chain=True,
        registry=registry,
    )  # fmt: skip
    matrix = crystal.box.matrix
    assert abs(matrix[1, 0]) > matrix[0, 0] / 2  # as built, b leans by more than half of a
    reduced = with_reduced_box(crystal)
    assert abs(reduced.box.matrix[1, 0]) <= reduced.box.matrix[0, 0] / 2
    assert reduced.box.volume == pytest.approx(crystal.box.volume)
    assert np.array_equal(reduced.xyz, crystal.xyz)
    system, topology = assign(crystal, _synthetic_charmm(tmp_path), registry=registry)
    files = write_gromacs(system, topology, tmp_path / "out")
    box = [float(v) for v in files["gro"].read_text().splitlines()[-1].split()]
    assert abs(box[5]) <= box[0] / 2 + 1e-5  # b_x against a_x
    # the bonded energy does not depend on which equivalent box is used
    before = single_point_energy(system, topology)["total"]
    assert single_point_energy(reduced, topology)["total"] == pytest.approx(before, abs=1e-8)


def _periodic_openmm(openmm_system, system):
    """Total and bonded energy with every force applied across the box."""
    import openmm
    from openmm import unit

    openmm_system.setDefaultPeriodicBoxVectors(
        *[openmm.Vec3(*row) for row in system.box.matrix / 10.0]
    )
    bonded_groups = set()
    for number, force in enumerate(openmm_system.getForces()):
        force.setForceGroup(number)
        if hasattr(force, "setUsesPeriodicBoundaryConditions"):
            force.setUsesPeriodicBoundaryConditions(True)
            bonded_groups.add(number)
        # leave out what the two readers switch on differently by default
        if isinstance(force, openmm.NonbondedForce):
            force.setUseSwitchingFunction(False)
            force.setUseDispersionCorrection(False)
        if isinstance(force, openmm.CustomNonbondedForce):
            force.setUseSwitchingFunction(False)
            force.setUseLongRangeCorrection(False)
    context = openmm.Context(
        openmm_system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("CPU")
    )
    context.setPositions(system.xyz / 10.0)

    def energy(**options) -> float:
        state = context.getState(getEnergy=True, **options)
        return float(state.getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole))

    return energy(), energy(groups=bonded_groups), context


def _openmm_systems(system, topology, tmp_path, cutoff_nm):
    """The structure as OpenMM reads it from the GROMACS and from the CHARMM files."""
    from openmm import app, unit

    system = with_reduced_box(system)
    vectors = [row * unit.nanometer for row in (system.box.matrix / 10.0).tolist()]
    top = app.GromacsTopFile(
        str(write_gromacs(system, topology, tmp_path / "gromacs")["top"]),
        periodicBoxVectors=vectors, defines={"FLEXIBLE": "1"},
    )  # fmt: skip
    options = {"nonbondedMethod": app.PME, "constraints": None, "rigidWater": False,
               "ewaldErrorTolerance": 1e-6}  # fmt: skip
    from_gromacs = top.createSystem(nonbondedCutoff=cutoff_nm, **options)
    files = write_charmm(system, topology, tmp_path / "charmm")
    psf = app.CharmmPsfFile(str(files["psf"]))
    a, b, c, alpha, beta, gamma = system.box.parameters
    psf.setBox(a * unit.angstrom, b * unit.angstrom, c * unit.angstrom,
               alpha * unit.degree, beta * unit.degree, gamma * unit.degree)  # fmt: skip
    from_charmm = psf.createSystem(
        app.CharmmParameterSet(str(files["prm"])), nonbondedCutoff=cutoff_nm * unit.nanometer,
        switchDistance=0 * unit.nanometer, **options,
    )  # fmt: skip
    return system, from_gromacs, from_charmm


def test_openmm_periodic_energies_of_a_solvated_chain(wet_case, tmp_path):
    """Chain, counterion and water in a box: the bonded energy matches the
    reference, the two formats give the same total with PME, and a short
    minimization of the rigid-water topology runs."""
    pytest.importorskip("openmm")
    import openmm
    from openmm import app, unit

    system, topology = wet_case
    reference = single_point_energy(system, topology)["total"]
    system, from_gromacs, from_charmm = _openmm_systems(system, topology, tmp_path, 0.7)
    total_g, bonded_g, _ = _periodic_openmm(from_gromacs, system)
    total_c, bonded_c, _ = _periodic_openmm(from_charmm, system)
    assert bonded_g == pytest.approx(reference, abs=1e-3)
    assert bonded_c == pytest.approx(reference, abs=1e-3)
    assert total_g == pytest.approx(total_c, abs=0.01)

    vectors = [row * unit.nanometer for row in (system.box.matrix / 10.0).tolist()]
    rigid = app.GromacsTopFile(str(tmp_path / "gromacs/system.top"), periodicBoxVectors=vectors)
    rigid_system = rigid.createSystem(
        nonbondedMethod=app.PME, nonbondedCutoff=0.7, constraints=app.HBonds
    )
    assert rigid_system.getNumConstraints() >= 3 * len(find_waters(system, topology))
    start, _, context = _periodic_openmm(rigid_system, system)
    openmm.LocalEnergyMinimizer.minimize(context, 10.0, 100)
    state = context.getState(getEnergy=True)
    end = state.getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)
    assert end < start - 100.0


def test_openmm_bonded_energy_of_chains_bonded_across_the_box(tmp_path, registry):
    pytest.importorskip("openmm")
    crystal = build_crystal(
        "cellulose_II", Supercell(2, 2, (True, True)), repeats=2, periodic_chain=True,
        registry=registry,
    )  # fmt: skip
    system, topology = assign(crystal, _synthetic_charmm(tmp_path), registry=registry)
    assert np.any(system.bond_image != 0)
    reference = single_point_energy(system, topology)["total"]
    system, from_gromacs, from_charmm = _openmm_systems(system, topology, tmp_path, 0.6)
    total_g, bonded_g, _ = _periodic_openmm(from_gromacs, system)
    total_c, bonded_c, _ = _periodic_openmm(from_charmm, system)
    assert bonded_g == pytest.approx(reference, abs=1e-3)
    assert bonded_c == pytest.approx(reference, abs=1e-3)
    assert total_g == pytest.approx(total_c, abs=0.01)


@pytest.mark.parametrize("forcefield_id", ["charmm36", "glycam06"])
def test_real_force_field_periodic_crystal(tmp_path, registry, forcefield_id):
    """Reference system "plain crystal", real files: bonded energy across the box."""
    pytest.importorskip("openmm")
    from openmm import app, unit

    directory = forcefield_directory(forcefield_id) or REAL[forcefield_id]
    if not directory.is_dir():
        pytest.skip(f"the files of {forcefield_id} are not available")
    forcefield = load_forcefield(forcefield_id, directory, registry=registry)
    crystal = build_crystal(
        "cellulose_Ibeta", Supercell(2, 2, (True, True)), repeats=2, periodic_chain=True,
        registry=registry,
    )  # fmt: skip
    system, topology = assign(crystal, forcefield, registry=registry)
    reference = single_point_energy(system, topology)["total"]
    vectors = [row * unit.nanometer for row in (system.box.matrix / 10.0).tolist()]
    top = app.GromacsTopFile(
        str(write_gromacs(system, topology, tmp_path)["top"]), periodicBoxVectors=vectors
    )
    openmm_system = top.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=0.6, constraints=None)
    _, bonded, _ = _periodic_openmm(openmm_system, system)
    assert bonded == pytest.approx(reference, abs=0.01)


def test_real_charmm36_chain_in_water(tmp_path, registry):
    """Reference system "single chain in water", real CHARMM36 files."""
    pytest.importorskip("openmm")
    directory = forcefield_directory("charmm36") or REAL["charmm36"]
    if not directory.is_dir():
        pytest.skip("the files of charmm36 are not available")
    forcefield = load_forcefield("charmm36", directory, registry=registry)
    chain = build_chain([RES] * 4, LINK, registry)
    step = Step("sulfate", Target(sites=((0, 2, "O6"),)))
    system, _ = functionalize(chain, [step], seed=1, registry=registry, counterions=Counterions())
    system = solvate(system, padding=9.0, seed=3, registry=registry)
    system, topology = assign(system, forcefield, registry=registry)
    assert topology.complete and "TIP3" in topology.atom_residue_names
    reference = single_point_energy(system, topology)["total"]
    system, from_gromacs, from_charmm = _openmm_systems(system, topology, tmp_path, 0.9)
    total_g, bonded_g, _ = _periodic_openmm(from_gromacs, system)
    total_c, bonded_c, _ = _periodic_openmm(from_charmm, system)
    assert bonded_g == pytest.approx(reference, abs=0.01)
    assert bonded_c == pytest.approx(reference, abs=0.01)
    assert total_g == pytest.approx(total_c, abs=0.05)  # includes the sodium pair parameters


# ------------------------------------------------------------ water models
def _release_directory(tmp_path) -> Path:
    """Made-up files under the names of the CHARMM36 release, with two waters."""
    texts = {
        "top_all36_carb.rtf": SYNTHETIC_RTF,
        "par_all36_carb.prm": SYNTHETIC_PRM,
        "par_all36_cgenff.prm": "* no parameters\n*\n",
        "stream/carb/toppar_all36_carb_imlab.str": USER_STR,
        "toppar_water_ions.str": SYNTHETIC_WATER,
        "non_charmm/toppar_water_ions_spc.str": SYNTHETIC_WATER.replace("RESI TIP3", "RESI SPC")
        .replace("450.0 0.9572", "450.0 1.0")
        .replace("0.0 1.5139", "0.0 1.633")
        .replace("55.0 104.52", "55.0 109.47"),
    }
    for name, text in texts.items():
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).write_text(text, encoding="utf-8")
    return tmp_path


def test_water_models_of_a_force_field_are_listed_with_their_standing(registry):
    models = water_models("charmm36", registry)
    assert models[0].id == "tip3p" and models[0].status == "standard"
    assert [m.status for m in models].count("standard") == 1
    by_status = {status: {m.id for m in models if m.status == status} for status in STATUSES}
    assert by_status["alternative"] == {"spc", "spce", "tip3p_pme_b", "tip3p_pme_f"}
    assert by_status["unsupported"] == {"tip4p", "tip4p_2005", "tip4p_ew", "tip5p", "tip5p_ew"}
    for model in models:
        assert model.note and (model.source.citation or model.source.doi)
        if model.status == "unsupported":
            assert model.solvent is None
        else:  # the solvent definition names a residue of this force field
            assert "charmm36" in registry.residue(model.solvent).forcefields
    (glycam,) = water_models("glycam06", registry)
    assert glycam.id == "tip3p" and glycam.status == "standard" and glycam.solvent == "water"
    assert "AmberTools" in glycam.directory  # its files are not in the GLYCAM release


def test_selecting_a_water_model(tmp_path, registry):
    directory = _release_directory(tmp_path)
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # the standard model gives no warning
        standard = load_forcefield("charmm36", directory, registry=registry, verify=False)
    assert standard.water_model == "tip3p" and "TIP3" in standard.residues
    with pytest.warns(WaterModelWarning, match="not the water of CHARMM36.*TIP3P"):
        spc = load_forcefield("charmm36", directory, water="spc", registry=registry, verify=False)
    assert spc.water_model == "spc" and "SPC" in spc.residues and "TIP3" not in spc.residues
    assert [f.name for f in spc.files][-1] == "toppar_water_ions_spc.str"
    with pytest.raises(ForceFieldFileError, match="four sites"):
        load_forcefield("charmm36", directory, water="tip4p", registry=registry, verify=False)
    with pytest.raises(ForceFieldFileError, match=r"no water model 'opc'.*tip3p, spc"):
        load_forcefield("charmm36", directory, water="opc", registry=registry, verify=False)
    (tmp_path / "a").mkdir()
    with pytest.raises(ForceFieldFileError, match="no water model 'spce'"):
        load_forcefield("glycam06", _amber_files(tmp_path / "a"), water="spce",
                        registry=registry, verify=False)  # fmt: skip
    with pytest.raises(ForceFieldFileError, match=r"AmberTools.*POLYSACC_FF_GLYCAM06_WATER"):
        load_forcefield("glycam06", _amber_files(tmp_path / "a"), water="tip3p",
                        registry=registry, verify=False)  # fmt: skip

    # the solvent must be the one of the model that was read
    chain = build_chain([RES] * 2, LINK, registry)
    wet = solvate(chain, solvent="water_spc", padding=6.0, registry=registry)
    system, topology = assign(wet, spc, registry=registry)
    assert topology.complete and "SPC" in topology.atom_residue_names
    waters = find_waters(system, topology)
    assert waters.oh == pytest.approx(1.0) and waters.hh == pytest.approx(1.633)
    settles = write_gromacs(system, topology, tmp_path / "out")["top"].read_text()
    row = settles.split("[ settles ]")[1].splitlines()[2].split()
    assert float(row[2]) == pytest.approx(0.1) and float(row[3]) == pytest.approx(0.1633, abs=1e-5)
    with pytest.raises(IncompleteTopologyError, match="read with water model spc"):
        assign(solvate(chain, padding=6.0, registry=registry), spc, registry=registry)


@pytest.mark.parametrize("water", ["spc", "spce", "tip3p_pme_b", "tip3p_pme_f"])
def test_real_charmm36_alternative_water_models(tmp_path, registry, water):
    """Every usable water file of the release is the recorded one and gives a
    complete, neutral topology for a chain in that water."""
    directory = forcefield_directory("charmm36") or REAL["charmm36"]
    if not directory.is_dir():
        pytest.skip("the files of charmm36 are not available")
    with pytest.warns(WaterModelWarning):
        forcefield = load_forcefield("charmm36", directory, water=water, registry=registry)
    model = next(m for m in water_models("charmm36", registry) if m.id == water)
    chain = build_chain([RES] * 2, LINK, registry)
    wet = solvate(chain, solvent=model.solvent, padding=6.0, registry=registry)
    system, topology = assign(wet, forcefield, registry=registry)
    assert topology.complete and float(topology.charges.sum()) == pytest.approx(0.0, abs=1e-6)
    waters = find_waters(system, topology)
    assert len(waters) == wet.provenance["solvent"]["molecules"]
    template = registry.residue(model.solvent).template.coordinates
    assert waters.oh == pytest.approx(np.linalg.norm(template["H1"]), abs=1e-4)
    assert waters.hh == pytest.approx(
        np.linalg.norm(np.subtract(template["H1"], template["H2"])), abs=2e-3
    )
    for write in (write_gromacs, write_charmm, write_lammps):
        write(system, topology, tmp_path / write.__name__)


# ------------------------------------------- AMBER family: water and ions
def _lib(
    units: dict[str, tuple[str, list[tuple[str, str, int, float]], list[tuple[int, int]]]],
) -> str:
    """A library file with the tables that are read: unit -> (residue name,
    atoms as (name, type, atomic number, charge), bonds by atom number)."""
    lines = ["!!index array str"] + [f' "{name}"' for name in units]
    for name, (residue, atoms, bonds) in units.items():
        lines.append(
            f"!entry.{name}.unit.atoms table  str name  str type  int typex  int resx  "
            "int flags  int seq  int elmnt  dbl chg"
        )
        lines += [
            f' "{a}" "{t}" 0 1 131072 {i} {z} {q:.6f}' for i, (a, t, z, q) in enumerate(atoms, 1)
        ]
        if bonds:
            lines.append(
                f"!entry.{name}.unit.connectivity table  int atom1x  int atom2x  int flags"
            )
            lines += [f" {i} {j} 1" for i, j in bonds]
        lines.append(f"!entry.{name}.unit.name single str")
        lines.append(f' "{name}"')
        lines.append(
            f"!entry.{name}.unit.residues table  str name  int seq  int childseq  "
            "int startatomx  str restype  int imagingx"
        )
        count = 2 if name.endswith("BOX") else 1
        lines += [f' "{residue}" {i} 4 1 "w" 1' for i in range(1, count + 1)]
    return "\n".join(lines) + "\n"


WATER_ATOMS = [("O", "OW", 8, -0.8), ("H1", "HW", 1, 0.4), ("H2", "HW", 1, 0.4)]


def _amber_water_directory(tmp_path) -> Path:
    """Made-up files under the names of the AmberTools water and ion files."""
    ions = {
        "Na+": ("Na+", [("Na+", "Na+", 11, 1.0)], []),
        "Ce": ("Ce", [("Ce", "Na+", 11, 4.0)], []),
        "CE": ("CE", [("CE", "Na+", 11, 3.0)], []),
    }
    solvents = {
        "TP3": ("WAT", WATER_ATOMS, [(2, 1), (2, 3), (3, 1)]),
        "TIP3PBOX": ("WAT", WATER_ATOMS * 2, []),  # more than one residue: not read
    }
    water = (
        "invented water\nMASS\nOW 16.0\nHW 1.008\n\nBOND\nOW-HW  500.0  0.9572\n"
        "HW-HW  500.0  1.5136\n\nANGLE\nHW-OW-HW  100.0  104.52\n\n"
        "NONBON\n  OW  1.77  0.15\n  HW  0.0  0.0\n\n"
    )
    ion = "invented ions\nMASS\nNa+ 22.99\n\nNONBON\n  Na+  1.4  0.09\n\n"
    empty = "nothing\nMASS\n\n"
    texts = {
        "lib/atomic_ions.lib": _lib(ions), "lib/solvents.lib": _lib(solvents),
        "parm/frcmod.tip3p": water, "parm/frcmod.ions1lm_126_tip3p": empty,
        "parm/frcmod.ionsjc_tip3p": ion, "parm/frcmod.ions234lm_126_tip3p": empty,
    }  # fmt: skip
    for name, text in texts.items():
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).write_text(text, encoding="utf-8")
    return tmp_path


@pytest.fixture
def amber_wet_case(tmp_path, registry):
    """A sulfated chain, its sodium ion and water, made-up AMBER-format files."""
    (tmp_path / "ff").mkdir()
    forcefield = load_forcefield(
        "glycam06", _amber_files(tmp_path / "ff"), registry=registry, verify=False,
        water_directory=_amber_water_directory(tmp_path / "water"),
    )  # fmt: skip
    chain = build_chain([RES] * 3, LINK, registry)
    step = Step("sulfate", Target(sites=((0, 2, "O6"),)))
    system, _ = functionalize(chain, [step], seed=1, registry=registry, counterions=Counterions())
    system = solvate(system, padding=7.0, seed=5, registry=registry)
    return forcefield, *assign(system, forcefield, registry=registry)


def test_library_files_give_water_and_ions(amber_wet_case):
    forcefield, system, topology = amber_wet_case
    assert forcefield.water_model == "tip3p"
    assert [f.name for f in forcefield.files][3:5] == ["atomic_ions.lib", "solvents.lib"]
    assert "TIP3PBOX" not in forcefield.residues  # units of several residues are left out
    water = forcefield.residues["TP3"]
    assert water.label == "WAT" and len(water.bonds) == 3
    assert forcefield.residues["NA+"].atoms == {"Na+": ("Na+", 1.0)}
    assert forcefield.types["Na+"].element == "Na" and forcefield.types["OW"].element == "O"
    assert forcefield.residues["CE"].unsupported  # Ce and CE cannot be told apart

    assert topology.complete and topology.net_charge == pytest.approx(0.0, abs=1e-6)
    waters = find_waters(system, topology)
    assert len(waters) == system.provenance["solvent"]["molecules"] > 0
    names = set(topology.atom_residue_names.tolist())
    assert {"WAT", "Na+"} <= names and "TP3" not in names
    assert "Na+" in topology.atom_names.tolist()
    # the hydrogen-hydrogen distance of the residue is kept apart from the bonds
    assert len(topology.rigid_bonds) == len(waters) and len(topology.bonds) == system.n_bonds
    assert {p.b0 for p in topology.rigid_bond_parameters} == {1.5136}
    assert waters.oh == pytest.approx(0.9572) and waters.hh == pytest.approx(1.5136)


def _water_form_difference(system, topology) -> float:
    """Energy of water as LEaP writes it (three bonds, no angle) minus its
    energy with two bonds and an angle, in kcal/mol."""
    xyz = system.xyz
    with_bond = sum(
        p.k * (np.linalg.norm(xyz[i] - xyz[j]) - p.b0) ** 2
        for (i, j), p in zip(topology.rigid_bonds.tolist(), topology.rigid_bond_parameters)
    )
    ends = {(min(i, j), max(i, j)) for i, j in topology.rigid_bonds.tolist()}
    with_angle = 0.0
    for (i, j, k), index in zip(topology.angles.tolist(), topology.angle_index.tolist()):
        if (min(i, k), max(i, k)) in ends:
            first, second = xyz[i] - xyz[j], xyz[k] - xyz[j]
            cosine = first @ second / np.linalg.norm(first) / np.linalg.norm(second)
            p = topology.angle_parameters[index][1]
            with_angle += p.k * (np.arccos(cosine) - np.radians(p.theta0)) ** 2
    return float(with_bond - with_angle)


def test_amber_files_hold_water_the_way_leap_writes_it(amber_wet_case, tmp_path):
    _, system, topology = amber_wet_case
    files = write_amber(system, topology, tmp_path / "out")
    arranged, moved = arrange_residues(with_reduced_box(system), topology)
    waters = len(find_waters(arranged, moved))
    top = _prmtop(files["prmtop"].read_text())
    pointers = [int(v) for v in top["POINTERS"]]
    nbonh, nbona, ntheth, ntheta = pointers[2:6]
    assert nbonh + nbona == system.n_bonds + waters  # with the H-H bond of each water
    assert ntheth + ntheta == len(topology.angles) - waters  # and without its angle
    assert top["RESIDUE_LABEL"][-1] == "WAT" and "Na+" in top["RESIDUE_LABEL"]
    assert top["ATOM_NAME"][-3:] == ["O", "H1", "H2"]
    solute_residues, molecules, first_solvent = (int(v) for v in top["SOLVENT_POINTERS"])
    assert solute_residues == pointers[11] - waters and first_solvent == molecules - waters + 1
    assert {"nvt", "npt"} <= set(files)
    # every water atom excludes the other two
    counts = [int(v) for v in top["NUMBER_EXCLUDED_ATOMS"]]
    assert counts[-3:] == [2, 1, 1] and top["EXCLUDED_ATOMS_LIST"][-1] == "0"


def test_openmm_reads_amber_files_with_water(amber_wet_case, tmp_path):
    pytest.importorskip("openmm")
    import openmm
    from openmm import app, unit

    _, system, topology = amber_wet_case
    files = write_amber(system, topology, tmp_path / "out")
    arranged, moved = arrange_residues(with_reduced_box(system), topology)
    prmtop = app.AmberPrmtopFile(str(files["prmtop"]))
    flexible = prmtop.createSystem(
        nonbondedMethod=app.PME, nonbondedCutoff=0.6, constraints=None, rigidWater=False
    )
    _, bonded, _ = _periodic_openmm(flexible, arranged)
    expected = single_point_energy(arranged, moved)["total"]
    expected += _water_form_difference(arranged, moved)
    assert bonded == pytest.approx(expected, abs=1e-3)
    rigid = prmtop.createSystem(
        nonbondedMethod=app.PME, nonbondedCutoff=0.6, constraints=app.HBonds, rigidWater=True
    )
    assert rigid.getNumConstraints() >= 3 * len(find_waters(arranged, moved))
    start, _, context = _periodic_openmm(rigid, arranged)
    openmm.LocalEnergyMinimizer.minimize(context, 10.0, 100)
    end = context.getState(getEnergy=True).getPotentialEnergy()
    assert end.value_in_unit(unit.kilocalorie_per_mole) < start - 50.0


@pytest.mark.parametrize("ion", ["sodium", "potassium", "calcium"])
def test_real_glycam06_chain_in_water(tmp_path, registry, ion):
    """Reference system "single chain in water" with GLYCAM06, TIP3P and the
    ions of AmberTools: complete, neutral, and the same bonded energy from the
    AMBER and the GROMACS files."""
    pytest.importorskip("openmm")
    from openmm import app, unit

    directory = forcefield_directory("glycam06") or REAL["glycam06"]
    water = water_files_directory("glycam06") or AMBERTOOLS
    if not directory.is_dir() or not (water / "lib/solvents.lib").is_file():
        pytest.skip("the files of glycam06 and of AmberTools are not available")
    forcefield = load_forcefield("glycam06", directory, water_directory=water, registry=registry)
    chain = build_chain([RES] * 4, LINK, registry)
    steps = [Step("sulfate", Target(sites=((0, n, "O6"),))) for n in (2, 3)]
    system, _ = functionalize(chain, steps, seed=1, registry=registry, counterions=Counterions(ion))
    system = solvate(system, padding=9.0, seed=3, registry=registry)
    system, topology = assign(system, forcefield, registry=registry)
    assert topology.complete and topology.net_charge == pytest.approx(0.0, abs=1e-6)
    arranged, moved = arrange_residues(with_reduced_box(system), topology)
    reference = single_point_energy(arranged, moved)["total"]

    prmtop = app.AmberPrmtopFile(str(write_amber(system, topology, tmp_path / "amber")["prmtop"]))
    from_amber = prmtop.createSystem(
        nonbondedMethod=app.PME, nonbondedCutoff=0.9, constraints=None, rigidWater=False
    )
    _, bonded, _ = _periodic_openmm(from_amber, arranged)
    expected = reference + _water_form_difference(arranged, moved)
    assert bonded == pytest.approx(expected, abs=0.01)

    vectors = [row * unit.nanometer for row in (arranged.box.matrix / 10.0).tolist()]
    top = app.GromacsTopFile(
        str(write_gromacs(system, topology, tmp_path / "gromacs")["top"]),
        periodicBoxVectors=vectors, defines={"FLEXIBLE": "1"},
    )  # fmt: skip
    from_gromacs = top.createSystem(
        nonbondedMethod=app.PME, nonbondedCutoff=0.9, constraints=None, rigidWater=False
    )
    _, bonded, _ = _periodic_openmm(from_gromacs, arranged)
    assert bonded == pytest.approx(reference, abs=0.01)
    write_lammps(system, topology, tmp_path / "lammps")


def test_groups_of_the_same_name_on_one_residue_stay_separate(amber_case):
    """Two groups of one kind on a residue (two sulfates) are two residues in
    the files, not one residue with every atom name twice."""
    system, topology = arrange_residues(*amber_case)
    assert len(topology.atom_unit) == system.n_atoms
    serial = residue_serial(system, topology)
    group = np.nonzero(topology.atom_residue_names == "SO3")[0]
    assert len(set(serial[group].tolist())) == 1
    unit = topology.atom_unit.copy()
    unit[group[2:]] = unit.max() + 1  # as if the four atoms were two groups
    split = residue_serial(system, replace(topology, atom_unit=unit))
    assert len(set(split[group].tolist())) == 2 and split.max() == serial.max() + 1


def test_real_glycam06_two_sulfates_on_one_residue(tmp_path, registry):
    directory = forcefield_directory("glycam06") or REAL["glycam06"]
    if not directory.is_dir():
        pytest.skip("the files of glycam06 are not available")
    forcefield = load_forcefield("glycam06", directory, registry=registry)
    chain = build_chain([RES] * 4, LINK, registry)
    step = Step("sulfate", Target(sites=((0, 2, "O2"), (0, 2, "O3"), (0, 2, "O6"))))
    system, _ = functionalize(chain, [step], seed=1, registry=registry)
    system, topology = assign(system, forcefield, registry=registry)
    assert topology.complete
    top = _prmtop(write_amber(system, topology, tmp_path)["prmtop"].read_text())
    assert top["RESIDUE_LABEL"].count("SO3") == 3
    starts = [int(v) - 1 for v in top["RESIDUE_POINTER"]] + [system.n_atoms]
    for first, last in itertools.pairwise(starts):
        names = top["ATOM_NAME"][first:last]
        assert len(set(names)) == len(names)


# ------------------------------------------------------------ golden files
GOLDEN = Path(__file__).parent / "golden"


def _golden_texts(charmm_case, amber_case, tmp_path) -> dict[str, str]:
    """Topology files of the two made-up cases. Coordinate files are left out:
    their last digits may differ between platforms."""
    found = {}
    files = write_gromacs(*charmm_case, tmp_path / "a")
    found["charmm_family.top"] = files["top"].read_text(encoding="utf-8")
    files = write_charmm(*charmm_case, tmp_path / "b")
    found["charmm_family.psf"] = files["psf"].read_text(encoding="utf-8")
    found["charmm_family.prm"] = files["prm"].read_text(encoding="utf-8")
    files = write_lammps(*charmm_case, tmp_path / "c")
    found["charmm_family.settings"] = files["settings"].read_text(encoding="utf-8")
    found["charmm_family.in.min"] = files["input"].read_text(encoding="utf-8")
    files = write_amber(*amber_case, tmp_path / "d")
    found["amber_family.prmtop"] = files["prmtop"].read_text(encoding="utf-8")
    # the tool version and the checksums of the temporary test files vary; so
    # does the padding of a fixed-width title line that holds the version
    texts = {}
    for name, text in found.items():
        text = re.sub(r"SHA-1 [0-9a-f]{40}", "SHA-1 <checksum>", text)
        text = text.replace(__version__, "<v>")
        texts[name] = re.sub(r"^(.*<v>.*?) +$", r"\1", text, flags=re.MULTILINE)
    return texts


def test_exported_files_do_not_change_unintentionally(charmm_case, amber_case, tmp_path):
    """Byte-for-byte comparison with the files in ``tests/golden``. After an
    intended change, run pytest once with POLYSACC_UPDATE_GOLDEN=1 and review
    the differences before committing them."""
    texts = _golden_texts(charmm_case, amber_case, tmp_path)
    if os.environ.get("POLYSACC_UPDATE_GOLDEN"):
        GOLDEN.mkdir(exist_ok=True)
        for name, text in texts.items():
            (GOLDEN / name).write_text(text, encoding="utf-8", newline="\n")
    for name, text in texts.items():
        expected = (GOLDEN / name).read_text(encoding="utf-8")
        assert text == expected, f"{name} differs from tests/golden/{name}"


def test_charmm_title_lines_fit_the_command_line_of_charmm(charmm_case, tmp_path):
    """CHARMM stops on a longer line (found with c51b1), whatever the number of files."""
    system, topology = charmm_case
    names = [
        replace(topology.files[0], name=f"toppar_all36_carb_file_number_{i}.str") for i in range(6)
    ]
    topology = replace(topology, files=names)
    files = write_charmm(system, topology, tmp_path)
    for key in ("psf", "crd", "rtf", "prm", "charmm", "namd"):
        text = files[key].read_text()
        title = [line for line in text.splitlines() if line.startswith(("*", "#"))]
        assert max(len(line) for line in title) <= 80
        assert all(name.name in text for name in names)
