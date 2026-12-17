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
import re
from pathlib import Path

import numpy as np
import pytest

from polysacc.build import Supercell, build_chain, build_crystal
from polysacc.chem import Counterions, Step, Target, functionalize
from polysacc.export import (
    ExportError,
    format_prmtop,
    format_psf,
    format_top,
    write_amber,
    write_charmm,
    write_gromacs,
    write_lammps,
)
from polysacc.export.common import arrange_residues, molecule_blocks, pairs_14
from polysacc.ff import ForceField, assign, forcefield_directory, load_forcefield, read_charmm_file
from polysacc.validate.energy import COULOMB, single_point_energy
from test_forcefield import SYNTHETIC_PRM, SYNTHETIC_RTF, USER_STR, _amber_files

RES, LINK = "bDGlcp", "b14"
REPO = Path(__file__).resolve().parents[1]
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
    assert "read psf card name system.psf" in files["charmm"].read_text()
    assert "1-4scaling         1.0" in files["namd"].read_text()
    assert files["pdb"].read_text().count("ATOM") == system.n_atoms


def test_charmm_input_warns_about_bonds_across_the_box(tmp_path, registry):
    forcefield = ForceField("charmm36", "charmm")
    for name, text in (("t.rtf", SYNTHETIC_RTF), ("t.prm", SYNTHETIC_PRM)):
        (tmp_path / name).write_text(text, encoding="utf-8")
        read_charmm_file(forcefield, tmp_path / name)
    crystal = build_crystal(
        "cellulose_Ibeta", Supercell(1, 1, (True, True)), repeats=1, periodic_chain=True,
        registry=registry,
    )  # fmt: skip
    system, topology = assign(crystal, forcefield, registry=registry)
    files = write_charmm(system, topology, tmp_path / "out")
    assert "bonded to their own periodic images" in files["charmm"].read_text()
    assert "crystal define triclinic" in files["charmm"].read_text()
    assert "cellBasisVector3" in files["namd"].read_text()
    assert format_psf(system, topology).count("!NATOM") == 1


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
