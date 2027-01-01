"""Generate the chitin crystal definitions from the deposited structures.

Development tool, not part of the installed package. It needs ``gemmi``
(see requirements-dev.txt). Run from the repository root:

    python tools/make_chitin_data.py

Inputs (supporting information of the two articles; see the file headers):
    reference/structures/chitin/Sikorski2009_alpha_chitin_300K.pdb   alpha-chitin
    reference/structures/chitin/Nishiyama2011_beta_chitin.cif        beta-chitin
Outputs: YAML files under src/polysacc/data/crystals/. Review the diff before
committing. The residue (N-acetyl-beta-D-glucosamine) and the linkage are the
ones the package already has; only their coordinates in the crystals are new.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import gemmi
import numpy as np

from make_cellulose_data import DATA, ROOT, dump, number, rounded
from polysacc.core.cell import cell_matrix, parse_symmetry_operation
from polysacc.core.geometry import dihedral
from polysacc.defs.loader import Registry

SOURCE_DIR = ROOT / "reference" / "structures" / "chitin"
RESIDUE = "bDGlcpNAc"
LINKAGE = "b14"
MAX_HEAVY_BOND = 1.75  # angstrom, sanity limits for bonds read from a file
MAX_H_BOND = 1.25

SIKORSKI_2009 = {
    "doi": "10.1021/bm801251e",
    "citation": "Sikorski, Hori, Wada, Biomacromolecules 2009, 10, 1100-1105",
}
NISHIYAMA_2011 = {
    "doi": "10.1021/ma102240r",
    "citation": "Nishiyama, Noishiki, Wada, Macromolecules 2011, 44, 950-957",
}

# alpha-chitin: the labels of the deposited model and the atom names of the residue.
# The glycosidic oxygen OAA is bonded to C1 (CAD) of its own residue and to C4
# (CAJ) of the next; it is given to the residue whose C4 it is bonded to.
ALPHA_HEAVY = {
    "CAD": "C1", "CAE": "C2", "CAH": "C3", "CAJ": "C4", "CAB": "C5", "CAK": "C6",
    "OAC": "O5", "OAI": "O3", "OAL": "O6", "OAA": "GLYCOSIDIC", "NAF": "N",
    "CAG": "C", "OAM": "O", "CAN": "CT",
}  # fmt: skip
# hydrogens, in the order in which lines with the same label follow each other
ALPHA_HYDROGEN = {
    "HAD": ["H1"], "HAE": ["H2"], "HAH": ["H3"], "HAJ": ["H4"], "HAB": ["H5"],
    "HAF": ["HN"], "HAI": ["HO3"], "HAK": ["H61", "H62"], "HAL": ["HO6"],
    "HAN": ["HT1", "HT2", "HT3"],
}  # fmt: skip
ALPHA_OPS = ["x, y, z", "-x+1/2, -y, z+1/2", "-x, y+1/2, -z+1/2", "x+1/2, -y+1/2, -z"]
# atoms that the file gives in two positions (alternate location A or B)
ALPHA_TWO_POSITIONS = {"C6", "O6", "H61", "H62", "HO6"}

BETA_NAMES = {
    "N1": "N", "H1A": "HN", "C7": "C", "O7": "O", "C8": "CT", "H8A": "HT1", "H8B": "HT2",
    "H8C": "HT3", "O1": "GLYCOSIDIC", "H3A": "HO3", "H6": "HO6", "H6A": "H61", "H6B": "H62",
}  # fmt: skip


def read_alpha(path: Path) -> dict[str, Any]:
    """The cell of the file and, for each alternate location, the atoms in
    fractional coordinates by the atom names of the residue."""
    cell: list[float] = []
    atoms: dict[str, dict[str, list[float]]] = {"A": {}, "B": {}}
    occupancy: dict[str, float] = {}
    seen: dict[tuple[str, str], int] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("CRYST1"):
            cell = [float(line[6:15]), float(line[15:24]), float(line[24:33]), 90.0, 90.0, 90.0]
        if not line.startswith("ATOM"):
            continue
        label, where = line[12:16].strip(), line[16]
        xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        fractional = [xyz[i] / cell[i] for i in range(3)]
        if label in ALPHA_HEAVY:
            name = ALPHA_HEAVY[label]
        else:
            index = seen.get((label, where), 0)
            seen[(label, where)] = index + 1
            name = ALPHA_HYDROGEN[label][index]
        if name in ALPHA_TWO_POSITIONS:
            atoms[where][name] = fractional
            occupancy[where] = float(line[54:60])
        else:  # one position for both (H5 carries the letter A but is the only one)
            atoms["A"][name] = fractional
            atoms["B"][name] = fractional
    return {"cell": cell, "atoms": atoms, "occupancy": occupancy, "ops": ALPHA_OPS}


def read_beta(path: Path) -> dict[str, Any]:
    block = gemmi.cif.read_file(str(path)).sole_block()
    cell = [
        number(block.find_value(f"_cell_{k}"))
        for k in ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")
    ]
    ops = [gemmi.cif.as_string(v) for v in block.find_loop("_symmetry_equiv_pos_as_xyz")]
    atoms = {}
    for row in block.find("_atom_site_", ["label", "fract_x", "fract_y", "fract_z"]):
        atoms[BETA_NAMES.get(row[0], row[0])] = [number(row[1]), number(row[2]), number(row[3])]
    return {
        "cell": cell,
        "atoms": atoms,
        "ops": ops,
        "volume": number(block.find_value("_cell_volume")),
        "density": number(block.find_value("_exptl_crystal_density_diffrn")),
    }


def own_o4(atoms: dict[str, list[float]], ops: list[str], matrix: np.ndarray) -> list[float]:
    """The image of the glycosidic oxygen that is bonded to C4 of this residue."""
    c4 = np.array(atoms["C4"])
    oxygen = np.array(atoms["GLYCOSIDIC"])
    found = []
    for op in ops:
        rot, trans = parse_symmetry_operation(op)
        image = rot @ oxygen + trans
        image = image - np.round(image - c4)
        if float(np.linalg.norm((image - c4) @ matrix)) < MAX_HEAVY_BOND:
            found.append(image)
    if len(found) != 1:
        raise ValueError("cannot find exactly one glycosidic oxygen bonded to C4")
    return [float(v) for v in found[0]]


def whole_residue(
    atoms: dict[str, list[float]], ops: list[str], matrix: np.ndarray
) -> dict[str, list[float]]:
    """The residue with its own O4, every atom next to its bonded neighbour,
    in the order of the residue definition."""
    residue = Registry.default().residue(RESIDUE)
    given = {name: xyz for name, xyz in atoms.items() if name != "GLYCOSIDIC"}
    given["O4"] = own_o4(atoms, ops, matrix)
    out = {"C1": np.array(given["C1"], dtype=float)}
    pending = [tuple(bond) for bond in residue.bonds if bond[0] in given and bond[1] in given]
    while pending:
        progressed = False
        for a, b in list(pending):
            if a in out and b in out:
                pending.remove((a, b))
                continue
            for known, new in ((a, b), (b, a)):
                if known in out and new not in out:
                    raw = np.array(given[new], dtype=float)
                    out[new] = raw - np.round(raw - out[known])
                    length = float(np.linalg.norm((out[new] - out[known]) @ matrix))
                    limit = MAX_H_BOND if "H" in (new[0], known[0]) else MAX_HEAVY_BOND
                    if not 0.7 < length < limit:
                        raise ValueError(f"bond {known}-{new} is {length:.2f} A long")
                    pending.remove((a, b))
                    progressed = True
                    break
        if not progressed:
            raise ValueError("residue is not connected")
    missing = set(given) - set(out)
    if missing:
        raise ValueError(f"atoms not bonded to the residue: {sorted(missing)}")
    names = [atom[0] for atom in residue.atoms]
    return {name: rounded(out[name], 5) for name in names if name in out}


def omega(atoms: dict[str, list[float]], matrix: np.ndarray) -> float:
    """The torsion O5-C5-C6-O6, in degrees."""
    o5, c5, c6, o6 = (np.array(atoms[n]) @ matrix for n in ("O5", "C5", "C6", "O6"))
    return float(dihedral(o5, c5, c6, o6))


def body(
    ident: str,
    name: str,
    source: dict[str, Any],
    cell: list[float],
    ops: list[str],
    label: str,
    atoms: dict[str, list[float]],
    extra: dict[str, Any],
) -> dict[str, Any]:
    out: dict[str, Any] = {
        "kind": "crystal",
        "id": ident,
        "name": name,
        "source": source,
        "cell": dict(zip(("a", "b", "c", "alpha", "beta", "gamma"), cell)),
        "chain_axis": "c",
        "symmetry": ops,
        "linkage": LINKAGE,
        "asymmetric_unit": [{"residue": RESIDUE, "label": label, "atoms": atoms}],
    }
    out.update(extra)
    return out


def main() -> None:
    alpha_file = SOURCE_DIR / "Sikorski2009_alpha_chitin_300K.pdb"
    alpha = read_alpha(alpha_file)
    matrix = cell_matrix(*alpha["cell"])
    hydrogens = (
        "All hydrogens are the calculated positions of the deposited model (X-ray riding "
        "distances: C-H 0.96 to 0.98, N-H 0.86, O-H 0.82 angstrom), not measured ones; an "
        "energy minimization lengthens them."
    )
    alpha_reference = {
        "cell_volume": {
            "value": 927.0,
            "unit": "angstrom^3",
            "source": {**SIKORSKI_2009, "note": "_cell_volume of 300K.cif"},
        },
        "density": {
            "value": 1.456,
            "unit": "g/cm^3",
            "source": {**SIKORSKI_2009, "note": "_exptl_crystal_density_diffrn of 300K.cif"},
        },
    }
    # The article calls the more populated position O6A ("approximately 60:40
    # (O6A/O6B)"); in the file it carries the letter B (occupancy 0.61).
    for letter, ident, name, position in (
        (
            "B",
            "chitin_alpha",
            "alpha-chitin",
            "O6 is in the more populated of its two refined positions (O6A of the article, "
            "occupancy {occupancy:.2f}, O5-C5-C6-O6 {omega:.0f} degrees) in every residue. The "
            "article finds both positions in the crystal and proposes that they alternate "
            "between chains next to each other along a; a crystal with both is not offered. "
            "chitin_alpha_O6B has the other position.",
        ),
        (
            "A",
            "chitin_alpha_O6B",
            "alpha-chitin, O6 in its less populated position",
            "O6 is in the less populated of its two positions (O6B of the article, occupancy "
            "{occupancy:.2f}) in every residue, where the authors moved it by about 0.2 "
            "angstrom from the refined position for a better hydrogen bond (the 'modified "
            "position' of p. 1103; O5-C5-C6-O6 {omega:.0f} degrees). chitin_alpha has the "
            "more populated position.",
        ),
    ):
        atoms = whole_residue(alpha["atoms"][letter], alpha["ops"], matrix)
        angle = omega(atoms, matrix)
        print(f"{ident}: occupancy {alpha['occupancy'][letter]:.2f}, O5-C5-C6-O6 {angle:.1f}")
        dump(
            DATA / "crystals" / f"{ident}.yaml",
            "# Generated by tools/make_chitin_data.py from\n"
            f"# reference/structures/chitin/{alpha_file.name}. Do not edit.\n",
            body(
                ident,
                name,
                {
                    **SIKORSKI_2009,
                    "note": "supporting information: coordinates of the file 300Kmod.pdb (the "
                    "model refined at 300 K, with the position of the less populated O6 as "
                    "the authors modified it), cell and space group P212121 of 300K.cif",
                },
                alpha["cell"],
                alpha["ops"],
                "residue",
                atoms,
                {
                    "reference_values": alpha_reference,
                    "note": "Two antiparallel chains in the cell. "
                    + position.format(occupancy=alpha["occupancy"][letter], omega=angle)
                    + " "
                    + hydrogens
                    + " The fibre-diffraction refinement has R1 = 0.26.",
                },
            ),
        )

    beta_file = SOURCE_DIR / "Nishiyama2011_beta_chitin.cif"
    beta = read_beta(beta_file)
    matrix = cell_matrix(*beta["cell"])
    atoms = whole_residue(beta["atoms"], beta["ops"], matrix)
    print(f"chitin_beta: O5-C5-C6-O6 {omega(atoms, matrix):.1f}")
    cif = "the CIF file of the supporting information"
    dump(
        DATA / "crystals" / "chitin_beta.yaml",
        "# Generated by tools/make_chitin_data.py from\n"
        f"# reference/structures/chitin/{beta_file.name}. Do not edit.\n",
        body(
            "chitin_beta",
            "beta-chitin (anhydrous)",
            {
                **NISHIYAMA_2011,
                "note": f"coordinates, cell and space group P21 (unique axis c) of {cif}",
            },
            beta["cell"],
            beta["ops"],
            "residue",
            atoms,
            {
                "reference_values": {
                    "cell_volume": {
                        "value": beta["volume"],
                        "unit": "angstrom^3",
                        "source": {**NISHIYAMA_2011, "note": f"_cell_volume of {cif}"},
                    },
                    "density": {
                        "value": beta["density"],
                        "unit": "g/cm^3",
                        "source": {
                            **NISHIYAMA_2011,
                            "note": f"_exptl_crystal_density_diffrn of {cif}",
                        },
                    },
                },
                "note": "One chain in the cell, so all chains are parallel. The cell is the "
                "one the coordinates were deposited with; the text of the article gives "
                "a = 4.820, b = 9.247, c = 10.390 angstrom and gamma = 97.21 degrees. " + hydrogens,
            },
        ),
    )


if __name__ == "__main__":
    main()
