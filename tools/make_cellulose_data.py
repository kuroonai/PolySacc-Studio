"""Generate the cellulose definition files from the CIF files.

Development tool, not part of the installed package. It needs ``gemmi``
(see requirements-dev.txt). Run from the repository root:

    python tools/make_cellulose_data.py

Inputs (CC0, Crystallography Open Database):
    reference/structures/cellulose/COD_4114994.cif   cellulose I-beta
    reference/structures/cellulose/COD_4114383.cif   cellulose I-alpha
Inputs transcribed from the tables printed in the papers (see the file headers):
    reference/structures/cellulose/Langan2001_cellulose_II.cif    cellulose II
    reference/structures/cellulose/Wada2004_cellulose_IIII.cif    cellulose III_I
Outputs: YAML files under src/polysacc/data/. Review the diff before committing.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import gemmi
import numpy as np
import yaml

from polysacc.core.cell import cell_matrix, parse_symmetry_operation
from polysacc.core.geometry import angle, dihedral

ROOT = Path(__file__).resolve().parents[1]
CIF_DIR = ROOT / "reference" / "structures" / "cellulose"
DATA = ROOT / "src" / "polysacc" / "data"

ATOMS = [
    ("C1", "C"), ("H1", "H"), ("O1", "O"), ("HO1", "H"), ("C5", "C"), ("H5", "H"),
    ("O5", "O"), ("C2", "C"), ("H2", "H"), ("O2", "O"), ("HO2", "H"), ("C3", "C"),
    ("H3", "H"), ("O3", "O"), ("HO3", "H"), ("C4", "C"), ("H4", "H"), ("O4", "O"),
    ("HO4", "H"), ("C6", "C"), ("H61", "H"), ("H62", "H"), ("O6", "O"), ("HO6", "H"),
]  # fmt: skip
BONDS = [
    ("C1", "H1"), ("C1", "O1"), ("O1", "HO1"), ("C1", "O5"), ("C1", "C2"),
    ("C2", "H2"), ("C2", "O2"), ("O2", "HO2"), ("C2", "C3"), ("C3", "H3"),
    ("C3", "O3"), ("O3", "HO3"), ("C3", "C4"), ("C4", "H4"), ("C4", "O4"),
    ("O4", "HO4"), ("C4", "C5"), ("C5", "H5"), ("C5", "O5"), ("C5", "C6"),
    ("C6", "H61"), ("C6", "H62"), ("C6", "O6"), ("O6", "HO6"),
]  # fmt: skip
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]
MAX_HEAVY_BOND = 1.75  # angstrom, sanity limits for bonds read from a CIF
MAX_H_BOND = 1.25
LABEL = re.compile(r"^([CHOD])(\d)(\d)([AB]?)$")

PAPER_LABEL = re.compile(r"^(o?)([CHO])(\d)([oc]?)([AB]?)$")

LANGAN_2001 = {
    "doi": "10.1021/bm005612q",
    "citation": "Langan, Nishiyama, Chanzy, Biomacromolecules 2001, 2, 410-416",
}
LANGAN_1999 = {
    "doi": "10.1021/ja9916254",
    "citation": "Langan, Nishiyama, Chanzy, J. Am. Chem. Soc. 1999, 121, 9940-9946",
}
WADA_2004 = {
    "doi": "10.1021/ma0485585",
    "citation": "Wada, Chanzy, Nishiyama, Langan, Macromolecules 2004, 37, 8548-8555",
}
NISHIYAMA_2002 = {
    "doi": "10.1021/ja0257319",
    "citation": "Nishiyama, Langan, Chanzy, J. Am. Chem. Soc. 2002, 124, 9074-9082",
}
NISHIYAMA_2003 = {
    "doi": "10.1021/ja037055w",
    "citation": "Nishiyama, Sugiyama, Chanzy, Langan, J. Am. Chem. Soc. 2003, 125, 14300-14306",
}
GOMES_2012 = {
    "doi": "10.1002/jcc.22959",
    "citation": "Gomes, Skaf, J. Comput. Chem. 2012, 33, 1338-1346",
}
KUBICKI_2018 = {
    "doi": "10.1038/s41598-018-32211-w",
    "citation": "Kubicki, Yang, Sawada, O'Neill, Oehme, Cosgrove, Sci. Rep. 2018, 8, 13983",
    "license": "CC BY 4.0",
}
OEHME_2015 = {
    "doi": "10.1104/pp.114.254664",
    "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC4424011",
    "citation": "Oehme, Downton, Doblin, Wagner, Gidley, Bacic, Plant Physiol. 2015, 168, 3-17",
}
SHEETS = (
    "p. 14305: the hydrogen-bonded sheets lie 'along the 100 planes for cellulose "
    "I-beta and 110 planes for cellulose I-alpha'"
)
# Crystal faces described in the literature, in the order a form offers them.
IBETA_FACES = [
    {
        "hkl": [1, 1, 0],
        "character": "hydrophilic",
        "note": "with (1 -1 0), the faces of the diamond-shaped 36-chain model and the "
        "hydrophilic faces of the hexagonal one",
        "sources": [
            {
                **OEHME_2015,
                "note": "Introduction: 'a diamond-like shape where two hydrophilic (110 and "
                "1-10) faces are exposed' (citing Matthews et al. 2006); Figure 3 legend: "
                "'hydrophobic (100/200) and hydrophilic (110/1-10) surfaces'",
            }
        ],
    },
    {
        "hkl": [1, -1, 0],
        "character": "hydrophilic",
        "note": "see (1 1 0)",
        "sources": [{**OEHME_2015, "note": "as for (1 1 0)"}],
    },
    {
        "hkl": [1, 0, 0],
        "character": "hydrophobic",
        "note": "also written (2 0 0); parallel to the hydrogen-bonded sheets",
        "sources": [
            {**OEHME_2015, "note": "Figure 3 legend: 'hydrophobic (100/200)' surfaces"},
            {**GOMES_2012, "note": "Figure 4: 'predominantly hydrophobic (100) surfaces'"},
            {**NISHIYAMA_2003, "note": SHEETS},
        ],
    },
    {
        "hkl": [0, 1, 0],
        "character": "hydrophilic",
        "note": "exposed together with (1 0 0) by square (parallelepiped) models",
        "sources": [
            {**GOMES_2012, "note": "Figure 4: 'predominantly hydrophilic (010) surfaces'"},
            {
                **OEHME_2015,
                "note": "Introduction: a square shape 'in which the hydrophobic (100) and "
                "hydrophilic (010) faces are exposed to solvent'",
            },
        ],
    },
]
SHEET_CHOICE = (
    "taken here as the hydrogen-bonded sheets, parallel to (1 0 0) (Nishiyama et al. 2003, "
    "doi:10.1021/ja037055w, p. 14305), and each sheet is put as near to the middle of the "
    "cross-section as the lattice allows, which is this program's rule"
)
# Cross-sections described in the literature, by the pairs of faces that bound
# them (the numbers of layers were found by building: they are the ones that
# give the arrangement the source shows, tests/test_sizes_sections.py) or by
# the number of chains in each sheet.
IBETA_SECTIONS = [
    {
        "id": "fibril_36_hexagonal",
        "name": "36-chain fibril, hexagonal",
        "chains": 36,
        "layout": "eight sheets parallel to (1 0 0) with 3, 4, 5, 6, 6, 5, 4 and 3 chains",
        "faces": [
            {"hkl": [1, 0, 0], "layers": 8},
            {"hkl": [1, 1, 0], "layers": 6},
            {"hkl": [1, -1, 0], "layers": 7},
        ],
        "sources": [
            {
                **GOMES_2012,
                "note": "Figure 1: 'Model proposed by Ding and Himmel for maize primary cell "
                "wall elementary fibril ... This I-beta elementary fibril possesses 36 "
                "cellulose chains'; the figure shows rows of 3, 4, 5, 6, 6, 5, 4 and 3 chains",
            }
        ],
    },
    {
        "id": "fibril_36_diamond",
        "name": "36-chain fibril, diamond",
        "chains": 36,
        "layout": "six layers of six chains between (1 1 0) and between (1 -1 0) faces",
        "faces": [{"hkl": [1, 1, 0], "layers": 6}, {"hkl": [1, -1, 0], "layers": 6}],
        "sources": [
            {
                **OEHME_2015,
                "note": "Introduction: 'a diamond-like shape where two hydrophilic (110 and "
                "1-10) faces are exposed' (citing Matthews et al. 2006), of the 36-chain model",
            }
        ],
    },
    {
        "id": "fibril_18_hexagonal",
        "name": "18-chain fibril, six sheets (2-3-4-4-3-2)",
        "chains": 18,
        "layout": "six sheets parallel to (1 0 0) with 2, 3, 4, 4, 3 and 2 chains",
        "sheets": {"hkl": [1, 0, 0], "chains": [2, 3, 4, 4, 3, 2]},
        "sources": [
            {
                **KUBICKI_2018,
                "note": "Abstract: of three habits of the 18-chain microfibril, 'A habit "
                "based on a 234432 arrangement is slightly less favored' than the 34443 one. "
                "Only these numbers of chains are taken from the abstract; the layers are "
                + SHEET_CHOICE,
            }
        ],
    },
    {
        "id": "fibril_18_34443",
        "name": "18-chain fibril, five sheets (3-4-4-4-3)",
        "chains": 18,
        "layout": "five sheets parallel to (1 0 0) with 3, 4, 4, 4 and 3 chains",
        "sheets": {"hkl": [1, 0, 0], "chains": [3, 4, 4, 4, 3]},
        "sources": [
            {
                **KUBICKI_2018,
                "note": "Abstract: 'a microfibril based on 5 layers in a 34443 arrangement is "
                "predicted to be the most probable'. Only these numbers of chains are taken "
                "from the abstract; the layers are " + SHEET_CHOICE,
            }
        ],
    },
    {
        "id": "fibril_24_hexagonal",
        "name": "24-chain fibril, six sheets (3-4-5-5-4-3)",
        "chains": 24,
        "layout": "six sheets parallel to (1 0 0) with 3, 4, 5, 5, 4 and 3 chains",
        "sheets": {"hkl": [1, 0, 0], "chains": [3, 4, 5, 5, 4, 3]},
        "sources": [
            {
                "citation": "PolySacc Studio, designed 2027-01-01; no publication",
                "note": "Not taken from the literature: the six-sheet 18-chain cross-section "
                "with one more chain in every sheet. Other 24-chain arrangements are built "
                "by giving the number of chains in each sheet (sheets) or pairs of faces",
            }
        ],
    },
]
IALPHA_FACES = [
    {
        "hkl": [1, 1, 0],
        "note": "parallel to the hydrogen-bonded sheets",
        "sources": [{**NISHIYAMA_2003, "note": SHEETS}],
    },
]


def number(text: str) -> float:
    """CIF number without its standard uncertainty."""
    return float(text.split("(")[0])


def atom_name(label: str) -> tuple[str, int] | None:
    """Map a CIF label to (atom name, group digit). None means: skip the atom."""
    match = LABEL.match(label)
    if match is None:
        raise ValueError(f"unexpected atom label {label!r}")
    element, position, group, suffix = match.groups()
    if element == "D":  # hydroxyl deuterium from neutron diffraction
        if suffix == "B":
            return None  # minor hydrogen-bond network
        return f"HO{position}", int(group)
    if element == "O" and position == "1":
        return "GLYCOSIDIC", int(group)  # assigned to a residue by geometry, see below
    if element == "H" and position == "6":
        return {"A": "H61", "B": "H62"}[suffix], int(group)
    return f"{element}{position}", int(group)


def paper_atom_name(label: str) -> tuple[str, int] | None:
    """Map a label as printed in the cellulose II and III_I papers."""
    match = PAPER_LABEL.match(label)
    if match is None:
        raise ValueError(f"unexpected atom label {label!r}")
    hydroxyl, element, position, chain, suffix = match.groups()
    group = 2 if chain == "c" else 1  # o = origin chain, c = center chain
    if hydroxyl:  # oH2 and so on: hydroxyl deuterium from neutron diffraction
        return f"HO{position}", group
    if element == "O" and position in "14":
        return "GLYCOSIDIC", group  # one per residue; assigned by geometry
    if element == "H" and position == "6":
        return {"A": "H61", "B": "H62"}[suffix], group
    return f"{element}{position}", group


def read_cif(path: Path, permute: bool, names: Any = atom_name) -> dict[str, Any]:
    block = gemmi.cif.read_file(str(path)).sole_block()
    cell = [
        number(block.find_value(f"_cell_{k}"))
        for k in ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")
    ]
    ops = [gemmi.cif.as_string(v) for v in block.find_loop("_symmetry_equiv_pos_as_xyz")]
    table = block.find("_atom_site_", ["label", "fract_x", "fract_y", "fract_z"])
    groups: dict[int, dict[str, list[float]]] = {}
    for row in table:
        mapped = names(row[0])
        if mapped is None:
            continue
        name, group = mapped
        xyz = [number(row[1]), number(row[2]), number(row[3])]
        if permute:
            # COD lists the chain axis as a. Cyclic permutation (a,b,c) -> (b,c,a)
            # restores the setting of the paper, with the chain axis along c.
            xyz = [xyz[1], xyz[2], xyz[0]]
        groups.setdefault(group, {})[name] = xyz
    if permute:
        a, b, c, al, be, ga = cell
        cell = [b, c, a, be, ga, al]
        if ops != ["x, y, z"]:
            raise ValueError("axis permutation is only implemented for P1")
    # The two CIFs label the glycosidic oxygen differently (bonded to C4 of the
    # same group in one, to C1 in the other). Give each one to the residue whose
    # C4 it is bonded to, where it is O4.
    matrix = cell_matrix(*cell)
    volume = block.find_value("_cell_volume")
    linkers = [groups[g].pop("GLYCOSIDIC") for g in sorted(groups)]
    for oxygen in linkers:
        owners = []
        for g in sorted(groups):
            delta = np.array(oxygen) - np.array(groups[g]["C4"])
            delta -= np.round(delta)
            if float(np.linalg.norm(delta @ matrix)) < MAX_HEAVY_BOND:
                owners.append(g)
        if len(owners) != 1 or "O4" in groups[owners[0]]:
            raise ValueError("cannot assign a glycosidic oxygen to exactly one C4")
        groups[owners[0]]["O4"] = oxygen
    return {
        "matrix": matrix,
        "cell": dict(zip(("a", "b", "c", "alpha", "beta", "gamma"), cell)),
        "ops": ops,
        "groups": groups,
        "volume": number(volume) if volume else None,
    }


def make_whole(atoms: dict[str, list[float]], matrix: np.ndarray) -> dict[str, np.ndarray]:
    """Shift atoms by lattice vectors so each sits next to its bonded neighbour."""
    out = {"C1": np.array(atoms["C1"], dtype=float)}
    pending = [b for b in BONDS if b[0] in atoms and b[1] in atoms]
    while pending:
        progressed = False
        for a, b in list(pending):
            if a in out and b in out:
                pending.remove((a, b))
                continue
            for known, new in ((a, b), (b, a)):
                if known in out and new not in out:
                    raw = np.array(atoms[new], dtype=float)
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
    return out


def unit_cell(data: dict[str, Any]) -> list[dict[str, np.ndarray]]:
    """All residues of the unit cell, fractional, after symmetry."""
    residues = []
    for op in data["ops"]:
        rot, trans = parse_symmetry_operation(op)
        for group in sorted(data["groups"]):
            whole = make_whole(data["groups"][group], data["matrix"])
            residues.append({n: rot @ x + trans for n, x in whole.items()})
    return residues


def linked_o4(
    residue: dict[str, np.ndarray], cell_residues: list[dict[str, np.ndarray]], matrix: np.ndarray
) -> np.ndarray:
    """Fractional position of the O4 that this residue's C1 is bonded to."""
    c1 = residue["C1"]
    best: tuple[float, np.ndarray] | None = None
    for other in cell_residues:
        raw = other["O4"]
        o4 = raw - np.round(raw - c1)
        dist = float(np.linalg.norm((o4 - c1) @ matrix))
        if best is None or dist < best[0]:
            best = (dist, o4)
    assert best is not None
    if not 1.3 < best[0] < 1.6:
        raise ValueError(f"no glycosidic oxygen near C1 (closest {best[0]:.2f} A)")
    return best[1]


def rounded(values: Any, digits: int) -> list[float]:
    return [round(float(v), digits) for v in values]


def dump(path: Path, header: str, body: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = yaml.safe_dump(body, sort_keys=False, default_flow_style=None, width=100)
    path.write_text(header + text, encoding="utf-8", newline="\n")
    print(f"wrote {path.relative_to(ROOT)}")


def crystal_body(
    ident: str,
    name: str,
    data: dict[str, Any],
    source: dict[str, Any],
    labels: dict[int, str],
    extra: dict[str, Any],
) -> dict[str, Any]:
    asym = []
    for group in sorted(data["groups"]):
        whole = make_whole(data["groups"][group], data["matrix"])
        ordered = {n: rounded(whole[n], 5) for n, _ in ATOMS if n in whole}
        asym.append({"residue": "bDGlcp", "label": labels[group], "atoms": ordered})
    body: dict[str, Any] = {
        "kind": "crystal",
        "id": ident,
        "name": name,
        "source": source,
        "cell": data["cell"],
        "chain_axis": "c",
        "symmetry": data["ops"],
        "linkage": "b14",
        "asymmetric_unit": asym,
    }
    body.update(extra)
    return body


def main() -> None:
    ibeta = read_cif(CIF_DIR / "COD_4114994.cif", permute=False)
    ialpha = read_cif(CIF_DIR / "COD_4114383.cif", permute=True)

    # ---- residue template and linkage geometry from the I-beta origin chain
    matrix = ibeta["matrix"]
    cell_residues = unit_cell(ibeta)
    origin = cell_residues[0]
    o1 = linked_o4(origin, cell_residues, matrix)
    # the residue whose O4 is bonded to our C1 (the next one towards the reducing end)
    nxt = min(
        cell_residues,
        key=lambda r: float(np.linalg.norm(((r["O4"] - np.round(r["O4"] - o1)) - o1) @ matrix)),
    )
    shift = o1 - nxt["O4"]
    nxt = {n: x + shift for n, x in nxt.items()}
    cart = {n: x @ matrix for n, x in origin.items()}
    cart["O1"] = o1 @ matrix
    nxt_cart = {n: x @ matrix for n, x in nxt.items()}
    centre = np.mean([cart[n] for n in RING], axis=0)
    template = {n: rounded(cart[n] - centre, 4) for n, _ in ATOMS if n in cart}

    glyco_angle = angle(cart["C1"], nxt_cart["O4"], nxt_cart["C4"])
    phi = dihedral(cart["O5"], cart["C1"], nxt_cart["O4"], nxt_cart["C4"])
    psi = dihedral(cart["C1"], nxt_cart["O4"], nxt_cart["C4"], nxt_cart["C5"])
    print(f"I-beta origin chain: C1-O4-C4 {glyco_angle:.2f}  phi {phi:.2f}  psi {psi:.2f}")

    derived = dict(NISHIYAMA_2002)
    derived["url"] = "https://www.crystallography.net/cod/4114994.html"
    derived["license"] = "CC0 (Crystallography Open Database)"

    sites = {
        f"O{n}": {"kind": "hydroxyl", "carbon": f"C{n}", "oxygen": f"O{n}", "hydrogen": f"HO{n}"}
        for n in (1, 2, 3, 4, 6)
    }
    dump(
        DATA / "residues" / "bDGlcp.yaml",
        "# Generated by tools/make_cellulose_data.py. Edit the tool, not this file.\n"
        "# Atom names follow the common carbohydrate convention (C1..C6, O1..O6, HOn).\n"
        "# H61/H62 are taken from the CIF labels H6A/H6B; their pro-R/pro-S assignment\n"
        "# has not been checked against any force-field naming.\n",
        {
            "kind": "residue",
            "id": "bDGlcp",
            "name": "beta-D-glucopyranose",
            "resname": "BGC",
            "source": {**derived, "note": "composition and connectivity of D-glucopyranose"},
            "atoms": [list(a) for a in ATOMS],
            "bonds": [list(b) for b in BONDS],
            "ring": RING,
            "sites": sites,
            "forcefields": {
                "charmm36": {"residue": "BGLC"},
                # GLYCAM: the residue family ?GB, hydroxyl hydrogens named H2O...,
                # and the reducing-end hydroxyl group as the residue ROH
                "glycam06": {
                    "residue": "GB",
                    "atoms": {"HO2": "H2O", "HO3": "H3O", "HO4": "H4O", "HO6": "H6O"},
                    "separate": {"ROH": {"O1": "O1", "HO1": "HO1"}},
                },
            },
            "hydroxyl_geometry": {
                "bond_length": 0.960,
                "angle": 109.0,
                "source": {
                    "citation": "Guvench et al., J. Comput. Chem. 2008, 29, 2543-2564 "
                    "(PMID 18470966); equilibrium O-H length and C-O-H angle of the "
                    "CHARMM36 carbohydrate force field, file par_all36_carb.prm (Feb 2026)",
                    "note": "used only to place hydroxyl hydrogens that have no "
                    "experimental coordinates; these positions are modelled",
                },
            },
            "template": {
                "source": {
                    **derived,
                    "note": "origin-chain residue of cellulose I-beta (COD 4114994), "
                    "Cartesian angstrom, ring centroid at the origin; O1 is the O4 of "
                    "the next residue",
                },
                "coordinates": template,
            },
        },
    )

    dump(
        DATA / "linkages" / "b14.yaml",
        "# Generated by tools/make_cellulose_data.py. Edit the tool, not this file.\n",
        {
            "kind": "linkage",
            "id": "b14",
            "name": "beta-(1->4) glycosidic linkage",
            "source": derived,
            "donor": {"atom": "C1", "leaving_site": "O1"},
            "acceptor": {"site": "O4"},
            "forcefields": {
                "charmm36": {"patch": "14bb", "first": "acceptor"},
                # GLYCAM joins complete residues by a bond; nothing to apply
                "glycam06": {},
            },
            "geometry": {
                "source": {
                    **derived,
                    "note": "measured on the origin chain of cellulose I-beta "
                    "(COD 4114994); gives the two-fold ribbon of the crystal",
                },
                "angle": round(glyco_angle, 2),
                "phi_ref": "O5",
                "phi": round(phi, 2),
                "psi_ref": "C5",
                "psi": round(psi, 2),
            },
        },
    )

    # ---- crystals
    cod = "https://www.crystallography.net/cod/{}.html"
    dump(
        DATA / "crystals" / "cellulose_Ibeta.yaml",
        "# Generated by tools/make_cellulose_data.py from COD 4114994. Do not edit.\n",
        crystal_body(
            "cellulose_Ibeta",
            "cellulose I-beta",
            ibeta,
            {
                **NISHIYAMA_2002,
                "url": cod.format(4114994),
                "license": "CC0 (Crystallography Open Database)",
            },
            {1: "origin chain", 2: "center chain"},
            {
                "hydroxyl_orientation": {
                    "source": {
                        **NISHIYAMA_2002,
                        "note": "major hydrogen-bond network (network A): O3-H...O5 and "
                        "O2-H...O6 within a chain, O6-H...O3 between chains of a sheet. "
                        "The COD entry has no hydroxyl hydrogens, so they are modelled "
                        "to point at these acceptors.",
                    },
                    "donors": {"O3": "O5", "O2": "O6", "O6": "O3"},
                },
                "reference_values": {
                    "cell_volume": {
                        "value": ibeta["volume"],
                        "unit": "angstrom^3",
                        "source": {"url": cod.format(4114994)},
                    },
                    "density_without_hydroxyl_hydrogens": {
                        "value": 1.605,
                        "unit": "g/cm^3",
                        "source": {"url": cod.format(4114994)},
                        "note": "_exptl_crystal_density_diffrn of the CIF, which is "
                        "computed for the formula C12H14O10 (hydroxyl hydrogens absent)",
                    },
                },
                "faces": IBETA_FACES,
                "sections": IBETA_SECTIONS,
            },
        ),
    )
    dump(
        DATA / "crystals" / "cellulose_Ialpha.yaml",
        "# Generated by tools/make_cellulose_data.py from COD 4114383. Do not edit.\n",
        crystal_body(
            "cellulose_Ialpha",
            "cellulose I-alpha",
            ialpha,
            {
                **NISHIYAMA_2003,
                "url": cod.format(4114383),
                "license": "CC0 (Crystallography Open Database)",
            },
            {1: "residue 1", 2: "residue 2"},
            {
                "reference_values": {
                    "cell_volume": {
                        "value": ialpha["volume"],
                        "unit": "angstrom^3",
                        "source": {"url": cod.format(4114383)},
                    },
                },
                "faces": IALPHA_FACES,
                "note": "COD lists the chain axis as a (a=10.400). The axes are "
                "permuted cyclically here, (a,b,c) -> (b,c,a), which restores the "
                "setting of the paper with the chain axis along c. Hydroxyl hydrogens "
                "are the neutron deuterium positions of the major network (set A, "
                "occupancy 0.56); set B is not used.",
            },
        ),
    )

    cellulose_ii = read_cif(
        CIF_DIR / "Langan2001_cellulose_II.cif", permute=False, names=paper_atom_name
    )
    dump(
        DATA / "crystals" / "cellulose_II.yaml",
        "# Generated by tools/make_cellulose_data.py from the table printed in the paper\n"
        "# (reference/structures/cellulose/Langan2001_cellulose_II.cif). Do not edit.\n",
        crystal_body(
            "cellulose_II",
            "cellulose II (mercerized)",
            cellulose_ii,
            {**LANGAN_2001, "note": "Table 2 (coordinates) and Table 1 (cell), mercerized ramie"},
            {1: "origin chain", 2: "center chain"},
            {
                "hydroxyl_orientation": {
                    "source": {
                        **LANGAN_1999,
                        "note": "Table 3 of the neutron study of cellulose II (model B'), the "
                        "shortest hydrogen bond of each hydroxyl group. Origin chain: "
                        "O2-H...O6 (origin chain), O3-H...O5 (same chain), O6-H...O6 "
                        "(center chain). Center chain: O2-H...O2 (origin chain), O3-H...O5 "
                        "(same chain), O6-H...O2 (center chain). The X-ray table used for "
                        "the coordinates has no hydroxyl hydrogens, so they are modelled "
                        "to point at these acceptors. The neutron study used regenerated "
                        "cellulose, the X-ray study mercerized cellulose.",
                    },
                    "donors_by_label": {
                        "origin chain": {"O2": "O6", "O3": "O5", "O6": "O6"},
                        "center chain": {"O2": "O2", "O3": "O5", "O6": "O2"},
                    },
                },
                "note": "Two antiparallel chains. The paper prints no cell volume or density.",
            },
        ),
    )

    cellulose_iii = read_cif(
        CIF_DIR / "Wada2004_cellulose_IIII.cif", permute=False, names=paper_atom_name
    )
    dump(
        DATA / "crystals" / "cellulose_III_I.yaml",
        "# Generated by tools/make_cellulose_data.py from the table printed in the paper\n"
        "# (reference/structures/cellulose/Wada2004_cellulose_IIII.cif). Do not edit.\n",
        crystal_body(
            "cellulose_III_I",
            "cellulose III_I",
            cellulose_iii,
            {**WADA_2004, "note": "Table 2 (coordinates) and Table 1 (cell)"},
            {1: "residue"},
            {
                "reference_values": {
                    "cell_volume": {
                        "value": cellulose_iii["volume"],
                        "unit": "angstrom^3",
                        "source": {**WADA_2004, "note": "Table 1"},
                    },
                    "density": {
                        "value": 1.54,
                        "unit": "g/cm^3",
                        "source": {**WADA_2004, "note": "Table 1, crystalline density"},
                    },
                },
                "note": "One chain per cell. Hydroxyl hydrogens are the neutron deuterium "
                "positions of the paper (oH2, oH3, oH6), which are given to two decimals.",
            },
        ),
    )


if __name__ == "__main__":
    main()
