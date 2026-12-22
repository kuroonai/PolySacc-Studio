"""Generate residue and linkage definitions from the CHARMM36 carbohydrate
topology file.

Usage: python tools/make_carbohydrate_data.py [--toppar DIR] [--output DIR]

Reads ``top_all36_carb.rtf`` and ``stream/carb/toppar_all36_carb_imlab.str``
from the CHARMM36 ``toppar`` directory: ``--toppar``, else the environment
variable ``POLYSACC_FF_CHARMM36``, else ``reference/forcefields/charmm36/toppar``
(not in the repository; see ``reference/INVENTORY.md``). It writes to
``--output``, by default the data directory of the package:

* ``src/polysacc/data/residues/<id>.yaml`` for the monosaccharides listed in
  ``RESIDUES``: atoms, bonds, hydroxyl sites and a Cartesian template built
  from the residue's internal-coordinate (IC) table;
* ``src/polysacc/data/linkages/<id>.yaml`` for the glycosidic patches listed in
  ``LINKAGES``: the bond angle at the linking oxygen and the torsions phi and
  psi from the patch's IC table.

The IC tables are the starting geometries of the CHARMM36 carbohydrate force
field (Guvench et al., J. Comput. Chem. 2008, 29, 2543; J. Chem. Theory
Comput. 2009, 5, 2353, doi 10.1021/ct900242e). The structures built from them
are starting structures for a minimization, not experimental ones.

Anyone who has the CHARMM36 files can make these definitions on their own
computer, from their own copy: ``--output DIR`` writes them to a directory of
their choice. The files in the repository are the output of this tool for
toppar_c36_feb26.

``bDGlcp`` and ``b14`` are not written here: they come from the cellulose
crystal structure (``tools/make_cellulose_data.py``).
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
from typing import Any

import numpy as np
import yaml

from polysacc.core.geometry import angle, dihedral, place_atom

ROOT = Path(__file__).resolve().parents[1]
RTF = ROOT / "reference" / "forcefields" / "charmm36" / "toppar" / "top_all36_carb.rtf"
STREAM = RTF.parent / "stream" / "carb" / "toppar_all36_carb_imlab.str"
PARAMETERS = RTF.parent / "par_all36_carb.prm"
# The IC tables of the uronates give the carboxylate group the lengths and
# angles of a hydroxymethyl group (C6-O61 1.4163, C6-O62 1.0943 A). For an
# atom of this type, the lengths of its bonds and the angles at it are the
# equilibrium values of the parameter file, as CHARMM's IC PARAMETERS sets them.
CARBOXYLATE_CARBON = "CC2O2"
DATA = ROOT / "src" / "polysacc" / "data"

CITATION = (
    "Guvench et al., J. Comput. Chem. 2008, 29, 2543-2564 (PMID 18470966); Guvench et al., "
    "J. Chem. Theory Comput. 2009, 5, 2353-2370; file top_all36_carb.rtf (CHARMM36, Feb 2026)"
)
SOURCE = {
    "doi": "10.1021/ct900242e",
    "citation": CITATION,
    "url": "https://mackerell.umaryland.edu/charmm_ff.shtml",
    "license": "no explicit license; freely distributed by the MacKerell lab, citation required",
}

# id: (CHARMM residue, name, PDB residue name, GLYCAM residue code)
# GLYCAM codes: one letter per monosaccharide, upper case for D, then A or B for
# the anomer (GLYCAM naming, https://glycam.org/docs/forcefield/glycam-naming-2/).
RESIDUES: dict[str, tuple[str, str, str, str]] = {
    "aDGlcp": ("AGLC", "alpha-D-glucopyranose", "GLC", "GA"),
    "aDGalp": ("AGAL", "alpha-D-galactopyranose", "GLA", "LA"),
    "bDGalp": ("BGAL", "beta-D-galactopyranose", "GAL", "LB"),
    "aDManp": ("AMAN", "alpha-D-mannopyranose", "MAN", "MA"),
    "bDManp": ("BMAN", "beta-D-mannopyranose", "BMA", "MB"),
    "aDXylp": ("AXYL", "alpha-D-xylopyranose", "XYS", "XA"),
    "bDXylp": ("BXYL", "beta-D-xylopyranose", "XYP", "XB"),
    # 2-acetamido-2-deoxy sugars and uronates (GLYCAM letters Y: GlcNAc, Z: GlcA, O: GalA)
    "bDGlcpNAc": ("BGLCNA", "N-acetyl-beta-D-glucosamine", "NAG", "YB"),
    "aDGlcpNAc": ("AGLCNA", "N-acetyl-alpha-D-glucosamine", "NDG", "YA"),
    "bDGlcpA": ("BGLCA", "beta-D-glucuronate", "BDP", "ZB"),
    "aDGlcpA": ("AGLCA", "alpha-D-glucuronate", "GCU", "ZA"),
    "aDGalpA": ("AGALA", "alpha-D-galacturonate", "ADA", "OA"),
    # N-acetylgalactosamine (GLYCAM letter V) and alpha-L-iduronate (u: lower case for L)
    "aDGalpNAc": ("AGALNA", "N-acetyl-alpha-D-galactosamine", "A2G", "VA"),
    "bDGalpNAc": ("BGALNA", "N-acetyl-beta-D-galactosamine", "NGA", "VB"),
    "aLIdopA": ("AIDOA", "alpha-L-iduronate", "IDR", "uA"),
    # 6-deoxy sugars: L-fucose (f) and L-rhamnose (h); C6 is a methyl group
    "aLFucp": ("AFUC", "alpha-L-fucopyranose", "FUC", "fA"),
    "bLFucp": ("BFUC", "beta-L-fucopyranose", "FUL", "fB"),
    "aLRhap": ("ARHM", "alpha-L-rhamnopyranose", "RAM", "hA"),
    "bLRhap": ("BRHM", "beta-L-rhamnopyranose", "RM4", "hB"),
    # GLYCAM06j-1 has no unit for these two: no entry is written for it
    "bDManpA": ("BMANA", "beta-D-mannuronate", "BEM", ""),
    "aLGulpA": ("ALGULA", "alpha-L-guluronate", "LGU", ""),
    # glucosamine: the ammonium form (charge +1) and, for beta, the neutral amine.
    # Their nitrogen and its hydrogens have CGenFF atom types, whose bond and
    # non-bonded parameters are in par_all36_cgenff.prm. No GLYCAM06j-1 unit.
    "bDGlcpN": ("BGLCN", "beta-D-glucosamine, ammonium form", "GCS", ""),
    "aDGlcpN": ("AGLCN", "alpha-D-glucosamine, ammonium form", "PA1", ""),
    "bDGlcpN0": ("2AGLC0", "beta-D-glucosamine, neutral amine", "GCS", ""),
    # L-arabinofuranose: a five-membered ring (C1 to C4 and O4), C5 outside it.
    # GLYCAM06j-1 names furanose units D (alpha) and U (beta); "a" is L-arabinose.
    "aLAraf": ("ALARB", "alpha-L-arabinofuranose", "AHR", "aD"),
    "bLAraf": ("BLARB", "beta-L-arabinofuranose", "FUB", "aU"),
}

# Atoms that GLYCAM06j-1 names differently from CHARMM36, beyond the hydroxyl
# and ring hydrogens that follow a rule. Read from the units of
# GLYCAM_06j-1.prep: 0YB/0YA (N2, H2N, C2N, O2N, CME, H1M-H3M) and 0ZB/0ZA/0OA
# (O6A, O6B). The three methyl hydrogens, and the two carboxylate oxygens,
# are equivalent, so which takes which name does not matter.
GLYCAM_NAMES: dict[str, dict[str, str]] = {
    "NAc": {"N": "N2", "HN": "H2N", "C": "C2N", "O": "O2N", "CT": "CME",
            "HT1": "H1M", "HT2": "H2M", "HT3": "H3M"},
    "A": {"O61": "O6A", "O62": "O6B"},
}  # fmt: skip
# The same, for single residues. The units of beta-L-rhamnose (0hB, 2hB, ...)
# name the methyl group C6M with H1M-H3M; those of alpha-L-rhamnose and of
# fucose name it C6 with H61-H63, as CHARMM36 does.
GLYCAM_NAMES_OF: dict[str, dict[str, str]] = {
    "bLRhap": {"C6": "C6M", "H61": "H1M", "H62": "H2M", "H63": "H3M"},
}
# Residues whose IC table holds placeholders (lengths of 1.0000 and angles of
# 120.00, which CHARMM replaces with IC PARAMETERS) for some atoms: these
# entries are taken from the table of the residue named here, which has the
# same atoms with the same atom types (the other anomer).
PLACEHOLDERS_FROM: dict[str, str] = {"aDGlcpNAc": "BGLCNA"}
# Residues whose placeholders are filled as CHARMM fills them (IC PARAMETERS):
# a bond or an angle that another entry of the table gives is taken from
# there, the others are the equilibrium values of the parameter files. The
# torsions of the entries are kept.
PLACEHOLDERS_FROM_PARAMETERS = ("bDGlcpN", "aDGlcpN", "bDGlcpN0")
CGENFF = RTF.parent / "par_all36_cgenff.prm"

# id: (CHARMM patch, acceptor position, orientation at C1, orientation at the acceptor carbon)
LINKAGES: dict[str, tuple[str, int, str, str]] = {
    f"l1{position}_{c1[:2]}_{other[:2]}": (patch, position, c1, other)
    for patch, position, c1, other in [
        ("12aa", 2, "axial", "axial"),
        ("12ab", 2, "axial", "equatorial"),
        ("12ba", 2, "equatorial", "axial"),
        ("12bb", 2, "equatorial", "equatorial"),
        ("13aa", 3, "axial", "axial"),
        ("13ab", 3, "axial", "equatorial"),
        ("13ba", 3, "equatorial", "axial"),
        ("13bb", 3, "equatorial", "equatorial"),
        ("14aa", 4, "axial", "axial"),
        ("14ab", 4, "axial", "equatorial"),
        ("14ba", 4, "equatorial", "axial"),
        ("14bb", 4, "equatorial", "equatorial"),
        ("16AT", 6, "axial", "exocyclic"),
        ("16BT", 6, "equatorial", "exocyclic"),
    ]
}
# Linkages from the anomeric carbon of a furanose (a five-membered ring), from
# the patches of the stream file. The donor is "trans" or "cis" (its leaving
# oxygen against the carbon outside the ring; see polysacc.defs.orientation):
# the third letter of the patch name, A or B, which the tool checks against
# the improper torsion at C1 in the IC table of the patch. The fourth letter
# is the acceptor as in the pyranose patches (A axial, B equatorial, T on a
# carbon outside the ring). The comments of these patches name the
# orientations differently in places; the names and tables are followed.
# Patches to a ring carbon of a furanose (FF12.., FF13..) are not listed: the
# files do not say which arrangement at that carbon each is for.
FURANOSE_LINKAGES: dict[str, tuple[str, int, str, str]] = {
    f"f1{position}_{c1[:2]}_{other[:2]}": (patch, position, c1, other)
    for patch, position, c1, other in [
        ("FP12AB", 2, "trans", "equatorial"),
        ("FP13AA", 3, "trans", "axial"),
        ("FP13AB", 3, "trans", "equatorial"),
        ("FP13BA", 3, "cis", "axial"),
        ("FP13BB", 3, "cis", "equatorial"),
        ("FP14AA", 4, "trans", "axial"),
        ("FP14BA", 4, "cis", "axial"),
        ("FP14BB", 4, "cis", "equatorial"),
        ("FF15AT", 5, "trans", "exocyclic"),
        ("FP16BT", 6, "cis", "exocyclic"),
    ]
}


def blocks(text: str, keyword: str) -> dict[str, list[str]]:
    """The lines of every RESI or PRES entry, by name, without comments."""
    found: dict[str, list[str]] = {}
    current: list[str] | None = None
    for raw in text.splitlines():
        line = raw.split("!")[0].strip()
        word = line.split()[0].upper() if line else ""
        if word in ("RESI", "PRES"):
            current = found.setdefault(line.split()[1], []) if word == keyword else None
        elif word == "END":
            current = None
        elif current is not None and line:
            current.append(line)
    return found


def internal_coordinates(lines: list[str]) -> list[tuple[list[str], bool, list[float]]]:
    """IC entries as (four atom names, improper?, [R, T, PHI, T, R])."""
    table = []
    for line in lines:
        words = line.split()
        if words[0].upper() != "IC":
            continue
        names = words[1:5]
        improper = names[2].startswith("*")
        names[2] = names[2].lstrip("*")
        table.append((names, improper, [float(v) for v in words[5:10]]))
    return table


def build(table: list[tuple[list[str], bool, list[float]]], atoms: list[str]) -> dict[str, Any]:
    """Cartesian coordinates from an IC table (the method of CHARMM's IC BUILD)."""
    bond: dict[frozenset[str], float] = {}
    bend: dict[tuple[str, str, str], float] = {}
    for (i, j, k, m), improper, (r1, t1, _, t2, r2) in table:
        bond[frozenset((k, m))] = r2
        bend[(j, k, m)] = bend[(m, k, j)] = t2
        if improper:
            bond[frozenset((i, k))] = r1
            bend[(i, k, j)] = bend[(j, k, i)] = t1
        else:
            bond[frozenset((i, j))] = r1
            bend[(i, j, k)] = bend[(k, j, i)] = t1
    a, b, c = "C1", "C2", "C3"
    theta = np.radians(bend[(a, b, c)])
    xyz: dict[str, Any] = {
        a: np.array([bond[frozenset((a, b))], 0.0, 0.0]),
        b: np.zeros(3),
        c: bond[frozenset((b, c))] * np.array([np.cos(theta), np.sin(theta), 0.0]),
    }
    progress = True
    while progress:
        progress = False
        for (i, j, k, m), improper, (r1, t1, phi, t2, r2) in table:
            if m not in xyz and all(n in xyz for n in (i, j, k)):
                xyz[m] = place_atom(xyz[i], xyz[j], xyz[k], r2, t2, phi)
                progress = True
            if i not in xyz and all(n in xyz for n in (j, k, m)):
                if improper:
                    xyz[i] = place_atom(xyz[m], xyz[j], xyz[k], r1, t1, -phi)
                else:
                    xyz[i] = place_atom(xyz[m], xyz[k], xyz[j], r1, t1, phi)
                progress = True
    missing = [n for n in atoms if n not in xyz]
    if missing:
        raise SystemExit(f"the IC table does not place {missing}")
    return xyz


def orientation(xyz: dict[str, Any], ring: list[str], carbon: str, oxygen: str) -> str:
    """Axial, equatorial or exocyclic, from the angle to the mean ring plane
    (six-membered rings; used for the names of ring hydrogens and the report)."""
    if carbon not in ring:
        return "exocyclic"
    points = np.array([xyz[n] for n in ring])
    normal = np.linalg.svd(points - points.mean(axis=0))[2][2]
    direction = xyz[oxygen] - xyz[carbon]
    cosine = abs(float(direction @ normal)) / float(np.linalg.norm(direction))
    return "axial" if cosine > 0.7 else "equatorial"


def rounded(values: Any, digits: int = 4) -> list[float]:
    return [round(float(v), digits) for v in values]


def dump(path: Path, header: str, body: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = yaml.safe_dump(body, sort_keys=False, default_flow_style=None, width=100)
    path.write_text(header + text, encoding="utf-8", newline="\n")
    print(f"wrote {path.relative_to(ROOT) if path.is_relative_to(ROOT) else path}")


HEADER = "# Generated by tools/make_carbohydrate_data.py. Edit the tool, not this file.\n"


Equilibrium = tuple[dict[frozenset[str], float], dict[tuple[str, frozenset[str]], float]]


def equilibrium_values(text: str) -> Equilibrium:
    """Bond lengths by the two atom types, and angles by the type at the apex
    and the two others, from the BONDS and ANGLES sections of a parameter file."""
    lengths: dict[frozenset[str], float] = {}
    angles: dict[tuple[str, frozenset[str]], float] = {}
    section = ""
    for line in text.splitlines():
        words = line.split("!")[0].split()
        if not words:
            continue
        if words[0].upper()[:4] in ("ATOM", "BOND", "ANGL", "DIHE", "IMPR", "NONB", "CMAP", "END"):
            section = words[0].upper()[:4]
        elif section == "BOND" and len(words) >= 4:
            lengths[frozenset(words[:2])] = float(words[3])
        elif section == "ANGL" and len(words) >= 5:
            angles[(words[1], frozenset((words[0], words[2])))] = float(words[4])
    return lengths, angles


def with_equilibrium_values(
    table: list[tuple[list[str], bool, list[float]]], types: dict[str, str], known: Equilibrium
) -> tuple[list[tuple[list[str], bool, list[float]]], int]:
    """The IC table with the bonds of every carboxylate carbon and the angles
    at it set to the equilibrium values; and how many entries were changed."""
    lengths, angles = known
    changed = 0
    result = []
    for (i, j, k, m), improper, values in table:
        r1, t1, phi, t2, r2 = values
        first = (i, k) if improper else (i, j)
        apex, ends = (k, (i, j)) if improper else (j, (i, k))
        if CARBOXYLATE_CARBON in (types[first[0]], types[first[1]]):
            r1 = lengths[frozenset((types[first[0]], types[first[1]]))]
        if types[apex] == CARBOXYLATE_CARBON:
            t1 = angles[(types[apex], frozenset((types[ends[0]], types[ends[1]])))]
        if CARBOXYLATE_CARBON in (types[k], types[m]):
            r2 = lengths[frozenset((types[k], types[m]))]
        if types[k] == CARBOXYLATE_CARBON:
            t2 = angles[(types[k], frozenset((types[j], types[m])))]
        changed += [r1, t1, phi, t2, r2] != values
        result.append(([i, j, k, m], improper, [r1, t1, phi, t2, r2]))
    return result, changed


def parameter_sections(text: str) -> str:
    """The parameter sections of a stream file (between ``read param`` and ``END``)."""
    kept: list[str] = []
    inside = False
    for line in text.splitlines():
        words = line.split("!")[0].lower().split()
        if words[:2] == ["read", "param"] or words[:2] == ["read", "para"]:
            inside = True
        elif words[:1] == ["end"]:
            inside = False
        elif inside:
            kept.append(line)
    return "\n".join(kept)


def with_parameters_for_placeholders(
    key: str,
    table: list[tuple[list[str], bool, list[float]]],
    held: list[int],
    types: dict[str, str],
    known: Equilibrium,
) -> list[tuple[list[str], bool, list[float]]]:
    """The IC table with its placeholder lengths and angles filled in."""
    lengths, angles = known
    bond: dict[frozenset[str], float] = {}
    bend: dict[tuple[str, frozenset[str]], float] = {}
    for n, ((i, j, k, m), improper, (r1, t1, _, t2, r2)) in enumerate(table):
        if n in held:
            continue
        bond[frozenset((k, m))] = r2
        bend[(k, frozenset((j, m)))] = t2
        if improper:
            bond[frozenset((i, k))] = r1
            bend[(k, frozenset((i, j)))] = t1
        else:
            bond[frozenset((i, j))] = r1
            bend[(j, frozenset((i, k)))] = t1

    def length(a: str, b: str) -> float:
        pair = frozenset((a, b))
        if pair in bond:
            return bond[pair]
        by_type = frozenset((types[a], types[b]))
        if by_type not in lengths:
            raise SystemExit(f"{key}: no bond parameter {types[a]}-{types[b]} for {a}-{b}")
        return lengths[by_type]

    def bent(a: str, apex: str, c: str) -> float:
        if (apex, frozenset((a, c))) in bend:
            return bend[(apex, frozenset((a, c)))]
        by_type = (types[apex], frozenset((types[a], types[c])))
        if by_type not in angles:
            raise SystemExit(
                f"{key}: no angle parameter {types[a]}-{types[apex]}-{types[c]} for {a}-{apex}-{c}"
            )
        return angles[by_type]

    result = list(table)
    for n in held:
        (i, j, k, m), improper, values = table[n]
        if improper:
            r1, t1 = length(i, k), bent(i, k, j)
        else:
            r1, t1 = length(i, j), bent(i, j, k)
        result[n] = ([i, j, k, m], improper, [r1, t1, values[2], bent(j, k, m), length(k, m)])
    return result


def filled_from_table(lines: list[str]) -> list[tuple[list[str], bool, list[float]]]:
    """The IC table that fills the placeholders of another one; it holds none."""
    table = internal_coordinates(lines)
    if any([v[0], v[1], v[3], v[4]] == [1.0, 120.0, 120.0, 1.0] for _, _, v in table):
        raise SystemExit("the IC table that fills placeholders holds placeholders itself")
    return table


def residue_body(
    key: str,
    lines: list[str],
    *,
    from_rtf: bool = True,
    filled_from: list[str] | None = None,
    known: Equilibrium | None = None,
) -> tuple[dict[str, Any], dict[str, str]]:
    charmm, name, resname, glycam = RESIDUES[key]
    atoms = [line.split()[1] for line in lines if line.split()[0].upper() == "ATOM"]
    # the residue is neutral or an ion: the sum of its partial charges is whole
    total = sum(float(line.split()[3]) for line in lines if line.split()[0].upper() == "ATOM")
    charge = round(total)
    if abs(total - charge) > 1e-3:
        raise SystemExit(f"{key}: the charges of residue {charmm} sum to {total:.4f}")
    bonds = []
    for line in lines:
        words = line.split()
        if words[0].upper() == "BOND":
            bonds += [[a, b] for a, b in zip(words[1::2], words[2::2])]
    table = internal_coordinates(lines)
    placeholder = [1.0, 120.0, 120.0, 1.0]
    held = [n for n, (_, _, v) in enumerate(table) if [v[0], v[1], v[3], v[4]] == placeholder]
    types = {w[1]: w[2] for w in (line.split() for line in lines) if w[0].upper() == "ATOM"}
    from_parameters = held and key in PLACEHOLDERS_FROM_PARAMETERS
    if from_parameters:
        if known is None:
            raise SystemExit(f"{key}: placeholders need the parameter files")
        table = with_parameters_for_placeholders(key, table, held, types, known)
    elif held and filled_from is None:
        raise SystemExit(f"{key}: the IC table of {charmm} holds placeholders (PLACEHOLDERS_FROM)")
    if filled_from is not None:
        other = {
            (tuple(names), improper): v for names, improper, v in filled_from_table(filled_from)
        }
        for n in held:
            names, improper, _ = table[n]
            table[n] = (names, improper, other[(tuple(names), improper)])
    reset = 0
    if CARBOXYLATE_CARBON in types.values():
        if known is None:
            raise SystemExit(f"{key}: a carboxylate needs the parameter file {PARAMETERS.name}")
        table, reset = with_equilibrium_values(table, types, known)
    xyz = build(table, atoms)
    if from_parameters:
        # The torsions of the placeholder entries put a hydrogen of the nitrogen
        # almost on the one that the table places (HN1). They are set to the
        # two other three-fold positions about the C-N bond instead.
        turn = 0.0
        for n in held:
            (i, j, k, m), improper, (r1, t1, _, _, _) = table[n]
            if improper:
                continue
            placed = [
                h for h in atoms if h.startswith("H") and h != i and [j, h] in bonds and h in xyz
            ]
            first = [h for h in placed if h not in {table[x][0][0] for x in held}]
            if len(first) != 1:
                raise SystemExit(f"{key}: no single hydrogen of {j} is placed by the table")
            turn += 120.0
            start = dihedral(xyz[m], xyz[k], xyz[j], xyz[first[0]])
            xyz[i] = place_atom(xyz[m], xyz[k], xyz[j], r1, t1, start + turn)
    # the ring oxygen: bonded to C1 and to one other carbon, with no hydrogen
    closing = [
        a
        for a in atoms
        if a.startswith("O")
        and ["C1", a] in [sorted(bond) for bond in bonds]
        and sum(a in bond for bond in bonds) == 2
        and f"H{a}" not in atoms
    ]
    if len(closing) != 1 or closing[0] not in ("O4", "O5"):
        raise SystemExit(f"{key}: no ring oxygen O4 or O5 was found")
    ring_oxygen = closing[0]
    ring = [f"C{n}" for n in range(1, int(ring_oxygen[1]) + 1)] + [ring_oxygen]
    for a, b in bonds:  # the ring closes: no bond was stretched by the IC build
        length = float(np.linalg.norm(xyz[a] - xyz[b]))
        low = 0.9 if "H" in (a[0], b[0]) else 1.15
        if not low < length < 1.65:
            raise SystemExit(f"{key}: bond {a}-{b} is {length:.3f} A after the IC build")
    centre = np.mean([xyz[n] for n in ring], axis=0)
    elements = {a: a[0] for a in atoms}
    sites, orientations = {}, {}
    partners = {a: {y if x == a else x for x, y in bonds if a in (x, y)} for a in atoms}
    for oxygen in (a for a in atoms if a.startswith("O") and a != ring_oxygen):
        hydrogen = f"H{oxygen}"
        carbons = [p for p in partners[oxygen] if p.startswith("C")]
        if hydrogen not in atoms and len(partners[oxygen]) == 1:
            continue  # a carbonyl or carboxylate oxygen: not a site
        if hydrogen not in atoms or len(carbons) != 1:
            raise SystemExit(f"{key}: {oxygen} is not a hydroxyl oxygen")
        sites[oxygen] = {
            "kind": "hydroxyl",
            "carbon": carbons[0],
            "oxygen": oxygen,
            "hydrogen": hydrogen,
        }
        if len(ring) == 6 or carbons[0] not in ring:
            orientations[oxygen] = orientation(xyz, ring, carbons[0], oxygen)
    hydroxyl_h = {s["hydrogen"] for s in sites.values()}
    # a carboxylate: a carbon with two oxygens that are bonded to nothing else
    charged: list[str] = []
    for carbon in (a for a in atoms if a.startswith("C")):
        ends = sorted(p for p in partners[carbon] if p.startswith("O") and len(partners[p]) == 1)
        if len(ends) == 2:
            charged = [carbon, *ends]
    # an ammonium group: a nitrogen with three hydrogens
    for nitrogen in (a for a in atoms if a.startswith("N")):
        hydrogens = sorted(p for p in partners[nitrogen] if p.startswith("H"))
        if len(hydrogens) == 3 and charge == 1:
            charged = [nitrogen, *hydrogens]
    if charge and not (charge in (-1, 1) and charged):
        raise SystemExit(f"{key}: charge {charge:+d}, but no single charged group was found")
    # GLYCAM names hydroxyl hydrogens H2O, H3O, ... and the two hydrogens of a
    # ring CH2 by how they stand on the ring: H5A (axial), H5E (equatorial)
    glycam_names = {h: f"H{h[2:]}O" for h in sorted(hydroxyl_h) if h != "HO1"}
    for carbon in ring:
        pair = sorted(p for p in partners[carbon] if p.startswith("H"))
        if len(pair) == 2 and len(ring) == 6:
            for hydrogen in pair:
                stands = orientation(xyz, ring, carbon, hydrogen)
                glycam_names[hydrogen] = f"H{carbon[1:]}{stands[0].upper()}"
    for suffix, names in GLYCAM_NAMES.items():
        if key.endswith(suffix):
            glycam_names.update({a: b for a, b in names.items() if a in atoms})
    glycam_names.update(GLYCAM_NAMES_OF.get(key, {}))
    file_name = "top_all36_carb.rtf" if from_rtf else "stream/carb/" + STREAM.name
    source = {
        **SOURCE,
        "citation": CITATION.replace("top_all36_carb.rtf", file_name),
    }
    forcefields: dict[str, Any] = {"charmm36": {"residue": charmm}}
    if glycam:
        forcefields["glycam06"] = {
            "residue": glycam,
            # the reducing-end hydroxyl is its own GLYCAM residue, ROH
            "atoms": glycam_names,
            "separate": {"ROH": {"O1": "O1", "HO1": "HO1"}},
        }
    note = (
        f"built from the internal-coordinate table of residue {charmm}; Cartesian angstrom, "
        "ring centroid at the origin; a starting geometry, not an experimental structure"
    )
    if reset:
        note += (
            f"; the bonds of the carboxylate carbon and the angles at it ({reset} entries of "
            f"the table) are the equilibrium values of {PARAMETERS.name}"
        )
    if from_parameters:
        note += (
            f"; the {len(held)} entries of the table that hold placeholders (hydrogens of the "
            "nitrogen) have their lengths and angles from the other entries of the table and "
            f"from the equilibrium values of {CGENFF.name} and {STREAM.name}; these "
            "hydrogens are placed 120 and 240 degrees about the C-N bond from the hydrogen "
            "that the table places, because the torsions of the placeholder entries put one "
            "of them almost on it"
        )
    elif held:
        note += (
            f"; the {len(held)} entries of the table that hold placeholders (the acetyl group) "
            f"are those of residue {PLACEHOLDERS_FROM[key]}"
        )
    body = {
        "kind": "residue",
        "id": key,
        "name": name,
        "resname": resname,
        "source": {**source, "note": f"composition and connectivity of residue {charmm}"},
        "atoms": [[a, elements[a]] for a in atoms],
        "bonds": bonds,
        "ring": ring,
        "sites": sites,
        **({"charge": charge, "charged_atoms": charged} if charge else {}),
        "forcefields": forcefields,
        "hydroxyl_geometry": {
            "bond_length": 0.96,
            "angle": 109.0,
            "source": {
                "citation": CITATION.replace("top_all36_carb.rtf", "par_all36_carb.prm"),
                "note": "equilibrium O-H length and C-O-H angle; used only to place hydroxyl "
                "hydrogens that are rebuilt",
            },
        },
        "template": {
            "source": {**source, "note": note},
            "coordinates": {a: rounded(xyz[a] - centre) for a in atoms},
        },
    }
    return body, orientations


def linkage_body(key: str, lines: list[str], furanose: bool = False) -> dict[str, Any]:
    patch, position, c1, other = (FURANOSE_LINKAGES if furanose else LINKAGES)[key]
    oxygen, carbon = f"1O{position}", f"1C{position}"
    closing = "O4" if furanose else "O5"  # the ring oxygen of the donor
    phi = psi = bend = side = None
    psi_ref = ""
    for names, improper, (_, _, torsion, t2, _) in internal_coordinates(lines):
        if improper:
            if names == [oxygen, f"2{closing}", "2C1", "2C2"]:
                side = torsion
            elif names == [f"2{closing}", oxygen, "2C1", "2C2"]:
                side = -torsion  # the first two atoms the other way round: the mirror image
            continue
        if names[1:] == [carbon, oxygen, "2C1"]:  # X-Cn-On-C1: psi
            psi, psi_ref, bend = torsion, names[0][1:], t2
        elif names == [carbon, oxygen, "2C1", f"2{closing}"]:  # Cn-On-C1-O(ring): phi
            phi = torsion
    if phi is None or psi is None or bend is None:
        raise SystemExit(f"patch {patch}: no phi and psi in its IC table")
    source = SOURCE
    name = f"(1->{position}) glycosidic linkage, {c1} at C1, {other} at C{position}"
    if furanose:
        # the improper torsion O(link)-O4-C1-C2 is negative for an alpha-D-furanose
        # (residue AARB: C2-O4-C1-O1 is +122), whose O1 is trans to C5
        if side is None or (side < 0) != (c1 == "trans"):
            raise SystemExit(f"patch {patch}: its IC table does not fit a {c1} donor")
        file_name = "stream/carb/" + STREAM.name
        source = {**SOURCE, "citation": CITATION.replace("top_all36_carb.rtf", file_name)}
        name = (
            f"(1->{position}) glycosidic linkage from a furanose, C1-O {c1} to the carbon "
            f"outside its ring, {other} at C{position}"
        )
    geometry_note = (
        f"angle at the linking oxygen and torsions of the IC table of patch {patch}: "
        f"phi = {closing}-C1-O{position}-C{position}, psi = "
        f"C1-O{position}-C{position}-{psi_ref}; a starting geometry"
    )
    if furanose:
        geometry_note += ", for a D-furanose; an L-furanose takes the opposite signs"
    return {
        "kind": "linkage",
        "id": key,
        "name": name,
        "source": {**source, "note": f"patch {patch}"},
        "donor": {"atom": "C1", "leaving_site": "O1", "orientation": c1},
        "acceptor": {"site": f"O{position}", "orientation": other},
        "forcefields": {"charmm36": {"patch": patch, "first": "acceptor"}, "glycam06": {}},
        "geometry": {
            "source": {**source, "note": geometry_note},
            "angle": round(bend, 2),
            "phi_ref": closing,
            "phi": round(phi, 2),
            "psi_ref": psi_ref,
            "psi": round(psi, 2),
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("--toppar", type=Path, help="the CHARMM36 toppar directory")
    parser.add_argument("--output", type=Path, help="where to write (default: the package data)")
    args = parser.parse_args()
    toppar = args.toppar or Path(os.environ.get("POLYSACC_FF_CHARMM36", RTF.parent))
    rtf, stream = toppar / RTF.name, toppar / STREAM.relative_to(RTF.parent)
    parameters = toppar / PARAMETERS.name
    for needed in (rtf, stream, parameters):
        if not needed.is_file():
            raise SystemExit(f"{needed} not found: give the toppar directory with --toppar")
    data = (args.output or DATA).resolve()
    for kind in ("residues", "linkages"):
        (data / kind).mkdir(parents=True, exist_ok=True)
    text = rtf.read_text(encoding="utf-8", errors="replace")
    residues, patches = blocks(text, "RESI"), blocks(text, "PRES")
    stream_text = stream.read_text(encoding="utf-8", errors="replace")
    cgenff = toppar / CGENFF.name
    if not cgenff.is_file():
        raise SystemExit(f"{cgenff} not found: give the toppar directory with --toppar")
    # read in the order of the force-field definition: later files replace earlier values
    streamed = blocks(stream_text, "RESI")
    known = equilibrium_values(
        "\n".join(
            [
                parameters.read_text(encoding="utf-8", errors="replace"),
                cgenff.read_text(encoding="utf-8", errors="replace"),
                parameter_sections(stream_text),
            ]
        )
    )
    for key, (charmm, *_rest) in RESIDUES.items():
        from_rtf = charmm in residues
        lines = residues[charmm] if from_rtf else streamed[charmm]
        other = PLACEHOLDERS_FROM.get(key)
        body, orientations = residue_body(
            key,
            lines,
            from_rtf=from_rtf,
            filled_from=residues[other] if other else None,
            known=known,
        )
        dump(data / "residues" / f"{key}.yaml", HEADER, body)
        xyz = {a: np.array(v) for a, v in body["template"]["coordinates"].items()}
        last = body["ring"][-1]
        ring = dihedral(xyz[last], xyz["C1"], xyz["C2"], xyz["C3"])
        bend = angle(xyz[body["ring"][-2]], xyz[last], xyz["C1"])
        print(f"  {key}: {orientations}; {last}-C1-C2-C3 {ring:.1f}, C-{last}-C1 {bend:.1f}")
    for key, (patch, *_rest) in LINKAGES.items():
        dump(data / "linkages" / f"{key}.yaml", HEADER, linkage_body(key, patches[patch]))
    streamed_patches = blocks(stream_text, "PRES")
    for key, (patch, *_rest) in FURANOSE_LINKAGES.items():
        body = linkage_body(key, streamed_patches[patch], furanose=True)
        dump(data / "linkages" / f"{key}.yaml", HEADER, body)


if __name__ == "__main__":
    main()
