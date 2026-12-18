"""Print the energies the engines gave for the systems of make_systems.py.

Usage: python tools/engine_energies/collect.py SYSTEMS_DIR WORK_DIR

SYSTEMS_DIR holds ``summary.json``; WORK_DIR is the one given to
``run_engines.sh``. Energies are in kcal/mol, in four groups that every engine
reports: bonded (bonds, angles, Urey-Bradley, dihedrals, impropers), van der
Waals and electrostatic (both with their 1-4 part) and the total.
"""

from __future__ import annotations

import json
import re
import sys
from collections.abc import Callable
from pathlib import Path

KCAL = 4.184  # kJ in one kcal
Energies = dict[str, float]


def _text(path: Path) -> str:
    return path.read_text(encoding="utf-8", errors="replace")


def gromacs(path: Path) -> Energies:
    text = _text(path)
    block = text[text.rindex("Energies (kJ/mol)") :].split("\n\n")[0].splitlines()[1:]
    found: Energies = {}
    for header, values in zip(block[0::2], block[1::2]):
        for k in range(0, len(header), 15):
            if name := header[k : k + 15].strip():
                found[name] = float(values[k : k + 15]) / KCAL

    def total(*names: str) -> float:
        return sum(found.get(n, 0.0) for n in names)

    return {
        "bonded": total("Bond", "Angle", "U-B", "Proper Dih.", "Improper Dih.", "Per. Imp. Dih."),
        "vdw": total("LJ-14", "LJ (SR)", "Disper. corr."),
        "elec": total("Coulomb-14", "Coulomb (SR)", "Coul. recip."),
        "total": found["Potential"],
    }


def lammps(path: Path) -> Energies:
    lines = _text(path).splitlines()
    at = max(k for k, line in enumerate(lines) if line.strip().startswith("Step"))
    e = dict(zip(lines[at].split(), map(float, lines[at + 1].split())))
    return {
        "bonded": e["E_bond"] + e["E_angle"] + e["E_dihed"] + e["E_impro"],
        "vdw": e["E_vdwl"],  # the 1-4 part and the tail correction are included
        "elec": e["E_coul"] + e["E_long"],
        "total": e["PotEng"],
    }


def namd(path: Path) -> Energies:
    text = _text(path)
    header = re.search(r"^ETITLE:(.*)$", text, re.MULTILINE)
    values = re.search(r"^ENERGY:(.*)$", text, re.MULTILINE)
    if header is None or values is None:
        raise ValueError("no energy line")
    e = dict(zip(header[1].split(), map(float, values[1].split())))
    return {
        "bonded": e["BOND"] + e["ANGLE"] + e["DIHED"] + e["IMPRP"],
        "vdw": e["VDW"],
        "elec": e["ELECT"],
        "total": e["POTENTIAL"],
    }


def charmm(path: Path) -> Energies:
    text = _text(path)

    def row(label: str) -> list[float]:
        match = re.search(rf"^ENER {label}>(.*)$", text, re.MULTILINE)
        return [float(v) for v in re.findall(r"-?\d+\.\d+", match[1])] if match else [0.0] * 5

    total = re.search(r"^ENER>\s+\d+\s+(-?\d+\.\d+)", text, re.MULTILINE)
    if total is None:  # the input stops for chains bonded across the box
        raise ValueError("no energy: the input did not reach the energy command")
    extern, images = row("EXTERN"), row("IMAGES")
    return {
        "bonded": sum(row("INTERN")),
        "vdw": extern[0] + images[0],
        "elec": extern[1] + images[1] + sum(row("EWALD")),
        "total": float(total[1]),
    }


def sander(path: Path) -> Energies:
    text = _text(path)
    text = text[text.index("NSTEP       ENERGY") :]

    def term(label: str) -> float:
        match = re.search(rf"{label}\s*=\s*(-?\d+\.\d+)", text)
        if match is None:
            raise ValueError(f"no {label} in the output")
        return float(match[1])

    return {
        "bonded": term("BOND") + term("ANGLE") + term("DIHED"),
        "vdw": term("VDWAALS") + term("1-4 VDW"),
        "elec": term("EEL") + term("1-4 EEL"),
        "total": float(text.splitlines()[1].split()[1]),
    }


READERS: dict[str, tuple[str, Callable[[Path], Energies]]] = {
    "gromacs/sp.log": ("GROMACS", gromacs),
    "lammps/lmp_sp.log": ("LAMMPS", lammps),
    "charmm/namd_sp.log": ("NAMD", namd),
    "charmm/charmm_sp.out": ("CHARMM", charmm),
    "amber/sp.out": ("sander", sander),
}
COLUMNS = ("bonded", "vdw", "elec", "total")


def main(systems: Path, work: Path) -> None:
    summary = json.loads((systems / "summary.json").read_text(encoding="utf-8"))
    for key, info in summary.items():
        r = info["reference_kcal"]
        nan = float("nan")
        if info["box"]:  # the reference computes bonded terms only with a box
            rows = {"reference": {"bonded": r["total"], "vdw": nan, "elec": nan, "total": nan}}
        else:
            bonded = sum(r[k] for k in ("bond", "angle", "urey_bradley", "dihedral", "improper"))
            rows = {
                "reference": {
                    "bonded": bonded,
                    "vdw": r["lj"] + r["lj14"],
                    "elec": r["coulomb"] + r["coulomb14"],
                    "total": r["total"],
                }
            }
        notes = []
        for relative, (engine, read) in READERS.items():
            path = work / key / relative
            if path.exists():
                try:
                    rows[engine] = read(path)
                except (ValueError, KeyError, IndexError) as error:
                    notes.append(f"  {engine}: no energies ({error})")
        print(f"\n{key}  ({info['atoms']} atoms)")
        print(f"{'':10s}" + "".join(f"{c:>16s}" for c in COLUMNS))
        for engine, values in rows.items():
            print(f"{engine:10s}" + "".join(f"{values[c]:16.4f}" for c in COLUMNS))
        print("\n".join(notes), end="\n" if notes else "")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(Path(sys.argv[1]), Path(sys.argv[2]))
