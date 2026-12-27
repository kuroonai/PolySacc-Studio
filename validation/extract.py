"""Collect the numbers of the engine runs into ``validation/results``.

Usage: python validation/extract.py [RUNS_DIR]

RUNS_DIR is the work directory of ``run_all.sh`` (default ``validation/runs``).
Written, all energies in kcal/mol:

- ``single_point_energies.csv``: the energy before any minimization in each
  engine and in the reference (``summary.json``), with matched settings.
- ``minimization.csv``: one row per starter minimization: number of steps,
  first and last potential energy, and how the run ended.
- ``minimization_series.csv``: the potential energy against the step.
- ``versions.txt``: copied from RUNS_DIR.

A run that is missing or that could not be read gets a row saying so.
"""

from __future__ import annotations

import csv
import json
import re
import shutil
import sys
from collections.abc import Callable
from functools import partial
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools" / "engine_energies"))

import collect  # noqa: E402  (the readers of the single-point outputs)

Series = list[tuple[int, float]]  # (step, potential energy in the engine's unit)
# what a reader returns: the series, "yes"/"no"/"n/a" for converged, and the reason it stopped
Run = tuple[Series, str, str]


def reference(info: dict) -> collect.Energies:
    """The reference row, as ``collect.main`` prints it."""
    r = info["reference_kcal"]
    if info["box"]:  # the reference computes bonded terms only with a box
        return {"bonded": r["total"]}
    return {
        "bonded": sum(r[k] for k in ("bond", "angle", "urey_bradley", "dihedral", "improper")),
        "vdw": r["lj"] + r["lj14"],
        "elec": r["coulomb"] + r["coulomb14"],
        "total": r["total"],
    }


def gromacs_min(folder: Path, stem: str = "em") -> Run:
    lines = collect._text(folder / f"{stem}_potential.xvg").splitlines()
    rows = [line.split() for line in lines if line and line[0] not in "#@"]
    log = collect._text(folder / f"{stem}.log")
    end = re.search(r"^.*(converged to|did not converge to) (.*?) in \d+ steps", log, re.MULTILINE)
    if end is None:
        raise ValueError("no closing message in em.log")
    converged = "yes" if end[1] == "converged to" else "no"
    return [(round(float(s)), float(e)) for s, e in rows], converged, f"{end[1]} {end[2]}"


def lammps_min(folder: Path) -> Run:
    lines = collect._text(folder / "lmp_min.log").splitlines()
    start = max(k for k, line in enumerate(lines) if line.strip().startswith("Step"))
    names = lines[start].split()
    series: Series = []
    for line in lines[start + 1 :]:
        if line.startswith("Loop time"):
            break
        e = dict(zip(names, map(float, line.split())))
        series.append((int(e["Step"]), e["E_pair"] + e["E_mol"]))  # the potential energy
    stop = re.search(r"Stopping criterion = (.*)", "\n".join(lines))
    if stop is None:
        raise ValueError("no stopping criterion in the log")
    return series, "yes" if "tolerance" in stop[1] else "no", stop[1].strip()


def namd_min(folder: Path) -> Run:
    text = collect._text(folder / "namd_min.log")
    header = re.search(r"^ETITLE:(.*)$", text, re.MULTILINE)
    if header is None or "End of program" not in text:
        raise ValueError("the run did not finish")
    column = header[1].split().index("POTENTIAL")
    rows = [line.split()[1:] for line in text.splitlines() if line.startswith("ENERGY:")]
    series = [(int(row[0]), float(row[column])) for row in rows]
    return series, "n/a", "fixed number of steps (NAMD has no stopping test)"


def charmm_min(folder: Path) -> Run:
    text = collect._text(folder / "charmm_min.out")
    if "NORMAL TERMINATION BY NORMAL STOP" not in text:
        raise ValueError("no normal termination")
    series: Series = []
    offset = 0
    for step, energy in re.findall(r"^MINI>\s*(\d+)\s*(-?\d+\.\d+)", text, re.MULTILINE):
        if int(step) == 0 and series:  # the second minimizer starts where the first ended
            offset = series[-1][0]
            continue
        series.append((offset + int(step), float(energy)))
    ends = re.findall(r"Minimization exiting with (.*?)\.?\s*$", text, re.MULTILINE)
    if not ends:
        raise ValueError("no closing message of the minimizer")
    reason = re.sub(r"\(\s*(\d+)\s*\)", r"(\1)", ends[-1])
    return series, "no" if "steps limit" in reason else "yes", reason


def sander_min(folder: Path) -> Run:
    text = collect._text(folder / "min.out")
    if "FINAL RESULTS" not in text:
        raise ValueError("the run did not finish")
    lines = text[: text.index("FINAL RESULTS")].splitlines()
    series = [
        (int(lines[k + 1].split()[0]), float(lines[k + 1].split()[1]))
        for k, line in enumerate(lines)
        if line.split()[:2] == ["NSTEP", "ENERGY"]
    ]
    limit = "Maximum number of minimization cycles reached" in text
    return series, "no" if limit else "yes", "cycle limit" if limit else "gradient tolerance"


# folder in a system's directory: (engine, unit of its output, kcal/mol per unit, reader)
MINIMIZERS: dict[str, list[tuple[str, str, float, Callable[[Path], Run]]]] = {
    "gromacs": [
        # the starter file as exported (emtol = 1000), and the same with emtol = 10
        ("GROMACS", "kJ/mol", 1 / collect.KCAL, gromacs_min),
        ("GROMACS (emtol 10)", "kJ/mol", 1 / collect.KCAL, partial(gromacs_min, stem="em_tight")),
    ],
    "lammps": [("LAMMPS", "kcal/mol", 1.0, lammps_min)],
    "charmm": [
        ("NAMD", "kcal/mol", 1.0, namd_min),
        ("CHARMM", "kcal/mol", 1.0, charmm_min),
    ],
    "amber": [("sander", "kcal/mol", 1.0, sander_min)],
}


def write(path: Path, header: list[str], rows: list[list]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        csv.writer(handle, lineterminator="\n").writerows([header, *rows])
    print(f"{path}: {len(rows)} rows")


def main(runs: Path) -> None:
    results = HERE / "results"
    results.mkdir(exist_ok=True)
    summary = json.loads((runs / "summary.json").read_text(encoding="utf-8"))
    points: list[list] = []
    minimizations: list[list] = []
    series_rows: list[list] = []
    for key, info in summary.items():
        ff, system = key.split("/")
        rows = {"reference": reference(info)}
        for relative, (engine, read) in collect.READERS.items():
            if (runs / key / relative.split("/")[0]).is_dir():
                try:
                    rows[engine] = read(runs / key / relative)
                except (OSError, ValueError, KeyError, IndexError) as error:
                    print(f"{key} {engine}: no single-point energies ({error})")
                    rows[engine] = {}
        for engine, e in rows.items():
            values = [f"{e[c]:.4f}" if c in e else "" for c in collect.COLUMNS]
            points.append([ff, system, info["atoms"], engine, *values])
        for folder, entries in MINIMIZERS.items():
            for engine, unit, to_kcal, read_min in entries:
                if not (runs / key / folder).is_dir():
                    continue  # this format is not written for this system
                try:
                    series, converged, reason = read_min(runs / key / folder)
                    first, last = series[0][1], series[-1][1]
                except (OSError, ValueError, KeyError, IndexError) as error:
                    print(f"{key} {engine}: no minimization ({error})")
                    minimizations.append(
                        [ff, system, engine, "", unit, *[""] * 4, "failed", str(error)]
                    )
                    continue
                energies = [first, last, first * to_kcal, last * to_kcal]
                minimizations.append(
                    [ff, system, engine, series[-1][0], unit]
                    + [f"{e:.4f}" for e in energies]
                    + [converged, reason]
                )
                series_rows += [[ff, system, engine, s, f"{e * to_kcal:.4f}"] for s, e in series]
    start = ["force_field", "system"]
    columns = [f"{c}_kcal_mol" for c in collect.COLUMNS]
    write(results / "single_point_energies.csv", [*start, "atoms", "program", *columns], points)
    header = [*start, "engine", "steps", "unit_reported", "first_reported", "last_reported"]
    header += ["first_kcal_mol", "last_kcal_mol", "converged", "stopped_by"]
    write(results / "minimization.csv", header, minimizations)
    header = [*start, "engine", "step", "potential_kcal_mol"]
    write(results / "minimization_series.csv", header, series_rows)
    if (runs / "versions.txt").exists():
        shutil.copyfile(runs / "versions.txt", results / "versions.txt")


if __name__ == "__main__":
    if len(sys.argv) > 2:
        raise SystemExit(__doc__)
    main(Path(sys.argv[1]) if len(sys.argv) == 2 else HERE / "runs")
