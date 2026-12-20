"""Time the stages of large builds (Phase 9: profile before optimizing).

Usage:  python tools/profile_builds.py [RECIPE.yaml ...]

Without arguments three builds of growing size are timed: a solvated sulfated
nanocrystal, a longer and thicker one, and a wide slab under water. Each is
run once under cProfile; the table gives the time spent in each stage of the
run (the cumulative time of the function that does it) and the ten functions
with the most time of their own. The force field is CHARMM36 when its files
are found (POLYSACC_FF_CHARMM36 or the settings), otherwise the stages that
need it are left out.
"""

from __future__ import annotations

import cProfile
import pstats
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

from polysacc.ff.load import forcefield_directory
from polysacc.recipe import Recipe, load_recipe, load_settings, parse_recipe, run

STAGES = {
    "build": ("build_crystal", "build_glycan"),
    "functionalize": ("functionalize",),
    "solvate": ("solvate",),
    "assign force field": ("assign",),
    "read force field": ("load_forcefield",),
    "write GROMACS": ("write_gromacs",),
    "write LAMMPS": ("write_lammps",),
    "write PDB": ("write_pdb",),
    "write mmCIF": ("write_mmcif",),
}


def _crystal(layers: int, dp: int) -> dict[str, Any]:
    return {
        "type": "crystal",
        "crystal": "cellulose_Ibeta",
        "faces": [{"hkl": [1, 1, 0], "layers": layers}, {"hkl": [1, -1, 0], "layers": layers}],
        "dp": dp,
    }


def default_recipes(with_forcefield: bool) -> list[Recipe]:
    sulfate = {
        "steps": [{"modification": "sulfate", "surface_ds": 0.2, "positions": ["O6"]}],
        "counterions": {"ion": "sodium"},
    }
    # mmCIF: the PDB format ends at 99999 atoms
    tail: dict[str, Any] = {"solvate": {"padding": 12.0}, "structure_files": ["cif"]}
    if with_forcefield:
        tail["forcefield"] = {"id": "charmm36"}
        tail["export"] = [{"engine": "gromacs"}, {"engine": "lammps"}]
    slab = {
        "type": "crystal",
        "crystal": "cellulose_Ibeta",
        "slab": {"hkl": [1, 1, 0], "width": 10, "layers": 6},
        "repeats": 10,
        "periodic_chain": True,
    }
    face = {**sulfate["steps"][0], "faces": [[1, 1, 0]]}
    return [
        parse_recipe({"name": "cnc_36x20", "structure": _crystal(6, 20),
                      "functionalize": sulfate, **tail}),
        parse_recipe({"name": "cnc_100x60", "structure": _crystal(10, 60),
                      "functionalize": sulfate, **tail}),
        parse_recipe({"name": "slab_10x10x6", "structure": slab,
                      "functionalize": {**sulfate, "steps": [face]},
                      "cell": {"z": 90.0, "position": "bottom"},
                      "solvate": {"region": "above"},
                      **{k: v for k, v in tail.items() if k != "solvate"}}),
    ]  # fmt: skip


def profile(recipe: Recipe, base: Path) -> str:
    with tempfile.TemporaryDirectory() as output:
        profiler = cProfile.Profile()
        began = time.perf_counter()
        profiler.enable()
        result = run(recipe, base=base, output=output)
        profiler.disable()
        total = time.perf_counter() - began
    assert result.system is not None
    stats = pstats.Stats(profiler)
    cumulative: dict[str, float] = {}
    own: list[tuple[float, str]] = []
    for (file, line, name), (_, _, tottime, cumtime, _) in stats.stats.items():  # type: ignore[attr-defined]
        if "polysacc" in file.replace("\\", "/"):
            cumulative[name] = max(cumulative.get(name, 0.0), cumtime)
        own.append((tottime, f"{name} ({Path(file).name}:{line})"))
    lines = [
        f"{recipe.name}: {result.system.n_atoms} atoms, {result.system.n_residues} residues; "
        f"{total:.1f} s in all"
    ]
    for stage, names in STAGES.items():
        seconds = max((cumulative.get(name, 0.0) for name in names), default=0.0)
        if seconds:
            lines.append(f"  {stage:<20s} {seconds:7.1f} s  {100 * seconds / total:5.1f} %")
    lines.append("  most time of their own:")
    for seconds, where in sorted(own, reverse=True)[:10]:
        lines.append(f"    {seconds:7.1f} s  {where}")
    return "\n".join(lines)


def main(arguments: list[str]) -> int:
    found = forcefield_directory("charmm36") or load_settings().directory("charmm36")
    if arguments:
        recipes = [(load_recipe(path), Path(path).parent) for path in arguments]
    else:
        recipes = [(recipe, Path(".")) for recipe in default_recipes(found is not None)]
    for recipe, base in recipes:
        print(profile(recipe, base), flush=True)
        print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
