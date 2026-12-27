"""Write the Phase 5 reference systems in every engine's format.

Usage: python tools/engine_energies/make_systems.py OUT_DIR

Four systems for each force field: a finite functionalized crystal with
counterions and no box, a sulfated chain with sodium in water, a crystal
with chains bonded across the box, and a system of several components (two
sulfated surfaces with chains of methyl cellulose, water and sodium between
them; the recipe ``slabs_with_chains.yaml`` next to this file). ``summary.json`` holds the reference
energies of ``polysacc.validate.energy.single_point_energy``.

The force-field files are read from ``reference/forcefields`` (see
``docs/FORCEFIELDS.md`` for where to get them). ``run_engines.sh`` runs the
engines on the result and ``collect.py`` prints the comparison.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import yaml

from polysacc.build import Supercell, build_chain, build_crystal, solvate
from polysacc.chem import Counterions, Scope, Step, Target, functionalize
from polysacc.defs import Registry
from polysacc.export import write_amber, write_charmm, write_gromacs, write_lammps
from polysacc.export.common import is_periodic_molecule
from polysacc.ff import assign, load_forcefield
from polysacc.recipe import parse_recipe, preview
from polysacc.validate.energy import single_point_energy

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
FORCEFIELDS = REPO / "reference" / "forcefields"


def main(out: Path) -> None:
    registry = Registry.default()
    forcefields = {
        "charmm36": load_forcefield(
            "charmm36", FORCEFIELDS / "charmm36" / "toppar", registry=registry
        ),
        "glycam06": load_forcefield(
            "glycam06",
            FORCEFIELDS / "glycam06" / "leaprc_GLYCAM_06j-1_2014-03-14",
            water_directory=FORCEFIELDS / "ambertools26" / "ambertools26_src" / "dat" / "leap",
            registry=registry,
        ),
    }
    ions = Counterions()
    crystal = build_crystal("cellulose_Ibeta", Supercell(2, 2), dp=4, registry=registry)
    surface = Scope(positions=("O2", "O3", "O6"), location="surface")
    steps = [Step("sulfate", Target(ds=0.2), surface), Step("methyl", Target(ds=0.2), surface)]
    functionalized, _ = functionalize(crystal, steps, seed=2, registry=registry, counterions=ions)
    chain = build_chain(["bDGlcp"] * 4, "b14", registry)
    sulfate = Step("sulfate", Target(sites=((0, 2, "O6"),)))
    wet, _ = functionalize(chain, [sulfate], seed=1, registry=registry, counterions=ions)
    cases = {
        "vacuum_functionalized_crystal": functionalized,
        "chain_in_water": solvate(wet, padding=12.0, seed=3, registry=registry),
        "periodic_crystal": build_crystal(
            "cellulose_Ibeta",
            Supercell(4, 4, (True, True)),
            repeats=3,
            periodic_chain=True,
            registry=registry,
        ),
    }
    composed = yaml.safe_load((HERE / "slabs_with_chains.yaml").read_text(encoding="utf-8"))
    summary = {}
    for ff_id, forcefield in forcefields.items():
        for name, structure in [*cases.items(), ("slabs_with_chains", None)]:
            if structure is None:
                # a system of several components is built from its recipe; the
                # force-field files are found as a user's are (docs/FORCEFIELDS.md)
                built = preview(parse_recipe({**composed, "forcefield": {"id": ff_id}}), REPO)
                if built.system is None or built.topology is None:
                    raise SystemExit(f"{ff_id}/{name}: not built: {built.warnings}")
                system, topology = built.system, built.topology
            else:
                system, topology = assign(structure, forcefield, registry=registry)
            if not topology.complete:
                raise SystemExit(f"{ff_id}/{name}: incomplete topology")
            base = out / ff_id / name
            write_gromacs(system, topology, base / "gromacs", decimals=6)
            write_lammps(system, topology, base / "lammps")
            if ff_id == "charmm36":
                write_charmm(system, topology, base / "charmm")
            elif not is_periodic_molecule(system):  # AMBER does not apply the box to bonds
                write_amber(system, topology, base / "amber")
            energy = single_point_energy(system, topology)
            summary[f"{ff_id}/{name}"] = {
                "atoms": int(system.n_atoms),
                "box": system.box is not None,
                "reference_kcal": {k: round(float(v), 4) for k, v in energy.items()},
            }
            print(f"{ff_id}/{name}: {system.n_atoms} atoms")
    (out / "summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(Path(sys.argv[1]))
