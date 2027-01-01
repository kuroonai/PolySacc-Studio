"""Tests of recipes and of the command line.

The tests that assign a force field need the original force-field files
under ``reference/forcefields`` and are skipped without them.
"""

from __future__ import annotations

import ast
import hashlib
import re
from pathlib import Path

import numpy as np
import pytest

import polysacc
from polysacc.cli import main
from polysacc.export import ExportError, format_mdp
from polysacc.export.amber import format_mdin
from polysacc.export.charmm import format_charmm_input, format_namd_input
from polysacc.recipe import (
    Cancelled,
    RecipeError,
    catalog,
    expand,
    format_recipe,
    load_recipe,
    parse_recipe,
    parse_variation,
    preview,
    run,
    save_recipe,
    stoppable,
    sweep,
)

REPO = Path(__file__).parent.parent
CHARMM36 = REPO / "reference/forcefields/charmm36/toppar"
GLYCAM06 = REPO / "reference/forcefields/glycam06/leaprc_GLYCAM_06j-1_2014-03-14"
AMBERTOOLS = REPO / "reference/forcefields/ambertools26/ambertools26_src/dat/leap"
needs_charmm36 = pytest.mark.skipif(not CHARMM36.is_dir(), reason="CHARMM36 files not present")
needs_glycam06 = pytest.mark.skipif(
    not (GLYCAM06.is_dir() and AMBERTOOLS.is_dir()), reason="GLYCAM06 files not present"
)

CRYSTAL = {
    "type": "crystal",
    "crystal": "cellulose_Ibeta",
    "faces": [{"hkl": [1, 1, 0], "layers": 3}, {"hkl": [1, -1, 0], "layers": 3}],
    "dp": 4,
}
SULFATED = {
    "name": "cnc",
    "seed": 7,
    "structure": CRYSTAL,
    "functionalize": {
        "steps": [
            {"modification": "sulfate", "ds": 0.1, "positions": ["O6"], "location": "surface"}
        ],
        "counterions": {"ion": "sodium"},
    },
}


def _digests(directory: Path) -> dict[str, str]:
    """SHA-1 of every file written, except the log (it carries the date)."""
    return {
        path.relative_to(directory).as_posix(): hashlib.sha1(path.read_bytes()).hexdigest()
        for path in sorted(directory.rglob("*"))
        if path.is_file() and path.suffix != ".log"
    }


# ------------------------------------------------------------------ the model
def test_recipe_round_trip(tmp_path):
    recipe = parse_recipe(SULFATED)
    save_recipe(recipe, tmp_path / "recipe.yaml")
    assert load_recipe(tmp_path / "recipe.yaml") == recipe
    text = format_recipe(recipe)
    assert text.startswith("kind: recipe\n")
    assert "padding" not in text  # defaults are left out


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ({"structure": {**CRYSTAL, "supercell": {"na": 2, "nb": 2}}}, "exactly one of: supercell"),
        ({"structure": {**CRYSTAL, "repeats": 2}}, "exactly one of: dp, repeats"),
        ({"structure": {**CRYSTAL, "shape": "round"}}, "structure.crystal.shape"),
        ({"export": [{"engine": "gromacs"}]}, "export needs a force field"),
        (
            {"functionalize": {"steps": [{"modification": "sulfate", "ds": 0.1, "count": 2}]}},
            "exactly one of: ds, surface_ds, fraction, count, sites",
        ),
        ({"name": "a b"}, "name"),
    ],
)
def test_invalid_recipes_say_what_is_wrong(change, message):
    with pytest.raises(RecipeError, match=re.escape(message)):
        parse_recipe({**SULFATED, **change}, "test.yaml")


def test_unreadable_recipe_files(tmp_path):
    with pytest.raises(RecipeError, match="cannot read"):
        load_recipe(tmp_path / "missing.yaml")
    (tmp_path / "bad.yaml").write_text("structure: [", encoding="utf-8")
    with pytest.raises(RecipeError, match="not valid YAML"):
        load_recipe(tmp_path / "bad.yaml")
    (tmp_path / "list.yaml").write_text("- 1\n", encoding="utf-8")
    with pytest.raises(RecipeError, match="mapping"):
        load_recipe(tmp_path / "list.yaml")


# -------------------------------------------------------------------- running
def test_unknown_names_are_all_reported(tmp_path):
    recipe = parse_recipe(
        {
            "structure": {**CRYSTAL, "crystal": "cellulose_IX"},
            "functionalize": {
                "steps": [{"modification": "nitrate", "ds": 0.1}],
                "counterions": {"ion": "lithium"},
            },
            "forcefield": {"id": "opls"},
            "export": [{"engine": "charmm"}, {"engine": "namd"}],
        }
    )
    with pytest.raises(RecipeError) as error:
        run(recipe, tmp_path)
    text = str(error.value)
    for part in (
        "no crystal 'cellulose_IX' (known: cellulose_II,",
        "functionalize.steps.0: no modification 'nitrate'",
        "no ion 'lithium'",
        "no force field 'opls'",
        "namd and charmm share one set of files",
    ):
        assert part in text
    assert not list(tmp_path.iterdir())


def test_force_field_family_and_engine_must_agree(tmp_path):
    recipe = parse_recipe(
        {"structure": CRYSTAL, "forcefield": {"id": "charmm36"}, "export": [{"engine": "amber"}]}
    )
    with pytest.raises(RecipeError, match="do not mix force-field families"):
        run(recipe, tmp_path, dry_run=True)


def test_run_writes_structure_report_and_log(tmp_path):
    recipe = parse_recipe({**SULFATED, "structure_files": ["pdb", "gro", "cif", "xyz"]})
    result = run(recipe, tmp_path)
    assert {path.name for path in tmp_path.iterdir()} == {
        "cnc.pdb", "cnc.gro", "cnc.cif", "cnc.xyz", "cnc_functionalization.json", "cnc.log",
    }  # fmt: skip
    assert result.report is not None and result.report.net_charge == 0
    assert result.system is not None and result.topology is None
    log = (tmp_path / "cnc.log").read_text(encoding="utf-8")
    assert log == result.log
    assert f"PolySacc Studio {polysacc.__version__}" in log
    assert "random seed: 7" in log
    assert "modification: sulfate" in log  # the inputs
    assert "doi:10.1021/ja0257319" in log  # the crystal structure
    assert "modification sulfate, geometry:" in log
    assert "degree of substitution" in log
    assert "cnc_functionalization.json" in log


def test_same_recipe_same_files_and_seed_matters(tmp_path):
    recipe = parse_recipe(SULFATED)
    run(recipe, tmp_path / "a")
    run(recipe, tmp_path / "b")
    assert _digests(tmp_path / "a") == _digests(tmp_path / "b")
    run(parse_recipe({**SULFATED, "seed": 8}), tmp_path / "c")
    assert _digests(tmp_path / "a")["cnc.pdb"] != _digests(tmp_path / "c")["cnc.pdb"]


def test_a_request_that_cannot_be_met_gives_a_warning(tmp_path):
    data = {**SULFATED, "functionalize": {"steps": [{"modification": "methyl", "ds": 5.0}]}}
    result = run(parse_recipe(data), tmp_path)
    assert len(result.warnings) == 1 and "requested groups were placed" in result.warnings[0]
    assert result.warnings[0] in result.log
    assert not run(parse_recipe(SULFATED), tmp_path / "fine").warnings


def test_preview_builds_in_memory_and_writes_nothing(tmp_path, monkeypatch):
    monkeypatch.delenv("POLYSACC_FF_CHARMM36", raising=False)
    recipe = parse_recipe(
        {**SULFATED, "forcefield": {"id": "charmm36"}, "export": [{"engine": "gromacs"}]}
    )
    result = preview(recipe, tmp_path)
    assert not list(tmp_path.iterdir()) and not result.files
    assert result.system is not None and result.report is not None
    written = run(parse_recipe(SULFATED), tmp_path)
    assert result.system.n_atoms == written.system.n_atoms
    assert (result.system.xyz == written.system.xyz).all()
    # the force-field files are not at hand: said in a warning, not an error
    assert result.topology is None
    assert any("the force field was not assigned" in note for note in result.warnings)
    with pytest.raises(ValueError, match="not part of this package"):
        run(recipe, tmp_path / "x")


@needs_charmm36
def test_preview_reports_the_topology(tmp_path):
    data = {**SULFATED, "forcefield": {"id": "charmm36", "directory": str(CHARMM36)}}
    result = preview(parse_recipe(data), tmp_path)
    assert result.topology is not None and result.topology.complete and not result.warnings
    assert not list(tmp_path.iterdir())


def test_dry_run_writes_nothing(tmp_path):
    recipe = parse_recipe(
        {**SULFATED, "forcefield": {"id": "charmm36"}, "export": [{"engine": "gromacs"}]}
    )
    result = run(recipe, tmp_path, dry_run=True)
    assert result.dry_run and result.system is None and not result.files
    assert not list(tmp_path.iterdir())
    for part in ("dry run", "cnc.pdb", "gromacs/", "cnc.log", "Guvench"):
        assert part in result.log


def test_paths_are_taken_from_the_recipe_directory(tmp_path):
    recipe = parse_recipe({"structure": CRYSTAL, "output": "out/run1"})
    result = run(recipe, tmp_path)
    assert result.directory == tmp_path / "out/run1"
    assert (tmp_path / "out/run1/system.pdb").is_file()
    run(recipe, tmp_path, output=tmp_path / "elsewhere")
    assert (tmp_path / "elsewhere/system.pdb").is_file()


def test_chain_recipe_and_catalog(tmp_path):
    recipe = parse_recipe({"structure": {"type": "chain", "sequence": "DGlcpb1-4DGlcpb1-OH"}})
    result = run(recipe, tmp_path)
    assert result.system is not None and result.system.n_residues == 2
    with pytest.raises(RecipeError, match=r"structure\.sequence"):
        run(parse_recipe({"structure": {"type": "chain", "sequence": "DGlcpb1-4"}}), tmp_path)
    # a random coil: decided by the seed of the recipe, said in the log
    coiled = {"type": "chain", "sequence": "{DGlcpb1-4}19DGlcpb1-OH", "coil": {"spread": 50.0}}
    first = run(parse_recipe({"structure": coiled, "seed": 5, "name": "a"}), tmp_path / "c1")
    same = run(parse_recipe({"structure": coiled, "seed": 5, "name": "a"}), tmp_path / "c2")
    other = run(parse_recipe({"structure": coiled, "seed": 6, "name": "a"}), tmp_path / "c3")
    assert (tmp_path / "c1/a.pdb").read_bytes() == (tmp_path / "c2/a.pdb").read_bytes()
    assert (tmp_path / "c1/a.pdb").read_bytes() != (tmp_path / "c3/a.pdb").read_bytes()
    assert first.system is not None and same.system is not None and other.system is not None
    log = (tmp_path / "c1/a.log").read_text()
    assert "random angle of at most 50 degrees" in log and "radius of gyration" in log
    assert "not an equilibrium conformation" in log
    with pytest.raises(RecipeError, match=r"structure\.chain\.coil\.spread|coil\.spread"):
        parse_recipe({"structure": {**coiled, "coil": {"spread": 0}}})
    # a torsion search: said in the log, and not together with a coil
    chondroitin = {"type": "chain", "sequence": "{DGlcpAb1-3DGalpNAcb1-4}2DGlcpAb1-3DGalpNAcb1-OH"}
    searched = {**chondroitin, "torsion_search": {}}
    run(parse_recipe({"structure": searched, "name": "s"}), tmp_path / "s1")
    log = (tmp_path / "s1/s.log").read_text()
    assert "torsion search: 2 of 5 linkages are turned" in log
    assert "bDGalpNAc on bDGlcpA (l14_eq_eq): phi +30, psi -30 degrees, 2 times" in log
    assert "warnings:\n  none" in log
    with pytest.raises(RecipeError, match="not both"):
        parse_recipe({"structure": {**searched, "coil": {"spread": 30}}})
    # a methyl glycoside: the ending of the sequence is added by the run
    glycoside = {"type": "chain", "sequence": "{DGlcpb1-4}3DGlcpb1-OME"}
    steps = {"steps": [{"modification": "methyl", "ds": 0.5, "positions": ["O6"]}]}
    ended = run(
        parse_recipe({"structure": glycoside, "functionalize": steps, "name": "g"}), tmp_path / "g"
    )
    assert ended.system is not None and ended.system.res_mods[3]["O1"] == "methyl"
    log = (tmp_path / "g/g.log").read_text()
    assert "reducing end: -OME, the group methyl at O1 of residue 4" in log
    assert "substituents 2, degree of substitution 0.5000" in log
    assert "warnings:\n  none" in log
    with pytest.raises(RecipeError, match="no ending -OET"):
        run(parse_recipe({"structure": {"type": "chain", "sequence": "DGlcpb1-OET"}}), tmp_path)
    listing = catalog()
    assert "cellulose_Ibeta: cellulose I-beta" in listing["crystals"]
    assert any(entry.startswith("sulfate:") for entry in listing["modifications"])
    assert "gromacs" in listing["engines"]


@needs_charmm36
def test_full_recipe_charmm36(tmp_path):
    data = {
        **SULFATED,
        "forcefield": {"id": "charmm36", "directory": str(CHARMM36)},
        "export": [
            {"engine": "gromacs"},
            {"engine": "charmm", "cutoff": 10.0},
            {"engine": "lammps"},
        ],
    }
    result = run(parse_recipe(data), tmp_path / "a")
    assert result.topology is not None and result.topology.complete
    assert abs(result.topology.net_charge) < 1e-6 and not result.warnings
    for name in ("gromacs/cnc.top", "charmm/cnc.psf", "charmm/namd_min.conf", "lammps/cnc.data"):
        assert (tmp_path / "a" / name).is_file()
    log = result.log
    assert "complete: every atom has a type" in log and "par_all36_carb.prm (SHA-1" in log
    assert "charmm: cut-off set to 10.0 A" in log and "doi:10.1021/ct900242e" in log
    assert "ctofnb 10.0 ctonnb 8.0" in (tmp_path / "a/charmm/charmm_min.inp").read_text()
    assert "rvdw                     = 1.2" in (tmp_path / "a/gromacs/em.mdp").read_text()
    run(parse_recipe(data), tmp_path / "b")
    assert _digests(tmp_path / "a") == _digests(tmp_path / "b")

    # without counterions the log and the result warn about the net charge
    data["functionalize"] = {"steps": data["functionalize"]["steps"]}
    charged = run(parse_recipe(data), tmp_path / "c")
    assert any("net charge" in note for note in charged.warnings)
    assert "net charge of -" in charged.log


@needs_glycam06
def test_full_recipe_glycam06_in_water(tmp_path):
    data = {
        "structure": {"type": "chain", "sequence": "DGlcpb1-4DGlcpb1-4DGlcpb1-OH"},
        "solvate": {"padding": 8.0},
        "forcefield": {
            "id": "glycam06",
            "directory": str(GLYCAM06),
            "water_directory": str(AMBERTOOLS),
        },
        "export": [{"engine": "amber", "cutoff": 9.0}, {"engine": "gromacs"}],
    }
    result = run(parse_recipe(data), tmp_path)
    assert result.topology is not None and result.topology.complete
    assert "cut = 9.0" in (tmp_path / "amber/min.in").read_text()
    assert (tmp_path / "amber/system.prmtop").is_file()
    assert "solvent:" in result.log and "water model" in result.log
    # a solvent that is not the one of the water model is refused before building
    data["solvate"] = {"solvent": "water_spce"}
    with pytest.raises(RecipeError, match="does not fit water model"):
        run(parse_recipe(data), tmp_path, dry_run=True)


# -------------------------------------------------------------- cut-off option
@needs_charmm36
def test_cutoff_option_of_the_starter_inputs(tmp_path):
    data = {
        "structure": {**CRYSTAL, "dp": None, "repeats": 2, "periodic_chain": True},
        "forcefield": {"id": "charmm36", "directory": str(CHARMM36)},
        "export": [{"engine": "lammps", "cutoff": 9.0}],
    }
    data["structure"] = {k: v for k, v in data["structure"].items() if v is not None}
    result = run(parse_recipe(data), tmp_path)
    system, topology = result.system, result.topology
    assert "lj/charmmfsw/coul/long 7.0 9.0" in (tmp_path / "lammps/in.min").read_text()

    mdp = format_mdp("em", topology, True, cutoff=9.0)
    assert re.search(r"^rcoulomb +\= 0.900$", mdp, re.M)
    assert re.search(r"^rvdw-switch +\= 0.700$", mdp, re.M)
    assert re.search(r"^rvdw +\= 0.900$", mdp, re.M)
    assert "= 1.2" in format_mdp("em", topology, True)  # the usual values stay the default

    charmm = format_charmm_input(system, topology, "system", cutoff=9.0)
    assert "cutnb 11.0 ctofnb 9.0 ctonnb 7.0" in charmm and "crystal build cutoff 11.0" in charmm
    assert "cutnb 14.0 ctofnb 12.0 ctonnb 10.0" in format_charmm_input(system, topology, "system")
    namd = format_namd_input(system, topology, "system", cutoff=9.0)
    assert "cutoff             9.0" in namd and "switchdist         7.0" in namd
    assert "pairlistdist       11.0" in namd
    assert "cut = 8.0" in format_mdin("min", system) and "cut = 9.0" in format_mdin(
        "min", system, 9.0
    )
    with pytest.raises(ExportError, match="too short"):
        format_mdp("em", topology, True, cutoff=3.0)


# ------------------------------------------------------------------- sweeps
SWEEP = {
    **SULFATED,
    "sweep": [
        {"vary": "structure.dp", "values": [2, 4]},
        {"vary": "functionalize.steps.0.ds", "values": [0.1, 0.2]},
    ],
}


def test_sweep_expands_to_a_grid():
    recipes = expand(parse_recipe(SWEEP))
    assert [label for label, _ in recipes] == [
        "dp-2_ds-0.1", "dp-2_ds-0.2", "dp-4_ds-0.1", "dp-4_ds-0.2",
    ]  # fmt: skip
    last = recipes[-1][1]
    assert last.structure.dp == 4 and last.functionalize.steps[0].ds == 0.2
    assert not last.sweep and last.seed == 7

    # places named together change together; a variation given again replaces
    paired = parse_variation("structure.faces.0.layers,structure.faces.1.layers=2,3")
    assert paired.vary == ("structure.faces.0.layers", "structure.faces.1.layers")
    recipes = expand(parse_recipe(SULFATED), (paired,))
    assert [label for label, _ in recipes] == ["layers-2", "layers-3"]
    assert [face.layers for face in recipes[0][1].structure.faces] == [2, 2]
    recipes = expand(parse_recipe(SWEEP), (parse_variation("structure.dp=6"),))
    assert [label for label, _ in recipes] == ["ds-0.1_dp-6", "ds-0.2_dp-6"]


@pytest.mark.parametrize(
    ("variation", "message"),
    [
        ("structure.height=2,4", "structure.height is not in the recipe"),
        ("functionalize.steps.3.ds=0.1", "functionalize.steps.3 is not in the recipe"),
        ("structure.repeats=2,4", "exactly one of: dp, repeats"),
        ("structure.dp=4,4", "two runs would both be called dp-4"),
        ("structure.crystal=cellulose_Ibeta,cellulose_IX", "no crystal 'cellulose_IX'"),
    ],
)
def test_sweep_errors_come_before_any_run(tmp_path, variation, message):
    with pytest.raises(RecipeError, match=re.escape(message)):
        sweep(parse_recipe(SULFATED), tmp_path, extra=(parse_variation(variation),))
    assert not list(tmp_path.iterdir())
    with pytest.raises(RecipeError, match="PLACE=VALUE"):
        parse_variation("structure.dp")
    with pytest.raises(RecipeError, match="nothing to sweep"):
        sweep(parse_recipe(SULFATED), tmp_path)


def test_sweep_runs_each_recipe_in_its_own_directory(tmp_path, capsys):
    recipe = parse_recipe(SWEEP)
    with pytest.raises(RecipeError, match="stands for several runs"):
        run(recipe, tmp_path)
    planned = sweep(recipe, tmp_path, dry_run=True)
    assert planned.log.count("dp-") == 4 and not planned.warnings
    assert not list(tmp_path.iterdir())

    batch = sweep(recipe, tmp_path / "a")
    assert batch.labels == sorted(p.name for p in (tmp_path / "a").iterdir() if p.is_dir())
    rows = (tmp_path / "a/cnc_sweep.csv").read_text(encoding="utf-8").splitlines()
    assert rows[0] == (
        "run,structure.dp,functionalize.steps.0.ds,atoms,residues,"
        "degree_of_substitution,surface_ds,charge_area,surface_charge_e_per_nm2,net_charge,warnings"
    )
    assert len(rows) == 5 and rows[4].startswith("dp-4_ds-0.2,4,0.2,")
    assert [float(row.split(",")[5]) for row in rows[1:]] == [
        round(result.report.degree_of_substitution, 6) for result in batch.results
    ]
    # one run of the sweep is the same as that recipe run alone
    single = {**SULFATED, "structure": {**CRYSTAL, "dp": 4}}
    single["functionalize"] = {
        **SULFATED["functionalize"],
        "steps": [{**SULFATED["functionalize"]["steps"][0], "ds": 0.2}],
    }
    run(parse_recipe(single), tmp_path / "alone")
    assert _digests(tmp_path / "a/dp-4_ds-0.2") == _digests(tmp_path / "alone")

    # the command line: a sweep in the file, and one given with --set
    save_recipe(recipe, tmp_path / "sweep.yaml")
    assert load_recipe(tmp_path / "sweep.yaml") == recipe
    assert _cli("run", tmp_path / "sweep.yaml", "-o", tmp_path / "b") == 0
    assert "sweep of 4 runs" in capsys.readouterr().out
    assert _digests(tmp_path / "a") == _digests(tmp_path / "b")
    save_recipe(parse_recipe(SULFATED), tmp_path / "plain.yaml")
    assert _cli("run", tmp_path / "plain.yaml", "--set", "seed=1,2", "-o", tmp_path / "c") == 0
    assert (tmp_path / "c/seed-1/cnc.pdb").read_bytes() != (
        tmp_path / "c/seed-2/cnc.pdb"
    ).read_bytes()
    assert _cli("run", tmp_path / "plain.yaml", "--set", "structure.dp") == 2


# --------------------------------------------------------------- command line
def _cli(*arguments: object) -> int:
    return main([str(argument) for argument in arguments])


def test_command_line_stages(tmp_path, capsys):
    project = tmp_path / "project"
    assert _cli("build", "crystal", "cellulose_Ibeta", "--face", 1, 1, 0, 3,
                "--face", 1, -1, 0, 3, "--dp", 4, "--name", "cnc", "--seed", 7,
                "-p", project) == 0  # fmt: skip
    assert (project / "cnc.pdb").is_file() and (project / "recipe.yaml").is_file()
    assert "written to" in capsys.readouterr().out

    # a dry run shows the recipe and changes nothing
    before = (project / "recipe.yaml").read_text()
    assert _cli("functionalize", "sulfate", "--ds", 0.1, "-p", project, "--dry-run") == 0
    out = capsys.readouterr().out
    assert "dry run" in out and "modification: sulfate" in out
    assert (project / "recipe.yaml").read_text() == before

    assert _cli("functionalize", "sulfate", "--ds", 0.1, "--positions", "O6",
                "--location", "surface", "--counterion", "sodium", "-p", project) == 0  # fmt: skip
    assert "degree of substitution" in capsys.readouterr().out
    # the staged commands and a recipe written by hand give the same files
    assert load_recipe(project / "recipe.yaml") == parse_recipe(SULFATED)
    run(parse_recipe(SULFATED), tmp_path / "direct")
    assert _digests(tmp_path / "direct") == {
        name: digest for name, digest in _digests(project).items() if name != "recipe.yaml"
    }

    assert _cli("functionalize", "methyl", "--count", 2, "-p", project) == 0
    assert len(load_recipe(project / "recipe.yaml").functionalize.steps) == 2
    assert _cli("functionalize", "methyl", "--site", 0, 2, "O2", "--replace", "-p", project) == 0
    steps = load_recipe(project / "recipe.yaml").functionalize.steps
    assert len(steps) == 1 and steps[0].sites == ((0, 2, "O2"),)

    assert _cli("run", project / "recipe.yaml", "-o", tmp_path / "again") == 0
    assert (tmp_path / "again/cnc.pdb").read_bytes() == (project / "cnc.pdb").read_bytes()


def test_command_line_errors(tmp_path, capsys):
    assert _cli("functionalize", "sulfate", "--ds", 0.1, "-p", tmp_path) == 2
    assert "start the project with 'polysacc build'" in capsys.readouterr().err
    assert _cli("build", "crystal", "cellulose_IX", "--supercell", 2, 2, "--dp", 4,
                "-p", tmp_path) == 2  # fmt: skip
    err = capsys.readouterr().err
    assert err.startswith("polysacc: error:") and "no crystal 'cellulose_IX'" in err
    assert not list(tmp_path.iterdir())
    assert _cli("build", "chain", "DGlcpb1-4DGlcpb1-OH", "-p", tmp_path) == 0
    assert _cli("build", "chain", "DGlcpb1-4DGlcpb1-OH", "-p", tmp_path) == 2
    assert "exists already" in capsys.readouterr().err
    coil = tmp_path.parent / (tmp_path.name + "_coil")
    assert _cli("build", "chain", "{DGlcpb1-4}9DGlcpb1-OH", "--coil-clearance", 4, "-p", coil) == 2
    assert "--coil-clearance needs --coil" in capsys.readouterr().err
    assert _cli("build", "chain", "{DGlcpb1-4}9DGlcpb1-OH", "--coil", 45, "--coil-clearance", 4,
                "--seed", 2, "-p", coil) == 0  # fmt: skip
    capsys.readouterr()
    assert "random angle of at most 45 degrees" in (coil / "system.log").read_text()
    search = tmp_path.parent / (tmp_path.name + "_search")
    galactan = "{DGalpb1-4}7DGalpb1-OH"
    assert _cli("build", "chain", galactan, "--torsion-clearance", 3, "-p", search) == 2
    assert "--torsion-clearance needs --torsion-search" in capsys.readouterr().err
    assert _cli("build", "chain", galactan, "-p", search) == 2
    assert "--torsion-search" in capsys.readouterr().err  # the refusal names the way out
    assert _cli("build", "chain", galactan, "--torsion-search", "-p", search) == 0
    capsys.readouterr()
    assert "torsion search: 7 of 7 linkages are turned" in (search / "system.log").read_text()
    assert _cli("export", "gromacs", "-p", tmp_path) == 2
    assert "--forcefield" in capsys.readouterr().err
    assert _cli("run", tmp_path / "none.yaml") == 2
    assert _cli("list", "nothing") == 2


def test_command_line_help_and_list(capsys):
    for arguments in (["--help"], ["build", "--help"], ["build", "crystal", "--help"],
                      ["build", "chain", "--help"], ["functionalize", "--help"],
                      ["export", "--help"], ["run", "--help"], ["list", "--help"]):  # fmt: skip
        with pytest.raises(SystemExit) as stop:
            main(arguments)
        assert stop.value.code == 0
        assert "usage: polysacc" in capsys.readouterr().out
    assert _cli("list", "crystals") == 0
    out = capsys.readouterr().out
    assert "cellulose_Ibeta" in out and "sulfate" not in out


@needs_charmm36
def test_command_line_export(tmp_path, capsys, monkeypatch):
    assert _cli("build", "crystal", "cellulose_Ibeta", "--supercell", 2, 2, "--dp", 4,
                "-p", tmp_path) == 0  # fmt: skip
    assert _cli("export", "gromacs", "namd", "--forcefield", "charmm36", "--ff-dir", CHARMM36,
                "--cutoff", 10, "-p", tmp_path) == 0  # fmt: skip
    assert "complete: every atom has a type" in capsys.readouterr().out
    assert (tmp_path / "gromacs/system.top").is_file()
    assert "cutoff             10.0" in (tmp_path / "charmm/namd_min.conf").read_text()
    # the force field is remembered; its directory may come from the environment
    recipe = load_recipe(tmp_path / "recipe.yaml")
    assert recipe.forcefield.directory == CHARMM36.resolve().as_posix()
    assert _cli("export", "lammps", "--solvate", 8, "-p", tmp_path) == 0
    assert (tmp_path / "lammps/system.data").is_file()
    assert load_recipe(tmp_path / "recipe.yaml").solvate.padding == 8.0
    assert _cli("export", "amber", "-p", tmp_path) == 2
    assert "do not mix force-field families" in capsys.readouterr().err


def test_command_line_imports_no_science():
    """The command line may import the recipe package and nothing heavier."""
    for path in (Path(polysacc.__file__).parent / "cli").glob("*.py"):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            names = []
            if isinstance(node, ast.ImportFrom) and node.module:
                names = [node.module]
            elif isinstance(node, ast.Import):
                names = [alias.name for alias in node.names]
            for name in names:
                assert name.split(".")[0] not in ("numpy", "scipy"), f"{path.name}: {name}"


def test_surface_degree_of_substitution_in_a_recipe(tmp_path, capsys):
    """`surface_ds` counts over the surface residues and puts the groups on the
    surface; the recipe file and the command line give the same structure."""
    step = {"modification": "sulfate", "surface_ds": 0.25, "positions": ["O6"]}
    data = {**SULFATED, "functionalize": {**SULFATED["functionalize"], "steps": [step]}}
    result = preview(parse_recipe(data))
    report, summary = result.report, result.summary()
    assert report.steps[0].requested == {"surface_ds": 0.25}
    assert report.steps[0].target_count == int(0.25 * report.surface_residues + 0.5)
    assert summary["surface_ds"] == pytest.approx(0.25, abs=0.51 / report.surface_residues)
    assert summary["surface_residues"] == report.surface_residues < report.residues
    assert (
        set(summary["element_wt_percent"]) == {"S"} and "sulfate" in summary["content_mmol_per_kg"]
    )
    assert "surface degree of substitution" in result.log

    with pytest.raises(RecipeError, match="location: bulk"):
        parse_recipe({**data, "functionalize": {"steps": [{**step, "location": "bulk"}]}})
    with pytest.raises(RecipeError, match="exactly one of"):
        parse_recipe({**data, "functionalize": {"steps": [{**step, "ds": 0.1}]}})

    project = tmp_path / "project"
    assert _cli("build", "crystal", "cellulose_Ibeta", "--face", 1, 1, 0, 3,
                "--face", 1, -1, 0, 3, "--dp", 4, "--name", "cnc", "--seed", 7,
                "-p", project) == 0  # fmt: skip
    assert _cli("functionalize", "sulfate", "--surface-ds", 0.25, "--positions", "O6",
                "--counterion", "sodium", "-p", project) == 0  # fmt: skip
    assert "surface degree of substitution" in capsys.readouterr().out
    assert load_recipe(project / "recipe.yaml") == parse_recipe(data)


def test_settings_say_where_the_force_field_files_are(tmp_path, monkeypatch, capsys):
    """A recipe that names no directory uses the environment variable, then the
    settings of the computer; `polysacc config` writes them."""
    import os

    from polysacc.recipe import format_installation, installation, load_settings, settings_path

    files = os.environ.get("POLYSACC_FF_CHARMM36") or "reference/forcefields/charmm36/toppar"
    if not Path(files).is_dir():
        pytest.skip("the CHARMM36 files are not here")
    monkeypatch.delenv("POLYSACC_FF_CHARMM36", raising=False)
    recipe = parse_recipe({**SULFATED, "forcefield": {"id": "charmm36"}})
    assert load_settings().forcefields == {}
    result = preview(recipe, tmp_path)
    assert result.topology is None and any("POLYSACC_FF_CHARMM36" in w for w in result.warnings)

    assert _cli("config", "--ff-dir", "charmm36", files, "--engine", "gromacs", "gmx") == 0
    out = capsys.readouterr().out
    assert "charmm36" in out and "(from the settings)" in out and str(settings_path()) in out
    settings = load_settings()
    assert settings.directory("charmm36") == Path(files).resolve()
    assert settings.engines == {"gromacs": "gmx"}
    result = preview(recipe, tmp_path)
    assert result.topology is not None and result.summary()["topology"]["complete"]

    report = installation()
    assert report["forcefields"]["charmm36"]["directory"]["from"] == "settings"
    assert report["packages"]["numpy"]["version"] and report["packages"]["numpy"]["required"]
    assert set(report["engines"]) == {"amber", "charmm", "gromacs", "lammps", "namd"}
    assert "simulation programs:" in format_installation(report)
    # the environment variable comes before the settings
    monkeypatch.setenv("POLYSACC_FF_CHARMM36", str(tmp_path))
    assert installation()["forcefields"]["charmm36"]["directory"]["from"] == "environment"

    assert _cli("config", "--ff-dir", "nothing", files) == 2
    assert "no force field" in capsys.readouterr().err
    assert _cli("config", "--ff-dir", "charmm36", tmp_path / "missing") == 2
    settings_path().write_text("forcefields: 3\n", encoding="utf-8")
    with pytest.raises(RecipeError, match="settings file cannot be read"):
        load_settings()


def test_settings_keep_recent_files_and_find_programs(tmp_path):
    import sys

    from polysacc.recipe import Settings, load_settings, locate, save_settings

    settings = Settings()
    for n in range(12):
        settings.remember(tmp_path / f"r{n}.yaml")
    settings.remember(tmp_path / "r5.yaml")
    assert len(settings.recent) == 10 and settings.recent[0].endswith("r5.yaml")
    assert settings.recent.count(settings.recent[0]) == 1
    save_settings(settings)
    assert load_settings() == settings
    assert locate(f'"{sys.executable}" -m anything') is not None
    assert locate("no_such_program_at_all --version") is None and locate("") is None


# A stand-in for a simulation program: prints its arguments, then does what
# the first one says.
PROGRAM = """
import sys, time
print("started with", *sys.argv[1:], flush=True)
if "fail" in sys.argv:
    print("something is wrong", flush=True)
    sys.exit(3)
if "wait" in sys.argv:
    time.sleep(60)
print("finished", flush=True)
"""


def _exported(tmp_path: Path) -> tuple[Path, str]:
    """An output directory that holds the starter files of two engines, and
    the command of the stand-in program."""
    import sys

    output = tmp_path / "out"
    for folder, names in (
        ("gromacs", ("em.mdp", "cnc.gro", "cnc.top")),
        ("lammps", ("in.min", "cnc.data")),
    ):
        (output / folder).mkdir(parents=True)
        for name in names:
            (output / folder / name).write_text("", encoding="utf-8")
    script = tmp_path / "program.py"
    script.write_text(PROGRAM, encoding="utf-8")
    return output, f'"{sys.executable}" "{script}"'


def test_minimization_commands_and_runs(tmp_path, capsys):
    from polysacc.recipe import available, load_settings, minimization_commands, minimize

    output, program = _exported(tmp_path)
    assert available(output) == ["gromacs", "lammps"]
    calls = minimization_commands(output, "gromacs", "wsl gmx")
    assert calls == [
        ["wsl", "gmx", "grompp", "-f", "em.mdp", "-c", "cnc.gro", "-p", "cnc.top", "-o", "em.tpr"],
        ["wsl", "gmx", "mdrun", "-deffnm", "em"],
    ]
    assert minimization_commands(output, "lammps", "lmp")[0] == ["lmp", "-in", "in.min"]
    with pytest.raises(RecipeError, match="export for this engine first"):
        minimization_commands(output, "amber", "sander")
    with pytest.raises(RecipeError, match="no engine 'other'"):
        minimization_commands(output, "other", "x")

    seen: list[str] = []
    result = minimize(output, "gromacs", command=program, on_output=seen.append)
    assert result.ok and len(result.commands) == 2 and "ended without an error" in result.summary()
    assert [line for line in seen if line.startswith("started")] == [
        "started with grompp -f em.mdp -c cnc.gro -p cnc.top -o em.tpr",
        "started with mdrun -deffnm em",
    ]
    assert result.log.read_text(encoding="utf-8").splitlines()[-1] == "finished"
    assert result.log.parent == output / "gromacs"

    # a failing run is reported, and the second call is not made
    failed = minimize(output, "gromacs", command=program + " fail")
    assert not failed.ok and failed.returncode == 3 and "exit status 3" in failed.summary()
    assert failed.tail.splitlines()[-1] == "something is wrong" and failed.tail.count("$ ") == 1
    # a run can be stopped, and has a time limit
    stopped = minimize(output, "lammps", command=program + " wait", stop=lambda: True)
    assert stopped.stopped and not stopped.ok and stopped.seconds < 30
    late = minimize(output, "lammps", command=program + " wait", timeout=0.5)
    assert late.stopped and "time limit" in late.tail
    with pytest.raises(RecipeError, match="could not be started"):
        minimize(output, "lammps", command="no_such_program_at_all")

    # the command line uses the programs of the settings
    import shutil

    if not any(shutil.which(name) for name in ("gmx", "gmx_mpi", "lmp", "lmp_serial", "lmp_mpi")):
        assert _cli("minimize", output) == 2
        assert "nothing to run" in capsys.readouterr().err
    assert _cli("config", "--engine", "gromacs", program, "--engine", "lammps", program) == 0
    assert set(load_settings().engines) == {"gromacs", "lammps"}
    capsys.readouterr()
    assert _cli("minimize", output, "--dry-run") == 0
    assert "mdrun -deffnm em" in capsys.readouterr().out
    assert _cli("minimize", output) == 0
    out = capsys.readouterr().out
    assert "gromacs: the minimization ended without an error" in out and "lammps:" in out
    assert _cli("minimize", output, "--engine", "amber") == 2


def test_real_programs_minimize_an_export(tmp_path):
    """Where the Windows Subsystem for Linux has GROMACS, it minimizes a
    sulfated crystal exported with CHARMM36."""
    import os
    import shutil
    import subprocess

    from polysacc.recipe import minimize

    files = os.environ.get("POLYSACC_FF_CHARMM36") or "reference/forcefields/charmm36/toppar"
    if shutil.which("wsl") is None or not Path(files).is_dir():
        pytest.skip("needs the CHARMM36 files and the Windows Subsystem for Linux")
    try:
        found = subprocess.run(
            ["wsl", "which", "gmx"], capture_output=True, stdin=subprocess.DEVNULL, timeout=60
        )
    except (OSError, subprocess.TimeoutExpired):
        pytest.skip("the Windows Subsystem for Linux does not answer")
    if found.returncode != 0:
        pytest.skip("GROMACS is not installed there")
    data = {
        **SULFATED,
        "forcefield": {"id": "charmm36", "directory": str(Path(files).resolve())},
        "export": [{"engine": "gromacs"}],
    }
    run(parse_recipe(data), tmp_path)
    result = minimize(tmp_path, "gromacs", command="wsl gmx", timeout=300)
    assert result.ok, result.tail
    assert "Potential Energy" in result.tail and (tmp_path / "gromacs" / "em.gro").is_file()


SLAB = {
    "type": "crystal",
    "crystal": "cellulose_Ibeta",
    "slab": {"hkl": [1, 1, 0], "width": 2, "layers": 3},
    "repeats": 2,
    "periodic_chain": True,
    "padding": 8.0,
}


@pytest.mark.parametrize(
    ("structure", "message"),
    [
        ({**SLAB, "supercell": {"na": 2, "nb": 2}}, "exactly one of: supercell, faces, slab"),
        ({**SLAB, "slab": {"hkl": [1, 1, 1], "width": 2, "layers": 3}}, "l = 0"),
        ({**CRYSTAL, "up": [0, 0, 1]}, "l = 0"),
    ],
)
def test_invalid_slabs_and_orientations(structure, message):
    with pytest.raises(RecipeError, match=re.escape(message)):
        parse_recipe({"name": "s", "structure": structure}, "test.yaml")


def test_slab_recipe_has_its_face_along_z(tmp_path):
    """A slab is periodic along the chains and across them, with its face along +z."""
    recipe = parse_recipe({"name": "slab", "structure": SLAB})
    save_recipe(recipe, tmp_path / "recipe.yaml")
    assert load_recipe(tmp_path / "recipe.yaml") == recipe
    result = run(recipe, tmp_path / "out")
    system = result.system
    assert system is not None and system.box is not None
    matrix = system.box.matrix
    assert tuple(system.box.periodic) == (True, True, False)  # open towards +z and -z
    # a along x, b in the xy plane, c along z
    assert matrix[0, 1] == pytest.approx(0.0, abs=1e-6)
    assert matrix[0, 2] == pytest.approx(0.0, abs=1e-6)
    assert matrix[1, 2] == pytest.approx(0.0, abs=1e-6)
    assert matrix[2, 0] == pytest.approx(0.0, abs=1e-6)
    assert matrix[2, 1] == pytest.approx(0.0, abs=1e-6)
    # the empty space is above and below the slab only
    thickness = float(np.ptp(system.xyz[:, 2]))
    assert matrix[2, 2] == pytest.approx(thickness + 2 * 8.0, abs=2.0)
    assert "orientation: crystal face (1 1 0) looks along +z" in result.log
    assert result.scene is None or (1, 1, 0) in result.scene.faces


def test_a_face_of_a_rod_is_turned_upwards(tmp_path):
    turned = run(parse_recipe({"name": "t", "structure": {**CRYSTAL, "up": [1, -1, 0]}}), tmp_path)
    plain = run(parse_recipe({"name": "p", "structure": CRYSTAL}), tmp_path)
    assert turned.system is not None and plain.system is not None
    assert "crystal face (1 -1 0) looks along +z" in turned.log
    assert "orientation:" not in plain.log
    assert turned.system.n_atoms == plain.system.n_atoms
    # the same structure: all distances from the first atom are unchanged
    first = np.linalg.norm(turned.system.xyz - turned.system.xyz[0], axis=1)
    second = np.linalg.norm(plain.system.xyz - plain.system.xyz[0], axis=1)
    assert np.allclose(first, second, atol=1e-4)
    # a block that continues sideways has no free face in that direction
    block = {**CRYSTAL, "faces": None, "supercell": {"na": 2, "nb": 2, "periodic": [True, False]}}
    del block["faces"]
    with pytest.raises(ValueError, match="not a free face"):
        run(parse_recipe({"name": "x", "structure": {**block, "up": [1, 0, 0]}}), tmp_path)


@needs_charmm36
def test_water_density_of_a_recipe(tmp_path):
    def wet(density: float | None, padding: float = 8.0) -> object:
        solvate = (
            {"padding": padding} if density is None else {"padding": padding, "density": density}
        )
        data = {
            "name": "w",
            "structure": SLAB,
            "solvate": solvate,
            "forcefield": {"id": "charmm36", "directory": str(CHARMM36)},
        }
        return preview(parse_recipe(data))

    usual, thin = wet(None), wet(0.8)
    a, b = usual.system.provenance["solvent"], thin.system.provenance["solvent"]
    assert a["density"] == 0.997 and b["density"] == 0.8
    assert a["molecules"] == a["wanted"] and b["molecules"] == b["wanted"]
    assert a["achieved_density"] == pytest.approx(0.997, abs=0.01)
    assert b["achieved_density"] == pytest.approx(0.8, abs=0.01)
    assert b["molecules"] / a["molecules"] == pytest.approx(0.8 / 0.997, abs=0.01)
    assert a["box_volume"] == pytest.approx(a["solute_volume"] + a["free_volume"])
    assert "requested 0.8000 g/cm3" in thin.log
    with pytest.raises(RecipeError, match="density"):
        parse_recipe({"name": "w", "structure": SLAB, "solvate": {"density": 0.0}})


def test_command_line_slab_orientation_and_density(tmp_path, capsys):
    project = tmp_path / "slab"
    assert _cli("build", "crystal", "cellulose_Ibeta", "--slab", 1, 1, 0, 2, 3, "--repeats", 2,
                "--periodic-chain", "--padding", 8, "-p", project) == 0  # fmt: skip
    assert "looks along +z" in capsys.readouterr().out
    slab = load_recipe(project / "recipe.yaml").structure
    assert slab.slab.hkl == (1, 1, 0) and (slab.slab.width, slab.slab.layers) == (2, 3)

    rod = tmp_path / "rod"
    assert _cli("build", "crystal", "cellulose_Ibeta", "--face", 1, 1, 0, 3,
                "--face", 1, -1, 0, 3, "--dp", 4, "--up", 1, -1, 0, "-p", rod) == 0  # fmt: skip
    assert load_recipe(rod / "recipe.yaml").structure.up == (1, -1, 0)
    capsys.readouterr()
    with pytest.raises(SystemExit):  # one cross-section only
        _cli("build", "crystal", "cellulose_Ibeta", "--slab", 1, 1, 0, 2, 3,
             "--supercell", 2, 2, "--dp", 4, "-p", tmp_path / "no")  # fmt: skip
    capsys.readouterr()
    if CHARMM36.is_dir():
        assert _cli("export", "gromacs", "--forcefield", "charmm36", "--ff-dir", CHARMM36,
                    "--solvate", 8, "--solvent-density", 0.9, "-p", project) == 0  # fmt: skip
        assert load_recipe(project / "recipe.yaml").solvate.density == 0.9
        assert "0.9" in capsys.readouterr().out


def test_the_area_of_the_surface_charge_density_is_chosen(tmp_path, capsys):
    """Both densities are always in the report; the recipe says which one the
    summary and the table of a sweep give."""

    def result(area: str | None):
        section = dict(SULFATED["functionalize"])
        if area is not None:
            section["charge_area"] = area
        return preview(parse_recipe({**SULFATED, "functionalize": section}))

    usual, accessible, outer = result(None), result("accessible"), result("outer")
    report = usual.report
    assert report.surface_charge_e_per_nm2 < 0 and report.envelope_charge_e_per_nm2 < 0
    assert report.surface_charge_e_per_nm2 != report.envelope_charge_e_per_nm2
    assert usual.summary()["charge_area"] == "accessible"
    for chosen in (usual, accessible):
        assert chosen.charge_density == report.surface_charge_e_per_nm2
        assert chosen.summary()["charge_density_e_per_nm2"] == report.surface_charge_e_per_nm2
        assert "per solvent-accessible area" in chosen.log
    assert outer.summary()["charge_area"] == "outer"
    assert outer.charge_density == report.envelope_charge_e_per_nm2
    assert "per area of the smooth outer shape" in outer.log
    # the structure itself does not depend on the choice
    assert np.array_equal(outer.system.xyz, usual.system.xyz)
    with pytest.raises(RecipeError, match="charge_area"):
        result("hull")

    project = tmp_path / "p"
    assert _cli("build", "crystal", "cellulose_Ibeta", "--face", 1, 1, 0, 3,
                "--face", 1, -1, 0, 3, "--dp", 4, "-p", project) == 0  # fmt: skip
    assert _cli("functionalize", "sulfate", "--ds", 0.1, "--charge-area", "outer",
                "-p", project) == 0  # fmt: skip
    assert load_recipe(project / "recipe.yaml").functionalize.charge_area == "outer"
    capsys.readouterr()


# ----------------------------------------- the cell, the solvent region, Packmol
WET_SLAB = {
    "name": "wet",
    "seed": 3,
    "structure": {**SLAB, "slab": {"hkl": [1, 1, 0], "width": 3, "layers": 3}, "repeats": 3},
    "functionalize": {
        "charge_area": "outer",
        "steps": [
            {"modification": "sulfate", "fraction": 0.5, "positions": ["O6"],
             "faces": [[1, 1, 0]]}
        ],
        "counterions": {"ion": "sodium"},
    },
    "cell": {"z": 60.0, "position": "bottom"},
    "solvate": {"region": "above"},
}  # fmt: skip


def test_surface_ds_on_named_faces_counts_the_residues_of_those_faces():
    """A step that names crystal faces counts its `surface_ds` over the surface
    residues of those faces, and the log says so."""

    def result(faces):
        step = {"modification": "sulfate", "surface_ds": 0.25, "positions": ["O6"], "faces": faces}
        recipe = {**WET_SLAB, "functionalize": {"steps": [step]}}
        return preview(parse_recipe({k: v for k, v in recipe.items() if k != "solvate"}))

    one, both = result([[1, 1, 0]]), result([[1, 1, 0], [-1, -1, 0]])
    report = one.report
    whole = report.surface_residues
    # three layers: each face of the slab is one sheet of chains, half of the surface
    assert report.steps[0].surface_residues == report.face_surface_residues == whole // 2
    assert report.steps[0].faces == [[1, 1, 0]]
    assert report.substituents == round(0.25 * whole / 2)
    assert report.face_surface_ds == pytest.approx(0.25, abs=0.51 / (whole / 2))
    assert report.surface_ds == pytest.approx(report.face_surface_ds / 2)
    assert f"counted over the {whole // 2} surface residues of the faces (1 1 0)" in one.log
    assert f"not over all {whole} surface residues" in one.log
    assert "on the faces (1 1 0) that the groups were put on" in one.log
    summary = one.summary()
    assert summary["face_surface_residues"] == whole // 2
    assert summary["face_surface_ds"] == report.face_surface_ds
    # both faces named: all surface residues of the slab, twice the groups
    assert both.report.steps[0].surface_residues == whole
    assert both.report.substituents == 2 * report.substituents
    # no faces named: the whole surface, and no note
    plain = preview(parse_recipe({
        **{k: v for k, v in WET_SLAB.items() if k != "solvate"},
        "functionalize": {"steps": [{"modification": "sulfate", "surface_ds": 0.25,
                                     "positions": ["O6"]}]},
    }))  # fmt: skip
    assert plain.report.steps[0].surface_residues == whole and plain.report.steps[0].faces == []
    assert plain.report.face_surface_residues == 0 and "note: surface_ds" not in plain.log


FAKE_PACKMOL = """
import sys
from pathlib import Path
lines = sys.stdin.read().splitlines()
assert lines[1] == "tolerance 2.0" and any(line.startswith("pbc 0. 0. 0. ") for line in lines)
number = [int(line.split()[1]) for line in lines if line.strip().startswith("number")]
box = [line.split() for line in lines if line.strip().startswith("inside box")]
assert number[0] == 1 and len(number) == 2 and len(box) == 1
low, high = float(box[0][4]), float(box[0][7])
fixed = Path("structure.xyz").read_text().splitlines()[2:]
water = [row.split() for row in Path("solvent.xyz").read_text().splitlines()[2:]]
out = [str(len(fixed) + 3 * number[1]), "packed"]
for n in range(number[1]):  # the solvent first: the reader must find the structure
    z = low + (high - low) * (n + 0.5) / number[1]
    out += [f"{e} {float(x) + 3.0} {float(y) + 3.0} {float(c) + z}" for e, x, y, c in water]
Path("packed.xyz").write_text("\\n".join(out + fixed) + "\\n")
print("Success!")
"""


def test_a_slab_at_the_bottom_of_its_cell_with_water_above(tmp_path):
    result = preview(parse_recipe(WET_SLAB))
    system = result.system
    in_water = (system.res_defs == "water")[system.resindex]
    polymer = system.xyz[~in_water]
    assert system.box.matrix[2, 2] == 60.0 and system.box.periodic == (True, True, True)
    assert system.xyz[:, 2].min() == pytest.approx(0.0, abs=1e-6)
    wet = system.provenance["solvent"]
    assert wet["region"] == "above" and wet["shortfall"] == 0
    oxygen = system.xyz[in_water][:, 2]
    assert len(oxygen) == 3 * wet["molecules"] and oxygen.min() > np.median(polymer[:, 2])
    assert "at the bottom of the box along z" in result.log
    assert "the solvent is above the structure" in result.log
    # the charge density is that of the one face that carries the groups
    area = system.box.matrix[0, 0] * system.box.matrix[1, 1] / 100.0
    assert result.report.envelope_faces == [[1, 1, 0]]
    assert result.charge_density == pytest.approx(result.report.charge_before_counterions / area)
    assert result.summary()["charge_faces"] == [[1, 1, 0]]

    for cell, message in (
        ({"x": 50.0}, "periodic along x"),
        ({"z": 10.0}, "too short"),
    ):
        with pytest.raises(ValueError, match=message):
            preview(parse_recipe({**WET_SLAB, "cell": cell}))
    with pytest.raises(RecipeError, match=r"cell\.gap"):
        parse_recipe({**WET_SLAB, "cell": {"gap": -1.0}})
    with pytest.raises(RecipeError, match=r"solvate\.region"):
        parse_recipe({**WET_SLAB, "solvate": {"region": "sideways"}})


def test_packmol_places_the_solvent_when_asked(tmp_path, monkeypatch):
    """A stand-in program checks the input it is given and writes an output."""
    import sys

    from polysacc.recipe import packmol

    fake = tmp_path / "fake packmol.py"
    fake.write_text(FAKE_PACKMOL, encoding="utf-8")
    settings = tmp_path / "settings.yaml"
    monkeypatch.setenv("POLYSACC_SETTINGS", str(settings))
    recipe = parse_recipe({**WET_SLAB, "solvate": {"region": "above", "packer": "packmol"}})
    with pytest.raises(RecipeError, match="polysacc config --tool packmol"):
        monkeypatch.setattr(packmol, "find_tool", lambda tool: None)
        run(recipe, output=tmp_path / "none")
    assert main(["config", "--tool", "packmol", f'"{sys.executable}" "{fake}"']) == 0
    with pytest.raises(RecipeError, match="no program 'vmd'"):
        main_ = __import__("polysacc.cli.main", fromlist=["_config"])
        main_._config(main_._parser().parse_args(["config", "--tool", "vmd", "vmd"]))
    result = run(recipe, output=tmp_path / "out")
    wet = result.system.provenance["solvent"]
    assert wet["packer"] == "program" and wet["molecules"] == wet["wanted"] > 100
    assert "placed by Packmol (doi:10.1002/jcc.21224)" in result.log
    folder = tmp_path / "out" / "packmol"
    assert {p.name for p in folder.iterdir()} == {
        "packmol.inp", "packmol.log", "structure.xyz", "solvent.xyz", "packed.xyz"
    }  # fmt: skip
    assert "Success!" in (folder / "packmol.log").read_text()
    text = (folder / "packmol.inp").read_text()
    assert "fixed 0. 0. 0. 0. 0. 0." in text and f"number {wet['wanted']}" in text
    # the molecules are where the program put them, the structure where it was
    dry = preview(recipe.model_copy(update={"solvate": None}))
    assert np.allclose(result.system.xyz[: dry.system.n_atoms], dry.system.xyz)
    first = result.system.xyz[dry.system.n_atoms :][:3].mean(axis=0)
    assert first[2] > wet["zones"][0][0]
    # the display does not start the program
    shown = preview(recipe)
    assert shown.system.provenance["solvent"]["packer"] == "lattice"
    assert any("Packmol is run when the files are written" in note for note in shown.warnings)
    assert "packmol/" in run(recipe, output=tmp_path / "dry", dry_run=True).log

    # a program that fails, and a box that is not rectangular
    fake.write_text("import sys; print('no'); sys.exit(173)", encoding="utf-8")
    with pytest.raises(RecipeError, match="status 173"):
        run(recipe, output=tmp_path / "bad")
    alpha = {**WET_SLAB["structure"], "crystal": "cellulose_Ialpha",
             "slab": {"hkl": [1, 0, 0], "width": 3, "layers": 3}}  # fmt: skip
    oblique = parse_recipe({
        "structure": alpha, "cell": {"z": 60.0}, "solvate": {"packer": "packmol"},
    })  # fmt: skip
    if not np.allclose(np.diag(np.diag(preview(oblique).system.box.matrix)),
                       preview(oblique).system.box.matrix):  # fmt: skip
        with pytest.raises(RecipeError, match="boxes with right angles only"):
            run(oblique, output=tmp_path / "oblique")


def test_the_box_is_checked_against_the_minimum_image_convention(tmp_path):
    from polysacc.export.common import box_widths, minimum_image_problem, usual_cutoff

    system = preview(parse_recipe(WET_SLAB)).system
    widths = box_widths(system)
    assert widths == pytest.approx(tuple(np.diag(system.box.matrix)))
    assert minimum_image_problem(system, 0.5 * min(widths)) is None
    problem = minimum_image_problem(system, 0.5 * min(widths) + 0.1)
    assert "narrower than twice the cut-off" in problem and "minimum-image" in problem
    assert usual_cutoff("charmm", "gromacs") == 12.0 and usual_cutoff("amber", "amber") == 8.0
    assert usual_cutoff("amber", "gromacs") == 10.0
    if not CHARMM36.is_dir():
        pytest.skip("CHARMM36 files are not available")
    forcefield = {"id": "charmm36", "directory": str(CHARMM36)}
    narrow = parse_recipe({
        **WET_SLAB, "structure": {**WET_SLAB["structure"], "repeats": 2},
        "forcefield": forcefield, "export": [{"engine": "gromacs"}],
    })  # fmt: skip
    result = run(narrow, output=tmp_path / "narrow")
    assert result.system.box.matrix[0, 0] < 24.0  # two repeats along the chains
    assert any("gromacs: the box is narrower than twice the cut-off of 12.0 A" in note
               for note in result.warnings)  # fmt: skip
    short = narrow.model_copy(update={"export": (narrow.export[0].model_copy(
        update={"cutoff": 6.0}),)})  # fmt: skip
    result = run(short, output=tmp_path / "short")
    assert not any("minimum-image" in note for note in result.warnings)
    assert "minimum image: every periodic width of the box is at least twice" in result.log
    # a slab: at constant pressure only the height of the box may change
    npt = (tmp_path / "short" / "gromacs" / "npt.mdp").read_text()
    assert "compressibility          = 0 4.5e-5" in npt
    assert "pcoupltype               = semiisotropic" in npt


@needs_charmm36
def test_equilibration_inputs_for_lammps_charmm_and_namd(tmp_path):
    forcefield = {"id": "charmm36", "directory": str(CHARMM36)}
    engines = [{"engine": "lammps", "cutoff": 6.0}, {"engine": "charmm", "cutoff": 6.0}]
    wet = parse_recipe({**WET_SLAB, "forcefield": forcefield, "export": engines})
    run(wet, output=tmp_path / "slab")
    lammps, charmm = tmp_path / "slab" / "lammps", tmp_path / "slab" / "charmm"
    nvt, npt = (lammps / "in.nvt").read_text(), (lammps / "in.npt").read_text()
    name = wet.name
    assert f"read_data       {name}_min.data" in nvt and f"read_data       {name}_nvt.data" in npt
    assert f"write_data      {name}_min.data" in (lammps / "in.min").read_text()
    assert re.search(r"^fix +constraints all shake 1.0e-6 200 0 m 1.008 a \d+$", nvt, re.M)
    assert "timestep        2.0" in nvt and "run             50000" in nvt
    assert "velocity        all create 300.0" in nvt and "velocity" not in npt
    assert "fix             thermostat all nvt temp 300.0 300.0 100.0" in nvt
    # a slab: at constant pressure only the height of the box changes
    assert "fix             barostat all npt temp 300.0 300.0 100.0 z 1.0 1.0 1000.0" in npt
    assert "dcd" not in nvt  # a dump style that not every LAMMPS program has

    nvt, npt = (charmm / "charmm_nvt.inp").read_text(), (charmm / "charmm_npt.inp").read_text()
    assert f"name {name}_min.crd" in nvt and "shake bonh param" in nvt
    assert "dyna cpt leap start" in nvt and "dyna cpt leap restart" in npt
    assert "timestep 0.002 nstep 50000" in nvt and "hoover reft 300.0" in nvt
    assert "pcons" not in nvt and "pmxx 0.0 pmyy 0.0 pmzz @pmass" in npt
    # the restart file of nvt names the crystal type, which npt must use too
    assert "crystal define orthorhombic" in nvt and "crystal define orthorhombic" in npt
    nvt, npt = (charmm / "namd_nvt.conf").read_text(), (charmm / "namd_npt.conf").read_text()
    assert f"binCoordinates     {name}_min.coor" in nvt and "rigidBonds         all" in nvt
    assert f"binCoordinates     {name}_nvt.coor" in npt and "binVelocities" in npt
    assert "langevinPiston        on" in npt and "useFlexibleCell" not in nvt
    assert "useConstantArea    yes" in npt and "run                50000" in npt

    # a crystal of endless chains without a slab: every box length changes on its own
    bulk = {**CRYSTAL, "repeats": 2, "periodic_chain": True}
    del bulk["dp"]
    run(parse_recipe({"structure": bulk, "forcefield": forcefield, "export": engines}),
        output=tmp_path / "bulk")  # fmt: skip
    assert " aniso 1.0 1.0 1000.0" in (tmp_path / "bulk/lammps/in.npt").read_text()
    assert "useConstantArea" not in (tmp_path / "bulk/charmm/namd_npt.conf").read_text()
    # without a box there is nothing to equilibrate at constant volume or pressure
    run(parse_recipe({"structure": CRYSTAL, "forcefield": forcefield, "export": engines}),
        output=tmp_path / "dry")  # fmt: skip
    assert sorted(path.name for path in (tmp_path / "dry/lammps").glob("in.*")) == ["in.min"]
    assert not list((tmp_path / "dry/charmm").glob("*_nvt.*"))
    with pytest.raises(ExportError, match="need a periodic box"):
        format_namd_input(
            preview(parse_recipe({"structure": CRYSTAL})).system, None, "x", kind="nvt"
        )


def test_command_line_cell_and_solvent_region(tmp_path, capsys):
    project = tmp_path / "slab"
    assert _cli("build", "crystal", "cellulose_Ibeta", "--slab", 1, 1, 0, 3, 3, "--repeats", 3,
                "--periodic-chain", "-p", project) == 0  # fmt: skip
    if not CHARMM36.is_dir():
        pytest.skip("CHARMM36 files are not available")
    assert _cli("export", "gromacs", "--forcefield", "charmm36", "--ff-dir", CHARMM36,
                "--cutoff", 6, "--solvate", "--solvent-region", "above",
                "--solvent-thickness", 20, "--cell", 0, 0, 70, "--position", "bottom",
                "--gap", 1.5, "-p", project) == 0  # fmt: skip
    recipe = load_recipe(project / "recipe.yaml")
    assert (recipe.cell.x, recipe.cell.y, recipe.cell.z) == (None, None, 70.0)
    assert (recipe.cell.position, recipe.cell.gap) == ("bottom", 1.5)
    assert (recipe.solvate.region, recipe.solvate.thickness) == ("above", 20.0)
    assert recipe.solvate.packer == "lattice"
    assert "the solvent is above the structure" in capsys.readouterr().out


def test_output_the_console_cannot_show_is_not_an_error(tmp_path, monkeypatch):
    """A simulation program may print any character; the command line passes
    it on with a replacement where the console has no such character."""
    import io
    import sys

    stream = io.TextIOWrapper(io.BytesIO(), encoding="cp1252", errors="strict")
    monkeypatch.setattr(sys, "stdout", stream)
    assert main(["list", "engines"]) == 0
    print("date: 2026\u5e74", file=sys.stdout)  # would raise without the replacement
    stream.flush()
    assert b"date: 2026?" in stream.buffer.getvalue()


def test_a_build_that_is_no_longer_wanted_is_stopped():
    """A program that runs builds in a thread of its own can end one: it
    stops at its next checkpoint. Other threads, and builds outside the
    block, are not touched."""
    import threading

    recipe = parse_recipe({k: v for k, v in SULFATED.items() if k != "forcefield"})
    asked = []

    def stop() -> bool:
        asked.append(1)
        return len(asked) > 3

    with stoppable(stop):
        with pytest.raises(Cancelled):
            preview(recipe)
        elsewhere: list[object] = []
        thread = threading.Thread(target=lambda: elsewhere.append(preview(recipe)))
        thread.start()
        thread.join()
        assert elsewhere and elsewhere[0].system is not None
    assert len(asked) > 3
    assert not isinstance(Cancelled(), ValueError)  # not taken for a fault of the recipe
    assert preview(recipe).system is not None


def test_a_molecule_is_checked_against_its_own_periodic_image():
    """A box that is wide enough for the cut-off can still be too small for a
    long chain in it: the chain is named when it comes within the cut-off of
    its own image as it lies, or would when it turns. Chains bonded across
    the box, water and ions are not."""
    from dataclasses import replace

    from polysacc.build import Supercell, build_chain, build_crystal, solvate
    from polysacc.core.system import Box
    from polysacc.defs import Registry
    from polysacc.export import molecule_image_problems

    registry = Registry.default()
    chain = build_chain(["bDGlcp"] * 12, "b14", registry)
    size = chain.xyz.max(axis=0) - chain.xyz.min(axis=0)
    along = int(np.argmax(size))
    assert size[along] > 50.0

    def boxed(lengths):
        return replace(chain, box=Box(np.diag(np.asarray(lengths, dtype=float))))

    roomy = [float(np.linalg.norm(size)) + 12.5] * 3
    assert molecule_image_problems(boxed(roomy), 12.0) == []
    assert molecule_image_problems(chain, 12.0) == []  # no box, no image

    short = list(roomy)
    short[along] = size[along] + 8.0  # 8 A from its image along the chain
    (problem,) = molecule_image_problems(boxed(short), 12.0)
    assert f"spans {size[along]:.1f} A along {'abc'[along]}" in problem
    assert "comes within 8.0 A of its own periodic image" in problem
    assert f"at least {size[along] + 12.0:.1f} A" in problem
    assert molecule_image_problems(boxed(short), 6.5) == []  # a shorter cut-off
    short[along] = size[along] - 10.0
    (problem,) = molecule_image_problems(boxed(short), 12.0)
    assert "longer than the box" in problem

    narrow = list(roomy)
    narrow[(along + 1) % 3] = 40.0  # fits as it lies, not when it turns
    assert molecule_image_problems(boxed(narrow), 12.0) == []  # not said to be free to turn
    free = np.ones(chain.n_atoms, dtype=bool)
    (problem,) = molecule_image_problems(boxed(narrow), 12.0, free)
    assert "fits as it lies" in problem and "when it turns" in problem

    # the box that solvation makes around the chain leaves it 2 x 6 A: said;
    # the water molecules, however many, are not
    wet = solvate(chain, padding=6.0, seed=1, registry=registry)
    problems = molecule_image_problems(wet, 12.5)
    assert problems and all("a molecule of" in text for text in problems)
    assert len(problems) <= 6 and not any("3 atoms" in text for text in problems)

    # chains that are bonded to their own image are endless on purpose
    endless = build_crystal(
        "cellulose_Ibeta", Supercell(3, 3, (True, True)), repeats=3, periodic_chain=True,
        registry=registry,
    )  # fmt: skip
    assert molecule_image_problems(endless, 12.0, np.ones(endless.n_atoms, dtype=bool)) == []
