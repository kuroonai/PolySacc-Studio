"""The recipes of the tutorials in docs/tutorials are valid and build."""

from __future__ import annotations

from pathlib import Path

import pytest

from polysacc.recipe import check, expand, load_recipe, preview, written_out
from polysacc.recipe.run import _registry

RECIPES = sorted((Path(__file__).resolve().parents[1] / "docs/tutorials/recipes").glob("*.yaml"))


def test_there_is_a_recipe_for_every_tutorial():
    pages = sorted(p.name[:2] for p in RECIPES[0].parents[1].glob("[0-9][0-9]_*.md"))
    assert pages == sorted(p.name[:2] for p in RECIPES) and len(RECIPES) == 16


@pytest.mark.parametrize("path", RECIPES, ids=lambda p: p.stem)
def test_tutorial_recipe_is_valid(path):
    recipe = load_recipe(path)
    # sizes in angstrom, named cross-sections and bundles are written out first, as a run does
    assert check(written_out(recipe, path.parent), _registry(recipe, path.parent)) == []
    assert recipe.output.startswith("out/")  # nothing is written next to the recipes


def test_the_slab_tutorial_builds_what_its_page_says():
    """Without the force field (its files are not part of the package)."""
    recipe = load_recipe(next(p for p in RECIPES if p.stem.startswith("04")))
    result = preview(recipe.model_copy(update={"forcefield": None, "export": ()}))
    system, report = result.system, result.report
    assert (system.n_atoms, system.n_residues) == (13723, 3033)
    assert [round(float(v), 2) for v in system.box.parameters[:3]] == [41.52, 47.73, 65.0]
    assert system.box.periodic == (True, True, True)
    assert report.substituents == 16 and report.counterions == {"sodium": 16}
    assert report.envelope_faces == [[1, 1, 0]]
    assert result.charge_density == pytest.approx(-0.8073, abs=1e-4)
    assert system.provenance["solvent"]["molecules"] == 2761
    assert result.formal_charge == 0 and result.warnings == []


def test_the_sweep_tutorial_stands_for_six_runs():
    recipe = load_recipe(next(p for p in RECIPES if p.stem.startswith("07")))
    assert len(expand(recipe)) == 6


def test_the_generated_polysaccharides_build_what_their_pages_say():
    """Tutorials 10 to 12, without the force field."""
    expected = {"10": (717, 34, 0), "11": (547, 32, 0), "12": (426, 24, 6)}
    for number, (atoms, residues, ions) in expected.items():
        recipe = load_recipe(next(p for p in RECIPES if p.stem.startswith(number)))
        result = preview(
            recipe.model_copy(update={"forcefield": None, "export": (), "solvate": None})
        )
        assert (result.system.n_atoms, result.system.n_residues) == (atoms, residues)
        placed = result.report.counterions if result.report else {}
        assert sum(placed.values()) == ions
        assert result.formal_charge == 0


def test_the_systems_of_components_build_what_their_pages_say():
    """Tutorials 13 and 14, without the force field."""
    recipe = load_recipe(next(p for p in RECIPES if p.stem.startswith("13")))
    result = preview(recipe.model_copy(update={"forcefield": None, "export": ()}))
    system = result.system
    assert (system.n_atoms, system.n_residues) == (21956, 3276)
    assert [round(float(v), 2) for v in system.box.parameters[:3]] == [51.9, 47.73, 109.92]
    lower, upper, chains = result.components
    assert lower["substituents"] == upper["substituents"] == 10 and chains["copies"] == 4
    assert system.provenance["solvent"]["molecules"] == 2584
    assert result.formal_charge == 0 and result.warnings == []

    recipe = load_recipe(next(p for p in RECIPES if p.stem.startswith("14")))
    result = preview(recipe.model_copy(update={"forcefield": None, "export": ()}))
    assert result.system.n_atoms == 34354 and result.components[0]["formal_charge"] == -48
    ions = result.system.provenance["ions"]
    assert (ions["cations"], ions["anions"], ions["salt_units"]) == (68, 20, 20)
    assert result.formal_charge == 0


def test_the_bundle_of_fibrils_builds_what_its_page_says():
    """Tutorial 16, without the force field."""
    recipe = load_recipe(next(p for p in RECIPES if p.stem.startswith("16")))
    result = preview(recipe.model_copy(update={"forcefield": None, "export": ()}))
    system = result.system
    assert (system.n_atoms, system.n_residues) == (79149, 17311)
    assert system.n_chains == 7 * 36 + 1  # the water is one more
    assert [round(float(v), 2) for v in system.box.parameters[:3]] == [148.72, 156.17, 31.14]
    assert [c["name"] for c in result.components] == [f"fibril_{n}" for n in range(1, 8)]
    assert system.provenance["solvent"]["molecules"] == 15799
    assert "smallest distance between two bodies: 4.67 A" in result.log
    assert result.formal_charge == 0 and result.warnings == []
