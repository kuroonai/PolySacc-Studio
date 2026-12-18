"""Tests of the graphical interface, run without a screen (Qt "offscreen").

Skipped when PySide6 is not installed (``pip install polysacc[gui]``).
"""

from __future__ import annotations

import hashlib
import os
import time
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PySide6")

from PySide6.QtWidgets import QApplication

from polysacc.cli import main
from polysacc.gui.panels import StepDialog, describe_step
from polysacc.gui.window import MainWindow
from polysacc.recipe import load_recipe, options, parse_recipe, save_recipe

REPO = Path(__file__).parent.parent
CHARMM36 = REPO / "reference/forcefields/charmm36/toppar"
needs_charmm36 = pytest.mark.skipif(not CHARMM36.is_dir(), reason="CHARMM36 files not present")

STEP = {"modification": "sulfate", "ds": 0.1, "positions": ["O6"], "location": "surface"}
SULFATED = {
    "name": "cnc",
    "seed": 7,
    "structure": {
        "type": "crystal",
        "crystal": "cellulose_Ibeta",
        "faces": [{"hkl": [1, 1, 0], "layers": 3}, {"hkl": [1, -1, 0], "layers": 3}],
        "dp": 4,
    },
    "functionalize": {"steps": [STEP], "counterions": {"ion": "sodium"}},
}
FULL = {
    "name": "bulk",
    "seed": 11,
    "definitions": ["my_definitions"],
    "structure": {
        "type": "crystal",
        "crystal": "cellulose_II",
        "supercell": {"na": 3, "nb": 2, "periodic": [True, False]},
        "repeats": 2,
        "periodic_chain": True,
        "padding": 8.0,
    },
    "functionalize": {
        "steps": [
            {"modification": "methyl", "count": 3, "pattern": "blockwise", "block_length": 2},
            {"modification": "acetyl", "sites": [[0, 2, "O2"], [1, 3, "O6"]]},
            {**STEP, "faces": [[1, 1, 0], [-1, -1, 0]], "chains": [0, 1], "end": "reducing",
             "min_exposure": 0.05},
        ],
        "counterions": {"ion": "potassium", "distance": 4.0},
        "min_distance": 1.8,
    },
    "solvate": {"padding": 9.0, "clearance": 2.6},
    "forcefield": {"id": "charmm36", "directory": "ff", "water": "spce",
                   "extra_files": ["mine.str"]},
    "export": [
        {"engine": "gromacs", "cutoff": 10.0},
        {"engine": "namd", "cutoff": 10.0, "allow_incomplete": True},
        {"engine": "lammps", "cutoff": 10.0},
    ],
    "structure_files": ["pdb", "gro"],
    "output": "out",
}  # fmt: skip


@pytest.fixture(scope="module")
def application():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def window(application):
    window = MainWindow()
    yield window
    window._modified = False
    window.close()


def _wait(window: MainWindow, application: QApplication, seconds: float = 120.0) -> None:
    stop = time.monotonic() + seconds
    while window.busy() and time.monotonic() < stop:
        application.processEvents()
        time.sleep(0.01)
    application.processEvents()
    assert not window.busy()


def _digests(directory: Path) -> dict[str, str]:
    return {
        path.relative_to(directory).as_posix(): hashlib.sha1(path.read_bytes()).hexdigest()
        for path in sorted(directory.rglob("*"))
        if path.is_file() and path.suffix != ".log"
    }


def test_new_form_is_a_valid_recipe(window):
    recipe = window.recipe()
    assert recipe.structure.type == "crystal" and recipe.structure.dp == 10
    assert recipe.functionalize is None and recipe.forcefield is None and not recipe.export
    assert "new recipe" in window.windowTitle() and "*" not in window.windowTitle()
    # the positions offered for a step are those of the crystal chosen
    assert window.modifications.positions == options()["crystals"]["cellulose_Ibeta"]["positions"]


@pytest.mark.parametrize("data", [SULFATED, FULL], ids=["sulfated", "full"])
def test_a_recipe_survives_the_form(window, data):
    """Loading a recipe and reading the form back gives the same recipe,
    including the keys the form has no widgets for."""
    recipe = parse_recipe(data)
    window.set_recipe(recipe)
    assert window.recipe() == recipe
    assert "*" not in window.windowTitle()


def test_editing_the_form_changes_the_recipe(window):
    window.set_recipe(parse_recipe(SULFATED))
    window.structure.dp.setValue(6)
    assert "*" in window.windowTitle()
    window.structure.by_cells.setChecked(True)
    window.structure.na.setValue(2)
    window.structure.nb.setValue(3)
    window.modifications.set_steps(
        [*window.modifications.steps, {"modification": "methyl", "count": 2}]
    )
    window.modifications.list.setCurrentRow(1)
    window.modifications._up()
    window.export.solvate.setChecked(True)
    window.seed.setValue(9)
    recipe = window.recipe()
    assert recipe.seed == 9 and recipe.structure.dp == 6 and recipe.structure.faces is None
    assert (recipe.structure.supercell.na, recipe.structure.supercell.nb) == (2, 3)
    assert [step.modification for step in recipe.functionalize.steps] == ["methyl", "sulfate"]
    assert recipe.solvate.padding == 12.0
    assert window.modifications.list.item(0).text() == "methyl: number of sites 2"
    window.modifications.list.setCurrentRow(0)
    window.modifications._remove()
    assert len(window.recipe().functionalize.steps) == 1

    # engines that do not fit the force field cannot be chosen
    from polysacc.gui.panels import _select

    _select(window.export.forcefield, "charmm36")
    assert not window.export.engines["amber"].isEnabled()
    assert window.export.engines["charmm"].isEnabled()
    window.export.engines["gromacs"].setChecked(True)
    window.export.custom_cutoff.setChecked(True)
    window.export.cutoff.setValue(10.0)
    recipe = window.recipe()
    assert [(e.engine, e.cutoff) for e in recipe.export] == [("gromacs", 10.0)]
    _select(window.export.forcefield, "glycam06")
    assert not window.export.engines["charmm"].isEnabled()
    assert window.export.water_directory.isEnabled()

    window.new_recipe()
    assert window.recipe().functionalize is None and window.recipe().seed == 0


def test_step_dialog(application):
    choices = options()
    dialog = StepDialog(choices, ["O2", "O3", "O6"], STEP)
    assert dialog.step() == {
        **STEP, "faces": None, "chains": None, "residue_numbers": None, "end": None,
        "pattern": "random", "block_length": 4,
    }  # fmt: skip
    assert describe_step(dialog.step()) == "sulfate: degree of substitution 0.1, at O6, surface"
    dialog.positions["O2"].setChecked(True)
    dialog.faces.setText("1 1 0; -1 -1 0")
    dialog.chains.setText("0 2")
    step = dialog.step()
    assert step["positions"] == ["O2", "O6"] and step["faces"] == [[1, 1, 0], [-1, -1, 0]]
    assert step["chains"] == [0, 2]
    dialog.faces.setText("1 1")
    with pytest.raises(ValueError, match="three whole numbers"):
        dialog.step()

    dialog = StepDialog(choices, ["O2", "O3", "O6"])
    dialog.amount.setCurrentIndex(3)
    dialog.sites.setText("0 3 O6; 1 2 O2")
    assert dialog.step()["sites"] == [[0, 3, "O6"], [1, 2, "O2"]]
    assert not dialog.value.isEnabled()
    dialog.sites.setText("0 3")
    with pytest.raises(ValueError, match="chain residue position"):
        dialog.step()
    parse_recipe({**SULFATED, "functionalize": {"steps": [StepDialog(choices, [], STEP).step()]}})


def test_open_and_save(window, tmp_path):
    save_recipe(parse_recipe(FULL), tmp_path / "full.yaml")
    assert window.open_recipe(tmp_path / "full.yaml")
    assert "full.yaml" in window.windowTitle()
    window.seed.setValue(12)
    assert window.save_recipe(tmp_path / "copy.yaml")
    assert load_recipe(tmp_path / "copy.yaml") == parse_recipe({**FULL, "seed": 12})
    assert window.path == tmp_path / "copy.yaml" and "*" not in window.windowTitle()

    assert not window.open_recipe(tmp_path / "missing.yaml")
    assert "cannot read" in window.log.toPlainText()
    window.name.setText("two words")
    assert not window.save_recipe(tmp_path / "bad.yaml")
    assert "name" in window.error and not (tmp_path / "bad.yaml").exists()


def test_export_from_the_form_equals_the_command_line(window, application, tmp_path):
    window.set_recipe(parse_recipe(SULFATED))
    window.output.set_text(str(tmp_path / "gui"))
    assert window.start(dry_run=True)
    _wait(window, application)
    assert window.result.dry_run and "would write" in window.log.toPlainText()
    assert not (tmp_path / "gui").exists()

    assert window.start(dry_run=False)
    assert not window.export_button.isEnabled() and not window.start(dry_run=False)
    _wait(window, application)
    assert window.error is None and window.export_button.isEnabled()
    assert "degree of substitution" in window.log.toPlainText()
    assert "Written to" in window.statusBar().currentMessage()

    # the recipe the window saves, run by the command line, gives the same files
    assert window.save_recipe(tmp_path / "recipe.yaml")
    assert main(["run", str(tmp_path / "recipe.yaml"), "-o", str(tmp_path / "cli")]) == 0
    assert _digests(tmp_path / "gui") == _digests(tmp_path / "cli")
    assert set(_digests(tmp_path / "gui")) == {"cnc.pdb", "cnc_functionalization.json"}


def test_errors_are_shown_not_raised(window, application, tmp_path, monkeypatch):
    monkeypatch.delenv("POLYSACC_FF_CHARMM36", raising=False)
    window.set_recipe(
        parse_recipe(
            {**SULFATED, "forcefield": {"id": "charmm36"}, "export": [{"engine": "gromacs"}]}
        )
    )
    window.output.set_text(str(tmp_path))
    assert window.start(dry_run=False)
    _wait(window, application)
    assert window.result is None and "not part of this package" in window.error
    assert window.log.toPlainText().startswith("error:")
    window.structure.faces.setRowCount(0)
    assert not window.start(dry_run=True)  # refused before a run is started
    assert "the form: the recipe is not valid" in window.error


@needs_charmm36
def test_full_export_from_the_form(window, application, tmp_path):
    from polysacc.gui.panels import _select

    window.set_recipe(parse_recipe(SULFATED))
    window.output.set_text(str(tmp_path))
    _select(window.export.forcefield, "charmm36")
    window.export.directory.set_text(str(CHARMM36))
    window.export.engines["gromacs"].setChecked(True)
    window.export.engines["charmm"].setChecked(True)
    assert window.start(dry_run=False)
    _wait(window, application)
    assert window.error is None and window.result.topology.complete
    assert (tmp_path / "gromacs/cnc.top").is_file() and (tmp_path / "charmm/cnc.psf").is_file()
    assert "complete: every atom has a type" in window.log.toPlainText()


def test_studio_command_without_the_optional_packages(monkeypatch, capsys):
    import builtins

    real = builtins.__import__

    def refuse(name, *args, **kwargs):
        if name.startswith("PySide6"):
            raise ImportError(name)
        return real(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", refuse)
    assert main(["studio"]) == 2
    assert "pip install polysacc[gui]" in capsys.readouterr().err
