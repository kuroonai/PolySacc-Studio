"""Tests of the graphical interface, run without a screen (Qt "offscreen").

Skipped when PySide6 is not installed (``pip install polysacc[gui]``).
"""

from __future__ import annotations

import hashlib
import os
import time
from pathlib import Path

import numpy as np
import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PySide6")

from PySide6.QtWidgets import QApplication

from polysacc.cli import main
from polysacc.gui.panels import StepDialog, describe_step
from polysacc.gui.window import MainWindow
from polysacc.recipe import load_recipe, options, parse_recipe, save_recipe, written_out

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


def _settle(window: MainWindow, application: QApplication, seconds: float = 120.0) -> None:
    """Wait until the live display has caught up with the form."""
    stop = time.monotonic() + seconds
    while window.previewing() and time.monotonic() < stop:
        application.processEvents()
        time.sleep(0.01)
    application.processEvents()
    assert not window.previewing()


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
    dialog.amount.setCurrentIndex(dialog.amount.findData("sites"))
    dialog.sites.setText("0 3 O6; 1 2 O2")
    assert dialog.step()["sites"] == [[0, 3, "O6"], [1, 2, "O2"]]
    assert not dialog.value.isEnabled()
    dialog.sites.setText("0 3")
    with pytest.raises(ValueError, match="chain residue position"):
        dialog.step()
    parse_recipe({**SULFATED, "functionalize": {"steps": [StepDialog(choices, [], STEP).step()]}})

    # a surface degree of substitution goes to the surface
    dialog = StepDialog(choices, ["O2", "O3", "O6"])
    dialog.amount.setCurrentIndex(dialog.amount.findData("surface_ds"))
    dialog.value.setValue(0.15)
    step = dialog.step()
    assert step["surface_ds"] == 0.15 and step["location"] == "surface" and "ds" not in step
    assert describe_step(step).endswith("surface degree of substitution 0.15, surface")
    assert StepDialog(choices, ["O6"], step).step() == step
    # with crystal faces named, a note says what the value is counted over
    assert dialog.faces_note.isHidden()
    dialog.faces.setText("1 1 0")
    assert not dialog.faces_note.isHidden() and "those faces only" in dialog.faces_note.text()
    dialog.amount.setCurrentIndex(dialog.amount.findData("ds"))
    assert dialog.faces_note.isHidden()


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


def test_a_project_is_saved_and_opened_again_at_the_next_start(window, application, tmp_path):
    """File > Save project writes a recipe file; a window started later without
    a file opens the project worked on last, unless the settings say not to."""
    assert window.actions_by_name["save"].text() == "&Save project"
    assert window.actions_by_name["open"].text() == "&Open project..."
    assert not window.reopen_last()  # nothing was worked on yet
    window.set_recipe(parse_recipe(FULL))
    window.seed.setValue(7)
    assert window.save_recipe(tmp_path / "project.yaml")
    later = MainWindow()
    try:
        assert later.reopen_last()
        assert later.path == (tmp_path / "project.yaml").resolve()
        assert later.recipe() == parse_recipe({**FULL, "seed": 7})
        assert "project.yaml" in later.windowTitle() and "*" not in later.windowTitle()
        # the settings dialog has the switch, and without it nothing is opened
        from polysacc.gui.settings import SettingsDialog

        dialog = SettingsDialog(later._options, later.settings, later)
        assert dialog.reopen_last.isChecked()
        dialog.reopen_last.setChecked(False)
        assert dialog.settings().reopen_last is False
        later.settings = dialog.settings()
        assert not later.reopen_last()
        # a project whose file is gone is not opened either
        later.settings.reopen_last = True
        (tmp_path / "project.yaml").unlink()
        assert not later.reopen_last()
    finally:
        later._modified = False
        later.close()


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


# ----------------------------------------------------------------- live display
def test_live_display_follows_the_form(window, application, tmp_path):
    _settle(window, application)
    assert window.status.state.text() == "up to date"
    assert window.status.summary["degree_of_substitution"] == 0.0
    assert window.status.values["ds"].text() == "0 (no groups added)"
    assert window.status.values["topology"].text() == "not assigned"

    window.set_recipe(parse_recipe(SULFATED))
    assert window.status.state.text() == "updating..."
    _settle(window, application)
    summary = window.status.summary
    assert (summary["atoms"], summary["residues"], summary["chains"]) == (799, 40, 10)
    assert summary["substituents"] == 4 and summary["formal_charge"] == 0
    assert summary["counterions"] == {"sodium": 4} and summary["net_charge"] is None
    assert window.status.values["size"].text() == "799 atoms, 40 residues, 10 chains"
    assert window.status.values["ds"].text() == "0.1111 (4 groups; O6 0.111)"
    assert window.status.values["surface"].text() == (
        "degree of substitution 0.1176 over 34 surface residues; sulfate 633 mmol/kg, "
        "S 2.03 wt%; -0.136 e/nm2 of accessible area (-0.227 e/nm2 of outer shape)"
    )
    assert window.status.values["charge"].text() == "formal +0 (with 4 sodium)"
    assert window.status.warnings.toPlainText() == "none"
    assert not list(tmp_path.iterdir())  # nothing is written by the live display

    # the display shows the numbers of the files that are then written
    window.output.set_text(str(tmp_path))
    _settle(window, application)
    assert window.start(dry_run=False)
    _wait(window, application)
    assert window.result.summary() == summary

    # without counterions the charge shows at once
    from polysacc.gui.panels import _select

    _select(window.modifications.counterion, None)
    _settle(window, application)
    assert window.status.values["charge"].text() == "formal -4"
    # several quick changes end with the numbers of the last one
    for dp in (5, 6, 7, 8):
        window.structure.dp.setValue(dp)
        application.processEvents()
    _settle(window, application)
    assert window.status.summary["residues"] == 9 * 8


def test_live_display_says_what_cannot_be_built(window, application, monkeypatch):
    monkeypatch.delenv("POLYSACC_FF_CHARMM36", raising=False)
    window.set_recipe(parse_recipe(SULFATED))
    _settle(window, application)
    window.structure.faces.setRowCount(0)
    window.structure.changed.emit()
    _settle(window, application)
    assert window.status.state.text().startswith("cannot be built: the form: the recipe is not")
    assert window.status.summary["atoms"] == 799  # the old numbers stay

    window.set_recipe(parse_recipe({**SULFATED, "forcefield": {"id": "charmm36"}}))
    _settle(window, application)
    assert window.status.state.text() == "up to date"
    assert window.status.values["topology"].text() == "not assigned"
    assert "the force field was not assigned" in window.status.warnings.toPlainText()

    # a request that cannot be met is a warning before anything is exported
    steps = [{"modification": "methyl", "ds": 5.0}]
    window.set_recipe(parse_recipe({**SULFATED, "functionalize": {"steps": steps}}))
    _settle(window, application)
    assert "requested groups were placed" in window.status.warnings.toPlainText()


def test_live_display_can_be_switched_off(window, application):
    _settle(window, application)
    window.status.live.setChecked(False)
    window.structure.dp.setValue(3)
    _settle(window, application)
    assert window.status.state.text() == "changed; not updated"
    assert window.status.summary["residues"] != 3 * window.status.summary["chains"]
    window.status.button.click()
    _settle(window, application)
    assert window.status.state.text() == "up to date"
    assert window.status.summary["residues"] == 3 * window.status.summary["chains"]


@needs_charmm36
def test_live_display_with_a_force_field(window, application):
    data = {**SULFATED, "forcefield": {"id": "charmm36", "directory": str(CHARMM36)}}
    window.set_recipe(parse_recipe(data))
    _settle(window, application)
    assert window.status.values["topology"].text() == (
        "charmm36: complete, every term has parameters"
    )
    assert window.status.values["charge"].text() == (
        "formal +0, sum of partial charges +0.0000 (with 4 sodium)"
    )
    from polysacc.gui.panels import _select

    _select(window.modifications.counterion, None)
    _settle(window, application)
    assert "sum of partial charges -4.0000" in window.status.values["charge"].text()
    assert "net charge of -4.0000" in window.status.warnings.toPlainText()


# ---------------------------------------------------------------------- 3D view
def _scene(data=None):
    from polysacc.recipe import preview

    return preview(parse_recipe(data or SULFATED)).scene


def test_scene_answers_what_a_viewer_asks():
    import numpy as np

    scene = _scene()
    assert scene.n_atoms == 799 and set(scene.res_kind) == {"polymer", "ion"}
    sulfur = int(np.nonzero((scene.group == "sulfate") & (scene.elements == "S"))[0][0])
    info = scene.atom_info(sulfur)
    assert info["name"] == "S6" and info["group"] == "sulfate" and info["position"] == "O6"
    assert info["residue_kind"] == "polymer" and info["type"] is None and info["charge"] is None
    assert info["modifications"] == {"O6": "sulfate"} and len(info["bonded_to"]) == 4
    chain, number, position = scene.site_of(sulfur)
    assert position == "O6" and (chain, number, "O6") in {tuple(site) for site in _report_sites()}
    # a ring carbon belongs to no site; a free hydroxyl hydrogen does
    carbon = int(np.nonzero(scene.names == "C1")[0][0])
    assert scene.site_of(carbon) is None
    hydroxyl = int(np.nonzero(scene.names == "HO2")[0][0])
    assert scene.site_of(hydroxyl)[2] == "O2"

    assert set(scene.faces) == {(1, 1, 0), (-1, -1, 0), (1, -1, 0), (-1, 1, 0)}
    face = scene.nearest_face(sulfur)
    on_face = scene.atoms_of_face(face)
    assert sulfur in on_face and 0 < len(on_face) < scene.n_atoms / 2
    ion = int(np.nonzero(scene.res_kind[scene.resindex] == "ion")[0][0])
    assert scene.nearest_face(ion) is None and scene.atom_info(ion)["bonded_to"] == []
    assert len(scene.atoms_of_residue(sulfur)) == info["residue_atoms"]
    assert len(scene.atoms_of_chain(sulfur)) > len(scene.atoms_of_residue(sulfur))

    oxygen = scene.neighbors(sulfur)[0]
    kind, value = scene.measure([sulfur, oxygen])
    assert kind == "distance" and 1.3 < value < 1.8
    assert scene.measure([oxygen, sulfur, scene.neighbors(sulfur)[1]])[0] == "angle"
    assert scene.measure([0, 1, 2, 3])[0] == "torsion" and scene.measure([0]) is None


def _report_sites():
    from polysacc.recipe import preview

    return preview(parse_recipe(SULFATED)).report.steps[0].sites


@needs_charmm36
def test_scene_has_types_and_charges_with_a_force_field():
    import numpy as np

    data = {**SULFATED, "forcefield": {"id": "charmm36", "directory": str(CHARMM36)}}
    scene = _scene(data)
    sulfur = int(np.nonzero((scene.group == "sulfate") & (scene.elements == "S"))[0][0])
    info = scene.atom_info(sulfur)
    assert info["type"] == "SC" and info["charge"] == 1.33 and info["residue_charge"] == -1.0
    from polysacc.gui.view import describe_atom

    text = describe_atom(info)
    assert "Atom type SC, partial charge +1.3300 e (residue -1.0000 e)" in text
    assert "Part of a sulfate group at O6" in text


def test_renderer_draws_and_picks():
    """Drawn off-screen by VTK; skipped where it cannot render without a display."""
    import numpy as np
    import pyvista as pv

    from polysacc.gui.view import Renderer

    scene = _scene()
    try:
        plotter = pv.Plotter(off_screen=True, window_size=(600, 500))
        renderer = Renderer(plotter)
        renderer.set_scene(scene)
        image = plotter.screenshot(return_img=True)
    except Exception as error:  # no OpenGL on this machine
        pytest.skip(f"off-screen rendering is not available: {error}")
    assert image.shape[:2] == (500, 600) and image.std() > 5  # something was drawn
    assert len(renderer.visible) == scene.n_atoms and not renderer.simplified

    # the atom found at a window position is drawn there and nothing visible is nearer
    for atom in (0, 150, 400, 798):
        (x, y), depth = (
            renderer.project(scene.xyz[[atom]])[0][0],
            renderer.project(scene.xyz[[atom]])[1][0],
        )
        picked = renderer.pick(x, y)
        pixels, depths = renderer.project(scene.xyz[[picked]])
        assert np.hypot(*(pixels[0] - (x, y))) <= 8.0 and depths[0] <= depth + 1e-9
    assert renderer.pick(2, 2) is None  # a corner of the window: nothing there

    renderer.hydrogens = False
    renderer.redraw()
    assert len(renderer.visible) == int((scene.elements != "H").sum())
    hydrogen = int(np.nonzero(scene.elements == "H")[0][0])
    x, y = renderer.project(scene.xyz[[hydrogen]])[0][0]
    assert renderer.pick(x, y) != hydrogen  # hidden atoms cannot be picked
    for colouring in ("Chain", "Modification", "Partial charge", "Element"):
        renderer.colouring = colouring
        colours = renderer.colours()
        assert colours.shape == (scene.n_atoms, 3) and colours.dtype == np.uint8
    renderer.colouring = "Modification"
    assert "sulfate" in renderer.legend()
    assert len(np.unique(renderer.colours(), axis=0)) == 2
    for style in ("Sticks", "Lines", "Spheres"):
        renderer.style = style
        renderer.redraw()
    renderer.highlight(scene.atoms_of_face((1, 1, 0)), [0, 1, 2])
    assert plotter.screenshot(return_img=True).std() > 5
    plotter.close()


def test_picking_in_the_window_fills_a_modification_step(window, application):
    import numpy as np

    if window.view is None:
        pytest.skip("PyVista is not installed")
    window.set_recipe(parse_recipe(SULFATED))
    _settle(window, application)
    view, scene = window.view, window.view.scene
    assert scene is not None and scene.n_atoms == 799
    hydroxyl = int(np.nonzero(scene.names == "HO2")[0][0])
    site = list(scene.site_of(hydroxyl))

    view.select(hydroxyl)  # mode: Atom
    assert "Atom HO2 (H)" in view.info.toPlainText()
    assert "Hydroxyl position O2" in view.info.toPlainText()
    assert view.scope() == {"sites": [site]} and view.use_button.isEnabled()
    # a picked site becomes a new exact-sites step; a second one joins it
    window.modifications.add_from_selection(view.scope(), ask=False)
    other = int(np.nonzero(scene.names == "HO3")[0][5])
    view.select(other)
    view.use_button.click()
    steps = window.recipe().functionalize.steps
    assert len(steps) == 2 and steps[1].sites == (tuple(site), scene.site_of(other))

    carbon = int(np.nonzero(scene.names == "C1")[0][0])
    view.select(carbon)
    assert view.scope() == {} and not view.use_button.isEnabled()

    view.mode.setCurrentText("Residue")
    view.select(carbon)
    info = scene.atom_info(carbon)
    assert view.scope() == {
        "chains": [info["chain_index"]], "residue_numbers": [info["residue_number"]],
    }  # fmt: skip
    assert len(view.selection["atoms"]) == info["residue_atoms"]
    view.mode.setCurrentText("Chain")
    assert view.selection == {}  # changing the mode clears the selection
    view.select(carbon)
    assert view.scope() == {"chains": [info["chain_index"]]}

    view.mode.setCurrentText("Crystal face")
    sulfur = int(np.nonzero(scene.elements == "S")[0][0])
    view.select(sulfur)
    face = scene.nearest_face(sulfur)
    assert view.scope() == {"faces": [list(face)]}
    assert f"Crystal face ({face[0]} {face[1]} {face[2]}) selected" in view.info.toPlainText()
    window.modifications.list.setCurrentRow(0)
    window.modifications.add_from_selection(view.scope(), ask=False)
    step = window.recipe().functionalize.steps[-1]
    assert step.faces == (face,) and step.fraction == 1.0

    view.mode.setCurrentText("Measure")
    oxygen = scene.neighbors(sulfur)[0]
    view.select(sulfur)
    assert "Click another atom" in view.info.toPlainText()
    view.select(oxygen)
    assert "Distance: 1." in view.info.toPlainText() and view.scope() == {}
    view.select(scene.neighbors(sulfur)[1])
    assert "Angle:" in view.info.toPlainText()
    view.clear_button.click()
    assert view.measured == [] and view.info.toPlainText() == ""

    # a click in the view selects the atom drawn there; a drag turns and selects nothing
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtTest import QTest

    view.mode.setCurrentText("Atom")
    window.show()
    application.processEvents()
    assert min(view.renderer.size()) > 50
    pixels, depth = view.renderer.project(scene.xyz)
    front = int(np.argmin(depth))
    height = view.renderer.size()[1]
    spot = QPoint(round(pixels[front][0]), round(height - pixels[front][1]))
    QTest.mouseClick(view.plotter, Qt.MouseButton.LeftButton, pos=spot)
    assert view.selection["atom"] == front
    assert f"number {front + 1}" in view.info.toPlainText()
    view.clear()
    QTest.mousePress(view.plotter, Qt.MouseButton.LeftButton, pos=spot)
    QTest.mouseRelease(view.plotter, Qt.MouseButton.LeftButton, pos=spot + QPoint(40, 25))
    assert view.selection == {}

    # display controls redraw without losing the structure
    view.style_box.setCurrentText("Sticks")
    view.colour_box.setCurrentText("Modification")
    view.hydrogens.setChecked(False)
    assert "sulfate" in view.legend.text()
    assert len(view.renderer.visible) == int((scene.elements != "H").sum())
    # the view follows the form
    window.structure.dp.setValue(5)
    _settle(window, application)
    assert window.view.scene.n_atoms != 799


def test_studio_command_without_the_optional_packages(monkeypatch, capsys):
    import builtins

    real = builtins.__import__

    def refuse(name, *args, **kwargs):
        if name.startswith("PySide6"):
            # what Python raises for a package that is not installed
            raise ModuleNotFoundError(f"No module named {name!r}", name=name)
        return real(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", refuse)
    assert main(["studio"]) == 2
    assert "pip install polysacc[gui]" in capsys.readouterr().err


def test_described_crystal_faces_reach_the_form_the_view_and_the_listing(window, capsys):
    """The faces a crystal definition describes are the ones a new form starts
    from, the ones the "add faces" button offers, and what the view says about
    a picked face."""
    from polysacc.recipe import preview

    structure = window.recipe().structure
    assert structure.crystal == "cellulose_Ibeta"
    assert [face.hkl for face in structure.faces] == [(1, 1, 0), (1, -1, 0)]
    offered = [action.text() for action in window.structure.face_menu.actions() if action.text()]
    assert offered[:4] == [
        "(1 1 0)  hydrophilic",
        "(1 -1 0)  hydrophilic",
        "(1 0 0)  hydrophobic",
        "(0 1 0)  hydrophilic",
    ]
    window.structure.face_menu.actions()[2].trigger()
    assert [face.hkl for face in window.recipe().structure.faces][-1] == (1, 0, 0)
    # a crystal without described faces offers only the free choice
    data = window.recipe_data()
    data["structure"]["crystal"] = "cellulose_II"
    window.set_recipe(parse_recipe(data))
    assert len([a for a in window.structure.face_menu.actions() if a.text()]) == 1

    scene = preview(window.recipe()).scene
    assert scene.face_notes == {}
    scene = preview(parse_recipe(SULFATED)).scene
    assert set(scene.faces) == set(scene.face_notes)
    assert scene.face_notes[(-1, -1, 0)].startswith("hydrophilic")

    assert main(["list", "crystal faces"]) == 0
    assert "cellulose_Ibeta (1 0 0): hydrophobic" in capsys.readouterr().out


def test_menus_toolbar_and_pages(window, application):
    menus = [action.text().replace("&", "") for action in window.menuBar().actions()]
    assert menus == ["File", "Edit", "View", "Build", "Tools", "Help"]
    assert [window.pages.tabText(i) for i in range(4)] == [
        "1  Project", "2  Structure", "3  Modifications", "4  Force field and files",
    ]  # fmt: skip
    assert len([a for a in window.toolbar.actions() if not a.isSeparator()]) == 7
    actions = window.actions_by_name
    actions["page3"].trigger()
    assert window.pages.currentIndex() == 3
    actions["show_log"].trigger()
    assert window.tabs.currentWidget() is window.log
    actions["installation"].trigger()
    assert "force fields:" in window.log.toPlainText() and "numpy" in window.log.toPlainText()
    actions["catalog"].trigger()
    assert "crystal faces:" in window.log.toPlainText()
    assert window.document("GUI.md") is not None and window.document("nothing.md") is None
    actions["folder"].trigger()
    assert window.statusBar().currentMessage() == "Nothing has been written yet"
    # the Build menu does what the buttons do
    actions["check"].trigger()
    _wait(window, application)
    assert window.result is not None and window.result.dry_run
    if window.view is not None:
        view = next(a for a in window.menuBar().actions() if a.text() == "&View").menu()
        style = next(a for a in view.actions() if a.text() == "&Style").menu()
        style.actions()[2].trigger()
        assert window.view.style_box.currentIndex() == 2
        window.view.style_box.setCurrentIndex(1)
        assert style.actions()[1].isChecked()


def test_the_wheel_scrolls_the_page_not_the_boxes(window, application):
    """Turning the wheel over a box that was not clicked leaves its value alone."""
    from PySide6.QtCore import QPoint, QPointF, Qt
    from PySide6.QtGui import QWheelEvent

    window.show()
    window.pages.setCurrentIndex(1)
    application.processEvents()
    box = window.structure.crystal
    box.clearFocus()
    before = box.currentIndex()

    def turn(widget):
        centre = QPointF(widget.rect().center())
        event = QWheelEvent(
            centre, QPointF(widget.mapToGlobal(centre.toPoint())), QPoint(0, 0), QPoint(0, 120),
            Qt.MouseButton.NoButton, Qt.KeyboardModifier.NoModifier,
            Qt.ScrollPhase.NoScrollPhase, False,
        )  # fmt: skip
        application.sendEvent(widget, event)

    turn(box)
    assert box.currentIndex() == before and not box.hasFocus()
    spin = window.structure.dp
    value = spin.value()
    turn(spin)
    assert spin.value() == value
    # after a click the box listens to the wheel
    box.setFocus()
    application.processEvents()
    if box.hasFocus():  # focus needs an active window, which some test displays lack
        turn(box)
        assert box.currentIndex() != before
    window.hide()


def test_settings_dialog_and_recent_files(window, application, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QDialog

    from polysacc.gui.settings import SettingsDialog
    from polysacc.recipe import load_settings

    monkeypatch.delenv("POLYSACC_FF_CHARMM36", raising=False)
    window._apply_settings()
    # a force field without files says so, and where to set them
    from polysacc.gui.panels import _select

    _select(window.export.forcefield, "charmm36")
    assert not window.export.located()
    assert "Tools > Settings" in window.export.location_note.text()
    assert "Settings" in window.statusBar().currentMessage()

    dialog = SettingsDialog(window._options, window.settings, window)
    assert set(dialog.directories) == set(window._options["forcefields"])
    assert set(dialog.programs) == {"amber", "charmm", "gromacs", "lammps", "namd"}
    dialog.directories["charmm36"].set_text(str(tmp_path))
    dialog.programs["gromacs"].edit.setText("no_such_program_at_all")
    assert "cannot be found" in dialog.programs["gromacs"].note.text()
    dialog.tabs.setCurrentWidget(dialog.report)
    assert str(tmp_path) in dialog.report.toPlainText()
    monkeypatch.setattr(dialog, "exec", lambda: QDialog.DialogCode.Accepted)
    assert window.open_settings(dialog)
    stored = load_settings()
    assert stored.directory("charmm36") == tmp_path
    assert stored.engines == {"gromacs": "no_such_program_at_all"}
    assert window.export.located()
    assert str(tmp_path) in window.export.location_note.text()
    assert str(tmp_path) in window.export.directory.edit.placeholderText()
    # the recipe itself still names no directory
    assert window.recipe().forcefield.directory is None
    _settle(window, application)

    path = tmp_path / "one.yaml"
    assert window.save_recipe(path)
    assert load_settings().recent == [str(path.resolve())]
    assert [a.text() for a in window.recent_menu.actions()] == [str(path.resolve())]
    window.new_recipe()
    window.recent_menu.actions()[0].trigger()
    assert window.path == path


def test_simulation_programs_run_from_the_window(window, application, tmp_path):
    """Build > Run the minimization starts the programs of the settings on the
    exported files and shows what they print."""
    from test_recipe import _exported

    output, program = _exported(tmp_path)
    assert not window.run_engines()
    assert "nothing has been exported yet" in window.log.toPlainText()
    window.output.set_text(str(output))
    assert window.export_directory() == output
    assert not window.run_engines()
    assert "Set the programs in Tools > Settings" in window.log.toPlainText()

    window.settings.engines = {"gromacs": program, "lammps": program + " fail"}
    assert window.actions_by_name["minimize_all"].isEnabled()
    assert not window.actions_by_name["stop"].isEnabled()
    assert window.run_engines(["gromacs"])
    assert window.busy() and window.actions_by_name["stop"].isEnabled()
    _wait(window, application)
    application.processEvents()
    text = window.log.toPlainText()
    assert "started with mdrun -deffnm em" in text and "ended without an error" in text
    assert [r.ok for r in window.engine_runs] == [True]
    assert "without an error in 1 program" in window.statusBar().currentMessage()
    assert not window.actions_by_name["stop"].isEnabled()

    window.actions_by_name["minimize_all"].trigger()
    _wait(window, application)
    application.processEvents()
    assert [(r.engine, r.ok) for r in window.engine_runs] == [("gromacs", True), ("lammps", False)]
    assert "Not done in lammps" in window.statusBar().currentMessage()

    window.settings.engines["lammps"] = program + " wait"
    assert window.run_engines(["lammps"])
    window.stop_engines()
    _wait(window, application)
    application.processEvents()
    assert window.engine_runs[0].stopped and "stopped on request" in window.log.toPlainText()


def test_slab_orientation_and_water_density_in_the_form(window):
    structure = window.structure
    structure.by_slab.setChecked(True)
    structure.slab_face.set_face([1, -1, 0])
    structure.slab_width.setValue(3)
    structure.slab_layers.setValue(5)
    recipe = window.recipe()
    assert recipe.structure.slab.hkl == (1, -1, 0)
    assert (recipe.structure.slab.width, recipe.structure.slab.layers) == (3, 5)
    assert recipe.structure.up is None and not structure.turn.isEnabled()

    structure.by_faces.setChecked(True)
    assert structure.turn.isEnabled() and not structure.up.isEnabled()
    structure.turn.setChecked(True)
    structure.up.set_face([-1, -1, 0])
    recipe = window.recipe()
    assert recipe.structure.slab is None and recipe.structure.up == (-1, -1, 0)

    window.export.solvate.setChecked(True)
    window.export.solvent_density.setValue(0.95)
    assert window.recipe().solvate.density == 0.95

    data = {
        "name": "slab",
        "structure": {"type": "crystal", "crystal": "cellulose_Ibeta", "repeats": 2,
                      "slab": {"hkl": [1, 0, 0], "width": 2, "layers": 2},
                      "periodic_chain": True},
        "solvate": {"padding": 8.0, "density": 1.05},
    }  # fmt: skip
    recipe = parse_recipe(data)
    window.set_recipe(recipe)
    assert window.recipe() == recipe
    assert structure.by_slab.isChecked() and structure.slab_face.face() == [1, 0, 0]
    assert window.export.solvent_density.value() == 1.05


def test_form_and_summary_fold_away(window, application):
    window.show()
    application.processEvents()
    actions = window.actions_by_name
    assert window.form.isVisible() and window.status.isVisible()
    window.form_toggle.click()
    assert window.form.isHidden() and "Show the form" in window.form_toggle.toolTip()
    actions["toggle_form"].trigger()
    assert window.form.isVisible()
    window.summary_toggle.click()
    assert window.status.isHidden()
    actions["toggle_summary"].trigger()
    assert window.status.isVisible()
    # the largest view hides both, and gives back what was there before
    window.set_summary_visible(False)
    actions["maximize_view"].trigger()
    assert window.form.isHidden() and window.status.isHidden()
    actions["maximize_view"].trigger()
    assert window.form.isVisible() and window.status.isHidden()
    # the names of the pages stay in sight above a large view, and bring the form back
    assert window.page_bar.isHidden()
    window.set_summary_visible(True)
    actions["maximize_view"].trigger()
    assert window.form.isHidden() and window.page_bar.isVisible()
    assert [window.page_bar.tabText(i) for i in range(window.page_bar.count())] == [
        window.pages.tabText(i) for i in range(window.pages.count())
    ]
    window.page_bar.tabBarClicked.emit(2)
    assert window.form.isVisible() and window.status.isVisible() and window.page_bar.isHidden()
    assert window.pages.currentIndex() == 2 and window.page_bar.currentIndex() == 2
    window.hide()


def test_view_furniture():
    """Axes, ruler, projection and the views along the box directions."""
    import numpy as np
    import pyvista as pv

    from polysacc.gui.view import Renderer

    scene = _scene()
    try:
        plotter = pv.Plotter(off_screen=True, window_size=(400, 300))
        renderer = Renderer(plotter)
        renderer.set_scene(scene)
        plain = plotter.screenshot(return_img=True)
    except Exception as error:  # no OpenGL on this machine
        pytest.skip(f"off-screen rendering is not available: {error}")
    assert plotter.camera.parallel_projection  # lengths compare across the view
    renderer.perspective = True
    renderer.redraw()
    assert not plotter.camera.parallel_projection
    renderer.perspective = False
    renderer.scale = True
    renderer.redraw()
    ruled = plotter.screenshot(return_img=True)
    assert (ruled != plain).any()
    renderer.scale = False
    renderer.redraw()
    for axis, index in (("x", 0), ("y", 1), ("z", 2)):
        renderer.look_along(axis)
        direction = np.array(plotter.camera.focal_point) - np.array(plotter.camera.position)
        direction /= np.linalg.norm(direction)
        assert abs(direction[index]) == pytest.approx(1.0, abs=1e-6)
        # z stays upright on the screen unless the view is along z
        up = np.array(plotter.camera.up)
        assert abs(up[2]) == pytest.approx(0.0 if axis == "z" else 1.0, abs=1e-6)
    plotter.close()


def test_the_area_of_the_surface_charge_density_in_the_form(window, application):
    window.set_recipe(parse_recipe(SULFATED))
    assert window.modifications.charge_area.currentData() == "accessible"
    window.modifications.charge_area.setCurrentIndex(1)
    recipe = window.recipe()
    assert recipe.functionalize.charge_area == "outer"
    _settle(window, application)
    shown = window.status.values["surface"].text()
    assert "of outer shape (" in shown and shown.endswith("of accessible area)")
    window.set_recipe(recipe)
    assert window.recipe() == recipe and window.modifications.charge_area.currentIndex() == 1


def test_cell_solvent_region_and_packer_in_the_form(window, application):
    recipe = parse_recipe({
        "structure": {"type": "crystal", "crystal": "cellulose_Ibeta",
                      "slab": {"hkl": [1, 1, 0], "width": 3, "layers": 3},
                      "repeats": 3, "periodic_chain": True},
        "cell": {"z": 60.0, "position": "bottom", "gap": 1.0},
        "solvate": {"region": "above", "thickness": 15.0, "packer": "packmol"},
    })  # fmt: skip
    window.set_recipe(recipe)
    panel = window.export
    assert panel.region.currentData() == "above" and panel.packer.currentData() == "packmol"
    assert panel.limit_layer.isChecked() and panel.thickness.value() == 15.0
    assert panel.cell_checks["z"].isChecked() and not panel.cell_checks["x"].isChecked()
    assert panel.cell_lengths["z"].value() == 60.0 and panel.gap.value() == 1.0
    assert panel.position.currentData() == "bottom" and panel.gap.isEnabled()
    assert window.recipe() == recipe
    panel.limit_layer.setChecked(False)
    panel.cell_lengths["z"].setValue(72.0)
    panel.position.setCurrentIndex(0)
    changed = window.recipe()
    assert changed.solvate.thickness is None and changed.cell.z == 72.0
    assert changed.cell.position == "center" and not panel.gap.isEnabled()
    _settle(window, application)
    assert "atoms" in window.status.values["size"].text()
    panel.cell_checks["z"].setChecked(False)
    assert window.recipe().cell is None
    panel.solvate.setChecked(False)
    assert not panel.region.isEnabled() and not panel.thickness.isEnabled()


def test_the_window_keeps_every_tutorial_recipe_as_it_is(window):
    """A tutorial recipe opened in the window and saved again is the same recipe."""
    folder = Path(__file__).resolve().parents[1] / "docs/tutorials/recipes"
    recipes = sorted(folder.glob("*.yaml"))
    assert len(recipes) == 19
    for path in recipes:
        # the window shows a recipe with its short forms written out (tutorial 16)
        recipe = written_out(load_recipe(path), path.parent)
        window.set_recipe(recipe)
        assert window.recipe() == recipe, path.name


def test_coil_in_the_form(window):
    chain = {"type": "chain", "sequence": "{DGlcpb1-4}9DGlcpb1-OH"}
    coiled = parse_recipe({"structure": {**chain, "coil": {"spread": 45.0, "clearance": 4.0}}})
    window.set_recipe(coiled)
    panel = window.structure
    assert panel.coil.isChecked() and panel.coil_spread.value() == 45.0
    assert not panel.coil_note.isHidden()
    assert window.recipe() == coiled
    panel.coil.setChecked(False)
    assert window.recipe().structure.coil is None
    assert panel.coil_note.isHidden() and not panel.coil_spread.isEnabled()


def test_torsion_search_in_the_form(window):
    chain = {"type": "chain", "sequence": "{DGalpb1-4}7DGalpb1-OH"}
    searched = parse_recipe(
        {"structure": {**chain, "torsion_search": {"step": 20.0, "clearance": 2.8}}}
    )
    window.set_recipe(searched)
    panel = window.structure
    assert panel.search.isChecked() and panel.search_step.value() == 20.0
    assert panel.search_clearance.value() == 2.8 and panel.search_step.isEnabled()
    assert window.recipe() == searched
    # a coil and a search are not given together: the box ticked last stays
    panel.coil.setChecked(True)
    assert not panel.search.isChecked() and not panel.search_step.isEnabled()
    assert window.recipe().structure.torsion_search is None
    panel.search.setChecked(True)
    assert not panel.coil.isChecked() and window.recipe().structure.coil is None


def test_polymer_in_the_form(window):
    """A polysaccharide from backbone and side chains: the form keeps the
    recipe, writes the sequence, and a named one fills in its numbers."""
    from polysacc.gui.polymer import BranchDialog, UnitDialog, UnitEditor

    own = parse_recipe(
        {
            "seed": 3,
            "structure": {
                "type": "polymer",
                "length": 30,
                "backbone": [{"unit": "DManpb1-4"}],
                "branches": [{"link": "DGalpa1-6", "fraction": 0.5, "pattern": "uniform"}],
                "end": "OME",
            },
        }
    )
    window.set_recipe(own)
    panel = window.structure
    form = panel.polymer
    assert panel.kind.currentData() == "polymer" and form.length.value() == 30
    assert window.recipe() == own
    assert form.sequence.endswith("DManpb1-OME") and "45 residues" in form.result.toPlainText()
    # the seed of the project decides what is random
    form.branches.set_entries([{"link": "DGalpa1-6", "fraction": 0.5}])
    first = form.sequence
    window.seed.setValue(4)
    assert form.sequence != first

    # a named polysaccharide fills the form; the recipe names only what differs
    named = parse_recipe({"structure": {"type": "polymer", "polysaccharide": "dextran"}})
    window.set_recipe(named)
    assert form.length.value() == 100 and form.branches.entries[0]["fraction"] == 0.05
    assert window.recipe() == named
    form.length.setValue(40)
    assert window.recipe().structure.length == 40
    assert window.recipe().structure.branches is None
    form.named.setCurrentIndex(form.named.findData("guar_galactomannan"))
    assert form.backbone.entries[0]["unit"] == "DManpb1-4" and form.length.value() == 60
    assert "doi:10.3390/molecules27238265" in form.about.toPlainText()

    # what cannot be written is said in the form, not raised
    form.backbone.set_entries([])
    assert form.sequence == "" and form.result.toPlainText().startswith("No sequence yet")

    # parts of a sequence are put together from the lists
    editor = UnitEditor(window._options)
    editor.residue.setCurrentIndex(editor.residue.findData("aDXylp"))
    editor.position.setCurrentIndex(editor.position.findData("6"))
    editor.text.setText("[")
    editor._add()
    editor.text.setText(editor.text.text() + "]")
    editor.residue.setCurrentIndex(editor.residue.findData("bDGlcp"))
    editor.position.setCurrentIndex(editor.position.findData("4"))
    editor._add()
    assert editor.value() == "[DXylpa1-6]DGlcpb1-4"
    editor._back()
    assert editor.value() == "[DXylpa1-6]"
    unit = UnitDialog(window._options, {"unit": "LGulpAa1-4", "share": 2.0, "block": 5})
    assert unit.value() == {"unit": "LGulpAa1-4", "share": 2.0, "block": 5}
    branch = {"link": "DGlcpa1-6", "extension": "DGlcpa1-4", "length": [3, 6], "count": 2}
    dialog = BranchDialog(window._options, branch)
    assert dialog.value() == {**branch, "pattern": "random", "spacing": 0, "generations": 3 - 2}
    exact = BranchDialog(window._options, {"link": "DGalpa1-6", "positions": [2, 7]})
    assert exact.value() == {"link": "DGalpa1-6", "length": 1, "positions": [2, 7]}


def test_a_system_is_put_together_on_its_page(window, application, tmp_path):
    """Components are added, designed on the other pages, placed by typing,
    and the recipe of the form gives the files the command line gives."""
    composer = window.composer
    titles = lambda: [window.pages.tabText(i) for i in range(window.pages.count())]  # noqa: E731
    # one structure: no page System; the choice is the first thing on page 1
    assert titles() == [
        "1  Project",
        "2  Structure",
        "3  Modifications",
        "4  Force field and files",
    ]
    assert window.kind_one.isChecked() and not composer.isChecked()
    assert not window.composing() and window.recipe().structure is not None
    window.structure.by_slab.setChecked(True)
    window.structure.by_repeats.setChecked(True)
    window.structure.periodic_chain.setChecked(True)
    # a system: the page System comes second, and the structure the form
    # held is its first component
    window.kind_system.setChecked(True)
    assert titles() == [
        "1  Project", "2  System", "3  Structure", "4  Modifications", "5  Force field and files",
    ]  # fmt: skip
    assert [window.page_bar.tabText(i) for i in range(window.page_bar.count())] == titles()
    assert window.pages.currentWidget() is window._page["system"]
    assert window.composing() and composer.names() == ["slab"]
    assert window.actions_by_name["page4"].isVisible()
    assert window.structure.title() == "Structure of the component slab"
    assert window.structure.by_slab.isChecked()
    # the pages Structure and Modifications design the component that is selected
    window.structure.slab_width.setValue(3)
    window.structure.slab_layers.setValue(2)
    window.structure.repeats.setValue(2)
    window.modifications.set_steps(
        [{"modification": "sulfate", "fraction": 0.5, "positions": ["O6"], "faces": [[1, 1, 0]]}]
    )
    window.modifications.changed.emit()
    composer.duplicate()
    assert composer.names() == ["slab", "slab_2"] and composer.current() == 1
    composer.name.setText("upper")
    composer.name.editingFinished.emit()
    composer.position_set["z"].setChecked(True)
    composer.position["z"].setValue(50.0)
    composer.rotation["x"].setValue(180.0)
    composer.list.setCurrentRow(0)
    assert window.modifications.title() == "Modifications of the component slab"
    composer.position_set["z"].setChecked(True)
    composer.position["z"].setValue(10.0)
    composer.add("chain")
    assert composer.current() == 2 and not composer.movable()
    # the page System stays in front while the system is put together
    assert window.pages.currentWidget() is window._page["system"]
    assert window.structure.kind.currentData() == "chain"
    pick = window.component_pick["structure"]
    assert [pick.itemText(i) for i in range(pick.count())] == ["slab", "upper", "chain"]
    assert pick.currentIndex() == 2 and not window._pick_rows[0].isHidden()
    pick.activated.emit(0)
    assert composer.current() == 0 and window.structure.by_slab.isChecked()
    pick.activated.emit(2)
    composer.design_button.click()
    assert window.pages.currentWidget() is window._page["structure"]
    window.structure.sequence.setText("DGlcpb1-4DGlcpb1-4DGlcpb1-OH")
    composer.copies.setValue(2)
    composer.region.kind.setCurrentIndex(composer.region.kind.findData("between"))
    composer.region.first.setCurrentText("slab")
    composer.region.second.setCurrentText("upper")
    for axis in "xy":
        composer.box_set[axis].setChecked(False)
    composer.box["z"].setValue(70.0)
    window.export.solvate.setChecked(True)
    composer.solvent_region.kind.setCurrentIndex(composer.solvent_region.kind.findData("between"))
    composer.solvent_region.first.setCurrentText("slab")
    composer.solvent_region.second.setCurrentText("upper")
    composer.neutralize.setChecked(True)
    window.name.setText("pair")
    window.seed.setValue(3)

    recipe = window.recipe()
    assert [c.name for c in recipe.components] == ["slab", "upper", "chain"]
    assert recipe.components[1].place.pinned.rotation == (180.0, 0.0, 0.0)
    assert recipe.components[1].functionalize.steps[0].modification == "sulfate"
    assert recipe.components[2].place.region.between == ("slab", "upper")
    assert recipe.components[2].functionalize is None and recipe.components[2].copies == 2
    assert recipe.box.z == 70.0 and recipe.box.x is None
    assert recipe.solvate.within.between == ("slab", "upper") and recipe.ions.neutralize
    assert recipe.cell is None and recipe.placement is None

    _settle(window, application)
    assert window.status.state.text() == "up to date"
    assert "slab: pinned" in window.status.values["surface"].text()
    assert window.status.labels["surface"].text() == "Components"
    assert "chain: 2 placed at random" in window.status.values["surface"].text()
    assert "upper:" in window.status.values["ds"].text()
    assert window.status.summary["formal_charge"] == 0
    # the lengths the periodic slabs fix are shown
    assert composer.box["x"].value() == pytest.approx(20.76, abs=0.01)
    if window.view is not None:
        assert window.view.scene.component_names == ["slab", "upper", "chain"]
        window.view.colour_box.setCurrentText("Component")
        assert "colour 2: upper" in window.view.legend.text()

    window.output.set_text(str(tmp_path / "gui"))
    assert window.start(dry_run=False)
    _wait(window, application)
    assert window.error is None
    assert window.save_recipe(tmp_path / "recipe.yaml")
    assert main(["run", str(tmp_path / "recipe.yaml"), "-o", str(tmp_path / "cli")]) == 0
    assert _digests(tmp_path / "gui") == _digests(tmp_path / "cli")
    # opened again, the form shows the same system
    saved = load_recipe(tmp_path / "recipe.yaml")
    assert saved.components == recipe.components
    assert window.open_recipe(tmp_path / "recipe.yaml") and window.recipe() == saved
    assert composer.names() == ["slab", "upper", "chain"]

    # back to one structure: nothing of the system is left, and its page is gone
    assert window.kind_system.isChecked()
    window.kind_one.setChecked(True)
    assert not composer.isChecked() and len(titles()) == 4
    assert not window.actions_by_name["page4"].isVisible()
    assert all(row.isHidden() for row in window._pick_rows)
    single = window.recipe()
    assert single.structure is not None and not single.components
    assert single.box is None and single.ions is None and single.solvate.within is None
    assert window.structure.title() == "Structure"
    window.new_recipe()
    assert not composer.isChecked() and composer.components == []
    assert window.kind_one.isChecked() and len(titles()) == 4


def test_components_are_moved_by_hand_and_overlaps_are_shown(window, application):
    pytest.importorskip("pyvistaqt")
    composer = window.composer
    composer.add("chain")
    window.structure.sequence.setText("DGlcpb1-4DGlcpb1-4DGlcpb1-OH")
    composer.placement.setCurrentIndex(composer.placement.findData("pinned"))
    composer.duplicate()
    assert composer.names() == ["chain", "chain_2"] and composer.movable()
    _settle(window, application)
    # both at the middle of the box: they overlap, are marked and still shown
    assert "chain_2 and chain overlap" in window.status.state.text()
    assert composer._flagged == {"chain", "chain_2"}
    view = window.view
    assert view.scene.component_names == ["chain", "chain_2"]
    assert view.movable == 1 and not view.move_button.isHidden()

    # a drag to the right across the picture moves the selected component
    view.renderer.look_along("z")
    kind, shift = view.drag_values(40.0, 0.0, False)
    assert kind == "move" and abs(shift[2]) < 1e-6 and np.linalg.norm(shift) > 0.5
    kind, (axis, degrees) = view.drag_values(40.0, 0.0, True)
    assert kind == "turn" and degrees == 20.0 and abs(abs(axis[2]) - 1.0) < 1e-6
    before = [composer.position[a].value() for a in "xyz"]
    assert not composer.position_set["x"].isChecked()
    view.moved.emit(12.0, 0.0, 0.0)
    after = [composer.position[a].value() for a in "xyz"]
    # only the direction of the drag is fixed; the others stay "middle of the box"
    assert [composer.position_set[a].isChecked() for a in "xyz"] == [True, False, False]
    assert after[0] == pytest.approx(42.0, abs=0.01) and before != after
    view.turned.emit([0.0, 0.0, 1.0], 90.0)
    assert composer.selected_rotation() == pytest.approx([0.0, 0.0, 90.0])
    _settle(window, application)
    assert window.status.state.text() == "up to date" and composer._flagged == set()
    pinned = window.recipe().components[1].place.pinned
    assert pinned.position[0] == pytest.approx(42.0, abs=0.01)
    assert pinned.position[1:] == (None, None)
    assert pinned.rotation == (0.0, 0.0, 90.0)

    # a click on an atom selects its component; a kind dropped on the view is added
    view.component_clicked.emit("chain")
    assert (
        composer.current() == 0 and window.structure.title() == "Structure of the component chain"
    )
    view.dropped.emit("polymer")
    assert composer.names() == ["chain", "chain_2", "polymer"]
    assert window.structure.kind.currentData() == "polymer" and not composer.movable()
    assert view.move_button.isHidden()
    composer.remove()
    assert composer.names() == ["chain", "chain_2"]


def test_the_region_editor_and_the_dragged_kinds(application):
    from PySide6.QtCore import QMimeData

    from polysacc.gui.composer import MIME_PREFIX, Palette, RegionEditor, dragged_kind

    editor = RegionEditor()
    editor.set_names(["a", "b"])
    assert editor.data() is None
    for region in ({"between": ["a", "b"]}, {"above": "b"}, {"below": "a"}, {"z": [5.0, 25.0]}):
        editor.load(region)
        assert editor.data() == region
    editor.load({"above": "gone"})  # a name from a file that is not pinned here is kept
    assert editor.data() == {"above": "gone"}
    editor.load(None)
    assert editor.data() is None
    palette = Palette()
    data = palette.mimeData([palette.item(2)])
    assert data.text() == MIME_PREFIX + "chain" and dragged_kind(data) == "chain"
    other = QMimeData()
    other.setText("something else")
    assert dragged_kind(other) is None and dragged_kind(QMimeData()) is None


def test_the_plan_of_a_system_moves_components(window, application):
    """The tab Layout draws the components as rectangles; a drag moves a
    pinned one, and the distances between neighbours are known."""
    from polysacc.gui.layout import Block, gaps

    composer = window.composer
    layout = window.layout_view
    assert not window.tabs.isTabVisible(window.tabs.indexOf(layout))
    window.structure.by_slab.setChecked(True)
    window.structure.by_repeats.setChecked(True)
    window.structure.periodic_chain.setChecked(True)
    window.kind_system.setChecked(True)
    assert window.tabs.isTabVisible(window.tabs.indexOf(layout))
    assert window.tabs.currentWidget() is layout
    composer.position_set["z"].setChecked(True)
    composer.position["z"].setValue(15.0)
    composer.duplicate()
    composer.position["z"].setValue(55.0)
    # a component that is added leaves the page System in front
    assert window.pages.currentWidget() is window._page["system"]
    composer.box["z"].setValue(80.0)
    # the slabs fix x and y: the ticks that would contradict them are taken out
    _settle(window, application)
    _settle(window, application)
    _settle(window, application)
    assert window.status.state.text() == "up to date"
    assert not composer.box_set["x"].isChecked() and not composer.box_set["y"].isChecked()

    plan = layout.plan
    assert [b.name for b in plan.blocks] == ["slab", "slab_2"] and plan.selected == "slab_2"
    lower, upper = plan.blocks
    assert lower.pinned and lower.locked == (True, True, False)
    assert lower.centre()[2] == pytest.approx(15.0, abs=0.01)
    between, around = gaps(plan.blocks, plan.box, 2)
    assert (between.first, between.second, between.wraps) == ("slab", "slab_2", False)
    assert between.distance == pytest.approx(upper.low[2] - lower.high[2])
    assert around.wraps and between.distance + around.distance == pytest.approx(
        80.0 - (lower.high[2] - lower.low[2]) - (upper.high[2] - upper.low[2])
    )
    # a drag: 6 A up; across the picture the slab is periodic and stays
    plan.picked.emit("slab")
    assert composer.current() == 0
    plan.drag("slab", 4.0, 6.0)
    assert composer.position["z"].value() == pytest.approx(21.0, abs=0.01)
    assert not composer.position_set["x"].isChecked()
    assert window.recipe().components[0].place.pinned.position[2] == pytest.approx(21.0, abs=0.01)
    # seen along z nothing of a slab can be moved
    layout.look.setCurrentIndex(layout.look.findData("z"))
    assert plan.plane() == (0, 1)
    plan.drag("slab", 5.0, 5.0)
    assert composer.position["z"].value() == pytest.approx(21.0, abs=0.01)
    # a component placed at random is drawn, not moved
    free = Block("free", (0.0, 0.0, 0.0), (5.0, 5.0, 5.0), pinned=False)
    plan.set_blocks([*plan.blocks, free], plan.box)
    plan.drag("free", 3.0, 3.0)
    assert (
        plan.at(plan.rectangle(free).center()) is None
        or plan.at(plan.rectangle(free).center()).name != "free"
    )
    layout.grab()  # the drawing runs


def test_closing_asks_to_save_discard_or_cancel(window, application, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QMessageBox

    buttons = QMessageBox.StandardButton
    asked = []

    def answer(with_button):
        def question(*arguments, **more):
            asked.append(arguments[2])
            return with_button

        return question

    window.show()
    window.name.setText("changed")
    assert window._modified
    monkeypatch.setattr(QMessageBox, "question", answer(buttons.Cancel))
    assert not window.close() and window.isVisible()
    assert "Save them before closing?" in asked[-1]
    # saving: the recipe is written and the window closes
    window.path = tmp_path / "kept.yaml"
    monkeypatch.setattr(QMessageBox, "question", answer(buttons.Save))
    assert window.close() and (tmp_path / "kept.yaml").exists()


def test_closing_without_saving_closes(window, application, monkeypatch):
    from PySide6.QtWidgets import QMessageBox

    window.show()
    window.name.setText("changed")
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: QMessageBox.StandardButton.Discard)
    assert window.close() and not window.isVisible()


def test_a_component_that_is_added_is_put_above_the_others(window, application):
    """A new pinned component does not land inside the ones that are there:
    it is put above them with a gap, and the box grows to hold it."""
    from polysacc.gui.layout import gaps
    from polysacc.gui.window import STACK_GAP

    composer = window.composer
    window.kind_system.setChecked(True)
    _settle(window, application)
    composer.add("slab")
    for _ in range(4):
        _settle(window, application)
    assert window.pages.currentWidget() is window._page["system"]
    assert window.status.state.text() == "up to date"
    plan = window.layout_view.plan
    assert [b.name for b in plan.blocks] == ["crystal", "slab"]
    between = gaps(plan.blocks, plan.box, 2)[0]
    assert (between.first, between.second) == ("crystal", "slab")
    assert between.distance == pytest.approx(STACK_GAP, abs=0.1)
    assert plan.box[2] >= plan.blocks[1].high[2]
    # the first component keeps its place when the box grows
    assert window.recipe().components[0].place.pinned.position[2] is not None


def test_components_are_named_by_the_user(window, application):
    """A new component is ready to be named; a name is made one a recipe
    takes and one of its own, and the regions that used the old name follow.
    A right click lists what can be done with a component."""
    composer = window.composer
    window.kind_system.setChecked(True)
    composer.add("slab")
    assert composer.name.text() == "slab" and composer.name.selectedText() == "slab"
    composer.name.setText("upper wall!")
    composer.name.editingFinished.emit()
    assert composer.names() == ["crystal", "upper_wall_"]
    assert "upper_wall_" in composer.list.item(1).text()
    composer.add("slab")
    composer.name.setText("crystal")  # taken
    composer.name.editingFinished.emit()
    assert composer.names() == ["crystal", "upper_wall_", "crystal_2"]
    assert composer.name.text() == "crystal_2"
    composer.name.setText("  ")  # nothing: the name stays
    composer.name.editingFinished.emit()
    assert composer.names()[2] == "crystal_2"
    assert [c.name for c in window.recipe().components] == composer.names()

    menu = composer.menu(1)
    assert composer.current() == 1
    entries = [a.text() for a in menu.actions() if a.text()]
    assert entries == [
        "Rename",
        "Design this component...",
        "Duplicate",
        "Make a bundle of it...",
        "Move up",
        "Move down",
        "Remove",
        "Add",
    ]
    {a.text(): a for a in menu.actions()}["Duplicate"].trigger()
    assert composer.names()[-1] == "upper_wall__2" and len(composer.components) == 4
    first = composer.menu(0)
    assert not {a.text(): a for a in first.actions()}["Move up"].isEnabled()
    empty = composer.menu(-1)
    assert [a.text() for a in empty.actions() if a.text()] == ["Add"]
    added = empty.actions()[-1].menu().actions()
    assert len(added) == composer.kinds.count()
    added[-1].trigger()
    assert len(composer.components) == 5


def test_new_and_open_ask_before_changes_are_lost(window, application, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QFileDialog, QMessageBox

    buttons = QMessageBox.StandardButton
    asked = []

    def answer(with_button):
        def question(*arguments, **more):
            asked.append(arguments[2])
            return with_button

        return question

    window.show()
    window.name.setText("changed")
    monkeypatch.setattr(QMessageBox, "question", answer(buttons.Cancel))
    monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *a, **k: ("nothing.yaml", ""))
    window.actions_by_name["new"].trigger()
    window.actions_by_name["open"].trigger()
    assert len(asked) == 2 and window.name.text() == "changed" and window._modified
    monkeypatch.setattr(QMessageBox, "question", answer(buttons.Discard))
    window.actions_by_name["new"].trigger()
    assert window.name.text() == "system" and not window._modified
    # nothing to lose: no question
    window.actions_by_name["new"].trigger()
    assert len(asked) == 3
    window._set_modified(False)


def test_a_system_keeps_one_component_and_its_regions_follow(window, application):
    composer = window.composer
    window.kind_system.setChecked(True)
    assert not composer.remove_button.isEnabled()
    composer.remove()  # the only one: stays
    assert composer.names() == ["crystal"] and window.composing()
    composer.add("chain")
    composer.region.load({"above": "crystal"})
    composer.region.changed.emit()
    composer.solvent_region.load({"above": "crystal"})
    composer.select("crystal")
    composer.name.setText("base")
    composer.name.editingFinished.emit()
    assert composer.components[1]["place"] == {"region": {"above": "base"}}
    assert composer.solvent_region.data() == {"above": "base"}
    # the pinned component goes: the regions that named it are the whole box
    composer.add("slab")
    composer.select("base")
    composer.remove()
    assert composer.names() == ["chain", "slab"]
    assert composer.components[0]["place"] == {}
    assert composer.solvent_region.data() is None
    window.recipe()  # valid


def test_a_copy_of_a_pinned_component_is_put_above_it(window, application):
    from polysacc.gui.window import STACK_GAP

    composer = window.composer
    window.kind_system.setChecked(True)
    for _ in range(3):
        _settle(window, application)
    composer.duplicate()
    for _ in range(4):
        _settle(window, application)
    assert window.status.state.text() == "up to date"
    lower, upper = window.layout_view.plan.blocks
    assert upper.low[2] - lower.high[2] == pytest.approx(STACK_GAP, abs=0.1)


def test_the_page_shortcuts_bring_a_folded_form_back(window, application):
    window.show()
    window.maximize_view()
    assert window.form.isHidden()
    window.actions_by_name["page1"].trigger()
    assert not window.form.isHidden() and window.pages.currentIndex() == 1
    window._set_modified(False)


def test_a_run_locks_what_would_start_another(window, application):
    window._set_busy(True)
    for name in ("new", "open", "check", "export", "minimize_all"):
        assert not window.actions_by_name[name].isEnabled()
    window._set_busy(False)
    assert window.actions_by_name["export"].isEnabled()
    window.result = object()
    window.new_recipe()
    assert window.result is None


def test_components_added_quickly_and_renamed_are_still_stacked(window, application):
    """Stacking follows the component, not its name, takes several that were
    added before a build ended, and leaves a name that is being typed."""
    composer = window.composer
    window.kind_system.setChecked(True)
    composer.add("slab")
    composer.name.setText("top")
    composer.name.editingFinished.emit()
    composer.add("crystal")
    composer.name.setText("typing")  # not confirmed yet
    for _ in range(6):
        _settle(window, application)
    assert composer.name.text() == "typing"
    assert window.status.state.text() == "up to date"
    blocks = sorted(window.layout_view.plan.blocks, key=lambda b: b.low[2])
    assert [b.name for b in blocks] == ["crystal", "top", "crystal_2"]
    heights = [(b.low[2], b.high[2]) for b in blocks]
    assert all(heights[k + 1][0] - heights[k][1] > 5.0 for k in range(len(heights) - 1))
    assert window._stack == []


def test_a_component_outside_the_box_stays_on_the_plan(window, application):
    composer = window.composer
    window.kind_system.setChecked(True)
    composer.add("crystal")
    for _ in range(5):
        _settle(window, application)
    plan = window.layout_view.plan
    before = {b.name: b.centre()[2] for b in plan.blocks}
    plan.drag("crystal_2", 0.0, 60.0)
    for _ in range(4):
        _settle(window, application)
    assert "outside the box" in window.status.state.text()
    assert {b.name for b in plan.blocks} == {"crystal", "crystal_2"} and plan.box is not None
    moved = {b.name: b.centre()[2] for b in plan.blocks}
    assert moved["crystal_2"] == pytest.approx(before["crystal_2"] + 60.0, abs=0.05)
    plan.drag("crystal_2", 0.0, -60.0)  # and can be dragged back
    for _ in range(4):
        _settle(window, application)
    assert window.status.state.text() == "up to date"
    # a drag in the 3D view starts from the place of the form, along the drag only
    composer.select("crystal_2")
    window._movable()
    z = composer.components[1]["place"]["pinned"]["position"][2]
    window._component_moved(0.0, 0.0, 2.0)
    x = composer.components[1]["place"]["pinned"]["position"][0]
    assert composer.components[1]["place"]["pinned"]["position"] == [x, None, z + 2.0]


def test_selecting_a_component_changes_nothing(window, application):
    from polysacc.recipe import load_recipe

    recipes = Path(__file__).resolve().parents[1] / "docs" / "tutorials" / "recipes"
    path = next(recipes.glob("13_*.yaml"))
    window.set_recipe(load_recipe(path))
    assert not window._modified
    window.composer.list.setCurrentRow(1)
    window.composer.list.setCurrentRow(2)
    assert not window._modified
    # the plan marks the selected component, also after it is renamed
    window.composer.name.setText("other")
    window.composer.name.editingFinished.emit()
    assert window.layout_view.plan.selected == "other"
    # a new recipe starts with the usual box and an empty plan
    window.composer.box["z"].setValue(164.0)
    window.new_recipe()
    window.kind_system.setChecked(True)
    assert window.composer.box["z"].value() == 60.0
    assert window.layout_view.plan.blocks == []


def test_work_on_one_structure_goes_back_into_its_component(window, application):
    window.kind_system.setChecked(True)
    window.composer.add("chain")
    window.kind_one.setChecked(True)
    assert not window.composing()
    structure = window.structure.data()
    assert structure["type"] == "chain"
    window.structure.coil.setChecked(True)
    window.kind_system.setChecked(True)
    assert window.composer.components[1]["structure"].get("coil")
    assert window.structure.data().get("coil")


def test_a_recipe_the_form_cannot_take_is_not_half_loaded(window, application, tmp_path):
    kept = tmp_path / "kept.yaml"
    window.save_recipe(kept)
    big = tmp_path / "big.yaml"
    big.write_text(
        "name: mine\nseed: 4294967295\nstructure: {type: chain, sequence: DGlcpb1-OH}\n",
        encoding="utf-8",
    )
    assert not window.open_recipe(big)
    assert window.path == kept and window.name.text() != "mine"
    assert "seed" in window.error
    binary = tmp_path / "binary.yaml"
    binary.write_bytes(b"\xff\xfe\x00\x01")
    assert not window.open_recipe(binary)
    assert "not a text file" in window.error and window.path == kept
    # values a field of the form cannot hold are said, and the recipe is marked
    odd = tmp_path / "odd.yaml"
    text = kept.read_text(encoding="utf-8")
    odd.write_text(text + "structure_files: []\nsolvate: {padding: 0.5}\n", encoding="utf-8")
    assert window.open_recipe(odd)
    assert window._modified and "solvate" in window.log.toPlainText()
    assert "structure_files" not in window.log.toPlainText().split("under:")[1].split(")")[0]
    assert window.recipe().structure_files == ()
    window._set_modified(False)


def test_unread_settings_are_not_written_over(application, tmp_path, monkeypatch):
    from polysacc.gui.window import MainWindow

    settings = tmp_path / "settings.yaml"
    settings.write_text("forcefields: {charmm36: [unclosed\n", encoding="utf-8")
    monkeypatch.setenv("POLYSACC_SETTINGS", str(settings))
    window = MainWindow()
    try:
        assert window._settings_unread
        assert window.save_recipe(tmp_path / "one.yaml")
        assert settings.read_text(encoding="utf-8") == "forcefields: {charmm36: [unclosed\n"
    finally:
        window._set_modified(False)
        window.close()


def test_a_fault_in_a_build_is_reported(window, application, monkeypatch):
    import polysacc.gui.window as module

    def broken(*arguments, **more):
        raise KeyError("fault")

    monkeypatch.setattr(module, "run", broken)
    assert window.start(dry_run=True)
    _wait(window, application)
    assert "did not expect" in window.error and "KeyError" in window.error


def test_a_check_says_when_the_files_cannot_be_written(window, application, tmp_path):
    window.export.forcefield.setCurrentIndex(window.export.forcefield.findData("charmm36"))
    window.export.directory.set_text(str(tmp_path / "nothing_here"))
    window.export.engines["gromacs"].setChecked(True)
    assert window.start(dry_run=True)
    _wait(window, application)
    assert "cannot be written" in window.statusBar().currentMessage()
    assert "Build and export would stop here" in window.log.toPlainText()
    window._set_modified(False)


def test_what_is_shown_is_said_to_be_old_after_a_change(window, application):
    window.status.live.setChecked(False)
    window.update_status()
    window.seed.setValue(5)  # while the build runs
    _settle(window, application)
    assert window.status.state.text() == "changed; not updated"
    window._set_modified(False)


def test_a_step_stays_selected_and_an_empty_table_is_left_alone(window, application):
    steps = window.modifications
    steps.set_steps([{"modification": "sulfate_half_ester", "ds": 0.1}])
    assert steps.list.currentRow() == 0
    faces = window.structure.faces
    while faces.rowCount():
        window.structure._remove_face()
    window._set_modified(False)
    window.structure._remove_face()
    assert not window._modified


def test_values_of_a_recipe_are_kept_as_the_file_has_them(window, application, tmp_path):
    """More decimals than a field shows, a cut-off for each engine, and CHARMM
    and NAMD both listed come back unchanged."""
    from polysacc.recipe import load_recipe

    path = tmp_path / "exact.yaml"
    path.write_text(
        "name: exact\n"
        "structure: {type: chain, sequence: DGlcpb1-4DGlcpb1-OH}\n"
        "solvate: {padding: 7.125, density: 0.9982}\n"
        "forcefield: {id: charmm36}\n"
        "export:\n"
        "  - {engine: namd}\n"
        "  - {engine: charmm}\n"
        "  - {engine: lammps, cutoff: 12.0}\n"
        "  - {engine: gromacs, cutoff: 10.0}\n",
        encoding="utf-8",
    )
    assert window.open_recipe(path)
    assert not window._modified
    assert window.recipe() == load_recipe(path)
    assert window.export.solvent_padding.text().startswith("7.125")
    # a cut-off typed into the field goes to every engine
    window.export.cutoff.setValue(11.0)
    assert {entry.cutoff for entry in window.recipe().export} == {11.0}
    window._set_modified(False)


def test_a_component_moves_down(window, application):
    composer = window.composer
    window.kind_system.setChecked(True)
    composer.add("chain")
    composer.select("crystal")
    assert composer.down_button.isEnabled() and not composer.up_button.isEnabled()
    composer.move_down()
    assert composer.names() == ["chain", "crystal"] and composer.current() == 1
    assert not composer.down_button.isEnabled()
    window._set_modified(False)


def test_changes_are_taken_back_and_made_again(window, application):
    """Undo and redo go through the recipes the form has held; a system that
    was put together comes back as it was."""
    undo, redo = window.actions_by_name["undo"], window.actions_by_name["redo"]
    assert not undo.isEnabled() and not redo.isEnabled()
    start = window.recipe()
    window.seed.setValue(7)
    window._record()
    window.kind_system.setChecked(True)
    window.composer.add("chain")
    window.composer.name.setText("solute")
    window.composer.name.editingFinished.emit()
    window._record()
    system = window.recipe()
    assert [c.name for c in system.components] == ["crystal", "solute"]
    assert undo.isEnabled()
    window.composer.remove()
    assert len(window.recipe().components) == 1  # not recorded yet: undo records it first
    undo.trigger()
    assert window.recipe() == system and window.composer.names() == ["crystal", "solute"]
    assert window.pages.currentWidget() is window._page["system"]
    undo.trigger()
    assert window.recipe().seed == 7 and not window.composing()
    undo.trigger()
    assert window.recipe() == start and not undo.isEnabled() and window._modified
    redo.trigger()
    redo.trigger()
    assert window.recipe() == system
    # a new change ends what could be made again
    window.seed.setValue(9)
    window._record()
    assert not redo.isEnabled()
    window.new_recipe()
    assert not undo.isEnabled()


def test_the_lists_have_menus_on_a_right_click(window, application, monkeypatch):
    steps = window.modifications
    steps.set_steps([{"modification": "sulfate", "ds": 0.1}, {"modification": "methyl", "ds": 0.2}])
    menu = steps.menu(0)
    names = [a.text() for a in menu.actions() if a.text()]
    assert names == ["Edit...", "Duplicate", "Move up", "Move down", "Remove", "Add..."]
    by_name = {a.text(): a for a in menu.actions()}
    assert not by_name["Move up"].isEnabled() and by_name["Move down"].isEnabled()
    by_name["Move down"].trigger()
    assert [s["modification"] for s in steps.steps] == ["methyl", "sulfate"]
    assert steps.list.currentRow() == 1
    {a.text(): a for a in steps.menu(1).actions()}["Duplicate"].trigger()
    assert [s["modification"] for s in steps.steps] == ["methyl", "sulfate", "sulfate"]
    assert [a.text() for a in steps.menu(-1).actions()] == ["Add..."]

    window.structure.load({"type": "polymer", "polysaccharide": "dextran", "length": 10})
    branches = window.structure.polymer.branches
    assert [a.text() for a in branches.menu(0).actions() if a.text()][:2] == ["Change...", "Remove"]
    {a.text(): a for a in branches.menu(0).actions()}["Remove"].trigger()
    assert branches.entries == []
    assert len(branches.menu(-1).actions()) == 1

    # the plan asks for the menu of the component under the pointer
    window.kind_system.setChecked(True)
    asked = []
    monkeypatch.setattr(
        type(window.composer), "menu", lambda self, row: asked.append(row) or _Menu()
    )
    window.layout_view.asked.emit(window.composer.names()[0], None)
    window.layout_view.asked.emit("", None)
    assert asked == [0, -1]
    window._set_modified(False)


class _Menu:
    def exec(self, where):
        return None


def test_a_component_is_put_beside_one_that_is_periodic_along_z(window, application):
    """Above a component that is periodic along z there is no room: the new
    one is put beside the others, along the first direction that is free."""
    from polysacc.gui.layout import Block
    from polysacc.gui.window import STACK_GAP

    composer = window.composer
    window.kind_system.setChecked(True)
    composer.add("slab")
    for _ in range(4):
        _settle(window, application)
    fibril = Block("crystal", (0.0, 0.0, 0.0), (30.0, 30.0, 50.0), True, (False, False, True))
    put = window._put_above(
        "slab", (20.0, 20.0, 10.0), (False, False, False), [fibril], (40.0, 40.0, 50.0)
    )
    assert put == (0, pytest.approx(30.0 + STACK_GAP + 10.0))
    assert composer.box_set["x"].isChecked()
    assert composer.box["x"].value() == pytest.approx(30.0 + 20.0 + 2 * STACK_GAP)
    place = composer.components[1]["place"]["pinned"]["position"]
    assert place[0] == pytest.approx(put[1])
    assert composer.components[0]["place"]["pinned"]["position"][0] == pytest.approx(15.0)
    assert "beside" in window.statusBar().currentMessage()
    # nothing is free: said, and nothing is moved
    wall = Block("crystal", (0.0, 0.0, 0.0), (30.0, 30.0, 50.0), True, (True, True, True))
    assert window._put_above("slab", (20.0, 20.0, 10.0), (False,) * 3, [wall], (40.0,) * 3) is None
    assert "design one of them" in window.statusBar().currentMessage()


def test_a_display_that_is_out_of_date_is_stopped(window, application):
    """A change of the form while the display is built ends that build at its
    next step, and closing does not wait for it."""
    window.structure.load({**SULFATED["structure"], "dp": 40})
    window.update_status()
    task = window._preview
    assert task is not None
    window.update_status()  # the form changed meanwhile
    assert task._stopped
    _settle(window, application)
    assert window.status.state.text() == "up to date"


def test_a_unit_or_side_chain_without_its_residues_is_not_taken(window):
    """OK with the unit left empty keeps the dialog open and says what is
    needed; an entry without it would be a recipe that cannot be read."""
    from PySide6.QtWidgets import QDialog

    from polysacc.gui.polymer import BranchDialog, UnitDialog

    for dialog, field in (
        (UnitDialog(window._options, None), "unit"),
        (BranchDialog(window._options, None), "link"),
    ):
        editor = getattr(dialog, field)
        editor.set_value("")
        dialog.accept()
        assert dialog.result() != QDialog.DialogCode.Accepted
        assert "needed" in editor.text.placeholderText()
        editor.set_value("DGalpa1-6")
        dialog.accept()
        assert dialog.result() == QDialog.DialogCode.Accepted


def test_named_cross_sections_and_short_forms_in_the_window(window, tmp_path):
    """The menu "Add faces" sets all faces of a named cross-section, and a recipe
    written with a cross-section, lengths or a bundle opens as what it stands for."""
    menu = {action.text(): action for action in window.structure.face_menu.actions()}
    menu["All faces of: 36-chain fibril, hexagonal"].trigger()
    assert [(face.hkl, face.layers) for face in window.recipe().structure.faces] == [
        ((1, 0, 0), 8),
        ((1, 1, 0), 6),
        ((1, -1, 0), 7),
    ]
    crystal = {
        "type": "crystal",
        "crystal": "cellulose_Ibeta",
        "section": "fibril_36_diamond",
        "length": 26.0,
    }
    import yaml

    path = tmp_path / "short.yaml"
    path.write_text(yaml.safe_dump({"kind": "recipe", "structure": crystal}), encoding="utf-8")
    assert window.open_recipe(path)
    structure = window.recipe().structure
    assert structure.section is None and structure.dp == 6 and len(structure.faces) == 2
    assert "written out" in window.statusBar().currentMessage()

    crystal.update(length=20.0, periodic_chain=True)
    bundle = {"name": "fibril", "structure": crystal, "bundle": {"count": 3, "spacing": 50.0}}
    path.write_text(yaml.safe_dump({"kind": "recipe", "components": [bundle]}), encoding="utf-8")
    assert window.open_recipe(path)
    assert [c.name for c in window.recipe().components] == ["fibril_1", "fibril_2", "fibril_3"]


def test_sizes_next_to_the_counts_and_the_unit_of_the_window(window):
    """Every count of a crystal shows the size it stands for; a size typed there
    sets the count; and the window shows lengths in angstrom or nanometres while
    the recipe stays the same."""
    from polysacc.gui import units

    def typed(box, text):
        box.lineEdit().setText(text)
        box.interpretText()
        box.editingFinished.emit()

    panel = window.structure
    try:
        thickness = panel.faces.cellWidget(0, 4)
        assert thickness.text() == "21.26 A" and panel.length.text() == "51.90 A"
        typed(thickness, "35")
        assert window.recipe().structure.faces[0].layers == 7  # 7 layers of 5.314 A
        assert thickness.text() == "37.20 A"
        typed(panel.length, "100")
        assert window.recipe().structure.dp == 20 and panel.length.text() == "103.80 A"
        before = window.recipe()

        window.actions_by_name["lengths_nm"].trigger()
        assert units.unit() == "nm" and window.settings.length_unit == "nm"
        assert thickness.text() == "3.720 nm" and panel.padding.text() == "1.000 nm"
        assert window.recipe() == before  # nothing of the recipe changed
        typed(panel.padding, "1.5")
        assert window.recipe().structure.padding == 15.0
        typed(panel.length, "5 nm")
        assert window.recipe().structure.dp == 10
        panel.by_repeats.setChecked(True)
        typed(panel.length, "4")
        assert window.recipe().structure.repeats == 4 and panel.length.text() == "4.152 nm"
        panel.by_slab.setChecked(True)
        typed(panel.slab_span, "3")
        typed(panel.slab_thickness, "2")
        slab = window.recipe().structure.slab
        assert (slab.width, slab.layers) == (3, 4)
        assert panel.slab_span.text() == "3.580 nm" and panel.slab_thickness.text() == "2.126 nm"
        # a face that is not parallel to the chains has no size
        panel.by_faces.setChecked(True)
        panel.faces.cellWidget(0, 2).setValue(1)
        assert not thickness.isEnabled()
        panel.faces.cellWidget(0, 2).setValue(0)
        assert thickness.isEnabled()

        # the named cross-sections are a list next to the faces
        names = [panel.named.itemText(i) for i in range(panel.named.count())]
        assert names[0] == "Ready-made cross-section..."
        panel.named.activated.emit(names.index("36-chain fibril, hexagonal (36 chains)"))
        assert [f.layers for f in window.recipe().structure.faces] == [8, 6, 7]
        assert panel.named.currentIndex() == 0
        # one that is given sheet by sheet fills in the sheets, which can be changed
        panel.named.activated.emit(
            names.index("18-chain fibril, five sheets (3-4-4-4-3) (18 chains)")
        )
        assert panel.by_sheets.isChecked() and panel.sheet_chains.text() == "3 4 4 4 3"
        assert panel.sheet_total.text() == "18 chains in 5 sheets"
        sheets = window.recipe().structure.sheets
        assert (sheets.hkl, sheets.chains, sheets.shift) == ((1, 0, 0), (3, 4, 4, 4, 3), None)
        panel.sheet_chains.setText("2, 3, 2")
        panel.sheet_shift.setText("0 1 0")
        sheets = window.recipe().structure.sheets
        assert (sheets.chains, sheets.shift) == ((2, 3, 2), (0, 1, 0))
        # and a recipe with sheets is shown as it is
        again = window.recipe()
        panel.by_faces.setChecked(True)
        window.set_recipe(again)
        assert panel.by_sheets.isChecked() and panel.sheet_shift.text() == "0 1 0"
        assert window.recipe() == again
        panel.by_faces.setChecked(True)

        # the settings keep the unit, and the dialog offers it
        from polysacc.gui.settings import SettingsDialog
        from polysacc.recipe import load_settings

        assert load_settings().length_unit == "nm"
        dialog = SettingsDialog(window._options, window.settings, window)
        assert dialog.length_unit.currentData() == "nm"
        dialog.length_unit.setCurrentIndex(0)
        assert dialog.settings().length_unit == "angstrom"
        window.actions_by_name["lengths_angstrom"].trigger()
        assert thickness.text().endswith(" A") and window.unit_actions["angstrom"].isChecked()
    finally:
        units.set_unit("angstrom")


def test_a_bundle_is_made_in_the_window(window):
    """ "Bundle..." puts several of the selected crystal side by side as pinned
    components, as a recipe with ``bundle`` does."""
    composer = window.composer
    composer.setChecked(True)
    assert composer.bundle_problem() is None
    first = composer.names()[0]
    composer.bundle({"count": 4, "spacing": 60.0, "pattern": "square", "antiparallel": True})
    assert composer.names() == [f"{first}_{n}" for n in range(1, 5)]
    components = window.recipe().components
    places = [c.place.pinned for c in components]
    # around the middle of the box, whose lengths along x and y are set
    middle = (composer.box["x"].value() / 2.0, composer.box["y"].value() / 2.0)
    assert [p.position[:2] for p in places] == [
        (middle[0] + x, middle[1] + y) for x, y in ((-30, -30), (30, -30), (-30, 30), (30, 30))
    ]
    assert [p.rotation[0] for p in places] == [0.0, 180.0, 180.0, 0.0]
    assert len({c.structure for c in components}) == 1
    # a chain cannot be bundled, and the menu says so by its state
    composer.add("chain")
    assert composer.bundle_problem() is not None
    entries = {a.text(): a for a in composer.menu(composer.current()).actions()}
    assert not entries["Make a bundle of it..."].isEnabled()
    # the dialog gives the keys of a recipe
    from polysacc.gui.composer import BundleDialog

    dialog = BundleDialog(window)
    assert dialog.data() == {
        "count": 7,
        "spacing": 40.0,
        "pattern": "hexagonal",
        "antiparallel": False,
    }
