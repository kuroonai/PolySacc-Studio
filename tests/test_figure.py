"""Figures: the figure file, rings, hydrogen bonds and surfaces, what a
figure selects and how it colours. The images are in test_figure_draw.py."""

from __future__ import annotations

import numpy as np
import pytest

from polysacc.cli import main
from polysacc.core.shapes import find_rings, hydrogen_bonds, ring_frames, surface_field
from polysacc.recipe import (
    PRESETS,
    Figure,
    RecipeError,
    figure_from_text,
    format_figure,
    load_figure,
    open_figure,
    parse_figure,
    parse_recipe,
    preview,
    save_figure,
    save_recipe,
    with_changes,
)
from polysacc.recipe.figure import Select, colour_value, residue_numbers
from polysacc.recipe.figure_data import (
    format_layers_pdb,
    load_source,
    plan,
    scene_from_system,
    select_atoms,
)

RECIPE = {
    "name": "rod",
    "seed": 7,
    "structure": {
        "type": "crystal",
        "crystal": "cellulose_Ibeta",
        "faces": [{"hkl": [1, 1, 0], "layers": 2}, {"hkl": [1, -1, 0], "layers": 2}],
        "dp": 4,
    },
    "functionalize": {
        "steps": [{"modification": "sulfate", "ds": 0.2, "positions": ["O6"],
                   "location": "surface"}],
        "counterions": {"ion": "sodium"},
    },
}  # fmt: skip
SMALL = {"width": 60.0, "height": 45.0, "unit": "mm", "dpi": 100.0}


@pytest.fixture(scope="module")
def built():
    result = preview(parse_recipe(RECIPE))
    return result.scene, result.system


@pytest.fixture(scope="module")
def scene(built):
    return built[0]


def figure(**data) -> Figure:
    return parse_figure({"kind": "figure", "size": SMALL, **data})


# ------------------------------------------------------------ the figure file
def test_a_figure_file_keeps_only_what_was_changed(tmp_path):
    drawn = figure(preset="publication", source="rod.yaml")
    assert drawn.light.ambient_occlusion and drawn.size.width == 60.0
    assert drawn.to_dict() == {
        "kind": "figure",
        "preset": "publication",
        "source": "rod.yaml",
        "size": {"width": 60.0, "height": 45.0, "dpi": 100.0},
    }
    save_figure(drawn, tmp_path / "deep" / "figure.yaml")
    assert load_figure(tmp_path / "deep" / "figure.yaml") == drawn
    assert figure_from_text(format_figure(drawn)) == drawn


def test_a_change_back_to_the_default_outlasts_the_preset():
    """The preset switches ambient occlusion on; switched off, it stays off
    through the file."""
    drawn = with_changes(figure(preset="publication"), {"light": {"ambient_occlusion": False}})
    assert drawn.to_dict()["light"] == {"ambient_occlusion": False}
    again = parse_figure(drawn.to_dict())
    assert again == drawn and not again.light.ambient_occlusion
    with_bar = with_changes(again, {"annotations": {"scale_bar": {"length": 5.0}}})
    assert with_bar.annotations.scale_bar.length == 5.0
    assert not with_bar.light.ambient_occlusion
    assert with_changes(with_bar, {"annotations": {"scale_bar": None}}) == again


@pytest.mark.parametrize("name", sorted(PRESETS))
def test_every_preset_is_a_valid_figure(name):
    drawn = parse_figure({"kind": "figure", "preset": name})
    assert parse_figure(drawn.to_dict()) == drawn


@pytest.mark.parametrize(
    ("data", "words"),
    [
        ({"preset": "sepia"}, "unknown preset"),
        ({"background": "#12345"}, "colour"),
        ({"layers": [{"name": "a"}, {"name": "a"}]}, "same name"),
        ({"layers": [{"select": {"within": {"of": "water", "distance": 3}}}]}, "within"),
        ({"layers": [{"select": {"residues": "1-x"}}]}, "residue numbers"),
        ({"camera": {"along": "q"}}, "direction"),
        ({"periodic": {"images": [4, 0, 0]}}, "0 to 3"),
        ({"size": {"dpi": 5}}, "dpi"),
        ({"output": {"format": "bmp"}}, "format"),
        ({"hydrogen_bonds": {"between": ["nobody"]}}, "unknown layer"),
        ({"colour": "red"}, "colour"),
    ],
)
def test_what_is_wrong_in_a_figure_is_said(data, words):
    with pytest.raises(RecipeError, match=words):
        parse_figure({"kind": "figure", **data})


def test_a_recipe_is_not_a_figure_and_says_what_to_do():
    with pytest.raises(RecipeError, match="source of a figure"):
        parse_figure(RECIPE)
    assert colour_value("#FF8000") == (255, 128, 0)
    assert residue_numbers("1-4, 8") == [(1, 4), (8, 8)]


def test_open_figure_of_a_recipe_a_structure_and_a_figure(tmp_path, scene):
    save_recipe(parse_recipe(RECIPE), tmp_path / "rod.yaml")
    made, base = open_figure(tmp_path / "rod.yaml", "rings")
    assert (made.source, made.preset, base) == ("rod.yaml", "rings", tmp_path)
    loaded = load_source(made, base)
    assert loaded.n_atoms == scene.n_atoms
    save_figure(made, tmp_path / "figure.yaml")
    again, _ = open_figure(tmp_path / "figure.yaml", "diagram")
    assert again.preset == "diagram" and again.source == "rod.yaml"
    with pytest.raises(RecipeError, match="figure file"):
        load_source(figure(source="figure.yaml"), tmp_path)
    with pytest.raises(RecipeError, match="cannot read"):
        load_source(figure(source="nothing.pdb"), tmp_path)
    with pytest.raises(RecipeError, match="names no source"):
        load_source(figure(), tmp_path)


def test_a_structure_file_becomes_a_scene_with_bonds(tmp_path, built):
    from polysacc.io import read_pdb, write_pdb

    scene, system = built
    write_pdb(system, tmp_path / "rod.pdb")
    read = scene_from_system(read_pdb(tmp_path / "rod.pdb"))
    assert read.n_atoms == scene.n_atoms
    assert len(read.bonds) == len(scene.bonds)  # found again from the distances
    assert set(np.unique(read.atom_kind()).tolist()) == {"polymer", "ion"}


# ------------------------------------------------------- rings, bonds, surface
def test_rings_of_a_bonded_structure(scene):
    rings = find_rings(scene.n_atoms, scene.bonds)
    polymer = np.unique(scene.resindex[scene.atom_kind() == "polymer"])
    assert len(rings) == len(polymer)  # one pyranose ring in every residue
    assert all(len(ring) == 6 for ring in rings)
    assert all(sorted(scene.elements[ring].tolist()) == ["C"] * 5 + ["O"] for ring in rings)
    centres, normals = ring_frames(scene.xyz, rings)
    assert np.allclose(np.linalg.norm(normals, axis=1), 1.0)
    assert np.allclose(centres[0], scene.xyz[rings[0]].mean(axis=0))


def test_hydrogen_bonds_follow_the_distance_and_the_angle():
    # O-H ... O in a line, then the acceptor moved off the line and away
    xyz = np.array([[0.0, 0, 0], [0.96, 0, 0], [2.8, 0, 0]])
    elements = np.array(["O", "H", "O"])
    bonds = np.array([[0, 1]])
    assert hydrogen_bonds(xyz, elements, bonds, 3.5, 30.0).tolist() == [[0, 1, 2]]
    assert len(hydrogen_bonds(xyz, elements, bonds, 2.5, 30.0)) == 0
    bent = xyz.copy()
    bent[2] = [2.0, 2.0, 0.0]  # 45 degrees between O-H and O...O
    assert len(hydrogen_bonds(bent, elements, bonds, 3.5, 30.0)) == 0
    assert len(hydrogen_bonds(bent, elements, bonds, 3.5, 50.0)) == 1
    # across a periodic box
    far = xyz.copy()
    far[2] = [-7.2, 0.0, 0.0]
    assert len(hydrogen_bonds(far, elements, bonds, 3.5, 30.0)) == 0
    assert len(hydrogen_bonds(far, elements, bonds, 3.5, 30.0, box=np.eye(3) * 10.0)) == 1


@pytest.mark.parametrize(("kind", "radius"), [("vdw", 1.5), ("sas", 2.9), ("ses", 1.5)])
def test_the_surface_of_one_atom_is_a_sphere(kind, radius):
    field, low, spacing = surface_field(np.zeros((1, 3)), np.array([1.5]), kind, 1.4, 0.25)
    grid = np.stack(np.meshgrid(*[low[k] + spacing * np.arange(field.shape[k]) for k in range(3)],
                                indexing="ij"), axis=-1)  # fmt: skip
    distance = np.linalg.norm(grid, axis=-1)
    assert (field[distance < radius - 0.5] < 0).all()  # negative inside
    assert (field[distance > radius + 0.5] > 0).all()


# -------------------------------------------------------- selections, colours
def test_selections(scene):
    def count(**select) -> int:
        return int(select_atoms(scene, Select(**select)).sum())

    n = scene.n_atoms
    ions = int((scene.atom_kind() == "ion").sum())
    assert count() == n and ions > 0
    assert count(kind=["ion"]) == ions
    assert count(kind=["polymer"]) == n - ions
    assert count(kind=["polymer"], invert=True) == ions
    assert count(elements=["S"]) == int((scene.elements == "S").sum()) > 0
    assert count(modification=["any"]) == int((scene.group != "").sum()) > 0
    assert count(modification=["sulfate"]) == count(modification=["any"])
    assert count(modification=["methyl"]) == 0
    assert count(modification=["none"]) == n - count(modification=["any"])
    assert count(modification=["none", "sulfate"]) == n
    assert count(hydrogens="none") == int((scene.elements != "H").sum())
    polar = count(hydrogens="polar")
    assert count(hydrogens="none") < polar < n
    assert count(chains=[0]) == int((scene.res_chain[scene.resindex] == 0).sum())
    first = count(residues="1")
    assert 0 < first < count(residues="1-2") < n
    assert count(position=["O6"]) > 0
    assert 0 < count(face=(1, 1, 0), depth=3.0) < n
    sulfur = select_atoms(scene, Select(elements=["S"]))
    near = select_atoms(
        scene, Select.model_validate({"within": {"of": "s", "distance": 2.0}}), {"s": sulfur}
    )
    # whole residues around the layer, without the layer itself
    assert 0 < near.sum() < n and not near[sulfur].any()
    x = scene.xyz[:, 0]
    middle = float(np.median(x))
    left = select_atoms(scene, Select.model_validate({"region": {"x": [None, middle]}}))
    assert 0 < left.sum() < n


def test_the_last_layer_that_selects_an_atom_draws_it(scene):
    drawn = figure(
        layers=[
            {"name": "all", "select": {"kind": ["polymer"]}, "colour": "#102030"},
            {"name": "groups", "select": {"modification": ["any"]}, "colour": "modification"},
            {"name": "hidden", "select": {"kind": ["ion"]}, "show": False},
        ]
    )
    made = plan(scene, drawn)
    groups = scene.group != ""
    assert (made.owner[groups] == 1).all()
    assert (made.owner[(scene.atom_kind() == "polymer") & ~groups] == 0).all()
    assert (made.owner[scene.atom_kind() == "ion"] == -1).all()
    assert (made.colours[made.owner == 0] == (16, 32, 48)).all()
    labels = [label for label, _ in made.key]
    assert "sulfate" in labels and "all" in labels
    assert "not modified" not in labels  # the layer holds modified atoms only


@pytest.mark.parametrize(
    "scheme",
    ["element", "residue", "chain", "modification", "position", "face", "number", "layer",
     "#AA0000"],
)  # fmt: skip
def test_colour_schemes_give_a_colour_to_every_atom_and_a_key(scene, scheme):
    made = plan(scene, figure(layers=[{"name": "all", "colour": scheme}]))
    assert made.colours.shape == (scene.n_atoms, 3) and made.colours.dtype == np.uint8
    assert all(len(colour) == 3 for _, colour in made.key)
    assert made.key or scheme == "chain"  # too many chains for a key


def test_exposure_needs_the_structure_and_is_added(built):
    from polysacc.recipe import add_exposure, needs_exposure

    scene, system = built
    drawn = figure(layers=[{"name": "all", "colour": "exposure"}])
    assert needs_exposure(drawn) and not needs_exposure(figure())
    add_exposure(scene, system)
    made = plan(scene, drawn)
    assert len(np.unique(made.colours, axis=0)) > 5
    outer = select_atoms(scene, Select(exposure="surface"))
    inner = select_atoms(scene, Select(exposure="bulk"))
    assert outer.sum() > 0 and not (outer & inner).any() and (outer | inner).all()


def test_the_layers_as_a_pdb_file(scene):
    drawn = figure(
        layers=[
            {"name": "all", "select": {"kind": ["polymer"]}},
            {"name": "ions", "select": {"kind": ["ion"]}},
        ]
    )
    text = format_layers_pdb(scene, plan(scene, drawn), drawn)
    atoms = [line for line in text.splitlines() if line.startswith(("ATOM", "HETATM"))]
    assert len(atoms) == scene.n_atoms
    assert {line[21] for line in atoms} == {"A", "B"}
    assert "CONECT" in text


# ---------------------------------------------------------------- the command
def test_the_figure_command_says_what_is_wrong(tmp_path, capsys):
    assert main(["figure", str(tmp_path / "nothing.yaml")]) == 2
    assert "cannot read" in capsys.readouterr().err
    (tmp_path / "bad.yaml").write_text("kind: figure\nlayers: 3\n", encoding="utf-8")
    assert main(["figure", str(tmp_path / "bad.yaml")]) == 2
    assert "layers" in capsys.readouterr().err
    (tmp_path / "notes.txt").write_text("hello", encoding="utf-8")
    assert main(["figure", str(tmp_path / "notes.txt")]) == 2
    assert "a source is a recipe" in capsys.readouterr().err


# ------------------------------------------ faults found by the audit of 2026-12-27
@pytest.mark.parametrize(
    "data, word",
    [
        ({"annotations": {"colour": "nocolour"}}, "colour"),
        ({"annotations": {"scale_bar": {"colour": "nocolour"}}}, "colour"),
        ({"annotations": {"texts": [{"text": "x", "at": [0.5, 0.5], "colour": "nocolour"}]}},
         "colour"),
        ({"annotations": {"arrows": [{"start": [0, 0], "end": [1, 1], "colour": "nocolour"}]}},
         "colour"),
        ({"annotations": {"measurements": [{"atoms": [1, 2], "colour": "nocolour"}]}}, "colour"),
        ({"annotations": {"measurements": [{"atoms": [1, 1, 2]}]}}, "twice"),
        ({"crystal": {"colour": "nocolour"}}, "colour"),
        ({"background": ["transparent", "white"]}, "colour"),
        ({"clip": [{"axis": "q", "at": 0.0}]}, "axis"),
        ({"clip": [{"axis": "xy", "at": 0.0}]}, "axis"),
        ({"layers": [{"label": {"text": "{name.foo}"}}]}, "braces"),
        ({"layers": [{"label": {"text": "{nothing}"}}]}, "braces"),
        ({"camera": {"position": [0, 0, 1], "focus": [0, 0, 1]}}, "same point"),
        ({"camera": {"along": "x", "up": "x"}}, "up"),
    ],
)  # fmt: skip
def test_values_that_cannot_be_drawn_are_refused_when_the_figure_is_read(data, word):
    with pytest.raises(RecipeError, match=word):
        figure(**data)


def test_a_layer_that_draws_no_atoms_repaints_none_and_the_key_shows_what_is_seen(scene):
    tagged = figure(
        layers=[
            {"name": "all", "colour": "blue"},
            {"name": "tags", "select": {"modification": ["sulfate"]}, "style": "none",
             "label": {"text": "{modification}"}},
        ]
    )  # fmt: skip
    drawing = plan(scene, tagged)
    assert (drawing.colours == colour_value("blue")).all()
    assert [label for label, _ in drawing.key] == ["all"]
    # a later layer of one colour hides the element colours of the first: no S in the key
    over = plan(scene, figure(layers=[
        {"name": "all"},
        {"name": "sulf", "select": {"modification": ["sulfate"]}, "colour": "orange"},
    ]))  # fmt: skip
    assert [label for label, _ in over.key] == ["C", "O", "H", "Na", "sulf"]
    covered = plan(scene, figure(layers=[{"name": "all"}, {"name": "top", "colour": "orange"}]))
    assert [label for label, _ in covered.key] == ["top"]
    assert plan(scene, figure(layers=[{"style": "none"}])).key == []
    # a surface over atoms that another layer draws keeps its own colours
    skin = plan(scene, figure(layers=[
        {"name": "all", "colour": "blue"},
        {"name": "skin", "style": "none", "colour": "orange", "surface": {}},
    ]))  # fmt: skip
    assert (skin.colours == colour_value("blue")).all()
    assert (skin.of("skin") == colour_value("orange")).all()
    assert [label for label, _ in skin.key] == ["all", "skin"]


def test_a_hydrogen_that_lies_across_the_box_from_its_donor():
    box = np.diag([10.0, 10.0, 10.0])
    # donor O at x = 9.8 with its H folded to x = 0.7 (0.9 A away through the wall)
    xyz = np.array([[9.8, 5.0, 5.0], [0.7, 5.0, 5.0], [2.6, 5.0, 5.0]])
    elements = np.array(["O", "H", "O"])
    bonds = np.array([[0, 1]])
    assert hydrogen_bonds(xyz, elements, bonds, box=box).tolist() == [[0, 1, 2]]


def test_the_excluded_surface_of_one_atom_is_its_sphere():
    for kind, radius in (("vdw", 1.7), ("ses", 1.7), ("sas", 3.1)):
        field, low, step = surface_field(np.zeros((1, 3)), np.array([1.7]), kind, spacing=0.5)
        axis = low[0] + step * np.arange(field.shape[0])
        middle = [int(np.argmin(np.abs(low[d] + step * np.arange(field.shape[d])))) for d in (1, 2)]
        line = field[:, middle[0], middle[1]]
        k = int(np.nonzero((line[:-1] < 0) & (line[1:] >= 0) & (axis[:-1] > 0))[0][0])
        crossing = axis[k] - line[k] * step / (line[k + 1] - line[k])
        assert abs(crossing - radius) < 0.1, kind  # it was 0.13 too large before


def test_a_scene_knows_its_charged_groups_and_a_file_without_a_box(built, tmp_path):
    scene, _ = built
    assert scene.charged == frozenset({"sulfate"})
    (tmp_path / "two.pdb").write_text(
        "CRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1           1\n"
        "ATOM      1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00           C\n"
        "ATOM      2  O1  LIG A   1       1.400   0.000   0.000  1.00  0.00           O\n"
        "END\n",
        encoding="utf-8",
    )
    read = load_source(parse_figure({"kind": "figure", "source": "two.pdb"}), tmp_path)
    assert read.box is None and read.bonds.tolist() == [[0, 1]]


# ---------------------------------------- the remaining faults of the audit
def test_a_file_without_residues_is_divided_into_its_molecules(tmp_path):
    (tmp_path / "mix.xyz").write_text(
        "9\nsalt, water and methanol\n"
        "Na 0.0 0.0 0.0\nO 3.0 0.0 0.0\nH 3.96 0.0 0.0\nH 2.76 0.93 0.0\nCl 6.0 3.0 0.0\n"
        "C 0.0 5.0 0.0\nO 1.43 5.0 0.0\nH 1.75 5.9 0.0\nH -0.36 6.03 0.0\n",
        encoding="utf-8",
    )
    read = load_source(parse_figure({"kind": "figure", "source": "mix.xyz"}), tmp_path)
    assert read.res_kind.tolist() == ["ion", "solvent", "ion", "polymer"]
    assert read.res_names.tolist() == ["NA", "HOH", "CL", "UNK"]
    assert read.resindex.tolist() == [0, 1, 1, 1, 2, 3, 3, 3, 3]
    ions = select_atoms(read, Select(kind=("ion",)))
    assert np.nonzero(ions)[0].tolist() == [0, 4]
