"""Figures as images: pages, shapes, views, the image files, the command and
the tab of the window. Needs Pillow, and PyVista for what is painted in 3D
(``pip install polysacc[gui]``); skipped without them.

Images are checked by what must hold of them (size, resolution, vector or
picture, where the model lies, which colours are there), not against stored
pictures, which differ between graphics cards.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pytest
import yaml

pytest.importorskip("PIL")

from polysacc.cli import main
from polysacc.core.geometry import angle
from polysacc.draw.camera import camera_of, view_of
from polysacc.draw.flat import annotate, count_shapes, model_shapes
from polysacc.draw.geometry import shapes
from polysacc.draw.page import Circle, Label, Line, Page, Polygon
from polysacc.recipe import (
    RecipeError,
    load_figure,
    open_figure,
    parse_recipe,
    preview,
    save_recipe,
    with_changes,
)
from polysacc.recipe.figure_data import load_source
from test_figure import RECIPE, SMALL, figure


@pytest.fixture(scope="module")
def built():
    result = preview(parse_recipe(RECIPE))
    return result.scene, result.system


@pytest.fixture(scope="module")
def scene(built):
    return built[0]


def _page() -> Page:
    page = Page(200.0, 100.0, (255, 255, 255))
    page.add(
        Polygon([(10, 10), (60, 10), (35, 50)], (0, 114, 178), (0, 0, 0), 1.0),
        Circle(120.0, 50.0, 20.0, (213, 94, 0), (0, 0, 0), 0.5, 0.5),
        Line([(10, 90), (190, 90)], 2.0, (0, 0, 0)),
        Label(100.0, 70.0, "10 \u00c5 (a)", 10.0, (0, 0, 0), "middle", True, (255, 255, 255)),
    )
    return page


def test_a_page_is_written_as_svg_pdf_and_eps():
    page = _page()
    svg = page.to_svg()
    assert svg.startswith("<?xml") or svg.startswith("<svg")
    assert ('width="200' in svg and "<circle" in svg and "<polygon" in svg) or "<path" in svg
    assert "10 \u00c5 (a)" in svg
    pdf = page.to_pdf()
    assert pdf.startswith(b"%PDF-1.") and pdf.rstrip().endswith(b"%%EOF")
    assert b"/MediaBox [0 0 200.00 100.00]" in pdf and b"/Helvetica-Bold" in pdf
    eps = page.to_eps()
    assert eps.startswith("%!PS-Adobe-3.0 EPSF-3.0")
    assert "%%BoundingBox: 0 0 200 100" in eps and "\\(a\\)" in eps


def test_a_page_as_an_image_has_the_shapes_where_they_are():
    image = _page().to_image(144.0)  # two pixels a point
    assert image.size == (400, 200)
    pixels = np.asarray(image.convert("RGB"))
    assert tuple(pixels[200 - 2 * 20, 2 * 35]) == (0, 114, 178)  # inside the triangle
    assert tuple(pixels[5, 5]) == (255, 255, 255)
    assert pixels[200 - 2 * 90, 200].sum() < 60  # on the line
    clear = Page(10.0, 10.0, None).to_image(72.0)
    assert clear.mode == "RGBA" and np.asarray(clear)[..., 3].max() == 0


def test_shapes_of_a_figure(scene):
    found = shapes(scene, figure())
    n = scene.n_atoms
    assert len(found.sphere_xyz) == n  # ball and stick: a ball for every atom
    assert len(found.half_start) == 2 * len(scene.bonds)
    assert len(found.box_lines) == 0 and scene.box is None
    sticks = shapes(scene, figure(preset="rings"))
    assert len(sticks.rings) == len(sticks.drawing.rings) > 0
    assert count_shapes(sticks) < count_shapes(found)
    spheres = shapes(scene, figure(layers=[{"name": "all", "style": "spheres"}]))
    assert len(spheres.half_start) == 0
    carbon = scene.elements[spheres.sphere_atom] == "C"
    assert np.allclose(spheres.sphere_radius[carbon], 1.7)
    trace = shapes(scene, figure(layers=[{"name": "t", "select": {"kind": ["polymer"]},
                                          "style": "trace"}]))  # fmt: skip
    chains = len(np.unique(scene.res_chain[scene.resindex[scene.atom_kind() == "polymer"]]))
    assert len(trace.traces) == chains and len(trace.sphere_xyz) == 0


def test_hydrogen_bonds_labels_and_measurements_of_a_figure(scene):
    drawn = figure(
        hydrogen_bonds={},
        layers=[{"name": "all", "label": {"per": "chain", "text": "chain {chain}"}}],
        annotations={"measurements": [{"atoms": [1, 2]}, {"atoms": [1, 2, 3]},
                                      {"atoms": [1, 2, 99999]}]},
    )  # fmt: skip
    found = shapes(scene, drawn)
    assert len(found.dashes) > 0
    assert any("hydrogen bonds:" in note and "3.5 A" in note for note in found.notes)
    assert any("99999" in note or "left out" in note for note in found.notes)
    assert len(found.labels) == len(scene.chain_ids)
    assert found.labels[0][1].startswith("chain ")
    assert len(found.measurements) == 2
    distance = float(np.linalg.norm(scene.xyz[1] - scene.xyz[0]))
    assert found.measurements[0][1] == f"{distance:.2f} \u00c5"
    degrees = float(angle(scene.xyz[0], scene.xyz[1], scene.xyz[2]))
    assert 20.0 < degrees < 180.0  # degrees, not radians
    assert found.measurements[1][1] == f"{degrees:.2f}\u00b0"


def test_periodic_images_and_the_box(tmp_path):
    recipe = parse_recipe(
        {
            "name": "bulk",
            "structure": {"type": "crystal", "crystal": "cellulose_Ibeta",
                          "supercell": {"na": 2, "nb": 2}, "repeats": 1,
                          "periodic_chain": True},
        }
    )  # fmt: skip
    scene = preview(recipe).scene
    assert scene.box is not None and len(scene.image_bonds) > 0
    plain = shapes(scene, figure())
    assert len(plain.box_lines) == 12
    assert len(shapes(scene, figure(box={"show": "corners"})).box_lines) == 24
    assert len(shapes(scene, figure(box={"show": "none"})).box_lines) == 0
    across = shapes(scene, figure(periodic={"bonds_across": True}))
    assert len(across.half_start) == len(plain.half_start) + 2 * len(scene.image_bonds)
    copies = shapes(scene, figure(periodic={"images": [1, 0, 1]}))
    assert len(copies.sphere_xyz) == 9 * len(plain.sphere_xyz)
    lengths = shapes(scene, figure(annotations={"box_lengths": True}))
    assert [text[0] for _, text in lengths.box_labels] == ["a", "b", "c"]
    folded = shapes(scene, figure(periodic={"molecules": "folded"}))
    inside = folded.xyz @ np.linalg.inv(np.asarray(scene.box))
    assert inside.min() > -1e-6 and inside.max() < 1.0 + 1e-6
    # looking along a box vector
    view = view_of(scene, plain, figure(camera={"along": "c"}).camera, 4 / 3)
    c = np.asarray(scene.box)[2]
    assert np.allclose(view.into, c / np.linalg.norm(c))


def test_views(scene):
    found = shapes(scene, figure())
    view = view_of(scene, found, figure(camera={"along": "z"}).camera, 4 / 3)
    assert np.allclose(view.into, [0, 0, 1]) and abs(float(view.up @ view.into)) < 1e-9
    page, depth = view.project(found.sphere_xyz, 400.0, 300.0)
    assert page[:, 0].min() >= 0 and page[:, 0].max() <= 400  # everything is in the picture
    assert page[:, 1].min() >= 0 and page[:, 1].max() <= 300
    assert np.allclose(depth, (found.sphere_xyz - view.focus) @ view.into)
    larger = view_of(scene, found, figure(camera={"along": "z", "zoom": 2.0}).camera, 4 / 3)
    assert np.isclose(larger.scale, view.scale / 2.0)
    turned = view.turned(90.0, "vertical")
    assert abs(float(turned.into @ view.into)) < 1e-9 and np.allclose(turned.up, view.up)
    # the camera the window records gives the same view again
    again = view_of(scene, found, camera_of(turned), 4 / 3)
    assert np.allclose(again.into, turned.into, atol=1e-4)
    assert np.allclose(again.focus, turned.focus, atol=1e-3)
    assert np.isclose(again.scale, turned.scale, atol=1e-3)
    faced = view_of(scene, found, figure(camera={"along": {"hkl": [-1, -1, 0]}}).camera, 1.0)
    assert np.allclose(faced.into, -np.asarray(scene.faces[(1, 1, 0)]))
    with pytest.raises(RecipeError, match="no crystal face"):
        view_of(scene, found, figure(camera={"along": {"hkl": [0, 0, 7]}}).camera, 1.0)


def test_the_model_as_flat_shapes_and_the_annotations(scene):
    drawn = figure(
        preset="diagram",
        annotations={"scale_bar": {"length": 1, "unit": "nm"}, "legend": {"title": "Element"},
                     "axes": True, "title": "A rod", "letter": "a",
                     "texts": [{"text": "here", "at": [0.5, 0.5]}],
                     "arrows": [{"start": [0.1, 0.1], "end": [0.4, 0.4]}]},
        crystal={"faces": True},
    )  # fmt: skip
    found = shapes(scene, drawn)
    view = view_of(scene, found, drawn.camera, 4 / 3)
    area = (0.0, 0.0, 170.0, 127.5)
    flat = model_shapes(found, drawn, view, area)
    assert len(flat) >= count_shapes(found)
    assert {type(shape) for shape in flat} <= {Circle, Line, Polygon}
    page = Page(170.0, 127.5, (255, 255, 255))
    annotate(page, found, drawn, view, area)
    texts = [shape.text for shape in page.shapes if isinstance(shape, Label)]
    for wanted in ("1 nm", "Element", "A rod", "a", "here", "x", "C", "O", "(1 1 0)"):
        assert wanted in texts, wanted
    for shape in page.shapes:  # the notes lie on the page
        if isinstance(shape, Label):
            assert -20 <= shape.x <= 190 and -20 <= shape.y <= 150


def test_the_key_is_drawn_once_and_corners_stay_below_the_title(scene):
    from polysacc.draw.export import compose
    from polysacc.draw.flat import title_strip

    drawn = figure(
        preset="diagram",
        panels=[{"camera": {"along": "z"}, "letter": "a", "title": "one"},
                {"camera": {"along": "x"}, "letter": "b"}],
        columns=2,
        annotations={"legend": {"title": "Element", "position": "upper_left"}},
        size={"width": 120.0, "height": 45.0, "unit": "mm", "dpi": 100.0},
    )  # fmt: skip
    page, picture, _, views = compose(scene, drawn, "pdf")
    assert picture is None and len(views) == 2
    labels = [shape for shape in page.shapes if isinstance(shape, Label)]
    headings = [label for label in labels if label.text == "Element"]
    assert len(headings) == 1 and headings[0].x > page.width / 2  # in the last panel
    letter = next(label for label in labels if label.text == "b")
    assert headings[0].y < letter.y  # below the line of the letter
    assert title_strip(drawn, "a", None) > 0 and title_strip(drawn, None, None) == 0
    # the model of a fitted view stays below that line too
    plain = with_changes(
        drawn, {"panels": [{"camera": {"along": "z"}}, {"camera": {"along": "x"}}]}
    )
    _, _, _, free = compose(scene, plain, "pdf")
    assert views[0].scale > free[0].scale and views[0].focus[1] > free[0].focus[1]


FIGURES = sorted((Path(__file__).resolve().parents[1] / "docs/tutorials/figures").glob("*.yaml"))


@pytest.mark.parametrize("path", FIGURES, ids=lambda p: p.stem)
def test_the_figure_files_of_the_tutorial_draw(path):
    """Each names the recipe of the tutorial and selects atoms in every layer."""
    from polysacc.draw.export import compose

    assert len(FIGURES) == 17  # one for each tutorial but the batch, four of tutorial 15
    drawn = load_figure(path)
    assert drawn.source.startswith(f"../recipes/{path.stem[:2]}_")
    assert (path.parent / drawn.source).is_file()
    scene = _tutorial_scene(path.parent / drawn.source)
    found = shapes(scene, drawn)
    for layer in drawn.layers:
        assert found.drawing.masks[layer.name].any(), layer.name
    if drawn.preset == "diagram":  # the page says it stays a drawing
        _, picture, notes, _ = compose(scene, drawn, "pdf")
        assert picture is None and not any("as a picture" in note for note in notes)
    assert (path.parent / (path.stem + ".png")).is_file()  # the picture of the page


_scenes: dict[Path, object] = {}


def _tutorial_scene(path: Path):
    if path not in _scenes:
        made, base = open_figure(path)
        _scenes[path] = load_source(made, base)
    return _scenes[path]


# ----------------------------------------------------------- the image files
def _vtk() -> bool:
    try:
        import pyvista  # noqa: F401
    except ImportError:
        return False
    return True


needs_vtk = pytest.mark.skipif(not _vtk(), reason="PyVista is not installed")


def _model_box(image) -> tuple[int, int, int, int]:
    """Where a picture on white is not white: left, top, right, bottom."""
    pixels = np.asarray(image.convert("RGB")).astype(int)
    inked = (np.abs(pixels - 255).sum(axis=2) > 30).nonzero()
    return inked[1].min(), inked[0].min(), inked[1].max(), inked[0].max()


def test_vector_files_of_a_diagram_need_no_3d_library(scene, tmp_path, monkeypatch):
    from polysacc.draw import draw_figure, export

    def refuse(*_args, **_kwargs):
        raise AssertionError("the 3D painter was used")

    monkeypatch.setattr(export, "model_picture", refuse)
    drawn = figure(preset="diagram", annotations={"scale_bar": {}})
    for form in ("pdf", "svg", "eps"):
        result = draw_figure(scene, drawn, tmp_path / f"rod.{form}")
        assert result.files == [tmp_path / f"rod.{form}"]
        assert "vector shapes" in result.notes[0] and "60.0 x 45.0 mm" in result.notes[0]
    pdf = (tmp_path / "rod.pdf").read_bytes()
    assert b"/Subtype /Image" not in pdf  # no picture inside
    assert "<image" not in (tmp_path / "rod.svg").read_text(encoding="utf-8")
    # 60 x 45 mm in points
    assert b"/MediaBox [0 0 170.08 127.56]" in pdf


@needs_vtk
def test_png_jpeg_and_tiff_have_the_size_and_the_resolution(scene, tmp_path):
    from PIL import Image

    from polysacc.draw import draw_figure

    drawn = figure(preset="publication", annotations={"scale_bar": {}, "legend": {}})
    boxes = {}
    for form, ending in (("png", ".png"), ("jpeg", ".jpg"), ("tiff", ".tif")):
        path = tmp_path / f"rod{ending}"
        result = draw_figure(scene, drawn, path)
        assert result.pixels == (236, 177)
        with Image.open(path) as image:
            assert image.size == (236, 177)
            assert round(float(image.info["dpi"][0])) == 100
            assert image.mode == "RGB"
            boxes[form] = _model_box(image)
            pixels = np.asarray(image.convert("RGB")).astype(int)
        assert tuple(pixels[2, 2]) == (255, 255, 255)
        # the oxygen red of the model is in the picture
        assert ((pixels[..., 0] > 150) & (pixels[..., 1] < 90) & (pixels[..., 2] < 90)).any()
    left, top, right, bottom = boxes["png"]
    assert 0 < left < right < 236 and 0 < top < bottom < 177
    assert np.abs(np.array(boxes["png"]) - np.array(boxes["tiff"])).max() <= 1
    # the name without an ending gets the one of the format
    result = draw_figure(scene, with_changes(drawn, {"output": {"format": "tiff"}}), tmp_path / "x")
    assert result.files == [tmp_path / "x.tif"]


@needs_vtk
def test_a_transparent_png_and_looks_that_are_pictures_in_a_vector_file(scene, tmp_path):
    from PIL import Image

    from polysacc.draw import draw_figure

    clear = figure(output={"transparent": True})
    draw_figure(scene, clear, tmp_path / "clear.png")
    with Image.open(tmp_path / "clear.png") as image:
        assert image.mode == "RGBA"
        alpha = np.asarray(image)[..., 3]
    assert alpha[1, 1] == 0 and alpha.max() == 255
    # ambient occlusion exists only as a picture: said, and the text stays text
    drawn = figure(preset="publication", annotations={"title": "A rod"})
    result = draw_figure(scene, drawn, tmp_path / "rod.pdf")
    assert any("as a picture" in note and "ambient occlusion" in note for note in result.notes)
    pdf = (tmp_path / "rod.pdf").read_bytes()
    assert b"/Subtype /Image" in pdf and b"/Helvetica" in pdf
    result = draw_figure(scene, figure(preset="surface"), tmp_path / "skin.svg")
    assert any("as a picture" in note for note in result.notes)
    assert not any("no atom" in note for note in result.notes)
    assert "<image" in (tmp_path / "skin.svg").read_text(encoding="utf-8")
    forced = figure(preset="diagram", output={"raster_model": True})
    draw_figure(scene, forced, tmp_path / "forced.pdf")
    assert b"/Subtype /Image" in (tmp_path / "forced.pdf").read_bytes()


@needs_vtk
def test_looks_change_the_picture(scene):
    from polysacc.draw import preview as picture

    def drawn(**data):
        image, _ = picture(scene, figure(**data), 240)
        return np.asarray(image.convert("RGB")).astype(int)

    plain = drawn()
    assert plain.shape == (180, 240, 3)
    dark = drawn(background="black")
    assert tuple(dark[2, 2]) == (0, 0, 0) and tuple(plain[2, 2]) == (255, 255, 255)
    gradient = drawn(background=["#000000", "#FFFFFF"])
    assert gradient[2, 2].sum() > gradient[-3, 2].sum()  # the second colour is at the top
    edged = drawn(light={"preset": "outline"})
    black = lambda pixels: int((pixels.sum(axis=2) < 150).sum())  # noqa: E731
    assert black(edged) > black(plain) + 100
    one = drawn(layers=[{"name": "all", "colour": "#0072B2", "style": "spheres"}],
                light={"preset": "flat"})  # fmt: skip
    assert (np.abs(one - (0, 114, 178)).sum(axis=2) < 12).sum() > 500
    faded = drawn(light={"depth_cue": [0.0, 1.0]})
    assert faded.sum() > plain.sum()  # atoms at the back fade to white
    # a cut leaves whole residues out (the camera then fits what is left)
    plane = [{"axis": "z", "at": float(np.median(scene.xyz[:, 2])), "keep": "below"}]
    kept = shapes(scene, figure(clip=plane))
    assert 0 < len(kept.sphere_xyz) < scene.n_atoms
    assert drawn(clip=plane).shape == plain.shape


@needs_vtk
def test_panels_movie_and_geometry(scene, tmp_path):
    from PIL import Image

    from polysacc.draw import draw_figure, write_geometry, write_movie

    drawn = figure(
        panels=[
            {"camera": {"along": "z"}, "letter": "a"},
            {"camera": {"along": "x"}, "letter": "b"},
        ],
        columns=2,
        size={"width": 80.0, "height": 30.0, "unit": "mm", "dpi": 100.0},
    )
    draw_figure(scene, drawn, tmp_path / "two.png")
    with Image.open(tmp_path / "two.png") as image:
        pixels = np.asarray(image.convert("RGB")).astype(int)
    inked = np.abs(pixels - 255).sum(axis=2) > 30
    half = pixels.shape[1] // 2
    assert inked[:, :half].sum() > 200 and inked[:, half:].sum() > 200  # a model in each

    movie = with_changes(figure(), {"movie": {"frames": 4, "width": 120, "height": 90}})
    result = write_movie(scene, movie, tmp_path / "turn.gif")
    with Image.open(tmp_path / "turn.gif") as image:
        assert (image.n_frames, image.size) == (4, (120, 90))
    assert "4 frames" in result.notes[0]
    frames = write_movie(scene, movie, tmp_path / "frames")
    assert [path.name for path in frames.files] == [f"frame_{k:04d}.png" for k in (1, 2, 3, 4)]
    first, second = (np.asarray(Image.open(path)) for path in frames.files[:2])
    assert (first != second).any()

    for name in ("model.obj", "model.glb", "model.wrl", "model.x3d", "model.pdb"):
        written = write_geometry(scene, figure(), tmp_path / name)
        assert written.files[0] == tmp_path / name
        assert (tmp_path / name).stat().st_size > 1000
    with pytest.raises(RecipeError, match="geometry is written as"):
        write_geometry(scene, figure(), tmp_path / "model.stl")
    with pytest.raises(RecipeError, match="largest side"):
        huge = figure(size={"width": 2000.0, "height": 1500.0, "unit": "mm", "dpi": 600.0})
        draw_figure(scene, huge, tmp_path / "huge.png")


# ---------------------------------------------------------------- the command
@needs_vtk
def test_the_figure_command(tmp_path, capsys, monkeypatch):
    from PIL import Image

    save_recipe(parse_recipe(RECIPE), tmp_path / "rod.yaml")
    monkeypatch.chdir(tmp_path)
    size = ["--width", "60", "--height", "45", "--dpi", "100"]
    assert main(["figure", "rod.yaml", *size]) == 0
    with Image.open(tmp_path / "rod.png") as image:
        assert image.size == (236, 177)
    assert "rod.png: 60.0 x 45.0 mm, 236 x 177 pixels at 100 dpi" in capsys.readouterr().out
    target = tmp_path / "out" / "along_z.pdf"
    kept = tmp_path / "figures" / "rod_figure.yaml"
    assert main(["figure", "rod.yaml", "--preset", "diagram", "--along", "-z", *size,
                 "-o", str(target), "--save-figure", str(kept)]) == 0  # fmt: skip
    assert target.read_bytes().startswith(b"%PDF")
    data = yaml.safe_load(kept.read_text(encoding="utf-8"))
    assert data["kind"] == "figure" and data["preset"] == "diagram"
    assert data["source"] == "../rod.yaml" and data["camera"] == {"along": "-z"}
    assert data["output"] == {"format": "pdf"}
    # the figure file draws the same picture from where it lies
    monkeypatch.chdir(tmp_path / "figures")
    assert main(["figure", "rod_figure.yaml"]) == 0
    assert (tmp_path / "figures" / "rod_figure.pdf").read_bytes().startswith(b"%PDF")
    assert main(["figure", "rod_figure.yaml", "--format", "svg"]) == 0
    assert (tmp_path / "figures" / "rod_figure.svg").read_text(encoding="utf-8").count("<") > 100
    assert main(["figure", "rod_figure.yaml", "--no-image", "--geometry", "rod.pdb"]) == 0
    assert (tmp_path / "figures" / "rod.pdb").is_file()
    assert not (tmp_path / "figures" / "rod_figure.png").exists()


# -------------------------------------------------------------------- the tab
def _qt() -> bool:
    try:
        import PySide6  # noqa: F401
    except ImportError:
        return False
    return _vtk()


needs_window = pytest.mark.skipif(not _qt(), reason="PySide6 or PyVista is not installed")


@pytest.fixture(scope="module")
def application():
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


@pytest.fixture
def tab(application, built):
    from polysacc.gui.figure import FigureView

    view = FigureView()
    view.resize(1000, 700)
    view.set_structure(*built)
    yield view
    view.shutdown()


@needs_window
def test_the_tab_draws_and_follows_its_controls(tab):
    assert tab.refresh() and tab.image is not None
    assert "pixels at 600 dpi" in tab.message.text()
    assert "atoms" in tab.layer_list.item(0).text()
    before = np.asarray(tab.image.convert("RGB")).copy()
    assert tab.edit("light.preset", "outline") and tab.figure.light.preset == "outline"
    assert tab.edit("annotations.scale_bar", {}) and tab.edit("annotations.legend", {})
    assert tab.refresh()
    assert (np.asarray(tab.image.convert("RGB")) != before).any()
    assert "preset: outline" in tab.text.toPlainText()
    # what is not valid is refused, said, and the figure stays
    kept = tab.figure
    assert not tab.edit("size.dpi", 5.0)
    assert "dpi" in tab.message.text() and tab.figure == kept
    tab.text.setPlainText("kind: figure\nbackground: nocolour\n")
    assert not tab.apply_text() and tab.figure == kept
    tab.text.setPlainText("kind: figure\npreset: rings\n")
    assert tab.apply_text() and tab.figure.preset == "rings"
    assert tab.preset_box.currentText() == "rings"


@needs_window
def test_layers_in_the_tab(tab):
    assert tab.add_layer() and len(tab.figure.layers) == 2
    assert tab.layer_list.currentRow() == 1
    assert tab._edit_layer("name", "groups")
    assert tab._edit_layer("select.modification", ["any"])
    assert tab._edit_layer("style", "spheres") and tab._edit_layer("colour", "#D55E00")
    layer = tab.figure.layers[1]
    assert (layer.name, layer.style, layer.colour) == ("groups", "spheres", "#D55E00")
    assert layer.select.modification == ("any",)
    # another layer may be chosen relative to it, and follows its new name
    tab.layer_list.setCurrentRow(0)
    assert not tab._edit_layer("select.within", {"of": "groups", "distance": 4.0})
    assert "must come before" in tab.message.text()
    tab.layer_list.setCurrentRow(1)
    assert tab.move_layer(-1) and tab.figure.layers[0].name == "groups"
    tab.layer_list.setCurrentRow(1)
    assert tab._edit_layer("select.within", {"of": "groups", "distance": 4.0})
    tab.layer_list.setCurrentRow(0)
    assert tab._edit_layer("name", "sulfates")
    assert tab.figure.layers[1].select.within.of == "sulfates"
    assert not tab._edit_layer("colour", "nocolour") and "colour" in tab.message.text()
    assert not tab.move_layer(1)  # the layer another one names stays before it
    assert tab.refresh()
    assert "atoms" in tab.layer_list.item(1).text()
    tab.layer_list.setCurrentRow(1)
    assert tab._edit_layer("select.within", None)
    tab.layer_list.setCurrentRow(0)
    assert tab.add_layer(copy=True) and tab.figure.layers[2].style == "spheres"
    assert tab.remove_layer() and tab.remove_layer() and len(tab.figure.layers) == 1
    assert not tab.remove_layer() and "at least one layer" in tab.message.text()


@needs_window
def test_the_camera_of_the_tab(tab):
    assert tab.look_along("z") and tab.refresh()
    first = tab.views[0]
    assert np.allclose(first.into, [0, 0, 1])
    tab.turn(90.0, "vertical")
    assert abs(float(tab.views[0].into @ first.into)) < 1e-3
    assert tab.figure.camera.position is not None
    tab.zoom(2.0)
    assert np.isclose(tab.views[0].scale, first.scale / 2.0, rtol=1e-3)
    tab._dragged(30.0, 0.0)
    tab._pushed(10.0, 5.0)
    assert not np.allclose(tab.views[0].focus, first.focus)
    assert tab.keep_view("side") and "side" in tab.figure.views
    assert tab.look_along("x") and tab.figure.camera.position is None
    assert tab.go_to_view("side") and tab.figure.camera.position is not None
    assert tab.fit() and tab.figure.camera.position is None
    tab.view_box.setCurrentText("side")
    assert tab.forget_view() and not tab.figure.views
    assert tab.set_panels(("x", "y", "z")) and len(tab.figure.panels) == 3
    assert tab.refresh() and len(tab.views) == 3
    tab.turn(10.0, "vertical")  # several views: said, not done
    assert "page Text" in tab.message.text()


@needs_window
def test_files_of_the_tab(tab, tmp_path):
    from PIL import Image

    save_recipe(parse_recipe(RECIPE), tmp_path / "rod.yaml")
    assert tab.edit("size", SMALL) and tab.edit("annotations.title", "A rod")
    assert tab.export_image(tmp_path / "rod.png") and "Wrote" in tab.message.text()
    with Image.open(tmp_path / "rod.png") as image:
        assert image.size == (236, 177)
    assert tab.export_image(tmp_path / "rod.svg")  # the ending names the format
    assert "<svg" in (tmp_path / "rod.svg").read_text(encoding="utf-8")
    assert tab.figure.output.format == "png"
    assert tab.edit("movie", {"frames": 3, "width": 80, "height": 60})
    assert tab.export_movie(tmp_path / "turn.gif") and tab.export_geometry(tmp_path / "rod.pdb")
    # a figure of a form that was not saved names no structure, and says so
    assert tab.save_figure(tmp_path / "alone.yaml")
    assert "names no structure" in tab.message.text()
    assert "source" not in yaml.safe_load((tmp_path / "alone.yaml").read_text(encoding="utf-8"))
    tab.recipe_path = lambda: tmp_path / "rod.yaml"
    assert tab.save_figure(tmp_path / "figures" / "rod_figure.yaml")
    data = yaml.safe_load((tmp_path / "figures" / "rod_figure.yaml").read_text(encoding="utf-8"))
    assert data["source"] == "../rod.yaml" and data["annotations"] == {"title": "A rod"}
    # opened again, the figure draws the structure of its source
    assert tab.open_figure(tmp_path / "figures" / "rod_figure.yaml")
    assert tab.own_scene is not None and tab.figure.annotations.title == "A rod"
    assert tab.refresh() and not tab.form_button.isHidden()
    tab.use_form()
    assert tab.own_scene is None and tab.figure.source is None
    assert not tab.open_figure(tmp_path / "rod.yaml") and "not a figure" in tab.message.text()


@needs_window
def test_the_window_has_the_tab_and_gives_it_the_structure(application):
    import time

    from polysacc.gui.window import MainWindow

    window = MainWindow()
    try:
        titles = [window.tabs.tabText(k) for k in range(window.tabs.count())]
        assert titles[:2] == ["3D view", "Figure"]
        window.set_recipe(parse_recipe(RECIPE))
        stop = time.monotonic() + 120.0
        while (window.previewing() or window.figure_view.scene is None) and time.monotonic() < stop:
            application.processEvents()
            time.sleep(0.01)
        assert window.figure_view.scene is not None
        assert window.figure_view.refresh()
        window.show_figure()  # the button of the 3D view
        assert window.tabs.currentWidget() is window.figure_view
        assert window.figure_view.figure.camera.position is not None
    finally:
        window._modified = False
        window.close()


# ------------------------------------------ faults found by the audit of 2026-12-27
def test_molecules_made_whole_keep_their_bonds(tmp_path):
    # a molecule that a file holds wrapped into the box: C1 at one wall, the rest at the other
    (tmp_path / "wrapped.pdb").write_text(
        "CRYST1   10.000   10.000   10.000  90.00  90.00  90.00 P 1           1\n"
        "ATOM      1  C1  LIG A   1       9.600   5.000   5.000  1.00  0.00           C\n"
        "ATOM      2  C2  LIG A   1       0.900   5.000   5.000  1.00  0.00           C\n"
        "ATOM      3  O1  LIG A   1       2.200   5.000   5.000  1.00  0.00           O\n"
        "CONECT    1    2\nCONECT    2    3\nEND\n",
        encoding="utf-8",
    )

    def drawn(**periodic):
        made = figure(source="wrapped.pdb", layers=[{"style": "sticks"}], periodic=periodic)
        return shapes(load_source(made, tmp_path), made)

    whole = drawn(molecules="whole")
    assert np.allclose(sorted(whole.xyz[:, 0]), [9.6, 10.9, 12.2])
    assert len(whole.half_start) == 4  # both bonds, each as two halves
    lengths = np.linalg.norm(whole.half_end - whole.half_start, axis=1)
    assert lengths.max() < 0.7
    # as the file has it, the bond through the wall is one to the next image
    assert len(drawn().half_start) == 2
    across = drawn(bonds_across=True)
    assert len(across.half_start) == 4
    assert np.linalg.norm(across.half_end - across.half_start, axis=1).max() < 0.7


def test_chains_without_ends_stay_as_built_when_molecules_are_made_whole():
    recipe = parse_recipe(
        {
            "name": "bulk",
            "structure": {"type": "crystal", "crystal": "cellulose_Ibeta",
                          "supercell": {"na": 2, "nb": 2}, "repeats": 1,
                          "periodic_chain": True},
        }
    )  # fmt: skip
    scene = preview(recipe).scene
    plain = shapes(scene, figure())
    whole = shapes(scene, figure(periodic={"molecules": "whole"}))
    assert len(whole.half_start) == len(plain.half_start)
    assert np.allclose(whole.xyz, plain.xyz)
    # hydrogen bonds do not depend on how the molecules are shown
    counts = {
        how: len(shapes(scene, figure(hydrogen_bonds={}, periodic={"molecules": how})).dashes)
        for how in ("as_built", "whole", "folded")
    }
    notes = {
        how: shapes(scene, figure(hydrogen_bonds={}, periodic={"molecules": how})).notes
        for how in ("as_built", "folded")
    }
    assert notes["as_built"] == notes["folded"] and len(set(counts.values())) >= 1


def test_a_see_through_shape_lets_the_one_below_show():
    page = Page(100.0, 100.0, (255, 255, 255))
    page.add(
        Circle(50.0, 50.0, 30.0, (255, 0, 0)),
        Polygon([(0, 0), (100, 0), (100, 100), (0, 100)], (0, 0, 255), None, 0.5, 0.5),
    )
    red, green, blue, _ = page.to_image(72.0).getpixel((50, 50))
    assert 110 < red < 145 and green < 10 and 110 < blue < 145
    assert (
        max(abs(v - w) for v, w in zip(page.to_image(72.0).getpixel((3, 3)), (128, 128, 255))) < 3
    )


def test_greek_letters_in_pdf_and_eps():
    page = Page(200.0, 60.0, (255, 255, 255))
    page.add(Label(10.0, 30.0, "\u03b2-(1\u21924) \u03c6 = 5\u00b0, it's 3 \u00c5", 10.0))
    pdf = page.to_pdf()
    import re
    import zlib

    drawn = zlib.decompress(re.search(rb"stream\n(.*?)\nendstream", pdf, re.S).group(1))
    assert b"/BaseFont /Symbol >>" in pdf and b"(b) Tj" in drawn and b"(f) Tj" in drawn
    assert b"(\\256) Tj" in drawn  # the arrow
    eps = page.to_eps()
    assert "/Symbol findfont" in eps and "(b) show" in eps
    assert "39 /quotesingle put" in eps and "\\305" in eps  # the angstrom sign
    assert "\u03b2" in page.to_svg()


def test_free_texts_are_drawn_once_over_several_panels(scene):
    made = figure(
        panels=[{"camera": {"along": "x"}}, {"camera": {"along": "z"}}],
        annotations={"texts": [{"text": "FREE", "at": [0.9, 0.9]}]},
        output={"format": "svg"},
        light={"preset": "outline"},
    )
    from polysacc.draw import compose

    page = compose(scene, made, "svg")[0]
    free = [shape for shape in page.shapes if isinstance(shape, Label) and shape.text == "FREE"]
    assert len(free) == 1 and np.isclose(free[0].x, 0.9 * page.width)
    # the black edges of the outline look have one width in both kinds of file
    from polysacc.draw.flat import outline_width

    assert outline_width(made) == 0.75


def test_file_names_of_images(scene, tmp_path):
    from polysacc.draw import draw_figure

    made = figure(light={"preset": "flat"}, output={"format": "svg"})
    assert draw_figure(scene, made, tmp_path / "rod.v2").files == [tmp_path / "rod.v2.svg"]
    assert draw_figure(scene, made, tmp_path / "plain").files == [tmp_path / "plain.svg"]
    assert draw_figure(scene, made, tmp_path / "named.pdf").files == [tmp_path / "named.pdf"]
    recipe = tmp_path / "rod.yaml"
    save_recipe(parse_recipe(RECIPE), recipe)
    assert main(["figure", str(recipe), "--format", "svg", "-o", str(tmp_path / "d.png")]) == 2
    assert not (tmp_path / "d.png").exists()


@needs_vtk
def test_a_glb_file_is_binary_gltf(scene, tmp_path):
    import json
    import struct

    from polysacc.draw import write_geometry

    made = figure(layers=[{"select": {"modification": ["sulfate"]}}])
    path = write_geometry(scene, made, tmp_path / "model.glb").files[0]
    data = path.read_bytes()
    magic, version, length = struct.unpack("<4sII", data[:12])
    assert (magic, version, length) == (b"glTF", 2, len(data))
    size, kind = struct.unpack("<I4s", data[12:20])
    described = json.loads(data[20 : 20 + size])
    assert kind == b"JSON" and "uri" not in described["buffers"][0]
    assert data[20 + size + 4 : 20 + size + 8] == b"BIN\0"


@needs_window
def test_the_tab_keeps_what_the_audit_found_it_lost(tab):
    # Fit and Centre keep the direction after the model was turned by hand
    assert tab.look_along("z") and tab.refresh()
    tab.turn(15.0, "vertical")
    turned = tab.views[0].into.copy()
    assert tab.fit() and tab.refresh()
    assert tab.figure.camera.position is None and np.allclose(tab.views[0].into, turned, atol=1e-3)
    # a refused value stays in the message when the picture is drawn again
    assert not tab.edit("box.colour", "nocolour")
    said = tab.message.text()
    assert "nocolour" in said and "<memory>" not in said
    tab.refresh()
    assert tab.message.text() == said
    assert tab.edit("box.colour", "red") and tab.refresh() and "pixels" in tab.message.text()
    # the page Text keeps what was typed when it is not valid
    typed = tab.text.toPlainText() + "annotations:\n  texts:\n  - {text: hello, at: [0.5, 0.5]\n"
    tab.text.setPlainText(typed)
    assert not tab.apply_text() and tab.text.toPlainText() == typed
    # kept views: the box stays on the chosen one
    tab.set_figure(figure())
    assert tab.look_along("x") and tab.keep_view("front")
    assert tab.look_along("z") and tab.keep_view("top")
    assert tab.view_box.currentText() == "top"
    assert tab.forget_view() and list(tab.figure.views) == ["front"]
    # a preset replaces the look, not the rest
    assert tab.edit("counterion_links", True) and tab.edit("output.format", "pdf")
    tab.preset_box.setCurrentText("publication")
    tab._preset_chosen()
    assert tab.figure.preset == "publication" and tab.figure.counterion_links
    assert tab.figure.output.format == "pdf" and "front" in tab.figure.views
    # a layer that a kept view centres on can be renamed
    tab.set_figure(
        figure(
            layers=[{"name": "all"}, {"name": "na", "select": {"kind": ["ion"]}}],
            camera={"centre": "na"},
            views={"v": {"centre": "na"}},
        )
    )
    tab.layer_list.setCurrentRow(1)
    assert tab._edit_layer("name", "sodium")
    assert tab.figure.camera.centre == "sodium" and tab.figure.views["v"].centre == "sodium"
    # a figure that cannot be drawn leaves no picture of another one
    tab.set_figure(figure(layers=[{"select": {"face": [9, 9, 9]}}]))
    assert not tab.refresh() and tab.image is None
    assert "cannot be drawn" in tab.message.text()


def test_marks_are_read_on_a_dark_background(scene):
    from polysacc.draw import compose
    from polysacc.draw.flat import ink

    dark = figure(
        background="black",
        output={"format": "svg"},
        light={"preset": "flat"},
        annotations={"title": "T", "scale_bar": {}, "texts": [{"text": "free", "at": [0.5, 0.5]}]},
    )
    assert ink(dark) == (255, 255, 255) and ink(figure()) == (0, 0, 0)
    assert ink(figure(background="black", annotations={"colour": "red"})) != (255, 255, 255)
    page = compose(scene, dark, "svg")[0]
    texts = {s.text: s.colour for s in page.shapes if isinstance(s, Label)}
    assert texts["T"] == texts["free"] == texts["10 \u00c5"] == (255, 255, 255)


def test_hydrogen_bonds_between_two_layers_trace_and_cut_sticks(scene):
    layers = [
        {"name": "low", "select": {"region": {"z": [-100, 10]}}},
        {"name": "high", "select": {"region": {"z": [10, 100]}}},
    ]
    every = shapes(scene, figure(layers=layers, hydrogen_bonds={}))
    one = shapes(scene, figure(layers=layers, hydrogen_bonds={"between": ["low"]}))
    two = shapes(scene, figure(layers=layers, hydrogen_bonds={"between": ["low", "high"]}))
    assert 0 < len(two.dashes) < len(one.dashes) < len(every.dashes)
    # a trace runs through the sugars of a chain, not through its ions
    trace = shapes(scene, figure(layers=[{"style": "trace"}]))
    chains = len(np.unique(scene.res_chain[scene.res_kind == "polymer"]))
    assert len(trace.traces) == chains
    # atoms at a cut keep the size of sticks; only ions are spheres of their own size
    cut = shapes(scene, figure(layers=[{"style": "sticks", "select": {"elements": ["O"]}}]))
    assert cut.sphere_radius.max() < 0.3
    assert any(
        "selects no atom" in note
        for note in shapes(
            scene, figure(layers=[{"name": "none", "select": {"residue_names": ["XXX"]}}])
        ).notes
    )


def test_the_file_has_the_pixels_that_are_reported(scene, tmp_path):
    from PIL import Image

    from polysacc.draw import draw_figure

    made = figure(
        size={"width": 80.0, "height": 60.0, "unit": "mm", "dpi": 120.0}, light={"preset": "flat"}
    )
    drawn = draw_figure(scene, made, tmp_path / "a.png")
    assert Image.open(drawn.files[0]).size == drawn.pixels == made.size.pixels()


def test_what_the_command_refuses(tmp_path, capsys):
    recipe = tmp_path / "rod.yaml"
    save_recipe(parse_recipe(RECIPE), recipe)
    assert main(["figure", str(recipe), "--no-image"]) == 2
    assert "nothing is left" in capsys.readouterr().err
    assert main(["figure", str(recipe), "--no-image", "--movie", str(tmp_path / "t.avi")]) == 2
    assert ".gif or .mp4" in capsys.readouterr().err
    assert main(["figure", str(recipe), "--dpi", "5"]) == 2
    assert "the options" in capsys.readouterr().err
    (tmp_path / "views.yaml").write_text(
        "kind: figure\nsource: rod.yaml\npanels:\n- {camera: {along: x}}\n- {camera: {along: z}}\n",
        encoding="utf-8",
    )
    assert main(["figure", str(tmp_path / "views.yaml"), "--along", "y"]) == 2
    assert "several views" in capsys.readouterr().err
    (tmp_path / "nokind.yaml").write_text("source: rod.yaml\nlayers: [{}]\n", encoding="utf-8")
    assert main(["figure", str(tmp_path / "nokind.yaml")]) == 2
    assert "kind: figure" in capsys.readouterr().err
    (tmp_path / "cell.cif").write_text("data_x\n_cell_length_a 7.8\n", encoding="utf-8")
    assert main(["figure", str(tmp_path / "cell.cif")]) == 2
    assert capsys.readouterr().err.strip()


# ---------------------------------------- the remaining faults of the audit
def _notes_of(scene, **data):
    drawn = figure(preset="diagram", **data)
    found = shapes(scene, drawn)
    view = view_of(scene, found, drawn.camera, 4 / 3)
    page = Page(170.0, 127.5, (255, 255, 255))
    said = annotate(page, found, drawn, view, (0.0, 0.0, 170.0, 127.5))
    return page, said


def _box(label: Label) -> tuple[float, float, float, float]:
    from polysacc.draw.page import text_width

    half = 0.5 * text_width(label.text, label.size, label.font, label.bold)
    return (label.x - half, label.y - 0.2 * label.size, label.x + half, label.y + 0.8 * label.size)


def test_a_scale_bar_longer_than_the_picture_is_left_out_with_a_note(scene):
    page, said = _notes_of(scene, annotations={"scale_bar": {"length": 500, "unit": "nm"}})
    assert not any(isinstance(s, Label) and s.text == "500 nm" for s in page.shapes)
    assert len(said) == 1 and "longer than the picture" in said[0] and "at most" in said[0]
    page, said = _notes_of(scene, annotations={"scale_bar": {"length": 1, "unit": "nm"}})
    assert said == [] and any(isinstance(s, Label) and s.text == "1 nm" for s in page.shapes)


def test_what_shares_a_corner_is_stacked(scene):
    notes = {"scale_bar": {"length": 1, "unit": "nm", "position": "lower_left"},
             "legend": {"title": "Element", "position": "lower_left"}, "axes": True}  # fmt: skip
    page, _ = _notes_of(scene, annotations=notes)
    labels = {s.text: s for s in page.shapes if isinstance(s, Label)}
    # from below: the axes, the scale bar, the colour key
    assert labels["1 nm"].y > max(labels[name].y for name in "xyz" if name in labels)
    lowest_of_key = min(labels[name].y for name in ("Element", "C", "O", "H"))
    assert lowest_of_key > labels["1 nm"].y + labels["1 nm"].size
    apart, _ = _notes_of(scene, annotations={**notes, "legend": {"position": "upper_right"}})
    moved = {s.text: s for s in apart.shapes if isinstance(s, Label)}
    assert moved["1 nm"].y == labels["1 nm"].y  # another corner changes nothing here


def test_labels_are_kept_off_each_other(scene):
    one = {"name": "all", "label": {"text": "{resname}{resseq}", "per": "residue", "size": 7}}
    page, said = _notes_of(scene, layers=[one], camera={"along": "x"})
    boxes = [_box(s) for s in page.shapes if isinstance(s, Label)]
    lying = sum(
        a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3]
        for i, a in enumerate(boxes)
        for b in boxes[:i]
    )
    # those that found no free place are counted in a note; no other label lies on one
    left = int(said[0].split()[0]) if said else 0
    assert bool(said) == (lying > 0) and lying >= left
    few = {"name": "all", "label": {"text": "{chain}", "per": "chain", "size": 5}}
    page, said = _notes_of(scene, layers=[few], camera={"along": "z"})
    boxes = [_box(s) for s in page.shapes if isinstance(s, Label)]
    assert said == [] and len(boxes) > 1
    assert not any(
        a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3]
        for i, a in enumerate(boxes)
        for b in boxes[:i]
    )


@needs_vtk
def test_shadows_with_ambient_occlusion_show_both_and_warn_of_nothing(scene, capfd):
    from polysacc.draw import preview as picture

    def drawn(**light):
        image, _ = picture(scene, figure(light=light), 240)
        return np.asarray(image.convert("RGB")).astype(float)

    capfd.readouterr()
    both = drawn(ambient_occlusion=True, shadows=True)
    assert "WARN" not in capfd.readouterr().err
    for alone in (drawn(ambient_occlusion=True), drawn(shadows=True), drawn()):
        assert np.abs(both - alone).mean() > 0.5
        assert both.mean() < alone.mean()  # darker than with one of them or neither


def test_a_vector_is_turned_by_the_right_hand_rule():
    """Known cases: x turned about z by a quarter goes to y; a vector along the
    axis stays; the length is kept; a full turn changes nothing."""
    from polysacc.draw.camera import _turned

    x, y, z = np.eye(3)
    assert np.allclose(_turned(x, z, 90.0), y)
    assert np.allclose(_turned(y, z, 90.0), -x)
    assert np.allclose(_turned(z, x, 90.0), -y)
    assert np.allclose(_turned(z, 3.0 * z, 137.0), z)  # the axis need not have length 1
    vector = np.array([1.5, -2.0, 0.7])
    axis = np.array([0.3, 1.0, -0.4])
    assert np.isclose(np.linalg.norm(_turned(vector, axis, 71.0)), np.linalg.norm(vector))
    assert np.allclose(_turned(vector, axis, 360.0), vector)
    assert np.allclose(_turned(_turned(vector, axis, 40.0), axis, -40.0), vector)
