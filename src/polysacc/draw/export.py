"""Draw a figure into a file: an image (PNG, JPEG, TIFF, PDF, SVG, EPS), a
movie of the turning model, or the geometry for another program."""

from __future__ import annotations

import json
import math
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

import numpy as np
from PIL import Image as PilImage

from polysacc.draw.camera import View, view_of
from polysacc.draw.flat import (
    MOST_VECTOR_SHAPES,
    Area,
    annotate,
    background_colour,
    count_shapes,
    free_marks,
    model_shapes,
    outline_width,
    title_strip,
)
from polysacc.draw.geometry import Shapes, shapes
from polysacc.draw.page import Page, Picture
from polysacc.recipe.figure import (
    FORMATS,
    GEOMETRY_FORMATS,
    MOVIE_FORMATS,
    Figure,
    Panel,
    colour_value,
)
from polysacc.recipe.figure_data import format_layers_pdb
from polysacc.recipe.model import RecipeError
from polysacc.recipe.scene import Scene

VECTOR = ("pdf", "svg", "eps")
ENDINGS = {
    "png": ".png",
    "jpeg": ".jpg",
    "tiff": ".tif",
    "pdf": ".pdf",
    "svg": ".svg",
    "eps": ".eps",
}
# along a side; what a graphics card draws in one piece (16000 gave black
# pictures without an error on the card this was written with)
MOST_PIXELS = 12000
NEEDS_VTK = (
    "this picture needs the drawing library: install it with  pip install polysacc[gui]  "
    "(a figure with the preset 'diagram', written as PDF, SVG or EPS, is drawn without it)"
)


@dataclass
class Drawn:
    """What was written, and what the reader of the picture should know."""

    files: list[Path] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    pixels: tuple[int, int] | None = None


def format_of(path: Path | str) -> str | None:
    """The format a file name asks for, from its ending."""
    ending = Path(path).suffix.lower().lstrip(".")
    return {"jpg": "jpeg", "tif": "tiff", "wrl": "vrml", "glb": "gltf"}.get(ending, ending) or None


def _panels(figure: Figure) -> list[Panel]:
    if figure.panels:
        return list(figure.panels)
    return [
        Panel(
            camera=figure.camera, letter=figure.annotations.letter, title=figure.annotations.title
        )
    ]


def _grid(figure: Figure) -> tuple[int, int]:
    count = len(_panels(figure))
    columns = min(figure.columns, count)
    return math.ceil(count / columns), columns


def _areas(figure: Figure, width: float, height: float) -> list[Area]:
    """The part of the page of each panel, from the upper left, row by row."""
    rows, columns = _grid(figure)
    w, h = width / columns, height / rows
    return [
        ((k % columns) * w, height - (k // columns + 1) * h, w, h)
        for k in range(len(_panels(figure)))
    ]


def needs_picture(figure: Figure, found: Shapes) -> str | None:
    """Why the model of this figure cannot be vector shapes (None: it can)."""
    if figure.light.ambient_occlusion or figure.light.shadows:
        return "ambient occlusion and shadows exist only as a picture"
    if any(layer.surface is not None and layer.show for layer in figure.layers):
        return "a molecular surface is drawn only as a picture"
    if any(panel.camera.projection == "perspective" for panel in _panels(figure)):
        return "a perspective view is drawn only as a picture"
    count = count_shapes(found) * len(_panels(figure))
    if count > MOST_VECTOR_SHAPES:
        return f"the model has {count:,} shapes, too many for a vector file that can be edited"
    return None


def _plotter(pixels: tuple[int, int]) -> Any:
    try:
        import pyvista as pv
    except ImportError as error:
        raise RecipeError(NEEDS_VTK) from error
    return pv.Plotter(off_screen=True, window_size=list(pixels), lighting="light kit")


def _views(scene: Scene, found: Shapes, figure: Figure, width: float, height: float) -> list[View]:
    """The view of each panel. A camera that fits the model leaves the line
    of the title and the panel letter free."""
    views = []
    for panel, area in zip(_panels(figure), _areas(figure, width, height)):
        view = view_of(scene, found, panel.camera, area[2] / area[3])
        strip = title_strip(figure, panel.letter, panel.title)
        fitted = panel.camera.position is None and panel.camera.scale is None
        if strip and fitted and area[3] > 2.0 * strip:
            scale = view.scale * area[3] / (area[3] - strip)
            shift = strip / 2.0 * (2.0 * scale / area[3])  # half the strip, in angstrom
            view = replace(view, scale=scale, focus=view.focus + view.up * shift)
        views.append(view)
    return views


def with_outlines(image: Any, depth: Any, width: float, step: float) -> Any:
    """Black edges where the depth of a picture jumps: around every shape and
    where one lies before another. ``image``: (H, W, 4) values; ``depth``: the
    distance of each pixel from the camera in angstrom (NaN: background);
    ``width``: of the edge in pixels; ``step``: angstrom per pixel."""
    from scipy.ndimage import binary_dilation

    far = np.where(np.isnan(depth), np.inf, depth)
    jump = max(0.45, 4.0 * step)
    edge = np.zeros(far.shape, dtype=bool)
    with np.errstate(invalid="ignore"):
        # the pixel behind a jump becomes the edge, so shapes keep their size
        edge[:, 1:] |= far[:, 1:] - far[:, :-1] > jump
        edge[:, :-1] |= far[:, :-1] - far[:, 1:] > jump
        edge[1:, :] |= far[1:, :] - far[:-1, :] > jump
        edge[:-1, :] |= far[:-1, :] - far[1:, :] > jump
    grow = round(width) - 1
    if grow > 0:
        edge = binary_dilation(edge, iterations=grow)
    result = np.array(image)
    result[edge] = (0, 0, 0, 255)
    return result


@contextmanager
def _quiet(wanted: bool) -> Iterator[None]:
    """Keep VTK from writing warnings while a picture is taken. Shadows
    together with ambient occlusion make it warn of a frame buffer that is not
    bound at every pass; the picture holds both all the same
    (``tests/test_figure_draw.py`` compares it with the pictures of each alone)."""
    if not wanted:
        yield
        return
    from vtkmodules.vtkCommonCore import vtkLogger, vtkObject

    before = vtkLogger.GetCurrentVerbosityCutoff()
    shown = vtkObject.GetGlobalWarningDisplay()
    vtkLogger.SetStderrVerbosity(vtkLogger.VERBOSITY_OFF)
    vtkObject.GlobalWarningDisplayOff()
    try:
        yield
    finally:
        vtkLogger.SetStderrVerbosity(before)
        vtkObject.SetGlobalWarningDisplay(shown)


class Stage:
    """One view of a model in 3D, kept so that it can be looked at from
    another side without painting it again."""

    def __init__(self, scene: Scene, found: Shapes, figure: Figure, pixels: tuple[int, int],
                 points: float, quick: bool = False) -> None:  # fmt: skip
        from polysacc.draw.solid import set_background

        self.figure, self.found, self.scene = figure, found, scene
        self.pixels, self.points, self.quick = pixels, points, quick
        self.edge = outline_width(figure)
        # edges are drawn at twice the size and scaled down, which smooths them
        self.over = 2 if self.edge and not quick and 2 * max(pixels) <= MOST_PIXELS else 1
        self.plotter = _plotter((pixels[0] * self.over, pixels[1] * self.over))
        set_background(self.plotter, figure)
        self.painted = False

    def shot(self, view: View, transparent: bool = False) -> Any:
        """The picture from a view (RGBA, of the size asked for)."""
        from polysacc.draw.solid import paint, set_camera

        if not self.painted or (self.figure.light.depth_cue is not None and not self.quick):
            paint(self.plotter, self.scene, self.found, self.figure, view,
                  self.points * self.over, self.quick)  # fmt: skip
            self.painted = True
        else:
            set_camera(self.plotter, view)
        light = self.figure.light
        with _quiet(light.shadows and light.ambient_occlusion and not self.quick):
            self.plotter.render()
            image = np.asarray(
                self.plotter.screenshot(return_img=True, transparent_background=transparent)
            )
        if image.shape[2] == 3:
            image = np.dstack([image, np.full(image.shape[:2], 255, dtype=np.uint8)])
        if self.edge:
            depth = -np.asarray(self.plotter.get_image_depth(fill_value=np.nan))
            if depth.shape == image.shape[:2]:
                step = 2.0 * view.scale / image.shape[0]
                # an edge is never wider than a third of the thinnest stick
                radii = np.concatenate([self.found.sphere_radius, self.found.half_radius])
                thinnest = float(np.min(radii[radii > 0])) / step if (radii > 0).any() else 1e9
                width = min(self.edge * self.points * self.over, max(0.6 * thinnest, 1.0))
                image = with_outlines(image, depth, width, step)
        picture = PilImage.fromarray(image, "RGBA")
        if picture.size != self.pixels:
            picture = picture.resize(self.pixels, PilImage.Resampling.LANCZOS)
        return picture

    def close(self) -> None:
        self.plotter.close()


def model_picture(
    scene: Scene,
    found: Shapes,
    figure: Figure,
    views: list[View],
    pixels: tuple[int, int],
    transparent: bool = False,
    keep: list[Stage] | None = None,
) -> Any:
    """The model of every panel as one picture of ``pixels`` (RGBA), drawn in
    3D. ``keep``: the stages of an earlier call, which are used again where
    they fit and left open."""
    if max(pixels) > MOST_PIXELS:
        raise RecipeError(
            f"the image would be {pixels[0]} x {pixels[1]} pixels; the largest side that can be "
            f"drawn is {MOST_PIXELS}. Lower size.dpi or the size"
        )
    inches = figure.size.inches()
    points = pixels[1] / (inches[1] * 72.0)
    picture = PilImage.new("RGBA", pixels, (0, 0, 0, 0))
    areas = _areas(figure, float(pixels[0]), float(pixels[1]))
    for number, (view, area) in enumerate(zip(views, areas)):
        left, right = round(area[0]), round(area[0] + area[2])
        top, bottom = round(pixels[1] - area[1] - area[3]), round(pixels[1] - area[1])
        size = (right - left, bottom - top)
        stage = keep[number] if keep is not None and number < len(keep) else None
        if stage is not None and stage.pixels != size:
            stage.close()
            stage = None
        if stage is None:
            stage = Stage(scene, found, figure, size, points)
            if keep is not None:
                keep[number : number + 1] = [stage]
        try:
            picture.paste(stage.shot(view, transparent), (left, top))
        finally:
            if keep is None:
                stage.close()
    return picture


def compose(
    scene: Scene,
    figure: Figure,
    form: str,
    pixels: tuple[int, int] | None = None,
    views: list[View] | None = None,
    found: Shapes | None = None,
    keep: list[Stage] | None = None,
) -> tuple[Page, Any, list[str], list[View]]:
    """The page of a figure for a format: the shapes on it, the picture under
    it (None when the model is shapes too), notes for the user, and the view
    of each panel."""
    found = found or shapes(scene, figure)
    notes = list(found.notes)
    shown = [found.drawing.masks[layer.name] for layer in figure.layers if layer.show]
    if not any(mask.any() for mask in shown):
        notes.append("the layers select no atom: the picture is empty")
    inches = figure.size.inches()
    width, height = inches[0] * 72.0, inches[1] * 72.0
    pixels = pixels or figure.size.pixels()
    transparent = figure.background == "transparent" or figure.output.transparent
    areas = _areas(figure, width, height)
    views = views or _views(scene, found, figure, width, height)
    page = Page(width, height, None if transparent else background_colour(figure))
    picture: Any = None
    why = needs_picture(figure, found)
    if form in VECTOR and not figure.output.raster_model and why is None:
        if not isinstance(figure.background, str):  # a gradient, as a small picture stretched
            bottom, top = (np.array(colour_value(c), dtype=float) for c in figure.background)
            share = np.linspace(1.0, 0.0, 256)[:, None, None]
            blend = np.round(top * share + bottom * (1 - share)).astype(np.uint8)
            page.add(Picture(blend.repeat(2, axis=1), 0.0, 0.0, width, height))
        for view, area in zip(views, areas):
            page.add(*model_shapes(found, figure, view, area))
    else:
        if form in VECTOR and not figure.output.raster_model and why:
            notes.append(
                f"the model is in the file as a picture ({why}); text and lines are vector shapes"
            )
        picture = model_picture(scene, found, figure, views, pixels, transparent, keep)
        if form in VECTOR:
            page.add(Picture(np.asarray(picture), 0.0, 0.0, width, height))
    panels = _panels(figure)
    for number, (view, area, panel) in enumerate(zip(views, areas, panels)):
        last = number == len(panels) - 1  # the colour key is drawn once, in the last panel
        letter, title = panel.letter or "", panel.title or ""
        for note in annotate(page, found, figure, view, area, letter, title, last, free=False):
            if note not in notes:
                notes.append(note)
    free_marks(page, figure)
    if figure.annotations.scale_bar is not None and any(view.perspective for view in views):
        notes.append("with perspective a scale bar holds only at the depth of the focus")
    return page, picture, notes, views


class Previewer:
    """Pictures of a figure while it is changed. What a change leaves as it
    was (the shapes, the painted model) is kept, so that turning the model
    takes one shot."""

    def __init__(self) -> None:
        self._key: Any = None
        self._found: Shapes | None = None
        self._stages: list[Stage] = []

    def picture(
        self, scene: Scene, figure: Figure, width: int
    ) -> tuple[Any, list[str], list[View]]:
        """The figure as a picture ``width`` pixels wide (as its format shows
        the model: painted in 3D, or as flat shapes), notes, and the views."""
        inches = figure.size.inches()
        pixels = (width, max(round(width * inches[1] / inches[0]), 1))
        kept = figure.model_dump(mode="json", exclude={"camera", "views", "output", "movie"})
        key = (id(scene), json.dumps(kept, sort_keys=True, default=str))
        if key != self._key or self._found is None:
            self.close()
            self._found = shapes(scene, figure)
            self._key = key
        form = figure.output.format
        page, picture, notes, views = compose(
            scene, figure, form, pixels, found=self._found, keep=self._stages
        )
        if picture is not None and form in VECTOR:
            picture = None  # it is on the page already
        return page.to_image(pixels[0] / inches[0], over=picture), notes, views

    @property
    def found(self) -> Shapes | None:
        """What the last picture drew (None before the first)."""
        return self._found

    def close(self) -> None:
        for stage in self._stages:
            stage.close()
        self._stages = []
        self._key = None
        self._found = None


def preview(scene: Scene, figure: Figure, width: int = 900) -> tuple[Any, list[str]]:
    """The figure as a picture ``width`` pixels wide, for a look before it is
    written."""
    drawer = Previewer()
    try:
        image, notes, _ = drawer.picture(scene, figure, width)
    finally:
        drawer.close()
    return image, notes


def draw_figure(scene: Scene, figure: Figure, path: Path | str) -> Drawn:
    """Write the image of a figure. The format is that of ``figure.output``
    unless the ending of ``path`` names another; a name without the ending
    of an image format gets that of the format."""
    path = Path(path)
    named = format_of(path)
    form = named if named in FORMATS else figure.output.format
    if named not in FORMATS:
        path = path.with_name(path.name + ENDINGS[form])
    pixels = figure.size.pixels()
    dpi = figure.size.dpi
    page, picture, notes, _ = compose(scene, figure, form)
    path.parent.mkdir(parents=True, exist_ok=True)
    if form == "svg":
        path.write_text(page.to_svg(), encoding="utf-8", newline="\n")
    elif form == "pdf":
        path.write_bytes(page.to_pdf())
    elif form == "eps":
        if picture is not None and page.background is None:
            notes.append("EPS has no transparency for a picture: its background is white")
        path.write_text(page.to_eps(), encoding="latin-1", errors="replace", newline="\n")
    else:
        image = page.to_image(pixels[0] / figure.size.inches()[0], over=picture, size=pixels)
        if form == "jpeg" or (form in ("png", "tiff") and page.background is not None):
            fill = (255, 255, 255) if page.background is None else background_colour(figure)
            flat = PilImage.new("RGB", image.size, fill)
            flat.paste(image, mask=image.split()[3])
            image = flat
        if form == "jpeg":
            if page.background is None:
                notes.append("JPEG has no transparency: the background is white")
            image.save(path, "JPEG", quality=figure.output.quality, dpi=(dpi, dpi), subsampling=0)
        elif form == "tiff":
            image.save(path, "TIFF", compression="tiff_lzw", dpi=(dpi, dpi))
        else:
            image.save(path, "PNG", dpi=(dpi, dpi))
    width, height = figure.size.inches()
    notes.insert(
        0,
        f"{path.name}: {width * 25.4:.1f} x {height * 25.4:.1f} mm"
        + (
            f", {pixels[0]} x {pixels[1]} pixels at {dpi:g} dpi"
            if form not in VECTOR or picture is not None
            else ", vector shapes"
        ),
    )
    return Drawn([path], notes, pixels)


def write_movie(scene: Scene, figure: Figure, path: Path | str) -> Drawn:
    """A turn of the model as an animated GIF, an MP4 file (needs the package
    imageio with ffmpeg) or numbered PNG frames in a folder."""
    path = Path(path)
    form = format_of(path) if format_of(path) in ("gif", "mp4") else "frames"
    if form == "frames" and path.suffix:
        raise RecipeError(
            f"{path.name}: a movie is written as .gif or .mp4, or as numbered frames into a "
            "folder (a name without an ending)"
        )
    movie = figure.movie
    pixels = (movie.width, movie.height)
    single = figure.model_copy(update={"panels": ()})
    found = shapes(scene, single)
    inches = (movie.width / 100.0, movie.height / 100.0)  # the page of a frame: 100 dpi
    width, height = inches[0] * 72.0, inches[1] * 72.0
    first = view_of(scene, found, single.camera, movie.width / movie.height)
    low, high = found.bounds()  # the model stays inside the frame all the way round
    reach = 0.52 * float(np.linalg.norm(high - low))
    first = replace(first, scale=max(first.scale, reach, reach * movie.height / movie.width))
    stage = Stage(scene, found, single, pixels, pixels[1] / height)
    frames = []
    try:
        for number in range(movie.frames):
            view = first.turned(movie.degrees * number / movie.frames, movie.axis)
            page = Page(width, height, None)
            annotate(page, found, single, view)
            frames.append(page.to_image(100.0, over=stage.shot(view)).convert("RGB"))
    finally:
        stage.close()
    path.parent.mkdir(parents=True, exist_ok=True)
    notes = [
        f"{movie.frames} frames of {movie.width} x {movie.height} pixels, "
        f"{movie.degrees:g} degrees about the {movie.axis} axis"
    ]
    if form == "gif":
        frames[0].save(
            path,
            save_all=True,
            append_images=frames[1:],
            loop=0,
            duration=max(round(1000.0 / movie.fps), 20),
            optimize=False,
        )
        return Drawn([path], notes)
    if form == "mp4":
        try:
            import imageio.v2 as imageio  # type: ignore[import-not-found]

            with imageio.get_writer(path, fps=movie.fps, macro_block_size=None) as writer:
                for frame in frames:
                    writer.append_data(np.asarray(frame))
        except (ImportError, ValueError, OSError) as error:
            raise RecipeError(
                "an MP4 file needs the package imageio with ffmpeg (pip install "
                f"imageio[ffmpeg]): {error}. A GIF file or numbered frames (a folder name "
                "without ending) need nothing else"
            ) from error
        return Drawn([path], notes)
    path.mkdir(parents=True, exist_ok=True)
    files = []
    for number, frame in enumerate(frames, start=1):
        files.append(path / f"frame_{number:04d}.png")
        frame.save(files[-1], "PNG")
    return Drawn(files, notes)


def _binary_gltf(text: str) -> bytes:
    """A glTF file whose data are written into it (as VTK writes it), as the
    binary form of glTF 2.0 (.glb): a header, the description, the data."""
    import base64
    import struct

    data = json.loads(text)
    packed = bytearray()
    starts = []
    for buffer in data.get("buffers", []):
        uri = str(buffer.get("uri", ""))
        if not uri.startswith("data:"):
            raise RecipeError("the glTF data are not in the file: write .gltf instead of .glb")
        packed.extend(b"\0" * (-len(packed) % 4))
        starts.append(len(packed))
        packed.extend(base64.b64decode(uri.split(",", 1)[1]))
    for view in data.get("bufferViews", []):
        view["byteOffset"] = view.get("byteOffset", 0) + starts[view.get("buffer", 0)]
        view["buffer"] = 0
    packed.extend(b"\0" * (-len(packed) % 4))
    data["buffers"] = [{"byteLength": len(packed)}]
    described = json.dumps(data, separators=(",", ":")).encode("utf-8")
    described += b" " * (-len(described) % 4)
    length = 12 + 8 + len(described) + 8 + len(packed)
    return (
        struct.pack("<4sII", b"glTF", 2, length)
        + struct.pack("<I4s", len(described), b"JSON")
        + described
        + struct.pack("<I4s", len(packed), b"BIN\0")
        + bytes(packed)
    )


def write_geometry(scene: Scene, figure: Figure, path: Path | str) -> Drawn:
    """The model for another program: glTF (.gltf, .glb), OBJ, VRML (.wrl) or
    X3D as meshes with colours; PDB with the layers as chains."""
    path = Path(path)
    form = format_of(path)
    if form not in GEOMETRY_FORMATS:
        raise RecipeError(
            f"{path.name}: the geometry is written as {', '.join(GEOMETRY_FORMATS)} "
            "(by the ending of the file name)"
        )
    single = figure.model_copy(update={"panels": ()})
    found = shapes(scene, single)
    path.parent.mkdir(parents=True, exist_ok=True)
    if form == "pdb":
        path.write_text(
            format_layers_pdb(scene, found.drawing, single), encoding="utf-8", newline="\n"
        )
        return Drawn([path], ["each layer of the figure is a chain of the PDB file"])
    from polysacc.draw.solid import paint

    plotter = _plotter((400, 300))
    try:
        # plain materials: other programs light the model themselves
        plain = single.model_copy(
            update={
                "light": single.light.model_copy(
                    update={
                        "ambient_occlusion": False,
                        "shadows": False,
                        "outline": None,
                        "depth_cue": None,
                        "antialias": "none",
                        "preset": "soft",
                    }
                )
            }
        )
        view = view_of(scene, found, plain.camera, 4.0 / 3.0)
        paint(plotter, scene, found, plain, view, 1.0, quick=True)
        if form == "gltf":
            plotter.export_gltf(str(path))
            # the colours are those of the points: a material colour (VTK writes
            # the one of its default) would be multiplied into them
            described = json.loads(path.read_text(encoding="utf-8"))
            for material in described.get("materials", []):
                material.setdefault("pbrMetallicRoughness", {})["baseColorFactor"] = [1, 1, 1, 1]
            text = json.dumps(described, separators=(",", ":"))
            if path.suffix.lower() == ".glb":
                path.write_bytes(_binary_gltf(text))
            else:
                path.write_text(text, encoding="utf-8")
        elif form == "obj":
            plotter.export_obj(str(path))
        elif form == "vrml":
            plotter.export_vrml(str(path))
        else:
            from vtkmodules.vtkIOExport import vtkX3DExporter

            writer = vtkX3DExporter()
            writer.SetRenderWindow(plotter.ren_win)
            writer.SetFileName(str(path))
            writer.Write()
    finally:
        plotter.close()
    if form == "obj":  # OBJ has one colour for a whole mesh, in the .mtl file beside it
        return Drawn(
            [path, *sorted(path.parent.glob(path.stem + "*.mtl"))],
            [
                "an OBJ file has no colour for each atom: the meshes are plain. glTF "
                "(.glb), VRML and X3D carry the colours of the figure"
            ],
        )
    return Drawn(
        [path],
        [
            "the meshes carry the colours of the figure; light and camera are "
            "those of the program that opens the file"
        ],
    )


__all__ = [
    "MOVIE_FORMATS",
    "Drawn",
    "Previewer",
    "Stage",
    "compose",
    "draw_figure",
    "format_of",
    "preview",
    "write_geometry",
    "write_movie",
]
