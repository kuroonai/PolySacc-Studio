"""The figure file: one file that describes a picture of a structure.

A figure names a source (a recipe or a structure file), layers (a selection
of atoms with a look), the camera, light, annotations and the size and format
of the image. Drawing the same figure of the same source gives the same
picture. The tab Figure of the window and ``polysacc figure`` both work by
writing a figure and drawing it. This module holds the description only; it
needs no drawing library.
"""

from __future__ import annotations

import copy
import re
from pathlib import Path
from typing import Annotated, Any, Literal

import yaml
from pydantic import Field, ValidationError, model_validator

from polysacc.core.shapes import HBOND_ANGLE, HBOND_DISTANCE, PROBE_RADIUS
from polysacc.recipe.model import Hkl, RecipeError, _message, _Model, _plain

Style = Literal["ball_and_stick", "sticks", "lines", "spheres", "trace", "none"]
STYLES: tuple[str, ...] = ("ball_and_stick", "sticks", "lines", "spheres", "trace", "none")
# what an atom can be coloured by; any other text is one colour (a name or #rrggbb)
SCHEMES: tuple[str, ...] = (
    "element", "residue", "chain", "component", "modification", "position", "charge",
    "exposure", "face", "number", "layer",
)  # fmt: skip
FORMATS: tuple[str, ...] = ("png", "jpeg", "tiff", "pdf", "svg", "eps")
GEOMETRY_FORMATS: tuple[str, ...] = ("gltf", "obj", "vrml", "x3d", "pdb")
MOVIE_FORMATS: tuple[str, ...] = ("gif", "mp4", "frames")
Fraction = Annotated[float, Field(ge=0.0, le=1.0)]
Vector = tuple[float, float, float]

# Colours that stay apart for readers with a colour-vision deficiency: Okabe
# and Ito, "Color Universal Design", 2008 (jfly.uni-koeln.de/color), as
# recommended by Wong, Nature Methods 2011, 8, 441 (doi:10.1038/nmeth.1618).
OKABE_ITO: tuple[str, ...] = (
    "#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#000000",
)  # fmt: skip
# Paul Tol's "bright" scheme (personal.sron.nl/~pault, 2021), also colour-blind safe.
TOL_BRIGHT: tuple[str, ...] = (
    "#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE", "#AA3377", "#BBBBBB",
)  # fmt: skip
CATEGORY_PALETTES: dict[str, tuple[str, ...]] = {"okabe_ito": OKABE_ITO, "tol_bright": TOL_BRIGHT}
# Colour maps for values; they are those of matplotlib (viridis and cividis are
# perceptually uniform; cividis is tuned for colour-vision deficiency: Nunez,
# Anderton, Renslow, PLoS ONE 2018, 13, e0199239). Five colours each, between
# which the drawing interpolates.
VALUE_PALETTES: dict[str, tuple[str, ...]] = {
    "viridis": ("#440154", "#3B528B", "#21918C", "#5EC962", "#FDE725"),
    "cividis": ("#00224E", "#434E6C", "#7D7C78", "#BCAF6F", "#FEE838"),
    "blue_white_red": ("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B"),
    "grey": ("#1A1A1A", "#5E5E5E", "#9A9A9A", "#CDCDCD", "#F2F2F2"),
}
_HEX = re.compile(r"^#[0-9A-Fa-f]{6}$")
# colour names a figure may use besides #rrggbb
NAMED_COLOURS: dict[str, str] = {
    "white": "#FFFFFF", "black": "#000000", "grey": "#808080", "gray": "#808080",
    "light_grey": "#D0D0D0", "dark_grey": "#404040", "red": "#D55E00", "blue": "#0072B2",
    "green": "#009E73", "orange": "#E69F00", "yellow": "#F0E442", "purple": "#CC79A7",
    "sky": "#56B4E9",
}  # fmt: skip


def colour_value(text: str) -> tuple[int, int, int]:
    """Red, green and blue (0 to 255) of a colour given as a name or ``#rrggbb``."""
    value = NAMED_COLOURS.get(text.lower().replace(" ", "_"), text)
    if not _HEX.match(value):
        raise ValueError(
            f"{text!r} is not a colour: give #rrggbb or one of {', '.join(NAMED_COLOURS)}"
        )
    return int(value[1:3], 16), int(value[3:5], 16), int(value[5:7], 16)


def _colour(text: str) -> str:
    colour_value(text)
    return text


def _ink(text: str) -> str:
    """A colour of text and marks: ``auto`` is black on a light background
    and white on a dark one."""
    if text != "auto":
        colour_value(text)
    return text


class Within(_Model):
    """Atoms within ``distance`` (angstrom) of the atoms of the layer ``of``."""

    of: str
    distance: float = Field(gt=0.0)


class Region(_Model):
    """A range of positions (angstrom) along x, y and z; an end left out is open."""

    x: tuple[float | None, float | None] | None = None
    y: tuple[float | None, float | None] | None = None
    z: tuple[float | None, float | None] | None = None


class Select(_Model):
    """Which atoms a layer holds: every condition that is given must hold.
    Nothing given selects every atom."""

    component: tuple[str, ...] = ()
    chains: tuple[int, ...] = ()  # numbers of chains, counted from 0 as in the 3D view
    chain_names: tuple[str, ...] = ()
    residues: str | None = None  # residue numbers, such as "1-4,8"
    residue_names: tuple[str, ...] = ()
    kind: tuple[Literal["polymer", "ion", "solvent"], ...] = ()
    modification: tuple[str, ...] = ()  # names of modifications, or "any"
    position: tuple[str, ...] = ()  # hydroxyl positions such as O6
    elements: tuple[str, ...] = ()
    face: Hkl | None = None  # atoms within ``depth`` of this crystal face
    depth: float = Field(default=4.0, gt=0.0)
    exposure: Literal["surface", "bulk"] | None = None
    within: Within | None = None
    region: Region | None = None
    # all, polar (hydrogens on carbon are left out) or none
    hydrogens: Literal["all", "polar", "none"] = "all"
    invert: bool = False

    @model_validator(mode="after")
    def _numbers(self) -> Select:
        if self.residues is not None:
            residue_numbers(self.residues)
        return self


def residue_numbers(text: str) -> list[tuple[int, int]]:
    """Ranges of residue numbers from text such as ``1-4,8``."""
    ranges = []
    for part in text.replace(" ", "").split(","):
        match = re.fullmatch(r"(-?\d+)(?:-(-?\d+))?", part)
        if not match:
            raise ValueError(f"{text!r} is not a list of residue numbers such as 1-4,8")
        first = int(match.group(1))
        last = int(match.group(2)) if match.group(2) else first
        ranges.append((min(first, last), max(first, last)))
    return ranges


class Surface(_Model):
    """A molecular surface of the atoms of a layer."""

    kind: Literal["vdw", "sas", "ses"] = "ses"
    probe: float = Field(default=PROBE_RADIUS, gt=0.0, le=5.0)
    opacity: Fraction = 1.0
    colour: str | None = None  # None: the colours of the atoms beneath
    spacing: float = Field(default=0.5, ge=0.2, le=3.0)


LABEL_WORDS = ("name", "element", "resname", "resseq", "chain", "component", "modification",
               "position", "layer", "number")  # fmt: skip


class Label(_Model):
    """Text at atoms, residues, chains, components or the whole layer.
    ``text`` may use {name}, {element}, {resname}, {resseq}, {chain},
    {component}, {modification}, {position}, {layer} and {number}."""

    text: str = "{resname}{resseq}"
    per: Literal["atom", "residue", "chain", "component", "layer"] = "residue"
    size: float = Field(default=8.0, gt=0.0)  # points at the final size
    colour: str = "auto"
    halo: bool = True
    bold: bool = False

    @model_validator(mode="after")
    def _check(self) -> Label:
        _ink(self.colour)
        words = dict.fromkeys(LABEL_WORDS, "")
        try:
            self.text.format(**words)
        except (KeyError, IndexError, ValueError, AttributeError, TypeError):
            raise ValueError(
                f"label text {self.text!r}: the words in braces are "
                + ", ".join("{" + word + "}" for word in LABEL_WORDS)
            ) from None
        return self


class Layer(_Model):
    """A selection of atoms and how it is drawn. An atom that several layers
    select is drawn by the last of them; surfaces and labels are drawn for
    every layer that asks for them."""

    name: str = "structure"
    select: Select = Select()
    show: bool = True
    style: Style = "ball_and_stick"
    colour: str = "element"  # a scheme of SCHEMES, or one colour
    carbon: str | None = None  # with the scheme element: the colour of carbon
    palette: str | tuple[str, ...] | None = None
    opacity: Fraction = 1.0
    atom_scale: float = Field(default=1.0, gt=0.0, le=5.0)
    bond_radius: float | None = Field(default=None, gt=0.0, le=2.0)  # angstrom
    line_width: float = Field(default=1.0, gt=0.0)  # points at the final size
    rings: bool = False  # fill the rings as flat polygons
    ring_colour: str | None = None
    trace_radius: float = Field(default=0.5, gt=0.0, le=5.0)
    surface: Surface | None = None
    label: Label | None = None

    @model_validator(mode="after")
    def _colours(self) -> Layer:
        if self.colour not in SCHEMES:
            _colour(self.colour)
        for value in (self.carbon, self.ring_colour, self.surface and self.surface.colour):
            if value:
                _colour(value)
        palette_colours(self.palette, True)
        return self


def palette_colours(palette: str | tuple[str, ...] | None, values: bool) -> tuple[str, ...]:
    """The colours of a palette given by name or as a list of colours."""
    if palette is None:
        return VALUE_PALETTES["viridis"] if values else OKABE_ITO
    if isinstance(palette, str):
        known = {**CATEGORY_PALETTES, **VALUE_PALETTES}
        if palette not in known:
            raise ValueError(f"unknown palette {palette!r}; known: {', '.join(known)}")
        return known[palette]
    if not palette:
        raise ValueError("a palette needs at least one colour")
    return tuple(_colour(colour) for colour in palette)


class Camera(_Model):
    """Where the picture is taken from. ``along`` is the direction of view: x,
    y, z (a minus sign looks the other way), a box vector a, b or c, numbers
    [u, v, w] in the frame of the structure, or the normal of a crystal face
    {hkl: [1, 1, 0]}. Then the view is turned by ``turn`` (degrees about the
    vertical, the horizontal and the viewing direction) and enlarged by
    ``zoom``. ``position``, ``focus`` and ``up`` give the camera exactly
    instead, as the window records it."""

    along: str | Vector | dict[str, Hkl] = "y"
    up: str | Vector | None = None
    turn: Vector = (0.0, 0.0, 0.0)
    zoom: float = Field(default=1.0, gt=0.0)
    centre: str | None = None  # the layer to centre on; None: everything drawn
    projection: Literal["orthographic", "perspective"] = "orthographic"
    field_of_view: float = Field(default=30.0, gt=0.0, lt=180.0)
    position: Vector | None = None
    focus: Vector | None = None
    scale: float | None = Field(default=None, gt=0.0)  # half the height of the picture, angstrom

    @model_validator(mode="after")
    def _direction(self) -> Camera:
        for value in (self.along, self.up):
            if isinstance(value, str) and value.lstrip("-") not in ("x", "y", "z", "a", "b", "c"):
                raise ValueError(f"a direction is x, y, z, a, b, c or three numbers, not {value!r}")
        if isinstance(self.along, dict) and set(self.along) != {"hkl"}:
            raise ValueError("a direction from a crystal face is written {hkl: [h, k, l]}")
        if self.position is not None and self.position == self.focus:
            raise ValueError("camera: position and focus are the same point")
        if self.position is None and self.up is not None and self.up == self.along:
            raise ValueError("camera: up cannot be the direction the camera looks along")
        return self


class BoxLook(_Model):
    show: Literal["full", "corners", "none"] = "full"
    colour: str = "auto"
    width: float = Field(default=0.75, gt=0.0)  # points at the final size

    _check = model_validator(mode="after")(lambda self: (_ink(self.colour), self)[1])


class Periodic(_Model):
    """Periodic images of the box. ``images``: how many copies to draw beyond
    the box on each side along a, b and c (0 to 3). ``molecules``: as built,
    made whole, or folded into the box atom by atom. ``bonds_across`` draws
    the bonds to the next image."""

    images: tuple[int, int, int] = (0, 0, 0)
    molecules: Literal["as_built", "whole", "folded"] = "as_built"
    bonds_across: bool = False

    @model_validator(mode="after")
    def _few(self) -> Periodic:
        if any(not 0 <= count <= 3 for count in self.images):
            raise ValueError("periodic images: 0 to 3 along each direction")
        return self


class Clip(_Model):
    """Atoms on one side of a plane are left out. The plane is at ``at``
    (angstrom from the origin) along ``axis``; ``keep`` says which side stays."""

    axis: str | Vector = "z"
    at: float
    keep: Literal["below", "above"] = "below"

    @model_validator(mode="after")
    def _direction(self) -> Clip:
        names = ("x", "y", "z", "a", "b", "c")
        if isinstance(self.axis, str) and self.axis.lstrip("-") not in names:
            raise ValueError(f"clip: axis is x, y, z, a, b, c or three numbers, not {self.axis!r}")
        return self


class HydrogenBonds(_Model):
    """Hydrogen bonds as dashed lines, by the criterion written here."""

    distance: float = Field(default=HBOND_DISTANCE, gt=0.0, le=6.0)
    angle: float = Field(default=HBOND_ANGLE, gt=0.0, le=90.0)
    between: tuple[str, ...] = ()  # layers; empty: every atom that is drawn
    colour: str = "#0072B2"
    width: float = Field(default=1.0, gt=0.0)  # points
    dash: float = Field(default=0.25, gt=0.0)  # length of a dash, angstrom

    _check = model_validator(mode="after")(lambda self: (_colour(self.colour), self)[1])


class CrystalLook(_Model):
    """Marks of a crystal: the outward normals of its faces as arrows with
    their Miller indices."""

    faces: bool = False
    colour: str = "auto"
    size: float = Field(default=8.0, gt=0.0)

    _check = model_validator(mode="after")(lambda self: (_ink(self.colour), self)[1])


class Light(_Model):
    """Light and material. ``preset``: flat (no shading, for diagrams), soft
    (matte), glossy, or outline (flat colours with black edges)."""

    preset: Literal["flat", "soft", "glossy", "outline"] = "soft"
    ambient_occlusion: bool = False
    shadows: bool = False
    # depth cue: atoms fade to the background between these fractions of the depth
    depth_cue: tuple[Fraction, Fraction] | None = None
    outline: float | None = Field(default=None, gt=0.0)  # width of silhouette edges, points
    specular: Fraction | None = None
    antialias: Literal["none", "fxaa", "msaa", "ssaa"] = "ssaa"


class ScaleBar(_Model):
    length: float = Field(default=10.0, gt=0.0)
    unit: Literal["A", "nm"] = "A"
    position: Literal["lower_left", "lower_right", "upper_left", "upper_right"] = "lower_right"
    colour: str = "auto"
    size: float = Field(default=8.0, gt=0.0)
    label: bool = True

    _check = model_validator(mode="after")(lambda self: (_ink(self.colour), self)[1])


class Text(_Model):
    """Free text at a place of the picture (fractions from the lower left)."""

    text: str
    at: tuple[Fraction, Fraction]
    size: float = Field(default=8.0, gt=0.0)
    colour: str = "auto"
    bold: bool = False

    _check = model_validator(mode="after")(lambda self: (_ink(self.colour), self)[1])


class Arrow(_Model):
    """An arrow between two places of the picture (fractions from the lower left)."""

    start: tuple[Fraction, Fraction]
    end: tuple[Fraction, Fraction]
    colour: str = "auto"
    width: float = Field(default=1.0, gt=0.0)

    _check = model_validator(mode="after")(lambda self: (_ink(self.colour), self)[1])


class Measurement(_Model):
    """A distance (two atoms), angle (three) or torsion (four) with its value.
    Atoms are numbered from 1 as in the structure files."""

    atoms: tuple[int, ...] = Field(min_length=2, max_length=4)
    colour: str = "auto"
    size: float = Field(default=8.0, gt=0.0)
    decimals: int = Field(default=2, ge=0, le=4)

    @model_validator(mode="after")
    def _check(self) -> Measurement:
        _ink(self.colour)
        if len(set(self.atoms)) < len(self.atoms):
            raise ValueError(f"measurement {list(self.atoms)}: an atom is named twice")
        return self


class LegendEntry(_Model):
    label: str
    colour: str

    _check = model_validator(mode="after")(lambda self: (_colour(self.colour), self)[1])


class Legend(_Model):
    """The colour key. Without ``entries`` it is made from the layers."""

    entries: tuple[LegendEntry, ...] = ()
    position: Literal["lower_left", "lower_right", "upper_left", "upper_right"] = "upper_right"
    size: float = Field(default=8.0, gt=0.0)
    title: str | None = None


class Annotations(_Model):
    title: str | None = None
    letter: str | None = None  # the panel letter, such as (a)
    scale_bar: ScaleBar | None = None
    axes: bool = False
    box_lengths: bool = False
    legend: Legend | None = None
    texts: tuple[Text, ...] = ()
    arrows: tuple[Arrow, ...] = ()
    measurements: tuple[Measurement, ...] = ()
    size: float = Field(default=10.0, gt=0.0)  # of the title and the letter, points
    colour: str = "auto"

    _check = model_validator(mode="after")(lambda self: (_ink(self.colour), self)[1])


class Panel(_Model):
    """One view of several in a figure, with a camera of its own."""

    camera: Camera = Camera()
    letter: str | None = None
    title: str | None = None


class Size(_Model):
    """The size of the image: ``width`` and ``height`` in ``unit`` at ``dpi``
    dots per inch (ignored for px). Fonts and line widths are in points at
    this size."""

    width: float = Field(default=85.0, gt=0.0)
    height: float = Field(default=64.0, gt=0.0)
    unit: Literal["mm", "cm", "in", "px"] = "mm"
    dpi: float = Field(default=600.0, ge=30.0, le=2400.0)

    def inches(self) -> tuple[float, float]:
        per_inch = {"mm": 25.4, "cm": 2.54, "in": 1.0, "px": self.dpi}[self.unit]
        return self.width / per_inch, self.height / per_inch

    def pixels(self) -> tuple[int, int]:
        width, height = self.inches()
        return max(round(width * self.dpi), 1), max(round(height * self.dpi), 1)


class Output(_Model):
    """The image file. ``raster_model`` (vector formats): the model is put
    into the file as a picture and only text and lines stay vector shapes;
    this is always done for looks that exist only as a picture (shadows,
    ambient occlusion, transparency)."""

    format: Literal["png", "jpeg", "tiff", "pdf", "svg", "eps"] = "png"
    file: str | None = None  # None: the name of the figure file with the format's ending
    transparent: bool = False
    quality: int = Field(default=95, ge=1, le=100)  # of JPEG
    raster_model: bool = False


class Movie(_Model):
    """A turn of the model about an axis of the picture, as frames."""

    frames: int = Field(default=72, ge=2, le=3600)
    degrees: float = 360.0
    axis: Literal["vertical", "horizontal"] = "vertical"
    fps: float = Field(default=24.0, gt=0.0, le=120.0)
    width: int = Field(default=800, ge=16, le=8192)  # pixels
    height: int = Field(default=600, ge=16, le=8192)


class Figure(_Model):
    """A picture of a structure."""

    kind: Literal["figure"] = "figure"
    # a recipe or a structure file, relative to the figure file; None when the
    # caller supplies the structure
    source: str | None = None
    preset: str | None = None
    layers: tuple[Layer, ...] = (Layer(select=Select(kind=("polymer", "ion"))),)
    background: str | tuple[str, str] = "white"  # one colour, or bottom and top of a gradient
    camera: Camera = Camera()
    views: dict[str, Camera] = Field(default_factory=dict)  # saved views, by name
    box: BoxLook = BoxLook()
    periodic: Periodic = Periodic()
    clip: tuple[Clip, ...] = ()
    hydrogen_bonds: HydrogenBonds | None = None
    crystal: CrystalLook = CrystalLook()
    ion_scale: float = Field(default=1.0, gt=0.0, le=5.0)
    counterion_links: bool = False
    light: Light = Light()
    annotations: Annotations = Annotations()
    panels: tuple[Panel, ...] = ()
    columns: int = Field(default=3, ge=1, le=6)
    font: Literal["arial", "times", "courier"] = "arial"
    size: Size = Size()
    output: Output = Output()
    movie: Movie = Movie()

    @model_validator(mode="before")
    @classmethod
    def _with_preset(cls, data: Any) -> Any:
        # a preset fills in what the figure does not say itself
        if isinstance(data, dict) and data.get("preset") is not None:
            name = data["preset"]
            if name not in PRESETS:
                raise ValueError(f"unknown preset {name!r}; known: {', '.join(PRESETS)}")
            return _merged(copy.deepcopy(PRESETS[name]), data)
        return data

    @model_validator(mode="after")
    def _consistent(self) -> Figure:
        names = [layer.name for layer in self.layers]
        if len(set(names)) != len(names):
            raise ValueError("two layers have the same name")
        known = set(names)
        for number, layer in enumerate(self.layers):
            if layer.select.within is not None and layer.select.within.of not in known:
                raise ValueError(
                    f"layer {layer.name}: within names the layer "
                    f"{layer.select.within.of!r}, which the figure does not have"
                )
            if layer.select.within is not None and layer.select.within.of == layer.name:
                raise ValueError(f"layer {layer.name}: within cannot name the layer itself")
            if layer.select.within is not None and layer.select.within.of not in names[:number]:
                raise ValueError(
                    f"layer {layer.name}: within names the layer {layer.select.within.of!r}, "
                    "which must come before it in the list of layers"
                )
        for name in (*self.hydrogen_bonds.between,) if self.hydrogen_bonds else ():
            if name not in known:
                raise ValueError(f"hydrogen_bonds.between names an unknown layer {name!r}")
        for camera in (self.camera, *self.views.values(), *(p.camera for p in self.panels)):
            if camera.centre is not None and camera.centre not in known:
                raise ValueError(f"camera.centre names an unknown layer {camera.centre!r}")
        if isinstance(self.background, str):
            if self.background != "transparent":
                _colour(self.background)
        else:  # a gradient: two colours; transparent is not one
            for colour in self.background:
                _colour(colour)
        return self

    def to_dict(self) -> dict[str, Any]:
        """Plain data for a figure file: only what differs from the defaults
        (and from the preset, which stays named)."""
        lean = self.model_dump(mode="json", exclude_defaults=True)
        start = {} if self.preset is None else {"preset": self.preset}
        base = Figure.model_validate(start).model_dump(mode="json")
        data = _without(self.model_dump(mode="json"), base, lean)
        data.pop("kind", None)
        data.pop("preset", None)
        plain: dict[str, Any] = _plain({"kind": "figure", **start, **data})
        return plain


def _merged(base: dict[str, Any], over: dict[str, Any]) -> dict[str, Any]:
    """``base`` with the entries of ``over`` put on top; mappings are merged."""
    for key, value in over.items():
        if isinstance(value, dict) and isinstance(base.get(key), dict):
            base[key] = _merged(base[key], value)
        else:
            base[key] = value
    return base


def _without(data: dict[str, Any], base: dict[str, Any], lean: Any) -> dict[str, Any]:
    """The entries of ``data`` that differ from ``base``; ``lean`` is the same
    data without the values that are defaults, and is what is kept of a part."""
    kept: dict[str, Any] = {}
    slim = lean if isinstance(lean, dict) else {}
    for key, value in data.items():
        other = base.get(key)
        if isinstance(value, dict) and isinstance(other, dict):
            inner = _without(value, other, slim.get(key))
            if inner:
                kept[key] = inner
        elif value != other:
            kept[key] = slim.get(key, value)
    return kept


# Looks of a whole figure. A figure that names one may change any part of it.
PRESETS: dict[str, dict[str, Any]] = {
    # for a journal: white, matte, soft edges of depth, one column wide
    "publication": {
        "background": "white",
        "light": {"preset": "soft", "ambient_occlusion": True, "antialias": "ssaa"},
        "size": {"width": 85.0, "height": 64.0, "unit": "mm", "dpi": 600.0},
    },
    # flat colours with black edges, as in a textbook drawing; stays a vector file
    "diagram": {
        "background": "white",
        "layers": [{"name": "structure", "select": {"kind": ["polymer", "ion"],
                                                     "hydrogens": "polar"},
                    "style": "sticks"}],
        "light": {"preset": "outline", "outline": 0.75},
        "size": {"width": 85.0, "height": 64.0, "unit": "mm", "dpi": 600.0},
    },
    # for a slide: dark background, glossy, large
    "presentation_dark": {
        "background": "black",
        "layers": [{"name": "structure", "select": {"kind": ["polymer", "ion"]},
                    "carbon": "#D0D0D0"}],
        "box": {"colour": "white"},
        "annotations": {"colour": "white"},
        "light": {"preset": "glossy", "shadows": False},
        "size": {"width": 1920.0, "height": 1080.0, "unit": "px", "dpi": 150.0},
    },
    # the surface of the model, coloured by element
    "surface": {
        "layers": [{"name": "structure", "select": {"kind": ["polymer"]}, "style": "none",
                    "surface": {"kind": "ses"}}],
        "light": {"preset": "soft", "ambient_occlusion": True},
    },
    # sugar rings as filled polygons on thin sticks, hydrogens on carbon left out
    "rings": {
        "layers": [{"name": "structure", "select": {"kind": ["polymer", "ion"],
                                                     "hydrogens": "polar"},
                    "style": "sticks", "bond_radius": 0.1, "rings": True, "colour": "chain"}],
        "light": {"preset": "soft"},
    },
}  # fmt: skip


def parse_figure(data: Any, origin: str = "<memory>") -> Figure:
    """Check plain data and return the figure."""
    if not isinstance(data, dict):
        raise RecipeError(f"{origin}: a figure is a mapping of keys to values")
    if data.get("kind") != "figure":
        raise RecipeError(
            f"{origin}: not a figure file (its first line is 'kind: figure'); to draw a "
            "recipe or a structure file, name it as the source of a figure"
        )
    try:
        return Figure.model_validate(data)
    except ValidationError as error:
        message = _message(error, origin).replace("the recipe is", "the figure is")
        message = message.replace("recipe: Value error, ", "").replace("Value error, ", "")
        raise RecipeError(message) from error


def with_changes(figure: Figure, changes: dict[str, Any], origin: str = "the change") -> Figure:
    """The figure with some of its entries replaced (nested mappings are merged).
    ``origin`` names where the changes come from, for the message of an error."""
    return parse_figure(_merged(figure.to_dict(), copy.deepcopy(changes)), origin)


def figure_from_text(text: str, origin: str = "<text>") -> Figure:
    """The figure written as YAML text."""
    try:
        data = yaml.safe_load(text)
    except yaml.YAMLError as error:
        raise RecipeError(f"{origin}: not valid YAML: {error}") from error
    return parse_figure(data, origin)


def load_figure(path: Path | str) -> Figure:
    path = Path(path)
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as error:
        raise RecipeError(f"cannot read the figure {path}: {error.strerror or error}") from error
    except UnicodeDecodeError as error:
        raise RecipeError(f"{path} is not a figure: it is not a text file (UTF-8)") from error
    return figure_from_text(text, str(path))


def format_figure(figure: Figure) -> str:
    return yaml.safe_dump(figure.to_dict(), sort_keys=False, default_flow_style=None, width=88)


def save_figure(figure: Figure, path: Path | str) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(format_figure(figure), encoding="utf-8", newline="\n")
