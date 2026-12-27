"""Flat shapes on a page: the annotations of a figure (labels, scale bar,
colour key, title and the rest), and the model itself as circles, lines and
polygons for a vector file. Needs no 3D library.
"""

from __future__ import annotations

from typing import Any

import numpy as np
from numpy.typing import NDArray

from polysacc.draw.camera import View
from polysacc.draw.geometry import Shapes
from polysacc.draw.page import Circle, Label, Line, Page, Polygon, Shape, text_width
from polysacc.recipe.figure import Figure, colour_value

Array = NDArray[np.float64]
Rgb = tuple[int, int, int]
Area = tuple[float, float, float, float]  # x, y, width, height of a panel on the page
# above this many shapes a vector file of the model is too heavy to edit
MOST_VECTOR_SHAPES = 60_000


def background_colour(figure: Figure) -> Rgb:
    """The colour things fade to and letters get their border from."""
    first = figure.background if isinstance(figure.background, str) else figure.background[0]
    return (255, 255, 255) if first == "transparent" else colour_value(first)


def ink(figure: Figure, colour: str = "auto") -> Rgb:
    """The colour of text and marks: ``auto`` is that of the annotations, and
    when that is ``auto`` too, black on a light background and white on a dark one."""
    if colour == "auto":
        colour = figure.annotations.colour
    if colour == "auto":
        red, green, blue = background_colour(figure)
        dark = 0.299 * red + 0.587 * green + 0.114 * blue < 128
        return (255, 255, 255) if dark else (0, 0, 0)
    return colour_value(colour)


def cued(colours: Any, depth: Any, figure: Figure, limits: tuple[float, float]) -> Array:
    """Colours faded to the background with depth (the depth cue of the figure)."""
    cue = figure.light.depth_cue
    if cue is None or limits[1] - limits[0] < 1e-9:
        return np.asarray(colours, dtype=float)
    start, end = min(cue), max(cue)
    share = (np.asarray(depth) - limits[0]) / (limits[1] - limits[0])
    fade = np.clip((share - start) / max(end - start, 1e-9), 0.0, 1.0)[:, None]
    faded: Array = (
        np.asarray(colours, dtype=float) * (1.0 - fade)
        + np.array(background_colour(figure), dtype=float) * fade
    )
    return faded


def depth_limits(found: Shapes, view: View) -> tuple[float, float]:
    points = [
        found.sphere_xyz,
        found.half_start,
        *(t[0] for t in found.traces),
        *(r[0] for r in found.rings),
    ]
    depths = [(part - view.focus) @ view.into for part in points if len(part)]
    if not depths:
        return 0.0, 0.0
    return float(min(np.min(d) for d in depths)), float(max(np.max(d) for d in depths))


def _rgb(colour: Any) -> Rgb:
    return int(colour[0]), int(colour[1]), int(colour[2])


def _lighter(colour: Any, share: float) -> Rgb:
    return _rgb(np.asarray(colour, dtype=float) * (1.0 - share) + 255.0 * share)


def count_shapes(found: Shapes) -> int:
    return (
        len(found.sphere_xyz)
        + len(found.half_start)
        + len(found.rings)
        + len(found.dashes)
        + sum(len(trace[0]) for trace in found.traces)
    )


def outline_width(figure: Figure) -> float | None:
    """The width of the black edges in points, or None for no edges."""
    light = figure.light
    return light.outline if light.outline else (0.75 if light.preset == "outline" else None)


def model_shapes(found: Shapes, figure: Figure, view: View, area: Area) -> list[Shape]:
    """The model as flat shapes, painted from the back to the front."""
    x0, y0, width, height = area
    limits = depth_limits(found, view)
    opacity = [layer.opacity for layer in figure.layers] + [1.0]
    preset = figure.light.preset
    edge = outline_width(figure)
    shaded = preset in ("soft", "glossy")
    items: list[tuple[float, list[Shape]]] = []

    def place(points: Array) -> tuple[Array, Array]:
        page, depth = view.project(points, width, height)
        return page + np.array([x0, y0]), depth

    if len(found.sphere_xyz):
        page, depth = place(found.sphere_xyz)
        size = view.size_at(depth, height) * found.sphere_radius
        shades = cued(found.sphere_colour, depth, figure, limits)
        for k in range(len(page)):
            x, y, r = float(page[k, 0]), float(page[k, 1]), float(size[k])
            alpha = opacity[int(found.sphere_layer[k])]
            group: list[Shape] = [
                Circle(
                    x,
                    y,
                    r,
                    _rgb(shades[k]),
                    (0, 0, 0) if edge else None,
                    min(edge or 0.0, 0.3 * r),
                    alpha,
                )
            ]
            if shaded and r > 0.6:  # a highlight towards the upper left
                group.append(
                    Circle(
                        x - 0.3 * r,
                        y + 0.3 * r,
                        0.45 * r,
                        _lighter(shades[k], 0.35 if preset == "soft" else 0.6),
                        None,
                        0.0,
                        alpha,
                    )
                )
            # a sphere is in front of the bonds that end in its middle
            items.append((float(depth[k]) - float(found.sphere_radius[k]), group))
    if len(found.half_start):
        start, depth_a = place(found.half_start)
        end, depth_b = place(found.half_end)
        middle = (depth_a + depth_b) / 2.0
        per = view.size_at(middle, height)
        shades = cued(found.half_colour, middle, figure, limits)
        for k in range(len(start)):
            thick = (
                2.0 * float(found.half_radius[k]) * float(per[k])
                if found.half_radius[k] > 0
                else float(found.half_width[k])
            )
            points = [
                (float(start[k, 0]), float(start[k, 1])),
                (float(end[k, 0]), float(end[k, 1])),
            ]
            alpha = opacity[int(found.half_layer[k])]
            group = []
            if edge and found.half_radius[k] > 0:
                group.append(Line(points, thick + 2.0 * min(edge, 0.3 * thick), (0, 0, 0), alpha))
            group.append(Line(points, thick, _rgb(shades[k]), alpha))
            items.append((float(middle[k]), group))
    for points3, colour, layer in found.rings:
        page, depth = place(points3)
        shade = cued(np.array([colour]), np.array([depth.mean()]), figure, limits)[0]
        items.append(
            (
                float(depth.mean()),
                [
                    Polygon(
                        [(float(x), float(y)) for x, y in page],
                        _rgb(shade),
                        (0, 0, 0) if edge else None,
                        edge or 0.0,
                        opacity[layer],
                    )
                ],
            )
        )
    for points3, colours, radius, layer in found.traces:
        page, depth = place(points3)
        per = view.size_at(depth, height)
        shades = cued(colours, depth, figure, limits)
        for k in range(len(page) - 1):
            points = [
                (float(page[k, 0]), float(page[k, 1])),
                (float(page[k + 1, 0]), float(page[k + 1, 1])),
            ]
            thick = 2.0 * radius * float(per[k])
            group = (
                [Line(points, thick + 2.0 * min(edge, 0.3 * thick), (0, 0, 0), opacity[layer])]
                if edge
                else []
            )
            group.append(Line(points, thick, _rgb(shades[k]), opacity[layer]))
            # the edge of the whole trace lies behind its colour
            items.append((float(depth[k : k + 2].mean()), group))
    thin: list[tuple[Array, Rgb, float]] = []
    if figure.hydrogen_bonds is not None:
        thin.append(
            (found.dashes, colour_value(figure.hydrogen_bonds.colour), figure.hydrogen_bonds.width)
        )
    thin.append((found.links, (120, 120, 120), 0.5))
    thin.append((found.box_lines, ink(figure, figure.box.colour), figure.box.width))
    for segments, colour, thick in thin:
        if len(segments):
            start, depth_a = place(segments[:, 0])
            end, depth_b = place(segments[:, 1])
            for k in range(len(start)):
                items.append(
                    (
                        (float(depth_a[k]) + float(depth_b[k])) / 2.0,
                        [
                            Line(
                                [
                                    (float(start[k, 0]), float(start[k, 1])),
                                    (float(end[k, 0]), float(end[k, 1])),
                                ],
                                thick,
                                colour,
                            )
                        ],
                    )
                )
    items.sort(key=lambda item: -item[0])
    return [shape for _, group in items for shape in group]


def title_strip(figure: Figure, letter: str | None, title: str | None) -> float:
    """The height in points that the title and the panel letter take at the top."""
    return figure.annotations.size * 1.5 if (letter or title) else 0.0


def _corner(
    position: str,
    area: Area,
    width: float,
    height: float,
    margin: float,
    taken: dict[str, float] | None = None,
) -> tuple[float, float]:
    """The lower left corner of a block of ``width`` x ``height`` in a corner
    of the area. ``taken``: how far each corner is filled already; a block
    goes above (in an upper corner, below) what stands there, and is entered."""
    x0, y0, w, h = area
    filled = 0.0 if taken is None else taken.get(position, 0.0)
    x = x0 + margin if position.endswith("left") else x0 + w - margin - width
    if position.startswith("lower"):
        y = y0 + margin + filled
    else:
        y = y0 + h - margin - height - filled
    if taken is not None:
        taken[position] = filled + height + 0.6 * margin
    return x, y


class _Apart:
    """Keeps the labels of a picture off each other: a label that would lie
    on one placed before it moves up or down by one or two lines. ``left`` counts
    those for which no free place was found; they stay where they belong."""

    def __init__(self, face: str) -> None:
        self.face, self.left = face, 0
        self.boxes: list[tuple[float, float, float, float]] = []

    def _free(self, box: tuple[float, float, float, float]) -> bool:
        x0, y0, x1, y1 = box
        return all(x1 <= a or c <= x0 or y1 <= b or d <= y0 for a, b, c, d in self.boxes)

    def place(self, x: float, y: float, text: str, size: float, bold: bool = False) -> float:
        """The height of the baseline for a label centred at ``x``."""
        half = 0.5 * text_width(text, size, self.face, bold)
        chosen = None
        for step in (0.0, 1.0, -1.0, 2.0, -2.0):
            base = y + step * 1.1 * size
            box = (x - half, base - 0.2 * size, x + half, base + 0.8 * size)
            if self._free(box):
                chosen = (base, box)
                break
        if chosen is None:
            self.left += 1
            chosen = (y, (x - half, y - 0.2 * size, x + half, y + 0.8 * size))
        self.boxes.append(chosen[1])
        return chosen[0]


def annotate(
    page: Page,
    found: Shapes,
    figure: Figure,
    view: View,
    area: Area | None = None,
    letter: str | None = None,
    title: str | None = None,
    with_key: bool = True,
    free: bool = True,
) -> list[str]:
    """Add the annotations of a figure to a page: labels, measurements, face
    arrows, box lengths, scale bar, axes, colour key, title, letter, free
    text and arrows. ``area``: the part of the page a panel takes; ``with_key``:
    draw the colour key (a picture of several panels has it once). Labels are
    kept off each other, and what shares a corner is stacked. Returns notes on
    what could not be drawn as asked."""
    said: list[str] = []
    area = area or (0.0, 0.0, page.width, page.height)
    x0, y0, width, height = area
    notes = figure.annotations
    pen = ink(figure)
    halo = background_colour(figure)
    face = figure.font
    margin = 0.035 * min(width, height) + 2.0
    title = title if title is not None else notes.title
    letter = letter if letter is not None else notes.letter
    # what stands in a corner stays below the line of the title and the letter
    inner = (x0, y0, width, height - title_strip(figure, letter, title))
    apart = _Apart(face)
    taken: dict[str, float] = {}  # how far each corner is filled
    axes_reach = max(0.07 * min(width, height), 14.0)
    # room for the arms and their letters when they point left or down
    axes_room = axes_reach + 1.3 * notes.size
    if notes.axes:
        taken["lower_left"] = 2.0 * axes_room + 0.6 * margin

    def place(points: Any) -> Array:
        return view.project(np.asarray(points, dtype=float), width, height)[0] + (x0, y0)

    for points3, text, entry in found.measurements:
        path = place(points3)
        colour = ink(figure, entry.colour)
        page.add(Line([(float(x), float(y)) for x, y in path], 0.75, colour))
        middle = path.mean(axis=0) if len(path) != 3 else path[1]
        page.add(
            Label(
                float(middle[0]),
                apart.place(
                    float(middle[0]), float(middle[1]) + 0.4 * entry.size, text, entry.size
                ),
                text,
                entry.size,
                colour,
                "middle",
                False,
                halo,
                face,
            )
        )
    for position, text, spec in found.labels:
        x, y = place(position)[0]
        page.add(
            Label(
                float(x),
                apart.place(float(x), float(y) - 0.35 * spec.size, text, spec.size, spec.bold),
                text,
                spec.size,
                ink(figure, spec.colour),
                "middle",
                spec.bold,
                halo if spec.halo else None,
                face,
            )
        )
    for start, end, text in found.arrows:
        tail, tip = place([start, end])
        colour = ink(figure, figure.crystal.colour)
        page.add(*_arrow(tail, tip, colour, 0.75))
        along = (tip - tail) / max(float(np.linalg.norm(tip - tail)), 1e-9)
        spot = tip + along * 0.9 * figure.crystal.size
        page.add(
            Label(
                float(spot[0]),
                apart.place(
                    float(spot[0]),
                    float(spot[1]) - 0.35 * figure.crystal.size,
                    text,
                    figure.crystal.size,
                ),
                text,
                figure.crystal.size,
                colour,
                "middle",
                False,
                halo,
                face,
            )
        )
    for position, text in found.box_labels:
        ends = place(np.array([np.zeros(3), 2.0 * np.asarray(position)]))
        if float(np.linalg.norm(ends[1] - ends[0])) < 3.0 * notes.size:
            continue  # an edge seen from its end has no length to name
        x, y = place(position)[0]
        page.add(
            Label(
                float(x),
                apart.place(float(x), float(y) - 1.2 * notes.size * 0.8, text, notes.size * 0.8),
                text,
                notes.size * 0.8,
                pen,
                "middle",
                False,
                halo,
                face,
            )
        )

    if apart.left:
        said.append(
            f"{apart.left} labels lie on other labels: label fewer things (label.per), "
            "make the labels smaller or the picture larger"
        )
    bar = notes.scale_bar
    unit = "nm" if bar is not None and bar.unit == "nm" else "\u00c5"
    on_page = 0.0
    if bar is not None:
        on_page = bar.length * (10.0 if bar.unit == "nm" else 1.0) * height / (2.0 * view.scale)
        if on_page > width - 2.0 * margin:
            fits = (width - 2.0 * margin) * 2.0 * view.scale / height
            fits /= 10.0 if bar.unit == "nm" else 1.0
            said.append(
                f"the scale bar of {bar.length:g} {unit} is longer than the picture is wide and "
                f"is left out: at most {fits:.3g} {unit} fit (annotations.scale_bar.length)"
            )
            bar = None
    if bar is not None:
        colour = ink(figure, bar.colour)
        block = bar.size * 1.6 if bar.label else 2.0
        x, y = _corner(bar.position, inner, on_page, block, margin, taken)
        page.add(Line([(x, y + 1.0), (x + on_page, y + 1.0)], max(bar.size * 0.18, 1.0), colour))
        if bar.label:
            page.add(
                Label(
                    x + on_page / 2.0,
                    y + 1.0 + 0.5 * bar.size,
                    f"{bar.length:g} {unit}",
                    bar.size,
                    colour,
                    "middle",
                    False,
                    halo,
                    face,
                )
            )

    if notes.axes:
        reach, room = axes_reach, axes_room
        origin = np.array([x0 + margin + room, y0 + margin + room])
        arms = []
        for name, vector in zip("xyz", np.eye(3)):
            flat = np.array([vector @ view.right, vector @ view.up])
            arms.append((float(vector @ view.into), name, flat))
        for _, name, flat in sorted(arms, key=lambda arm: -arm[0]):  # the farthest first
            tip = origin + flat * reach
            if float(np.linalg.norm(flat)) > 0.15:
                page.add(*_arrow(origin, tip, pen, 0.9))
                spot = tip + flat / float(np.linalg.norm(flat)) * 0.6 * notes.size
                page.add(
                    Label(
                        float(spot[0]),
                        float(spot[1]) - 0.3 * notes.size,
                        name,
                        notes.size * 0.9,
                        pen,
                        "middle",
                        False,
                        halo,
                        face,
                    )
                )
            else:  # an axis that points at the viewer
                page.add(Circle(float(origin[0]), float(origin[1]), 1.4, pen))

    if notes.legend is not None and with_key:
        key = notes.legend
        entries = [(entry.label, colour_value(entry.colour)) for entry in key.entries]
        entries = entries or list(found.drawing.key)
        if entries:
            size = key.size
            row = size * 1.35
            widest = max(text_width(label, size, face) for label, _ in entries)
            if key.title:
                widest = max(widest, text_width(key.title, size, face, True) - size * 1.4)
            block_w = size * 1.4 + widest
            block_h = row * (len(entries) + (1 if key.title else 0))
            x, y = _corner(key.position, inner, block_w, block_h, margin, taken)
            top = y + block_h
            if key.title:
                top -= row
                page.add(
                    Label(x, top + 0.3 * size, key.title, size, pen, "start", True, halo, face)
                )
            for number, (label, colour) in enumerate(entries):
                base = top - (number + 1) * row
                page.add(
                    Polygon(
                        [
                            (x, base + 0.15 * size),
                            (x + size, base + 0.15 * size),
                            (x + size, base + 1.15 * size),
                            (x, base + 1.15 * size),
                        ],
                        colour,
                        pen,
                        0.4,
                    )
                )
                page.add(
                    Label(
                        x + size * 1.4,
                        base + 0.3 * size,
                        label,
                        size,
                        pen,
                        "start",
                        False,
                        halo,
                        face,
                    )
                )

    if title:
        # a title too long for its place is written smaller, down to half its size
        room = width - 2.0 * margin - (2.5 * notes.size if letter else 0.0)
        wide = text_width(title, notes.size, face)
        fitted = notes.size * float(np.clip(room / max(wide, 1e-6), 0.5, 1.0))
        page.add(
            Label(
                x0 + width / 2.0 + (1.25 * notes.size if letter else 0.0),
                y0 + height - margin - notes.size,
                title,
                fitted,
                pen,
                "middle",
                False,
                halo,
                face,
            )
        )
    if letter:
        page.add(
            Label(
                x0 + margin,
                y0 + height - margin - notes.size,
                letter,
                notes.size * 1.1,
                pen,
                "start",
                True,
                halo,
                face,
            )
        )
    if free:
        free_marks(page, figure)
    return said


def free_marks(page: Page, figure: Figure) -> None:
    """The free texts and arrows of a figure, placed by fractions of the
    whole picture (once, however many panels it has)."""
    notes = figure.annotations
    halo = background_colour(figure)
    face = figure.font
    x0, y0, width, height = 0.0, 0.0, page.width, page.height
    for note in notes.texts:
        page.add(
            Label(
                x0 + note.at[0] * width,
                y0 + note.at[1] * height,
                note.text,
                note.size,
                ink(figure, note.colour),
                "start",
                note.bold,
                halo,
                face,
            )
        )
    for arrow in notes.arrows:
        tail = np.array([x0 + arrow.start[0] * width, y0 + arrow.start[1] * height])
        tip = np.array([x0 + arrow.end[0] * width, y0 + arrow.end[1] * height])
        page.add(*_arrow(tail, tip, ink(figure, arrow.colour), arrow.width))


def _arrow(tail: Array, tip: Array, colour: Rgb, width: float) -> list[Shape]:
    """A line with a head at ``tip``."""
    along = tip - tail
    length = float(np.linalg.norm(along))
    if length < 1e-6:
        return []
    along = along / length
    across = np.array([-along[1], along[0]])
    head = min(max(4.0 * width, 3.0), length)
    base = tip - along * head
    return [
        Line([(float(tail[0]), float(tail[1])), (float(base[0]), float(base[1]))], width, colour),
        Polygon(
            [
                (float(tip[0]), float(tip[1])),
                (float(base[0] + across[0] * head * 0.4), float(base[1] + across[1] * head * 0.4)),
                (float(base[0] - across[0] * head * 0.4), float(base[1] - across[1] * head * 0.4)),
            ],
            colour,
        ),
    ]
