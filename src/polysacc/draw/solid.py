"""The 3D painter: puts what a figure draws into a PyVista plotter, with the
light, the material and the camera of the figure. Needs PyVista and VTK (the
optional install ``polysacc[gui]``)."""

from __future__ import annotations

from typing import Any

import numpy as np
import pyvista as pv
from numpy.typing import NDArray
from scipy.spatial import cKDTree

from polysacc.core.shapes import surface_field
from polysacc.draw.camera import View
from polysacc.draw.flat import background_colour, cued, depth_limits, ink
from polysacc.draw.geometry import Shapes
from polysacc.recipe.figure import Figure, colour_value
from polysacc.recipe.figure_data import vdw_radii
from polysacc.recipe.scene import Scene

Array = NDArray[np.float64]
# what the painter adds; taken away before the model is painted again
NAMES = ("spheres", "tubes", "lines", "rings", "traces", "surface", "dashes", "links", "box")


def material(figure: Figure) -> dict[str, Any]:
    """The surface properties of the light preset, as arguments of add_mesh."""
    light = figure.light
    if light.preset in ("flat", "outline"):
        look: dict[str, Any] = {"lighting": False}
    elif light.preset == "glossy":
        look = {"ambient": 0.2, "diffuse": 0.8, "specular": 0.6, "specular_power": 40.0}
    else:
        look = {"ambient": 0.35, "diffuse": 0.75, "specular": 0.0}
    if light.specular is not None and "lighting" not in look:
        look["specular"] = light.specular
        look["specular_power"] = 40.0
    return look


def set_camera(plotter: Any, view: View) -> None:
    camera = plotter.camera
    camera.position = tuple(view.position)
    camera.focal_point = tuple(view.focus)
    camera.up = tuple(view.up)
    if view.perspective:
        camera.parallel_projection = False
        camera.view_angle = view.field_of_view
    else:
        camera.parallel_projection = True
        camera.parallel_scale = view.scale
    plotter.reset_camera_clipping_range()


def view_from(plotter: Any) -> View:
    """The view the plotter shows now (after the user has turned the model)."""
    camera = plotter.camera
    position, focus = (
        np.array(camera.position, dtype=float),
        np.array(camera.focal_point, dtype=float),
    )
    into = focus - position
    distance = float(np.linalg.norm(into))
    into = into / max(distance, 1e-9)
    up = np.array(camera.up, dtype=float)
    up = up - into * float(up @ into)
    up = up / max(float(np.linalg.norm(up)), 1e-9)
    perspective = not bool(camera.parallel_projection)
    angle = float(camera.view_angle)
    scale = (
        distance * float(np.tan(np.radians(angle) / 2.0))
        if perspective
        else float(camera.parallel_scale)
    )
    return View(focus, into, up, scale, perspective, angle)


def set_background(plotter: Any, figure: Figure) -> None:
    if isinstance(figure.background, str):
        plotter.set_background(background_colour(figure))
    else:
        bottom, top = (colour_value(colour) for colour in figure.background)
        plotter.set_background(bottom, top=top)


def paint(
    plotter: Any,
    scene: Scene,
    found: Shapes,
    figure: Figure,
    view: View,
    points: float = 1.0,
    quick: bool = False,
    tag: str = "",
) -> None:
    """Paint the model into the active renderer of ``plotter``. ``points``:
    how many pixels one point of the figure is. ``quick`` (the live view of the
    window): fewer facets, and no effects that are slow to turn."""
    for name in NAMES:
        for number in range(len(figure.layers) + 1):
            plotter.remove_actor(f"{tag}{name}{number}", render=False)
    look = material(figure)
    light = figure.light
    limits = depth_limits(found, view)
    silhouette = None  # outlines are drawn afterwards, from the depth of the picture
    see_through = False

    def depth(positions: Array) -> Array:
        result: Array = (positions - view.focus) @ view.into
        return result

    for number, layer in enumerate(figure.layers):
        opacity = layer.opacity
        see_through |= opacity < 1.0
        common = {"rgb": True, "pickable": False, "render": False, "opacity": opacity, **look}

        chosen = found.sphere_layer == number
        if chosen.any():
            cloud = pv.PolyData(found.sphere_xyz[chosen])
            shades = cued(
                found.sphere_colour[chosen], depth(found.sphere_xyz[chosen]), figure, limits
            )
            cloud.point_data["rgb"] = np.round(shades).astype(np.uint8)
            cloud.point_data["radius"] = found.sphere_radius[chosen]
            count = int(chosen.sum())
            detail = (
                (8 if count > 20000 else 12)
                if quick
                else (32 if count < 3000 else 20 if count < 30000 else 12)
            )
            ball = pv.Sphere(radius=1.0, theta_resolution=detail, phi_resolution=detail)
            glyphs = cloud.glyph(geom=ball, scale="radius", orient=False)
            plotter.add_mesh(
                glyphs,
                scalars="rgb",
                name=f"{tag}spheres{number}",
                smooth_shading=True,
                silhouette=silhouette,
                **common,
            )

        chosen = found.half_layer == number
        if chosen.any():
            start, end = found.half_start[chosen], found.half_end[chosen]
            shades = cued(found.half_colour[chosen], depth((start + end) / 2.0), figure, limits)
            count = len(start)
            cells = np.column_stack([np.full(count, 2), np.arange(count), np.arange(count) + count])
            segments = pv.PolyData(np.concatenate([start, end]), lines=cells.ravel())
            segments.cell_data["rgb"] = np.round(shades).astype(np.uint8)
            radius = found.half_radius[chosen]
            if (radius > 0).all():
                sides = (6 if quick else 20) if count < 60000 else 8 if not quick else 5
                tubes = segments.tube(radius=float(radius[0]), n_sides=sides, capping=True)
                plotter.add_mesh(
                    tubes,
                    scalars="rgb",
                    name=f"{tag}tubes{number}",
                    smooth_shading=True,
                    silhouette=silhouette,
                    **common,
                )
            else:
                width = max(float(found.half_width[chosen][0]) * points, 1.0)
                plotter.add_mesh(
                    segments,
                    scalars="rgb",
                    name=f"{tag}lines{number}",
                    line_width=width,
                    **{**common, "lighting": False},
                )

        mine = [ring for ring in found.rings if ring[2] == number]
        if mine:
            vertices, faces, shades_list = [], [], []
            offset = 0
            for ring_points, colour, _ in mine:
                # a fan of triangles about the middle, so that a puckered ring stays flat-looking
                centre = ring_points.mean(axis=0)
                k = len(ring_points)
                vertices += [centre, *ring_points]
                for j in range(k):
                    faces += [3, offset, offset + 1 + j, offset + 1 + (j + 1) % k]
                    shades_list.append(colour)
                offset += k + 1
            mesh = pv.PolyData(np.array(vertices), faces=np.array(faces))
            centres = mesh.cell_centers().points
            mesh.cell_data["rgb"] = np.round(
                cued(np.array(shades_list, dtype=float), depth(centres), figure, limits)
            ).astype(np.uint8)
            plotter.add_mesh(
                mesh, scalars="rgb", name=f"{tag}rings{number}", show_edges=False, **common
            )

        mine_traces = [trace for trace in found.traces if trace[3] == number]
        if mine_traces:
            parts = []
            for curve, tints, radius, _ in mine_traces:
                line = pv.lines_from_points(curve)
                line.point_data["rgb"] = np.round(
                    cued(tints.astype(float), depth(curve), figure, limits)
                ).astype(np.uint8)
                parts.append(line.tube(radius=radius, n_sides=8 if quick else 24, capping=True))
            plotter.add_mesh(
                pv.merge(parts),
                scalars="rgb",
                name=f"{tag}traces{number}",
                smooth_shading=True,
                silhouette=silhouette,
                **common,
            )

        if layer.surface is not None and layer.show:
            mask = found.drawing.masks[layer.name]
            if mask.any():
                spec = layer.surface
                see_through |= spec.opacity < 1.0
                atoms = found.xyz[mask]
                spacing = spec.spacing * (2.0 if quick else 1.0)
                values, low, step = surface_field(
                    atoms, vdw_radii(scene.elements[mask]), spec.kind, spec.probe, spacing
                )
                grid = pv.ImageData(
                    dimensions=values.shape, spacing=(step, step, step), origin=tuple(low)
                )
                grid.point_data["field"] = values.ravel(order="F")
                skin = grid.contour([0.0], scalars="field")
                if skin.n_points:
                    if spec.colour:
                        tint = np.tile(
                            np.array(colour_value(spec.colour), dtype=float), (skin.n_points, 1)
                        )
                    else:  # each point of the surface takes the colour of the nearest atom
                        _, nearest = cKDTree(atoms).query(skin.points)
                        tint = found.drawing.of(layer.name)[mask][nearest].astype(float)
                    skin.point_data["rgb"] = np.round(
                        cued(tint, depth(skin.points), figure, limits)
                    ).astype(np.uint8)
                    plotter.add_mesh(
                        skin,
                        scalars="rgb",
                        name=f"{tag}surface{number}",
                        smooth_shading=True,
                        silhouette=silhouette,
                        **{**common, "opacity": spec.opacity},
                    )

    last = len(figure.layers)
    thin = [
        ("links", found.links, (120, 120, 120), 0.5),
        ("box", found.box_lines, ink(figure, figure.box.colour), figure.box.width),
    ]
    if figure.hydrogen_bonds is not None:
        thin.append(
            (
                "dashes",
                found.dashes,
                colour_value(figure.hydrogen_bonds.colour),
                figure.hydrogen_bonds.width,
            )
        )
    for name, pieces, shade, width in thin:
        if len(pieces):
            count = len(pieces)
            cells = np.column_stack([np.full(count, 2), np.arange(count), np.arange(count) + count])
            wires = pv.PolyData(np.concatenate([pieces[:, 0], pieces[:, 1]]), lines=cells.ravel())
            plotter.add_mesh(
                wires,
                color=shade,
                line_width=max(width * points, 1.0),
                name=f"{tag}{name}{last}",
                pickable=False,
                render=False,
                lighting=False,
            )

    set_camera(plotter, view)
    if quick:
        return
    if see_through:
        plotter.enable_depth_peeling(number_of_peels=8)
    if light.shadows:
        plotter.enable_shadows()
    if light.ambient_occlusion:
        low, high = found.bounds()
        size = float(np.linalg.norm(high - low))
        plotter.enable_ssao(
            radius=max(0.04 * size, 2.0),
            bias=0.02 * max(0.04 * size, 2.0),
            kernel_size=128,
            blur=True,
        )
    if light.antialias != "none":
        plotter.enable_anti_aliasing(light.antialias)
