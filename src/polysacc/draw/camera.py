"""The camera of a figure as numbers: where it stands, what it looks at, and
where a point of the structure falls on the page."""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
from numpy.typing import NDArray
from scipy.spatial.transform import Rotation

from polysacc.draw.geometry import Shapes
from polysacc.recipe.figure import Camera
from polysacc.recipe.figure_data import direction
from polysacc.recipe.scene import Scene

Array = NDArray[np.float64]
MARGIN = 1.06  # the picture is this much larger than what is drawn


def _turned(vector: Array, axis: Array, degrees: float) -> Array:
    """``vector`` turned about ``axis`` by ``degrees``, counter-clockwise for an
    observer whom the axis points at (the right-hand rule)."""
    rotation = Rotation.from_rotvec(np.radians(degrees) * axis / np.linalg.norm(axis))
    turned: Array = np.asarray(rotation.apply(vector), dtype=np.float64)
    return turned


@dataclass(frozen=True)
class View:
    """A camera. ``into`` is the direction of view, ``up`` and ``right`` the
    directions of the page; ``scale`` is half the height of the picture in
    angstrom at ``focus``."""

    focus: Array
    into: Array
    up: Array
    scale: float
    perspective: bool = False
    field_of_view: float = 30.0

    @property
    def right(self) -> Array:
        right: Array = np.cross(self.into, self.up)
        return right

    @property
    def distance(self) -> float:
        """From the camera to ``focus``."""
        if self.perspective:
            return self.scale / float(np.tan(np.radians(self.field_of_view) / 2.0))
        return 50.0 * self.scale + 1000.0

    @property
    def position(self) -> Array:
        position: Array = self.focus - self.into * self.distance
        return position

    def project(self, points: Array, width: float, height: float) -> tuple[Array, Array]:
        """Where points fall on a page of ``width`` x ``height`` (from the
        lower left), and how deep they lie (larger is farther away)."""
        points = np.asarray(points, dtype=float).reshape(-1, 3)
        relative = points - self.focus
        x, y, depth = relative @ self.right, relative @ self.up, relative @ self.into
        if self.perspective:
            shrink = self.distance / np.maximum(self.distance + depth, 1e-6)
            x, y = x * shrink, y * shrink
        per_angstrom = height / (2.0 * self.scale)
        page = np.column_stack([width / 2.0 + x * per_angstrom, height / 2.0 + y * per_angstrom])
        return page, depth

    def size_at(self, depth: Array, height: float) -> Array:
        """How many page units one angstrom is, at a depth."""
        per_angstrom = np.full(np.shape(depth), height / (2.0 * self.scale))
        if self.perspective:
            per_angstrom = per_angstrom * self.distance / np.maximum(self.distance + depth, 1e-6)
        return per_angstrom

    def turned(self, degrees: float, axis: str = "vertical") -> View:
        """The view after the model was turned about the vertical or the
        horizontal axis of the picture."""
        about = self.up if axis == "vertical" else self.right
        return replace(
            self, into=_turned(self.into, about, degrees), up=_turned(self.up, about, degrees)
        )


def _upright(into: Array, up: Array) -> Array:
    """``up`` made perpendicular to the viewing direction; another axis takes
    its place when it lies along that direction."""
    for candidate in (up, np.array([0.0, 0.0, 1.0]), np.array([0.0, 1.0, 0.0])):
        across = candidate - into * float(candidate @ into)
        length = float(np.linalg.norm(across))
        if length > 1e-6:
            upright: Array = across / length
            return upright
    raise ValueError("no direction is up")  # cannot happen: z and y are not parallel


def view_of(scene: Scene, found: Shapes, camera: Camera, aspect: float) -> View:
    """The view a camera description gives for what is drawn; ``aspect`` is
    the width of the picture over its height."""
    perspective = camera.projection == "perspective"
    if camera.position is not None and camera.focus is not None:
        focus = np.array(camera.focus, dtype=float)
        into = focus - np.array(camera.position, dtype=float)
        length = float(np.linalg.norm(into))
        into = into / max(length, 1e-9)
        up = direction(scene, camera.up) if camera.up is not None else np.array([0.0, 0.0, 1.0])
        up = _upright(into, up)
        scale = camera.scale or length * float(np.tan(np.radians(camera.field_of_view) / 2.0))
        return View(focus, into, up, scale / camera.zoom, perspective, camera.field_of_view)

    into = direction(scene, camera.along)
    if camera.up is not None:
        up = direction(scene, camera.up)
    else:  # z points up; looking along z, y does
        up = np.array([0.0, 0.0, 1.0]) if abs(into[2]) < 0.99 else np.array([0.0, 1.0, 0.0])
    up = _upright(into, up)
    azimuth, elevation, roll = camera.turn
    into, up = _turned(into, up, -azimuth), up
    right = np.cross(into, up)
    into, up = _turned(into, right, elevation), _turned(up, right, elevation)
    up = _turned(up, into, roll)

    low, high = found.bounds()
    if camera.centre is not None and found.drawing.masks[camera.centre].any():
        chosen = found.xyz[found.drawing.masks[camera.centre]]
        low, high = chosen.min(axis=0) - 2.0, chosen.max(axis=0) + 2.0
    corners = np.array(
        [[x, y, z] for x in (low[0], high[0]) for y in (low[1], high[1]) for z in (low[2], high[2])]
    )
    right = np.cross(into, up)
    across, upward = corners @ right, corners @ up
    centre = (low + high) / 2.0
    # the middle of what is seen, not of the box around it
    focus = centre + right * ((across.max() + across.min()) / 2.0 - centre @ right)
    focus = focus + up * ((upward.max() + upward.min()) / 2.0 - centre @ up)
    half = max((upward.max() - upward.min()) / 2.0, (across.max() - across.min()) / 2.0 / aspect)
    scale = camera.scale or max(half, 1.0) * MARGIN
    return View(focus, into, up, scale / camera.zoom, perspective, camera.field_of_view)


def camera_of(view: View, like: Camera | None = None) -> Camera:
    """The camera description that gives exactly this view (what the window
    records when the user has turned the model)."""
    base = like or Camera()
    return base.model_copy(
        update={
            "position": tuple(round(float(v), 4) for v in view.position),
            "focus": tuple(round(float(v), 4) for v in view.focus),
            "up": tuple(round(float(v), 5) for v in view.up),
            "scale": round(float(view.scale), 4),
            "zoom": 1.0,
            "turn": (0.0, 0.0, 0.0),
            "along": "y",
            "projection": "perspective" if view.perspective else "orthographic",
        }
    )
