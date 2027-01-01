"""The 3D view: draws a ``polysacc.recipe.Scene`` and lets the user pick atoms,
residues, chains and crystal faces, and measure between atoms.

``Renderer`` draws into any PyVista plotter, so it can be tested without a
window. ``StructureView`` is the widget: a plotter, the display controls and
the details of what was picked. Neither knows any chemistry; what an atom is
and which site or face it belongs to are answered by the scene.
"""

from __future__ import annotations

from functools import partial
from typing import Any

import numpy as np
import pyvista as pv
from numpy.typing import NDArray
from PySide6.QtCore import QEvent, QObject, Qt, Signal
from PySide6.QtGui import QMouseEvent
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QHBoxLayout,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from polysacc.gui import units

STYLES = ("Ball and stick", "Sticks", "Lines", "Spheres")
COLOURINGS = ("Element", "Chain", "Modification", "Partial charge", "Component")
MODES = ("Atom", "Residue", "Chain", "Crystal face", "Measure")
# Above this many visible atoms everything is drawn as lines and points, which
# stay quick to turn; spheres and sticks are real geometry and do not.
DETAIL_LIMIT = 30000
# what a kind of component that is dragged from the form carries, as text
DROP_PREFIX = "polysacc-component:"

# Display colours of the elements (the usual CPK-like scheme of viewers).
ELEMENT_COLOURS = {
    "H": (235, 235, 235),
    "C": (95, 95, 95),
    "N": (48, 80, 248),
    "O": (230, 30, 30),
    "S": (235, 200, 40),
    "P": (255, 128, 0),
    "Na": (150, 90, 230),
    "K": (120, 60, 190),
    "Ca": (60, 180, 60),
    "Cl": (30, 200, 30),
}
OTHER_ELEMENT = (230, 120, 200)
# Van der Waals radii in angstrom for the "Spheres" style: Bondi, J. Phys.
# Chem. 1964, 68, 441 (doi:10.1021/j100785a001); the alkali and alkaline-earth
# values from Mantina et al., J. Phys. Chem. A 2009, 113, 5806. For display only.
VDW_RADII = {
    "H": 1.10, "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
    "Na": 2.27, "K": 2.75, "Ca": 2.31, "Cl": 1.75,
}  # fmt: skip
OTHER_RADIUS = 1.8
PALETTE = (
    (31, 119, 180), (255, 127, 14), (44, 160, 44), (214, 39, 40), (148, 103, 189),
    (140, 86, 75), (227, 119, 194), (188, 189, 34), (23, 190, 207), (127, 127, 127),
)  # fmt: skip
PLAIN = (170, 170, 170)
SELECTED = (255, 235, 0)
SELECTED_EDGE = (255, 120, 0)
# pixels of a drag with Shift for a turn of one degree
PIXELS_PER_DEGREE = 2.0
MEASURED = (0, 220, 220)


def _lookup(table: dict[str, tuple[int, int, int]], keys: NDArray[np.str_], other: Any) -> Any:
    unique, inverse = np.unique(keys, return_inverse=True)
    values = np.array([table.get(str(key), other) for key in unique])
    return values[inverse]


class Renderer:
    """Draws a scene into a PyVista plotter and finds the atom under a point."""

    def __init__(self, plotter: Any) -> None:
        self.plotter = plotter
        self.scene: Any = None
        self.style = STYLES[0]
        self.colouring = COLOURINGS[0]
        self.hydrogens = True
        self.solvent = False
        self.box = True
        self.axes = True
        self.scale = False
        self.perspective = False
        self._triad = False
        self.visible: NDArray[np.int64] = np.zeros(0, dtype=np.int64)
        self.simplified = False
        self._extent = 0.0

    # ------------------------------------------------------------------ data
    def colours(self) -> NDArray[np.uint8]:
        """One colour per atom of the scene for the current colouring."""
        scene = self.scene
        if self.colouring == "Chain":
            chain = scene.res_chain[scene.resindex]
            colours = np.array(PALETTE)[chain % len(PALETTE)]
        elif self.colouring == "Modification":
            names = sorted(set(scene.group.tolist()) - {""})
            table = {name: PALETTE[n % len(PALETTE)] for n, name in enumerate(names)}
            colours = _lookup(table, scene.group, PLAIN)
        elif self.colouring == "Component" and len(scene.component) == scene.n_atoms:
            # grey: solvent and the ions added to it
            shades = np.array(PALETTE)[scene.component % len(PALETTE)]
            shades[scene.component < 0] = PLAIN
            colours = shades
        elif self.colouring == "Partial charge" and not np.isnan(scene.charges).any():
            # red for negative, white for none, blue for positive; full colour at 1 e
            q = np.clip(scene.charges, -1.0, 1.0)[:, None]
            white, red, blue = np.full(3, 255.0), np.array([220, 30, 30]), np.array([40, 70, 230])
            colours = np.where(q < 0, white + (red - white) * -q, white + (blue - white) * q)
        else:
            colours = _lookup(ELEMENT_COLOURS, scene.elements, OTHER_ELEMENT)
        return np.asarray(colours, dtype=np.uint8)

    def legend(self) -> str:
        """What the colours mean, for the line under the view."""
        if self.scene is None:
            return ""
        if self.colouring == "Modification":
            names = sorted(set(self.scene.group.tolist()) - {""})
            return "grey: not modified" + "".join(
                f"; colour {n + 1}: {name}" for n, name in enumerate(names)
            )
        if self.colouring == "Component":
            if not self.scene.component_names:
                return "components are coloured in a system of several components"
            return "; ".join(
                f"colour {n + 1}: {name}" for n, name in enumerate(self.scene.component_names)
            )
        if self.colouring == "Partial charge":
            if np.isnan(self.scene.charges).any():
                return "partial charges are known once a force field is assigned"
            return "red: negative, white: neutral, blue: positive (full colour at 1 e)"
        return ""

    def _visible(self) -> NDArray[np.int64]:
        scene = self.scene
        keep = np.ones(scene.n_atoms, dtype=bool)
        if not self.hydrogens:
            keep &= scene.elements != "H"
        if not self.solvent:
            keep &= scene.atom_kind() != "solvent"
        visible: NDArray[np.int64] = np.nonzero(keep)[0]
        return visible

    # --------------------------------------------------------------- drawing
    def set_scene(self, scene: Any) -> None:
        """Show another structure; the camera is kept unless its size changed."""
        self.scene = scene
        extent = 0.0
        if scene is not None and scene.n_atoms:
            extent = float(np.linalg.norm(scene.xyz.max(axis=0) - scene.xyz.min(axis=0)))
        reset = abs(extent - self._extent) > 0.15 * max(self._extent, 1e-9)
        self._extent = extent
        self.redraw(reset_camera=reset)

    def _furniture(self) -> None:
        """The axes in the corner, the ruler around the structure, the projection."""
        plotter = self.plotter
        if self.perspective:
            plotter.disable_parallel_projection()
        else:
            plotter.enable_parallel_projection()
        # the corner axes are a widget of the window: there is none off screen
        if getattr(plotter, "iren", None) is not None and plotter.iren.initialized:
            if self.axes and not self._triad:
                plotter.add_axes(xlabel="x", ylabel="y", zlabel="z", line_width=3)
                self._triad = True
            elif self._triad:
                (plotter.show_axes if self.axes else plotter.hide_axes)()
        plotter.remove_bounds_axes()
        if self.scale and self.scene is not None and self.scene.n_atoms:
            plotter.show_bounds(
                xtitle="x (A)", ytitle="y (A)", ztitle="z (A)", grid=False, location="outer",
                ticks="outside", font_size=11, color="black", render=False,
            )  # fmt: skip

    def look_along(self, axis: str) -> None:
        """Look at the structure along x, y or z; z (or y, along z) points up."""
        plotter = self.plotter
        if axis == "x":
            plotter.view_yz(render=False)
        elif axis == "y":
            plotter.view_xz(render=False)
        else:
            plotter.view_xy(render=False)
        plotter.reset_camera()
        plotter.render()

    def redraw(self, *, reset_camera: bool = False) -> None:
        plotter = self.plotter
        for name in ("atoms", "bonds", "box", "selection", "measure"):
            plotter.remove_actor(name, render=False)
        scene = self.scene
        if scene is None or not scene.n_atoms:
            self.visible = np.zeros(0, dtype=np.int64)
            self._furniture()
            plotter.render()
            return
        self.visible = self._visible()
        colours = self.colours()
        self.simplified = len(self.visible) > DETAIL_LIMIT
        style = "Lines" if self.simplified else self.style

        shown = np.zeros(scene.n_atoms, dtype=bool)
        shown[self.visible] = True
        bonds = scene.bonds[shown[scene.bonds].all(axis=1)]
        bonded = np.zeros(scene.n_atoms, dtype=bool)
        bonded[bonds.ravel()] = True

        if style != "Spheres" and len(bonds):
            # each bond is two halves, coloured by the atom at each end
            start, end = scene.xyz[bonds[:, 0]], scene.xyz[bonds[:, 1]]
            points = np.concatenate([start, (start + end) / 2, end])
            n = len(bonds)
            first = np.column_stack([np.full(n, 2), np.arange(n), np.arange(n) + n])
            second = np.column_stack([np.full(n, 2), np.arange(n) + n, np.arange(n) + 2 * n])
            lines = pv.PolyData(points, lines=np.concatenate([first, second]).ravel())
            lines.cell_data["rgb"] = np.concatenate([colours[bonds[:, 0]], colours[bonds[:, 1]]])
            if style == "Lines":
                plotter.add_mesh(lines, scalars="rgb", rgb=True, line_width=2, name="bonds",
                                 pickable=False, render=False)  # fmt: skip
            else:
                radius = 0.12 if style == "Ball and stick" else 0.16
                sides = 8 if len(bonds) < 8000 else 5
                plotter.add_mesh(lines.tube(radius=radius, n_sides=sides), scalars="rgb", rgb=True,
                                 name="bonds", pickable=False, smooth_shading=True,
                                 render=False)  # fmt: skip

        radii: NDArray[np.float64]
        if style == "Lines":
            atoms = self.visible[~bonded[self.visible]]  # ions and other lone atoms
            radii = np.zeros(len(atoms))
        elif style == "Spheres":
            atoms = self.visible
            radii = np.array([VDW_RADII.get(str(e), OTHER_RADIUS) for e in scene.elements[atoms]])
        else:
            atoms = self.visible
            if style == "Ball and stick":
                radii = np.where(scene.elements[atoms] == "H", 0.22, 0.36)
            else:
                radii = np.full(len(atoms), 0.16)
            lone = ~bonded[atoms]
            radii[lone] = np.maximum(radii[lone], 0.9)  # ions stay easy to see
        if len(atoms):
            cloud = pv.PolyData(scene.xyz[atoms])
            cloud.point_data["rgb"] = colours[atoms]
            if style == "Lines":
                plotter.add_mesh(cloud, scalars="rgb", rgb=True, style="points", point_size=9,
                                 render_points_as_spheres=True, name="atoms", pickable=False,
                                 render=False)  # fmt: skip
            else:
                cloud.point_data["radius"] = radii
                # fewer facets on large structures keep turning and zooming quick
                detail = 16 if len(atoms) < 2000 else 10 if len(atoms) < 8000 else 6
                sphere = pv.Sphere(radius=1.0, theta_resolution=detail, phi_resolution=detail)
                glyphs = cloud.glyph(geom=sphere, scale="radius", orient=False)
                plotter.add_mesh(glyphs, scalars="rgb", rgb=True, name="atoms", pickable=False,
                                 smooth_shading=True, render=False)  # fmt: skip

        if self.box and scene.box is not None:
            a, b, c = scene.box
            corners = np.array([0 * a, a, b, c, a + b, a + c, b + c, a + b + c])
            edges = [(0, 1), (0, 2), (0, 3), (1, 4), (1, 5), (2, 4), (2, 6), (3, 5), (3, 6),
                     (4, 7), (5, 7), (6, 7)]  # fmt: skip
            cells = np.array([(2, i, j) for i, j in edges]).ravel()
            plotter.add_mesh(pv.PolyData(corners, lines=cells), color="black", line_width=1,
                             name="box", pickable=False, render=False)  # fmt: skip
        self._furniture()
        if reset_camera:
            plotter.reset_camera()
        plotter.render()

    def highlight(self, atoms: Any, measured: Any = ()) -> None:
        """Mark the selected atoms, and the atoms of a measurement with the path between."""
        plotter = self.plotter
        plotter.remove_actor("selection", render=False)
        plotter.remove_actor("measure", render=False)
        scene = self.scene
        atoms = np.asarray(atoms, dtype=np.int64)
        if scene is not None and len(atoms):
            cloud = pv.PolyData(scene.xyz[atoms])
            plotter.add_mesh(cloud, color=SELECTED, style="points", point_size=14,
                             render_points_as_spheres=True, opacity=0.75, name="selection",
                             pickable=False, render=False)  # fmt: skip
        measured = [int(atom) for atom in measured]
        if scene is not None and len(measured) >= 2:
            path = pv.lines_from_points(scene.xyz[measured])
            plotter.add_mesh(path, color=MEASURED, line_width=4, name="measure",
                             pickable=False, render=False)  # fmt: skip
        plotter.render()

    def outline(self, low: Any = None, high: Any = None) -> None:
        """A box from ``low`` to ``high``: where a component that is being
        moved will go. Without corners the box is taken away."""
        plotter = self.plotter
        plotter.remove_actor("outline", render=False)
        if low is not None and high is not None:
            bounds = [low[0], high[0], low[1], high[1], low[2], high[2]]
            edges = pv.Box(bounds).extract_all_edges()
            plotter.add_mesh(edges, color=SELECTED_EDGE, line_width=3, name="outline",
                             pickable=False, render=False)  # fmt: skip
        plotter.render()

    def screen_axes(self) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
        """The directions to the right, upwards and into the picture, in the
        frame of the scene."""
        camera = self.plotter.renderer.GetActiveCamera()
        into = np.array(camera.GetDirectionOfProjection(), dtype=float)
        up = np.array(camera.GetViewUp(), dtype=float)
        right = np.cross(into, up)
        right /= max(float(np.linalg.norm(right)), 1e-12)
        up = np.cross(right, into)
        return right, up, into

    def pixels_per_angstrom(self, point: NDArray[np.float64]) -> float:
        """How many pixels one angstrom across the picture is, at ``point``."""
        right, _, _ = self.screen_axes()
        pixels, _ = self.project(np.array([point, point + right]))
        return max(float(np.hypot(*(pixels[1] - pixels[0]))), 1e-9)

    # --------------------------------------------------------------- picking
    def size(self) -> tuple[int, int]:
        """Width and height of the picture in pixels. Before the render window
        exists (a widget not drawn yet) the size of the widget is used."""
        width, height = (int(size) for size in self.plotter.window_size)
        if min(width, height) <= 0 and callable(getattr(self.plotter, "width", None)):
            width, height = self.plotter.width(), self.plotter.height()
        return max(width, 1), max(height, 1)

    def project(self, points: NDArray[np.float64]) -> tuple[NDArray[np.float64], Any]:
        """Window coordinates (pixels from the lower left) and depth of points."""
        width, height = self.size()
        camera = self.plotter.renderer.GetActiveCamera()
        matrix = pv.array_from_vtkmatrix(
            camera.GetCompositeProjectionTransformMatrix(width / height, -1.0, 1.0)
        )
        clip = np.column_stack([points, np.ones(len(points))]) @ matrix.T
        w = np.where(np.abs(clip[:, 3]) < 1e-12, 1e-12, clip[:, 3])
        ndc = clip[:, :3] / w[:, None]
        pixels = np.column_stack([(ndc[:, 0] + 1) * width / 2, (ndc[:, 1] + 1) * height / 2])
        return pixels, ndc[:, 2]

    def pick(self, x: float, y: float, tolerance: float = 8.0) -> int | None:
        """The visible atom drawn at a window position: of those within
        ``tolerance`` pixels, the one nearest to the viewer."""
        if self.scene is None or not len(self.visible):
            return None
        pixels, depth = self.project(self.scene.xyz[self.visible])
        distance = np.hypot(pixels[:, 0] - x, pixels[:, 1] - y)
        near = np.nonzero((distance <= tolerance) & (np.abs(depth) <= 1.0))[0]
        if not len(near):
            return None
        return int(self.visible[near[np.argmin(depth[near])]])


def describe_atom(info: dict[str, Any]) -> str:
    """The details of a picked atom, as text."""
    x, y, z = info["xyz"]
    lines = [
        f"Atom {info['name']} ({info['element']}), number {info['index'] + 1}",
        f"Residue {info['residue_name']} {info['residue_number']}, chain {info['chain']} "
        f"(chain index {info['chain_index']}), {info['residue_kind']}, "
        f"{info['residue_atoms']} atoms",
        "Position  "
        + "  ".join(
            f"{axis} {units.text(value, 3).split()[0]}" for axis, value in zip("xyz", (x, y, z))
        )
        + f" {units.symbol()}",
    ]
    if info["type"] is None:
        lines.append("Atom type and charge: assign a force field to see them")
    else:
        lines.append(
            f"Atom type {info['type']}, partial charge {info['charge']:+.4f} e "
            f"(residue {info['residue_charge']:+.4f} e)"
        )
    lines.append("Bonded to: " + (", ".join(info["bonded_to"]) or "nothing"))
    if info["group"]:
        lines.append(f"Part of a {info['group']} group at {info['position']}")
    elif info["position"]:
        lines.append(f"Hydroxyl position {info['position']}")
    if info["modifications"]:
        mods = ", ".join(f"{mod} at {site}" for site, mod in info["modifications"].items())
        lines.append(f"Modifications of this residue: {mods}")
    return "\n".join(lines)


class StructureView(QWidget):
    """The plotter with its controls and the details of the selection."""

    # a selection to use in a modification step, as fields of the step
    use = Signal(dict)
    # in a system of components: the component of the atom that was clicked
    component_clicked = Signal(str)
    # the component that is being moved was dragged: by this much (angstrom),
    # or, with Shift, turned about this direction by this many degrees
    moved = Signal(float, float, float)
    turned = Signal(list, float)
    # a kind of component was dropped on the view
    dropped = Signal(str)
    # a picture of the view is wanted
    image_asked = Signal()

    def __init__(self) -> None:
        super().__init__()
        from pyvistaqt import QtInteractor

        self.plotter = QtInteractor(self)
        self.plotter.set_background("white")
        self.renderer = Renderer(self.plotter)
        self.scene: Any = None
        self.selection: dict[str, Any] = {}
        self.measured: list[int] = []
        self._press: tuple[float, float] | None = None
        # the component that can be dragged (its number in the scene), and a drag of it
        self.movable: int | None = None
        self._drag: dict[str, Any] | None = None
        self.move_button = QPushButton("Move component")
        self.move_button.setCheckable(True)
        self.move_button.setVisible(False)
        self.move_button.setToolTip(
            "On: dragging moves the selected pinned component across the picture, and "
            "dragging with Shift turns it about the direction you look along. Off: "
            "dragging turns the view"
        )
        self.setAcceptDrops(True)

        self.style_box = QComboBox()
        self.style_box.addItems(STYLES)
        self.colour_box = QComboBox()
        self.colour_box.addItems(COLOURINGS)
        self.mode = QComboBox()
        self.mode.addItems(MODES)
        self.mode.setToolTip(
            "What a click selects. Measure: click two atoms for a distance, three for an "
            "angle, four for a torsion."
        )
        self.hydrogens = QCheckBox("Hydrogens")
        self.hydrogens.setChecked(True)
        self.solvent = QCheckBox("Solvent")
        self.box = QCheckBox("Box")
        self.box.setChecked(True)
        self.axes = QCheckBox("Axes")
        self.axes.setChecked(True)
        self.axes.setToolTip("The x, y and z directions, in the corner of the view")
        self.scale = QCheckBox("Ruler")
        self.scale.setToolTip("Axes with lengths in angstrom around the structure")
        self.perspective = QCheckBox("Perspective")
        self.perspective.setToolTip(
            "Off: parallel projection, in which equal lengths look equal at any depth"
        )
        self.along = {axis: QToolButton() for axis in ("x", "y", "z")}
        for axis, button in self.along.items():
            button.setText(axis)
            button.setToolTip(f"Look along {axis}")
        self.details = QCheckBox("Details")
        self.details.setChecked(True)
        self.details.setToolTip("Show the box with the details of what is selected")
        self.reset_button = QPushButton("Reset view")
        self.image_button = QPushButton("Figure...")
        self.image_button.setToolTip("Make a picture of this view on the tab Figure")
        self.clear_button = QPushButton("Clear")
        self.use_button = QPushButton("Use in a modification step...")
        self.use_button.setEnabled(False)
        self.legend = QLabel("")
        self.info = QPlainTextEdit()
        self.info.setReadOnly(True)
        self.info.setFixedHeight(132)
        self.info.setPlaceholderText(
            "Click an atom to see its details. Drag to turn, wheel to zoom, "
            "shift-drag or middle-drag to move."
        )

        controls = QHBoxLayout()
        for widget in (QLabel("Style"), self.style_box, QLabel("Colour"), self.colour_box,
                       self.hydrogens, self.solvent):  # fmt: skip
            controls.addWidget(widget)
        controls.addStretch(1)
        controls.addWidget(self.reset_button)
        controls.addWidget(self.image_button)
        camera = QHBoxLayout()
        for widget in (self.box, self.axes, self.scale, self.perspective):
            camera.addWidget(widget)
        camera.addStretch(1)
        camera.addWidget(QLabel("Look along"))
        for button in self.along.values():
            camera.addWidget(button)
        picking = QHBoxLayout()
        for control in (QLabel("Click selects"), self.mode, self.clear_button, self.use_button,
                        self.move_button):  # fmt: skip
            picking.addWidget(control)
        picking.addStretch(1)
        picking.addWidget(self.details)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addLayout(controls)
        layout.addLayout(camera)
        layout.addWidget(self.plotter, 1)
        layout.addWidget(self.legend)
        layout.addLayout(picking)
        layout.addWidget(self.info)

        self.style_box.currentTextChanged.connect(self._display_changed)
        self.colour_box.currentTextChanged.connect(self._display_changed)
        for box in (self.hydrogens, self.solvent, self.box, self.axes, self.scale,
                    self.perspective):  # fmt: skip
            box.toggled.connect(self._display_changed)
        for axis, button in self.along.items():
            button.clicked.connect(partial(self.renderer.look_along, axis))
        self.details.toggled.connect(self.info.setVisible)
        self.mode.currentTextChanged.connect(lambda _text: self.clear())
        self.clear_button.clicked.connect(self.clear)
        self.use_button.clicked.connect(lambda: self.use.emit(self.scope()))
        self.reset_button.clicked.connect(self.plotter.reset_camera)
        self.image_button.clicked.connect(self._save_image)
        # Clicks are read from Qt, not from VTK: once a button is down the VTK
        # interactor style takes every event for itself, so an observer on the
        # interactor never sees the release.
        self.plotter.installEventFilter(self)

    # ---------------------------------------------------------------- display
    def set_scene(self, scene: Any) -> None:
        self.scene = scene
        self.clear(render=False)
        self.renderer.set_scene(scene)
        self._notes()

    def _display_changed(self) -> None:
        renderer = self.renderer
        renderer.style = self.style_box.currentText()
        renderer.colouring = self.colour_box.currentText()
        renderer.hydrogens = self.hydrogens.isChecked()
        renderer.solvent = self.solvent.isChecked()
        renderer.box = self.box.isChecked()
        renderer.axes = self.axes.isChecked()
        renderer.scale = self.scale.isChecked()
        renderer.perspective = self.perspective.isChecked()
        renderer.redraw()
        self._highlight()
        self._notes()

    def _notes(self) -> None:
        notes = [self.renderer.legend()]
        if self.renderer.simplified:
            notes.append(
                f"more than {DETAIL_LIMIT:,} atoms are shown: drawn as lines to stay quick"
            )
        self.legend.setText("; ".join(note for note in notes if note))

    def _save_image(self) -> None:
        """Pictures are made on the tab Figure, which starts from this view."""
        self.image_asked.emit()

    # --------------------------------------------------------------- picking
    def eventFilter(self, watched: QObject, event: QEvent) -> bool:
        """A left click that does not drag selects the atom under the pointer.
        The event is passed on, so turning and zooming work as before."""
        if watched is self.plotter and isinstance(event, QMouseEvent):
            if self._drag_event(event):
                return True  # the view does not turn while a component is dragged
            if event.button() == Qt.MouseButton.LeftButton:
                point = event.position()
                if event.type() == QEvent.Type.MouseButtonPress:
                    self._press = (point.x(), point.y())
                elif event.type() == QEvent.Type.MouseButtonRelease and self._press is not None:
                    moved = abs(point.x() - self._press[0]) + abs(point.y() - self._press[1])
                    self._press = None
                    if moved <= 4:
                        self.click(point.x(), point.y())
        return False

    # ------------------------------------------------ moving a component
    def set_movable(self, component: int | None) -> None:
        """Say which component of the scene the button "Move component" moves;
        ``None`` hides the button."""
        self.movable = component
        self.move_button.setVisible(component is not None)
        if component is None:
            self.move_button.setChecked(False)

    def _movable_atoms(self) -> NDArray[np.int64]:
        scene = self.scene
        if scene is None or self.movable is None or len(scene.component) != scene.n_atoms:
            return np.zeros(0, dtype=np.int64)
        atoms: NDArray[np.int64] = np.nonzero(scene.component == self.movable)[0]
        return atoms

    def drag_values(self, dx: float, dy: float, shift: bool) -> tuple[str, Any]:
        """What a drag by ``dx``, ``dy`` pixels (to the right, upwards) of the
        component means: ("move", displacement in angstrom) or, with Shift,
        ("turn", (direction, degrees))."""
        right, up, into = self.renderer.screen_axes()
        if shift:
            return "turn", ([float(v) for v in -into], dx / PIXELS_PER_DEGREE)
        atoms = self._movable_atoms()
        centre = self.scene.xyz[atoms].mean(axis=0)
        scale = self.renderer.pixels_per_angstrom(centre)
        return "move", (right * dx + up * dy) / scale

    def _drag_event(self, event: QMouseEvent) -> bool:
        """Handle the mouse while a component is moved; true if the event is used up."""
        if not self.move_button.isChecked() or not len(self._movable_atoms()):
            self._drag = None
            return False
        point = event.position()
        kind = event.type()
        if kind == QEvent.Type.MouseButtonPress and event.button() == Qt.MouseButton.LeftButton:
            atoms = self._movable_atoms()
            self._drag = {
                "start": (point.x(), point.y()),
                "low": self.scene.xyz[atoms].min(axis=0),
                "high": self.scene.xyz[atoms].max(axis=0),
            }
            return True
        if self._drag is None:
            return False
        dx = point.x() - self._drag["start"][0]
        dy = self._drag["start"][1] - point.y()
        shift = bool(event.modifiers() & Qt.KeyboardModifier.ShiftModifier)
        what, value = self.drag_values(dx, dy, shift)
        if kind == QEvent.Type.MouseMove:
            if what == "move":
                self.renderer.outline(self._drag["low"] + value, self._drag["high"] + value)
            else:
                self.renderer.outline(self._drag["low"], self._drag["high"])
                self.info.setPlainText(f"Turn by {value[1]:+.1f} degrees")
            return True
        if kind == QEvent.Type.MouseButtonRelease and event.button() == Qt.MouseButton.LeftButton:
            self._drag = None
            self.renderer.outline()
            if abs(dx) + abs(dy) > 4:
                if what == "move":
                    self.moved.emit(float(value[0]), float(value[1]), float(value[2]))
                else:
                    self.turned.emit(value[0], float(value[1]))
            return True
        return False

    def dragEnterEvent(self, event: Any) -> None:
        if event.mimeData().hasText() and event.mimeData().text().startswith(DROP_PREFIX):
            event.acceptProposedAction()

    def dropEvent(self, event: Any) -> None:
        text = event.mimeData().text() if event.mimeData().hasText() else ""
        if text.startswith(DROP_PREFIX):
            event.acceptProposedAction()
            self.dropped.emit(text[len(DROP_PREFIX) :])

    def click(self, x: float, y: float) -> None:
        """Select at a position of the plotter widget (pixels from its top left)."""
        width, height = self.renderer.size()  # the render window may be denser
        scale_x = width / max(self.plotter.width(), 1)
        scale_y = height / max(self.plotter.height(), 1)
        atom = self.renderer.pick(x * scale_x, height - y * scale_y)
        if atom is not None:
            self.select(atom)

    def clear(self, *, render: bool = True) -> None:
        self.selection = {}
        self.measured = []
        self.info.clear()
        self.use_button.setEnabled(False)
        if render:
            self._highlight()

    def _highlight(self) -> None:
        self.renderer.highlight(self.selection.get("atoms", ()), self.measured)

    def select(self, atom: int) -> None:
        """Select what the picked atom stands for in the current mode."""
        scene = self.scene
        if scene is None:
            return
        mode = self.mode.currentText()
        info = scene.atom_info(atom)
        text = describe_atom(info)
        if len(scene.component) == scene.n_atoms and scene.component[atom] >= 0:
            name = scene.component_names[int(scene.component[atom])]
            text = f"Component {name}\n" + text
            self.component_clicked.emit(name)
        self.selection = {"mode": mode, "atom": atom, "atoms": [atom]}
        if mode == "Measure":
            if len(self.measured) == 4:
                self.measured = []
            self.measured.append(atom)
            names = " - ".join(
                f"{scene.names[a]} ({scene.res_names[scene.resindex[a]]} "
                f"{scene.res_seq[scene.resindex[a]]})"
                for a in self.measured
            )
            value = scene.measure(self.measured)
            unit = "A" if value and value[0] == "distance" else "degrees"
            text = names + (
                f"\n{value[0].capitalize()}: {value[1]:.3f} {unit}"
                if value
                else "\nClick another atom"
            )
            self.selection["atoms"] = list(self.measured)
        elif mode == "Residue":
            self.selection["atoms"] = scene.atoms_of_residue(atom)
            self.selection["residue"] = (info["chain_index"], info["residue_number"])
            text = f"Residue {info['residue_name']} {info['residue_number']} selected\n" + text
        elif mode == "Chain":
            self.selection["atoms"] = scene.atoms_of_chain(atom)
            self.selection["chain"] = info["chain_index"]
            text = (
                f"Chain {info['chain']} (index {info['chain_index']}) selected, "
                f"{len(self.selection['atoms'])} atoms\n" + text
            )
        elif mode == "Crystal face":
            face = scene.nearest_face(atom)
            if face is None:
                text = "This atom is not on a crystal face of the structure\n" + text
            else:
                self.selection["atoms"] = scene.atoms_of_face(face)
                self.selection["face"] = face
                note = scene.face_notes.get(face)
                text = (
                    f"Crystal face ({face[0]} {face[1]} {face[2]}) selected"
                    + (f": {note}" if note else "")
                    + "\n"
                    + text
                )
        else:
            site = scene.site_of(atom)
            if site is not None:
                self.selection["site"] = site
        self.info.setPlainText(text)
        self.use_button.setEnabled(bool(self.scope()))
        self._highlight()

    def scope(self) -> dict[str, Any]:
        """The selection as fields of a modification step; empty if it has none."""
        chosen = self.selection
        if "site" in chosen:
            return {"sites": [list(chosen["site"])]}
        if "residue" in chosen:
            chain, number = chosen["residue"]
            return {"chains": [chain], "residue_numbers": [number]}
        if "chain" in chosen:
            return {"chains": [chosen["chain"]]}
        if "face" in chosen:
            return {"faces": [list(chosen["face"])]}
        return {}

    def shutdown(self) -> None:
        """Release the render window; call before the widget is destroyed."""
        self.plotter.close()
