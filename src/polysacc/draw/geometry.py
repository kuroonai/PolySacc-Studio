"""What a figure draws, as arrays in the frame of the structure: spheres,
half bonds, ring polygons, chain traces, dashed lines and the anchors of
labels. The two painters (the 3D one and the flat one for vector files) both
work from this, so they show the same thing.
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass, field
from typing import Any

import numpy as np
from numpy.typing import NDArray
from scipy.spatial import cKDTree

from polysacc.core.geometry import angle, dihedral
from polysacc.core.shapes import hydrogen_bonds
from polysacc.recipe.figure import Figure, Label, colour_value
from polysacc.recipe.figure_data import Plan, plan, vdw_radii
from polysacc.recipe.scene import Scene

Array = NDArray[np.float64]
Rgb = tuple[int, int, int]

# Radii of the drawing styles in angstrom; display conventions, not chemistry.
BALL, BALL_H, STICK, BALL_BOND = 0.36, 0.22, 0.16, 0.12
LONE = 0.9  # an ion or another atom without bonds stays easy to see
ION_LINK = 8.0  # a counterion is linked to a charged group within this distance


@dataclass
class Shapes:
    """Everything of one figure. Arrays over spheres (S), half bonds (H)."""

    drawing: Plan
    xyz: Array  # positions of the atoms of the scene after the periodic treatment
    # spheres
    sphere_xyz: Array
    sphere_radius: Array
    sphere_colour: NDArray[np.uint8]
    sphere_layer: NDArray[np.int64]
    sphere_atom: NDArray[np.int64]
    # half bonds: from an atom to the middle of a bond, in the colour of the atom
    half_start: Array
    half_end: Array
    half_colour: NDArray[np.uint8]
    half_radius: Array  # 0: a line of half_width points
    half_width: Array
    half_layer: NDArray[np.int64]
    # (points (K, 3), colour, layer)
    rings: list[tuple[Array, Rgb, int]] = field(default_factory=list)
    # (points (K, 3), colours (K, 3), radius, layer)
    traces: list[tuple[Array, NDArray[np.uint8], float, int]] = field(default_factory=list)
    dashes: Array = field(default_factory=lambda: np.zeros((0, 2, 3)))  # hydrogen bonds
    links: Array = field(default_factory=lambda: np.zeros((0, 2, 3)))  # ion to its group
    box_lines: Array = field(default_factory=lambda: np.zeros((0, 2, 3)))
    # (position, text, how it is written)
    labels: list[tuple[Array, str, Label]] = field(default_factory=list)
    # (points, text): a path through the atoms of a measurement, and its value
    measurements: list[tuple[Array, str, Any]] = field(default_factory=list)
    # (start, end, text): arrows along the normals of the crystal faces
    arrows: list[tuple[Array, Array, str]] = field(default_factory=list)
    box_labels: list[tuple[Array, str]] = field(default_factory=list)
    # more points the picture has to hold: the atoms under a surface, arrow tips
    reach: list[Array] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    def bounds(self) -> tuple[Array, Array]:
        """Opposite corners of what is drawn, spheres with their radius."""
        parts_low = [
            self.sphere_xyz - self.sphere_radius[:, None],
            self.half_start,
            *(points for points, *_ in self.rings),
            *(t[0] for t in self.traces),
            self.box_lines.reshape(-1, 3),
            *self.reach,
        ]
        parts_high = [self.sphere_xyz + self.sphere_radius[:, None], *parts_low[1:]]
        low = [part.min(axis=0) for part in parts_low if len(part)]
        high = [part.max(axis=0) for part in parts_high if len(part)]
        if not low:
            return np.zeros(3), np.ones(3)
        return np.min(low, axis=0), np.max(high, axis=0)


def smooth(points: Array, colours: Array, pieces: int = 6) -> tuple[Array, Array]:
    """A smooth curve through ``points`` (Catmull-Rom), with the colours along it."""
    if len(points) < 3:
        return points, colours
    padded = np.concatenate([[2 * points[0] - points[1]], points, [2 * points[-1] - points[-2]]])
    t = np.linspace(0.0, 1.0, pieces, endpoint=False)[:, None]
    curve, shades = [], []
    for k in range(len(points) - 1):
        p0, p1, p2, p3 = padded[k : k + 4]
        curve.append(
            0.5
            * (
                (2 * p1)
                + (-p0 + p2) * t
                + (2 * p0 - 5 * p1 + 4 * p2 - p3) * t**2
                + (-p0 + 3 * p1 - 3 * p2 + p3) * t**3
            )
        )
        shades.append(colours[k] * (1 - t) + colours[k + 1] * t)
    curve.append(points[-1:])
    shades.append(colours[-1:])
    return np.concatenate(curve), np.concatenate(shades)


def _shifts(scene: Scene, figure: Figure) -> NDArray[np.int64]:
    """For each atom the whole box vectors by which it is moved (molecules
    made whole, or every atom folded into the box)."""
    moved = np.zeros((scene.n_atoms, 3), dtype=np.int64)
    how = figure.periodic.molecules
    if scene.box is None or how == "as_built":
        return moved
    cell = np.asarray(scene.box, dtype=float)
    fractional = scene.xyz @ np.linalg.inv(cell)
    if how == "folded":
        return np.asarray(-np.floor(fractional), dtype=np.int64)
    # whole: walk along the bonds; each atom goes next to the one it is bonded
    # to. The bonds to a periodic image are not walked: they close a chain
    # without ends on itself, which has no whole form and stays as built.
    # Breadth first, so that a wrapped chain without ends is cut once, far
    # from where the walk began.
    neighbours: list[list[tuple[int, NDArray[np.int64]]]] = [[] for _ in range(scene.n_atoms)]
    for (a, b), shift in zip(scene.bonds.tolist(), _wrapped(scene)):
        neighbours[a].append((b, shift))
        neighbours[b].append((a, -shift))
    seen = np.zeros(scene.n_atoms, dtype=bool)
    for start in range(scene.n_atoms):
        if seen[start]:
            continue
        seen[start] = True
        queue = deque([start])
        while queue:
            atom = queue.popleft()
            for other, shift in neighbours[atom]:
                if not seen[other]:
                    seen[other] = True
                    moved[other] = moved[atom] + shift
                    queue.append(other)
    return moved


def _wrapped(scene: Scene) -> NDArray[np.int64]:
    """For each bond within the box the box vectors that bring its second atom
    next to its first: not zero for a bond of a molecule that a file holds
    wrapped into the box (a bond is never longer than half a box)."""
    if scene.box is None or not len(scene.bonds):
        return np.zeros((len(scene.bonds), 3), dtype=np.int64)
    fractional = scene.xyz @ np.linalg.inv(np.asarray(scene.box, dtype=float))
    apart = fractional[scene.bonds[:, 1]] - fractional[scene.bonds[:, 0]]
    wrapped: NDArray[np.int64] = -np.round(apart).astype(np.int64)
    return wrapped


def _label_text(scene: Scene, template: str, atom: int, layer: str, number: int) -> str:
    res = int(scene.resindex[atom])
    component = ""
    if len(scene.component) == scene.n_atoms and scene.component[atom] >= 0:
        component = scene.component_names[int(scene.component[atom])]
    try:
        return template.format(
            name=scene.names[atom],
            element=scene.elements[atom],
            resname=scene.res_names[res],
            resseq=int(scene.res_seq[res]),
            chain=scene.chain_ids[scene.res_chain[res]],
            component=component,
            modification=scene.group[atom],
            position=scene.site[atom],
            layer=layer,
            number=number,
        )
    except (KeyError, IndexError, ValueError, AttributeError, TypeError):
        return template


def _dashes(start: Array, end: Array, dash: float) -> Array:
    """Pieces of ``dash`` angstrom with gaps of the same length, from start to end."""
    pieces = []
    for a, b in zip(start, end):
        length = float(np.linalg.norm(b - a))
        count = max(round(length / (2.0 * dash)), 1)
        step = (b - a) / (2 * count)
        for k in range(count):
            pieces.append([a + (2 * k + 0.5) * step, a + (2 * k + 1.5) * step])
    return np.array(pieces).reshape(-1, 2, 3)


def shapes(scene: Scene, figure: Figure) -> Shapes:
    """Work out everything a figure draws of a scene."""
    drawing = plan(scene, figure)
    n = scene.n_atoms
    layers = figure.layers
    cell = None if scene.box is None else np.asarray(scene.box, dtype=float)
    moved = _shifts(scene, figure)
    xyz = scene.xyz if cell is None else scene.xyz + moved @ cell
    owner = drawing.owner
    colours = drawing.colours
    notes: list[str] = []

    # bonds, with the box vectors between their two atoms after the atoms were moved
    bonds = np.concatenate([scene.bonds, scene.image_bonds])
    across = np.concatenate(
        [
            _wrapped(scene),
            np.asarray(scene.image_shifts, dtype=np.int64).reshape(-1, 3),
        ]
    )
    across = across - moved[bonds[:, 1]] + moved[bonds[:, 0]]
    shown = (owner[bonds] >= 0).all(axis=1)
    inside = (across == 0).all(axis=1)
    use = shown & (inside | figure.periodic.bonds_across)
    a, b = bonds[use, 0], bonds[use, 1]
    vector = xyz[b] - xyz[a]
    if cell is not None:
        vector = vector + across[use] @ cell
    bonded = np.zeros(n, dtype=bool)
    bonded[bonds[shown].ravel()] = True

    style = np.array([layer.style for layer in layers] + ["none"])[owner]
    scale = np.array([layer.atom_scale for layer in layers] + [1.0])[owner]
    given = np.array([layer.bond_radius or 0.0 for layer in layers] + [0.0])[owner]
    width = np.array([layer.line_width for layer in layers] + [1.0])[owner]
    bond_radius = np.where(given > 0, given, np.where(style == "ball_and_stick", BALL_BOND, STICK))
    bond_radius = np.where(np.isin(style, ("lines",)), 0.0, bond_radius)

    # half bonds of the atoms whose style has bonds
    has_bonds = np.isin(style, ("ball_and_stick", "sticks", "lines"))
    first, second = has_bonds[a], has_bonds[b]
    half_atom = np.concatenate([a[first], b[second]])
    half_start = np.concatenate([xyz[a[first]], xyz[b[second]]])
    half_end = np.concatenate(
        [xyz[a[first]] + vector[first] / 2, xyz[b[second]] - vector[second] / 2]
    )

    # spheres
    is_ion = scene.atom_kind() == "ion"
    radius = np.zeros(n)
    ball = style == "ball_and_stick"
    radius[ball] = np.where(scene.elements[ball] == "H", BALL_H, BALL) * scale[ball]
    stick = style == "sticks"
    radius[stick] = bond_radius[stick]
    sphere = style == "spheres"
    radius[sphere] = vdw_radii(scene.elements[sphere]) * scale[sphere]
    # an atom without any bond (an ion, a noble gas) is a small sphere; one whose
    # partners are only not drawn keeps the size of its style
    single = np.ones(n, dtype=bool)
    single[bonds.ravel()] = False
    lone = (owner >= 0) & single & np.isin(style, ("ball_and_stick", "sticks", "lines"))
    radius[lone] = np.maximum(radius[lone], LONE * scale[lone])
    ions = (owner >= 0) & is_ion & (style != "none")
    radius[ions] = np.maximum(radius[ions], LONE) * figure.ion_scale
    atoms = np.nonzero((owner >= 0) & (radius > 0))[0]

    found = Shapes(
        drawing=drawing,
        xyz=xyz,
        sphere_xyz=xyz[atoms],
        sphere_radius=radius[atoms],
        sphere_colour=colours[atoms],
        sphere_layer=owner[atoms],
        sphere_atom=atoms,
        half_start=half_start,
        half_end=half_end,
        half_colour=colours[half_atom],
        half_radius=bond_radius[half_atom],
        half_width=width[half_atom],
        half_layer=owner[half_atom],
        notes=notes,
    )

    # rings and traces, layer by layer
    ring_residue = np.array(
        [int(scene.resindex[ring[0]]) for ring in drawing.rings], dtype=np.int64
    )
    for number, layer in enumerate(layers):
        mask = drawing.masks[layer.name]
        if not layer.show or not mask.any():
            continue
        mine = [k for k, ring in enumerate(drawing.rings) if mask[ring].all()]
        if layer.rings:
            for k in mine:
                ring = drawing.rings[k]
                shade = (
                    colour_value(layer.ring_colour)
                    if layer.ring_colour
                    else tuple(int(v) for v in drawing.of(layer.name)[ring].mean(axis=0))
                )
                found.rings.append((xyz[ring], shade, number))  # type: ignore[arg-type]
        if layer.style == "trace":
            centre = {int(ring_residue[k]): xyz[drawing.rings[k]].mean(axis=0) for k in mine}
            residues = np.unique(scene.resindex[mask])
            residues = residues[scene.res_kind[residues] == "polymer"]  # not ions or water
            chains = scene.res_chain[residues]
            for chain in np.unique(chains):
                members = residues[chains == chain]
                if len(members) < 2:
                    continue
                points, shades = [], []
                for res in members.tolist():
                    inside_res = mask & (scene.resindex == res)
                    points.append(centre.get(res, xyz[inside_res].mean(axis=0)))
                    shades.append(drawing.of(layer.name)[inside_res].mean(axis=0))
                # a chain that is cut by the box is drawn in pieces
                path = np.array(points)
                breaks = np.nonzero(np.linalg.norm(np.diff(path, axis=0), axis=1) > 12.0)[0] + 1
                for piece, tint in zip(np.split(path, breaks), np.split(np.array(shades), breaks)):
                    if len(piece) >= 2:
                        curve, tints = smooth(piece, tint)
                        found.traces.append(
                            (curve, np.round(tints).astype(np.uint8), layer.trace_radius, number)
                        )
        if layer.surface is not None:  # a surface lies a radius and more outside its atoms
            pad = 2.0 + (layer.surface.probe if layer.surface.kind == "sas" else 0.0)
            found.reach += [xyz[mask] - pad, xyz[mask] + pad]
        if layer.label is not None:
            spec = layer.label
            chosen = np.nonzero(mask)[0]
            if spec.per == "atom":
                groups = [np.array([atom]) for atom in chosen.tolist()]
            elif spec.per == "residue":
                groups = [
                    chosen[scene.resindex[chosen] == r] for r in np.unique(scene.resindex[chosen])
                ]
            elif spec.per == "chain":
                chain_of = scene.res_chain[scene.resindex[chosen]]
                groups = [chosen[chain_of == c] for c in np.unique(chain_of)]
            elif spec.per == "component" and len(scene.component) == n:
                part = scene.component[chosen]
                groups = [chosen[part == c] for c in np.unique(part)]
            else:
                groups = [chosen]
            if len(groups) > 2000:
                notes.append(
                    f"layer {layer.name}: only the first 2000 of {len(groups)} labels are drawn"
                )
                groups = groups[:2000]
            for count, group in enumerate(groups, start=1):
                text = _label_text(scene, spec.text, int(group[0]), layer.name, count)
                found.labels.append((xyz[group].mean(axis=0), text, spec))

    drawn = owner >= 0
    for layer in layers:
        if layer.show and not drawing.masks[layer.name].any():
            notes.append(f"layer {layer.name}: it selects no atom")
    if figure.hydrogen_bonds is not None and drawn.any():
        rule = figure.hydrogen_bonds
        among = drawn.copy()
        if rule.between:
            among &= np.any([drawing.masks[name] for name in rule.between], axis=0)
        index = np.nonzero(among)[0]
        local = np.full(n, -1, dtype=np.int64)
        local[index] = np.arange(len(index))
        kept = scene.bonds[(local[scene.bonds] >= 0).all(axis=1)]
        triples = hydrogen_bonds(
            xyz[index], scene.elements[index], local[kept], rule.distance, rule.angle, cell
        )
        if len(triples) and len(rule.between) == 2:  # from one layer to the other
            one, other = (drawing.masks[name] for name in rule.between)
            donor, taker = index[triples[:, 0]], index[triples[:, 2]]
            triples = triples[(one[donor] & other[taker]) | (other[donor] & one[taker])]
        if len(triples):
            hydrogen, acceptor = index[triples[:, 1]], index[triples[:, 2]]
            reach = xyz[acceptor] - xyz[hydrogen]
            if cell is not None:  # to the nearest image of the acceptor
                reach = reach - np.round(reach @ np.linalg.inv(cell)) @ cell
            found.dashes = _dashes(xyz[hydrogen], xyz[hydrogen] + reach, rule.dash)
        notes.append(
            f"hydrogen bonds: {len(triples)} with donor-acceptor distance <= {rule.distance:g} A "
            f"and angle hydrogen-donor-acceptor <= {rule.angle:g} degrees"
        )

    if figure.counterion_links:
        ion_atoms = np.nonzero(drawn & is_ion)[0]
        charged = np.isin(scene.group, sorted(scene.charged))
        groups_atoms = np.nonzero(drawn & charged & (scene.elements != "H"))[0]
        if len(ion_atoms) and len(groups_atoms):
            distance, nearest = cKDTree(xyz[groups_atoms]).query(
                xyz[ion_atoms], distance_upper_bound=ION_LINK
            )
            near = np.isfinite(distance)
            found.links = np.stack([xyz[ion_atoms[near]], xyz[groups_atoms[nearest[near]]]], axis=1)

    if cell is not None and figure.box.show != "none":
        va, vb, vc = cell
        corners = np.array([0 * va, va, vb, vc, va + vb, va + vc, vb + vc, va + vb + vc])
        edges = [
            (0, 1),
            (0, 2),
            (0, 3),
            (1, 4),
            (1, 5),
            (2, 4),
            (2, 6),
            (3, 5),
            (3, 6),
            (4, 7),
            (5, 7),
            (6, 7),
        ]
        lines = np.array([[corners[i], corners[j]] for i, j in edges])
        if figure.box.show == "corners":  # the first and the last sixth of every edge
            sixth = (lines[:, 1] - lines[:, 0]) / 6.0
            lines = np.concatenate(
                [
                    np.stack([lines[:, 0], lines[:, 0] + sixth], axis=1),
                    np.stack([lines[:, 1] - sixth, lines[:, 1]], axis=1),
                ]
            )
        found.box_lines = lines
        if figure.annotations.box_lengths:
            for vector_, name in zip(cell, "abc"):
                length = float(np.linalg.norm(vector_))
                found.box_labels.append((vector_ / 2.0, f"{name} = {length:.1f} \u00c5"))

    for entry in figure.annotations.measurements:
        picked = [atom - 1 for atom in entry.atoms]
        if min(picked) < 0 or max(picked) >= n:
            notes.append(f"measurement {list(entry.atoms)}: the structure has {n} atoms; left out")
            continue
        if len(set(picked)) < len(picked):
            notes.append(f"measurement {list(entry.atoms)}: an atom is named twice; left out")
            continue
        spots = xyz[picked]
        if len(picked) == 2:
            value = ("distance", float(np.linalg.norm(spots[1] - spots[0])))
        elif len(picked) == 3:
            value = ("angle", float(angle(*spots)))
        else:
            value = ("torsion", float(dihedral(*spots)))
        unit = " \u00c5" if value[0] == "distance" else "\u00b0"
        found.measurements.append((xyz[picked], f"{value[1]:.{entry.decimals}f}{unit}", entry))

    if figure.crystal.faces and scene.faces and drawn.any():
        middle = xyz[drawn].mean(axis=0)
        size = float(np.linalg.norm(xyz[drawn].max(axis=0) - xyz[drawn].min(axis=0)))
        for hkl, normal in sorted(scene.faces.items()):
            normal = np.asarray(normal, dtype=float)
            reach = float(np.max((xyz[drawn] - middle) @ normal)) + 2.0
            start = middle + normal * reach
            tip = start + normal * float(np.clip(0.08 * size, 4.0, 12.0))
            found.arrows.append((start, tip, f"({hkl[0]} {hkl[1]} {hkl[2]})"))
            found.reach.append((tip + normal * 6.0)[None, :])  # with room for the indices

    if cell is not None and any(figure.periodic.images):
        _replicate(found, cell, figure.periodic.images)
    return found


def _replicate(found: Shapes, cell: Array, images: tuple[int, int, int]) -> None:
    """Add the periodic copies of the model (not of the box and the labels)."""
    na, nb, nc = images
    offsets = (
        np.array(
            [
                [i, j, k]
                for i in range(-na, na + 1)
                for j in range(-nb, nb + 1)
                for k in range(-nc, nc + 1)
                if (i, j, k) != (0, 0, 0)
            ]
        )
        @ cell
    )
    copies = len(offsets) + 1

    def tiled(points: Array) -> Array:
        return np.concatenate([points, *(points + offset for offset in offsets)])

    found.sphere_xyz = tiled(found.sphere_xyz)
    found.half_start, found.half_end = tiled(found.half_start), tiled(found.half_end)
    for name in (
        "sphere_radius",
        "sphere_colour",
        "sphere_layer",
        "sphere_atom",
        "half_colour",
        "half_radius",
        "half_width",
        "half_layer",
    ):
        value = getattr(found, name)
        setattr(found, name, np.concatenate([value] * copies))
    found.rings += [
        (points + offset, shade, layer)
        for offset in offsets
        for points, shade, layer in list(found.rings)
    ]
    found.traces += [
        (points + offset, shades, radius, layer)
        for offset in offsets
        for points, shades, radius, layer in list(found.traces)
    ]
    if len(found.dashes):
        found.dashes = np.concatenate(
            [found.dashes, *(found.dashes + offset for offset in offsets)]
        )
    if len(found.links):
        found.links = np.concatenate([found.links, *(found.links + offset for offset in offsets)])
