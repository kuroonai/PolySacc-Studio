"""Put several built structures into one box.

The model is that of Packmol (Martinez, Andrade, Birgin and Martinez,
J. Comput. Chem. 2009, 30, 2157-2164, doi:10.1002/jcc.21224): every body is
rigid; it is either pinned at a position and rotation that are given, or a
number of copies of it are packed at random into a region; and no two atoms
of different bodies may be closer than a tolerance. Unlike Packmol, a packed
copy is placed by random trials that are kept or thrown away; nothing is
moved afterwards. That is enough for dilute systems, and a crowded region is
reported, not forced.

The tolerance shapes the starting configuration only and is not a
force-field parameter.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from typing import Any, Literal

import numpy as np
from numpy.typing import NDArray
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from polysacc.core.cancel import checkpoint
from polysacc.core.neighbors import image_vectors
from polysacc.core.system import Box, System

Array = NDArray[np.float64]
Slice = tuple[float, float]  # a range of z, in angstrom; it goes up from the first value
Position = tuple[float | None, float | None, float | None]
Kind = Literal["between", "above", "below"]

# Smallest distance, in angstrom, between atoms of different bodies: the value
# the Packmol documentation gives as usual for systems at room temperature
# and pressure ("tolerance 2.0").
TOLERANCE = 2.0
ATTEMPTS = 1000
# Free space, in angstrom, left on each side of the pinned components along a
# direction whose box length is taken from them: the padding a single
# structure is given by default (recipe, ``structure.padding``).
PADDING = 10.0
# Box vectors of two periodic structures count as equal within this, in angstrom.
MATCH = 0.01
AXES = "xyz"


class PlacementError(ValueError):
    """The bodies cannot be put together as asked."""


@dataclass(frozen=True)
class Named:
    """A region given by pinned bodies: the space between two of them, or
    above or below one, along z."""

    kind: Kind
    names: tuple[str, ...]


@dataclass(frozen=True)
class Pinned:
    """One body at a set place. ``position`` is where the centre of its
    bounding box goes, in the frame of the box; ``None`` for an axis puts it
    at the middle of the box (a periodic body fills the box there, so all of
    it lies inside). ``rotation`` is three angles in
    degrees, about x, then y, then z, about that centre."""

    name: str
    system: System
    position: Position = (None, None, None)
    rotation: tuple[float, float, float] = (0.0, 0.0, 0.0)


@dataclass(frozen=True)
class Packed:
    """Copies of a body, each placed at random in ``region`` (the whole box
    when it is ``None``). ``copies`` holds one structure for each copy."""

    name: str
    copies: tuple[System, ...]
    region: Slice | Named | None = None


@dataclass(frozen=True)
class Placement:
    """The bodies where they were put, in the order they were given (the
    copies of one packed body after each other), with the name of each."""

    systems: tuple[System, ...]
    labels: tuple[str, ...]
    box: Box
    pinned: dict[str, System]
    record: dict[str, Any]


def _periodic(system: System) -> tuple[bool, bool, bool]:
    return (False, False, False) if system.box is None else system.box.periodic


def _centre(xyz: Array) -> Array:
    centre: Array = (xyz.min(axis=0) + xyz.max(axis=0)) / 2.0
    return centre


def turn(system: System, rotation: Sequence[float]) -> System:
    """The structure turned about the centre of its bounding box. A periodic
    structure can only be turned so that each of its periodic box vectors
    stays itself or becomes its opposite."""
    if not any(abs(float(angle)) > 1e-12 for angle in rotation):
        return system
    matrix = Rotation.from_euler("xyz", list(rotation), degrees=True).as_matrix()
    bond_image = system.bond_image
    if system.box is not None:
        for axis, periodic in enumerate(system.box.periodic):
            vector = np.asarray(system.box.matrix, dtype=float)[axis]
            turned = matrix @ vector
            if periodic and float(np.abs(turned + vector).max()) <= 1e-6:
                # the box vector now points the other way: a bond that went to the
                # next image along it goes to the one before
                bond_image = bond_image.copy()
                bond_image[:, axis] *= -1
            elif periodic and float(np.abs(turned - vector).max()) > 1e-6:
                raise PlacementError(
                    f"a structure that is periodic along {AXES[axis]} cannot be turned by "
                    f"{tuple(float(a) for a in rotation)} degrees: its box vector along "
                    f"{AXES[axis]} would point another way. Turn it by 180 degrees about an "
                    "axis that keeps its periodic directions, or build it finite"
                )
    centre = _centre(system.xyz)
    xyz = (system.xyz - centre) @ matrix.T + centre
    return replace(system, xyz=xyz, bond_image=bond_image, provenance=dict(system.provenance))


def compose_box(
    pinned: Sequence[tuple[str, System]],
    lengths: tuple[float | None, float | None, float | None] = (None, None, None),
) -> Box:
    """The box of the whole: along a direction in which a pinned structure is
    periodic, the box vector of that structure (all such structures must have
    the same one); along the others, the length given."""
    rows: list[Array | None] = [None, None, None]
    owner: list[str] = ["", "", ""]
    for name, system in pinned:
        if system.box is None:
            continue
        matrix = np.asarray(system.box.matrix, dtype=float)
        for axis, periodic in enumerate(system.box.periodic):
            if not periodic:
                continue
            row = rows[axis]
            if row is None:
                rows[axis], owner[axis] = matrix[axis], name
            elif float(np.abs(row - matrix[axis]).max()) > MATCH:
                raise PlacementError(
                    f"{owner[axis]} and {name} are both periodic along {AXES[axis]} but their "
                    f"box vectors differ: {np.round(row, 3).tolist()} and "
                    f"{np.round(matrix[axis], 3).tolist()} A. Make them the same size along "
                    "that direction, or build one of them finite"
                )
    for axis in range(3):
        if rows[axis] is not None:
            if lengths[axis] is not None:
                raise PlacementError(
                    f"the box length along {AXES[axis]} is fixed by {owner[axis]}, which is "
                    f"periodic in that direction ({float(np.linalg.norm(rows[axis])):.3f} A); "
                    "leave it out"
                )
            continue
        length = lengths[axis]
        if length is None:
            raise PlacementError(
                f"the box needs a length along {AXES[axis]}: no component is periodic in "
                "that direction"
            )
        row = np.zeros(3)
        row[axis] = float(length)
        rows[axis] = row
    try:
        return Box(np.array(rows, dtype=float))
    except ValueError as error:
        raise PlacementError(f"the box of the components cannot be used: {error}") from error


def pin(system: System, position: Position, rotation: Sequence[float], box: Box) -> System:
    """The structure turned and moved to its place in ``box``."""
    turned = turn(system, rotation)
    centre = _centre(turned.xyz)
    matrix = np.asarray(box.matrix, dtype=float)
    middle = matrix.sum(axis=0) / 2.0
    shift = np.zeros(3)
    for axis, (wanted, periodic) in enumerate(zip(position, _periodic(system))):
        if wanted is not None:
            shift[axis] = float(wanted) - centre[axis]
        elif periodic:
            # along its own box vector the body is moved by whole atoms' width only:
            # the middle of its atoms goes to the middle of that box vector
            shift += (0.5 - (centre @ np.linalg.inv(matrix))[axis]) * matrix[axis]
        else:
            shift[axis] = middle[axis] - centre[axis]
    return replace(turned, xyz=turned.xyz + shift, box=None, provenance=dict(turned.provenance))


def _height(box: Box) -> float:
    return float(np.asarray(box.matrix, dtype=float)[2, 2])


def free_slice(kind: Kind, names: Sequence[str], pinned: Mapping[str, System], box: Box) -> Slice:
    """The range of z between two pinned bodies (going up from the top of the
    first to the bottom of the second, through the top of the box if the
    second lies lower), or above or below one body up to the next pinned body
    or, where there is none, to the periodic image of the lowest or highest."""
    for name in names:
        if name not in pinned:
            raise PlacementError(
                f"a region names {name!r}, which is not a pinned component "
                f"(pinned: {', '.join(pinned) or 'none'})"
            )
    extent = {
        name: (float(np.min(s.xyz[:, 2])), float(np.max(s.xyz[:, 2]))) for name, s in pinned.items()
    }
    if kind == "between":
        if len(names) != 2 or names[0] == names[1]:
            raise PlacementError("a region between components names two different components")
        return (extent[names[0]][1], extent[names[1]][0])
    (name,) = names
    low, high = extent[name]
    others = [value for other, value in extent.items() if other != name]
    if kind == "above":
        higher = [bottom for bottom, _ in others if bottom >= high]
        return (high, min(higher) if higher else min(bottom for bottom, _ in extent.values()))
    lower = [top for _, top in others if top <= low]
    return (max(lower) if lower else max(top for _, top in extent.values()), low)


def slice_zones(region: Slice, box: Box) -> tuple[Slice, ...]:
    """The slice as ranges of z inside the box: two when it goes through the
    top of the box."""
    low, high = region
    top = _height(box)
    if high > low:
        return ((low, high),)
    return tuple(zone for zone in ((low, top), (0.0, high)) if zone[1] - zone[0] > 1e-6)


def _wrapped(xyz: Array, matrix: Array) -> Array:
    fractions = xyz @ np.linalg.inv(matrix)
    wrapped: Array = (fractions - np.floor(fractions)) @ matrix
    return wrapped


class _Bodies:
    """The atoms placed so far, for the question how near a new body comes."""

    def __init__(self, box: Box) -> None:
        self.matrix = np.asarray(box.matrix, dtype=float)
        self.images = image_vectors(self.matrix, (True, True, True))
        self._points: list[Array] = []
        self._owner: list[int] = []
        self._tree: cKDTree | None = None
        self.count = 0

    def nearest(self, xyz: Array, limit: float = np.inf) -> tuple[float, int]:
        """Smallest distance from these atoms to an atom placed before, with
        periodic images, and the body that atom belongs to; (inf, -1) when
        there is none within ``limit``."""
        if self._tree is None:
            return float("inf"), -1
        wrapped = _wrapped(xyz, self.matrix)
        best, body = float("inf"), -1
        owner = np.concatenate([np.full(len(p), o) for p, o in zip(self._points, self._owner)])
        for vector in self.images:
            distance, index = self._tree.query(wrapped + vector, distance_upper_bound=limit)
            nearest = int(np.argmin(distance))
            if float(distance[nearest]) < best:
                best, body = float(distance[nearest]), int(owner[index[nearest]])
        return best, body

    def own_images(self, xyz: Array, skip: tuple[bool, bool, bool], limit: float) -> float:
        """Smallest distance between the atoms and their own periodic images,
        up to ``limit``; images along the directions in ``skip`` (in which the
        body is itself periodic) are left out."""
        tree = cKDTree(xyz)
        best = float("inf")
        # a body longer than the box can meet images that are several boxes away
        span = np.ptp(xyz @ np.linalg.inv(self.matrix), axis=0)
        reach = [0 if s else int(np.ceil(float(extent))) for s, extent in zip(skip, span)]
        for i in range(-reach[0], reach[0] + 1):
            for j in range(-reach[1], reach[1] + 1):
                for k in range(-reach[2], reach[2] + 1):
                    if (i, j, k) == (0, 0, 0):
                        continue
                    vector = np.array([i, j, k], dtype=float) @ self.matrix
                    distance, _ = tree.query(xyz + vector, distance_upper_bound=limit)
                    best = min(best, float(distance.min()))
                    if best < limit:
                        return best
        return best

    def add(self, xyz: Array) -> None:
        self._points.append(_wrapped(xyz, self.matrix))
        self._owner.append(self.count)
        self.count += 1
        self._tree = cKDTree(np.vstack(self._points))


def smallest_distance(systems: Sequence[System], box: Box) -> float | None:
    """Smallest distance between atoms of two different bodies, with periodic
    images; ``None`` for fewer than two bodies."""
    bodies = _Bodies(box)
    best = float("inf")
    for system in systems:
        best = min(best, bodies.nearest(system.xyz)[0])
        bodies.add(system.xyz)
    return best if np.isfinite(best) else None


def _inside(name: str, system: System, source: System, box: Box) -> None:
    matrix = np.asarray(box.matrix, dtype=float)
    fractions = system.xyz @ np.linalg.inv(matrix)
    for axis, periodic in enumerate(_periodic(source)):
        if periodic:
            continue
        low, high = float(np.min(fractions[:, axis])), float(np.max(fractions[:, axis]))
        if low < -1e-9 or high > 1.0 + 1e-9:
            length = float(np.linalg.norm(matrix[axis]))
            raise PlacementError(
                f"{name} reaches outside the box along {AXES[axis]}: it spans "
                f"{low * length:.2f} to {high * length:.2f} A of a box of {length:.2f} A. "
                "Move it or make the box longer"
            )


def _fitted(
    fixed: list[Pinned],
    lengths: tuple[float | None, float | None, float | None],
    padding: float,
) -> tuple[list[Pinned], tuple[float | None, float | None, float | None]]:
    """The lengths with those that are missing taken from the pinned
    components, and the components at their places in that box."""
    periodic = [any(_periodic(c.system)[axis] for c in fixed) for axis in range(3)]
    missing = [axis for axis in range(3) if lengths[axis] is None and not periodic[axis]]
    if not missing or not fixed:
        return fixed, lengths
    # where each component lies along the missing directions: at its position,
    # or with its centre at zero when none is given
    spans = []
    for component in fixed:
        xyz = turn(component.system, component.rotation).xyz
        centre = _centre(xyz)
        low, high = xyz.min(axis=0) - centre, xyz.max(axis=0) - centre
        at = np.array([0.0 if p is None else float(p) for p in component.position])
        spans.append((at + low, at + high, at))
    found = list(lengths)
    moved = [list(component.position) for component in fixed]
    for axis in missing:
        bottom = min(float(low[axis]) for low, _, _ in spans)
        top = max(float(high[axis]) for _, high, _ in spans)
        found[axis] = top - bottom + 2.0 * padding
        for number, (_, _, at) in enumerate(spans):
            moved[number][axis] = float(at[axis]) - bottom + padding
    placed = [
        replace(component, position=(position[0], position[1], position[2]))
        for component, position in zip(fixed, moved)
    ]
    return placed, (found[0], found[1], found[2])


def _try_copy(
    body: System,
    region: Slice | None,
    box: Box,
    rng: np.random.Generator,
) -> Array | None:
    """One random placement of the body, or ``None`` if, turned this way, it
    is taller than its region."""
    matrix = np.asarray(box.matrix, dtype=float)
    turn_matrix = Rotation.random(random_state=rng).as_matrix()
    xyz = (body.xyz - _centre(body.xyz)) @ turn_matrix.T
    # the whole copy inside the box along every direction in which it fits;
    # anywhere along one in which it is longer than the box
    fractions = xyz @ np.linalg.inv(matrix)
    below_box, above_box = -fractions.min(axis=0), fractions.max(axis=0)
    fits = below_box + above_box <= 1.0
    low_box = np.where(fits, below_box, 0.0)
    room = np.where(fits, 1.0 - below_box - above_box, 1.0)
    centre = (low_box + rng.random(3) * room) @ matrix
    if region is not None:
        low, high = region
        if high <= low:
            high += _height(box)
        below, above = float(-xyz[:, 2].min()), float(xyz[:, 2].max())
        if high - low < below + above:
            return None
        centre[2] = rng.uniform(low + below, high - above)
    placed: Array = xyz + centre
    return placed


def place(
    components: Sequence[Pinned | Packed],
    *,
    lengths: tuple[float | None, float | None, float | None] = (None, None, None),
    padding: float = PADDING,
    tolerance: float = TOLERANCE,
    attempts: int = ATTEMPTS,
    seed: int = 0,
) -> Placement:
    """Put the components into one box.

    Pinned components go where they are asked to; packed ones are then placed
    in the order given, copy by copy, each by up to ``attempts`` random trials
    that are kept only if every atom is at least ``tolerance`` from every atom
    of the bodies placed before and from the periodic images of the copy
    itself, and so that all of it lies inside the box where it fits. The box
    is periodic in all three directions. The same ``seed`` gives the same
    result.

    A box length that is not given, along a direction in which no pinned
    component is periodic, is taken from the pinned components: what they
    span there plus ``padding`` on each side. Positions along such a
    direction say where the components lie relative to each other; the whole
    is moved so that the lowest atom is ``padding`` above the bottom of the
    box.
    """
    names = [component.name for component in components]
    if len(set(names)) != len(names):
        raise PlacementError("the components need different names")
    for component in components:
        if isinstance(component, Packed):
            for copy in component.copies:
                if any(_periodic(copy)):
                    raise PlacementError(
                        f"{component.name} is periodic and has to be pinned: a periodic "
                        "structure cannot be placed at random"
                    )
    fixed = [c for c in components if isinstance(c, Pinned)]
    fixed, lengths = _fitted(fixed, lengths, padding)
    box = compose_box([(c.name, c.system) for c in fixed], lengths)
    matrix = np.asarray(box.matrix, dtype=float)
    if tolerance * 2.0 > float(np.linalg.norm(matrix, axis=1).min()):
        raise PlacementError("the box is smaller than twice the tolerance")

    bodies = _Bodies(box)
    owners: list[str] = []
    pinned: dict[str, System] = {}
    smallest = float("inf")
    for component in fixed:
        system = pin(component.system, component.position, component.rotation, box)
        _inside(component.name, system, component.system, box)
        itself = bodies.own_images(system.xyz, _periodic(component.system), tolerance)
        if itself < tolerance:
            raise PlacementError(
                f"{component.name} comes within {itself:.2f} A of its own periodic image "
                f"(tolerance {tolerance:g} A); make the box longer"
            )
        distance, other = bodies.nearest(system.xyz)
        if distance < tolerance:
            raise PlacementError(
                f"{component.name} and {owners[other]} overlap: their nearest atoms are "
                f"{distance:.2f} A apart (tolerance {tolerance:g} A). Move one of them"
            )
        smallest = min(smallest, distance)
        bodies.add(system.xyz)
        owners.append(component.name)
        pinned[component.name] = system

    placed: dict[str, list[System]] = {}
    record: dict[str, Any] = {"tolerance": tolerance, "seed": seed, "components": []}
    for index, component in enumerate(components):
        if isinstance(component, Pinned):
            centre = _centre(pinned[component.name].xyz)
            record["components"].append(
                {
                    "name": component.name,
                    "placement": "pinned",
                    "copies": 1,
                    "centres": [[float(v) for v in centre]],
                    "tries": 0,
                }
            )
            continue
        region = component.region
        if isinstance(region, Named):
            region = free_slice(region.kind, region.names, pinned, box)
        if region is not None and not (
            0.0 <= region[0] <= _height(box) and 0.0 <= region[1] <= _height(box)
        ):
            raise PlacementError(
                f"the region of {component.name}, z from {region[0]:g} to {region[1]:g} A, "
                f"is not inside the box (0 to {_height(box):.2f} A)"
            )
        done: list[System] = []
        centres: list[list[float]] = []
        tries = 0
        for number, body in enumerate(component.copies):
            rng = np.random.default_rng([seed, index, number])
            found: Array | None = None
            for _ in range(attempts):
                checkpoint()
                tries += 1
                xyz = _try_copy(body, region, box, rng)
                if xyz is None:
                    continue
                if bodies.own_images(xyz, (False, False, False), tolerance) < tolerance:
                    continue
                distance, _other = bodies.nearest(xyz, tolerance)
                if distance < tolerance:
                    continue
                found = xyz
                break
            if found is None:
                where = (
                    "the box" if region is None else f"z from {region[0]:.2f} to {region[1]:.2f} A"
                )
                raise PlacementError(
                    f"{component.name}: copy {number + 1} of {len(component.copies)} found no "
                    f"place in {where} in {attempts} tries ({number} placed). Ask for fewer "
                    "copies, a larger region or box, a smaller molecule, or place them with "
                    "Packmol (placement.packer: packmol)"
                )
            smallest = min(smallest, bodies.nearest(found)[0])
            bodies.add(found)
            owners.append(component.name)
            done.append(replace(body, xyz=found, box=None, provenance=dict(body.provenance)))
            centres.append([float(v) for v in _centre(found)])
        placed[component.name] = done
        record["components"].append(
            {
                "name": component.name,
                "placement": "packed",
                "copies": len(done),
                "centres": centres,
                "tries": tries,
                "region": None if region is None else [float(region[0]), float(region[1])],
            }
        )

    systems: list[System] = []
    labels: list[str] = []
    for component in components:
        group = (
            [pinned[component.name]] if isinstance(component, Pinned) else placed[component.name]
        )
        systems += group
        labels += [component.name] * len(group)
    record["smallest_distance"] = None if not np.isfinite(smallest) else smallest
    return Placement(tuple(systems), tuple(labels), box, pinned, record)
