"""A recipe with its short forms written out.

A recipe may give the size of a crystal in angstrom, name a cross-section
that the definition of the crystal describes, or ask for a bundle of crystals.
Here these become what the builders take: numbers of layers, cells and
residues, pairs of faces, and pinned components. The counts come from the
lattice (``polysacc.build``); nothing is decided here.
"""

from __future__ import annotations

import copy
import math
from collections.abc import Iterable
from typing import Any

from polysacc.build import chain_repeat, layer_spacing, slab_lengths
from polysacc.defs.loader import Registry
from polysacc.recipe.model import (
    BundleSpec,
    ComponentSpec,
    CrystalSpec,
    FaceSpec,
    PinnedSpec,
    PlaceSpec,
    Recipe,
    RecipeError,
    SheetsSpec,
)

# a size that is a whole number of steps to within this is not rounded up further
WHOLE = 1e-6


def count_for(size: float, step: float) -> int:
    """The smallest whole number of steps that reaches a size (at least one)."""
    return max(1, math.ceil(size / step - WHOLE))


_count = count_for


def _face(hkl: tuple[int, int, int]) -> str:
    return "({} {} {})".format(*hkl)


def explicit_crystal(structure: CrystalSpec, registry: Registry) -> tuple[CrystalSpec, list[str]]:
    """The crystal with counts in place of sizes in angstrom and with pairs of
    faces in place of a named cross-section; and lines that say what the
    sizes became. A crystal the registry does not know is returned as it is."""
    if structure.crystal not in registry.crystals:
        return structure, []
    crystal = registry.crystal(structure.crystal)
    update: dict[str, object] = {}
    lines: list[str] = []
    try:
        if structure.section is not None:
            found = [entry for entry in crystal.sections if entry.id == structure.section]
            if not found:
                known = ", ".join(entry.id for entry in crystal.sections) or "none"
                raise ValueError(
                    f"crystal {crystal.id} has no cross-section named "
                    f"{structure.section!r}; it has: {known}"
                )
            entry = found[0]
            update["section"] = None
            update["center"] = entry.center
            if entry.sheets is not None:
                update["sheets"] = SheetsSpec(
                    hkl=entry.sheets.hkl,
                    chains=tuple(entry.sheets.chains),
                    shift=tuple(entry.sheets.shift) or None,
                )
                written = f"sheets {_face(entry.sheets.hkl)} with " + ", ".join(
                    str(count) for count in entry.sheets.chains
                )
            else:
                update["faces"] = tuple(FaceSpec(hkl=f.hkl, layers=f.layers) for f in entry.faces)
                written = "faces " + ", ".join(
                    f"{_face(f.hkl)} {f.layers} layers" for f in entry.faces
                )
            lines.append(
                f"cross-section {entry.id}: {entry.name}, {entry.chains} chains"
                + (f" ({entry.layout})" if entry.layout else "")
                + "; "
                + written
            )
        if structure.faces is not None and any(f.thickness is not None for f in structure.faces):
            faces = []
            for face in structure.faces:
                if face.thickness is None:
                    faces.append(face)
                    continue
                step = layer_spacing(crystal.id, face.hkl, registry)
                layers = _count(face.thickness, step)
                faces.append(FaceSpec(hkl=face.hkl, layers=layers))
                lines.append(
                    f"faces {_face(face.hkl)}: {face.thickness:g} A asked for; {layers} layers "
                    f"of {step:.3f} A, {layers * step:.2f} A"
                )
            update["faces"] = tuple(faces)
        slab = structure.slab
        if slab is not None and (slab.span is not None or slab.thickness is not None):
            along, plane = slab_lengths(crystal.id, slab.hkl, registry)
            width: int | None = slab.width
            thick: int | None = slab.layers
            if slab.span is not None:
                width = _count(slab.span, along)
                lines.append(
                    f"slab {_face(slab.hkl)}: {slab.span:g} A along the surface asked for; "
                    f"{width} cells of {along:.3f} A, {width * along:.2f} A"
                )
            if slab.thickness is not None:
                thick = _count(slab.thickness, plane)
                lines.append(
                    f"slab {_face(slab.hkl)}: {slab.thickness:g} A thick asked for; {thick} "
                    f"lattice planes of {plane:.3f} A, {thick * plane:.2f} A"
                )
            update["slab"] = slab.model_copy(
                update={"width": width, "layers": thick, "span": None, "thickness": None}
            )
        if structure.length is not None:
            repeat, residues = chain_repeat(crystal.id, registry)
            update["length"] = None
            if structure.periodic_chain:
                cells = _count(structure.length, repeat)
                update["repeats"] = cells
                lines.append(
                    f"chains: {structure.length:g} A asked for; {cells} cells of "
                    f"{repeat:.3f} A, {cells * repeat:.2f} A"
                )
            else:
                rise = repeat / residues
                dp = _count(structure.length, rise)
                update["dp"] = dp
                lines.append(
                    f"chains: {structure.length:g} A asked for; {dp} residues of "
                    f"{rise:.3f} A, {dp * rise:.2f} A"
                )
    except ValueError as error:
        raise RecipeError(f"structure: {error}") from error
    if not update:
        return structure, []
    return structure.model_copy(update=update), lines


def bundle_points(bundle: BundleSpec) -> list[tuple[float, float, bool]]:
    """Where the crystals of a bundle go: x and y from the middle of the
    bundle, in angstrom, and whether the crystal is turned over."""
    n, d = bundle.count, bundle.spacing
    cells: list[tuple[float, float, int]] = []  # x, y and the number that decides the turn
    if bundle.pattern == "row":
        cells = [(i * d, 0.0, i) for i in range(n)]
    elif bundle.pattern == "square":
        columns = math.ceil(math.sqrt(n))
        cells = [
            ((i % columns) * d, (i // columns) * d, i % columns + i // columns) for i in range(n)
        ]
    else:
        reach = n  # a hexagon of this many rings holds more than n points
        points = []
        for row in range(-reach, reach + 1):
            for column in range(-reach, reach + 1):
                x = (column + 0.5 * row) * d
                y = row * d * math.sqrt(3.0) / 2.0
                angle = math.atan2(y, x) % (2.0 * math.pi)
                points.append((round(math.hypot(x, y), 6), round(angle, 6), x, y, row))
        cells = [(x, y, row) for _, _, x, y, row in sorted(points)[:n]]
    low_x, high_x = min(c[0] for c in cells), max(c[0] for c in cells)
    low_y, high_y = min(c[1] for c in cells), max(c[1] for c in cells)
    middle = ((low_x + high_x) / 2.0, (low_y + high_y) / 2.0)
    return [
        (x - middle[0], y - middle[1], bundle.antiparallel and turn % 2 == 1)
        for x, y, turn in cells
    ]


def _bundle(component: ComponentSpec) -> tuple[list[ComponentSpec], str]:
    bundle = component.bundle
    assert bundle is not None
    at = bundle.center or (0.0, 0.0)
    made = []
    for name, (x, y, turned) in zip(component.names(), bundle_points(bundle)):
        pinned = PinnedSpec(
            position=(round(at[0] + x, 4), round(at[1] + y, 4), None),
            rotation=(180.0, 0.0, 0.0) if turned else (0.0, 0.0, 0.0),
        )
        made.append(
            component.model_copy(
                update={"name": name, "bundle": None, "place": PlaceSpec(pinned=pinned)}
            )
        )
    over = sum(flipped for _, _, flipped in bundle_points(bundle))
    line = (
        f"bundle {component.name}: {bundle.count} crystals, {bundle.pattern}, "
        f"{bundle.spacing:g} A from centre to centre"
        + (f", {over} of them turned over (antiparallel)" if bundle.antiparallel else "")
        + f"; components {made[0].name} to {made[-1].name}"
    )
    return made, line


def bundle_components(
    component: dict[str, Any], bundle: dict[str, Any], taken: Iterable[str] = ()
) -> list[dict[str, Any]]:
    """A component of a recipe, as plain data, made into the pinned
    components of a bundle of it (``bundle``: the keys of a recipe's
    ``bundle``): what a form shows after "make a bundle". The names are
    ``name_1``, ``name_2`` and so on; ``taken`` are names of other components,
    which are not used again."""
    stem = str(component["name"])
    used = set(taken)
    spec = BundleSpec.model_validate(bundle)
    number = 1
    while any(f"{stem}_{i + 1}" in used for i in range(spec.count)):
        number += 1
        stem = f"{component['name']}{number}"
    plain = {
        key: value for key, value in component.items() if key not in ("bundle", "place", "copies")
    }
    entry = ComponentSpec.model_validate({**plain, "name": stem, "bundle": bundle})
    made, _ = _bundle(entry)
    return [
        {
            **copy.deepcopy(plain),
            "name": one.name,
            "copies": 1,
            "place": one.place.model_dump(mode="json", exclude_none=False, include={"pinned"}),
        }
        for one in made
    ]


def _short(structure: object) -> bool:
    if not isinstance(structure, CrystalSpec):
        return False
    slab = structure.slab
    return (
        structure.section is not None
        or structure.length is not None
        or any(face.thickness is not None for face in structure.faces or ())
        or (slab is not None and (slab.span is not None or slab.thickness is not None))
    )


def has_short_forms(recipe: Recipe) -> bool:
    """Whether the recipe has a size in angstrom, a named cross-section or a
    bundle, which :func:`explicit_recipe` would write out."""
    return _short(recipe.structure) or any(
        component.bundle is not None or _short(component.structure)
        for component in recipe.components
    )


def explicit_recipe(recipe: Recipe, registry: Registry) -> tuple[Recipe, list[str]]:
    """The recipe with every size in angstrom, named cross-section and bundle
    written out, and the lines for the log that say what they became. A
    recipe that uses none of them is returned as it is."""
    lines: list[str] = []
    update: dict[str, object] = {}
    if isinstance(recipe.structure, CrystalSpec):
        structure, notes = explicit_crystal(recipe.structure, registry)
        if notes:
            update["structure"] = structure
            lines += notes
    components: list[ComponentSpec] = []
    for component in recipe.components:
        if isinstance(component.structure, CrystalSpec):
            structure, notes = explicit_crystal(component.structure, registry)
            if notes:
                component = component.model_copy(update={"structure": structure})
                lines += [f"{component.name}: {note}" for note in notes]
        if component.bundle is not None:
            if recipe.box is not None and bundle_needs_center(recipe, component.bundle):
                raise RecipeError(
                    f"component {component.name}: the box has a length along x or y, so the "
                    "bundle needs center (x and y of its middle, in angstrom)"
                )
            made, line = _bundle(component)
            components += made
            lines.append(line)
        else:
            components.append(component)
    if tuple(components) != recipe.components:
        update["components"] = tuple(components)
    if not update:
        return recipe, []
    return recipe.model_copy(update=update), lines


def bundle_needs_center(recipe: Recipe, bundle: BundleSpec) -> bool:
    """Positions are counted from the corner of a box whose lengths are
    given; in a box that is fitted they only say where the crystals are
    relative to each other."""
    box = recipe.box
    return bundle.center is None and box is not None and (box.x is not None or box.y is not None)
