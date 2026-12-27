"""From a figure and a structure to what is drawn: which atoms each layer
holds, the colour of every atom, the colour key, and the structure behind a
figure (a recipe that is built, or a structure file that is read). Arrays
only; the drawing itself is in ``polysacc.draw``.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

import numpy as np
import yaml
from numpy.typing import NDArray
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from polysacc.chem import exposure
from polysacc.core.elements import VDW_RADII
from polysacc.core.shapes import find_rings
from polysacc.core.system import System
from polysacc.io import read_gro, read_mmcif, read_pdb, read_xyz
from polysacc.recipe.figure import (
    SCHEMES,
    Figure,
    Layer,
    Select,
    colour_value,
    palette_colours,
    parse_figure,
    residue_numbers,
)
from polysacc.recipe.model import RecipeError, parse_recipe
from polysacc.recipe.scene import Scene

Colours = NDArray[np.uint8]
Mask = NDArray[np.bool_]

# Display colours of the elements (the usual CPK-like scheme of viewers).
ELEMENT_COLOURS: dict[str, tuple[int, int, int]] = {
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
PLAIN = (176, 176, 176)  # what a scheme has nothing to say about
OTHER_RADIUS = 1.8  # angstrom, for an element without a tabulated radius; display only
# share of the probe sphere above which an atom counts as at the surface; the
# value the functionalization uses (polysacc.chem.engine.SURFACE_EXPOSURE)
SURFACE_EXPOSURE = 0.01
# Covalent radii in angstrom, to find the bonds of a structure file that lists
# none: Cordero et al., Dalton Trans. 2008, 2832 (doi:10.1039/B801115J). Two
# atoms are bonded when they are closer than the sum of their radii plus 0.45
# A, the tolerance of Open Babel (O'Boyle et al., J. Cheminf. 2011, 3, 33). For
# display only; a topology is never made from these.
COVALENT_RADII = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "P": 1.07, "S": 1.05,
                  "Cl": 1.02}  # fmt: skip
BOND_TOLERANCE = 0.45
WATER_NAMES = {"HOH", "WAT", "SOL", "TIP3", "TIP", "SPC", "SPCE", "H2O", "TP3", "OPC"}


def vdw_radii(elements: NDArray[np.str_]) -> NDArray[np.float64]:
    """Van der Waals radius of each atom, for spheres and surfaces."""
    unique, inverse = np.unique(elements, return_inverse=True)
    values = np.array([VDW_RADII.get(str(e), OTHER_RADIUS) for e in unique])
    radii: NDArray[np.float64] = values[inverse]
    return radii


# ------------------------------------------------------------------ sources
def guess_bonds(xyz: NDArray[np.float64], elements: NDArray[np.str_]) -> NDArray[np.int64]:
    """Bonds from distances, for a file without them (see ``COVALENT_RADII``)."""
    radii = np.array([COVALENT_RADII.get(str(e), 0.0) for e in elements])
    bonding = np.nonzero(radii > 0.0)[0]
    if len(bonding) < 2:
        return np.zeros((0, 2), dtype=np.int64)
    reach = 2.0 * float(radii.max()) + BOND_TOLERANCE
    pairs = cKDTree(xyz[bonding]).query_pairs(reach, output_type="ndarray")
    a, b = bonding[pairs[:, 0]], bonding[pairs[:, 1]]
    distance = np.linalg.norm(xyz[a] - xyz[b], axis=1)
    keep = (distance < radii[a] + radii[b] + BOND_TOLERANCE) & (distance > 0.4)
    keep &= ~((elements[a] == "H") & (elements[b] == "H"))
    bonds: NDArray[np.int64] = np.column_stack([a[keep], b[keep]]).astype(np.int64)
    return bonds


def _by_molecule(system: System) -> System:
    """The structure with one residue for each molecule, by the bonds found
    from the distances, and with those bonds. The order of the atoms stays;
    an atom without a bond is named after its element, three atoms H, H, O HOH."""
    bonds = guess_bonds(np.asarray(system.xyz, dtype=float), system.elements)
    n = system.n_atoms
    graph = coo_matrix((np.ones(len(bonds)), (bonds[:, 0], bonds[:, 1])), shape=(n, n))
    _, molecule = connected_components(graph, directed=False)
    # residues are numbered in the order in which their first atoms stand
    _, first, resindex = np.unique(molecule, return_index=True, return_inverse=True)
    order = np.argsort(np.argsort(first))
    resindex = order[resindex]
    count = len(first)
    sizes = np.bincount(resindex, minlength=count)
    names = np.full(count, str(system.res_names[0]), dtype=object)
    for res in np.nonzero(sizes <= 3)[0]:
        elements = sorted(system.elements[resindex == res].tolist())
        if len(elements) == 1:
            names[res] = elements[0].upper()
        elif elements == ["H", "H", "O"]:
            names[res] = "HOH"
    return replace(
        system,
        resindex=resindex.astype(np.int64),
        res_names=names.astype(str),
        res_defs=np.full(count, str(system.res_defs[0])),
        res_links=[{} for _ in range(count)],
        res_seq=np.arange(1, count + 1, dtype=np.int64),
        res_chain=np.zeros(count, dtype=np.int64),
        res_mods=[{} for _ in range(count)],
        bonds=bonds,
        bond_image=np.zeros((len(bonds), 3), dtype=np.int64),
    )


def scene_from_system(system: System) -> Scene:
    """A scene of a structure that was read from a file: no recipe, no
    definitions. Water is known by its residue name or its three atoms, an
    ion by being a residue of one atom. A file that names no residues (XYZ:
    every atom in one residue, no bonds) is first divided into its molecules."""
    if system.n_residues == 1 and system.n_atoms > 1 and not len(system.bonds):
        system = _by_molecule(system)
    counts = np.bincount(system.resindex, minlength=system.n_residues)
    names = np.char.upper(system.res_names.astype(str))
    water = np.isin(names, list(WATER_NAMES)) | (counts == 3) & np.array(
        [
            sorted(system.elements[system.resindex == res].tolist()) == ["H", "H", "O"]
            if counts[res] == 3
            else False
            for res in range(system.n_residues)
        ],
        dtype=bool,
    )
    kind = np.where(water, "solvent", np.where(counts == 1, "ion", "polymer"))
    xyz = np.asarray(system.xyz, dtype=float)
    inside = (system.bond_image == 0).all(axis=1)
    bonds = system.bonds[inside]
    if not len(system.bonds):
        bonds = guess_bonds(xyz, system.elements)
    empty = np.full(system.n_atoms, "", dtype=str)
    box = None if system.box is None else np.asarray(system.box.matrix, dtype=float)
    # a box of 1 x 1 x 1 A stands in files for "no box" (the PDB format asks for it)
    if box is not None and np.allclose(box, np.eye(3)):
        box = None
    return Scene(
        xyz=xyz,
        elements=system.elements,
        names=system.names,
        resindex=system.resindex,
        types=system.types,
        charges=system.charges,
        group=empty,
        site=empty.copy(),
        res_names=system.res_names,
        res_seq=system.res_seq,
        res_chain=system.res_chain,
        res_kind=kind.astype(str),
        res_mods=[dict(mods) for mods in system.res_mods],
        chain_ids=system.chain_ids,
        bonds=bonds,
        box=box,
        image_bonds=system.bonds[~inside],
        image_shifts=system.bond_image[~inside],
    )


READERS = {".pdb": read_pdb, ".gro": read_gro, ".cif": read_mmcif, ".xyz": read_xyz}


def needs_exposure(figure: Figure) -> bool:
    return any(
        layer.colour == "exposure" or layer.select.exposure is not None for layer in figure.layers
    )


def add_exposure(scene: Scene, system: System) -> None:
    """Fill ``scene.exposed`` (the accessible fraction of every atom)."""
    if scene.exposed is None:
        fraction, _ = exposure(system, np.arange(system.n_atoms, dtype=np.int64))
        scene.exposed = fraction


def _unreadable(path: Path, error: OSError) -> str:
    return f"cannot read the source {path}: {error.strerror or error}"


def load_source(figure: Figure, base: Path | str = ".") -> Scene:
    """The structure a figure draws: its source, a recipe (built as the live
    display builds it) or a structure file, relative to ``base``."""
    from polysacc.recipe.run import preview

    if figure.source is None:
        raise RecipeError(
            "the figure names no source: add 'source: FILE' (a recipe or a structure file)"
        )
    path = Path(base) / figure.source
    suffix = path.suffix.lower()
    if suffix in (".yaml", ".yml"):
        try:
            data = yaml.safe_load(path.read_text(encoding="utf-8"))
        except OSError as error:
            raise RecipeError(_unreadable(path, error)) from error
        except yaml.YAMLError as error:
            raise RecipeError(f"{path}: not valid YAML: {error}") from error
        if isinstance(data, dict) and data.get("kind") == "figure":
            raise RecipeError(f"{path} is a figure file; the source is a recipe or a structure")
        recipe = parse_recipe(data, str(path))
        if not any(layer.colour == "charge" for layer in figure.layers):
            # a picture needs no force field (its files may not be on this
            # computer) unless it colours by charge
            recipe = recipe.model_copy(update={"forcefield": None, "export": ()})
        result = preview(recipe, path.parent)
        if result.scene is None or result.system is None:
            raise RecipeError(f"{path}: the recipe gave no structure")
        scene, system = result.scene, result.system
    elif suffix in READERS:
        try:
            system = READERS[suffix](path)
        except OSError as error:
            raise RecipeError(_unreadable(path, error)) from error
        if system.n_atoms == 0:
            raise RecipeError(
                f"{path.name}: no atoms were read. A CIF file must list every atom (as the "
                "files this program writes do); one that gives a unit cell and its "
                "symmetry is not expanded"
            )
        scene = scene_from_system(system)
    else:
        raise RecipeError(
            f"{path.name}: a source is a recipe (.yaml) or a structure file "
            f"({', '.join(sorted(READERS))})"
        )
    if needs_exposure(figure):
        add_exposure(scene, system)
    return scene


def open_figure(path: Path | str, preset: str | None = None) -> tuple[Figure, Path]:
    """The figure of a file and the folder its source is relative to. A
    figure file is read; for a recipe or a structure file a figure of it is
    made. ``preset`` replaces the preset of the figure."""
    path = Path(path)
    is_figure = False
    data: Any = None
    if path.suffix.lower() in (".yaml", ".yml"):
        try:
            data = yaml.safe_load(path.read_text(encoding="utf-8"))
        except OSError as error:
            raise RecipeError(_unreadable(path, error)) from error
        except (yaml.YAMLError, UnicodeDecodeError) as error:
            raise RecipeError(f"{path}: not valid YAML: {error}") from error
        is_figure = isinstance(data, dict) and data.get("kind") == "figure"
    if is_figure:
        if preset is not None:
            data["preset"] = preset
        return parse_figure(data, str(path)), path.parent
    if isinstance(data, dict) and "structure" not in data and "components" not in data:
        if set(data) & (set(Figure.model_fields) - {"box"}):
            raise RecipeError(
                f"{path}: this looks like a figure file without its first line 'kind: figure'"
            )
    made = {"kind": "figure", "source": path.name}
    if preset is not None:
        made["preset"] = preset
    return parse_figure(made, str(path)), path.parent


# --------------------------------------------------------------- selections
def direction(scene: Scene, value: Any) -> NDArray[np.float64]:
    """A direction of a figure (x, -z, a box vector, numbers, a crystal face)
    as a unit vector in the frame of the structure."""
    if isinstance(value, dict):
        hkl = tuple(int(v) for v in value["hkl"])
        if hkl not in scene.faces:
            opposite = tuple(-v for v in hkl)
            if opposite in scene.faces:
                return -np.asarray(scene.faces[opposite], dtype=float)
            known = ", ".join(str(list(face)) for face in scene.faces) or "none"
            raise RecipeError(
                f"the structure has no crystal face {list(hkl)} to look along (faces: {known})"
            )
        return np.asarray(scene.faces[hkl], dtype=float)
    if isinstance(value, str):
        sign = -1.0 if value.startswith("-") else 1.0
        name = value.lstrip("-")
        if name in ("x", "y", "z"):
            vector = np.eye(3)["xyz".index(name)]
        else:
            # without a box, a, b and c are the axes x, y and z the builder lays them along
            cell = np.eye(3) if scene.box is None else np.asarray(scene.box, dtype=float)
            vector = cell["abc".index(name)]
        unit: NDArray[np.float64] = sign * vector / float(np.linalg.norm(vector))
        return unit
    vector = np.asarray(value, dtype=float)
    norm = float(np.linalg.norm(vector))
    if norm < 1e-9:
        raise RecipeError("a direction cannot be [0, 0, 0]")
    return vector / norm


def _polar_hydrogens(scene: Scene) -> Mask:
    """Hydrogens that are not bound to carbon."""
    is_h = scene.elements == "H"
    on_carbon = np.zeros(scene.n_atoms, dtype=bool)
    a, b = scene.bonds[:, 0], scene.bonds[:, 1]
    on_carbon[a[scene.elements[b] == "C"]] = True
    on_carbon[b[scene.elements[a] == "C"]] = True
    polar: Mask = is_h & ~on_carbon
    return polar


def select_atoms(scene: Scene, select: Select, layers: dict[str, Mask] | None = None) -> Mask:
    """The atoms a selection holds, as a mask over the atoms of the scene."""
    n = scene.n_atoms
    res = scene.resindex
    keep = np.ones(n, dtype=bool)
    if select.component:
        unknown = set(select.component) - set(scene.component_names)
        if unknown:
            raise RecipeError(
                f"the structure has no component {sorted(unknown)[0]!r} "
                f"(components: {', '.join(scene.component_names) or 'none'})"
            )
        wanted = [scene.component_names.index(name) for name in select.component]
        keep &= np.isin(scene.component, wanted)
    if select.chains:
        keep &= np.isin(scene.res_chain[res], select.chains)
    if select.chain_names:
        keep &= np.isin(scene.chain_ids[scene.res_chain[res]], select.chain_names)
    if select.residues is not None:
        number = scene.res_seq[res]
        inside = np.zeros(n, dtype=bool)
        for first, last in residue_numbers(select.residues):
            inside |= (number >= first) & (number <= last)
        keep &= inside
    if select.residue_names:
        keep &= np.isin(scene.res_names[res], select.residue_names)
    if select.kind:
        keep &= np.isin(scene.res_kind[res], select.kind)
    if select.modification:
        # "any": every added group; "none": the atoms that belong to no group
        named = np.isin(scene.group, [name for name in select.modification if name != "none"])
        if "any" in select.modification:
            named |= scene.group != ""
        if "none" in select.modification:
            named |= scene.group == ""
        keep &= named
    if select.position:
        keep &= np.isin(scene.site, select.position)
    if select.elements:
        keep &= np.isin(scene.elements, select.elements)
    if select.face is not None:
        hkl = (int(select.face[0]), int(select.face[1]), int(select.face[2]))
        if hkl not in scene.faces:
            known = ", ".join(str(list(face)) for face in scene.faces) or "none"
            raise RecipeError(f"the structure has no crystal face {list(hkl)} (faces: {known})")
        on_face = np.zeros(n, dtype=bool)
        on_face[scene.atoms_of_face(hkl, select.depth)] = True
        keep &= on_face
    if select.exposure is not None:
        if scene.exposed is None:
            raise RecipeError("the exposure of the atoms is not known for this structure")
        surface = scene.exposed > SURFACE_EXPOSURE
        # a residue is at the surface when one of its atoms is
        at_surface = np.zeros(len(scene.res_names), dtype=bool)
        at_surface[res[surface]] = True
        keep &= at_surface[res] if select.exposure == "surface" else ~at_surface[res]
    if select.region is not None:
        for axis, limits in enumerate((select.region.x, select.region.y, select.region.z)):
            if limits is not None:
                low, high = limits
                if low is not None:
                    keep &= scene.xyz[:, axis] >= low
                if high is not None:
                    keep &= scene.xyz[:, axis] <= high
    if select.within is not None:
        other = (layers or {}).get(select.within.of)
        if other is None:
            raise RecipeError(
                f"within: the layer {select.within.of!r} must come before the layer that names it"
            )
        near = np.zeros(n, dtype=bool)
        if other.any():
            tree = cKDTree(scene.xyz[other])
            distance, _ = tree.query(scene.xyz, distance_upper_bound=select.within.distance)
            near = np.isfinite(distance)
            # whole residues, so that no molecule is cut
            whole = np.zeros(len(scene.res_names), dtype=bool)
            whole[res[near]] = True
            near = whole[res] & ~other
        keep &= near
    if select.invert:
        keep = ~keep
    if select.hydrogens == "none":
        keep &= scene.elements != "H"
    elif select.hydrogens == "polar":
        keep &= (scene.elements != "H") | _polar_hydrogens(scene)
    return keep


# ------------------------------------------------------------------ colours
def _rgb(colours: tuple[str, ...]) -> NDArray[np.float64]:
    return np.array([colour_value(colour) for colour in colours], dtype=float)


def _by_category(codes: NDArray[np.int64], palette: tuple[str, ...]) -> NDArray[np.float64]:
    """A palette colour for each code; a negative code is plain."""
    table = _rgb(palette)
    colours = table[np.maximum(codes, 0) % len(table)]
    colours[codes < 0] = PLAIN
    result: NDArray[np.float64] = colours
    return result


def _by_value(values: NDArray[np.float64], palette: tuple[str, ...]) -> NDArray[np.float64]:
    """Colours of a palette between 0 and 1, interpolated."""
    table = _rgb(palette)
    position = np.clip(values, 0.0, 1.0) * (len(table) - 1)
    if len(table) == 1:
        return np.repeat(table, len(values), axis=0)
    low = np.minimum(position.astype(int), len(table) - 2)
    share = (position - low)[:, None]
    result: NDArray[np.float64] = table[low] * (1.0 - share) + table[low + 1] * share
    return result


def _codes(values: NDArray[Any], empty: str = "") -> tuple[NDArray[np.int64], list[str]]:
    """Numbers for the distinct values (sorted), -1 for the empty value."""
    names = sorted({str(value) for value in values.tolist()} - {empty})
    index = {name: n for n, name in enumerate(names)}
    codes = np.array([index.get(str(value), -1) for value in values.tolist()], dtype=np.int64)
    return codes, names


def nearest_faces(scene: Scene) -> tuple[NDArray[np.int64], list[str]]:
    """For each atom the crystal face it lies on (within 4 A), as a number,
    and the names of the faces; -1 inside the crystal."""
    codes = np.full(scene.n_atoms, -1, dtype=np.int64)
    names = []
    for number, hkl in enumerate(sorted(scene.faces)):
        names.append(f"({hkl[0]} {hkl[1]} {hkl[2]})")
        atoms = scene.atoms_of_face(hkl)
        codes[atoms[codes[atoms] < 0]] = number
    return codes, names


def scheme_colours(
    scene: Scene, layer: Layer, number: int = 0, mask: Mask | None = None
) -> tuple[NDArray[np.float64], list[tuple[str, tuple[int, int, int]]]]:
    """The colour of every atom of the scene under the scheme of ``layer``
    (the number of the layer among the layers is used by the scheme layer),
    and the entries of the colour key, (label, colour), for the atoms of
    ``mask`` (all atoms without it)."""
    n = scene.n_atoms
    scheme = layer.colour
    res = scene.resindex
    key: list[tuple[str, tuple[int, int, int]]] = []
    shown = np.ones(n, dtype=bool) if mask is None else mask

    def categories(codes: NDArray[np.int64], names: list[str], rest: str | None) -> Any:
        palette = palette_colours(layer.palette, False)
        table = _rgb(palette)
        for code, name in enumerate(names):
            if (codes[shown] == code).any():
                r, g, b = table[code % len(table)]
                key.append((name, (int(r), int(g), int(b))))
        if rest and (codes[shown] < 0).any():
            key.append((rest, PLAIN))
        return _by_category(codes, palette)

    if scheme not in SCHEMES:
        colour = colour_value(scheme)
        key.append((layer.name, colour))
        return np.tile(np.array(colour, dtype=float), (n, 1)), key
    if scheme == "element":
        unique, inverse = np.unique(scene.elements, return_inverse=True)
        table = np.array([ELEMENT_COLOURS.get(str(e), OTHER_ELEMENT) for e in unique], dtype=float)
        colours = table[inverse]
        if layer.carbon:
            colours[scene.elements == "C"] = colour_value(layer.carbon)
        present = np.unique(scene.elements if mask is None else scene.elements[mask]).tolist()
        for element in sorted(present, key=lambda e: ("COHN".find(e) % 99, e)):
            shade = ELEMENT_COLOURS.get(element, OTHER_ELEMENT)
            if element == "C" and layer.carbon:
                shade = colour_value(layer.carbon)
            key.append((element, shade))
        return colours, key
    if scheme == "residue":
        codes, names = _codes(scene.res_names[res])
        return categories(codes, names, None), key
    if scheme == "chain":
        chain = scene.res_chain[res].astype(np.int64)
        return _by_category(chain, palette_colours(layer.palette, False)), key
    if scheme == "component":
        if len(scene.component) != n or not scene.component_names:
            return np.tile(np.array(PLAIN, dtype=float), (n, 1)), key
        return categories(scene.component, list(scene.component_names), "solvent and ions"), key
    if scheme == "modification":
        codes, names = _codes(scene.group)
        return categories(codes, names, "not modified"), key
    if scheme == "position":
        codes, names = _codes(scene.site)
        return categories(codes, names, "other atoms"), key
    if scheme == "face":
        codes, names = nearest_faces(scene)
        return categories(codes, names, "inside"), key
    if scheme == "layer":
        palette = palette_colours(layer.palette, False)
        colour = colour_value(palette[number % len(palette)])
        key.append((layer.name, colour))
        return np.tile(np.array(colour, dtype=float), (n, 1)), key
    values_palette = palette_colours(
        layer.palette or ("blue_white_red" if scheme == "charge" else None), True
    )
    ends = _rgb(values_palette)
    first, last = (tuple(int(v) for v in ends[0]), tuple(int(v) for v in ends[-1]))
    if scheme == "charge":
        if np.isnan(scene.charges).any():
            raise RecipeError(
                "colour by charge: the partial charges are not known. The source must be a "
                "recipe that names a force field, and the files of that force field must be "
                "set up (polysacc config)"
            )
        # full colour at one elementary charge; negative at the start of the palette
        key += [("-1 e", first), ("+1 e", last)]  # type: ignore[list-item]
        return _by_value((np.clip(scene.charges, -1.0, 1.0) + 1.0) / 2.0, values_palette), key
    if scheme == "exposure":
        if scene.exposed is None:
            raise RecipeError("the exposure of the atoms is not known for this structure")
        top = max(float(np.max(scene.exposed)), 1e-9)
        key += [("buried", first), ("exposed", last)]  # type: ignore[list-item]
        return _by_value(scene.exposed / top, values_palette), key
    # number: the place of a residue along its chain, from 0 to 1
    place = np.zeros(len(scene.res_names))
    for chain in np.unique(scene.res_chain):
        members = np.nonzero(scene.res_chain == chain)[0]
        place[members] = np.linspace(0.0, 1.0, len(members)) if len(members) > 1 else 0.0
    key += [("first residue", first), ("last residue", last)]  # type: ignore[list-item]
    return _by_value(place[res], values_palette), key


# --------------------------------------------------------------- the plan
@dataclass
class Plan:
    """What a figure draws of a scene."""

    masks: dict[str, Mask]  # the atoms each layer selects (clipping applied)
    owner: NDArray[np.int64]  # for each atom the number of the layer that draws it, or -1
    colours: Colours  # (N, 3)
    key: list[tuple[str, tuple[int, int, int]]]  # the colour key made from the layers
    rings: list[NDArray[np.int64]] = field(default_factory=list)
    # for a layer with a surface, rings or a trace: its own colour of every atom
    own: dict[str, Colours] = field(default_factory=dict)

    def of(self, layer: str) -> Colours:
        """The colours a layer gives its surface, rings and trace."""
        return self.own.get(layer, self.colours)

    def drawn(self) -> Mask:
        shown: Mask = self.owner >= 0
        return shown


def clip_mask(scene: Scene, figure: Figure) -> Mask:
    """The atoms the clipping planes leave. Whole residues are kept or left
    out, by where their centre is, so that no molecule is cut."""
    keep = np.ones(scene.n_atoms, dtype=bool)
    if not figure.clip:
        return keep
    counts = np.maximum(np.bincount(scene.resindex, minlength=len(scene.res_names)), 1)
    centres = np.column_stack(
        [np.bincount(scene.resindex, weights=scene.xyz[:, d], minlength=len(counts)) / counts
         for d in range(3)]
    )  # fmt: skip
    for clip in figure.clip:
        height = centres @ direction(scene, clip.axis)
        side = height <= clip.at if clip.keep == "below" else height >= clip.at
        keep &= side[scene.resindex]
    return keep


def _has_shapes(layer: Layer) -> bool:
    """Whether a layer draws more than atoms and bonds: shapes in its own colours."""
    return layer.surface is not None or layer.rings or layer.style == "trace"


def plan(scene: Scene, figure: Figure) -> Plan:
    """Decide what is drawn: the atoms of each layer, which layer draws each
    atom (the last that selects it), every colour, and the colour key."""
    clipped = clip_mask(scene, figure)
    masks: dict[str, Mask] = {}
    owner = np.full(scene.n_atoms, -1, dtype=np.int64)
    colours = np.zeros((scene.n_atoms, 3), dtype=float)
    own: dict[str, Colours] = {}
    for number, layer in enumerate(figure.layers):
        mask = select_atoms(scene, layer.select, masks) & clipped
        masks[layer.name] = mask
        if not layer.show or not mask.any():
            continue
        shades = scheme_colours(scene, layer, number, mask)[0]
        if layer.style != "none":  # a layer that draws no atoms repaints none
            owner[mask] = number
            colours[mask] = shades[mask]
        if _has_shapes(layer):
            own[layer.name] = np.clip(np.round(shades), 0, 255).astype(np.uint8)
    # the key: the colours that are in the picture, layer by layer
    key: list[tuple[str, tuple[int, int, int]]] = []
    for number, layer in enumerate(figure.layers):
        mask = masks[layer.name]
        if not layer.show or not mask.any():
            continue
        seen = mask if _has_shapes(layer) else owner == number
        if not seen.any():
            continue
        for entry in scheme_colours(scene, layer, number, seen)[1]:
            if entry not in key:
                key.append(entry)
    wants_rings = any(layer.rings or layer.style == "trace" for layer in figure.layers)
    rings = find_rings(scene.n_atoms, scene.bonds) if wants_rings else []
    return Plan(masks, owner, np.clip(np.round(colours), 0, 255).astype(np.uint8), key, rings, own)


# ------------------------------------------------- structure for other viewers
def format_layers_pdb(scene: Scene, drawing: Plan, figure: Figure) -> str:
    """The atoms a figure draws as a PDB file in which each layer is a chain
    (A, B, ...), for PyMOL, VMD or ChimeraX. Bonds are written as CONECT.
    Residues are numbered through the whole structure, so that two chains of
    the structure that lie in one layer do not share residue numbers."""
    letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"
    atoms = np.nonzero(drawing.drawn())[0]
    serial = {int(atom): number + 1 for number, atom in enumerate(atoms.tolist())}
    lines = [f"REMARK   layer {letters[n % len(letters)]}: {layer.name}"
             for n, layer in enumerate(figure.layers)]  # fmt: skip
    if scene.box is not None:
        a, b, c = (np.asarray(v, dtype=float) for v in scene.box)
        la, lb, lc = (float(np.linalg.norm(v)) for v in (a, b, c))

        def between(u: Any, v: Any) -> float:
            return float(np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v),
                                                      -1.0, 1.0))))  # fmt: skip

        lines.append(
            f"CRYST1{la:9.3f}{lb:9.3f}{lc:9.3f}{between(b, c):7.2f}{between(a, c):7.2f}"
            f"{between(a, b):7.2f} P 1           1"
        )
    for atom in atoms.tolist():
        res = int(scene.resindex[atom])
        name = str(scene.names[atom])
        element = str(scene.elements[atom])
        padded = name if len(name) >= 4 or len(element) == 2 else f" {name}"
        x, y, z = scene.xyz[atom]
        lines.append(
            f"ATOM  {serial[atom] % 100000:5d} {padded:<4s} {str(scene.res_names[res])[:3]:>3s} "
            f"{letters[int(drawing.owner[atom]) % len(letters)]}"
            f"{(res + 1) % 10000:4d}"
            f"    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2s}"
        )
    if len(atoms) < 100000:
        for a, b in scene.bonds.tolist():
            if a in serial and b in serial:
                lines.append(f"CONECT{serial[a]:5d}{serial[b]:5d}")
    lines.append("END")
    return "\n".join(lines) + "\n"
