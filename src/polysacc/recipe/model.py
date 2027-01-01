"""The recipe: one file that describes a whole build.

A recipe names a structure, the modifications to apply to it, optional
solvent, a force field and the engines to write files for. Running the same
recipe always gives the same files. The command line and the graphical
interface both work by writing a recipe and running it.
"""

from __future__ import annotations

from pathlib import Path
from typing import Annotated, Any, Literal

import yaml
from pydantic import (
    BaseModel,
    BeforeValidator,
    ConfigDict,
    Field,
    ValidationError,
    model_validator,
)

from polysacc.defs.models import BackboneUnit, BranchDef
from polysacc.recipe.units import parse_length

Hkl = tuple[int, int, int]
Engine = Literal["gromacs", "charmm", "namd", "amber", "lammps"]
StructureFormat = Literal["pdb", "gro", "cif", "xyz"]
Name = Annotated[str, Field(pattern=r"^[A-Za-z0-9_][A-Za-z0-9_.-]*$")]
# a length in angstrom; a recipe may write it with its unit ("3.5 nm", "35 A")
Length = Annotated[float, BeforeValidator(parse_length)]


class RecipeError(ValueError):
    """A recipe that cannot be read or run; the message says what to change."""


class _Model(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)


class SupercellSpec(_Model):
    """A block of ``na`` x ``nb`` unit cells, optionally periodic sideways."""

    na: int = Field(ge=1)
    nb: int = Field(ge=1)
    periodic: tuple[bool, bool] = (False, False)


def _one_size(spec: Any, count: str, size: str) -> None:
    if (getattr(spec, count) is None) == (getattr(spec, size) is None):
        raise ValueError(f"give exactly one of: {count}, {size} (angstrom)")


class FaceSpec(_Model):
    """A pair of opposite crystal faces with ``layers`` chain layers between
    them, or as many layers as it takes for ``thickness`` angstrom."""

    hkl: Hkl
    layers: int | None = Field(default=None, ge=1)
    thickness: Length | None = Field(default=None, gt=0.0)

    @model_validator(mode="after")
    def _one(self) -> FaceSpec:
        _one_size(self, "layers", "thickness")
        return self


class SlabSpec(_Model):
    """A slab with the crystal face ``hkl`` and its opposite as its two
    surfaces: periodic along the surface, ``width`` cells wide, and
    ``layers`` lattice planes of that face thick. ``span`` and ``thickness``
    give the two sizes in angstrom instead; each is rounded up to whole cells
    and planes."""

    hkl: Hkl
    width: int | None = Field(default=None, ge=1)
    span: Length | None = Field(default=None, gt=0.0)
    layers: int | None = Field(default=None, ge=1)
    thickness: Length | None = Field(default=None, gt=0.0)

    @model_validator(mode="after")
    def _one(self) -> SlabSpec:
        _one_size(self, "width", "span")
        _one_size(self, "layers", "thickness")
        return self


class SheetsSpec(_Model):
    """A cross-section sheet by sheet: ``chains`` is the number of chains in
    each layer of chains parallel to the face ``hkl``, one layer after the
    other along the normal of the face. Each sheet lies as near to the middle
    as the lattice allows; ``shift`` moves a sheet from there by whole chains
    (one number for each sheet)."""

    hkl: Hkl
    chains: tuple[int, ...] = Field(min_length=1)
    shift: tuple[int, ...] | None = None

    @model_validator(mode="after")
    def _consistent(self) -> SheetsSpec:
        if any(count < 1 for count in self.chains):
            raise ValueError("every sheet needs at least one chain")
        if self.shift is not None and len(self.shift) != len(self.chains):
            raise ValueError(
                f"shift needs one number for each sheet ({len(self.chains)}), not {len(self.shift)}"
            )
        return self


class CrystalSpec(_Model):
    """A crystal: give ``supercell``, ``faces``, ``slab``, ``sheets`` (so many
    chains in each sheet) or ``section`` (a
    cross-section that the definition of the crystal names), and ``dp``,
    ``repeats`` or ``length`` (angstrom along the chains, rounded up to whole
    residues, or to whole cells for infinite chains). ``up`` names the crystal
    face that looks along +z, with the chains along x; without it the chains
    run along z. A slab is always built with its own face upwards."""

    type: Literal["crystal"]
    crystal: str
    supercell: SupercellSpec | None = None
    faces: tuple[FaceSpec, ...] | None = Field(default=None, min_length=1)
    slab: SlabSpec | None = None
    sheets: SheetsSpec | None = None
    section: Name | None = None
    up: Hkl | None = None
    center: tuple[Length, Length] = (0.0, 0.0)
    dp: int | None = Field(default=None, ge=1)
    repeats: int | None = Field(default=None, ge=1)
    length: Length | None = Field(default=None, gt=0.0)
    periodic_chain: bool = False
    padding: Length = Field(default=10.0, ge=0.0)

    @model_validator(mode="after")
    def _consistent(self) -> CrystalSpec:
        given = (self.supercell, self.faces, self.slab, self.sheets, self.section)
        if sum(item is not None for item in given) != 1:
            raise ValueError(
                "a crystal needs exactly one of: supercell, faces, slab, sheets, section"
            )
        for hkl in (
            self.up,
            self.slab.hkl if self.slab else None,
            self.sheets.hkl if self.sheets else None,
        ):
            if hkl is not None and (hkl[2] != 0 or not any(hkl)):
                raise ValueError(
                    f"face {list(hkl)}: a face parallel to the chain axis is needed (l = 0)"
                )
        if sum(item is not None for item in (self.dp, self.repeats, self.length)) != 1:
            raise ValueError("a crystal needs exactly one of: dp, repeats, length")
        if self.periodic_chain and self.dp is not None:
            raise ValueError(
                "periodic_chain needs repeats (unit cells along the chain) or length (angstrom)"
            )
        return self


class CoilSpec(_Model):
    """A random coil: the torsions of every linkage are those of its
    definition, each changed by a random angle of at most ``spread`` degrees;
    residues that are not linked stay ``clearance`` angstrom apart. The seed
    is that of the recipe."""

    spread: float = Field(gt=0.0, le=180.0)
    clearance: Length = Field(default=3.5, gt=0.0)


class TorsionSearchSpec(_Model):
    """A search for starting torsions without contacts: a residue that comes
    too close to another is turned about its linkage in steps of ``step``
    degrees, the smallest turn first; residues that are not linked stay
    ``clearance`` angstrom apart. Nothing is random."""

    step: float = Field(default=30.0, gt=0.0, le=180.0)
    clearance: Length = Field(default=3.0, gt=0.0)


class ChainSpec(_Model):
    """A single molecule from a sequence in condensed notation."""

    type: Literal["chain"]
    sequence: str
    allow_overlap: bool = False
    coil: CoilSpec | None = None
    torsion_search: TorsionSearchSpec | None = None

    @model_validator(mode="after")
    def _one_shape(self) -> ChainSpec:
        if self.coil is not None and self.torsion_search is not None:
            raise ValueError("give coil or torsion_search, not both")
        return self


class PolymerSpec(_Model):
    """A single molecule whose sequence is written from a description: the
    repeating units of the backbone (``backbone``), their number
    (``length``) and arrangement, and the kinds of side chain (``branches``).

    ``polysaccharide`` names a definition that gives these; what is given
    here as well replaces the value of the definition. Without it,
    ``backbone`` and ``length`` are needed. What is random (the order of
    mixed units, the places and lengths of the side chains) follows the seed
    of the recipe. The shape options are those of a chain.
    """

    type: Literal["polymer"]
    polysaccharide: str | None = None
    backbone: tuple[BackboneUnit, ...] | None = Field(default=None, min_length=1)
    length: int | None = Field(default=None, ge=1)
    arrangement: Literal["random", "blocks", "alternating"] | None = None
    block_length: int | None = Field(default=None, ge=1)
    branches: tuple[BranchDef, ...] | None = None
    end: Literal["OH", "OME"] = "OH"
    allow_overlap: bool = False
    coil: CoilSpec | None = None
    torsion_search: TorsionSearchSpec | None = None

    @model_validator(mode="after")
    def _consistent(self) -> PolymerSpec:
        if self.coil is not None and self.torsion_search is not None:
            raise ValueError("give coil or torsion_search, not both")
        if self.polysaccharide is None and (self.backbone is None or self.length is None):
            raise ValueError("a polymer needs a polysaccharide, or backbone and length")
        return self


class StepSpec(_Model):
    """One modification: how many sites and where.

    The amount is one of ``ds`` (substituents per residue of the whole
    structure), ``surface_ds`` (substituents per surface residue; the step
    then goes to the surface unless crystal faces are named), ``fraction``
    (share of the sites in scope), ``count`` and ``sites``.
    """

    modification: str
    ds: float | None = Field(default=None, ge=0.0)
    surface_ds: float | None = Field(default=None, ge=0.0)
    fraction: float | None = Field(default=None, ge=0.0, le=1.0)
    count: int | None = Field(default=None, ge=0)
    sites: tuple[tuple[int, int, str], ...] | None = None
    positions: tuple[str, ...] | None = None
    location: Literal["any", "surface", "bulk"] = "any"
    faces: tuple[Hkl, ...] | None = None
    chains: tuple[int, ...] | None = None
    residue_numbers: tuple[int, ...] | None = None
    end: Literal["reducing", "non_reducing"] | None = None
    pattern: Literal["random", "uniform", "blockwise"] = "random"
    block_length: int = Field(default=4, ge=1)
    min_exposure: float | None = None
    face_depth: Length | None = None
    face_inset: Length | None = None

    @model_validator(mode="after")
    def _one_target(self) -> StepSpec:
        amounts = (self.ds, self.surface_ds, self.fraction, self.count, self.sites)
        if sum(v is not None for v in amounts) != 1:
            raise ValueError("a step needs exactly one of: ds, surface_ds, fraction, count, sites")
        if self.surface_ds is not None and self.location == "bulk":
            raise ValueError("surface_ds cannot be combined with location: bulk")
        return self


class CounterionSpec(_Model):
    """Neutralize charged groups with this ion, placed next to them."""

    ion: str
    distance: Length = Field(default=5.0, gt=0.0)
    clearance: Length = Field(default=2.5, gt=0.0)


class FunctionalizeSpec(_Model):
    steps: tuple[StepSpec, ...] = ()
    counterions: CounterionSpec | None = None
    min_distance: Length = Field(default=1.5, gt=0.0)
    # the area the surface charge density is given for: the solvent-accessible
    # area of the atoms, or the area of the smooth outer shape
    charge_area: Literal["accessible", "outer"] = "accessible"


class CellSpec(_Model):
    """The simulation cell and where the structure is in it. ``x``, ``y``
    and ``z`` are lengths of the box in angstrom, for the directions in which
    the structure is not periodic; one left out is set by the structure and
    its padding. ``position`` puts the structure in the middle of the box
    along z, or ``gap`` angstrom from its bottom or its top."""

    x: Length | None = Field(default=None, gt=0.0)
    y: Length | None = Field(default=None, gt=0.0)
    z: Length | None = Field(default=None, gt=0.0)
    position: Literal["center", "bottom", "top"] = "center"
    gap: Length = Field(default=0.0, ge=0.0)


class RegionSpec(_Model):
    """A part of the box of a system of components, as a range along z (the
    height of the box): two heights in angstrom (``z``), the space between
    two pinned components (``between``: going up from the top of the first to
    the bottom of the second, through the top of the periodic box when the
    second lies lower), or the space above or below one pinned component up
    to the next one."""

    z: tuple[Length, Length] | None = None
    between: tuple[Name, Name] | None = None
    above: Name | None = None
    below: Name | None = None

    @model_validator(mode="after")
    def _one(self) -> RegionSpec:
        given = [key for key in ("z", "between", "above", "below") if getattr(self, key)]
        if len(given) != 1:
            raise ValueError("a region is exactly one of: z, between, above, below")
        if self.between is not None and self.between[0] == self.between[1]:
            raise ValueError("between names two different components")
        if self.z is not None and (min(self.z) < 0.0 or self.z[0] == self.z[1]):
            raise ValueError("z is two different heights in the box, from 0 up")
        return self

    def names(self) -> tuple[str, ...]:
        """The components the region refers to."""
        if self.between is not None:
            return tuple(self.between)
        return tuple(name for name in (self.above, self.below) if name is not None)


class PinnedSpec(_Model):
    """A component at a set place. ``position`` is where the centre of its
    bounding box goes, in angstrom from the corner of the box; an axis left
    out (null) keeps the coordinate the component was built with where it is
    periodic, and puts it at the middle of the box otherwise. ``rotation`` is
    three angles in degrees, about x, then y, then z."""

    position: tuple[Length | None, Length | None, Length | None] = (None, None, None)
    rotation: tuple[float, float, float] = (0.0, 0.0, 0.0)


class PlaceSpec(_Model):
    """Where a component goes: ``pinned`` at a place, or, without it, placed
    at random in ``region`` (the whole box when that is left out too)."""

    pinned: PinnedSpec | None = None
    region: RegionSpec | None = None

    @model_validator(mode="after")
    def _one(self) -> PlaceSpec:
        if self.pinned is not None and self.region is not None:
            raise ValueError("a component is pinned or placed in a region, not both")
        return self


class BundleSpec(_Model):
    """Several crystals side by side with their chains along z: ``count`` of
    them, ``spacing`` angstrom from centre to centre, on the points of a
    ``pattern``. ``hexagonal``: the points of a triangular lattice nearest to
    the first one (seven make a ring of six around one). ``square``: rows of
    a square lattice, as near to a square as the count allows (four make two
    by two). ``row``: a line along x. With ``antiparallel`` every second
    crystal is turned by 180 degrees about x, so that its chains run the
    other way: neighbours along a row of a square lattice or a line, and
    every second row of a hexagonal one. ``center`` puts the middle of the
    bundle at this x and y (angstrom from the corner of the box); it is
    needed only when the recipe gives these lengths of the box."""

    count: int = Field(ge=2)
    spacing: Length = Field(gt=0.0)
    pattern: Literal["hexagonal", "square", "row"] = "hexagonal"
    antiparallel: bool = False
    center: tuple[Length, Length] | None = None


class ComponentSpec(_Model):
    """One component of a system: a structure with its own modifications,
    built as a recipe with one structure builds it, and where it goes.
    ``copies`` of a component that is not pinned are placed; each is built
    anew with its own random numbers (so coiled chains differ) unless
    ``identical`` is set. ``bundle`` stands for several pinned components
    with this structure, named ``name_1``, ``name_2`` and so on."""

    name: Name
    structure: CrystalSpec | ChainSpec | PolymerSpec = Field(discriminator="type")
    functionalize: FunctionalizeSpec | None = None
    copies: int = Field(default=1, ge=1)
    identical: bool = False
    place: PlaceSpec = PlaceSpec()
    bundle: BundleSpec | None = None

    @model_validator(mode="after")
    def _consistent(self) -> ComponentSpec:
        if self.place.pinned is not None and self.copies != 1:
            raise ValueError("a pinned component is one copy; add it again for another")
        if self.bundle is not None:
            if not isinstance(self.structure, CrystalSpec):
                raise ValueError("a bundle is made of crystals")
            if self.structure.up is not None or self.structure.slab is not None:
                raise ValueError(
                    "the crystals of a bundle have their chains along z: leave out up and slab"
                )
            if self.copies != 1 or self.place != PlaceSpec():
                raise ValueError(
                    "a bundle says itself how many crystals there are and where they go: "
                    "leave out copies and place"
                )
        return self

    def names(self) -> tuple[str, ...]:
        """The names of the components this entry stands for."""
        if self.bundle is None:
            return (self.name,)
        return tuple(f"{self.name}_{number + 1}" for number in range(self.bundle.count))


class BoxSpec(_Model):
    """Lengths of the box of a system of components, in angstrom, along the
    directions in which no component is periodic. A length that is left out
    is taken from the pinned components: what they span along that direction
    plus ``padding`` (angstrom) on each side."""

    x: Length | None = Field(default=None, gt=0.0)
    y: Length | None = Field(default=None, gt=0.0)
    z: Length | None = Field(default=None, gt=0.0)
    padding: Length = Field(default=10.0, ge=0.0)


class PlacementSpec(_Model):
    """How components are put together. No two atoms of different components
    (or copies) are closer than ``tolerance`` (angstrom; 2.0 is the value the
    Packmol documentation gives as usual). A copy is tried at up to
    ``attempts`` random places. ``packer: packmol`` hands the placing to the
    program Packmol."""

    tolerance: Length = Field(default=2.0, ge=0.0, le=10.0)
    attempts: int = Field(default=1000, ge=1)
    packer: Literal["builtin", "packmol"] = "builtin"


class SaltSpec(_Model):
    """Salt in the solvent: formula units per litre of the volume the
    solvent fills (``concentration``, mol/L), or a number of them."""

    cation: str = "sodium"
    anion: str = "chloride"
    concentration: float | None = Field(default=None, ge=0.0)
    count: int | None = Field(default=None, ge=0)

    @model_validator(mode="after")
    def _one(self) -> SaltSpec:
        if (self.concentration is None) == (self.count is None):
            raise ValueError("salt needs exactly one of: concentration, count")
        return self


class IonsSpec(_Model):
    """Ions in the place of solvent molecules: the fewest that bring the
    total charge to zero (``neutralize``), and salt. The species of ``salt``
    are also those used to neutralize (sodium and chloride without it)."""

    neutralize: bool = False
    salt: SaltSpec | None = None
    cation: str = "sodium"
    anion: str = "chloride"
    distance: Length = Field(default=4.0, gt=0.0)


class SolvateSpec(_Model):
    """Solvent around the structure. Without ``solvent``, the one that fits
    the water model of the force field is used. ``density`` (g/cm^3) is that
    of the solvent in the free volume of the box and fixes the number of
    molecules. ``region`` limits the solvent to the space above or below the
    structure along z, and ``thickness`` (angstrom) to a layer of that depth
    next to the structure, the rest of the box staying empty. ``packer``
    names the method that places the molecules: the built-in lattice, or the
    program Packmol. In a system of components, ``within`` limits the solvent
    to a region, in place of ``region`` and ``thickness``."""

    solvent: str | None = None
    padding: Length = Field(default=12.0, gt=0.0)
    density: float = Field(default=0.997, gt=0.0, le=2.0)
    clearance: Length = Field(default=2.4, gt=0.0)
    region: Literal["all", "above", "below"] = "all"
    thickness: Length | None = Field(default=None, gt=0.0)
    within: RegionSpec | None = None
    packer: Literal["lattice", "packmol"] = "lattice"


class ForceFieldSpec(_Model):
    """A force field. Directories may be left out when the environment
    variables ``POLYSACC_FF_<ID>`` and ``POLYSACC_FF_<ID>_WATER`` are set."""

    id: str
    directory: str | None = None
    water: str | None = None
    water_directory: str | None = None
    extra_files: tuple[str, ...] = ()


class ExportSpec(_Model):
    """Files for one engine. ``cutoff`` (angstrom) replaces the usual cut-off
    of the force field in the starter input files."""

    engine: Engine
    cutoff: Length | None = Field(default=None, gt=0.0)
    allow_incomplete: bool = False
    allow_periodic_bonds: bool = False


class Variation(_Model):
    """Places in the recipe (such as ``structure.dp``) that take each of the
    values in turn; places named together change together."""

    vary: tuple[str, ...] = Field(min_length=1)
    values: tuple[Any, ...] = Field(min_length=1)

    @model_validator(mode="before")
    @classmethod
    def _one_place(cls, data: Any) -> Any:
        if isinstance(data, dict) and isinstance(data.get("vary"), str):
            return {**data, "vary": [data["vary"]]}
        return data


class Recipe(_Model):
    kind: Literal["recipe"] = "recipe"
    name: Name = "system"
    seed: int = Field(default=0, ge=0)
    definitions: tuple[str, ...] = ()
    structure: CrystalSpec | ChainSpec | PolymerSpec | None = Field(
        default=None, discriminator="type"
    )
    components: tuple[ComponentSpec, ...] = ()
    functionalize: FunctionalizeSpec | None = None
    cell: CellSpec | None = None
    box: BoxSpec | None = None
    placement: PlacementSpec | None = None
    solvate: SolvateSpec | None = None
    ions: IonsSpec | None = None
    forcefield: ForceFieldSpec | None = None
    export: tuple[ExportSpec, ...] = ()
    structure_files: tuple[StructureFormat, ...] = ("pdb",)
    output: str = "."
    sweep: tuple[Variation, ...] = ()

    @model_validator(mode="before")
    @classmethod
    def _no_empty_box(cls, data: Any) -> Any:
        # a box that says only what holds anyway is the same recipe as none
        if isinstance(data, dict) and data.get("box") in ({}, {"padding": 10.0}):
            return {key: value for key, value in data.items() if key != "box"}
        return data

    @model_validator(mode="after")
    def _consistent(self) -> Recipe:
        if self.export and self.forcefield is None:
            raise ValueError("export needs a force field")
        engines = [entry.engine for entry in self.export]
        if len(set(engines)) != len(engines):
            raise ValueError("an engine is listed twice under export")
        if (self.structure is None) == (not self.components):
            raise ValueError(
                "a recipe has either one structure (structure) or a system of components "
                "(components)"
            )
        if self.ions is not None and self.solvate is None:
            raise ValueError("ions take the places of solvent molecules: ions needs solvate")
        if self.structure is not None:
            for key in ("box", "placement"):
                if getattr(self, key) is not None:
                    raise ValueError(f"{key} belongs to a system of components")
            if self.solvate is not None and self.solvate.within is not None:
                raise ValueError(
                    "solvate.within belongs to a system of components; for one structure "
                    "use solvate.region and solvate.thickness"
                )
            return self
        names = [name for component in self.components for name in component.names()]
        if len(set(names)) != len(names):
            raise ValueError("two components have the same name")
        pinned = {
            name
            for c in self.components
            if c.place.pinned is not None or c.bundle is not None
            for name in c.names()
        }
        regions = [(f"component {c.name}", c.place.region) for c in self.components]
        if self.solvate is not None:
            regions.append(("solvate.within", self.solvate.within))
            if self.solvate.region != "all" or self.solvate.thickness is not None:
                raise ValueError(
                    "solvate.region and solvate.thickness are for one structure; in a "
                    "system of components use solvate.within"
                )
        for where, region in regions:
            for name in () if region is None else region.names():
                if name not in pinned:
                    raise ValueError(
                        f"{where}: the region names {name!r}, which is not a pinned component"
                    )
        for key in ("functionalize", "cell"):
            if getattr(self, key) is not None:
                raise ValueError(
                    f"{key} belongs to a recipe with one structure; in a system each "
                    "component has its own functionalize, and box gives the lengths"
                )
        return self

    @property
    def one(self) -> CrystalSpec | ChainSpec | PolymerSpec:
        """The structure of a recipe that has one structure."""
        if self.structure is None:
            raise RecipeError("this recipe describes a system of components, not one structure")
        return self.structure

    def to_dict(self) -> dict[str, Any]:
        """Plain data for a recipe file: only what differs from the defaults."""
        data = self.model_dump(mode="json", exclude_defaults=True)
        data = {"kind": "recipe", **data}
        if self.structure is not None:
            data["structure"] = {"type": self.structure.type, **data["structure"]}
        for component, entry in zip(self.components, data.get("components", [])):
            entry["structure"] = {"type": component.structure.type, **entry["structure"]}
        plain: dict[str, Any] = _plain(data)
        return plain


def _plain(value: Any) -> Any:
    if isinstance(value, dict):
        return {key: _plain(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(item) for item in value]
    return value


def _message(error: ValidationError, origin: str) -> str:
    lines = [f"{origin}: the recipe is not valid"]
    for item in error.errors():
        where = ".".join(str(part) for part in item["loc"]) or "recipe"
        lines.append(f"  {where}: {item['msg']}")
    return "\n".join(lines)


def parse_recipe(data: Any, origin: str = "<memory>") -> Recipe:
    """Check plain data and return the recipe."""
    if not isinstance(data, dict):
        raise RecipeError(f"{origin}: a recipe is a mapping of keys to values")
    try:
        return Recipe.model_validate(data)
    except ValidationError as error:
        raise RecipeError(_message(error, origin)) from error


def load_recipe(path: Path | str) -> Recipe:
    path = Path(path)
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as error:
        raise RecipeError(f"cannot read the recipe {path}: {error.strerror or error}") from error
    except UnicodeDecodeError as error:
        raise RecipeError(f"{path} is not a recipe: it is not a text file (UTF-8)") from error
    try:
        data = yaml.safe_load(text)
    except yaml.YAMLError as error:
        raise RecipeError(f"{path}: not valid YAML: {error}") from error
    return parse_recipe(data, str(path))


def format_recipe(recipe: Recipe) -> str:
    return yaml.safe_dump(recipe.to_dict(), sort_keys=False, default_flow_style=None, width=88)


def save_recipe(recipe: Recipe, path: Path | str) -> None:
    Path(path).write_text(format_recipe(recipe), encoding="utf-8", newline="\n")
