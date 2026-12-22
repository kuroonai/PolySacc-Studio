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
from pydantic import BaseModel, ConfigDict, Field, ValidationError, model_validator

from polysacc.defs.models import BackboneUnit, BranchDef

Hkl = tuple[int, int, int]
Engine = Literal["gromacs", "charmm", "namd", "amber", "lammps"]
StructureFormat = Literal["pdb", "gro", "cif", "xyz"]
Name = Annotated[str, Field(pattern=r"^[A-Za-z0-9_][A-Za-z0-9_.-]*$")]


class RecipeError(ValueError):
    """A recipe that cannot be read or run; the message says what to change."""


class _Model(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)


class SupercellSpec(_Model):
    """A block of ``na`` x ``nb`` unit cells, optionally periodic sideways."""

    na: int = Field(ge=1)
    nb: int = Field(ge=1)
    periodic: tuple[bool, bool] = (False, False)


class FaceSpec(_Model):
    """A pair of opposite crystal faces with ``layers`` chain layers between them."""

    hkl: Hkl
    layers: int = Field(ge=1)


class SlabSpec(_Model):
    """A slab with the crystal face ``hkl`` and its opposite as its two
    surfaces: periodic along the surface, ``width`` cells wide, and
    ``layers`` lattice planes of that face thick."""

    hkl: Hkl
    width: int = Field(ge=1)
    layers: int = Field(ge=1)


class CrystalSpec(_Model):
    """A crystal: give ``supercell``, ``faces`` or ``slab``, and ``dp`` or
    ``repeats``. ``up`` names the crystal face that looks along +z, with the
    chains along x; without it the chains run along z. A slab is always built
    with its own face upwards."""

    type: Literal["crystal"]
    crystal: str
    supercell: SupercellSpec | None = None
    faces: tuple[FaceSpec, ...] | None = Field(default=None, min_length=1)
    slab: SlabSpec | None = None
    up: Hkl | None = None
    center: tuple[float, float] = (0.0, 0.0)
    dp: int | None = Field(default=None, ge=1)
    repeats: int | None = Field(default=None, ge=1)
    periodic_chain: bool = False
    padding: float = Field(default=10.0, ge=0.0)

    @model_validator(mode="after")
    def _consistent(self) -> CrystalSpec:
        given = (self.supercell, self.faces, self.slab)
        if sum(item is not None for item in given) != 1:
            raise ValueError("a crystal needs exactly one of: supercell, faces, slab")
        for hkl in (self.up, self.slab.hkl if self.slab else None):
            if hkl is not None and (hkl[2] != 0 or not any(hkl)):
                raise ValueError(
                    f"face {list(hkl)}: a face parallel to the chain axis is needed (l = 0)"
                )
        if (self.dp is None) == (self.repeats is None):
            raise ValueError("a crystal needs exactly one of: dp, repeats")
        if self.periodic_chain and self.repeats is None:
            raise ValueError("periodic_chain needs repeats (unit cells along the chain)")
        return self


class CoilSpec(_Model):
    """A random coil: the torsions of every linkage are those of its
    definition, each changed by a random angle of at most ``spread`` degrees;
    residues that are not linked stay ``clearance`` angstrom apart. The seed
    is that of the recipe."""

    spread: float = Field(gt=0.0, le=180.0)
    clearance: float = Field(default=3.5, gt=0.0)


class TorsionSearchSpec(_Model):
    """A search for starting torsions without contacts: a residue that comes
    too close to another is turned about its linkage in steps of ``step``
    degrees, the smallest turn first; residues that are not linked stay
    ``clearance`` angstrom apart. Nothing is random."""

    step: float = Field(default=30.0, gt=0.0, le=180.0)
    clearance: float = Field(default=3.0, gt=0.0)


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
    face_depth: float | None = None
    face_inset: float | None = None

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
    distance: float = Field(default=5.0, gt=0.0)
    clearance: float = Field(default=2.5, gt=0.0)


class FunctionalizeSpec(_Model):
    steps: tuple[StepSpec, ...] = ()
    counterions: CounterionSpec | None = None
    min_distance: float = Field(default=1.5, gt=0.0)
    # the area the surface charge density is given for: the solvent-accessible
    # area of the atoms, or the area of the smooth outer shape
    charge_area: Literal["accessible", "outer"] = "accessible"


class CellSpec(_Model):
    """The simulation cell and where the structure is in it. ``x``, ``y``
    and ``z`` are lengths of the box in angstrom, for the directions in which
    the structure is not periodic; one left out is set by the structure and
    its padding. ``position`` puts the structure in the middle of the box
    along z, or ``gap`` angstrom from its bottom or its top."""

    x: float | None = Field(default=None, gt=0.0)
    y: float | None = Field(default=None, gt=0.0)
    z: float | None = Field(default=None, gt=0.0)
    position: Literal["center", "bottom", "top"] = "center"
    gap: float = Field(default=0.0, ge=0.0)


class SolvateSpec(_Model):
    """Solvent around the structure. Without ``solvent``, the one that fits
    the water model of the force field is used. ``density`` (g/cm^3) is that
    of the solvent in the free volume of the box and fixes the number of
    molecules. ``region`` limits the solvent to the space above or below the
    structure along z, and ``thickness`` (angstrom) to a layer of that depth
    next to the structure, the rest of the box staying empty. ``packer``
    names the method that places the molecules: the built-in lattice, or the
    program Packmol."""

    solvent: str | None = None
    padding: float = Field(default=12.0, gt=0.0)
    density: float = Field(default=0.997, gt=0.0, le=2.0)
    clearance: float = Field(default=2.4, gt=0.0)
    region: Literal["all", "above", "below"] = "all"
    thickness: float | None = Field(default=None, gt=0.0)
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
    cutoff: float | None = Field(default=None, gt=0.0)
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
    structure: CrystalSpec | ChainSpec | PolymerSpec = Field(discriminator="type")
    functionalize: FunctionalizeSpec | None = None
    cell: CellSpec | None = None
    solvate: SolvateSpec | None = None
    forcefield: ForceFieldSpec | None = None
    export: tuple[ExportSpec, ...] = ()
    structure_files: tuple[StructureFormat, ...] = ("pdb",)
    output: str = "."
    sweep: tuple[Variation, ...] = ()

    @model_validator(mode="after")
    def _consistent(self) -> Recipe:
        if self.export and self.forcefield is None:
            raise ValueError("export needs a force field")
        engines = [entry.engine for entry in self.export]
        if len(set(engines)) != len(engines):
            raise ValueError("an engine is listed twice under export")
        return self

    def to_dict(self) -> dict[str, Any]:
        """Plain data for a recipe file: only what differs from the defaults."""
        data = self.model_dump(mode="json", exclude_defaults=True)
        data = {"kind": "recipe", **data}
        data["structure"] = {"type": self.structure.type, **data["structure"]}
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
    try:
        data = yaml.safe_load(text)
    except yaml.YAMLError as error:
        raise RecipeError(f"{path}: not valid YAML: {error}") from error
    return parse_recipe(data, str(path))


def format_recipe(recipe: Recipe) -> str:
    return yaml.safe_dump(recipe.to_dict(), sort_keys=False, default_flow_style=None, width=88)


def save_recipe(recipe: Recipe, path: Path | str) -> None:
    Path(path).write_text(format_recipe(recipe), encoding="utf-8", newline="\n")
