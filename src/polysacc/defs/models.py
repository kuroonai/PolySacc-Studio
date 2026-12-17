"""Schema for the definition files (residues, linkages, crystals).

Every definition must cite a source. Nothing here is specific to any one
polysaccharide: a new residue, linkage or crystal is added by writing a file.
"""

from __future__ import annotations

from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator

from polysacc.core.cell import parse_symmetry_operation
from polysacc.core.elements import ATOMIC_WEIGHTS

Vec3 = tuple[float, float, float]
Identifier = Annotated[str, Field(pattern=r"^[A-Za-z][A-Za-z0-9_]*$")]
AtomName = Annotated[str, Field(pattern=r"^[A-Za-z0-9']{1,4}$")]


class _Model(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)


class Source(_Model):
    """Where a definition or a value comes from."""

    doi: str | None = None
    url: str | None = None
    citation: str | None = None
    license: str | None = None
    note: str | None = None

    @model_validator(mode="after")
    def _has_reference(self) -> Source:
        if not (self.doi or self.url or self.citation):
            raise ValueError("a source needs at least one of: doi, url, citation")
        return self


class Site(_Model):
    """A place where chemistry can happen. Phase 2 knows hydroxyl groups."""

    kind: Literal["hydroxyl"] = "hydroxyl"
    carbon: AtomName
    oxygen: AtomName
    hydrogen: AtomName


class HydroxylGeometry(_Model):
    """Geometry used to place hydroxyl hydrogens that have no coordinates."""

    bond_length: float = Field(gt=0.5, lt=1.5)
    angle: float = Field(gt=90.0, lt=130.0)
    source: Source


class Template(_Model):
    """Reference Cartesian coordinates of one residue, in angstrom."""

    source: Source
    coordinates: dict[AtomName, Vec3]


class ResidueDef(_Model):
    kind: Literal["residue"]
    id: Identifier
    name: str
    resname: Annotated[str, Field(pattern=r"^[A-Za-z0-9]{1,4}$")]
    source: Source
    atoms: list[tuple[AtomName, str]]
    bonds: list[tuple[AtomName, AtomName]]
    ring: list[AtomName]
    sites: dict[Identifier, Site]
    hydroxyl_geometry: HydroxylGeometry
    template: Template

    @model_validator(mode="after")
    def _consistent(self) -> ResidueDef:
        names = [n for n, _ in self.atoms]
        known = set(names)
        if len(known) != len(names):
            raise ValueError(f"residue {self.id}: duplicate atom names")
        for name, element in self.atoms:
            if element not in ATOMIC_WEIGHTS:
                raise ValueError(f"residue {self.id}: unknown element {element!r} for {name}")
        seen: set[frozenset[str]] = set()
        for a, b in self.bonds:
            if a not in known or b not in known:
                raise ValueError(f"residue {self.id}: bond {a}-{b} names an unknown atom")
            key = frozenset((a, b))
            if a == b or key in seen:
                raise ValueError(f"residue {self.id}: bond {a}-{b} is repeated or degenerate")
            seen.add(key)
        for atom in self.ring:
            if atom not in known:
                raise ValueError(f"residue {self.id}: ring atom {atom} is not defined")
        site_hydrogens: set[str] = set()
        for label, site in self.sites.items():
            for atom in (site.carbon, site.oxygen, site.hydrogen):
                if atom not in known:
                    raise ValueError(f"residue {self.id}: site {label} names unknown atom {atom}")
            for a, b in ((site.carbon, site.oxygen), (site.oxygen, site.hydrogen)):
                if frozenset((a, b)) not in seen:
                    raise ValueError(f"residue {self.id}: site {label} needs a bond {a}-{b}")
            site_hydrogens.add(site.hydrogen)
        coords = set(self.template.coordinates)
        if not coords <= known:
            raise ValueError(
                f"residue {self.id}: template has unknown atoms {sorted(coords - known)}"
            )
        missing = known - coords - site_hydrogens
        if missing:
            raise ValueError(
                f"residue {self.id}: template lacks coordinates for {sorted(missing)}; "
                "only site hydrogens may be left out"
            )
        return self

    # convenience ---------------------------------------------------------
    @property
    def atom_names(self) -> list[str]:
        return [n for n, _ in self.atoms]

    @property
    def element_of(self) -> dict[str, str]:
        return dict(self.atoms)

    def site_of_oxygen(self, oxygen: str) -> str | None:
        for label, site in self.sites.items():
            if site.oxygen == oxygen:
                return label
        return None


class Donor(_Model):
    """The residue that gives its anomeric carbon to the linkage."""

    atom: AtomName
    leaving_site: Identifier


class Acceptor(_Model):
    """The residue whose hydroxyl oxygen bonds to the donor atom."""

    site: Identifier


class LinkageGeometry(_Model):
    """Glycosidic geometry: angle donor atom - O - acceptor carbon, and torsions.

    phi = phi_ref - donor atom - O - acceptor carbon.
    psi = donor atom - O - acceptor carbon - psi_ref.
    """

    source: Source
    angle: float = Field(gt=90.0, lt=140.0)
    phi_ref: AtomName
    phi: float = Field(ge=-180.0, le=180.0)
    psi_ref: AtomName
    psi: float = Field(ge=-180.0, le=180.0)


class LinkageDef(_Model):
    kind: Literal["linkage"]
    id: Identifier
    name: str
    source: Source
    donor: Donor
    acceptor: Acceptor
    geometry: LinkageGeometry


class Cell(_Model):
    a: float = Field(gt=0)
    b: float = Field(gt=0)
    c: float = Field(gt=0)
    alpha: float = Field(gt=0, lt=180)
    beta: float = Field(gt=0, lt=180)
    gamma: float = Field(gt=0, lt=180)


class CrystalResidue(_Model):
    """One residue of the asymmetric unit, in fractional coordinates."""

    residue: Identifier
    label: str
    atoms: dict[AtomName, Vec3]


class HydroxylOrientation(_Model):
    """Published hydrogen-bond pattern: donor site -> acceptor atom name."""

    source: Source
    donors: dict[Identifier, AtomName]


class ReferenceValue(_Model):
    value: float
    unit: str
    source: Source
    note: str | None = None


class CrystalDef(_Model):
    kind: Literal["crystal"]
    id: Identifier
    name: str
    source: Source
    cell: Cell
    chain_axis: Literal["a", "b", "c"]
    symmetry: list[str]
    linkage: Identifier
    asymmetric_unit: list[CrystalResidue]
    hydroxyl_orientation: HydroxylOrientation | None = None
    reference_values: dict[Identifier, ReferenceValue] = Field(default_factory=dict)
    note: str | None = None

    @model_validator(mode="after")
    def _consistent(self) -> CrystalDef:
        if not self.symmetry:
            raise ValueError(f"crystal {self.id}: at least the identity operation is needed")
        for op in self.symmetry:
            parse_symmetry_operation(op)
        if not self.asymmetric_unit:
            raise ValueError(f"crystal {self.id}: the asymmetric unit is empty")
        return self


Definition = ResidueDef | LinkageDef | CrystalDef
