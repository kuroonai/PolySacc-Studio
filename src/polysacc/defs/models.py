"""Schema for the definition files (residues, linkages, crystals).

Every definition must cite a source. Nothing here is specific to any one
polysaccharide: a new residue, linkage or crystal is added by writing a file.
"""

from __future__ import annotations

import string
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


class ResidueFF(_Model):
    """How a residue appears in one force field.

    ``residue`` is the name of the residue in the force-field files. In the
    GLYCAM naming scheme, where the first character of a residue name says
    which positions are substituted, it is the name without that character.
    ``atoms`` maps atom names of this definition to the names used there,
    for the atoms whose names differ. ``separate`` lists atoms that the
    force field keeps in a residue of their own (for example the hydroxyl
    group at the reducing end in GLYCAM): residue name, then atom names.
    """

    residue: str
    atoms: dict[AtomName, str] = Field(default_factory=dict)
    separate: dict[str, dict[AtomName, str]] = Field(default_factory=dict)
    # true when ``residue`` is the whole name also in the GLYCAM scheme (water, ions)
    exact: bool = False


class LinkageFF(_Model):
    """How a force field makes a linkage.

    In the CHARMM family a linkage is a ``patch``, and ``first`` says which
    residue is residue 1 of the patch. In the AMBER family a linkage is only
    a bond, the entry is empty, and it records that the force field covers
    the linkage.
    """

    patch: str | None = None
    first: Literal["acceptor", "donor"] | None = None

    @model_validator(mode="after")
    def _together(self) -> LinkageFF:
        if (self.patch is None) != (self.first is None):
            raise ValueError("a linkage patch needs both 'patch' and 'first'")
        return self


class ChargeAdjustment(_Model):
    """A charge added to one atom of the residue that carries a group.

    ``atom`` is the oxygen or the carbon of the substituted site. ``source``
    says where the rule and the number come from.
    """

    atom: Literal["oxygen", "carbon"]
    charge: float
    source: str


class SiteFF(_Model):
    """How a force field represents a modification at one site.

    Exactly one of:

    ``patch``    (CHARMM family) the patch that turns the residue into the
                 modified one. ``patch_axial`` is the patch for a site whose
                 oxygen stands axially on the ring, where the force field
                 has one patch for each orientation.
    ``group``    (AMBER family) the residue of the force field that holds the
                 added atoms, bonded to the carbohydrate residue; ``adjust``
                 is the charge correction the force field prescribes for it.
    ``residue``  (AMBER family) the modification turns the carbohydrate
                 residue into this other residue of the force field.

    ``atoms`` maps the atom names of the modification to those of the force
    field where they differ. ``site_atoms`` (with ``group``) names atoms of
    the site that the residue of the group holds as well, by their role and
    their name there: the methyl glycoside residue of GLYCAM holds the
    oxygen it is bonded through.
    """

    patch: str | None = None
    patch_axial: str | None = None
    site_atoms: dict[Literal["oxygen"], str] = Field(default_factory=dict)
    group: str | None = None
    residue: str | None = None
    atoms: dict[str, str] = Field(default_factory=dict)
    adjust: ChargeAdjustment | None = None

    @model_validator(mode="after")
    def _one_kind(self) -> SiteFF:
        if sum(x is not None for x in (self.patch, self.group, self.residue)) != 1:
            raise ValueError("give exactly one of 'patch', 'group' and 'residue'")
        if self.adjust is not None and self.group is None:
            raise ValueError("'adjust' belongs to a 'group'")
        if self.site_atoms and self.group is None:
            raise ValueError("'site_atoms' belongs to a 'group'")
        if self.patch_axial is not None and self.patch is None:
            raise ValueError("'patch_axial' belongs to a 'patch'")
        return self


class ForceFieldFile(_Model):
    """A file of a force-field release, relative to its directory."""

    path: str
    sha1: Annotated[str, Field(pattern=r"^[0-9a-f]{40}$")]


class WaterModel(_Model):
    """A water model that the files of a force-field release provide.

    ``status`` says how the model stands with the force field: ``standard``
    is the model the force field is meant to be used with, ``alternative`` is
    provided by the release but not the model of the force field, and
    ``unsupported`` is provided but cannot be written by PolySacc yet.
    ``note`` is shown to the user who selects the model; ``source`` says
    where the statement comes from. ``solvent`` is the residue definition to
    solvate with, and ``files`` are read in addition to the main files.
    """

    id: Identifier
    name: str
    status: Literal["standard", "alternative", "unsupported"]
    note: str
    source: Source
    solvent: Identifier | None = None
    files: list[ForceFieldFile] = Field(default_factory=list)
    # set when the files are not in the release of the force field: where they
    # come from. They are then read from a directory of their own.
    directory: str | None = None

    @model_validator(mode="after")
    def _usable_models_are_complete(self) -> WaterModel:
        if self.status != "unsupported" and (self.solvent is None or not self.files):
            raise ValueError(f"water model {self.id}: a usable model needs solvent and files")
        return self


class ForceFieldDef(_Model):
    """A supported force-field release: which files to read, and what to cite.

    The files themselves are not part of the package; they are read from a
    directory the user provides and checked against the checksums here.
    """

    kind: Literal["forcefield"]
    id: Identifier
    name: str
    family: Literal["charmm", "amber"]
    release: str
    source: Source
    citations: list[Source]
    files: list[ForceFieldFile]
    water_models: list[WaterModel] = Field(default_factory=list)
    note: str | None = None

    @model_validator(mode="after")
    def _one_standard_water_model(self) -> ForceFieldDef:
        ids = [model.id for model in self.water_models]
        if len(set(ids)) != len(ids):
            raise ValueError("water model ids must be unique")
        if self.water_models and [m.status for m in self.water_models].count("standard") != 1:
            raise ValueError("exactly one water model must have status 'standard'")
        return self


class ResidueDef(_Model):
    kind: Literal["residue"]
    id: Identifier
    name: str
    resname: Annotated[str, Field(pattern=r"^[A-Za-z0-9]{1,4}$")]
    source: Source
    atoms: list[tuple[AtomName, str]]
    bonds: list[tuple[AtomName, AtomName]]
    ring: list[AtomName] = Field(default_factory=list)
    sites: dict[Identifier, Site] = Field(default_factory=dict)
    hydroxyl_geometry: HydroxylGeometry | None = None
    template: Template
    charge: int = 0
    # the atoms that carry the charge of a charged residue, for example the
    # carbon and the two oxygens of a carboxylate; counterions are placed there
    charged_atoms: list[AtomName] = Field(default_factory=list)
    forcefields: dict[Identifier, ResidueFF] = Field(default_factory=dict)

    @model_validator(mode="after")
    def _consistent(self) -> ResidueDef:
        names = [n for n, _ in self.atoms]
        known = set(names)
        if len(known) != len(names):
            raise ValueError(f"residue {self.id}: duplicate atom names")
        if not set(self.charged_atoms) <= known:
            raise ValueError(f"residue {self.id}: charged_atoms names atoms it does not have")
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
        if self.sites and self.hydroxyl_geometry is None:
            raise ValueError(f"residue {self.id}: sites need a hydroxyl_geometry")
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

    def partners(self, atom: str) -> list[str]:
        """Atoms bonded to ``atom``, in the order of the bond list."""
        out = []
        for a, b in self.bonds:
            if a == atom:
                out.append(b)
            elif b == atom:
                out.append(a)
        return out

    def hydrogens_on(self, atom: str) -> list[str]:
        elements = self.element_of
        return [p for p in self.partners(atom) if elements[p] == "H"]


class Donor(_Model):
    """The residue that gives its anomeric carbon to the linkage."""

    atom: AtomName
    leaving_site: Identifier
    # Set for a linkage that is chosen from the stereochemistry of the two
    # residues (``polysacc.build.glycan.find_linkage``): how the leaving
    # oxygen stands on the donor ring. On a five-membered ring it is "trans"
    # or "cis": on the other or on the same side of the ring as the carbon
    # outside the ring (see ``polysacc.defs.orientation``).
    orientation: Literal["axial", "equatorial", "trans", "cis"] | None = None


class Acceptor(_Model):
    """The residue whose hydroxyl oxygen bonds to the donor atom."""

    site: Identifier
    # As for the donor: how the site's oxygen stands on the acceptor ring, or
    # "exocyclic" for an oxygen on a carbon outside the ring.
    orientation: Literal["axial", "equatorial", "exocyclic"] | None = None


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
    forcefields: dict[Identifier, LinkageFF] = Field(default_factory=dict)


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
    """Published hydrogen-bond pattern: donor site -> acceptor atom name.

    ``donors`` applies to every residue. ``donors_by_label`` gives the pattern
    of the residues that come from one entry of the asymmetric unit, named by
    its label, for crystals whose chains differ; it replaces ``donors`` for
    those residues.
    """

    source: Source
    donors: dict[Identifier, AtomName] = Field(default_factory=dict)
    donors_by_label: dict[str, dict[Identifier, AtomName]] = Field(default_factory=dict)

    @model_validator(mode="after")
    def _not_empty(self) -> HydroxylOrientation:
        if not self.donors and not self.donors_by_label:
            raise ValueError("a hydroxyl orientation needs donors or donors_by_label")
        return self

    def donors_for(self, label: str) -> dict[str, str]:
        return dict(self.donors_by_label.get(label, self.donors))


class ReferenceValue(_Model):
    value: float
    unit: str
    source: Source
    note: str | None = None


class CrystalFace(_Model):
    """A crystal face parallel to the chains that the literature describes.

    ``character`` is given only where a source states it. Faces are listed in
    the order a form should offer them; the opposite face (-h -k -l) is meant
    as well.
    """

    hkl: tuple[int, int, int]
    character: Literal["hydrophilic", "hydrophobic"] | None = None
    note: str | None = None
    sources: list[Source] = Field(min_length=1)


class SectionFace(_Model):
    """A pair of opposite faces of a named cross-section and the chain layers between them."""

    hkl: tuple[int, int, int]
    layers: int = Field(ge=1)


class SectionSheets(_Model):
    """A named cross-section given sheet by sheet: the number of chains in
    each layer of chains parallel to the face ``hkl``, and optionally the
    whole chains by which each sheet is moved along itself."""

    hkl: tuple[int, int, int]
    chains: list[int] = Field(min_length=1)
    shift: list[int] = Field(default_factory=list)

    @model_validator(mode="after")
    def _consistent(self) -> SectionSheets:
        if any(count < 1 for count in self.chains):
            raise ValueError("every sheet needs at least one chain")
        if self.shift and len(self.shift) != len(self.chains):
            raise ValueError("shift needs one number for each sheet")
        return self


class CrystalSection(_Model):
    """A cross-section under a name, as a recipe would give it: the pairs of
    faces that bound it (``faces``) or the number of chains in each sheet
    (``sheets``). ``chains`` is the number of chains it holds and ``layout``
    says how they are arranged; a test builds the section and counts."""

    id: Identifier
    name: str
    chains: int = Field(ge=1)
    layout: str | None = None
    faces: list[SectionFace] = Field(default_factory=list)
    sheets: SectionSheets | None = None
    center: tuple[float, float] = (0.0, 0.0)
    sources: list[Source] = Field(min_length=1)

    @model_validator(mode="after")
    def _one_form(self) -> CrystalSection:
        if (self.sheets is None) == (not self.faces):
            raise ValueError(f"section {self.id}: give faces or sheets, one of them")
        if self.faces and len(self.faces) < 2:
            raise ValueError(f"section {self.id}: a cross-section needs at least two faces")
        if self.sheets is not None and sum(self.sheets.chains) != self.chains:
            raise ValueError(
                f"section {self.id}: the sheets hold {sum(self.sheets.chains)} chains, "
                f"not {self.chains}"
            )
        return self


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
    faces: list[CrystalFace] = Field(default_factory=list)
    sections: list[CrystalSection] = Field(default_factory=list)
    note: str | None = None

    @model_validator(mode="after")
    def _consistent(self) -> CrystalDef:
        if not self.symmetry:
            raise ValueError(f"crystal {self.id}: at least the identity operation is needed")
        for op in self.symmetry:
            parse_symmetry_operation(op)
        if not self.asymmetric_unit:
            raise ValueError(f"crystal {self.id}: the asymmetric unit is empty")
        names = [section.id for section in self.sections]
        if len(set(names)) != len(names):
            raise ValueError(f"crystal {self.id}: two sections have the same id")
        if self.hydroxyl_orientation is not None:
            labels = {entry.label for entry in self.asymmetric_unit}
            unknown = set(self.hydroxyl_orientation.donors_by_label) - labels
            if unknown:
                raise ValueError(
                    f"crystal {self.id}: hydroxyl_orientation names labels {sorted(unknown)} "
                    "that the asymmetric unit does not have"
                )
        return self


Role = Literal["oxygen", "hydrogen", "carbon", "carbon_hydrogens", "anchor", "anchor2"]


class Torsion(_Model):
    """A torsion that is either fixed or follows one of the group's rotors.

    The value used is ``rotor angle + offset``; with no rotor it is ``offset``.
    """

    rotor: int | None = Field(default=None, ge=0, le=1)
    offset: float = 0.0


class GroupAtom(_Model):
    """One atom added by a modification, placed by internal coordinates.

    ``refs`` are three already existing atoms: the atom it is bonded to, the
    angle partner and the torsion partner. Each is a role of the attachment
    site (oxygen, carbon, anchor, anchor2) or the name of an earlier atom of
    the group. ``{p}`` in a name is replaced by the position label of the
    site, for example ``6`` for site ``O6``.
    """

    name: str
    element: str
    refs: tuple[str, str, str]
    distance: float = Field(gt=0.5, lt=3.0)
    angle: float = Field(gt=60.0, lt=180.0)
    torsion: Torsion


class ModificationDef(_Model):
    """A chemical group that replaces part of a hydroxyl site.

    ``removes`` lists what the group replaces, as roles of the site:
    ``hydrogen`` (the hydroxyl hydrogen), ``oxygen`` (the hydroxyl oxygen) and
    ``carbon_hydrogens`` (all hydrogens on the site carbon).
    """

    kind: Literal["modification"]
    id: Identifier
    name: str
    source: Source
    net_charge: int
    removes: list[Literal["hydrogen", "oxygen", "carbon_hydrogens"]]
    requires_carbon_hydrogens: int | None = Field(default=None, ge=0, le=3)
    atoms: list[GroupAtom]
    geometry_source: Source
    forcefields: dict[Identifier, dict[Identifier, SiteFF]] = Field(default_factory=dict)

    @model_validator(mode="after")
    def _consistent(self) -> ModificationDef:
        if "hydrogen" not in self.removes:
            raise ValueError(f"modification {self.id}: the hydroxyl hydrogen must be removed")
        roles = {"oxygen", "carbon", "anchor", "anchor2"}
        if "oxygen" in self.removes:
            roles.discard("oxygen")
        seen: set[str] = set()
        for atom in self.atoms:
            if atom.element not in ATOMIC_WEIGHTS:
                raise ValueError(f"modification {self.id}: unknown element {atom.element!r}")
            if atom.name in seen:
                raise ValueError(f"modification {self.id}: duplicate atom {atom.name}")
            for ref in atom.refs:
                if ref not in roles and ref not in seen:
                    raise ValueError(
                        f"modification {self.id}: atom {atom.name} refers to {ref!r}, which "
                        "is neither a site role still present nor an earlier atom"
                    )
            if len(set(atom.refs)) != 3:
                raise ValueError(f"modification {self.id}: atom {atom.name} repeats a reference")
            seen.add(atom.name)
        if not self.atoms:
            raise ValueError(f"modification {self.id}: no atoms are added")
        return self

    @staticmethod
    def position_label(site_label: str) -> str:
        """``6`` for site ``O6``: the site label without its leading letters."""
        return site_label.lstrip(string.ascii_letters) or site_label

    def atom_names(self, site_label: str) -> list[str]:
        """Names of the added atoms at the given site."""
        p = self.position_label(site_label)
        return [atom.name.replace("{p}", p) for atom in self.atoms]

    def removed_names(self, residue: ResidueDef, site_label: str) -> list[str]:
        """Names of the residue atoms this modification removes at a site."""
        site = residue.sites[site_label]
        gone = []
        if "hydrogen" in self.removes:
            gone.append(site.hydrogen)
        if "oxygen" in self.removes:
            gone.append(site.oxygen)
        if "carbon_hydrogens" in self.removes:
            gone.extend(residue.hydrogens_on(site.carbon))
        return gone


class BackboneUnit(_Model):
    """One kind of repeating unit of a backbone.

    ``unit`` is a part of a sequence in the condensed notation, without an
    ending: ``DGlcpa1-6`` (one residue), ``DGlcpa1-4DGlcpa1-4DGlcpa1-6`` (the
    maltotriose unit of pullulan) or ``[DXylpa1-6]DGlcpb1-4`` (a residue that
    always carries a side group). ``share`` is its part of the units of the
    backbone, relative to the shares of the other kinds. ``block`` is the
    number of units of this kind in one block, where the units are arranged
    in blocks; without it the block length of the polymer is used.
    """

    unit: str = Field(min_length=1)
    share: float = Field(default=1.0, gt=0.0)
    block: int | None = Field(default=None, ge=1)


class BranchDef(_Model):
    """One kind of side chain and how many of them a polymer carries.

    A side chain is ``link``, the unit bonded to the chain that carries it
    (``DGlcpa1-3``: bonded to position 3), with ``extension`` repeated in
    front of it: ``length`` units in all, one number or a smallest and a
    largest one (drawn uniformly). The amount is one of ``fraction`` (of the
    residues that can carry the side chain), ``count`` and ``positions``
    (residue numbers of the chain without branches, as written).

    The side chains go on residues of the backbone. ``on`` limits the
    carrying residues to these residue ids, and then also allows residues of
    side chains placed before (a second sugar on the side units of the
    first kind). ``spacing`` is
    the smallest number of residues between two branch points. With
    ``generations`` above 1 the side chains of one generation carry those of
    the next, in the same amount: a branch on a branch.
    """

    link: str = Field(min_length=1)
    extension: str | None = None
    length: int | tuple[int, int] = 1
    fraction: float | None = Field(default=None, ge=0.0, le=1.0)
    count: int | None = Field(default=None, ge=0)
    positions: tuple[int, ...] | None = None
    pattern: Literal["random", "uniform"] = "random"
    on: tuple[Identifier, ...] | None = None
    spacing: int = Field(default=0, ge=0)
    generations: int = Field(default=1, ge=1)

    @property
    def lengths(self) -> tuple[int, int]:
        return (self.length, self.length) if isinstance(self.length, int) else self.length

    @model_validator(mode="after")
    def _consistent(self) -> BranchDef:
        if sum(v is not None for v in (self.fraction, self.count, self.positions)) != 1:
            raise ValueError("a branch needs exactly one of: fraction, count, positions")
        low, high = self.lengths
        if low < 1 or high < low:
            raise ValueError("the length of a branch is 1 or more, smallest before largest")
        if high > 1 and not self.extension:
            raise ValueError("a branch longer than 1 needs an extension (the repeated unit)")
        if self.positions is not None and self.generations > 1:
            raise ValueError("positions name residues of the backbone: generations must be 1")
        return self


class SearchDef(_Model):
    """The step (degrees) and clearance (angstrom) of a torsion search."""

    step: float = Field(default=30.0, gt=0.0, le=180.0)
    clearance: float = Field(default=3.0, gt=0.0)


class PolysaccharideDef(_Model):
    """A named polysaccharide: the units of its backbone, how they are
    arranged, and its side chains, with the numbers of a published analysis.
    Every number is a default that a recipe can replace. ``torsion_search``
    says that the starting torsions of the linkages make the molecule fold
    onto itself, so that it is built with this torsion search unless a recipe
    asks for a coil or gives its own search."""

    kind: Literal["polysaccharide"]
    id: Identifier
    name: str
    description: str
    sources: list[Source] = Field(min_length=1)
    backbone: tuple[BackboneUnit, ...] = Field(min_length=1)
    arrangement: Literal["random", "blocks", "alternating"] = "random"
    block_length: int = Field(default=4, ge=1)
    length: int = Field(ge=1)
    branches: tuple[BranchDef, ...] = ()
    torsion_search: SearchDef | None = None
    note: str | None = None


Definition = (
    ResidueDef | LinkageDef | CrystalDef | ModificationDef | ForceFieldDef | PolysaccharideDef
)
