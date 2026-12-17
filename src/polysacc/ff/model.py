"""A force field as data.

Everything here is filled by an importer from the original force-field
files. No number is written by hand. Units are those of the CHARMM and AMBER
files: kcal/mol, angstrom, degrees.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from polysacc.core.topology import (
    AngleParameter,
    BondParameter,
    DihedralTerm,
    ImproperParameter,
    NonbondedParameter,
    PairParameter,
    PeriodicImproperParameter,
    SourceFile,
)

__all__ = [
    "WILDCARD",
    "AngleParameter",
    "AtomType",
    "BondParameter",
    "DihedralTerm",
    "ForceField",
    "ImproperParameter",
    "NonbondedParameter",
    "PairParameter",
    "PeriodicImproperParameter",
    "SourceFile",
    "Template",
]

WILDCARD = "X"


@dataclass(frozen=True)
class AtomType:
    name: str
    mass: float
    element: str | None
    file: str


@dataclass
class Template:
    """A residue or a patch as the force-field file defines it.

    ``atoms`` maps an atom name to (type, charge). In a patch the names of a
    two-residue patch carry the residue number as a prefix (``1O4``, ``2C1``),
    exactly as in the file. ``deletes`` lists atoms a patch removes.
    """

    name: str
    declared_charge: float
    is_patch: bool
    file: str
    line: int
    atoms: dict[str, tuple[str, float]] = field(default_factory=dict)
    bonds: list[tuple[str, str]] = field(default_factory=list)
    impropers: list[tuple[str, str, str, str]] = field(default_factory=list)
    deletes: list[str] = field(default_factory=list)
    unsupported: list[str] = field(default_factory=list)
    # the residue name to write to files, where it differs from ``name``
    label: str | None = None


Key2 = tuple[str, str]
Key3 = tuple[str, str, str]
Key4 = tuple[str, str, str, str]


@dataclass
class ForceField:
    """Atom types, templates and parameters read from force-field files."""

    id: str
    family: str
    files: list[SourceFile] = field(default_factory=list)
    citations: list[str] = field(default_factory=list)
    # id of the water model whose files were read, if the release offers a choice
    water_model: str | None = None
    types: dict[str, AtomType] = field(default_factory=dict)
    residues: dict[str, Template] = field(default_factory=dict)
    patches: dict[str, Template] = field(default_factory=dict)
    bonds: dict[Key2, BondParameter] = field(default_factory=dict)
    angles: dict[Key3, AngleParameter] = field(default_factory=dict)
    dihedrals: dict[Key4, dict[int, DihedralTerm]] = field(default_factory=dict)
    impropers: dict[Key4, ImproperParameter | PeriodicImproperParameter] = field(
        default_factory=dict
    )
    nonbonded: dict[str, NonbondedParameter] = field(default_factory=dict)
    pairs: dict[Key2, PairParameter] = field(default_factory=dict)
    # where each parameter came from, for reports: (kind, key) -> file name
    origin: dict[tuple[str, tuple[str, ...]], str] = field(default_factory=dict)

    @property
    def user_supplied_files(self) -> list[str]:
        return [f.name for f in self.files if f.user_supplied]

    # ------------------------------------------------------------- look-ups
    def bond(self, a: str, b: str) -> BondParameter | None:
        return self.bonds.get((a, b)) or self.bonds.get((b, a))

    def angle(self, a: str, b: str, c: str) -> AngleParameter | None:
        return self.angles.get((a, b, c)) or self.angles.get((c, b, a))

    def dihedral(self, a: str, b: str, c: str, d: str) -> list[DihedralTerm] | None:
        """All terms of a dihedral: a full match first, then ``X b c X``."""
        for key in (
            (a, b, c, d),
            (d, c, b, a),
            (WILDCARD, b, c, WILDCARD),
            (WILDCARD, c, b, WILDCARD),
        ):
            found = self.dihedrals.get(key)
            if found is not None:
                return [found[n] for n in sorted(found)]
        return None

    def dihedral_key(self, a: str, b: str, c: str, d: str) -> Key4 | None:
        for key in (
            (a, b, c, d),
            (d, c, b, a),
            (WILDCARD, b, c, WILDCARD),
            (WILDCARD, c, b, WILDCARD),
        ):
            if key in self.dihedrals:
                return key
        return None

    def improper(
        self, a: str, b: str, c: str, d: str
    ) -> ImproperParameter | PeriodicImproperParameter | None:
        """Improper with the first atom central, by the CHARMM matching order:
        a full match, then ``a X X d``, ``X b c d``, ``X b c X``, ``X X c d``."""
        x = WILDCARD
        candidates = (
            (a, b, c, d), (d, c, b, a),
            (a, x, x, d), (d, x, x, a),
            (x, b, c, d), (d, c, b, x),
            (x, b, c, x), (x, c, b, x),
            (x, x, c, d), (d, c, x, x),
        )  # fmt: skip
        for key in candidates:
            found = self.impropers.get(key)
            if found is not None:
                return found
        return None

    def central_improper(
        self, center: str, outer: tuple[str, str, str]
    ) -> tuple[Key4, PeriodicImproperParameter] | None:
        """AMBER improper for an atom with three neighbours.

        The central atom is third in the key. The other three may appear in
        any order; an entry naming all of them is preferred to one with a
        wildcard, and one wildcard to two. Returns the key as written in the
        file and its parameters.
        """
        x = WILDCARD
        p, q, r = outer
        orders = ((p, q, r), (q, p, r), (p, r, q), (r, p, q), (q, r, p), (r, q, p))
        for pattern in (lambda o: (o[0], o[1], center, o[2]),
                        lambda o: (x, o[1], center, o[2]),
                        lambda o: (x, x, center, o[2])):  # fmt: skip
            for order in orders:
                key = pattern(order)
                found = self.impropers.get(key)
                if isinstance(found, PeriodicImproperParameter):
                    return key, found
        return None

    def pair(self, a: str, b: str) -> PairParameter | None:
        return self.pairs.get((a, b)) or self.pairs.get((b, a))
