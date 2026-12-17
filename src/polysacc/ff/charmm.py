"""Reader for CHARMM force-field files: topology (rtf), parameter (prm) and
stream (str) files.

The file formats are described in the CHARMM documentation (rtop.doc and
parmfile.doc, https://academiccharmm.org/documentation). Only what an additive
all-atom force field needs is read. Anything in a residue that this reader
does not support (lone pairs, CMAP, Drude particles) is recorded on that
residue so that using it fails with a clear message instead of a wrong
topology.
"""

from __future__ import annotations

import hashlib
from collections.abc import Iterator
from pathlib import Path

from polysacc.ff.model import (
    AngleParameter,
    AtomType,
    BondParameter,
    DihedralTerm,
    ForceField,
    ImproperParameter,
    NonbondedParameter,
    PairParameter,
    SourceFile,
    Template,
)


class ForceFieldFileError(ValueError):
    """A force-field file could not be read."""


_SECTIONS = {
    "ATOM": "atoms", "BOND": "bonds", "ANGL": "angles", "THET": "angles", "DIHE": "dihedrals",
    "PHI": "dihedrals", "IMPR": "impropers", "IMPH": "impropers", "NONB": "nonbonded",
    "NBON": "nonbonded", "NBFI": "nbfix", "CMAP": "cmap", "HBON": "hbond", "THOL": "thole",
}  # fmt: skip
_UNSUPPORTED_IN_RESIDUE = {"LONE": "lone pairs", "CMAP": "CMAP cross terms", "ANIS": "anisotropy"}
_IGNORED_IN_RESIDUE = {"GROU", "DONO", "ACCE", "IC", "BILD", "PATC", "ANGL", "THET", "DIHE"}


def sha1_of(path: Path) -> str:
    return hashlib.sha1(path.read_bytes()).hexdigest()


def _logical_lines(path: Path) -> Iterator[tuple[int, list[str]]]:
    """Lines without comments, with continuation lines joined, as tokens."""
    pending: list[str] = []
    start = 0
    with path.open(encoding="utf-8", errors="replace") as handle:
        for number, raw in enumerate(handle, start=1):
            line = raw.split("!", 1)[0].strip()
            if not pending:
                if not line or line.startswith("*"):
                    continue
                start = number
            if line.endswith("-"):
                pending.append(line[:-1])
                continue
            pending.append(line)
            tokens = " ".join(pending).split()
            pending = []
            if tokens:
                yield start, tokens


class _Reader:
    def __init__(self, forcefield: ForceField, path: Path, label: str) -> None:
        self.ff = forcefield
        self.path = path
        self.label = label
        self.current: Template | None = None
        self.section: str | None = None
        self.auto_generated = True

    def fail(self, number: int, message: str) -> ForceFieldFileError:
        return ForceFieldFileError(f"{self.label}, line {number}: {message}")

    # ------------------------------------------------------------ topology
    def topology(self, number: int, tokens: list[str]) -> None:
        key = tokens[0].upper()[:4]
        if key == "MASS":
            self.mass(number, tokens)
        elif key in ("RESI", "PRES"):
            if len(tokens) < 2:
                raise self.fail(number, "residue without a name")
            name = tokens[1].upper()
            charge = float(tokens[2]) if len(tokens) > 2 else 0.0
            self.current = Template(name, charge, key == "PRES", self.label, number)
            (self.ff.patches if key == "PRES" else self.ff.residues)[name] = self.current
        elif key in ("DECL", "DEFA", "AUTO", "END"):
            if key == "END":
                self.current = None
        elif tokens[0][0].isdigit() and self.current is None:
            return  # version line
        elif self.current is None:
            raise self.fail(number, f"{tokens[0]!r} outside a residue")
        elif key == "ATOM":
            if len(tokens) < 4:
                raise self.fail(number, "ATOM needs a name, a type and a charge")
            self.current.atoms[tokens[1].upper()] = (tokens[2].upper(), float(tokens[3]))
        elif key in ("BOND", "DOUB", "TRIP", "AROM"):
            names = [t.upper() for t in tokens[1:]]
            if len(names) % 2:
                raise self.fail(number, "odd number of atoms in a bond list")
            self.current.bonds.extend(zip(names[0::2], names[1::2]))
        elif key in ("IMPR", "IMPH"):
            names = [t.upper() for t in tokens[1:]]
            if len(names) % 4:
                raise self.fail(number, "an improper needs four atoms")
            self.current.impropers.extend(
                (names[i], names[i + 1], names[i + 2], names[i + 3])
                for i in range(0, len(names), 4)
            )
        elif key == "DELE":
            if len(tokens) >= 3 and tokens[1].upper().startswith("ATOM"):
                self.current.deletes.append(tokens[2].upper())
        elif key in _UNSUPPORTED_IN_RESIDUE:
            self.current.unsupported.append(_UNSUPPORTED_IN_RESIDUE[key])
        elif key in _IGNORED_IN_RESIDUE or tokens[0].upper() == "IC":
            return
        else:
            raise self.fail(number, f"unknown topology keyword {tokens[0]!r}")

    def mass(self, number: int, tokens: list[str]) -> None:
        if len(tokens) < 4:
            raise self.fail(number, "MASS needs an index, a type and a mass")
        name = tokens[2].upper()
        element = tokens[4].capitalize() if len(tokens) > 4 else None
        known = self.ff.types.get(name)
        if element is None and known is not None:
            element = known.element
        self.ff.types[name] = AtomType(name, float(tokens[3]), element, self.label)

    # ---------------------------------------------------------- parameters
    def parameters(self, number: int, tokens: list[str]) -> None:
        head = tokens[0].upper()
        if head[:4] in _SECTIONS and (len(tokens) == 1 or head[:4] in ("NONB", "NBON", "HBON")):
            self.section = _SECTIONS[head[:4]]
            return
        if head == "END":
            self.section = None
            return
        if head == "MASS":
            self.mass(number, tokens)
            return
        section = self.section
        try:
            if section == "bonds":
                a, b = tokens[0].upper(), tokens[1].upper()
                self.ff.bonds.pop((b, a), None)
                self.ff.bonds[(a, b)] = BondParameter(float(tokens[2]), float(tokens[3]))
                self.ff.origin[("bond", (a, b))] = self.label
            elif section == "angles":
                a, b, c = (t.upper() for t in tokens[:3])
                k_ub, s0 = (float(tokens[5]), float(tokens[6])) if len(tokens) >= 7 else (0.0, 0.0)
                self.ff.angles.pop((c, b, a), None)
                self.ff.angles[(a, b, c)] = AngleParameter(
                    float(tokens[3]), float(tokens[4]), k_ub, s0
                )
                self.ff.origin[("angle", (a, b, c))] = self.label
            elif section == "dihedrals":
                a, b, c, d = (t.upper() for t in tokens[:4])
                term = DihedralTerm(float(tokens[4]), int(tokens[5]), float(tokens[6]))
                key = (a, b, c, d)
                if key not in self.ff.dihedrals and (d, c, b, a) in self.ff.dihedrals:
                    key = (d, c, b, a)
                terms = self.ff.dihedrals.setdefault(key, {})
                # A later file replaces the whole set of an earlier file; lines
                # of one file with different multiplicity add up.
                if self.ff.origin.get(("dihedral", key), self.label) != self.label:
                    terms.clear()
                terms[term.n] = term
                self.ff.origin[("dihedral", key)] = self.label
            elif section == "impropers":
                a, b, c, d = (t.upper() for t in tokens[:4])
                self.ff.impropers.pop((d, c, b, a), None)
                self.ff.impropers[(a, b, c, d)] = ImproperParameter(
                    float(tokens[4]), float(tokens[6])
                )
                self.ff.origin[("improper", (a, b, c, d))] = self.label
            elif section == "nonbonded":
                name = tokens[0].upper()
                e14, r14 = (
                    (float(tokens[5]), float(tokens[6])) if len(tokens) >= 7 else (None, None)
                )
                self.ff.nonbonded[name] = NonbondedParameter(
                    float(tokens[2]), float(tokens[3]), e14, r14
                )
                self.ff.origin[("nonbonded", (name,))] = self.label
            elif section == "nbfix":
                a, b = tokens[0].upper(), tokens[1].upper()
                e14, r14 = (
                    (float(tokens[4]), float(tokens[5])) if len(tokens) >= 6 else (None, None)
                )
                self.ff.pairs.pop((b, a), None)
                self.ff.pairs[(a, b)] = PairParameter(float(tokens[2]), float(tokens[3]), e14, r14)
                self.ff.origin[("pair", (a, b))] = self.label
            elif section in ("cmap", "hbond", "thole", "atoms"):
                return
            else:
                raise self.fail(number, f"parameter line outside a section: {' '.join(tokens)}")
        except (IndexError, ValueError) as error:
            if isinstance(error, ForceFieldFileError):
                raise
            raise self.fail(number, f"cannot read {section} line: {' '.join(tokens)}") from error


def read_charmm_file(
    forcefield: ForceField, path: Path | str, *, user_supplied: bool = False
) -> None:
    """Read one rtf, prm or str file into ``forcefield``.

    Later files add to earlier ones and replace entries with the same name or
    the same atom types, as CHARMM does when files are appended.
    """
    path = Path(path)
    if not path.is_file():
        raise ForceFieldFileError(f"force-field file not found: {path}")
    reader = _Reader(forcefield, path, path.name)
    suffix = path.suffix.lower()
    if suffix in (".rtf", ".top"):
        mode: str | None = "topology"
    elif suffix in (".prm", ".par"):
        mode = "parameters"
    elif suffix in (".str", ".inp"):
        mode = None
    else:
        raise ForceFieldFileError(f"{path.name}: unknown file type (expected rtf, prm or str)")
    stream = mode is None
    for number, tokens in _logical_lines(path):
        head = tokens[0].upper()
        if stream:
            if head == "READ" and len(tokens) > 1:
                kind = tokens[1].upper()
                if kind.startswith("RTF"):
                    mode, reader.current = "topology", None
                elif kind.startswith("PARA"):
                    mode, reader.section = "parameters", None
                continue
            if mode is None:
                continue  # CHARMM script commands between the sections
            if head == "END":
                mode, reader.current, reader.section = None, None, None
                continue
        if mode == "topology":
            reader.topology(number, tokens)
        else:
            reader.parameters(number, tokens)
    forcefield.files.append(SourceFile(path.name, sha1_of(path), user_supplied))
