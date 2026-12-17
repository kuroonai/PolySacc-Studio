"""Reader for AMBER force-field files: prep (residue) files, parameter
(``parm.dat``) files, frcmod files and the atom-type table of a leaprc.

The formats are described in the AMBER file-format pages
(https://ambermd.org/FileFormats.php: "prep", "parm.dat", "frcmod"). Atom
types are case-sensitive and are kept exactly as written. Numbers keep the
units of the files: kcal/mol, angstrom, degrees.

Conventions that differ from the CHARMM files and are converted on reading:

- a dihedral barrier is given with a divider (IDIVF); the stored force
  constant is PK / IDIVF;
- the Lennard-Jones well depth is given as a positive number; it is stored
  negative, as in :class:`~polysacc.ff.model.NonbondedParameter`.
"""

from __future__ import annotations

import re
import shlex
from dataclasses import replace
from pathlib import Path

from polysacc.core.elements import ATOMIC_NUMBERS
from polysacc.ff.charmm import ForceFieldFileError, sha1_of
from polysacc.ff.model import (
    AngleParameter,
    AtomType,
    BondParameter,
    DihedralTerm,
    ForceField,
    NonbondedParameter,
    PeriodicImproperParameter,
    SourceFile,
    Template,
)

_SCALING = re.compile(r"\b(SCEE|SCNB)\s*=\s*([0-9.]+)")
_LEAP_TYPE = re.compile(r'\{\s*"([^"]+)"\s+"([^"]*)"\s+"[^"]*"\s*\}')
_N_DUMMY = 3
_ELEMENT_OF_NUMBER = {number: element for element, number in ATOMIC_NUMBERS.items()}


def _fail(path: Path, number: int, message: str) -> ForceFieldFileError:
    return ForceFieldFileError(f"{path.name}, line {number}: {message}")


def _types(text: str, count: int, path: Path, number: int) -> tuple[str, ...]:
    """Atom types of a parameter line: ``A -B -C`` with two-character fields."""
    parts = tuple(p.strip() for p in text.split("-"))
    if len(parts) != count or not all(parts):
        raise _fail(path, number, f"expected {count} atom types, found '{text.strip()}'")
    return parts


def _split_types(line: str, count: int) -> tuple[str, str]:
    """Split a parameter line into its type field and the rest."""
    width = 3 * count - 1
    return line[:width], line[width:]


def _set_type(forcefield: ForceField, name: str, mass: float | None, label: str) -> None:
    known = forcefield.types.get(name)
    if known is None:
        forcefield.types[name] = AtomType(name, mass if mass is not None else 0.0, None, label)
    elif mass is not None:
        forcefield.types[name] = replace(known, mass=mass, file=label)


class _Parameters:
    """Adds parameter lines of either a parm.dat or a frcmod file."""

    def __init__(self, forcefield: ForceField, path: Path) -> None:
        self.ff = forcefield
        self.path = path
        self.label = path.name
        self.last_dihedral: tuple[str, str, str, str] | None = None
        self.replaced: set[tuple[str, str, str, str]] = set()
        self.nonbonded: dict[str, NonbondedParameter] = {}

    def mass(self, number: int, line: str) -> None:
        tokens = line.split()
        try:
            _set_type(self.ff, tokens[0], float(tokens[1]), self.label)
        except (IndexError, ValueError) as error:
            raise _fail(self.path, number, f"cannot read mass line: {line.strip()}") from error

    def bond(self, number: int, line: str) -> None:
        field, rest = _split_types(line, 2)
        a, b = _types(field, 2, self.path, number)
        try:
            k, b0 = (float(x) for x in rest.split()[:2])
        except ValueError as error:
            raise _fail(self.path, number, f"cannot read bond line: {line.strip()}") from error
        self.ff.bonds.pop((b, a), None)
        self.ff.bonds[(a, b)] = BondParameter(k, b0)
        self.ff.origin[("bond", (a, b))] = self.label

    def angle(self, number: int, line: str) -> None:
        field, rest = _split_types(line, 3)
        a, b, c = _types(field, 3, self.path, number)
        try:
            k, theta0 = (float(x) for x in rest.split()[:2])
        except ValueError as error:
            raise _fail(self.path, number, f"cannot read angle line: {line.strip()}") from error
        self.ff.angles.pop((c, b, a), None)
        self.ff.angles[(a, b, c)] = AngleParameter(k, theta0)
        self.ff.origin[("angle", (a, b, c))] = self.label

    def dihedral(self, number: int, line: str) -> None:
        field, rest = _split_types(line, 4)
        if field.strip():
            a, b, c, d = _types(field, 4, self.path, number)
            key = (a, b, c, d)
        elif self.last_dihedral is not None:
            key = self.last_dihedral  # continuation of a multi-term dihedral
        else:
            raise _fail(self.path, number, "dihedral continuation line without a first line")
        tokens = rest.split()
        try:
            divider, barrier, phase, periodicity = (float(x) for x in tokens[:4])
        except ValueError as error:
            raise _fail(self.path, number, f"cannot read dihedral line: {line.strip()}") from error
        if divider <= 0:
            raise _fail(self.path, number, "dihedral divider (IDIVF) must be positive")
        scaling = {name: float(value) for name, value in _SCALING.findall(rest)}
        if key not in self.replaced:
            # a new definition replaces every term of an earlier one
            self.ff.dihedrals.pop(key[::-1], None)
            self.ff.dihedrals[key] = {}
            self.replaced.add(key)
        n = round(abs(periodicity))
        self.ff.dihedrals[key][n] = DihedralTerm(
            barrier / divider, n, phase, scaling.get("SCEE"), scaling.get("SCNB")
        )
        self.ff.origin[("dihedral", key)] = self.label
        # a negative periodicity says that more terms of this dihedral follow
        self.last_dihedral = key if periodicity < 0 else None

    def improper(self, number: int, line: str) -> None:
        field, rest = _split_types(line, 4)
        a, b, c, d = _types(field, 4, self.path, number)
        try:
            barrier, phase, periodicity = (float(x) for x in rest.split()[:3])
        except ValueError as error:
            raise _fail(self.path, number, f"cannot read improper line: {line.strip()}") from error
        key = (a, b, c, d)
        self.ff.impropers[key] = PeriodicImproperParameter(barrier, round(abs(periodicity)), phase)
        self.ff.origin[("improper", key)] = self.label

    def nonbond(self, number: int, line: str) -> None:
        tokens = line.split()
        try:
            name, radius, depth = tokens[0], float(tokens[1]), float(tokens[2])
        except (IndexError, ValueError) as error:
            raise _fail(
                self.path, number, f"cannot read non-bonded line: {line.strip()}"
            ) from error
        self.nonbonded[name] = NonbondedParameter(-abs(depth), radius)

    def finish(self, equivalent: list[list[str]]) -> None:
        """Store the Lennard-Jones parameters, copying them to equivalent types."""
        for group in equivalent:
            first = self.nonbonded.get(group[0])
            if first is None:
                continue
            for other in group[1:]:
                self.nonbonded.setdefault(other, first)
        for name, parameter in self.nonbonded.items():
            self.ff.nonbonded[name] = parameter
            self.ff.origin[("nonbonded", (name,))] = self.label
            _set_type(self.ff, name, None, self.label)


def _numbered(path: Path) -> list[tuple[int, str]]:
    with path.open(encoding="utf-8", errors="replace") as handle:
        return [(number, raw.rstrip("\r\n")) for number, raw in enumerate(handle, start=1)]


def _read_parm(forcefield: ForceField, path: Path) -> None:
    """A parm.dat file: blocks in a fixed order, each ended by a blank line."""
    lines = _numbered(path)
    reader = _Parameters(forcefield, path)
    position = 1  # the first line is the title

    def block() -> list[tuple[int, str]]:
        nonlocal position
        out = []
        while position < len(lines) and lines[position][1].strip():
            out.append(lines[position])
            position += 1
        position += 1  # the blank line
        return out

    for number, line in block():
        reader.mass(number, line)
    position += 1  # the line of hydrophilic atom types
    for number, line in block():
        reader.bond(number, line)
    for number, line in block():
        reader.angle(number, line)
    for number, line in block():
        reader.dihedral(number, line)
    for number, line in block():
        reader.improper(number, line)
    block()  # 10-12 hydrogen-bond parameters, not used by additive force fields
    equivalent = [line.split() for _, line in block()]
    if position >= len(lines) or not lines[position][1].startswith("MOD4"):
        number = lines[min(position, len(lines) - 1)][0]
        raise _fail(path, number, "expected the non-bonded block (MOD4)")
    kind = lines[position][1].split()
    if len(kind) < 2 or kind[1] != "RE":
        raise _fail(path, lines[position][0], "only non-bonded parameters of kind RE are read")
    position += 1
    for number, line in block():
        if line.strip() == "END":
            break
        reader.nonbond(number, line)
    reader.finish(equivalent)


_FRCMOD_SECTIONS = {
    "MASS": "mass", "BOND": "bond", "ANGL": "angle", "DIHE": "dihedral", "IMPR": "improper",
    "NONB": "nonbond", "HBON": "skip", "CMAP": "cmap",
}  # fmt: skip


def _read_frcmod(forcefield: ForceField, path: Path) -> None:
    """A frcmod file: named sections, each ended by a blank line."""
    reader = _Parameters(forcefield, path)
    section: str | None = None
    for number, line in _numbered(path)[1:]:  # the first line is the title
        if not line.strip():
            section = None
            continue
        if section is None:
            section = _FRCMOD_SECTIONS.get(line.strip()[:4].upper())
            if section is None:
                raise _fail(path, number, f"unknown section: {line.strip()}")
            if section == "cmap":
                raise _fail(path, number, "CMAP terms are not supported")
            continue
        if section != "skip":
            getattr(reader, section)(number, line)
    reader.finish([])


def _read_prep(forcefield: ForceField, path: Path) -> None:
    """A prep file: one or more residues given as internal coordinates.

    Read from each residue: atom names, types, charges, the bonds implied by
    the tree (every atom is bonded to the atom it is built from) and the
    ring-closing bonds of the LOOP section. Improper torsions are not taken
    from prep files; see :func:`polysacc.ff.assign.assign`.
    """
    lines = _numbered(path)
    position = 0
    while True:
        # skip the title and file-name lines up to the header "NAME INT 0"
        while position < len(lines):
            tokens = lines[position][1].split()
            if tokens == ["STOP"]:
                return
            if len(tokens) == 3 and tokens[1] == "INT":
                break
            position += 1
        else:
            return
        number = lines[position][0]
        template = Template(tokens[0].upper(), 0.0, False, path.name, number)
        position += 3  # header, "CORRECT ...", cut-off
        by_number: dict[int, str] = {}
        while position < len(lines) and lines[position][1].strip():
            number, line = lines[position]
            fields = line.split()
            try:
                index, name, atom_type, parent = (
                    int(fields[0]),
                    fields[1],
                    fields[2],
                    int(fields[4]),
                )
                charge = float(fields[10])
            except (IndexError, ValueError) as error:
                raise _fail(path, number, f"cannot read atom line: {line.strip()}") from error
            position += 1
            if index <= _N_DUMMY:
                continue
            name = name.upper()
            if name in template.atoms:
                raise _fail(path, number, f"residue {template.name}: atom {name} appears twice")
            template.atoms[name] = (atom_type, charge)
            by_number[index] = name
            if parent > _N_DUMMY:
                if parent not in by_number:
                    raise _fail(path, number, f"atom {name} is built from an atom not yet defined")
                template.bonds.append((by_number[parent], name))
        section = None
        while position < len(lines):
            number, line = lines[position]
            position += 1
            word = line.strip()
            if word == "DONE":
                break
            if not word:
                continue
            if word in ("LOOP", "IMPROPER", "CHARGE"):
                section = word
            elif section == "LOOP":
                pair = word.upper().split()
                if len(pair) != 2 or any(p not in template.atoms for p in pair):
                    raise _fail(path, number, f"residue {template.name}: bad LOOP line '{word}'")
                template.bonds.append((pair[0], pair[1]))
            elif section is None:
                raise _fail(path, number, f"residue {template.name}: unexpected line '{word}'")
        template.declared_charge = sum(charge for _, charge in template.atoms.values())
        forcefield.residues[template.name] = template


_LIB_ENTRY = re.compile(r"^!entry\.(.+)\.unit\.(\w+) ")


def _read_lib(forcefield: ForceField, path: Path) -> None:
    """A library ("OFF") file: units with their atoms and bonds.

    Read from each unit of one residue: atom names, types and charges (table
    ``atoms``), the bonds (table ``connectivity``) and the name of the residue
    (table ``residues``; ``WAT`` for the water units). Units of more than one
    residue, such as the solvent boxes, are left out. Unit names are compared
    without regard to case, as elsewhere; a unit whose name differs from
    another one only by case cannot be told apart and is marked unsupported.
    """
    tables: dict[str, dict[str, list[tuple[int, list[str]]]]] = {}
    current: list[tuple[int, list[str]]] | None = None
    for number, line in _numbered(path):
        if line.startswith("!"):
            match = _LIB_ENTRY.match(line)
            current = None
            if match:
                current = tables.setdefault(match.group(1), {}).setdefault(match.group(2), [])
        elif current is not None and line.strip():
            current.append((number, shlex.split(line)))
    spellings: dict[str, int] = {}
    for unit in tables:
        spellings[unit.upper()] = spellings.get(unit.upper(), 0) + 1
    for unit, parts in tables.items():
        if len(parts.get("residues", [])) != 1 or not parts.get("atoms"):
            continue
        number = parts["atoms"][0][0]
        template = Template(unit.upper(), 0.0, False, path.name, number)
        names: list[str] = []
        for number, row in parts["atoms"]:
            if len(row) != 8:
                raise _fail(path, number, f"unit {unit}: an atom line needs 8 fields")
            name, atom_type = row[0], row[1]
            if name in template.atoms:
                raise _fail(path, number, f"unit {unit}: atom {name} appears twice")
            try:
                element_number, charge = int(row[6]), float(row[7])
            except ValueError as error:
                raise _fail(path, number, f"unit {unit}: bad number in atom line") from error
            template.atoms[name] = (atom_type, charge)
            names.append(name)
            _set_type(forcefield, atom_type, None, path.name)
            element = _ELEMENT_OF_NUMBER.get(element_number)
            if element and forcefield.types[atom_type].element is None:
                forcefield.types[atom_type] = replace(forcefield.types[atom_type], element=element)
        for number, row in parts.get("connectivity", []):
            try:
                first, second = names[int(row[0]) - 1], names[int(row[1]) - 1]
            except (ValueError, IndexError) as error:
                raise _fail(path, number, f"unit {unit}: bad bond line") from error
            template.bonds.append((first, second))
        template.declared_charge = sum(charge for _, charge in template.atoms.values())
        template.label = parts["residues"][0][1][0]  # the name LEaP gives the residue
        if spellings[unit.upper()] > 1:
            template.unsupported.append(
                f"a name that {path.name} gives to {spellings[unit.upper()]} units "
                "differing only by case"
            )
        forcefield.residues[template.name] = template


def _read_leaprc(forcefield: ForceField, path: Path) -> None:
    """The element of each atom type, from the addAtomTypes table of a leaprc."""
    text = path.read_text(encoding="utf-8", errors="replace")
    start = text.find("addAtomTypes")
    if start < 0:
        raise ForceFieldFileError(f"{path.name}: no addAtomTypes table")
    depth = 0
    end = start
    for end in range(text.index("{", start), len(text)):
        depth += {"{": 1, "}": -1}.get(text[end], 0)
        if depth == 0:
            break
    for name, element in _LEAP_TYPE.findall(text[start : end + 1]):
        if not element:
            continue
        _set_type(forcefield, name, None, path.name)
        forcefield.types[name] = replace(forcefield.types[name], element=element.capitalize())


def read_amber_file(
    forcefield: ForceField, path: Path | str, *, user_supplied: bool = False
) -> None:
    """Read one AMBER file into ``forcefield``.

    The kind of file is taken from its name: ``*.prep``, ``*.prepi`` or
    ``*.in`` is a prep file, ``*.lib`` or ``*.off`` a library of units, ``*.dat``
    a parameter file, ``leaprc*`` a leaprc
    (only its atom-type table is read), and ``*.frcmod`` or ``frcmod*`` a
    frcmod file. Later files replace earlier entries with the same name or
    the same atom types.
    """
    path = Path(path)
    if not path.is_file():
        raise ForceFieldFileError(f"force-field file not found: {path}")
    name, suffix = path.name.lower(), path.suffix.lower()
    if name.startswith("leaprc"):
        _read_leaprc(forcefield, path)
    elif name.startswith("frcmod") or suffix == ".frcmod":
        _read_frcmod(forcefield, path)
    elif suffix in (".prep", ".prepi", ".in"):
        _read_prep(forcefield, path)
    elif suffix in (".lib", ".off"):
        _read_lib(forcefield, path)
    elif suffix == ".dat":
        _read_parm(forcefield, path)
    else:
        raise ForceFieldFileError(
            f"{path.name}: unknown file type (expected prep, lib, dat, frcmod or leaprc)"
        )
    forcefield.files.append(SourceFile(path.name, sha1_of(path), user_supplied))
