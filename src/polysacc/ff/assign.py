"""Assign a force field to a structure.

Atom types and charges come from the residue of the force field and from the
patches for linkages and modifications, applied in that order. Bonds are those
of the structure; angles and dihedrals are generated from them; impropers come
from the residue and the patches. Every term is then looked up in the
parameter tables. Nothing is guessed: whatever cannot be resolved is listed
with the atoms involved, and the topology is refused unless the caller
explicitly accepts an incomplete one.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
from numpy.typing import NDArray
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from polysacc.core.system import System
from polysacc.core.topology import MissingTerm, Topology
from polysacc.defs.loader import Registry
from polysacc.defs.orientation import site_orientation
from polysacc.ff.model import (
    AngleParameter,
    BondParameter,
    DihedralTerm,
    ForceField,
    ImproperParameter,
    NonbondedParameter,
    PeriodicImproperParameter,
    Template,
)

IntArray = NDArray[np.int64]
CHARGE_TOLERANCE = 1e-6


class IncompleteTopologyError(ValueError):
    """Raised when a structure cannot be given a complete topology."""

    def __init__(self, topology: Topology) -> None:
        super().__init__(topology.report())
        self.topology = topology


def _labels(system: System) -> list[str]:
    chain = system.chain_ids[system.res_chain[system.resindex]]
    seq = system.res_seq[system.resindex]
    resname = system.res_names[system.resindex]
    return [
        f"{n} (chain {c}, residue {s} {r}, atom {i + 1})"
        for i, (n, c, s, r) in enumerate(
            zip(system.names.tolist(), chain.tolist(), seq.tolist(), resname.tolist())
        )
    ]


def _where(system: System, residue: int) -> str:
    chain = system.chain_ids[system.res_chain[residue]]
    return f"chain {chain}, residue {int(system.res_seq[residue])} {system.res_names[residue]}"


class _Typing:
    """Types and charges of every atom, with a record of who set them."""

    def __init__(self, system: System, forcefield: ForceField, registry: Registry) -> None:
        self.system = system
        self.ff = forcefield
        self.registry = registry
        n = system.n_atoms
        self.types = [""] * n
        self.charges = np.full(n, np.nan)
        self.ff_names = [""] * n
        self.unit_names = [""] * n
        self.setter = [""] * n
        self.problems: list[str] = []
        self.patches: list[tuple[str, tuple[int, ...]]] = []
        self.expected_bonds: set[tuple[int, int]] = set()
        self.impropers: list[tuple[int, int, int, int]] = []
        self.residue_names = [""] * system.n_residues
        self.index: list[dict[str, int]] = []  # per residue: force-field atom name -> atom
        self.usable = [False] * system.n_residues
        self.neighbors = system.neighbors()

    def residues(self) -> None:
        system = self.system
        starts = np.searchsorted(system.resindex, np.arange(system.n_residues + 1))
        names = system.names.tolist()
        for res in range(system.n_residues):
            definition = self.registry.residue(str(system.res_defs[res]))
            atoms = range(int(starts[res]), int(starts[res + 1]))
            mapping = definition.forcefields.get(self.ff.id)
            rename = mapping.atoms if mapping is not None else {}
            table = {rename.get(names[a], names[a]).upper(): a for a in atoms}
            self.index.append(table)
            for ff_name, a in table.items():
                self.ff_names[a] = ff_name
            if mapping is None:
                self.problems.append(
                    f"{_where(system, res)}: residue definition {definition.id} has no entry "
                    f"for force field {self.ff.id}"
                )
                continue
            template = self.ff.residues.get(mapping.residue.upper())
            if template is None:
                self.problems.append(
                    f"{_where(system, res)}: residue {mapping.residue} is not in the files of "
                    f"force field {self.ff.id}"
                    + (
                        f" (read with water model {self.ff.water_model}; a solvent must be "
                        "the one of that model)"
                        if self.ff.water_model
                        and int(np.count_nonzero(system.resindex == res)) == 3
                        else ""
                    )
                )
                continue
            if template.unsupported:
                self.problems.append(
                    f"{_where(system, res)}: residue {template.name} uses "
                    f"{', '.join(sorted(set(template.unsupported)))}, which is not supported"
                )
                continue
            self.residue_names[res] = template.name
            self.usable[res] = True
            for a in atoms:
                self.unit_names[a] = template.name
            for name, (atom_type, charge) in template.atoms.items():
                if name in table:
                    self._set(table[name], atom_type, charge, f"residue {template.name}", False)
            self._bonds(template, {"": res}, check=False)
            self._impropers(template, {"": res}, f"residue {template.name}", strict=False)

    def _set(self, atom: int, atom_type: str, charge: float, who: str, is_patch: bool) -> None:
        previous = self.setter[atom]
        if is_patch and previous.startswith("patch") and previous != who:
            if self.types[atom] != atom_type or abs(self.charges[atom] - charge) > 1e-9:
                self.problems.append(
                    f"{self.system.names[atom]} in "
                    f"{_where(self.system, int(self.system.resindex[atom]))} "
                    f"is set by {previous} ({self.types[atom]}, {self.charges[atom]:+.3f}) and by "
                    f"{who} ({atom_type}, {charge:+.3f}); the force field does not say how the "
                    "two combine"
                )
                return
        self.types[atom], self.charges[atom], self.setter[atom] = atom_type, charge, who

    def _resolve(self, name: str, residues: dict[str, int]) -> tuple[int, str]:
        """Residue index and plain atom name for a name in a template."""
        if "" in residues:
            return residues[""], name
        return residues[name[0]], name[1:]

    def _bonds(self, template: Template, residues: dict[str, int], check: bool) -> None:
        for a, b in template.bonds:
            ends = []
            for name in (a, b):
                res, plain = self._resolve(name, residues)
                ends.append(self.index[res].get(plain))
            if ends[0] is None or ends[1] is None:
                if check:
                    self.problems.append(
                        f"patch {template.name} on {self._residues_text(residues)}: its bond "
                        f"{a}-{b} names an atom the structure does not have"
                    )
                continue
            self.expected_bonds.add((min(ends[0], ends[1]), max(ends[0], ends[1])))

    def _impropers(
        self, template: Template, residues: dict[str, int], who: str, strict: bool
    ) -> None:
        for quad in template.impropers:
            atoms = []
            for name in quad:
                res, plain = self._resolve(name, residues)
                atoms.append(self.index[res].get(plain))
            if any(a is None for a in atoms):
                if strict:
                    self.problems.append(
                        f"{who} on {self._residues_text(residues)}: its improper "
                        f"{'-'.join(quad)} names an atom the structure does not have"
                    )
                continue
            self.impropers.append((atoms[0], atoms[1], atoms[2], atoms[3]))  # type: ignore[arg-type]

    def _residues_text(self, residues: dict[str, int]) -> str:
        return " and ".join(_where(self.system, r) for r in dict.fromkeys(residues.values()))

    def patch(self, name: str, residues: dict[str, int], reason: str) -> None:
        """Apply a patch. ``residues`` maps the prefix of its atom names to a residue."""
        template = self.ff.patches.get(name.upper())
        where = self._residues_text(residues)
        if template is None:
            self.problems.append(
                f"{where}: patch {name} ({reason}) is not in the files of force field {self.ff.id}"
            )
            return
        if not all(self.usable[r] for r in residues.values()):
            return  # already reported for the residue
        if template.unsupported:
            self.problems.append(
                f"{where}: patch {template.name} uses "
                f"{', '.join(sorted(set(template.unsupported)))}, which is not supported"
            )
            return
        who = f"patch {template.name}"
        for removed in template.deletes:
            res, plain = self._resolve(removed, residues)
            if plain in self.index[res]:
                self.problems.append(
                    f"{where}: {who} ({reason}) removes atom {plain}, but the structure has it"
                )
        for atom_name, (atom_type, charge) in template.atoms.items():
            res, plain = self._resolve(atom_name, residues)
            atom = self.index[res].get(plain)
            if atom is None:
                self.problems.append(
                    f"{where}: {who} ({reason}) needs atom {plain}, which the structure "
                    "does not have"
                )
                continue
            self._set(atom, atom_type, charge, who, True)
        self._bonds(template, residues, check=True)
        self._impropers(template, residues, who, strict=True)
        self.patches.append((template.name, tuple(residues.values())))

    def linkages(self) -> None:
        system = self.system
        handled: set[tuple[int, int]] = set()
        names = system.names.tolist()
        resindex = system.resindex
        for res in range(system.n_residues):
            for donor_name, link_id in system.res_links[res].items():
                link = self.registry.linkage(link_id)
                donor_atom = next(
                    (a for n, a in self.index[res].items() if names[a] == donor_name), None
                )
                if donor_atom is None:
                    self.problems.append(
                        f"{_where(system, res)}: linkage {link_id} is recorded on atom "
                        f"{donor_name}, which the structure does not have"
                    )
                    continue
                partners = []
                for other in self.neighbors[donor_atom]:
                    other_def = self.registry.residue(str(system.res_defs[resindex[other]]))
                    site = other_def.sites.get(link.acceptor.site)
                    if site is not None and names[other] == site.oxygen:
                        partners.append(other)
                if len(partners) != 1:
                    self.problems.append(
                        f"{_where(system, res)}: linkage {link_id} is recorded on atom "
                        f"{donor_name}, but the bond to the acceptor oxygen was not found"
                    )
                    continue
                acceptor_atom = partners[0]
                handled.add((min(donor_atom, acceptor_atom), max(donor_atom, acceptor_atom)))
                mapping = link.forcefields.get(self.ff.id)
                if mapping is None:
                    self.problems.append(
                        f"{_where(system, res)}: linkage {link_id} has no entry for force "
                        f"field {self.ff.id}"
                    )
                    continue
                if mapping.patch is None or mapping.first is None:
                    if self.ff.family == "charmm":
                        self.problems.append(
                            f"{_where(system, res)}: linkage {link_id} names no patch for "
                            f"force field {self.ff.id}"
                        )
                    else:  # the linkage is a bond between two complete residues
                        self.expected_bonds.add(
                            (min(donor_atom, acceptor_atom), max(donor_atom, acceptor_atom))
                        )
                    continue
                acceptor = int(resindex[acceptor_atom])
                order = (acceptor, res) if mapping.first == "acceptor" else (res, acceptor)
                self.patch(mapping.patch, {"1": order[0], "2": order[1]}, f"linkage {link_id}")
        for i, j in system.bonds.tolist():
            if resindex[i] != resindex[j] and (min(i, j), max(i, j)) not in handled:
                self.problems.append(
                    f"bond between {names[i]} in {_where(system, int(resindex[i]))} and "
                    f"{names[j]} in {_where(system, int(resindex[j]))} is not a recorded linkage"
                )

    def _other_ring(self, res: int, mod_id: str, label: str) -> bool:
        """Report a modification on a residue whose ring is not six-membered:
        the patches and units of the modification definitions are those of
        pyranoses, and give the atoms of another ring the wrong types."""
        definition = self.registry.residue(str(self.system.res_defs[res]))
        if len(definition.ring) in (0, 6):
            return False
        self.problems.append(
            f"{_where(self.system, res)}: modification {mod_id} at site {label} is on a "
            f"{len(definition.ring)}-membered ring; the parameters of the modification "
            f"definitions for force field {self.ff.id} are those of six-membered rings"
        )
        return True

    def modifications(self) -> None:
        system = self.system
        for res in range(system.n_residues):
            for label, mod_id in system.res_mods[res].items():
                if self._other_ring(res, mod_id, label):
                    continue
                modification = self.registry.modification(mod_id)
                sites = modification.forcefields.get(self.ff.id, {})
                if label not in sites:
                    supported = ", ".join(sorted(sites)) or "none"
                    self.problems.append(
                        f"{_where(system, res)}: modification {mod_id} at site {label} has no "
                        f"parameters in force field {self.ff.id} (sites with parameters: "
                        f"{supported})"
                    )
                    continue
                entry = sites[label]
                if entry.patch is None:
                    self.problems.append(
                        f"{_where(system, res)}: modification {mod_id} at site {label} names "
                        f"no patch for force field {self.ff.id}"
                    )
                    continue
                if entry.atoms:
                    for ours, theirs in entry.atoms.items():
                        if ours.upper() in self.index[res]:
                            atom = self.index[res].pop(ours.upper())
                            self.index[res][theirs.upper()] = atom
                            self.ff_names[atom] = theirs.upper()
                patch = entry.patch
                if entry.patch_axial is not None:
                    definition = self.registry.residue(str(system.res_defs[res]))
                    if site_orientation(definition, label) == "axial":
                        patch = entry.patch_axial
                self.patch(patch, {"": res}, f"modification {mod_id} at {label}")


class _UnitTyping(_Typing):
    """Typing for the AMBER family, where a structure is a set of units.

    Each force-field residue (unit) is complete in itself: types and charges
    of its atoms do not depend on its neighbours, and units are joined by
    bonds only. A residue of the structure is split into the carbohydrate
    unit, the units the definition lists as separate, and one unit for each
    group added by a modification. In the GLYCAM naming scheme the first
    character of the name of a carbohydrate unit says which positions are
    substituted; the unit is found as the one with that family name whose
    atoms are exactly the atoms present.
    """

    def _unit(
        self, res: int, template: Template, atoms: dict[str, int], who: str, tag: object
    ) -> bool:
        """Give the atoms (force-field name -> atom) the types of ``template``."""
        if set(atoms) != set(template.atoms):
            extra = sorted(set(atoms) - set(template.atoms))
            lacking = sorted(set(template.atoms) - set(atoms))
            self.problems.append(
                f"{_where(self.system, res)}: {who} does not match the structure"
                + (f"; atoms it does not have: {', '.join(extra)}" if extra else "")
                + (f"; atoms the structure lacks: {', '.join(lacking)}" if lacking else "")
            )
            return False
        for name, a in atoms.items():
            atom_type, charge = template.atoms[name]
            self._set(a, atom_type, charge, who, False)
            self.ff_names[a] = name
            self.unit_names[a] = template.label or template.name
            self.unit_of[a] = tag
        for first, second in template.bonds:
            i, j = atoms[first], atoms[second]
            self.expected_bonds.add((min(i, j), max(i, j)))
        return True

    def residues(self) -> None:
        system = self.system
        self.unit_of: list[object] = [None] * system.n_atoms
        starts = np.searchsorted(system.resindex, np.arange(system.n_residues + 1))
        names = system.names.tolist()
        for res in range(system.n_residues):
            definition = self.registry.residue(str(system.res_defs[res]))
            where = _where(system, res)
            remaining = {names[a]: a for a in range(int(starts[res]), int(starts[res + 1]))}
            self.index.append({name.upper(): a for name, a in remaining.items()})
            mapping = definition.forcefields.get(self.ff.id)
            if mapping is None:
                self.problems.append(
                    f"{where}: residue definition {definition.id} has no entry for force "
                    f"field {self.ff.id}"
                )
                continue
            ok = True
            family = mapping.residue
            rename = dict(mapping.atoms)
            adjustments = []
            for label, mod_id in system.res_mods[res].items():
                if self._other_ring(res, mod_id, label):
                    ok = False
                    continue
                modification = self.registry.modification(mod_id)
                sites = modification.forcefields.get(self.ff.id, {})
                entry = sites.get(label)
                reason = f"modification {mod_id} at {label}"
                if entry is None or entry.patch is not None:
                    supported = ", ".join(sorted(sites)) or "none"
                    self.problems.append(
                        f"{where}: modification {mod_id} at site {label} has no parameters in "
                        f"force field {self.ff.id} (sites with parameters: {supported})"
                    )
                    ok = False
                    continue
                added = modification.atom_names(label)
                if entry.residue is not None:
                    # the modified residue is another residue of the force field
                    family = entry.residue
                    rename.update(entry.atoms)
                    continue
                template = self.ff.residues.get(str(entry.group).upper())
                if template is None:
                    self.problems.append(
                        f"{where}: residue {entry.group} ({reason}) is not in the files of "
                        f"force field {self.ff.id}"
                    )
                    ok = False
                    continue
                group = {
                    entry.atoms.get(name, name).upper(): remaining.pop(name)
                    for name in added
                    if name in remaining
                }
                for role, theirs in entry.site_atoms.items():
                    ours = getattr(definition.sites[label], role)
                    if ours in remaining:
                        group[theirs.upper()] = remaining.pop(ours)
                who = f"residue {template.name} ({reason})"
                ok = self._unit(res, template, group, who, (res, label)) and ok
                if entry.adjust is not None:
                    adjustments.append((label, entry.adjust, template.name))
            if not ok:
                continue  # the atoms left over would only produce misleading messages
            for unit, unit_atoms in mapping.separate.items():
                present = [name for name in unit_atoms if name in remaining]
                if not present:
                    continue
                template = self.ff.residues.get(unit.upper())
                if template is None:
                    self.problems.append(
                        f"{where}: residue {unit} is not in the files of force field {self.ff.id}"
                    )
                    ok = False
                    continue
                part = {unit_atoms[name].upper(): remaining.pop(name) for name in present}
                ok = self._unit(res, template, part, f"residue {template.name}", (res, unit)) and ok
            core = {rename.get(name, name).upper(): a for name, a in remaining.items()}
            suffix = family.upper()
            if mapping.exact and family == mapping.residue:
                candidates = [t for name, t in self.ff.residues.items() if name == suffix]
                shown = suffix
            else:
                candidates = [
                    t
                    for name, t in self.ff.residues.items()
                    if len(name) == len(suffix) + 1 and name.endswith(suffix)
                ]
                shown = "?" + suffix
            unusable = [t for t in candidates if t.unsupported]
            if unusable:
                self.problems.append(
                    f"{where}: residue {unusable[0].name} uses "
                    f"{', '.join(sorted(set(unusable[0].unsupported)))}, which is not supported"
                )
                continue
            # library files spell some atom names in mixed case (Na+, Cl-)
            spelling = {name.upper(): name for t in candidates for name in t.atoms}
            core = {spelling.get(name, name): a for name, a in core.items()}
            matches = [t for t in candidates if set(t.atoms) == set(core)]
            if not candidates:
                self.problems.append(
                    f"{where}: no residue named {shown} is in the files of force field "
                    f"{self.ff.id}"
                    + (
                        f" (read with water model {self.ff.water_model}; water and ions must "
                        "be those of that model)"
                        if mapping.exact and self.ff.water_model
                        else ""
                    )
                )
                continue
            if len(matches) != 1:
                self.problems.append(
                    f"{where}: {len(matches)} of the {len(candidates)} residues named {shown} "
                    f"of force field {self.ff.id} have exactly the atoms of this residue "
                    f"({', '.join(sorted(core))}); this substitution pattern has no parameters"
                )
                continue
            template = matches[0]
            ok = self._unit(res, template, core, f"residue {template.name}", (res, "")) and ok
            self.residue_names[res] = template.label or template.name
            for label, adjust, group_name in adjustments:
                site = definition.sites[label]
                name = site.oxygen if adjust.atom == "oxygen" else site.carbon
                atom = remaining.get(name)
                if atom is None:
                    self.problems.append(
                        f"{where}: the charge adjustment for {group_name} at {label} names "
                        f"atom {name}, which the structure does not have"
                    )
                    ok = False
                    continue
                self.charges[atom] += adjust.charge
                self.patches.append((f"{group_name} at {label}", (res,)))
            self.usable[res] = ok
            # bonds between the units of one residue
            for a in range(int(starts[res]), int(starts[res + 1])):
                for b in self.neighbors[a]:
                    if a < b < starts[res + 1] and self.unit_of[a] != self.unit_of[b]:
                        self.expected_bonds.add((a, b))

    def modifications(self) -> None:
        """Nothing to do: modifications are units, handled with the residues."""


def _central_impropers(
    neighbors: list[list[int]], types: list[str], forcefield: ForceField
) -> tuple[IntArray, list[tuple[tuple[str, ...], PeriodicImproperParameter]], IntArray]:
    """Impropers of the AMBER family.

    As the AMBER program LEaP does, every atom with exactly three bonds gets
    an improper if the parameter file has one for its atom types, with the
    atom third; an atom without a matching entry gets none, and that is not
    an error. The three neighbours are ordered by atom type, then by index.
    """
    quads: list[tuple[int, int, int, int]] = []
    index: list[int] = []
    store: list[tuple[tuple[str, ...], PeriodicImproperParameter]] = []
    cache: dict[tuple[str, ...], int] = {}
    for center, around in enumerate(neighbors):
        outer = sorted(set(around), key=lambda a: (types[a], a))
        if len(outer) != 3 or not types[center] or any(not types[a] for a in outer):
            continue
        key = (types[center], types[outer[0]], types[outer[1]], types[outer[2]])
        if key not in cache:
            found = forcefield.central_improper(key[0], (key[1], key[2], key[3]))
            if found is None:
                cache[key] = -1
            else:
                cache[key] = len(store)
                store.append(found)
        if cache[key] >= 0:
            quads.append((outer[0], outer[1], center, outer[2]))
            index.append(cache[key])
    return (
        np.array(quads, dtype=np.int64).reshape(-1, 4),
        store,
        np.array(index, dtype=np.int64),
    )


def _terms(neighbors: list[list[int]], bonds: IntArray) -> tuple[IntArray, IntArray]:
    """All angles and proper dihedrals of a bond graph."""
    angles: list[tuple[int, int, int]] = []
    for j, around in enumerate(neighbors):
        ordered = sorted(set(around))
        for x, i in enumerate(ordered):
            for k in ordered[x + 1 :]:
                angles.append((i, j, k))
    dihedrals: list[tuple[int, int, int, int]] = []
    seen: set[tuple[int, int]] = set()
    for j, k in bonds.tolist():
        if j == k or (min(j, k), max(j, k)) in seen:
            continue
        seen.add((min(j, k), max(j, k)))
        for i in sorted(set(neighbors[j])):
            if i == k:
                continue
            for m in sorted(set(neighbors[k])):
                if m == j or m == i:
                    continue
                dihedrals.append((i, j, k, m))
    return (
        np.array(angles, dtype=np.int64).reshape(-1, 3),
        np.array(dihedrals, dtype=np.int64).reshape(-1, 4),
    )


def assign(
    system: System,
    forcefield: ForceField,
    *,
    registry: Registry | None = None,
    allow_incomplete: bool = False,
) -> tuple[System, Topology]:
    """Assign types, charges and parameters.

    Returns a copy of the structure with types and charges filled in, and the
    topology. Raises :class:`IncompleteTopologyError`, whose message lists
    every problem with the atoms involved, unless ``allow_incomplete`` is
    true; an incomplete topology has ``complete == False`` and must not be
    used for a simulation.
    """
    registry = registry or Registry.default()
    kind = _Typing if forcefield.family == "charmm" else _UnitTyping
    typing = kind(system, forcefield, registry)
    typing.residues()
    typing.linkages()
    typing.modifications()
    problems = typing.problems
    labels = _labels(system)
    n = system.n_atoms
    types = typing.types

    untyped = [a for a in range(n) if not types[a] and typing.usable[system.resindex[a]]]
    for res in sorted({int(system.resindex[a]) for a in untyped}):
        atoms = [str(system.names[a]) for a in untyped if system.resindex[a] == res]
        problems.append(
            f"{_where(system, res)}: no atom type for {', '.join(atoms)}; neither the residue "
            "nor a patch of the force field defines these atoms"
        )
    masses = np.zeros(n)
    for a in range(n):
        if not types[a]:
            continue
        atom_type = forcefield.types.get(types[a])
        if atom_type is None:
            problems.append(f"{labels[a]}: atom type {types[a]} has no MASS entry")
            continue
        masses[a] = atom_type.mass
        if atom_type.element is not None and atom_type.element != str(system.elements[a]):
            problems.append(
                f"{labels[a]}: element {system.elements[a]} but atom type {types[a]} "
                f"is for {atom_type.element}"
            )

    # the bonds of the structure against those of the residues and patches
    actual = {(min(i, j), max(i, j)) for i, j in system.bonds.tolist()}
    usable_atom = np.array(typing.usable, dtype=bool)[system.resindex]
    for i, j in sorted(actual - typing.expected_bonds):
        if usable_atom[i] and usable_atom[j]:
            problems.append(
                f"bond {labels[i]} - {labels[j]} is not a bond of the force-field residue "
                "or of any patch applied"
            )
    rigid: list[tuple[int, int]] = []
    rigid_parameters: list[BondParameter] = []
    for i, j in sorted(typing.expected_bonds - actual):
        constraint = forcefield.bond(types[i], types[j]) if types[i] and types[j] else None
        if constraint is not None and (
            constraint.k == 0.0 or set(typing.neighbors[i]) & set(typing.neighbors[j])
        ):
            # the H-H "bond" of rigid water: a distance between two atoms bonded
            # to the same third atom (CHARMM writes it with no force constant).
            # It holds the molecule rigid in the engine and is not a bond here.
            rigid.append((i, j))
            rigid_parameters.append(constraint)
            continue
        problems.append(
            f"the force field expects a bond {labels[i]} - {labels[j]}, which the structure "
            "does not have"
        )

    neighbors = typing.neighbors
    angles, dihedrals = _terms(neighbors, system.bonds)
    impropers = np.array(typing.impropers, dtype=np.int64).reshape(-1, 4)

    missing: dict[tuple[str, tuple[str, ...]], MissingTerm] = {}

    def resolve(kind: str, table: IntArray, lookup, store: list) -> IntArray:  # type: ignore[no-untyped-def,type-arg]
        cache: dict[tuple[str, ...], int] = {}
        out = np.full(len(table), -1, dtype=np.int64)
        for row, atoms in enumerate(table.tolist()):
            key = tuple(types[a] for a in atoms)
            if "" in key:
                continue  # untyped atoms are reported above
            if key not in cache:
                found = lookup(*key)
                if found is None:
                    cache[key] = -1
                else:
                    cache[key] = len(store)
                    store.append((key, found))
            out[row] = cache[key]
            if cache[key] < 0:
                canonical = min(key, key[::-1])
                missing.setdefault(
                    (kind, canonical), MissingTerm(kind, canonical, [])
                ).atoms.append(tuple(atoms))
        return out

    bond_parameters: list[tuple[tuple[str, ...], BondParameter]] = []
    angle_parameters: list[tuple[tuple[str, ...], AngleParameter]] = []
    dihedral_parameters: list[tuple[tuple[str, ...], list[DihedralTerm]]] = []
    improper_parameters: list[
        tuple[tuple[str, ...], ImproperParameter | PeriodicImproperParameter]
    ] = []
    bond_index = resolve("bond", system.bonds, forcefield.bond, bond_parameters)
    angle_index = resolve("angle", angles, forcefield.angle, angle_parameters)
    dihedral_index = resolve("dihedral", dihedrals, forcefield.dihedral, dihedral_parameters)
    if forcefield.family == "charmm":
        improper_index = resolve("improper", impropers, forcefield.improper, improper_parameters)
    else:
        impropers, found_impropers, improper_index = _central_impropers(
            neighbors, types, forcefield
        )
        improper_parameters.extend(found_impropers)

    used = sorted(set(types) - {""})
    nonbonded: dict[str, NonbondedParameter] = {}
    for name in used:
        found = forcefield.nonbonded.get(name)
        if found is None:
            atoms_of_type: list[tuple[int, ...]] = [(a,) for a in range(n) if types[a] == name]
            missing[("nonbonded", (name,))] = MissingTerm("nonbonded", (name,), atoms_of_type)
        else:
            nonbonded[name] = found
    pairs = {
        key: value
        for key, value in forcefield.pairs.items()
        if key[0] in nonbonded and key[1] in nonbonded
    }

    # charges
    charges = typing.charges
    known = np.nan_to_num(charges, nan=0.0)
    residue_charges = np.bincount(system.resindex, weights=known, minlength=system.n_residues)
    if n:
        graph = coo_matrix(
            (np.ones(system.n_bonds), (system.bonds[:, 0], system.bonds[:, 1])), shape=(n, n)
        )
        count, molecule = connected_components(graph, directed=False)
    else:
        count, molecule = 0, np.zeros(0, dtype=np.int32)
    molecule = molecule.astype(np.int64)
    molecule_charges = np.bincount(molecule, weights=known, minlength=count)
    formal_residue = np.array(
        [
            registry.residue(str(system.res_defs[r])).charge
            + sum(registry.modification(m).net_charge for m in system.res_mods[r].values())
            for r in range(system.n_residues)
        ],
        dtype=float,
    )
    formal_molecule = np.zeros(count)
    if n:
        first_atom = np.searchsorted(system.resindex, np.arange(system.n_residues))
        np.add.at(formal_molecule, molecule[first_atom], formal_residue)
    all_typed = not untyped and all(typing.usable)
    if all_typed:
        for m in np.nonzero(np.abs(molecule_charges - formal_molecule) > CHARGE_TOLERANCE)[0]:
            first = int(np.nonzero(molecule == m)[0][0])
            problems.append(
                f"the molecule containing {labels[first]} has charge "
                f"{molecule_charges[m]:+.4f} in the force field, but its formal charge is "
                f"{formal_molecule[m]:+.0f}"
            )

    # a number per force-field residue: the residue itself, or in the AMBER
    # family each of the units it is made of
    tags = getattr(typing, "unit_of", None)
    if tags is None:
        atom_unit = np.asarray(system.resindex, dtype=np.int64).copy()
    else:
        numbers: dict[object, int] = {}
        atom_unit = np.array(
            [
                numbers.setdefault((int(system.resindex[a]), tags[a]), len(numbers))
                for a in range(n)
            ],
            dtype=np.int64,
        )
    topology = Topology(
        forcefield=forcefield.id,
        family=forcefield.family,
        files=list(forcefield.files),
        citations=list(forcefield.citations),
        types=np.array(types, dtype=np.str_),
        charges=charges,
        masses=masses,
        atom_names=np.array(typing.ff_names, dtype=np.str_),
        residue_names=np.array(typing.residue_names, dtype=np.str_),
        atom_residue_names=np.array(typing.unit_names, dtype=np.str_),
        patches=typing.patches,
        bonds=system.bonds.copy(),
        rigid_bonds=np.array(rigid, dtype=np.int64).reshape(-1, 2),
        rigid_bond_parameters=rigid_parameters,
        atom_unit=atom_unit,
        angles=angles,
        dihedrals=dihedrals,
        impropers=impropers,
        bond_index=bond_index,
        angle_index=angle_index,
        dihedral_index=dihedral_index,
        improper_index=improper_index,
        bond_parameters=bond_parameters,
        angle_parameters=angle_parameters,
        dihedral_parameters=dihedral_parameters,
        improper_parameters=improper_parameters,
        nonbonded=nonbonded,
        pairs=pairs,
        residue_charges=residue_charges,
        molecule_of_atom=molecule,
        molecule_charges=molecule_charges,
        net_charge=float(known.sum()),
        formal_charge=int(formal_residue.sum()),
        missing=[missing[key] for key in sorted(missing)],
        problems=problems,
        atom_labels=labels,
    )
    if not topology.complete and not allow_incomplete:
        raise IncompleteTopologyError(topology)
    typed = replace(
        system,
        types=topology.types.copy(),
        charges=charges.copy(),
        provenance={
            **system.provenance,
            "forcefield": {
                "id": forcefield.id,
                "files": [(f.name, f.sha1, f.user_supplied) for f in forcefield.files],
                "complete": topology.complete,
            },
        },
    )
    return typed, topology
