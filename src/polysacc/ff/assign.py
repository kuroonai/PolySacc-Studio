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

from dataclasses import dataclass, field, replace

import numpy as np
from numpy.typing import NDArray
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from polysacc.core.system import System
from polysacc.defs.loader import Registry
from polysacc.ff.model import (
    AngleParameter,
    BondParameter,
    DihedralTerm,
    ForceField,
    ImproperParameter,
    NonbondedParameter,
    PairParameter,
    SourceFile,
    Template,
)

IntArray = NDArray[np.int64]
CHARGE_TOLERANCE = 1e-6


@dataclass
class MissingTerm:
    """A term with no parameters: its kind, its atom types and every instance."""

    kind: str
    types: tuple[str, ...]
    atoms: list[tuple[int, ...]]


@dataclass
class Topology:
    """A structure with its force-field terms and parameters."""

    forcefield: str
    files: list[SourceFile]
    citations: list[str]
    types: NDArray[np.str_]
    charges: NDArray[np.float64]
    masses: NDArray[np.float64]
    atom_names: NDArray[np.str_]  # names in the force field
    residue_names: NDArray[np.str_]  # per residue, names in the force field
    patches: list[tuple[str, tuple[int, ...]]]  # patch name, residue indices in patch order
    bonds: IntArray
    angles: IntArray
    dihedrals: IntArray
    impropers: IntArray
    bond_index: IntArray  # into bond_parameters, -1 where missing
    angle_index: IntArray
    dihedral_index: IntArray
    improper_index: IntArray
    bond_parameters: list[tuple[tuple[str, ...], BondParameter]]
    angle_parameters: list[tuple[tuple[str, ...], AngleParameter]]
    dihedral_parameters: list[tuple[tuple[str, ...], list[DihedralTerm]]]
    improper_parameters: list[tuple[tuple[str, ...], ImproperParameter]]
    nonbonded: dict[str, NonbondedParameter]
    pairs: dict[tuple[str, str], PairParameter]
    residue_charges: NDArray[np.float64]
    molecule_of_atom: IntArray
    molecule_charges: NDArray[np.float64]
    net_charge: float
    formal_charge: int
    missing: list[MissingTerm] = field(default_factory=list)
    problems: list[str] = field(default_factory=list)
    atom_labels: list[str] = field(default_factory=list, repr=False)

    @property
    def complete(self) -> bool:
        return not self.missing and not self.problems

    def report(self, examples: int = 5) -> str:
        """Plain-text account: sources, counts, charges and anything missing."""
        user = [f.name for f in self.files if f.user_supplied]
        lines = [
            f"force field: {self.forcefield}",
            "files: " + ", ".join(f"{f.name} (SHA-1 {f.sha1[:12]})" for f in self.files),
        ]
        if user:
            lines.append("USER-SUPPLIED parameter files: " + ", ".join(user))
        lines += [
            f"atoms {len(self.types)}, bonds {len(self.bonds)}, angles {len(self.angles)}, "
            f"dihedrals {len(self.dihedrals)}, impropers {len(self.impropers)}",
            f"atom types used: {len(set(self.types.tolist()) - {''})}",
            f"net charge {round(self.net_charge, 4) + 0.0:+.4f} "
            f"(formal charge {self.formal_charge:+d}), "
            f"molecules {len(self.molecule_charges)}",
        ]
        if self.complete:
            lines.append("complete: every atom has a type and every term has parameters")
            return "\n".join(lines)
        lines.append(
            f"INCOMPLETE: {len(self.problems)} problems, "
            f"{len(self.missing)} kinds of terms without parameters"
        )
        lines += [f"  problem: {p}" for p in self.problems]
        for term in self.missing:
            lines.append(
                f"  no {term.kind} parameters for {'-'.join(term.types)} "
                f"({len(term.atoms)} occurrences), for example:"
            )
            for atoms in term.atoms[:examples]:
                lines.append("    " + "  ".join(self.atom_labels[a] for a in atoms))
        return "\n".join(lines)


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
                acceptor = int(resindex[acceptor_atom])
                order = (acceptor, res) if mapping.first == "acceptor" else (res, acceptor)
                self.patch(mapping.patch, {"1": order[0], "2": order[1]}, f"linkage {link_id}")
        for i, j in system.bonds.tolist():
            if resindex[i] != resindex[j] and (min(i, j), max(i, j)) not in handled:
                self.problems.append(
                    f"bond between {names[i]} in {_where(system, int(resindex[i]))} and "
                    f"{names[j]} in {_where(system, int(resindex[j]))} is not a recorded linkage"
                )

    def modifications(self) -> None:
        system = self.system
        for res in range(system.n_residues):
            for label, mod_id in system.res_mods[res].items():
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
                if entry.atoms:
                    for ours, theirs in entry.atoms.items():
                        if ours.upper() in self.index[res]:
                            atom = self.index[res].pop(ours.upper())
                            self.index[res][theirs.upper()] = atom
                            self.ff_names[atom] = theirs.upper()
                self.patch(entry.patch, {"": res}, f"modification {mod_id} at {label}")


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
    typing = _Typing(system, forcefield, registry)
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
    for i, j in sorted(typing.expected_bonds - actual):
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
    improper_parameters: list[tuple[tuple[str, ...], ImproperParameter]] = []
    bond_index = resolve("bond", system.bonds, forcefield.bond, bond_parameters)
    angle_index = resolve("angle", angles, forcefield.angle, angle_parameters)
    dihedral_index = resolve("dihedral", dihedrals, forcefield.dihedral, dihedral_parameters)
    improper_index = resolve("improper", impropers, forcefield.improper, improper_parameters)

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

    topology = Topology(
        forcefield=forcefield.id,
        files=list(forcefield.files),
        citations=list(forcefield.citations),
        types=np.array(types, dtype=np.str_),
        charges=charges,
        masses=masses,
        atom_names=np.array(typing.ff_names, dtype=np.str_),
        residue_names=np.array(typing.residue_names, dtype=np.str_),
        patches=typing.patches,
        bonds=system.bonds.copy(),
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
