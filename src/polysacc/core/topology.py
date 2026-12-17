"""A structure's force-field terms and parameters: the result of assignment
and the input of every exporter.

Units are those of the CHARMM and AMBER files: kcal/mol, angstrom, degrees.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np
from numpy.typing import NDArray

IntArray = NDArray[np.int64]


@dataclass(frozen=True)
class SourceFile:
    """One file a force field was read from."""

    name: str
    sha1: str
    user_supplied: bool = False


@dataclass(frozen=True)
class BondParameter:
    k: float  # kcal/mol/A^2, V = k (b - b0)^2
    b0: float


@dataclass(frozen=True)
class AngleParameter:
    k: float  # kcal/mol/rad^2, V = k (theta - theta0)^2
    theta0: float
    k_ub: float = 0.0  # Urey-Bradley, kcal/mol/A^2
    s0: float = 0.0


@dataclass(frozen=True)
class DihedralTerm:
    k: float  # kcal/mol, V = k (1 + cos(n phi - delta))
    n: int
    delta: float
    # 1-4 scaling divisors this dihedral asks for (AMBER SCEE, SCNB); None
    # where the file gives none and the default of the engine applies
    scee: float | None = None
    scnb: float | None = None


@dataclass(frozen=True)
class ImproperParameter:
    k: float  # kcal/mol/rad^2, V = k (psi - psi0)^2
    psi0: float


@dataclass(frozen=True)
class PeriodicImproperParameter:
    """AMBER improper: V = k (1 + cos(n phi - delta)), third atom central."""

    k: float
    n: int
    delta: float


@dataclass(frozen=True)
class NonbondedParameter:
    """Lennard-Jones: well depth (stored negative, as CHARMM writes it) and Rmin/2."""

    epsilon: float
    rmin_half: float
    epsilon_14: float | None = None
    rmin_half_14: float | None = None


@dataclass(frozen=True)
class PairParameter:
    """NBFIX: pair-specific well depth and Rmin (not halved)."""

    epsilon: float
    rmin: float
    epsilon_14: float | None = None
    rmin_14: float | None = None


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
    family: str  # charmm or amber: decides the functional forms and conventions
    files: list[SourceFile]
    citations: list[str]
    types: NDArray[np.str_]
    charges: NDArray[np.float64]
    masses: NDArray[np.float64]
    atom_names: NDArray[np.str_]  # names in the force field
    residue_names: NDArray[np.str_]  # per residue, names in the force field
    # per atom, the force-field residue it belongs to; in the AMBER family a
    # group added by a modification is a residue of its own
    atom_residue_names: NDArray[np.str_]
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
    improper_parameters: list[tuple[tuple[str, ...], ImproperParameter | PeriodicImproperParameter]]
    nonbonded: dict[str, NonbondedParameter]
    pairs: dict[tuple[str, str], PairParameter]
    residue_charges: NDArray[np.float64]
    molecule_of_atom: IntArray
    molecule_charges: NDArray[np.float64]
    net_charge: float
    formal_charge: int
    missing: list[MissingTerm] = field(default_factory=list)
    problems: list[str] = field(default_factory=list)
    # distances that the force-field residue lists as bonds but that are not
    # bonds of the structure: the H-H "bond" of rigid water. Engines use them
    # to hold the molecule rigid; they are not among ``bonds``.
    rigid_bonds: IntArray = field(default_factory=lambda: np.zeros((0, 2), dtype=np.int64))
    rigid_bond_parameters: list[BondParameter] = field(default_factory=list)
    # per atom, a number for the force-field residue it belongs to. It tells
    # apart two groups of the same name on one residue (two sulfates).
    atom_unit: IntArray = field(default_factory=lambda: np.zeros(0, dtype=np.int64))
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

    def reordered(self, order: IntArray) -> Topology:
        """The same topology for the atoms taken in the given order
        (see :meth:`polysacc.core.system.System.reordered`)."""
        order = np.asarray(order, dtype=np.int64)
        new_index = np.empty(len(order), dtype=np.int64)
        new_index[order] = np.arange(len(order))

        def moved(table: IntArray) -> IntArray:
            return new_index[table] if len(table) else table.copy()

        return replace(
            self,
            types=self.types[order],
            charges=self.charges[order],
            masses=self.masses[order],
            atom_names=self.atom_names[order],
            atom_residue_names=self.atom_residue_names[order],
            atom_unit=self.atom_unit[order] if len(self.atom_unit) else self.atom_unit,
            bonds=moved(self.bonds),
            rigid_bonds=moved(self.rigid_bonds),
            angles=moved(self.angles),
            dihedrals=moved(self.dihedrals),
            impropers=moved(self.impropers),
            molecule_of_atom=self.molecule_of_atom[order],
            missing=[
                MissingTerm(m.kind, m.types, [tuple(new_index[list(a)].tolist()) for a in m.atoms])
                for m in self.missing
            ],
            atom_labels=[self.atom_labels[i] for i in order.tolist()] if self.atom_labels else [],
        )
