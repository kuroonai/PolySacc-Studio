"""The internal molecule representation.

A :class:`System` stores atoms, residues, chains and bonds as NumPy arrays.
Bonds carry a periodic image so that a chain bonded to itself across the box
(an "infinite" chain) is ordinary data. Coordinates are in angstrom.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field, replace
from typing import Any

import numpy as np
from numpy.typing import NDArray

from polysacc.core.cell import cell_parameters, cell_volume
from polysacc.core.elements import AVOGADRO, atomic_weight

FloatArray = NDArray[np.float64]
IntArray = NDArray[np.int64]


@dataclass(frozen=True)
class Box:
    """A periodic box: lattice vectors as rows, and one periodic flag per axis."""

    matrix: FloatArray
    periodic: tuple[bool, bool, bool] = (True, True, True)

    def __post_init__(self) -> None:
        m = np.array(self.matrix, dtype=float)
        if m.shape != (3, 3):
            raise ValueError("box matrix must be 3x3")
        if abs(np.linalg.det(m)) < 1e-9:
            raise ValueError("box vectors are not linearly independent")
        if abs(m[0, 1]) > 1e-9 or abs(m[0, 2]) > 1e-9 or abs(m[1, 2]) > 1e-9:
            raise ValueError("box must be lower triangular (a along x, b in the xy plane)")
        m[0, 1] = m[0, 2] = m[1, 2] = 0.0  # exactly, not to rounding error
        object.__setattr__(self, "matrix", m)
        object.__setattr__(self, "periodic", tuple(bool(p) for p in self.periodic))

    @property
    def parameters(self) -> tuple[float, float, float, float, float, float]:
        return cell_parameters(self.matrix)

    @property
    def volume(self) -> float:
        return cell_volume(self.matrix)


@dataclass
class System:
    """Atoms, residues, chains, bonds and an optional box."""

    # atoms (length N)
    names: NDArray[np.str_]
    elements: NDArray[np.str_]
    xyz: FloatArray
    resindex: IntArray
    charges: FloatArray  # NaN until a force field is assigned
    types: NDArray[np.str_]  # "" until a force field is assigned
    # residues (length R)
    res_defs: NDArray[np.str_]
    res_names: NDArray[np.str_]
    res_chain: IntArray
    res_seq: IntArray
    res_mods: list[dict[str, str]]
    # chains (length C)
    chain_ids: NDArray[np.str_]
    chain_periodic: NDArray[np.bool_]
    # bonds (length B)
    bonds: IntArray  # (B, 2)
    bond_image: IntArray  # (B, 3): periodic copy of the second atom
    box: Box | None = None
    provenance: dict[str, Any] = field(default_factory=dict)
    # per residue: {donor atom name: linkage id} for the linkages it donates to
    res_links: list[dict[str, str]] = field(default_factory=list)

    def __post_init__(self) -> None:
        if not self.res_links:
            self.res_links = [{} for _ in range(int(self.res_defs.shape[0]))]

    # ------------------------------------------------------------------ sizes
    @property
    def n_atoms(self) -> int:
        return int(self.names.shape[0])

    @property
    def n_residues(self) -> int:
        return int(self.res_defs.shape[0])

    @property
    def n_chains(self) -> int:
        return int(self.chain_ids.shape[0])

    @property
    def n_bonds(self) -> int:
        return int(self.bonds.shape[0])

    # ------------------------------------------------------------- properties
    def mass(self) -> float:
        """Total mass in g/mol."""
        symbols, counts = np.unique(self.elements, return_counts=True)
        return float(sum(atomic_weight(str(s)) * int(c) for s, c in zip(symbols, counts)))

    def density(self) -> float:
        """Density in g/cm^3. Requires a fully periodic box."""
        if self.box is None or not all(self.box.periodic):
            raise ValueError("density needs a box that is periodic in all three directions")
        return self.mass() / AVOGADRO / (self.box.volume * 1e-24)

    def formula(self) -> dict[str, int]:
        """Element counts."""
        symbols, counts = np.unique(self.elements, return_counts=True)
        return {str(s): int(c) for s, c in zip(symbols, counts)}

    def bond_vectors(self) -> FloatArray:
        """Vector from the first to the second atom of each bond, images applied."""
        delta = self.xyz[self.bonds[:, 1]] - self.xyz[self.bonds[:, 0]]
        if self.box is not None:
            delta = delta + self.bond_image @ self.box.matrix
        return np.asarray(delta, dtype=float)

    def bond_lengths(self) -> FloatArray:
        return np.asarray(np.linalg.norm(self.bond_vectors(), axis=1), dtype=float)

    def neighbors(self) -> list[list[int]]:
        """Bonded neighbours of every atom."""
        out: list[list[int]] = [[] for _ in range(self.n_atoms)]
        for i, j in self.bonds:
            out[int(i)].append(int(j))
            out[int(j)].append(int(i))
        return out

    # ---------------------------------------------------------------- editing
    def reordered(self, order: NDArray[np.int64]) -> System:
        """Return a copy with the atoms in the given order.

        ``order`` lists the present atom indices in their new sequence. It
        must keep the atoms of each residue together and the residues in
        their sequence; bonds keep their order and follow the atoms.
        """
        order = np.asarray(order, dtype=np.int64)
        if not np.array_equal(np.sort(order), np.arange(self.n_atoms)):
            raise ValueError("order must be a permutation of the atom indices")
        if not np.array_equal(self.resindex[order], self.resindex):
            raise ValueError("reordering must keep every atom in its residue's place")
        new_index = np.empty(self.n_atoms, dtype=np.int64)
        new_index[order] = np.arange(self.n_atoms)
        return replace(
            self,
            names=self.names[order],
            elements=self.elements[order],
            xyz=self.xyz[order].copy(),
            charges=self.charges[order].copy(),
            types=self.types[order],
            bonds=new_index[self.bonds] if self.n_bonds else self.bonds.copy(),
            bond_image=self.bond_image.copy(),
        )

    def select(self, mask: NDArray[np.bool_]) -> System:
        """Return a new system with only the atoms where ``mask`` is true.

        Bonds to removed atoms are dropped. Residues and chains left without
        atoms are removed and the indices are renumbered.
        """
        mask = np.asarray(mask, dtype=bool)
        if mask.shape != (self.n_atoms,):
            raise ValueError("mask length must equal the number of atoms")
        atom_map = np.full(self.n_atoms, -1, dtype=np.int64)
        atom_map[mask] = np.arange(int(mask.sum()))

        keep_res = np.zeros(self.n_residues, dtype=bool)
        keep_res[self.resindex[mask]] = True
        res_map = np.full(self.n_residues, -1, dtype=np.int64)
        res_map[keep_res] = np.arange(int(keep_res.sum()))

        keep_chain = np.zeros(self.n_chains, dtype=bool)
        keep_chain[self.res_chain[keep_res]] = True
        chain_map = np.full(self.n_chains, -1, dtype=np.int64)
        chain_map[keep_chain] = np.arange(int(keep_chain.sum()))

        if self.n_bonds:
            keep_bond = mask[self.bonds[:, 0]] & mask[self.bonds[:, 1]]
            bonds = atom_map[self.bonds[keep_bond]]
            bond_image = self.bond_image[keep_bond]
        else:
            bonds, bond_image = self.bonds.copy(), self.bond_image.copy()

        return System(
            names=self.names[mask],
            elements=self.elements[mask],
            xyz=self.xyz[mask].copy(),
            resindex=res_map[self.resindex[mask]],
            charges=self.charges[mask].copy(),
            types=self.types[mask],
            res_defs=self.res_defs[keep_res],
            res_names=self.res_names[keep_res],
            res_chain=chain_map[self.res_chain[keep_res]],
            res_seq=self.res_seq[keep_res].copy(),
            res_mods=[dict(m) for m, k in zip(self.res_mods, keep_res) if k],
            res_links=[dict(m) for m, k in zip(self.res_links, keep_res) if k],
            chain_ids=self.chain_ids[keep_chain],
            chain_periodic=self.chain_periodic[keep_chain].copy(),
            bonds=bonds,
            bond_image=bond_image,
            box=self.box,
            provenance=dict(self.provenance),
        )

    def edited(
        self,
        remove: NDArray[np.bool_],
        add_names: list[str],
        add_elements: list[str],
        add_xyz: list[FloatArray],
        add_residue: list[int],
        add_bonds: list[tuple[int, int]],
        mods: dict[int, dict[str, str]],
    ) -> System:
        """Return a copy with atoms removed and added inside existing residues.

        New atoms are appended to the end of their residue. In ``add_bonds``
        an index ``i >= 0`` is an existing atom and ``-(k + 1)`` is the k-th
        new atom. ``mods`` maps residue index to ``{site: modification id}``
        entries recorded on that residue.
        """
        n, extra = self.n_atoms, len(add_names)
        keep = ~np.asarray(remove, dtype=bool)
        resindex = np.concatenate([self.resindex[keep], np.array(add_residue, dtype=np.int64)])
        is_new = np.concatenate(
            [np.zeros(int(keep.sum()), dtype=np.int64), np.ones(extra, np.int64)]
        )
        sequence = np.arange(resindex.shape[0])
        order = np.lexsort((sequence, is_new, resindex))
        old_index = np.concatenate([np.nonzero(keep)[0], n + np.arange(extra)])[order]
        position = np.full(n + extra, -1, dtype=np.int64)
        position[old_index] = np.arange(order.shape[0])

        def merged(old: NDArray[Any], new: list[Any], dtype: Any) -> NDArray[Any]:
            width = max([len(str(x)) for x in new] + [1])
            if np.issubdtype(old.dtype, np.str_):
                dtype = f"<U{max(old.dtype.itemsize // 4, width)}"
            return np.concatenate([old[keep].astype(dtype), np.array(new, dtype=dtype)])[order]

        xyz_new = np.array(add_xyz, dtype=float).reshape(extra, 3)
        bonds = self.bonds
        image = self.bond_image
        if self.n_bonds:
            alive = keep[bonds[:, 0]] & keep[bonds[:, 1]]
            bonds, image = bonds[alive], image[alive]
        fresh = np.array(
            [[i if i >= 0 else n + (-i - 1) for i in pair] for pair in add_bonds], dtype=np.int64
        ).reshape(len(add_bonds), 2)
        all_bonds = position[np.vstack([bonds, fresh])]
        if all_bonds.size and int(np.min(all_bonds)) < 0:
            raise ValueError("a new bond refers to an atom that is being removed")
        res_mods = [dict(m) for m in self.res_mods]
        for res, entries in mods.items():
            res_mods[res].update(entries)
        system = System(
            names=merged(self.names, add_names, np.str_),
            elements=merged(self.elements, add_elements, np.str_),
            xyz=np.vstack([self.xyz[keep], xyz_new])[order],
            resindex=resindex[order],
            charges=np.concatenate([self.charges[keep], np.full(extra, np.nan)])[order],
            types=merged(self.types, [""] * extra, np.str_),
            res_defs=self.res_defs.copy(),
            res_names=self.res_names.copy(),
            res_chain=self.res_chain.copy(),
            res_seq=self.res_seq.copy(),
            res_mods=res_mods,
            res_links=[dict(m) for m in self.res_links],
            chain_ids=self.chain_ids.copy(),
            chain_periodic=self.chain_periodic.copy(),
            bonds=all_bonds,
            bond_image=np.vstack([image, np.zeros((len(add_bonds), 3), dtype=np.int64)]),
            box=self.box,
            provenance=dict(self.provenance),
        )
        system.validate()
        return system

    def with_single_atom_residues(
        self, definition: str, resname: str, atom: str, element: str, xyz: FloatArray, chain_id: str
    ) -> System:
        """Return a copy with one new chain of single-atom residues (ions)."""
        xyz = np.asarray(xyz, dtype=float).reshape(-1, 3)
        count = xyz.shape[0]
        if count == 0:
            return self

        def grown(old: NDArray[Any], value: str, repeat: int) -> NDArray[Any]:
            width = max(old.dtype.itemsize // 4, len(value), 1)
            return np.concatenate([old.astype(f"<U{width}"), np.full(repeat, value, f"<U{width}")])

        system = System(
            names=grown(self.names, atom, count),
            elements=grown(self.elements, element, count),
            xyz=np.vstack([self.xyz, xyz]),
            resindex=np.concatenate([self.resindex, self.n_residues + np.arange(count)]),
            charges=np.concatenate([self.charges, np.full(count, np.nan)]),
            types=grown(self.types, "", count),
            res_defs=grown(self.res_defs, definition, count),
            res_names=grown(self.res_names, resname, count),
            res_chain=np.concatenate([self.res_chain, np.full(count, self.n_chains)]),
            res_seq=np.concatenate([self.res_seq, 1 + np.arange(count)]),
            res_mods=[dict(m) for m in self.res_mods] + [{} for _ in range(count)],
            res_links=[dict(m) for m in self.res_links] + [{} for _ in range(count)],
            chain_ids=grown(self.chain_ids, chain_id, 1),
            chain_periodic=np.concatenate([self.chain_periodic, [False]]),
            bonds=self.bonds.copy(),
            bond_image=self.bond_image.copy(),
            box=self.box,
            provenance=dict(self.provenance),
        )
        system.validate()
        return system

    def with_molecules(
        self,
        definition: str,
        resname: str,
        names: Sequence[str],
        elements: Sequence[str],
        xyz: FloatArray,
        bonds: Sequence[tuple[int, int]],
        chain_id: str,
    ) -> System:
        """Return a copy with one new chain of identical small molecules.

        Each molecule is one residue. ``xyz`` has shape (molecules, atoms, 3);
        ``bonds`` are pairs of atom positions within a molecule.
        """
        xyz = np.asarray(xyz, dtype=float).reshape(-1, len(names), 3)
        count, size = xyz.shape[0], len(names)
        if count == 0:
            return self

        def grown(old: NDArray[Any], values: Sequence[str]) -> NDArray[Any]:
            width = max(old.dtype.itemsize // 4, max(len(v) for v in values), 1)
            return np.concatenate([old.astype(f"<U{width}"), np.array(values, dtype=f"<U{width}")])

        first = self.n_atoms + size * np.arange(count)
        pairs = np.array(bonds, dtype=np.int64).reshape(-1, 2)
        new_bonds = (first[:, None, None] + pairs[None, :, :]).reshape(-1, 2)
        system = System(
            names=grown(self.names, list(names) * count),
            elements=grown(self.elements, list(elements) * count),
            xyz=np.vstack([self.xyz, xyz.reshape(-1, 3)]),
            resindex=np.concatenate(
                [self.resindex, self.n_residues + np.repeat(np.arange(count), size)]
            ),
            charges=np.concatenate([self.charges, np.full(count * size, np.nan)]),
            types=grown(self.types, [""] * (count * size)),
            res_defs=grown(self.res_defs, [definition] * count),
            res_names=grown(self.res_names, [resname] * count),
            res_chain=np.concatenate([self.res_chain, np.full(count, self.n_chains)]),
            res_seq=np.concatenate([self.res_seq, 1 + np.arange(count)]),
            res_mods=[dict(m) for m in self.res_mods] + [{} for _ in range(count)],
            res_links=[dict(m) for m in self.res_links] + [{} for _ in range(count)],
            chain_ids=grown(self.chain_ids, [chain_id]),
            chain_periodic=np.concatenate([self.chain_periodic, [False]]),
            bonds=np.vstack([self.bonds.reshape(-1, 2), new_bonds]),
            bond_image=np.vstack(
                [self.bond_image.reshape(-1, 3), np.zeros((len(new_bonds), 3), dtype=np.int64)]
            ),
            box=self.box,
            provenance=dict(self.provenance),
        )
        system.validate()
        return system

    # ------------------------------------------------------------- validation
    def validate(self) -> None:
        """Check internal consistency. Raises ``ValueError`` on the first problem."""
        n, r, c = self.n_atoms, self.n_residues, self.n_chains
        for label, arr in (
            ("elements", self.elements),
            ("resindex", self.resindex),
            ("charges", self.charges),
            ("types", self.types),
        ):
            if arr.shape[0] != n:
                raise ValueError(f"atom array {label!r} has the wrong length")
        if self.xyz.shape != (n, 3):
            raise ValueError("xyz must have shape (n_atoms, 3)")
        if not np.all(np.isfinite(self.xyz)):
            raise ValueError("coordinates contain NaN or infinity")
        for label, arr in (
            ("res_names", self.res_names),
            ("res_chain", self.res_chain),
            ("res_seq", self.res_seq),
        ):
            if arr.shape[0] != r:
                raise ValueError(f"residue array {label!r} has the wrong length")
        if len(self.res_mods) != r:
            raise ValueError("res_mods has the wrong length")
        if len(self.res_links) != r:
            raise ValueError("res_links has the wrong length")
        if self.chain_periodic.shape[0] != c:
            raise ValueError("chain_periodic has the wrong length")
        if n and (int(np.min(self.resindex)) < 0 or int(np.max(self.resindex)) >= r):
            raise ValueError("resindex refers to a residue that does not exist")
        if n and np.any(np.diff(self.resindex) < 0):
            raise ValueError("atoms of one residue must be contiguous and in residue order")
        if r and (int(np.min(self.res_chain)) < 0 or int(np.max(self.res_chain)) >= c):
            raise ValueError("res_chain refers to a chain that does not exist")
        if self.bonds.shape != (self.n_bonds, 2) or self.bond_image.shape != (self.n_bonds, 3):
            raise ValueError("bond arrays have the wrong shape")
        if self.n_bonds:
            if int(np.min(self.bonds)) < 0 or int(np.max(self.bonds)) >= n:
                raise ValueError("a bond refers to an atom that does not exist")
            if np.any(self.bonds[:, 0] == self.bonds[:, 1]) and not np.any(self.bond_image):
                raise ValueError("an atom is bonded to itself")
            if np.any(self.bond_image) and self.box is None:
                raise ValueError("bonds cross a periodic boundary but the system has no box")
            pairs = np.sort(self.bonds, axis=1)
            keyed = np.hstack([pairs, self.bond_image])
            if np.unique(keyed, axis=0).shape[0] != self.n_bonds:
                raise ValueError("duplicate bonds")
        if n:
            # one pass for all residues: a (residue, name) pair may occur once
            _, code = np.unique(self.names, return_inverse=True)
            width = int(np.max(code)) + 1
            key = self.resindex.astype(np.int64) * width + code
            ordered = np.sort(key)
            twice = np.nonzero(ordered[1:] == ordered[:-1])[0]
            if len(twice):
                res = int(ordered[twice[0]] // width)
                raise ValueError(f"duplicate atom names in residue index {res}")


def combine(parts: Sequence[System], labels: Sequence[str], box: Box | None = None) -> System:
    """Return one system made of ``parts``, in their order, in ``box``.

    Nothing is moved: the coordinates are those of the parts. Atoms,
    residues, chains and bonds keep their order within a part. The record
    ``provenance["components"]`` says which atoms, residues and chains came
    from which part (half-open ranges, with the label of the part), and
    ``provenance["parts"]`` keeps the record of the first part of each label.
    """
    if len(parts) != len(labels):
        raise ValueError("one label is needed for each part")
    if not parts:
        raise ValueError("there is nothing to combine")

    def joined(arrays: list[NDArray[Any]]) -> NDArray[Any]:
        width = max(max(a.dtype.itemsize // 4, 1) for a in arrays)
        return np.concatenate([a.astype(f"<U{width}") for a in arrays])

    atoms = np.cumsum([0] + [part.n_atoms for part in parts])
    residues = np.cumsum([0] + [part.n_residues for part in parts])
    chains = np.cumsum([0] + [part.n_chains for part in parts])
    record: list[dict[str, Any]] = []
    kept: dict[str, dict[str, Any]] = {}
    for index, (part, label) in enumerate(zip(parts, labels)):
        record.append(
            {
                "name": label,
                "atoms": [int(atoms[index]), int(atoms[index + 1])],
                "residues": [int(residues[index]), int(residues[index + 1])],
                "chains": [int(chains[index]), int(chains[index + 1])],
            }
        )
        kept.setdefault(label, dict(part.provenance))
    system = System(
        names=joined([part.names for part in parts]),
        elements=joined([part.elements for part in parts]),
        xyz=np.vstack([np.asarray(part.xyz, dtype=float).reshape(-1, 3) for part in parts]),
        resindex=np.concatenate([part.resindex + residues[i] for i, part in enumerate(parts)]),
        charges=np.concatenate([part.charges for part in parts]),
        types=joined([part.types for part in parts]),
        res_defs=joined([part.res_defs for part in parts]),
        res_names=joined([part.res_names for part in parts]),
        res_chain=np.concatenate([part.res_chain + chains[i] for i, part in enumerate(parts)]),
        res_seq=np.concatenate([part.res_seq for part in parts]),
        res_mods=[dict(m) for part in parts for m in part.res_mods],
        res_links=[dict(m) for part in parts for m in part.res_links],
        chain_ids=joined([part.chain_ids for part in parts]),
        chain_periodic=np.concatenate([part.chain_periodic for part in parts]),
        bonds=np.vstack([part.bonds.reshape(-1, 2) + atoms[i] for i, part in enumerate(parts)]),
        bond_image=np.vstack([part.bond_image.reshape(-1, 3) for part in parts]),
        box=box,
        provenance={"components": record, "parts": kept},
    )
    system.validate()
    return system


class SystemBuilder:
    """Accumulates atoms, residues, chains and bonds, then makes a System."""

    def __init__(self) -> None:
        self._names: list[str] = []
        self._elements: list[str] = []
        self._xyz: list[tuple[float, float, float]] = []
        self._resindex: list[int] = []
        self._res_defs: list[str] = []
        self._res_names: list[str] = []
        self._res_chain: list[int] = []
        self._res_seq: list[int] = []
        self._res_mods: list[dict[str, str]] = []
        self._res_links: list[dict[str, str]] = []
        self._chain_ids: list[str] = []
        self._chain_periodic: list[bool] = []
        self._bonds: list[tuple[int, int]] = []
        self._bond_image: list[tuple[int, int, int]] = []

    @property
    def n_atoms(self) -> int:
        return len(self._names)

    def add_chain(self, chain_id: str, periodic: bool = False) -> int:
        self._chain_ids.append(chain_id)
        self._chain_periodic.append(periodic)
        return len(self._chain_ids) - 1

    def add_residue(self, definition: str, name: str, chain: int, seq: int) -> int:
        if not 0 <= chain < len(self._chain_ids):
            raise ValueError("residue added to a chain that does not exist")
        self._res_defs.append(definition)
        self._res_names.append(name)
        self._res_chain.append(chain)
        self._res_seq.append(seq)
        self._res_mods.append({})
        self._res_links.append({})
        return len(self._res_defs) - 1

    def add_atom(self, name: str, element: str, xyz: Any, residue: int) -> int:
        if residue != len(self._res_defs) - 1:
            raise ValueError("atoms must be added to the most recently added residue")
        x, y, z = (float(v) for v in xyz)
        self._names.append(name)
        self._elements.append(element)
        self._xyz.append((x, y, z))
        self._resindex.append(residue)
        return len(self._names) - 1

    def add_bond(
        self,
        i: int,
        j: int,
        image: tuple[int, int, int] = (0, 0, 0),
        linkage: str | None = None,
    ) -> None:
        """Add a bond. ``linkage`` names the linkage that atom ``i`` donates to."""
        self._bonds.append((i, j))
        self._bond_image.append(image)
        if linkage is not None:
            self._res_links[self._resindex[i]][self._names[i]] = linkage

    def build(self, box: Box | None = None, provenance: dict[str, Any] | None = None) -> System:
        n = len(self._names)
        system = System(
            names=np.array(self._names, dtype=np.str_),
            elements=np.array(self._elements, dtype=np.str_),
            xyz=np.array(self._xyz, dtype=float).reshape(n, 3),
            resindex=np.array(self._resindex, dtype=np.int64),
            charges=np.full(n, np.nan),
            types=np.full(n, "", dtype="<U8"),
            res_defs=np.array(self._res_defs, dtype=np.str_),
            res_names=np.array(self._res_names, dtype=np.str_),
            res_chain=np.array(self._res_chain, dtype=np.int64),
            res_seq=np.array(self._res_seq, dtype=np.int64),
            res_mods=self._res_mods,
            res_links=self._res_links,
            chain_ids=np.array(self._chain_ids, dtype=np.str_),
            chain_periodic=np.array(self._chain_periodic, dtype=bool),
            bonds=np.array(self._bonds, dtype=np.int64).reshape(len(self._bonds), 2),
            bond_image=np.array(self._bond_image, dtype=np.int64).reshape(len(self._bonds), 3),
            box=box,
            provenance=provenance or {},
        )
        system.validate()
        return system
