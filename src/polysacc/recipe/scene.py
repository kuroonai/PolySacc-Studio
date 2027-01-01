"""A built structure as plain arrays, for a viewer: what to draw, and the
questions a viewer asks about a picked atom (what is it, which site, which
crystal face, how far apart)."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np
from numpy.typing import NDArray

from polysacc.chem import face_normal, polymer_residues
from polysacc.core.geometry import angle, dihedral
from polysacc.core.system import System
from polysacc.defs import Registry
from polysacc.recipe.model import CrystalSpec, Recipe

Hkl = tuple[int, int, int]
KINDS = ("polymer", "ion", "solvent")


@dataclass
class Scene:
    """Arrays over atoms (N), residues (R) and bonds (B) of one structure."""

    xyz: NDArray[np.float64]
    elements: NDArray[np.str_]
    names: NDArray[np.str_]
    resindex: NDArray[np.int64]
    types: NDArray[np.str_]  # "" when no force field was assigned
    charges: NDArray[np.float64]  # NaN when no force field was assigned
    group: NDArray[np.str_]  # the modification an atom was added by, or ""
    site: NDArray[np.str_]  # the position (such as O6) an atom belongs to, or ""
    res_names: NDArray[np.str_]
    res_seq: NDArray[np.int64]
    res_chain: NDArray[np.int64]
    res_kind: NDArray[np.str_]  # polymer, ion or solvent
    res_mods: list[dict[str, str]]  # per residue: position -> modification
    chain_ids: NDArray[np.str_]
    bonds: NDArray[np.int64]  # (B, 2); bonds to a periodic image are left out
    box: NDArray[np.float64] | None  # rows are the box vectors
    # outward normals of the crystal faces that bound the structure
    faces: dict[Hkl, NDArray[np.float64]] = field(default_factory=dict)
    # what the crystal definition says about a face, where it says anything
    face_notes: dict[Hkl, str] = field(default_factory=dict)
    # for a system of components: the component of each atom (-1 for solvent
    # and the ions added to it) and the names the numbers stand for
    component: NDArray[np.int64] = field(default_factory=lambda: np.zeros(0, dtype=np.int64))
    component_names: list[str] = field(default_factory=list)
    # bonds to a periodic image: the two atoms, and the box vectors (counts)
    # by which the second atom is shifted
    image_bonds: NDArray[np.int64] = field(default_factory=lambda: np.zeros((0, 2), dtype=np.int64))
    image_shifts: NDArray[np.int64] = field(
        default_factory=lambda: np.zeros((0, 3), dtype=np.int64)
    )
    # the modifications that carry a net charge
    charged: frozenset[str] = frozenset()
    # accessible fraction of each atom (1 fully exposed); filled where a figure asks
    exposed: NDArray[np.float64] | None = None

    @property
    def n_atoms(self) -> int:
        return len(self.xyz)

    def atom_kind(self) -> NDArray[np.str_]:
        kinds: NDArray[np.str_] = self.res_kind[self.resindex]
        return kinds

    def atom_info(self, atom: int) -> dict[str, Any]:
        """Everything known about one atom, as plain values."""
        res = int(self.resindex[atom])
        chain = int(self.res_chain[res])
        charge = float(self.charges[atom])
        return {
            "index": atom,
            "name": str(self.names[atom]),
            "element": str(self.elements[atom]),
            "xyz": tuple(round(float(v), 3) for v in self.xyz[atom]),
            "type": str(self.types[atom]) or None,
            "charge": None if np.isnan(charge) else round(charge, 4),
            "residue_name": str(self.res_names[res]),
            "residue_number": int(self.res_seq[res]),
            "residue_kind": str(self.res_kind[res]),
            "residue_atoms": int(np.count_nonzero(self.resindex == res)),
            "residue_charge": self._residue_charge(res),
            "modifications": dict(self.res_mods[res]),
            "chain": str(self.chain_ids[chain]),
            "chain_index": chain,
            "position": str(self.site[atom]) or None,
            "group": str(self.group[atom]) or None,
            "bonded_to": [str(self.names[other]) for other in self.neighbors(atom)],
        }

    def _residue_charge(self, res: int) -> float | None:
        charges = self.charges[self.resindex == res]
        return None if np.isnan(charges).any() else round(float(charges.sum()), 4)

    def neighbors(self, atom: int) -> list[int]:
        first, second = self.bonds[:, 0], self.bonds[:, 1]
        return [int(a) for a in second[first == atom]] + [int(a) for a in first[second == atom]]

    def site_of(self, atom: int) -> tuple[int, int, str] | None:
        """(chain index, residue number, position) of the site an atom belongs
        to, the form an exact site has in a recipe; ``None`` for other atoms."""
        if not self.site[atom]:
            return None
        res = int(self.resindex[atom])
        return int(self.res_chain[res]), int(self.res_seq[res]), str(self.site[atom])

    def atoms_of_residue(self, atom: int) -> NDArray[np.int64]:
        atoms: NDArray[np.int64] = np.nonzero(self.resindex == self.resindex[atom])[0]
        return atoms

    def atoms_of_chain(self, atom: int) -> NDArray[np.int64]:
        chain = self.res_chain[self.resindex[atom]]
        atoms: NDArray[np.int64] = np.nonzero(self.res_chain[self.resindex] == chain)[0]
        return atoms

    def _depth(self, hkl: Hkl) -> NDArray[np.float64]:
        """How far below a face each atom lies, in angstrom (0 at the outermost atom)."""
        height = self.xyz @ self.faces[hkl]
        polymer = self.atom_kind() == "polymer"
        depth: NDArray[np.float64] = height[polymer].max() - height
        return depth

    def nearest_face(self, atom: int) -> Hkl | None:
        """The bounding crystal face an atom lies closest under."""
        if not self.faces or self.res_kind[self.resindex[atom]] != "polymer":
            return None
        return min(self.faces, key=lambda hkl: float(self._depth(hkl)[atom]))

    def atoms_of_face(self, hkl: Hkl, depth: float = 4.0) -> NDArray[np.int64]:
        """Polymer atoms within ``depth`` angstrom under a face, to highlight it."""
        near = (self._depth(hkl) <= depth) & (self.atom_kind() == "polymer")
        atoms: NDArray[np.int64] = np.nonzero(near)[0]
        return atoms

    def measure(self, atoms: list[int]) -> tuple[str, float] | None:
        """Distance (2 atoms, angstrom), angle (3) or torsion (4, degrees)."""
        p = [self.xyz[atom] for atom in atoms]
        if len(p) == 2:
            return "distance", float(np.linalg.norm(p[1] - p[0]))
        if len(p) == 3:
            return "angle", float(angle(p[0], p[1], p[2]))
        if len(p) == 4:
            return "torsion", float(dihedral(p[0], p[1], p[2], p[3]))
        return None


def make_scene(recipe: Recipe, system: System, registry: Registry) -> Scene:
    polymer = polymer_residues(system, registry)
    counts = np.bincount(system.resindex, minlength=system.n_residues)
    kind = np.where(polymer, "polymer", np.where(counts == 1, "ion", "solvent"))

    group = np.full(system.n_atoms, "", dtype=object)
    site = np.full(system.n_atoms, "", dtype=object)
    starts = [0, *(int(total) for total in np.cumsum(counts))]
    contiguous = bool((np.diff(system.resindex) >= 0).all())
    for res in (int(r) for r in np.nonzero(polymer)[0]):
        if contiguous:
            atoms = list(range(starts[res], starts[res + 1]))
        else:
            atoms = [int(atom) for atom in np.nonzero(system.resindex == res)[0]]
        index = {str(system.names[atom]): atom for atom in atoms}
        definition = registry.residue(str(system.res_defs[res]))
        for label, entry in definition.sites.items():
            for name in (entry.oxygen, entry.hydrogen):
                if name in index:
                    site[index[name]] = label
        for label, mod_id in system.res_mods[res].items():
            for name in registry.modification(mod_id).atom_names(label):
                if name in index:
                    group[index[name]] = mod_id
                    site[index[name]] = label

    faces: dict[Hkl, NDArray[np.float64]] = {}
    notes: dict[Hkl, str] = {}
    structure = recipe.structure
    if isinstance(structure, CrystalSpec):
        described = {
            face.hkl: "; ".join(part for part in (face.character, face.note) if part)
            for face in registry.crystal(structure.crystal).faces
        }
        listed = [face.hkl for face in structure.faces or ()] or [(1, 0, 0), (0, 1, 0)]
        if structure.slab is not None:
            listed = [structure.slab.hkl]
        if structure.sheets is not None:
            listed = [structure.sheets.hkl]
        for h, k, l in listed:  # noqa: E741
            for hkl in ((h, k, l), (-h, -k, -l)):
                faces[hkl] = face_normal(system, hkl, registry)
                # a face and the opposite face are described together
                text = described.get((h, k, l)) or described.get((-h, -k, -l))
                if text:
                    notes[hkl] = text

    component = np.full(system.n_atoms, -1, dtype=np.int64)
    names: list[str] = []
    for part in system.provenance.get("components", []):
        if part["name"] not in names:
            names.append(part["name"])
        component[part["atoms"][0] : part["atoms"][1]] = names.index(part["name"])

    return Scene(
        xyz=np.asarray(system.xyz, dtype=float),
        elements=system.elements,
        names=system.names,
        resindex=system.resindex,
        types=system.types,
        charges=system.charges,
        group=group.astype(str),
        site=site.astype(str),
        res_names=system.res_names,
        res_seq=system.res_seq,
        res_chain=system.res_chain,
        res_kind=kind.astype(str),
        res_mods=[dict(mods) for mods in system.res_mods],
        chain_ids=system.chain_ids,
        bonds=system.bonds[(system.bond_image == 0).all(axis=1)],
        box=None if system.box is None else np.asarray(system.box.matrix, dtype=float),
        faces=faces,
        face_notes=notes,
        component=component,
        component_names=names,
        image_bonds=system.bonds[(system.bond_image != 0).any(axis=1)],
        image_shifts=system.bond_image[(system.bond_image != 0).any(axis=1)],
        charged=frozenset(
            str(name)
            for name in np.unique(group)
            if name and registry.modification(str(name)).net_charge != 0
        ),
    )
