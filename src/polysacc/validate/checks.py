"""Checks on built structures."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from polysacc.core.system import System
from polysacc.defs.loader import Registry


def check_residues(system: System, registry: Registry) -> list[str]:
    """Compare every residue with its definition.

    An atom of the definition may be absent only where a bond to another
    residue explains it: a site hydrogen whose oxygen is linked, or a whole
    site (oxygen and hydrogen) whose carbon is linked. A modification
    recorded on a site must have removed and added exactly the atoms its
    definition lists. Returns a list of problems; an empty list means every
    residue is complete.
    """
    problems: list[str] = []
    outside: set[int] = set()
    crossing = np.any(system.bond_image != 0, axis=1)
    for (i, j), crosses in zip(system.bonds.tolist(), crossing.tolist()):
        if crosses or system.resindex[i] != system.resindex[j]:
            outside.update((i, j))
    starts = np.searchsorted(system.resindex, np.arange(system.n_residues + 1))
    for res in range(system.n_residues):
        definition = registry.residue(str(system.res_defs[res]))
        atoms = range(int(starts[res]), int(starts[res + 1]))
        present = {str(system.names[a]): a for a in atoms}
        added: set[str] = set()
        replaced: set[str] = set()
        for label, mod_id in system.res_mods[res].items():
            if label not in definition.sites:
                problems.append(f"residue {res + 1} ({definition.id}): no site {label}")
                continue
            modification = registry.modification(mod_id)
            added.update(modification.atom_names(label))
            replaced.update(modification.removed_names(definition, label))
        lost = added - set(present)
        if lost:
            problems.append(
                f"residue {res + 1} ({definition.id}): modification atoms missing {sorted(lost)}"
            )
        kept = replaced & set(present)
        if kept:
            problems.append(
                f"residue {res + 1} ({definition.id}): atoms a modification replaces are "
                f"still present {sorted(kept)}"
            )
        extra = set(present) - set(definition.atom_names) - added
        if extra:
            problems.append(f"residue {res + 1} ({definition.id}): unknown atoms {sorted(extra)}")
        allowed: set[str] = set(replaced)
        for site in definition.sites.values():
            if site.oxygen in present and present[site.oxygen] in outside:
                allowed.add(site.hydrogen)
            if site.carbon in present and present[site.carbon] in outside:
                allowed.update((site.oxygen, site.hydrogen))
        missing = set(definition.atom_names) - set(present) - allowed
        if missing:
            problems.append(f"residue {res + 1} ({definition.id}): missing atoms {sorted(missing)}")
    return problems


@dataclass(frozen=True)
class Contact:
    distance: float
    atom_i: int
    atom_j: int


def closest_contact(system: System, cutoff: float = 3.0) -> Contact | None:
    """Shortest distance between atoms that are not bonded or 1-3 related.

    Periodic images are included; a pair that is excluded directly is also
    excluded when seen through an image. Returns ``None`` if no pair is within
    ``cutoff`` angstrom.
    """
    neighbors = system.neighbors()
    excluded = [set(n) | {i} for i, n in enumerate(neighbors)]
    for i, n in enumerate(neighbors):
        for j in n:
            excluded[i].update(neighbors[j])
    points, index = [system.xyz], [np.arange(system.n_atoms)]
    if system.box is not None and any(system.box.periodic):
        ranges = [(-1, 0, 1) if p else (0,) for p in system.box.periodic]
        lo, hi = system.xyz.min(axis=0) - cutoff, system.xyz.max(axis=0) + cutoff
        for a in ranges[0]:
            for b in ranges[1]:
                for c in ranges[2]:
                    if (a, b, c) == (0, 0, 0):
                        continue
                    shifted = system.xyz + np.array([a, b, c], dtype=float) @ system.box.matrix
                    near = np.all((shifted >= lo) & (shifted <= hi), axis=1)
                    points.append(shifted[near])
                    index.append(np.nonzero(near)[0])
    everything = np.vstack(points)
    owner = np.concatenate(index)
    pairs = cKDTree(system.xyz).sparse_distance_matrix(
        cKDTree(everything), cutoff, output_type="coo_matrix"
    )
    best: Contact | None = None
    for i, k, dist in zip(pairs.row.tolist(), pairs.col.tolist(), pairs.data.tolist()):
        j = int(owner[k])
        if j in excluded[i]:
            continue
        if best is None or dist < best.distance:
            best = Contact(float(dist), i, j)
    return best
