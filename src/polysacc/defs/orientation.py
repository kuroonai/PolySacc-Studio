"""How a hydroxyl site stands on the ring of its residue."""

from __future__ import annotations

import numpy as np

from polysacc.defs.models import ResidueDef


def site_orientation(residue: ResidueDef, site: str) -> str:
    """How the oxygen of a hydroxyl site stands on the ring of the template:
    ``axial``, ``equatorial``, or ``exocyclic`` (its carbon is not in the ring)."""
    where = residue.sites[site]
    if where.carbon not in residue.ring:
        return "exocyclic"
    xyz = {n: np.array(x, dtype=float) for n, x in residue.template.coordinates.items()}
    ring = np.array([xyz[name] for name in residue.ring])
    normal = np.linalg.svd(ring - ring.mean(axis=0))[2][2]
    bond = xyz[where.oxygen] - xyz[where.carbon]
    cosine = abs(float(bond @ normal)) / float(np.linalg.norm(bond))
    return "axial" if cosine > 0.7 else "equatorial"
