"""How a hydroxyl site stands on the ring of its residue."""

from __future__ import annotations

import numpy as np

from polysacc.defs.models import ResidueDef


def site_orientation(residue: ResidueDef, site: str) -> str:
    """How the oxygen of a hydroxyl site stands on the ring of the template.

    ``exocyclic``: its carbon is not in the ring. On a six-membered ring
    ``axial`` or ``equatorial``. A five-membered ring has no such positions
    that hold for all its shapes; there the oxygen on the first ring atom
    (the anomeric carbon) is ``trans`` or ``cis``: on the other or on the same
    side of the ring as the carbon outside the ring that the last ring carbon
    carries (alpha and beta of a D- or L-pentofuranose or -hexofuranose). The
    other oxygens on such a ring are ``ring``: no rule is known for them.
    """
    where = residue.sites[site]
    if where.carbon not in residue.ring:
        return "exocyclic"
    xyz = {n: np.array(x, dtype=float) for n, x in residue.template.coordinates.items()}
    ring = np.array([xyz[name] for name in residue.ring])
    normal = np.linalg.svd(ring - ring.mean(axis=0))[2][2]
    bond = xyz[where.oxygen] - xyz[where.carbon]
    if len(residue.ring) == 6:
        cosine = abs(float(bond @ normal)) / float(np.linalg.norm(bond))
        return "axial" if cosine > 0.7 else "equatorial"
    last = residue.ring[-2]  # the ring is listed from the anomeric carbon to the ring oxygen
    outside = [
        atom for atom in residue.partners(last) if atom not in residue.ring and atom[0] == "C"
    ]
    if where.carbon != residue.ring[0] or len(outside) != 1:
        return "ring"
    other = xyz[outside[0]] - xyz[last]
    return "cis" if float(bond @ normal) * float(other @ normal) > 0 else "trans"
