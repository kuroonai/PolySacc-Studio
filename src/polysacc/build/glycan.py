"""Build a linear or branched oligo- or polysaccharide from a sequence.

The sequence is a tree: every residue but one gives its anomeric carbon to a
hydroxyl oxygen of another residue (its parent). The residue with a free
anomeric carbon is the reducing end. ``build_chain`` is the special case of a
tree without branches.
"""

from __future__ import annotations

import re
import warnings
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.spatial import cKDTree

from polysacc.build.chain import _sources, _template, assemble
from polysacc.core.geometry import angle, dihedral, kabsch, place_atom
from polysacc.core.system import System
from polysacc.defs.loader import Registry, check_linkage_fits
from polysacc.defs.models import LinkageDef, ResidueDef

Array = NDArray[np.float64]

# Heavy atoms of different residues closer than this are reported: the default
# torsions of two linkages on neighbouring positions can make branches overlap.
CLOSE_CONTACT = 2.0
# Closer than this the atoms are on top of each other and no minimizer can be
# trusted to separate them the right way: the build is refused.
OVERLAP = 1.0


class SequenceError(ValueError):
    """The sequence text cannot be read, or names something that is not defined."""


class CloseContactWarning(UserWarning):
    """Residues of the built structure are closer than ``CLOSE_CONTACT``."""


class OverlapError(ValueError):
    """Residues of the built structure are on top of each other."""


@dataclass(frozen=True)
class Unit:
    """One residue of a sequence and how it is attached.

    ``parent`` is the index of the residue whose hydroxyl ``site`` this one is
    bonded to; both are ``None`` for the reducing end. ``linkage`` names a
    linkage definition; when it is ``None`` the linkage is chosen from the
    stereochemistry of the two residues (``find_linkage``).
    """

    residue: str
    parent: int | None = None
    site: str | None = None
    linkage: str | None = None


def site_orientation(residue: ResidueDef, site: str) -> str:
    """How the oxygen of a hydroxyl site stands on the ring of the template:
    ``axial``, ``equatorial``, or ``exocyclic`` (its carbon is not in the ring)."""
    where = residue.sites[site]
    if where.carbon not in residue.ring:
        return "exocyclic"
    xyz = _template(residue)
    ring = np.array([xyz[name] for name in residue.ring])
    normal = np.linalg.svd(ring - ring.mean(axis=0))[2][2]
    bond = xyz[where.oxygen] - xyz[where.carbon]
    cosine = abs(float(bond @ normal)) / float(np.linalg.norm(bond))
    return "axial" if cosine > 0.7 else "equatorial"


def find_linkage(
    registry: Registry, donor: ResidueDef, acceptor: ResidueDef, site: str, leaving: str = "O1"
) -> LinkageDef:
    """The linkage definition for ``donor`` bonded to ``site`` of ``acceptor``.

    Only linkages that state both orientations take part. The force fields and
    the starting torsions depend on whether each of the two carbon-oxygen
    bonds is axial or equatorial, not on the names of the residues.
    """
    if leaving not in donor.sites:
        raise SequenceError(f"residue {donor.id} has no site {leaving!r} to link from")
    if site not in acceptor.sites:
        raise SequenceError(
            f"residue {acceptor.id} has no site {site!r}; it has {', '.join(acceptor.sites)}"
        )
    at_donor, at_acceptor = site_orientation(donor, leaving), site_orientation(acceptor, site)
    found = [
        link
        for link in registry.linkages.values()
        if link.donor.leaving_site == leaving
        and link.acceptor.site == site
        and link.donor.orientation == at_donor
        and link.acceptor.orientation == at_acceptor
    ]
    if len(found) != 1:
        raise SequenceError(
            f"{len(found)} linkage definitions for {donor.id} ({leaving} {at_donor}) to "
            f"{site} of {acceptor.id} ({at_acceptor}); name the linkage, or add a definition"
        )
    return found[0]


_RESIDUE = re.compile(r"([DL])([A-Z][a-z]{2})([pf])([A-Za-z0-9]*?)([ab])(\d)-(\d|OH)")
_REPEAT = re.compile(r"\{([^{}]*)\}(\d+)")


def parse_sequence(text: str, registry: Registry | None = None) -> list[Unit]:
    """Read a sequence in the condensed notation of GLYCAM.

    ``DGlcpb1-4DGlcpb1-OH`` is cellobiose: from the left, each residue is
    written as configuration (D or L), name, ring (p or f) and anomer (a or
    b), followed by the positions it links from and to. The last residue ends
    in ``-OH`` and is the reducing end. A branch is written in square
    brackets before the residue that carries it:
    ``DManpa1-6[DManpa1-3]DManpb1-OH``. ``{...}n`` repeats a part n times:
    ``{DGlcpb1-4}9DGlcpb1-OH`` is a chain of ten.

    The residues of the result are in the order written.
    """
    registry = registry or Registry.default()
    expanded = "".join(text.split())
    while match := _REPEAT.search(expanded):
        expanded = expanded[: match.start()] + match[1] * int(match[2]) + expanded[match.end() :]
    tokens: list[tuple[str, str, str]] = []  # (kind, residue id, position linked to)
    at = 0
    while at < len(expanded):
        if expanded[at] in "[]":
            tokens.append((expanded[at], "", ""))
            at += 1
            continue
        match = _RESIDUE.match(expanded, at)
        if match is None:
            raise SequenceError(
                f"cannot read the sequence at {expanded[at : at + 12]!r}; a residue is written "
                "like DGlcpb1-4, and the last one like DGlcpb1-OH"
            )
        form, name, ring, suffix, anomer, start, to = match.groups()
        key = f"{anomer}{form}{name}{ring}{suffix}"
        if key not in registry.residues:
            raise SequenceError(
                f"no residue {key!r} is defined; defined: {', '.join(sorted(registry.residues))}"
            )
        if start != "1":
            raise SequenceError(f"{match[0]}: only linkages from position 1 are supported")
        tokens.append(("residue", key, to))
        at = match.end()
    residues = [k for k, token in enumerate(tokens) if token[0] == "residue"]
    if not residues or tokens[-1][0] != "residue" or tokens[-1][2] != "OH":
        raise SequenceError("the sequence must end with the reducing-end residue, as in DGlcpb1-OH")
    index = {k: n for n, k in enumerate(residues)}
    units: list[Unit | None] = [None] * len(residues)
    current = len(residues) - 1
    units[current] = Unit(tokens[-1][1])
    saved: list[int] = []
    for k in range(len(tokens) - 2, -1, -1):
        kind, key, to = tokens[k]
        if kind == "]":
            saved.append(current)
        elif kind == "[":
            if not saved:
                raise SequenceError("a '[' has no matching ']'")
            current = saved.pop()
        else:
            if to == "OH":
                raise SequenceError("only the last residue may end in -OH")
            units[index[k]] = Unit(key, parent=current, site=f"O{to}")
            current = index[k]
    if saved:
        raise SequenceError("a ']' has no matching '['")
    return [unit for unit in units if unit is not None]


def _ring_sense(residue: ResidueDef) -> float:
    """+1 or -1: the handedness of the ring, from the sign of the torsion over
    its last and first three atoms (O5-C1-C2-C3 in a pyranose).

    The torsions of a linkage definition are those of rings of positive sense
    (D sugars in the 4C1 chair). A ring of negative sense with the same axial
    or equatorial bonds is their mirror image, as an L sugar in the 1C4 chair
    is, and a mirror image has the same torsions with the opposite sign.
    """
    ring = residue.ring
    if len(ring) < 4:
        return 1.0
    xyz = _template(residue)
    torsion = dihedral(xyz[ring[-1]], xyz[ring[0]], xyz[ring[1]], xyz[ring[2]])
    return -1.0 if torsion < 0.0 else 1.0


def _place_donor(
    donor: ResidueDef,
    acceptor: ResidueDef,
    acceptor_xyz: dict[str, Array],
    linkage: LinkageDef,
) -> dict[str, Array]:
    """Coordinates of the donor residue, placed on a hydroxyl of the acceptor."""
    geo = linkage.geometry
    site = acceptor.sites[linkage.acceptor.site]
    leaving = donor.sites[linkage.donor.leaving_site]
    ref = _template(donor)
    o_ref, c_ref, phi_ref = ref[leaving.oxygen], ref[linkage.donor.atom], ref[geo.phi_ref]

    oxygen = acceptor_xyz[site.oxygen]  # the donor's leaving oxygen takes this place
    carbon = place_atom(
        acceptor_xyz[geo.psi_ref],
        acceptor_xyz[site.carbon],
        oxygen,
        float(np.linalg.norm(c_ref - o_ref)),
        geo.angle,
        geo.psi * _ring_sense(acceptor),  # psi turns about a bond of the acceptor
    )
    third = place_atom(
        acceptor_xyz[site.carbon],
        oxygen,
        carbon,
        float(np.linalg.norm(phi_ref - c_ref)),
        angle(o_ref, c_ref, phi_ref),
        geo.phi * _ring_sense(donor),  # phi turns about a bond of the donor
    )
    rot, trans = kabsch(np.array([o_ref, c_ref, phi_ref]), np.array([oxygen, carbon, third]))
    return {name: rot @ xyz + trans for name, xyz in ref.items()}


def build_glycan(
    sequence: str | Sequence[Unit],
    registry: Registry | None = None,
    chain_id: str = "A",
    *,
    allow_overlap: bool = False,
) -> System:
    """Build one molecule from a sequence text (``parse_sequence``) or a list
    of ``Unit``.

    Each residue is placed on its parent with the angle and torsions of the
    linkage definition; nothing is relaxed. Heavy atoms of different residues
    closer than ``CLOSE_CONTACT`` give a ``CloseContactWarning`` (minimize
    such a structure before use). Closer than ``OVERLAP`` the build is refused
    with an ``OverlapError``, unless ``allow_overlap`` is set: the starting
    torsions of the linkages do not suit this sequence, and a linkage
    definition with other torsions is needed.
    """
    registry = registry or Registry.default()
    text = sequence if isinstance(sequence, str) else None
    units = parse_sequence(sequence, registry) if isinstance(sequence, str) else list(sequence)
    n = len(units)
    roots = [k for k, unit in enumerate(units) if unit.parent is None]
    if len(roots) != 1:
        raise SequenceError(f"a sequence has one reducing end; this one has {len(roots)}")
    residues = [registry.residue(unit.residue) for unit in units]
    children: list[list[int]] = [[] for _ in units]
    links: list[LinkageDef | None] = [None] * n
    taken: list[set[str]] = [set() for _ in units]  # sites that carry another residue
    for k, unit in enumerate(units):
        if unit.parent is None:
            continue
        if unit.site is None or not 0 <= unit.parent < n or unit.parent == k:
            raise SequenceError(f"residue {k + 1} ({unit.residue}) is not attached to a residue")
        acceptor = residues[unit.parent]
        chosen = (
            registry.linkage(unit.linkage)
            if unit.linkage is not None
            else find_linkage(registry, residues[k], acceptor, unit.site)
        )
        if chosen.acceptor.site != unit.site:
            raise SequenceError(
                f"linkage {chosen.id} bonds to site {chosen.acceptor.site}, not {unit.site}"
            )
        check_linkage_fits(chosen, residues[k], acceptor)
        if unit.site in taken[unit.parent]:
            raise SequenceError(
                f"two residues are attached to {unit.site} of residue {unit.parent + 1}"
            )
        taken[unit.parent].add(unit.site)
        links[k] = chosen
        children[unit.parent].append(k)
    for k, link in enumerate(links):
        if link is not None and link.donor.leaving_site in taken[k]:
            raise SequenceError(
                f"residue {k + 1} links from {link.donor.leaving_site} and carries a residue there"
            )

    coords: dict[int, dict[str, Array]] = {roots[0]: _template(residues[roots[0]])}
    queue = [roots[0]]
    while queue:
        above = queue.pop()
        for child in children[above]:
            link = links[child]
            assert link is not None
            coords[child] = _place_donor(residues[child], residues[above], coords[above], link)
            queue.append(child)
    if len(coords) != n:
        raise SequenceError("the sequence is not connected: a residue is attached in a loop")
    placed = [coords[k] for k in range(n)]

    removed: list[set[str]] = [set() for _ in units]
    joined: list[tuple[int, int, LinkageDef, tuple[int, int, int]]] = []
    for k, (unit, link) in enumerate(zip(units, links)):
        if link is None or unit.parent is None:
            continue
        leaving = residues[k].sites[link.donor.leaving_site]
        removed[k].update((leaving.oxygen, leaving.hydrogen))
        removed[unit.parent].add(residues[unit.parent].sites[link.acceptor.site].hydrogen)
        joined.append((k, unit.parent, link, (0, 0, 0)))

    contact = _closest_contact(residues, placed, removed, joined)
    if contact < OVERLAP and not allow_overlap:
        raise OverlapError(
            f"heavy atoms of different residues are {contact:.2f} A apart: with the starting "
            "torsions of its linkages this sequence folds onto itself. Name a linkage "
            "definition with torsions that suit it (Unit.linkage), or pass allow_overlap=True "
            "to get the structure as it is"
        )
    if contact < CLOSE_CONTACT:
        warnings.warn(
            f"heavy atoms of different residues are {contact:.2f} A apart: the default "
            "torsions make parts of this structure overlap. Minimize it before use",
            CloseContactWarning,
            stacklevel=2,
        )
    return assemble(
        residues=residues,
        coords=placed,
        removed=removed,
        chain_of=[0] * n,
        chain_ids=[chain_id],
        chain_periodic=[False],
        links=joined,
        acceptor_names=None,
        lattice=None,
        periodic=(False, False, False),
        box=None,
        provenance={
            "builder": "build_glycan",
            "sequence": text if text is not None else [u.residue for u in units],
            "parents": [u.parent for u in units],
            "sites": [u.site for u in units],
            "linkages": [link.id if link is not None else None for link in links],
            "closest_contact": None if np.isinf(contact) else round(contact, 3),
            "sources": _sources(residues, [link for link in links if link is not None]),
        },
    )


def _closest_contact(
    residues: Sequence[ResidueDef],
    coords: Sequence[dict[str, Array]],
    removed: Sequence[set[str]],
    joined: Sequence[tuple[int, int, LinkageDef, tuple[int, int, int]]],
) -> float:
    """Shortest distance between heavy atoms of two residues, the glycosidic
    bonds left out."""
    points, owner, names = [], [], []
    for k, (residue, xyz, gone) in enumerate(zip(residues, coords, removed)):
        elements = dict(residue.atoms)
        for name, position in xyz.items():
            if name not in gone and elements[name] != "H":
                points.append(position)
                owner.append(k)
                names.append(name)
    if len(set(owner)) < 2:
        return float("inf")
    bonded = {
        (donor, link.donor.atom, acceptor, residues[acceptor].sites[link.acceptor.site].oxygen)
        for donor, acceptor, link, _ in joined
    }
    array = np.array(points)
    shortest = float("inf")
    for i, j in cKDTree(array).query_pairs(CLOSE_CONTACT + 1.0):
        if owner[i] == owner[j]:
            continue
        if (owner[i], names[i], owner[j], names[j]) in bonded:
            continue
        if (owner[j], names[j], owner[i], names[i]) in bonded:
            continue
        shortest = min(shortest, float(np.linalg.norm(array[i] - array[j])))
    return shortest
