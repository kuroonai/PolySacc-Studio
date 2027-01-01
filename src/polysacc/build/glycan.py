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
from polysacc.core.cancel import checkpoint
from polysacc.core.geometry import angle, dihedral, kabsch, place_atom
from polysacc.core.system import System
from polysacc.defs.loader import Registry, check_linkage_fits
from polysacc.defs.models import LinkageDef, ResidueDef
from polysacc.defs.orientation import site_orientation

Array = NDArray[np.float64]

# Heavy atoms of different residues closer than this are reported: the default
# torsions of two linkages on neighbouring positions can make branches overlap.
CLOSE_CONTACT = 2.0
# Closer than this the atoms are on top of each other and no minimizer can be
# trusted to separate them the right way: the build is refused.
OVERLAP = 1.0
# In a coil, heavy atoms of two linked residues stay this far apart (the atoms
# of the glycosidic bond and those bonded to one of them left out, where the
# pair is one or two bonds apart): the shortest distance of a hydrogen bond
# between two oxygen atoms.
COIL_NEIGHBOUR = 2.5
# In a coil, a hydrogen atom bonded to carbon stays this far from the atoms of
# other residues (the hydroxyl hydrogens are placed afterwards, away from
# everything): the default smallest distance of the functionalization.
COIL_HYDROGEN = 1.5
# Tries for one residue of a coil before earlier residues are taken back.
COIL_TRIES = 40
# A torsion search is repeated at most this often with the turns it found as
# the first choice of every linkage of the same kind.
SEARCH_PASSES = 6


# The endings of a sequence: what stands on O1 of the reducing-end residue.
# ``None`` is the free hydroxyl group; otherwise the id of the modification
# definition that is put there (by ``polysacc.chem.add_end_group``).
ENDS: dict[str, str | None] = {"OH": None, "OME": "methyl"}


class SequenceError(ValueError):
    """The sequence text cannot be read, or names something that is not defined."""


class CloseContactWarning(UserWarning):
    """Residues of the built structure are closer than ``CLOSE_CONTACT``."""


class EndGroupWarning(UserWarning):
    """The sequence ends in a group that this builder records but does not add."""


class OverlapError(ValueError):
    """Residues of the built structure are on top of each other."""


class CoilError(ValueError):
    """No coil without contacts was found for the sequence."""


class TorsionSearchError(ValueError):
    """No torsions without contacts were found for the sequence."""


@dataclass(frozen=True)
class TorsionSearch:
    """A search for starting torsions without contacts.

    Every linkage first gets the torsions phi and psi of its definition. A
    residue that comes too close to the residues placed before it is turned:
    phi and psi are changed in steps of ``step`` degrees, the smallest change
    first, and when no turn of a residue fits, the residue before it is
    turned further. "Too close" is as in a coil: a heavy atom nearer than
    ``clearance`` angstrom to a heavy atom of a residue it is not linked to,
    or nearer than ``COIL_NEIGHBOUR`` to one of the residue it is linked to.

    The turn found for one linkage is then tried first for every linkage of
    the same kind (same definition, same two residues), so that a repeating
    chain stays regular where it can. Nothing is random: the same sequence
    gives the same structure. The result is a starting geometry without
    contacts, not a conformation of lowest energy.
    """

    step: float = 30.0
    clearance: float = 3.0

    def __post_init__(self) -> None:
        if not 0.0 < self.step <= 180.0:
            raise ValueError("the step of a torsion search is above 0 and at most 180 degrees")
        if self.clearance <= 0.0:
            raise ValueError("the clearance of a torsion search is positive")


@dataclass(frozen=True)
class Coil:
    """A random coil: every linkage gets its torsions phi and psi from the
    linkage definition, each changed by a random angle between ``-spread`` and
    ``+spread`` degrees (uniform). A residue is placed again, with other
    angles, while one of its heavy atoms is closer than ``clearance`` angstrom
    to a heavy atom of a residue it is not linked to. The default clearance
    is about the contact distance of two carbon atoms (3.4 A). The same seed
    gives the same coil.
    """

    spread: float
    seed: int = 0
    clearance: float = 3.5

    def __post_init__(self) -> None:
        if not 0.0 < self.spread <= 180.0:
            raise ValueError("the spread of a coil is above 0 and at most 180 degrees")
        if self.clearance <= 0.0:
            raise ValueError("the clearance of a coil is positive")


@dataclass(frozen=True)
class Unit:
    """One residue of a sequence and how it is attached.

    ``parent`` is the index of the residue whose hydroxyl ``site`` this one is
    bonded to; both are ``None`` for the reducing end. ``linkage`` names a
    linkage definition; when it is ``None`` the linkage is chosen from the
    stereochemistry of the two residues (``find_linkage``).

    ``end`` is given for the reducing end only: the ending of the sequence
    (a key of ``ENDS``), ``OH`` for the free hydroxyl group.
    """

    residue: str
    parent: int | None = None
    site: str | None = None
    linkage: str | None = None
    end: str = "OH"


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


# a position, a known ending, or (to name it in the error) whatever ends the text
_RESIDUE = re.compile(
    r"([DL])([A-Z][a-z]{2})([pf])([A-Za-z0-9]*?)([ab])(\d)-(\d|"
    + "|".join(sorted(ENDS, key=len, reverse=True))
    + r"|[A-Za-z]+$)"
)
_REPEAT = re.compile(r"\{([^{}]*)\}(\d+)")
# the same residue with the same linkage several times in a row: written as {...}n
_RUN = re.compile(r"([DL][A-Z][a-z]{2}[pf][A-Za-z0-9]*?[ab]\d-\d)\1+")


def parse_sequence(text: str, registry: Registry | None = None) -> list[Unit]:
    """Read a sequence in the condensed notation of GLYCAM.

    ``DGlcpb1-4DGlcpb1-OH`` is cellobiose: from the left, each residue is
    written as configuration (D or L), name, ring (p or f) and anomer (a or
    b), followed by the positions it links from and to. The last residue ends
    in ``-OH`` and is the reducing end; ``-OME`` instead makes it a methyl
    glycoside (see ``ENDS``). A branch is written in square
    brackets before the residue that carries it:
    ``DManpa1-6[DManpa1-3]DManpb1-OH``. ``{...}n`` repeats a part n times:
    ``{DGlcpb1-4}9DGlcpb1-OH`` is a chain of ten.

    The residues of the result are in the order written.
    """
    registry = registry or Registry.default()
    return _tree(_tokens(text, registry))


def parse_fragment(text: str, registry: Registry | None = None) -> list[Unit]:
    """Read a part of a sequence that has no ending, as ``DGlcpa1-4DGlcpa1-6``.

    The last residue of the result has no parent and names in ``site`` the
    position of the residue that the part is to be bonded to.
    """
    registry = registry or Registry.default()
    tokens = _tokens(text, registry)
    if not tokens or tokens[-1][0] != "residue" or not tokens[-1][2].isdigit():
        raise SequenceError(
            f"{text!r}: a part of a sequence ends with a residue and the position it is "
            "bonded to, as in DGlcpa1-6"
        )
    last = tokens[-1]
    units = _tree([*tokens[:-1], (last[0], last[1], "OH")])
    units[-1] = Unit(last[1], site=f"O{last[2]}")
    return units


def format_sequence(units: Sequence[Unit]) -> str:
    """The sequence text of ``units``: what ``parse_sequence`` reads.

    Read again, the text gives the same molecule; the residues are then in
    the order written, which can differ from the order in ``units``.
    """
    children: dict[int, list[int]] = {n: [] for n in range(len(units))}
    roots = []
    for n, unit in enumerate(units):
        if unit.parent is None:
            roots.append(n)
        else:
            children[unit.parent].append(n)
    if len(roots) != 1:
        raise SequenceError(f"a sequence has one reducing end; this one has {len(roots)}")
    text: dict[int, str] = {}
    # children before parents: an explicit order, long chains would exhaust recursion
    order, stack = [], [roots[0]]
    while stack:
        n = stack.pop()
        order.append(n)
        stack.extend(children[n])
    for n in reversed(order):
        unit = units[n]
        key = unit.residue
        match = re.fullmatch(r"([ab])([DL])([A-Z][a-z]{2})([pf])([A-Za-z0-9]*)", key)
        if match is None:
            raise SequenceError(f"residue id {key!r} cannot be written in the condensed notation")
        anomer, form, name, ring, suffix = match.groups()
        to = unit.end if unit.parent is None else (unit.site or "")[1:]
        below = children[n]
        text[n] = (
            (text[below[0]] if below else "")
            + "".join(f"[{text[k]}]" for k in below[1:])
            + f"{form}{name}{ring}{suffix}{anomer}1-{to}"
        )
    return _RUN.sub(lambda run: f"{{{run[1]}}}{len(run[0]) // len(run[1])}", text[roots[0]])


def _tokens(text: str, registry: Registry) -> list[tuple[str, str, str]]:
    """The brackets and residues of a sequence text: (kind, residue id,
    position linked to)."""
    expanded = "".join(text.split())
    while match := _REPEAT.search(expanded):
        expanded = expanded[: match.start()] + match[1] * int(match[2]) + expanded[match.end() :]
    tokens: list[tuple[str, str, str]] = []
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
    return tokens


def _tree(tokens: Sequence[tuple[str, str, str]]) -> list[Unit]:
    residues = [k for k, token in enumerate(tokens) if token[0] == "residue"]
    if not residues or tokens[-1][0] != "residue" or tokens[-1][2].isdigit():
        raise SequenceError("the sequence must end with the reducing-end residue, as in DGlcpb1-OH")
    if tokens[-1][2] not in ENDS:
        known = " or ".join("-" + ending for ending in ENDS)
        raise SequenceError(f"no ending -{tokens[-1][2]} is known; a sequence ends in {known}")
    index = {k: n for n, k in enumerate(residues)}
    units: list[Unit | None] = [None] * len(residues)
    current = len(residues) - 1
    units[current] = Unit(tokens[-1][1], end=tokens[-1][2])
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
            if not to.isdigit():
                raise SequenceError(f"only the last residue may end in -{to}")
            units[index[k]] = Unit(key, parent=current, site=f"O{to}")
            current = index[k]
    if saved:
        raise SequenceError("a ']' has no matching '['")
    return [unit for unit in units if unit is not None]


def _ring_sense(residue: ResidueDef) -> float:
    """+1 or -1: the handedness of the ring.

    The torsions of a linkage definition are those of rings of positive sense
    (D sugars). A ring of negative sense with the same arrangement of its
    bonds is their mirror image, and a mirror image has the same torsions
    with the opposite sign.

    Six-membered ring: the sign of the torsion over its last and first three
    atoms (O5-C1-C2-C3; positive in the 4C1 chair of a D sugar, negative in
    the 1C4 chair of an L sugar). A five-membered ring is too flat for that:
    its sense is the configuration of its last carbon, which carries the
    carbon outside the ring (C4 of a pentofuranose), positive as in the D
    series.
    """
    ring = residue.ring
    if len(ring) < 4:
        return 1.0
    xyz = _template(residue)
    if len(ring) == 5:
        last = ring[-2]
        outside = [a for a in residue.partners(last) if a not in ring and a[0] == "C"]
        if len(outside) != 1:
            return 1.0
        arms = np.array([xyz[n] - xyz[last] for n in (ring[-1], ring[-3], outside[0])])
        # ring oxygen, ring carbon, outside carbon: negative for a D sugar
        return 1.0 if float(np.linalg.det(arms)) < 0.0 else -1.0
    torsion = dihedral(xyz[ring[-1]], xyz[ring[0]], xyz[ring[1]], xyz[ring[2]])
    return -1.0 if torsion < 0.0 else 1.0


def _place_donor(
    donor: ResidueDef,
    acceptor: ResidueDef,
    acceptor_xyz: dict[str, Array],
    linkage: LinkageDef,
    turn: tuple[float, float] = (0.0, 0.0),
) -> dict[str, Array]:
    """Coordinates of the donor residue, placed on a hydroxyl of the acceptor.

    ``turn`` is added to the torsions phi and psi of the linkage definition.
    """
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
        (geo.psi + turn[1]) * _ring_sense(acceptor),  # psi turns about a bond of the acceptor
    )
    third = place_atom(
        acceptor_xyz[site.carbon],
        oxygen,
        carbon,
        float(np.linalg.norm(phi_ref - c_ref)),
        angle(o_ref, c_ref, phi_ref),
        (geo.phi + turn[0]) * _ring_sense(donor),  # phi turns about a bond of the donor
    )
    rot, trans = kabsch(np.array([o_ref, c_ref, phi_ref]), np.array([oxygen, carbon, third]))
    return {name: rot @ xyz + trans for name, xyz in ref.items()}


def build_glycan(
    sequence: str | Sequence[Unit],
    registry: Registry | None = None,
    chain_id: str = "A",
    *,
    allow_overlap: bool = False,
    coil: Coil | None = None,
    search: TorsionSearch | None = None,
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

    With ``coil`` the torsions of every linkage are drawn at random about
    those of its definition, and the molecule avoids itself (see ``Coil``).
    With ``search`` the torsions of the definitions are kept where the
    residues do not come too close, and changed by the smallest turn that
    fits where they do (see ``TorsionSearch``). One of the two can be given.
    """
    if coil is not None and search is not None:
        raise ValueError("give a coil or a torsion search, not both")
    registry = registry or Registry.default()
    text = sequence if isinstance(sequence, str) else None
    units = parse_sequence(sequence, registry) if isinstance(sequence, str) else list(sequence)
    n = len(units)
    roots = [k for k, unit in enumerate(units) if unit.parent is None]
    if len(roots) != 1:
        raise SequenceError(f"a sequence has one reducing end; this one has {len(roots)}")
    residues = [registry.residue(unit.residue) for unit in units]
    end = units[roots[0]].end
    if end not in ENDS:
        raise SequenceError(f"no ending -{end} is known; known: {', '.join(ENDS)}")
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

    removed: list[set[str]] = [set() for _ in units]
    joined: list[tuple[int, int, LinkageDef, tuple[int, int, int]]] = []
    for k, (unit, link) in enumerate(zip(units, links)):
        if link is None or unit.parent is None:
            continue
        leaving = residues[k].sites[link.donor.leaving_site]
        removed[k].update((leaving.oxygen, leaving.hydrogen))
        removed[unit.parent].add(residues[unit.parent].sites[link.acceptor.site].hydrogen)
        joined.append((k, unit.parent, link, (0, 0, 0)))

    # the order of placing: every residue after the one that carries it
    order: list[int] = []
    queue = [roots[0]]
    while queue:
        checkpoint()
        above = queue.pop()
        for child in children[above]:
            order.append(child)
            queue.append(child)
    if len(order) != n - 1:
        raise SequenceError("the sequence is not connected: a residue is attached in a loop")
    coords: dict[int, dict[str, Array]] = {roots[0]: _template(residues[roots[0]])}
    tries = 0
    searched: dict[str, object] = {}
    if search is not None:
        searched = _place_search(search, order, roots[0], units, residues, links, removed, coords)
    elif coil is None:
        for child in order:
            link, parent = links[child], units[child].parent
            assert link is not None and parent is not None
            coords[child] = _place_donor(residues[child], residues[parent], coords[parent], link)
    else:
        tries = _place_coil(coil, order, roots[0], units, residues, links, removed, coords)
    placed = [coords[k] for k in range(n)]

    contact = _closest_contact(residues, placed, removed, joined)
    if contact < OVERLAP and not allow_overlap:
        raise OverlapError(
            f"heavy atoms of different residues are {contact:.2f} A apart: with the starting "
            "torsions of its linkages this sequence folds onto itself. Search for torsions "
            "without contacts (search=TorsionSearch(); --torsion-search), name a linkage "
            "definition with torsions that suit it (Unit.linkage), or pass allow_overlap=True "
            "to get the structure as it is"
        )
    if contact < CLOSE_CONTACT:
        warnings.warn(
            f"heavy atoms of different residues are {contact:.2f} A apart: the default "
            "torsions make parts of this structure overlap. Search for torsions without "
            "contacts (search=TorsionSearch(); --torsion-search), or minimize it before use",
            CloseContactWarning,
            stacklevel=2,
        )
    end_group = ENDS[end]
    if end_group is not None:
        warnings.warn(
            f"the sequence ends in -{end}: the molecule is built with a hydroxyl group at "
            f"the reducing end, and the group ({end_group}) is recorded. Add it with "
            "polysacc.chem.add_end_group(system); a recipe run does so by itself",
            EndGroupWarning,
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
            **(
                {
                    "end_group": {
                        "ending": end,
                        "modification": end_group,
                        "residue": roots[0],
                        "site": "O1",
                        "added": False,
                    }
                }
                if end_group is not None
                else {}
            ),
            **({"coil": _coil_record(coil, tries, residues, placed, removed)} if coil else {}),
            **({"torsion_search": searched} if search else {}),
            "sources": _sources(residues, [link for link in links if link is not None]),
        },
    )


def _heavy(residue: ResidueDef, gone: set[str]) -> list[str]:
    elements = dict(residue.atoms)
    return [
        name for name in residue.template.coordinates if name not in gone and elements[name] != "H"
    ]


class _Placed:
    """The residues placed so far, and the test whether one more fits."""

    def __init__(
        self,
        clearance: float,
        order: Sequence[int],
        root: int,
        units: Sequence[Unit],
        residues: Sequence[ResidueDef],
        links: Sequence[LinkageDef | None],
        removed: Sequence[set[str]],
        coords: dict[int, dict[str, Array]],
    ) -> None:
        self.clearance = clearance
        self.order, self.root, self.units = order, root, units
        self.residues, self.links, self.coords = residues, links, coords
        self.atoms = [
            [name for name in residue.template.coordinates if name not in gone]
            for residue, gone in zip(residues, removed)
        ]  # with the hydrogen atoms of the templates
        self.light = [
            np.array([dict(residue.atoms)[name] == "H" for name in names])
            for residue, names in zip(residues, self.atoms)
        ]
        self.count = len(order) + 1
        self.centres = np.zeros((self.count, 3))
        self.radii = np.zeros(self.count)
        self.points: list[Array] = [np.zeros((0, 3))] * self.count
        self.where = {root: 0, **{k: i + 1 for i, k in enumerate(order)}}
        self.register(root)

    def register(self, k: int) -> None:
        xyz = np.array([self.coords[k][name] for name in self.atoms[k]])
        centre = xyz.mean(axis=0)
        slot = self.where[k]
        self.centres[slot], self.points[slot] = centre, xyz
        self.radii[slot] = float(np.max(np.linalg.norm(xyz - centre, axis=1)))

    def place(self, k: int, turn: tuple[float, float]) -> dict[str, Array]:
        link, above = self.links[k], self.units[k].parent
        assert link is not None and above is not None
        return _place_donor(self.residues[k], self.residues[above], self.coords[above], link, turn)

    def fits(self, k: int, trial: dict[str, Array], filled: int) -> bool:
        """Whether residue ``k`` at ``trial`` keeps its distance from the
        first ``filled`` residues placed."""
        link, above = self.links[k], self.units[k].parent
        assert link is not None and above is not None
        xyz = np.array([trial[name] for name in self.atoms[k]])
        centre = xyz.mean(axis=0)
        reach = float(np.max(np.linalg.norm(xyz - centre, axis=1)))
        near = np.linalg.norm(self.centres[:filled] - centre, axis=1) < (
            self.radii[:filled] + reach + self.clearance
        )
        for slot in np.nonzero(near)[0]:
            other = self.points[int(slot)]
            gaps = np.linalg.norm(xyz[:, None, :] - other[None, :, :], axis=2)
            limit = self.clearance
            partner = self.order[int(slot) - 1] if slot else self.root
            hydrogen = self.light[k][:, None] | self.light[partner][None, :]
            if int(slot) == self.where[above]:
                # The linking oxygen stands where the oxygen of the donor's own
                # template stood: its distances to the donor do not depend on
                # the torsions. Its carbon is two bonds from the anomeric carbon.
                limit = COIL_NEIGHBOUR
                site = self.residues[above].sites[link.acceptor.site]
                gaps[:, self.atoms[above].index(site.oxygen)] = np.inf
                gaps[self.atoms[k].index(link.donor.atom), self.atoms[above].index(site.carbon)] = (
                    np.inf
                )
            if bool((gaps < np.where(hydrogen, COIL_HYDROGEN, limit)).any()):
                return False
        return True


def _place_coil(
    coil: Coil,
    order: Sequence[int],
    root: int,
    units: Sequence[Unit],
    residues: Sequence[ResidueDef],
    links: Sequence[LinkageDef | None],
    removed: Sequence[set[str]],
    coords: dict[int, dict[str, Array]],
) -> int:
    """Place the residues of ``order`` as a coil that avoids itself; fills
    ``coords`` and returns the number of placements tried.

    A residue that finds no place in ``COIL_TRIES`` tries takes back the
    residues placed before it, more of them each time, and the walk goes on
    from there with other angles.
    """
    rng = np.random.default_rng(coil.seed)
    placed = _Placed(coil.clearance, order, root, units, residues, links, removed, coords)
    budget = 200 * placed.count + 20000
    tries = failures = 0
    i = 0
    while i < len(order):
        checkpoint()
        k = order[i]
        for _ in range(COIL_TRIES):
            tries += 1
            turn = rng.uniform(-coil.spread, coil.spread, size=2)
            trial = placed.place(k, (float(turn[0]), float(turn[1])))
            if placed.fits(k, trial, i + 1):
                coords[k] = trial
                placed.register(k)
                i += 1
                break
        else:
            if tries > budget:
                raise CoilError(
                    f"no coil without contacts was found in {tries} tries (spread "
                    f"{coil.spread:g} degrees, clearance {coil.clearance:g} A). Use a larger "
                    "spread, a smaller clearance or another seed"
                )
            failures += 1
            back = min(i, 2 ** min(failures, 6))
            for gone in order[i - back : i]:
                del coords[gone]
            i -= back
    return tries


def _turns(step: float) -> list[tuple[float, float]]:
    """The changes of (phi, psi) a search tries, the smallest first."""
    most = int(180.0 / step + 1e-9)
    values = [n * step for n in range(-most, most + 1) if n * step > -180.0 + 1e-9]
    pairs = [(phi, psi) for phi in values for psi in values]
    return sorted(pairs, key=lambda t: (t[0] ** 2 + t[1] ** 2, abs(t[0]), -t[0], -t[1]))


def _place_search(
    search: TorsionSearch,
    order: Sequence[int],
    root: int,
    units: Sequence[Unit],
    residues: Sequence[ResidueDef],
    links: Sequence[LinkageDef | None],
    removed: Sequence[set[str]],
    coords: dict[int, dict[str, Array]],
) -> dict[str, object]:
    """Place the residues of ``order`` with the smallest turns of their
    linkages that keep them apart (``TorsionSearch``); fills ``coords`` and
    returns the record of the search."""
    turns = _turns(search.step)
    kinds: list[tuple[str, str, str]] = []
    for k in order:
        link, above = links[k], units[k].parent
        assert link is not None and above is not None
        kinds.append((link.id, residues[k].id, residues[above].id))
    start = dict(coords)
    budget = 200 * (len(order) + 1) + 20000
    first: dict[tuple[str, str, str], tuple[float, float]] = dict.fromkeys(kinds, (0.0, 0.0))
    best: tuple[int, dict[int, dict[str, Array]], list[tuple[float, float]]] | None = None
    tries = passes = 0
    seen = []
    while passes < SEARCH_PASSES and first not in seen:
        seen.append(dict(first))
        passes += 1
        coords.clear()
        coords.update(start)
        placed = _Placed(search.clearance, order, root, units, residues, links, removed, coords)
        choices = [[first[kind], *(t for t in turns if t != first[kind])] for kind in kinds]
        at = [0] * len(order)
        chosen: list[tuple[float, float]] = [(0.0, 0.0)] * len(order)
        i = 0
        while i < len(order):
            checkpoint()
            k = order[i]
            while at[i] < len(choices[i]):
                turn = choices[i][at[i]]
                at[i] += 1
                tries += 1
                if tries > budget:
                    raise TorsionSearchError(
                        f"no torsions without contacts were found in {tries} tries (step "
                        f"{search.step:g} degrees, clearance {search.clearance:g} A). Use a "
                        "smaller step or a smaller clearance"
                    )
                trial = placed.place(k, turn)
                if placed.fits(k, trial, i + 1):
                    coords[k] = trial
                    placed.register(k)
                    chosen[i] = turn
                    i += 1
                    if i < len(order):
                        at[i] = 0
                    break
            else:
                if i == 0:
                    raise TorsionSearchError(
                        f"no torsions without contacts exist on a grid of {search.step:g} "
                        f"degrees with a clearance of {search.clearance:g} A. Use a smaller "
                        "step or a smaller clearance"
                    )
                i -= 1
                del coords[order[i]]
        irregular = sum(turn != first[kind] for turn, kind in zip(chosen, kinds))
        if best is None or irregular < best[0]:
            best = (irregular, dict(coords), list(chosen))
        if irregular == 0:
            break
        # the first turn that differs becomes the first choice of its kind
        for kind in dict.fromkeys(kinds):
            first[kind] = next(
                (t for t, other in zip(chosen, kinds) if other == kind and t != first[kind]),
                first[kind],
            )
    assert best is not None
    coords.clear()
    coords.update(best[1])
    counted: dict[tuple[tuple[str, str, str], tuple[float, float]], int] = {}
    for turn, kind in zip(best[2], kinds):
        if turn != (0.0, 0.0):
            counted[(kind, turn)] = counted.get((kind, turn), 0) + 1
    return {
        "step": search.step,
        "clearance": search.clearance,
        "tries": tries,
        "passes": passes,
        "linkages": len(order),
        "linkages_turned": sum(counted.values()),
        "turned": [
            {
                "linkage": kind[0],
                "donor": kind[1],
                "acceptor": kind[2],
                "phi": turn[0],
                "psi": turn[1],
                "count": count,
            }
            for (kind, turn), count in counted.items()
        ],
    }


def _coil_record(
    coil: Coil,
    tries: int,
    residues: Sequence[ResidueDef],
    coords: Sequence[dict[str, Array]],
    removed: Sequence[set[str]],
) -> dict[str, object]:
    """What the log says about a coil: its settings and its size."""
    centres = np.array(
        [
            np.mean([xyz[name] for name in _heavy(residue, gone)], axis=0)
            for residue, xyz, gone in zip(residues, coords, removed)
        ]
    )
    atoms = np.array(
        [
            xyz[name]
            for residue, xyz, gone in zip(residues, coords, removed)
            for name in _heavy(residue, gone)
        ]
    )
    gyration = float(np.sqrt(((atoms - atoms.mean(axis=0)) ** 2).sum(axis=1).mean()))
    return {
        "spread": coil.spread,
        "clearance": coil.clearance,
        "seed": coil.seed,
        "tries": tries,
        "radius_of_gyration": round(gyration, 2),
        "end_to_end": round(float(np.linalg.norm(centres[0] - centres[-1])), 2),
    }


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
