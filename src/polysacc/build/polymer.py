"""Write the sequence of a polysaccharide from a description of it.

A polymer is described by the repeating units of its backbone, their number
and arrangement, and the kinds of side chain with their amounts. The result
is a sequence in the condensed notation, which ``build_glycan`` builds: the
sequence is the record of what was generated, and building it again gives
the same molecule. The same seed gives the same sequence.
"""

from __future__ import annotations

import random
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any, Literal

from polysacc.build.glycan import (
    ENDS,
    SequenceError,
    Unit,
    find_linkage,
    format_sequence,
    parse_fragment,
    parse_sequence,
)
from polysacc.defs.loader import Registry
from polysacc.defs.models import BackboneUnit, BranchDef

Arrangement = Literal["random", "blocks", "alternating"]


class PolymerError(ValueError):
    """The description of a polymer cannot be turned into a sequence."""


@dataclass(frozen=True)
class Polymer:
    """A polysaccharide given by its backbone and its side chains.

    ``backbone`` lists the kinds of repeating unit (``BackboneUnit``) and
    ``length`` is the number of units, of all kinds together. With more than
    one kind, ``arrangement`` places them: ``random`` (the numbers follow the
    shares, the order is drawn with the seed), ``blocks`` (runs of
    ``block_length`` units of one kind, or of the ``block`` of that kind,
    the kinds in turn) or ``alternating`` (the kinds in the order given,
    again and again; the shares are not used). ``branches`` are the kinds
    of side chain (``BranchDef``), added in the order given. ``end`` is the
    ending of the sequence, ``OH`` or ``OME``.
    """

    backbone: tuple[BackboneUnit, ...]
    length: int
    arrangement: Arrangement = "random"
    block_length: int = 4
    branches: tuple[BranchDef, ...] = ()
    end: str = "OH"
    seed: int = 0

    def __post_init__(self) -> None:
        if not self.backbone:
            raise PolymerError("a polymer needs at least one backbone unit")
        if self.length < 1:
            raise PolymerError("the length of a polymer is 1 unit or more")
        if self.block_length < 1:
            raise PolymerError("the block length is 1 or more")
        if self.end not in ENDS:
            known = " or ".join(ENDS)
            raise PolymerError(f"no ending {self.end!r} is known; a sequence ends in {known}")


@dataclass(frozen=True)
class Generated:
    """A generated sequence, its residues and a record of what was placed."""

    sequence: str
    units: list[Unit]
    record: dict[str, Any] = field(default_factory=dict)


def _shares(shares: Sequence[float], total: int) -> list[int]:
    """Whole numbers that add up to ``total`` in the ratio of ``shares``
    (largest remainders first)."""
    whole = sum(shares)
    exact = [share / whole * total for share in shares]
    counts = [int(value) for value in exact]
    by_remainder = sorted(range(len(shares)), key=lambda k: (counts[k] - exact[k], k))
    for k in by_remainder[: total - sum(counts)]:
        counts[k] += 1
    return counts


def _arrange(polymer: Polymer, rng: random.Random) -> list[int]:
    """The kind of every backbone unit, from the non-reducing end."""
    kinds = len(polymer.backbone)
    if kinds == 1:
        return [0] * polymer.length
    if polymer.arrangement == "alternating":
        return [n % kinds for n in range(polymer.length)]
    counts = _shares([unit.share for unit in polymer.backbone], polymer.length)
    if polymer.arrangement == "random":
        order = [kind for kind, count in enumerate(counts) for _ in range(count)]
        rng.shuffle(order)
        return order
    order = []
    left = list(counts)
    while any(left):
        for kind in range(kinds):
            run = min(polymer.backbone[kind].block or polymer.block_length, left[kind])
            order.extend([kind] * run)
            left[kind] -= run
    return order


class _Tree:
    """The residues of a growing molecule."""

    def __init__(self, units: Sequence[Unit]) -> None:
        self.units = list(units)
        self.used: list[set[str]] = [set() for _ in units]
        for unit in units:
            if unit.parent is not None and unit.site is not None:
                self.used[unit.parent].add(unit.site)

    def neighbours(self, n: int) -> list[int]:
        near = [k for k, unit in enumerate(self.units) if unit.parent == n]
        parent = self.units[n].parent
        return near if parent is None else [*near, parent]

    def within(self, start: int, bonds: int, marked: set[int]) -> bool:
        """Whether a residue of ``marked`` is at most ``bonds`` linkages from ``start``."""
        seen, edge = {start}, [start]
        for _ in range(bonds):
            edge = [k for n in edge for k in self._near[n] if k not in seen]
            seen.update(edge)
            if marked & seen:
                return True
        return bool(marked & seen)

    def index_neighbours(self) -> None:
        self._near: list[list[int]] = [[] for _ in self.units]
        for n, unit in enumerate(self.units):
            if unit.parent is not None:
                self._near[n].append(unit.parent)
                self._near[unit.parent].append(n)

    def attach(self, carrier: int, chain: Sequence[Unit]) -> list[int]:
        """Add a side chain (from ``parse_fragment``) to ``carrier``; the
        indices of its residues."""
        offset = len(self.units)
        site = chain[-1].site
        assert site is not None
        for unit in chain:
            if unit.parent is None:
                self.units.append(Unit(unit.residue, parent=carrier, site=site))
            else:
                self.units.append(Unit(unit.residue, parent=unit.parent + offset, site=unit.site))
            self.used.append(set())
        for unit in chain[:-1]:
            if unit.parent is not None and unit.site is not None:
                self.used[unit.parent + offset].add(unit.site)
        self.used[carrier].add(site)
        return list(range(offset, len(self.units)))


def _side_chain(branch: BranchDef, length: int, registry: Registry) -> list[Unit]:
    text = (branch.extension or "") * (length - 1) + branch.link
    try:
        return parse_fragment(text, registry)
    except SequenceError as exc:
        raise PolymerError(f"branch {branch.link}: {exc}") from exc


def _pick(
    branch: BranchDef, eligible: list[int], tree: _Tree, points: set[int], rng: random.Random
) -> list[int]:
    """The residues of ``eligible`` that get a side chain of this kind."""
    if branch.count is not None:
        wanted = branch.count
    else:
        assert branch.fraction is not None
        wanted = round(branch.fraction * len(eligible))
    if wanted > len(eligible):
        raise PolymerError(
            f"branch {branch.link}: {wanted} side chains are asked for, and "
            f"{len(eligible)} residues can carry one"
        )
    if wanted == 0:
        return []
    if branch.pattern == "uniform":
        order = [eligible[int((k + 0.5) * len(eligible) / wanted)] for k in range(wanted)]
        rest = [n for n in eligible if n not in set(order)]
        order += rest  # taken only where the spacing rules out an even place
    else:
        order = list(eligible)
        rng.shuffle(order)
    chosen: list[int] = []
    taken = set(points)
    for n in order:
        if len(chosen) == wanted:
            break
        if branch.spacing and tree.within(n, branch.spacing, taken):
            continue
        chosen.append(n)
        taken.add(n)
    if len(chosen) < wanted:
        raise PolymerError(
            f"branch {branch.link}: only {len(chosen)} of {wanted} side chains fit with "
            f"{branch.spacing} residues between branch points; ask for fewer or a smaller spacing"
        )
    return sorted(chosen)


def generate(polymer: Polymer, registry: Registry | None = None) -> Generated:
    """The sequence of ``polymer``.

    The backbone is written first; its residues are numbered as written,
    from the non-reducing end, and ``positions`` of a branch are these
    numbers. Each kind of side chain is then placed on residues of the
    backbone that have the position free; a fraction is of those residues,
    rounded to the nearest whole number. A kind that names its carrying
    residues (``on``) is also placed on side chains added before it.
    ``record`` in the result lists what was placed.
    """
    registry = registry or Registry.default()
    rng = random.Random(polymer.seed)
    for unit in polymer.backbone:
        try:
            parse_fragment(unit.unit, registry)
        except SequenceError as exc:
            raise PolymerError(f"backbone unit {unit.unit}: {exc}") from exc
    order = _arrange(polymer, rng)
    text = "".join("".join(polymer.backbone[kind].unit.split()) for kind in order)
    cut = text.rindex("-")
    try:
        backbone = parse_sequence(text[: cut + 1] + polymer.end, registry)
    except SequenceError as exc:
        raise PolymerError(f"the backbone cannot be read: {exc}") from exc
    tree = _Tree(backbone)
    points: set[int] = set()
    placed: list[dict[str, Any]] = []
    for branch in polymer.branches:
        low, high = branch.lengths
        link = _side_chain(branch, 1, registry)[-1]
        donor, site = registry.residue(link.residue), link.site
        assert site is not None
        # the backbone carries the side chains; with ``on``, so do the side chains
        # placed before that are of the residues named
        carriers = list(range(len(tree.units) if branch.on is not None else len(backbone)))
        for generation in range(1, branch.generations + 1):
            eligible = []
            for n in carriers:
                residue = registry.residue(tree.units[n].residue)
                if site not in residue.sites or site in tree.used[n]:
                    continue
                if branch.on is not None and residue.id not in branch.on:
                    continue
                eligible.append(n)
            if branch.positions is not None:
                chosen = []
                for number in branch.positions:
                    if not 1 <= number <= len(backbone):
                        raise PolymerError(
                            f"branch {branch.link}: position {number} is not a residue of the "
                            f"backbone (1 to {len(backbone)})"
                        )
                    if number - 1 not in eligible:
                        carrier = tree.units[number - 1].residue
                        raise PolymerError(
                            f"branch {branch.link}: residue {number} ({carrier}) cannot carry "
                            f"it: position {site[1:]} is missing or taken"
                        )
                    chosen.append(number - 1)
            else:
                tree.index_neighbours()
                chosen = _pick(branch, eligible, tree, points, rng)
            added: list[int] = []
            lengths: list[int] = []
            for n in chosen:
                acceptor = registry.residue(tree.units[n].residue)
                try:
                    find_linkage(registry, donor, acceptor, site)
                except SequenceError as exc:
                    raise PolymerError(
                        f"branch {branch.link} on {acceptor.id}: {exc} (limit the carrying "
                        "residues with 'on')"
                    ) from exc
                length = rng.randint(low, high)
                lengths.append(length)
                added.extend(tree.attach(n, _side_chain(branch, length, registry)))
            points.update(chosen)
            placed.append(
                {
                    "link": branch.link,
                    "extension": branch.extension,
                    "generation": generation,
                    "site": site,
                    "can_carry": len(eligible),
                    "placed": len(chosen),
                    "fraction": round(len(chosen) / len(eligible), 4) if eligible else 0.0,
                    "residues": len(added),
                    "lengths": [min(lengths), max(lengths)] if lengths else None,
                }
            )
            carriers = added
            if not carriers:
                break
    sequence = format_sequence(tree.units)
    units = parse_sequence(sequence, registry)
    composition: dict[str, int] = {}
    for built in units:
        composition[built.residue] = composition.get(built.residue, 0) + 1
    record = {
        "seed": polymer.seed,
        "arrangement": polymer.arrangement if len(polymer.backbone) > 1 else None,
        "backbone": [
            {"unit": unit.unit, "share": unit.share, "count": order.count(kind)}
            for kind, unit in enumerate(polymer.backbone)
        ],
        "backbone_units": polymer.length,
        "backbone_residues": len(backbone),
        "branches": placed,
        "branch_points": len(points),
        "residues": len(units),
        "degree_of_branching": round(len(points) / len(units), 4),
        "composition": dict(sorted(composition.items())),
        "sequence": sequence,
    }
    return Generated(sequence, units, record)
