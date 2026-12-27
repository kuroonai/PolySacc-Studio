"""The functionalization engine.

A run is a list of steps. Each step names a modification, says where it may
go (scope), how many sites to modify (target) and how to spread them
(pattern). Sites are found from the definitions, so nothing here depends on
the kind of polysaccharide.
"""

from __future__ import annotations

import itertools
from collections.abc import Iterator, Sequence
from dataclasses import asdict, dataclass, field
from typing import Any, Literal

import numpy as np
from numpy.typing import NDArray

from polysacc.chem.exposure import (
    accessible_area,
    envelope_area,
    exposure,
    face_area,
    sphere_points,
)
from polysacc.core.cancel import checkpoint
from polysacc.core.cell import cell_matrix, reciprocal
from polysacc.core.elements import atomic_weight
from polysacc.core.geometry import place_atoms, unit
from polysacc.core.neighbors import Cloud, Grid
from polysacc.core.system import System
from polysacc.defs.loader import Registry
from polysacc.defs.models import ModificationDef

Array = NDArray[np.float64]
Hkl = tuple[int, int, int]
SiteKey = tuple[int, int, str]  # chain index, residue number, site label

ROTOR_STEPS = 12
ENVIRONMENT_REACH = 7.0  # angstrom around the attachment atom


@dataclass(frozen=True)
class Scope:
    """Where a modification may go.

    positions
        Site labels, for example ``("O6",)`` or ``("O2", "O3")``. None: any.
    location
        ``surface`` (solvent-exposed sites), ``bulk`` (buried sites) or ``any``.
        A site is exposed when at least ``min_exposure`` of the probe sphere
        around its oxygen is accessible (see :mod:`polysacc.chem.exposure`).
    faces
        Miller indices of crystal faces, for example ``((1, 1, 0),)``. A site
        is on a face when it is exposed, its chain belongs to the outermost
        layer of chains in the direction of the face normal (chain centre
        within ``face_depth`` angstrom of the outermost one), and its oxygen
        is on the outer side of its residue: measured along the normal, it
        lies no more than ``face_inset`` angstrom below the centre of the
        residue. The inset keeps hydroxyls that lie in the plane of a flat
        face and drops those that point back into the crystal.
        (1 1 0) and (-1 -1 0) are the two opposite faces. Asking for a face
        the crystal was not cut along selects the edge chains that stick out
        furthest in that direction.
    chains, residue_numbers
        Restrict to chain indices (from 0) or residue numbers within a chain.
    end
        ``reducing`` (last residue of each finite chain) or ``non_reducing``
        (first residue). Chains are stored from the non-reducing end.
    """

    positions: tuple[str, ...] | None = None
    location: Literal["any", "surface", "bulk"] = "any"
    faces: tuple[Hkl, ...] | None = None
    chains: tuple[int, ...] | None = None
    residue_numbers: tuple[int, ...] | None = None
    end: Literal["reducing", "non_reducing"] | None = None
    min_exposure: float = 0.01
    face_depth: float = 1.5
    face_inset: float = 1.0

    def __post_init__(self) -> None:
        if self.location not in ("any", "surface", "bulk"):
            raise ValueError(f"unknown location {self.location!r}")
        if self.end not in (None, "reducing", "non_reducing"):
            raise ValueError(f"unknown end {self.end!r}")
        if self.faces and self.location == "bulk":
            raise ValueError("a scope cannot ask for bulk sites on a crystal face")
        for hkl in self.faces or ():
            if len(hkl) != 3 or not any(hkl):
                raise ValueError(f"{hkl} is not a crystal face")


@dataclass(frozen=True)
class Target:
    """How many sites to modify. Give exactly one field.

    ds
        Degree of substitution added by this step: substituents per residue,
        counted over every residue of the structure that has modifiable sites.
    surface_ds
        Surface degree of substitution added by this step: substituents per
        surface residue (see :func:`surface_residues`), the definition of
        Eyley and Thielemans, Nanoscale 2014, 6, 7764
        (doi:10.1039/C4NR01756K). The scope must be limited to the surface.
        In a step that names crystal faces, the surface residues counted are
        those of the named faces only, so that the value is the coverage of
        the faces the groups go to; otherwise all surface residues of the
        structure are counted.
    fraction
        Share of the sites that are in scope.
    count
        Number of sites.
    sites
        Explicit list of (chain index, residue number, site label).
    """

    ds: float | None = None
    fraction: float | None = None
    count: int | None = None
    sites: tuple[SiteKey, ...] | None = None
    surface_ds: float | None = None

    def __post_init__(self) -> None:
        given = [
            v is not None for v in (self.ds, self.surface_ds, self.fraction, self.count, self.sites)
        ]
        if sum(given) != 1:
            raise ValueError(
                "a target needs exactly one of: ds, surface_ds, fraction, count, sites"
            )
        if self.ds is not None and self.ds < 0:
            raise ValueError("ds cannot be negative")
        if self.surface_ds is not None and self.surface_ds < 0:
            raise ValueError("surface_ds cannot be negative")
        if self.fraction is not None and not 0.0 <= self.fraction <= 1.0:
            raise ValueError("fraction must lie between 0 and 1")
        if self.count is not None and self.count < 0:
            raise ValueError("count cannot be negative")
        if self.sites is not None and len(set(self.sites)) != len(self.sites):
            raise ValueError("the site list names a site twice")


@dataclass(frozen=True)
class Step:
    """One modification applied to one scope.

    pattern
        ``random``: sites drawn at random. ``uniform``: sites spread as evenly
        as possible in space (each new site is the one furthest from those
        already chosen). ``blockwise``: runs of ``block_length`` neighbouring
        residues along the chains. Ignored for an explicit site list.
    """

    modification: str
    target: Target
    scope: Scope = field(default_factory=Scope)
    pattern: Literal["random", "uniform", "blockwise"] = "random"
    block_length: int = 4

    def __post_init__(self) -> None:
        if self.pattern not in ("random", "uniform", "blockwise"):
            raise ValueError(f"unknown pattern {self.pattern!r}")
        if self.block_length < 1:
            raise ValueError("block_length must be at least 1")
        if (
            self.target.surface_ds is not None
            and self.scope.location != "surface"
            and not self.scope.faces
        ):
            raise ValueError(
                "surface_ds counts over the surface residues: "
                "limit the scope to the surface (location surface) or to crystal faces"
            )


@dataclass(frozen=True)
class Counterions:
    """Neutralize charged groups with one ion species placed next to them.

    ``distance`` (ion to the centre of its group) and ``clearance`` (ion to
    any other atom) only set starting positions; they are not force-field
    parameters. Equilibrate before production runs.
    """

    ion: str = "sodium"
    distance: float = 5.0
    clearance: float = 2.5


@dataclass
class StepReport:
    modification: str
    pattern: str
    requested: dict[str, Any]
    target_count: int
    candidates: int
    placed: int
    skipped_for_clashes: int
    shortfall: int
    achieved_ds: float
    sites: list[SiteKey]
    # for a surface_ds amount: the surface residues it was counted over, and
    # the crystal faces they belong to (empty: the whole surface)
    surface_residues: int | None = None
    faces: list[list[int]] = field(default_factory=list)


@dataclass
class Report:
    """What a functionalization run did."""

    seed: int
    min_distance: float
    residues: int
    steps: list[StepReport]
    substituents: int
    degree_of_substitution: float
    ds_by_position: dict[str, float]
    ds_by_modification: dict[str, float]
    charge_before_counterions: int
    counterions: dict[str, int]
    net_charge: int
    # Surface residues of the structure before the run, the substituents that
    # sit on them per surface residue, and the free exposed sites it had.
    surface_residues: int = 0
    surface_ds: float = 0.0
    surface_ds_by_modification: dict[str, float] = field(default_factory=dict)
    # Where every step names crystal faces (``envelope_faces``): the surface
    # residues of those faces alone, and the substituents on them per such residue.
    face_surface_residues: int = 0
    face_surface_ds: float = 0.0
    surface_sites: dict[str, int] = field(default_factory=dict)
    # Per kilogram of the modified polymer, without counterions or solvent.
    content_mmol_per_kg: dict[str, float] = field(default_factory=dict)
    # Mass per cent, in the modified polymer, of the elements the groups brought in.
    element_wt_percent: dict[str, float] = field(default_factory=dict)
    # Solvent-accessible area of the polymer before the run, and the charge of
    # the polymer after it (without counterions) per that area.
    surface_area_nm2: float = 0.0
    surface_charge_e_per_nm2: float = 0.0
    # The same with the area of the smooth outer shape (see envelope_area);
    # zero for a structure that is periodic in all directions. Where every
    # step names crystal faces, it is the area of those faces only, which are
    # then listed in ``envelope_faces``.
    envelope_area_nm2: float = 0.0
    envelope_charge_e_per_nm2: float = 0.0
    envelope_faces: list[list[int]] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    def summary(self) -> str:
        """A short plain-text account of the run."""
        lines = [
            f"seed {self.seed}, residues {self.residues}, "
            f"minimum allowed distance {self.min_distance:.2f} A"
        ]
        for n, step in enumerate(self.steps, start=1):
            lines.append(
                f"step {n}: {step.modification} ({step.pattern}) requested {step.requested}: "
                f"target {step.target_count}, sites in scope {step.candidates}, "
                f"placed {step.placed}, skipped for clashes {step.skipped_for_clashes}, "
                f"shortfall {step.shortfall}, DS {step.achieved_ds:.4f}"
            )
            if step.surface_residues is not None and step.faces:
                faces = " ".join("({} {} {})".format(*hkl) for hkl in step.faces)
                lines.append(
                    f"  note: surface_ds of this step is counted over the "
                    f"{step.surface_residues} surface residues of the faces {faces} it "
                    f"names, not over all {self.surface_residues} surface residues of "
                    "the structure"
                )
        lines.append(
            f"substituents {self.substituents}, degree of substitution "
            f"{self.degree_of_substitution:.4f}"
        )
        for label, table in (
            ("by position", self.ds_by_position),
            ("by modification", self.ds_by_modification),
        ):
            if table:
                lines.append(f"  {label}: " + ", ".join(f"{k} {v:.4f}" for k, v in table.items()))
        lines.append(
            f"surface residues {self.surface_residues}, surface degree of substitution "
            f"{self.surface_ds:.4f} (substituents on surface residues per surface residue, "
            "over the whole surface)"
        )
        if self.face_surface_residues:
            faces = " ".join("({} {} {})".format(*hkl) for hkl in self.envelope_faces)
            lines.append(
                f"  on the faces {faces} that the groups were put on: "
                f"{self.face_surface_residues} surface residues, surface degree of "
                f"substitution {self.face_surface_ds:.4f}"
            )
        extra: tuple[tuple[str, dict[str, Any], str], ...] = (
            ("surface DS by modification", self.surface_ds_by_modification, ""),
            ("free exposed sites before the run", self.surface_sites, ""),
            ("group content", self.content_mmol_per_kg, " mmol/kg"),
            ("elements added", self.element_wt_percent, " wt%"),
        )
        for label, values, unit_ in extra:
            if values:
                lines.append(
                    f"  {label}: " + ", ".join(f"{k} {v:.4g}{unit_}" for k, v in values.items())
                )
        lines.append(
            f"accessible surface area before the run {self.surface_area_nm2:.2f} nm2, "
            f"surface charge density {self.surface_charge_e_per_nm2:+.4f} e/nm2 "
            "(charge before counterions per that area)"
        )
        if self.envelope_area_nm2:
            faces = " ".join("({} {} {})".format(*hkl) for hkl in self.envelope_faces)
            lines.append(
                (
                    f"  per area of the faces {faces} that the groups were put on, of the "
                    "smooth outer shape"
                    if faces
                    else "  per area of the smooth outer shape"
                )
                + f" ({self.envelope_area_nm2:.2f} nm2): "
                f"{self.envelope_charge_e_per_nm2:+.4f} e/nm2"
            )
        lines.append(
            f"charge before counterions {self.charge_before_counterions:+d}, "
            f"counterions {self.counterions or 'none'}, net charge {self.net_charge:+d}"
        )
        return "\n".join(lines)


@dataclass
class _Candidates:
    residue: NDArray[np.int64]
    label: list[str]
    carbon: NDArray[np.int64]
    oxygen: NDArray[np.int64]
    anchor: NDArray[np.int64]
    anchor2: NDArray[np.int64]
    removed: list[list[int]]

    def __len__(self) -> int:
        return len(self.label)

    def take(self, keep: NDArray[np.bool_]) -> _Candidates:
        idx = np.nonzero(keep)[0]
        return _Candidates(
            self.residue[idx],
            [self.label[i] for i in idx],
            self.carbon[idx],
            self.oxygen[idx],
            self.anchor[idx],
            self.anchor2[idx],
            [self.removed[i] for i in idx],
        )


def polymer_residues(system: System, registry: Registry) -> NDArray[np.bool_]:
    """Residues whose definition has modifiable sites."""
    has_sites = {
        str(key): bool(registry.residue(str(key)).sites) for key in np.unique(system.res_defs)
    }
    return np.array([has_sites[str(d)] for d in system.res_defs], dtype=bool)


SURFACE_EXPOSURE = 0.01  # share of the probe sphere, as Scope.min_exposure


def _surface(
    system: System, registry: Registry, min_exposure: float = SURFACE_EXPOSURE
) -> tuple[NDArray[np.bool_], dict[str, int], tuple[float, float]]:
    """Surface residues, the number of free exposed sites per position, and the
    solvent-accessible and convex-hull areas of the polymer in square angstrom."""
    polymer = polymer_residues(system, registry)
    atoms = np.nonzero(polymer[system.resindex])[0]
    fraction, _ = exposure(system, atoms)
    area = (accessible_area(system, atoms, fraction), envelope_area(system, atoms))
    exposed = np.zeros(system.n_atoms, dtype=bool)
    exposed[atoms] = (fraction >= min_exposure) & (system.elements[atoms] != "H")
    surface = np.zeros(system.n_residues, dtype=bool)
    surface[system.resindex[exposed]] = True
    sites: dict[str, int] = {}
    order = np.argsort(system.resindex, kind="stable")
    bounds = np.searchsorted(system.resindex[order], np.arange(system.n_residues + 1))
    for res in np.nonzero(surface)[0].tolist():
        atoms = order[bounds[res] : bounds[res + 1]]
        index = {str(system.names[a]): int(a) for a in atoms}
        taken = system.res_mods[res]
        for label, site in registry.residue(str(system.res_defs[res])).sites.items():
            oxygen = index.get(site.oxygen)
            if label in taken or oxygen is None or site.hydrogen not in index:
                continue
            if exposed[oxygen]:
                sites[label] = sites.get(label, 0) + 1
    return surface, dict(sorted(sites.items())), area


def surface_residues(
    system: System, registry: Registry, min_exposure: float = SURFACE_EXPOSURE
) -> NDArray[np.bool_]:
    """Residues with modifiable sites that lie on the surface.

    A residue is on the surface when at least one of its non-hydrogen atoms is
    accessible to a water-sized probe (:mod:`polysacc.chem.exposure`). In a
    crystal these are the residues of the outer chains, both those whose
    hydroxyl groups point outwards and those in between, and the end residues
    of the inner chains.
    """
    return _surface(system, registry, min_exposure)[0]


def _find_candidates(system: System, mod: ModificationDef, registry: Registry) -> _Candidates:
    """Every free site the modification can chemically go on."""
    starts = np.searchsorted(system.resindex, np.arange(system.n_residues + 1))
    names = system.names.tolist()
    rows: list[tuple[int, str, int, int, int, int, list[int]]] = []
    for res in range(system.n_residues):
        rdef = registry.residue(str(system.res_defs[res]))
        if not rdef.sites:
            continue
        index = {names[a]: a for a in range(int(starts[res]), int(starts[res + 1]))}
        elements = rdef.element_of
        taken = system.res_mods[res]
        for label, site in rdef.sites.items():
            if label in taken:
                continue  # already substituted
            if not all(name in index for name in (site.carbon, site.oxygen, site.hydrogen)):
                continue  # used by a linkage
            carbon_h = [h for h in rdef.hydrogens_on(site.carbon) if h in index]
            if (
                mod.requires_carbon_hydrogens is not None
                and len(carbon_h) != mod.requires_carbon_hydrogens
            ):
                continue
            heavy = [
                p
                for p in rdef.partners(site.carbon)
                if p != site.oxygen and elements[p] != "H" and p in index
            ]
            if not heavy:
                continue
            beyond = [
                p
                for p in rdef.partners(heavy[0])
                if p != site.carbon and elements[p] != "H" and p in index
            ]
            if not beyond:
                continue
            removed = [index[name] for name in mod.removed_names(rdef, label) if name in index]
            rows.append(
                (
                    res,
                    label,
                    index[site.carbon],
                    index[site.oxygen],
                    index[heavy[0]],
                    index[beyond[0]],
                    removed,
                )
            )

    def column(k: int) -> NDArray[np.int64]:
        return np.array([row[k] for row in rows], dtype=np.int64)

    return _Candidates(
        column(0),
        [row[1] for row in rows],
        column(2),
        column(3),
        column(4),
        column(5),
        [row[6] for row in rows],
    )


def face_normal(system: System, hkl: Hkl, registry: Registry) -> Array:
    """Outward unit normal of a crystal face of a built crystal."""
    crystal = system.provenance.get("crystal")
    if not crystal:
        raise ValueError("faces can only be selected on a structure made by the crystal builder")
    cell = registry.crystal(str(crystal)).cell
    lattice = cell_matrix(cell.a, cell.b, cell.c, cell.alpha, cell.beta, cell.gamma)
    normal = unit(np.array(hkl, dtype=float) @ reciprocal(lattice))
    orientation = system.provenance.get("orientation")
    if orientation:  # the crystal was turned when it was built
        normal = normal @ np.array(orientation["rotation"], dtype=float).T
    return normal


def _centroids(xyz: Array, group: NDArray[np.int64], count: int) -> Array:
    total = np.zeros((count, 3))
    np.add.at(total, group, xyz)
    return total / np.maximum(np.bincount(group, minlength=count), 1)[:, None]


def _apply_scope(
    system: System, found: _Candidates, scope: Scope, registry: Registry
) -> _Candidates:
    keep = np.ones(len(found), dtype=bool)
    chain = system.res_chain[found.residue]
    if scope.positions is not None:
        keep &= np.array([label in scope.positions for label in found.label], dtype=bool)
    if scope.chains is not None:
        keep &= np.isin(chain, scope.chains)
    if scope.residue_numbers is not None:
        keep &= np.isin(system.res_seq[found.residue], scope.residue_numbers)
    if scope.end is not None:
        numbers = np.arange(system.n_residues)
        first = np.full(system.n_chains, system.n_residues, dtype=np.int64)
        last = np.full(system.n_chains, -1, dtype=np.int64)
        np.minimum.at(first, system.res_chain, numbers)
        np.maximum.at(last, system.res_chain, numbers)
        wanted = last if scope.end == "reducing" else first
        keep &= (found.residue == wanted[chain]) & ~system.chain_periodic[chain]
    keep_index = np.nonzero(keep)[0]
    found = found.take(keep)
    if (scope.location != "any" or scope.faces) and len(found):
        fraction, _ = exposure(system, found.oxygen)
        exposed = fraction >= scope.min_exposure
        keep = ~exposed if scope.location == "bulk" else exposed
        if scope.faces:
            atom_chain = system.res_chain[system.resindex]
            chain_centre = _centroids(system.xyz, atom_chain, system.n_chains)
            residue_centre = _centroids(system.xyz, system.resindex, system.n_residues)
            polymer_chain = np.zeros(system.n_chains, dtype=bool)
            polymer_chain[system.res_chain[polymer_residues(system, registry)]] = True
            offset = system.xyz[found.oxygen] - residue_centre[found.residue]
            on_face = np.zeros(len(found), dtype=bool)
            for hkl in scope.faces:
                normal = face_normal(system, hkl, registry)
                height = chain_centre @ normal
                top = float(np.max(height[polymer_chain]))
                outer = polymer_chain & (height >= top - scope.face_depth)
                on_face |= outer[chain[keep_index]] & (offset @ normal >= -scope.face_inset)
            keep = exposed & on_face
        found = found.take(keep)
    return found


def _face_residues(
    system: System,
    registry: Registry,
    surface: NDArray[np.bool_],
    faces: Sequence[Hkl],
    depth: float,
) -> NDArray[np.bool_]:
    """The surface residues that belong to the named crystal faces: those in
    the outermost layer of chains of a face (within ``depth`` angstrom of the
    outermost chain along its normal, as in the scope of a step). A residue
    of a chain at a corner of two named faces is counted once."""
    atom_chain = system.res_chain[system.resindex]
    chain_centre = _centroids(system.xyz, atom_chain, system.n_chains)
    polymer_chain = np.zeros(system.n_chains, dtype=bool)
    polymer_chain[system.res_chain[polymer_residues(system, registry)]] = True
    outer = np.zeros(system.n_chains, dtype=bool)
    for hkl in faces:
        height = chain_centre @ face_normal(system, hkl, registry)
        outer |= polymer_chain & (height >= float(np.max(height[polymer_chain])) - depth)
    mask = np.zeros(system.n_residues, dtype=bool)
    mask[: len(surface)] = surface
    return mask & outer[system.res_chain]


def _target_count(target: Target, n_candidates: int, n_polymer: int, n_surface: int) -> int:
    if target.ds is not None:
        return int(np.floor(target.ds * n_polymer + 0.5))
    if target.surface_ds is not None:
        return int(np.floor(target.surface_ds * n_surface + 0.5))
    if target.fraction is not None:
        return int(np.floor(target.fraction * n_candidates + 0.5))
    if target.count is not None:
        return target.count
    return len(target.sites or ())


def _order(
    system: System, found: _Candidates, step: Step, rng: np.random.Generator
) -> Iterator[int]:
    """Candidate indices in the order they should be tried."""
    n = len(found)
    if step.target.sites is not None:
        lookup = {
            (int(system.res_chain[r]), int(system.res_seq[r]), label): i
            for i, (r, label) in enumerate(zip(found.residue.tolist(), found.label))
        }
        for key in step.target.sites:
            wanted = (int(key[0]), int(key[1]), str(key[2]))
            if wanted not in lookup:
                raise ValueError(
                    f"site {wanted} is not available for {step.modification}: it does not "
                    "exist, is already substituted, is used by a linkage, does not suit the "
                    "group, or is outside the scope"
                )
            yield lookup[wanted]
        return
    if n == 0:
        return
    if step.pattern == "random":
        yield from rng.permutation(n).tolist()
    elif step.pattern == "uniform":
        points = system.xyz[found.oxygen]
        current = int(rng.integers(n))
        nearest = np.full(n, np.inf)
        for _ in range(n):
            yield current
            nearest = np.minimum(nearest, np.linalg.norm(points - points[current], axis=1))
            nearest[current] = -1.0
            current = int(np.argmax(nearest))
    else:
        by_residue: dict[int, list[int]] = {}
        for i, r in enumerate(found.residue.tolist()):
            by_residue.setdefault(r, []).append(i)
        done: set[int] = set()
        for start in rng.permutation(n).tolist():
            if start in done:
                continue
            first = int(found.residue[start])
            chain = int(system.res_chain[first])
            for r in range(first, min(first + step.block_length, system.n_residues)):
                if int(system.res_chain[r]) != chain:
                    break
                for i in by_residue.get(r, ()):
                    if i not in done:
                        done.add(i)
                        yield i


def _place_group(
    mod: ModificationDef, roles: dict[str, Array], surroundings: Array, min_distance: float
) -> Array | None:
    """The conformer with the most room, or None if every conformer clashes.

    Every rotor is scanned in ``ROTOR_STEPS`` steps. The score of a conformer
    is its shortest distance to the surroundings; the first of equal scores
    wins, so the choice does not depend on rounding noise.
    """
    rotors = [a.torsion.rotor for a in mod.atoms if a.torsion.rotor is not None]
    n_rotors = max(rotors) + 1 if rotors else 0
    turns = [360.0 * k / ROTOR_STEPS for k in range(ROTOR_STEPS)]
    combos = np.array(list(itertools.product(turns, repeat=n_rotors))).reshape(-1, n_rotors)
    placed: dict[str, Array] = dict(roles)
    columns = []
    for atom in mod.atoms:
        torsion = np.full(combos.shape[0], atom.torsion.offset)
        if atom.torsion.rotor is not None:
            torsion = torsion + combos[:, atom.torsion.rotor]
        bonded, bend, twist = (placed[ref] for ref in atom.refs)
        placed[atom.name] = place_atoms(twist, bend, bonded, atom.distance, atom.angle, torsion)
        columns.append(placed[atom.name])
    conformers = np.stack(columns, axis=1)  # (conformer, atom, 3)
    if surroundings.size == 0:
        return np.asarray(conformers[0], dtype=float)
    gaps = np.linalg.norm(conformers[:, :, None, :] - surroundings[None, None, :, :], axis=3)
    score = np.round(gaps.min(axis=(1, 2)), 6)
    best = int(np.argmax(score))
    if score[best] < min_distance:
        return None
    return np.asarray(conformers[best], dtype=float)


def _run_step(
    system: System,
    step: Step,
    registry: Registry,
    rng: np.random.Generator,
    min_distance: float,
    groups: list[tuple[int, Array, Array]],
    surface: NDArray[np.bool_],
) -> tuple[System, StepReport]:
    mod = registry.modification(step.modification)
    found = _apply_scope(system, _find_candidates(system, mod, registry), step.scope, registry)
    n_polymer = int(polymer_residues(system, registry).sum())
    n_surface = int(surface.sum())
    counted_faces: list[list[int]] = []
    if step.target.surface_ds is not None and step.scope.faces:
        # the coverage of the faces the groups go to, not of the whole surface
        on_faces = _face_residues(
            system, registry, surface, step.scope.faces, step.scope.face_depth
        )
        n_surface = int(on_faces.sum())
        counted_faces = [list(hkl) for hkl in step.scope.faces]
    wanted = _target_count(step.target, len(found), n_polymer, n_surface)

    lattice = system.box.matrix if system.box is not None else None
    periodic = system.box.periodic if system.box is not None else (False, False, False)
    cloud = Cloud(system.xyz, lattice, periodic, margin=ENVIRONMENT_REACH + 2.0)
    grid = Grid(cloud.images, cell=ENVIRONMENT_REACH)
    dead = np.zeros(system.n_atoms, dtype=bool)
    takes_oxygen = "oxygen" in mod.removes

    add_names: list[str] = []
    add_elements: list[str] = []
    add_xyz: list[Array] = []
    add_residue: list[int] = []
    add_bonds: list[tuple[int, int]] = []
    mods: dict[int, dict[str, str]] = {}
    sites: list[SiteKey] = []
    skipped = 0
    for i in _order(system, found, step, rng):
        checkpoint()
        if len(sites) >= wanted:
            break
        label = found.label[i]
        res = int(found.residue[i])
        removed = found.removed[i]
        atom_of = {
            "oxygen": int(found.oxygen[i]),
            "carbon": int(found.carbon[i]),
            "anchor": int(found.anchor[i]),
            "anchor2": int(found.anchor2[i]),
        }
        if takes_oxygen:
            del atom_of["oxygen"]
        roles = {role: system.xyz[a] for role, a in atom_of.items()}
        # Atoms one or two bonds from the group are not contacts.
        attach = atom_of["carbon"] if takes_oxygen else atom_of["oxygen"]
        ignore = {*removed, attach, atom_of["carbon"]}
        if takes_oxygen:
            ignore.add(atom_of["anchor"])
        centre = system.xyz[attach]
        hits = np.array(cloud.near(centre, ENVIRONMENT_REACH), dtype=np.int64)
        owners = cloud.owner[hits]
        hits = hits[~dead[owners] & ~np.isin(owners, list(ignore))]
        around = [cloud.points[hits]] if hits.size else []
        fresh = grid.near(centre, ENVIRONMENT_REACH)
        if fresh:
            around.append(np.array(fresh))
        surroundings = np.vstack(around) if around else np.zeros((0, 3))
        positions = _place_group(mod, roles, surroundings, min_distance)
        if positions is None:
            skipped += 1
            continue
        positions = np.round(positions, 6)
        dead[removed] = True
        template_names = [atom.name for atom in mod.atoms]
        new_index = {name: -(len(add_names) + k + 1) for k, name in enumerate(template_names)}
        for atom, name, xyz in zip(mod.atoms, mod.atom_names(label), positions):
            grid.add(xyz)
            add_names.append(name)
            add_elements.append(atom.element)
            add_xyz.append(xyz)
            add_residue.append(res)
            parent = atom.refs[0]
            partner = atom_of[parent] if parent in atom_of else new_index[parent]
            add_bonds.append((partner, new_index[atom.name]))
        mods.setdefault(res, {})[label] = mod.id
        sites.append((int(system.res_chain[res]), int(system.res_seq[res]), label))
        if mod.net_charge:
            middle = np.mean(positions, axis=0)
            groups.append((mod.net_charge, middle, unit(middle - system.xyz[atom_of["carbon"]])))

    edited = system.edited(dead, add_names, add_elements, add_xyz, add_residue, add_bonds, mods)
    report = StepReport(
        modification=mod.id,
        pattern="exact" if step.target.sites is not None else step.pattern,
        requested={k: v for k, v in asdict(step.target).items() if v is not None},
        target_count=wanted,
        candidates=len(found),
        placed=len(sites),
        skipped_for_clashes=skipped,
        shortfall=wanted - len(sites),
        achieved_ds=len(sites) / n_polymer if n_polymer else 0.0,
        sites=sites,
        surface_residues=n_surface if step.target.surface_ds is not None else None,
        faces=counted_faces,
    )
    return edited, report


def formal_charge(system: System, registry: Registry) -> int:
    """Sum of the formal charges of the residues and of the groups on them."""
    total = 0
    for res in range(system.n_residues):
        total += registry.residue(str(system.res_defs[res])).charge
        for mod_id in system.res_mods[res].values():
            total += registry.modification(mod_id).net_charge
    return total


def _add_counterions(
    system: System,
    spec: Counterions,
    groups: Sequence[tuple[int, Array, Array]],
    registry: Registry,
) -> tuple[System, int]:
    total = sum(charge for charge, _, _ in groups)
    if total == 0:
        return system, 0
    ion = registry.residue(spec.ion)
    if len(ion.atoms) != 1 or ion.charge == 0:
        raise ValueError(f"{spec.ion} is not a single-atom ion with a charge")
    if ion.charge * total > 0:
        raise ValueError(
            f"{spec.ion} (charge {ion.charge:+d}) cannot neutralize a group charge of {total:+d}"
        )
    if abs(total) % abs(ion.charge):
        raise ValueError(
            f"a group charge of {total:+d} cannot be neutralized exactly by ions of charge "
            f"{ion.charge:+d}"
        )
    needed = abs(total) // abs(ion.charge)
    opposite = [g for g in groups if g[0] * ion.charge < 0]
    hosts = [opposite[(k * len(opposite)) // needed] for k in range(needed)]

    lattice = system.box.matrix if system.box is not None else None
    periodic = system.box.periodic if system.box is not None else (False, False, False)
    extras = (0.0, 1.0, 2.0, 4.0)
    cloud = Cloud(system.xyz, lattice, periodic, margin=spec.distance + extras[-1] + 5.0)
    grid = Grid(cloud.images, cell=max(spec.clearance, 5.0))
    sphere = sphere_points()
    positions = []
    for _, centre, outward in hosts:
        order = np.argsort(-np.round(sphere @ outward, 6), kind="stable")
        chosen = None
        for extra, direction in itertools.product(extras, [outward, *sphere[order]]):
            trial = np.round(centre + (spec.distance + extra) * direction, 6)
            if not cloud.near(trial, spec.clearance) and not grid.near(trial, spec.clearance):
                chosen = trial
                break
        if chosen is None:
            raise ValueError("could not find room for a counterion next to a charged group")
        grid.add(chosen)
        positions.append(chosen)
    name, element = ion.atoms[0]
    system = system.with_single_atom_residues(
        ion.id, ion.resname, name, element, np.array(positions), "ION"
    )
    return system, needed


def _charged_residues(system: System, registry: Registry) -> list[tuple[int, Array, Array]]:
    """The charged residues of the polymer as (charge, place, outward direction):
    where a counterion for each belongs. Ions and solvent are not counted."""
    found: list[tuple[int, Array, Array]] = []
    polymer = polymer_residues(system, registry)
    order = np.argsort(system.resindex, kind="stable")
    bounds = np.searchsorted(system.resindex[order], np.arange(system.n_residues + 1))
    for res in np.nonzero(polymer)[0].tolist():
        definition = registry.residue(str(system.res_defs[res]))
        if not definition.charge:
            continue
        atoms = order[bounds[res] : bounds[res + 1]]
        centre = system.xyz[atoms].mean(axis=0)
        carriers = atoms[np.isin(system.names[atoms], definition.charged_atoms)]
        middle = system.xyz[carriers].mean(axis=0) if len(carriers) else centre
        away = middle - centre
        outward = unit(away) if float(np.linalg.norm(away)) > 1e-6 else np.array([0.0, 0.0, 1.0])
        found.append((definition.charge, middle, outward))
    return found


def _substituents(system: System) -> list[dict[str, str]]:
    """The groups of every residue that count as substituents: all but the
    group a sequence ends in (a methyl glycoside is part of the molecule that
    was asked for, not of its degree of substitution)."""
    counted = [dict(entries) for entries in system.res_mods]
    ended = system.provenance.get("end_group")
    if ended and ended.get("added"):
        counted[int(ended["residue"])].pop(str(ended["site"]), None)
    return counted


def functionalize(
    system: System,
    steps: Sequence[Step],
    *,
    seed: int,
    registry: Registry | None = None,
    counterions: Counterions | None = None,
    min_distance: float = 1.5,
) -> tuple[System, Report]:
    """Apply the steps in order; return the new structure and a report.

    ``seed`` fixes every random choice: the same input and seed always give
    the same structure. ``min_distance`` is the smallest allowed distance, in
    angstrom, between an atom of a new group and any atom further than two
    bonds from it; a site where no conformer satisfies it is skipped and
    another site is tried. A site is never substituted twice. The input
    structure is not changed.
    """
    registry = registry or Registry.default()
    rng = np.random.Generator(np.random.PCG64(seed))
    # counterions answer the charged residues of the structure and the groups added
    groups: list[tuple[int, Array, Array]] = _charged_residues(system, registry)
    reports: list[StepReport] = []
    surface, surface_sites, area = _surface(system, registry)
    area_nm2, envelope_nm2 = area[0] / 100.0, area[1] / 100.0
    # where every step names crystal faces, the outer area is that of those faces
    named: list[Hkl] = []
    if steps and all(step.scope.faces for step in steps):
        named = sorted({hkl for step in steps for hkl in step.scope.faces or ()}, reverse=True)
        polymer_atoms = np.nonzero(polymer_residues(system, registry)[system.resindex])[0]
        of_faces = [
            face_area(system, polymer_atoms, face_normal(system, hkl, registry)) for hkl in named
        ]
        if all(of_faces):
            envelope_nm2 = sum(of_faces) / 100.0
        else:  # a face that the outer shape does not have: the whole shape is kept
            named = []
    n_surface = int(surface.sum())
    on_named = (
        _face_residues(system, registry, surface, named, Scope().face_depth)
        if named
        else np.zeros(system.n_residues, dtype=bool)
    )
    elements_before = set(np.unique(system.elements).tolist())
    for step in steps:
        checkpoint()
        system, step_report = _run_step(system, step, registry, rng, min_distance, groups, surface)
        reports.append(step_report)

    n_polymer = int(polymer_residues(system, registry).sum())
    by_position: dict[str, int] = {}
    by_mod: dict[str, int] = {}
    counted = _substituents(system)
    for entries in counted:
        for label, mod_id in entries.items():
            by_position[label] = by_position.get(label, 0) + 1
            by_mod[mod_id] = by_mod.get(mod_id, 0) + 1
    substituents = sum(by_mod.values())
    on_surface: dict[str, int] = {}
    for res in np.nonzero(surface)[0].tolist():
        for mod_id in counted[res].values():
            on_surface[mod_id] = on_surface.get(mod_id, 0) + 1
    per_surface = 1.0 / n_surface if n_surface else 0.0
    n_named = int(on_named.sum())
    groups_on_named = sum(len(counted[res]) for res in np.nonzero(on_named)[0].tolist())
    in_polymer = polymer_residues(system, registry)[system.resindex]
    weights = np.array([atomic_weight(str(e)) for e in system.elements])
    mass = float(weights[in_polymer].sum())  # g/mol
    brought = sorted(set(np.unique(system.elements[in_polymer]).tolist()) - elements_before)
    wt_percent = {
        str(e): 100.0 * float(weights[in_polymer & (system.elements == e)].sum()) / mass
        for e in brought
    }
    before = formal_charge(system, registry)
    placed_ions = 0
    if counterions is not None:
        system, placed_ions = _add_counterions(system, counterions, groups, registry)
    per_residue = 1.0 / n_polymer if n_polymer else 0.0
    report = Report(
        seed=seed,
        min_distance=min_distance,
        residues=n_polymer,
        steps=reports,
        substituents=substituents,
        degree_of_substitution=substituents * per_residue,
        ds_by_position={k: v * per_residue for k, v in sorted(by_position.items())},
        ds_by_modification={k: v * per_residue for k, v in sorted(by_mod.items())},
        charge_before_counterions=before,
        counterions={counterions.ion: placed_ions} if counterions and placed_ions else {},
        net_charge=formal_charge(system, registry),
        surface_residues=n_surface,
        surface_ds=sum(on_surface.values()) * per_surface,
        surface_ds_by_modification={k: v * per_surface for k, v in sorted(on_surface.items())},
        face_surface_residues=n_named,
        face_surface_ds=groups_on_named / n_named if n_named else 0.0,
        surface_sites=surface_sites,
        content_mmol_per_kg={k: 1.0e6 * v / mass for k, v in sorted(by_mod.items())}
        if mass
        else {},
        element_wt_percent=wt_percent,
        surface_area_nm2=area_nm2,
        surface_charge_e_per_nm2=before / area_nm2 if area_nm2 else 0.0,
        envelope_area_nm2=envelope_nm2,
        envelope_charge_e_per_nm2=before / envelope_nm2 if envelope_nm2 else 0.0,
        envelope_faces=[list(hkl) for hkl in named],
    )
    history = list(system.provenance.get("functionalization", []))
    history.append({"seed": seed, "steps": [asdict(s) for s in steps]})
    system.provenance = {**system.provenance, "functionalization": history}
    return system, report


def add_end_group(
    system: System, registry: Registry | None = None, *, min_distance: float = 1.5
) -> System:
    """Put the group that a sequence ends in on the reducing end.

    The builder records an ending such as ``-OME`` in
    ``system.provenance["end_group"]`` and builds the molecule with a
    hydroxyl group there; this adds the modification named in the record at
    that site, as a functionalization step with one exact site. A structure
    without such a record, or with the group in place, is returned as it is.
    """
    pending = system.provenance.get("end_group")
    if not pending or pending.get("added"):
        return system
    res = int(pending["residue"])
    site = (int(system.res_chain[res]), int(system.res_seq[res]), str(pending["site"]))
    step = Step(str(pending["modification"]), Target(sites=(site,)))
    edited, report = functionalize(
        system, [step], seed=0, registry=registry, min_distance=min_distance
    )
    if report.steps[0].placed != 1:
        raise ValueError(
            f"the end group -{pending['ending']} ({pending['modification']}) finds no place "
            f"at {pending['site']} of the reducing end"
        )
    provenance = {**system.provenance, "end_group": {**pending, "added": True}}
    edited.provenance = provenance  # an end group is part of the molecule, not a step of a run
    return edited
