"""CHARMM and NAMD exporter: PSF, extended CRD, a parameter file holding
exactly the parameters the structure uses, and starter input files.

The file formats follow the CHARMM documentation (io.doc for the PSF and
coordinate cards, parmfile.doc for the parameter file;
https://academiccharmm.org/documentation). Numbers stay in the units of the
force field, which are CHARMM's own. Only a CHARMM-family force field can be
written here: the functional forms of other families differ.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np

from polysacc import __version__
from polysacc.core.system import System
from polysacc.core.topology import ImproperParameter, Topology
from polysacc.export.common import (
    LIST_MARGIN,
    SWITCH_WIDTH,
    ExportError,
    Waters,
    check,
    check_cutoff,
    find_waters,
    is_periodic_molecule,
    with_reduced_box,
    write_text,
)


def _require_charmm(topology: Topology) -> None:
    if topology.family != "charmm":
        raise ExportError(
            f"force field {topology.forcefield} belongs to the {topology.family} family; "
            "CHARMM and NAMD files are written for CHARMM-family force fields only. "
            "Use the AMBER or GROMACS exporter"
        )


TITLE_WIDTH = 78


def _title(topology: Topology, what: str) -> list[str]:
    lines = [f"* {what} written by PolySacc Studio {__version__}"]
    # CHARMM stops on a line longer than its command buffer, so the file
    # names are wrapped (found by running the files in CHARMM c51b1)
    line = f"* force field {topology.forcefield}:"
    names = [f.name for f in topology.files]
    for name, end in zip(names, [","] * (len(names) - 1) + [""]):
        if len(line) + len(name) + 2 > TITLE_WIDTH:
            lines.append(line)
            line = "*  "
        line += f" {name}{end}"
    lines.append(line)
    if not topology.complete:
        lines.append(
            "* WARNING: INCOMPLETE TOPOLOGY, written on explicit request. Do not simulate."
        )
    return lines


def _segments(system: System) -> list[str]:
    """Segment name of every atom: the chain identifier. CHARMM finds a
    residue by its segment and number (the image patches do), so no two chains
    may share a name: where chain identifiers repeat, as in a system of several
    components, each later chain of that name is called ``S`` and its number
    in the system instead."""
    ids = [str(c) for c in system.chain_ids.tolist()]
    taken = set(ids)
    seen: set[str] = set()
    for chain, name in enumerate(ids):
        if name in seen:
            number = chain + 1
            while f"S{number}" in taken:
                number += len(ids)
            name = ids[chain] = f"S{number}"
            taken.add(name)
        seen.add(name)
    if any(len(n) > 8 for n in ids):
        raise ExportError("a chain identifier is longer than 8 characters; CHARMM cannot hold it")
    return [ids[c] for c in system.res_chain[system.resindex].tolist()]


def _index_section(count: int, label: str, table: np.ndarray, per_line: int) -> list[str]:
    lines = [f"{count:10d} !{label}"]
    flat = (table.reshape(-1) + 1).tolist()
    width = per_line * table.shape[1]
    for start in range(0, len(flat), width):
        lines.append("".join(f"{v:10d}" for v in flat[start : start + width]))
    if not flat:
        # CHARMM reads one (empty) record for a section with no entries
        lines.append("")
    return [*lines, ""]


def format_psf(system: System, topology: Topology) -> str:
    """An extended-format PSF with atom-type names (the X-PLOR form, which
    CHARMM, NAMD and OpenMM all read)."""
    _require_charmm(topology)
    title = [*_title(topology, "PSF"), "*"]
    lines = ["PSF EXT XPLOR", "", f"{len(title):10d} !NTITLE", *title, ""]
    lines.append(f"{system.n_atoms:10d} !NATOM")
    segments = _segments(system)
    resid = system.res_seq[system.resindex].tolist()
    residue = topology.atom_residue_names.tolist()
    names, types = topology.atom_names.tolist(), topology.types.tolist()
    charges, masses = topology.charges, topology.masses
    for a in range(system.n_atoms):
        lines.append(
            f"{a + 1:10d} {segments[a]:<8s} {resid[a]!s:<8s} {residue[a]:<8s} {names[a]:<8s} "
            f"{types[a]:<6s} {charges[a]:14.6f}{masses[a]:14.6f}{0:8d}"
        )
    lines.append("")
    # rigid water carries a hydrogen-hydrogen "bond", which the engines use
    # to hold the molecule rigid (the convention of the CHARMM water residues)
    waters = find_waters(system, topology)
    bonds = np.vstack([topology.bonds.reshape(-1, 2), waters.atoms[:, 1:]])
    lines += _index_section(len(bonds), "NBOND: bonds", bonds, 4)
    lines += _index_section(len(topology.angles), "NTHETA: angles", topology.angles, 3)
    lines += _index_section(len(topology.dihedrals), "NPHI: dihedrals", topology.dihedrals, 2)
    lines += _index_section(len(topology.impropers), "NIMPHI: impropers", topology.impropers, 2)
    lines += [f"{0:10d} !NDON: donors", "", "", f"{0:10d} !NACC: acceptors", "", ""]
    # no explicit non-bonded exclusions: one zero per atom
    lines += [f"{0:10d} !NNB", ""]
    zeros = [0] * system.n_atoms
    for start in range(0, len(zeros), 8):
        lines.append("".join(f"{v:10d}" for v in zeros[start : start + 8]))
    lines.append("")
    # one group per residue: first atom (from 0), 1 neutral or 2 charged, 0
    first = np.searchsorted(system.resindex, np.arange(system.n_residues))
    kind = np.where(np.abs(topology.residue_charges) > 1e-6, 2, 1)
    lines.append(f"{system.n_residues:10d}{0:10d} !NGRP NST2")
    groups = [v for f, k in zip(first.tolist(), kind.tolist()) for v in (f, k, 0)]
    for start in range(0, len(groups), 9):
        lines.append("".join(f"{v:10d}" for v in groups[start : start + 9]))
    lines += ["", f"{0:10d}{0:10d} !NUMLP NUMLPH", "", f"{0:10d} !NCRTERM: cross-terms", "", ""]
    return "\n".join(lines)


def _mass_lines(topology: Topology) -> list[str]:
    """One MASS line per atom type in use, numbered alike in every file."""
    lines = []
    for number, name in enumerate(sorted(topology.nonbonded), start=1):
        first = int(np.nonzero(topology.types == name)[0][0])
        lines.append(f"MASS {number:5d} {name:<6s} {topology.masses[first]:10.5f}")
    return lines


def format_rtf(topology: Topology, patches: ImagePatches | None = None) -> str:
    """A topology file that declares the atom types and their masses and, for
    chains bonded across the box, the image patches.

    CHARMM needs the types declared before it reads the parameters; the
    structure itself comes from the PSF, so no residue is written.
    """
    lines = [*_title(topology, "atom types"), "*", "   36  1", ""]
    lines += _mass_lines(topology)
    if patches is not None:
        lines += patches.residues
    lines += ["", "END", ""]
    return "\n".join(lines)


@dataclass(frozen=True)
class ImagePatches:
    """What CHARMM needs for bonds between atoms and periodic images of atoms.

    CHARMM does not take the nearest image for bonded terms. Every bond,
    angle, dihedral and improper that crosses the box is therefore left out of
    the PSF (``topology`` here is the one without them) and declared in a
    patch residue (``residues``, for the RTF), which an ``IMPATCH`` command
    (``commands``) applies between a residue and a residue of a named image
    (CHARMM documentation, images.info, "Image Structure File Patching").
    """

    topology: Topology
    residues: list[str]
    commands: list[str]


def _image_code(shift: int) -> str:
    """One lattice shift in CHARMM's image names (crystl.info: ``Z0N1P2R3``)."""
    return "Z0" if shift == 0 else f"P{shift}" if shift > 0 else f"N{-shift}"


def image_patches(system: System, topology: Topology) -> ImagePatches | None:
    """Image patches for a structure with bonds across the box, else ``None``."""
    if system.box is None or not is_periodic_molecule(system):
        return None
    cell = np.asarray(system.box.matrix, dtype=float)
    fractional = np.asarray(system.xyz, dtype=float) @ np.linalg.inv(cell)

    def offsets(atoms: list[int], bonded: list[tuple[int, int]]) -> list[tuple[int, ...]]:
        # the image of each atom that the term uses, relative to its first atom
        found = {atoms[0]: np.zeros(3, dtype=int)}
        for a, b in bonded:
            found[b] = found[a] - np.round(fractional[b] - fractional[a]).astype(int)
        return [tuple(found[a].tolist()) for a in atoms]

    Bonded = Callable[[list[int]], list[tuple[int, int]]]
    kinds: list[tuple[str, str, Bonded]] = [
        ("BOND", "bonds", lambda t: [(t[0], t[1])]),
        ("ANGL", "angles", lambda t: [(t[0], t[1]), (t[1], t[2])]),
        ("DIHE", "dihedrals", lambda t: [(t[0], t[1]), (t[1], t[2]), (t[2], t[3])]),
        ("IMPR", "impropers", lambda t: [(t[0], t[1]), (t[0], t[2]), (t[0], t[3])]),
    ]
    names = topology.atom_names.tolist()
    resindex = system.resindex
    kept: dict[str, np.ndarray] = {}
    crossing: dict[tuple[int, int, tuple[int, ...]], list[str]] = {}
    for keyword, field, bonded in kinds:
        table = np.asarray(getattr(topology, field))
        table = table.reshape(-1, 2) if field == "bonds" else table
        keep = np.ones(len(table), dtype=bool)
        for row, atoms in enumerate(table.tolist()):
            images = offsets(atoms, bonded(atoms))
            distinct = sorted(set(images))
            if len(distinct) == 1:
                continue
            keep[row] = False
            first, second = distinct[0], distinct[-1]
            residues = {image: {int(resindex[a]) for a, i in zip(atoms, images) if i == image}
                        for image in distinct}  # fmt: skip
            shift = tuple(int(b - a) for a, b in zip(first, second))
            if (
                len(distinct) > 2
                or max(map(abs, shift)) > 1
                or any(len(r) != 1 for r in residues.values())
            ):
                raise ExportError(
                    "a bonded term spans more than two periodic images, or more than two "
                    "residues: the box is too small for CHARMM image patches. Use the NAMD "
                    "input, or build more repeats along the chain"
                )
            label = " ".join(("1" if i == first else "2") + names[a] for a, i in zip(atoms, images))
            key = (next(iter(residues[first])), next(iter(residues[second])), shift)
            crossing.setdefault(key, []).append(f"{keyword} {label}")
        kept[field] = table[keep]
    segments = _segments(system)
    resid = system.res_seq[system.resindex].tolist()
    start = np.searchsorted(resindex, np.arange(system.n_residues)).tolist()
    patch_names: dict[tuple[str, ...], str] = {}
    commands = []
    for (one, two, shift), terms in crossing.items():
        patch = patch_names.setdefault(tuple(sorted(terms)), f"IM{len(patch_names) + 1:02d}")
        a, b = start[one], start[two]
        image = "".join(_image_code(s) for s in shift) + "R1"
        here, there = f"{segments[a]} {resid[a]}", f"{segments[b]} {resid[b]}"
        commands.append(f"impatch {patch} prim {here} {image} {there} noautogen")
    residues_text: list[str] = []
    for terms_key, patch in patch_names.items():
        residues_text += ["", f"PRES {patch} 0.00  ! bond to a periodic image", *terms_key]
    # only the atom tables are reduced: this topology is for the PSF writer
    reduced = replace(
        topology,
        bonds=kept["bonds"],
        angles=kept["angles"],
        dihedrals=kept["dihedrals"],
        impropers=kept["impropers"],
    )
    return ImagePatches(reduced, residues_text, commands)


def charmm_orientation(system: System) -> System:
    """The structure turned so that its box matrix is symmetric.

    CHARMM builds a crystal from the six cell parameters with a symmetric
    matrix of lattice vectors (crystl.info, "The Lattice Coordinate System"),
    where this program, PDB files and the other engines put the first vector
    along x. For a box with right angles the two are the same.
    """
    if system.box is None:
        return system
    cell = np.asarray(system.box.matrix, dtype=float)
    if np.allclose(cell, cell.T, atol=1e-9):
        return system
    # polar decomposition: cell = symmetric @ rotation
    u, _, vt = np.linalg.svd(cell)
    rotation = u @ vt
    return replace(system, xyz=np.asarray(system.xyz, dtype=float) @ rotation.T)


def format_namd_coordinates(system: System) -> bytes:
    """Coordinates as a NAMD binary file: the atom count as a 4-byte integer,
    then x, y, z of every atom as 8-byte reals, little-endian.

    A PDB file holds three decimals, which moved the bond energy NAMD 3.0.3
    printed by up to 1.3 kcal/mol; NAMD takes these in place of the PDB ones.
    """
    count = np.array([system.n_atoms], dtype="<i4").tobytes()
    return count + np.ascontiguousarray(system.xyz, dtype="<f8").tobytes()


def format_crd(system: System, topology: Topology) -> str:
    """Coordinates as an extended CHARMM coordinate card."""
    _require_charmm(topology)
    title = _title(topology, "coordinates")
    turned = charmm_orientation(system)
    if turned is not system:
        title.append("* turned to the orientation CHARMM gives a crystal (symmetric cell matrix)")
        system = turned
    lines = [*title, "*", f"{system.n_atoms:10d}  EXT"]
    segments = _segments(system)
    resid = system.res_seq[system.resindex].tolist()
    residue, names = topology.atom_residue_names.tolist(), topology.atom_names.tolist()
    resindex = system.resindex.tolist()
    for a in range(system.n_atoms):
        x, y, z = system.xyz[a]
        lines.append(
            f"{a + 1:10d}{resindex[a] + 1:10d}  {residue[a]:<8s}  {names[a]:<8s}"
            f"{x:20.10f}{y:20.10f}{z:20.10f}  {segments[a]:<8s}  {resid[a]!s:<8s}{0.0:20.10f}"
        )
    return "\n".join(lines) + "\n"


def _canonical(key: Sequence[str]) -> tuple[str, ...]:
    forward, backward = tuple(key), tuple(reversed(key))
    return min(forward, backward)


def format_prm(topology: Topology, waters: Waters | None = None) -> str:
    """A parameter file with the parameters this structure uses, and no others.

    ``waters`` (from :func:`polysacc.export.common.find_waters`) adds the
    hydrogen-hydrogen distance of rigid water as a bond with no force constant.

    Every entry names its atom types in full, so that it does not depend on
    the wildcard rules of the reader. The non-bonded options are those in the
    header of the CHARMM36 parameter files.
    """
    _require_charmm(topology)
    lines = [*_title(topology, "parameters"), "*", "", "ATOMS", *_mass_lines(topology)]
    used = sorted(topology.nonbonded)

    lines += ["", "BONDS"]
    seen: set[tuple[str, ...]] = set()
    for key, bond in topology.bond_parameters:
        if _canonical(key) not in seen:
            seen.add(_canonical(key))
            lines.append(f"{key[0]:<6s} {key[1]:<6s} {bond.k:12.5f} {bond.b0:10.5f}")
    if waters is not None and len(waters):
        h = waters.hydrogen_type
        lines.append(f"{h:<6s} {h:<6s} {0.0:12.5f} {waters.hh:10.5f} ! rigid water, for SHAKE")

    lines += ["", "ANGLES"]
    seen = set()
    for key, angle in topology.angle_parameters:
        if _canonical(key) in seen:
            continue
        seen.add(_canonical(key))
        text = f"{key[0]:<6s} {key[1]:<6s} {key[2]:<6s} {angle.k:12.5f} {angle.theta0:10.5f}"
        if angle.k_ub != 0.0 or angle.s0 != 0.0:
            text += f" {angle.k_ub:10.5f} {angle.s0:10.5f}"
        lines.append(text)

    lines += ["", "DIHEDRALS"]
    seen = set()
    for key, terms in topology.dihedral_parameters:
        if _canonical(key) in seen:
            continue
        seen.add(_canonical(key))
        for term in terms:
            lines.append(
                f"{key[0]:<6s} {key[1]:<6s} {key[2]:<6s} {key[3]:<6s} "
                f"{term.k:12.5f} {term.n:2d} {term.delta:10.5f}"
            )

    lines += ["", "IMPROPER"]
    seen = set()
    for key, improper in topology.improper_parameters:
        if _canonical(key) in seen or not isinstance(improper, ImproperParameter):
            continue
        seen.add(_canonical(key))
        lines.append(
            f"{key[0]:<6s} {key[1]:<6s} {key[2]:<6s} {key[3]:<6s} "
            f"{improper.k:12.5f}  0 {improper.psi0:10.5f}"
        )

    lines += [
        "",
        "NONBONDED nbxmod  5 atom cdiel fshift vatom vdistance vfswitch -",
        "cutnb 14.0 ctofnb 12.0 ctonnb 10.0 eps 1.0 e14fac 1.0 wmin 1.5",
    ]
    for name in used:
        p = topology.nonbonded[name]
        text = f"{name:<6s} 0.0 {p.epsilon:10.5f} {p.rmin_half:10.5f}"
        if p.epsilon_14 is not None and p.rmin_half_14 is not None:
            text += f" 0.0 {p.epsilon_14:10.5f} {p.rmin_half_14:10.5f}"
        lines.append(text)
    if topology.pairs:
        lines += ["", "NBFIX"]
        for (a, b), pair in sorted(topology.pairs.items()):
            text = f"{a:<6s} {b:<6s} {pair.epsilon:10.5f} {pair.rmin:10.5f}"
            if pair.epsilon_14 is not None and pair.rmin_14 is not None:
                text += f" {pair.epsilon_14:10.5f} {pair.rmin_14:10.5f}"
            lines.append(text)
    return "\n".join([*lines, "", "END", ""])


def _fft_size(length: float) -> int:
    """Smallest grid size with factors 2, 3 and 5 that gives 1 A spacing or finer."""
    n = max(int(np.ceil(length)), 8)
    while True:
        m = n
        for factor in (2, 3, 5):
            while m % factor == 0:
                m //= factor
        if m == 1 and n % 2 == 0:
            return n
        n += 1


def _image_centering(system: System, topology: Topology) -> list[str]:
    """Re-centring by residue, for the segments of one-residue molecules only.

    CHARMM does not use the nearest image for bonds, so a molecule of several
    residues must not be re-centred residue by residue: that pulls its
    residues apart (seen in CHARMM c51b1 as a bond energy of 658 000 kcal/mol
    for a chain in water). Such molecules are left where they are.
    """
    segments = np.array(_segments(system))
    molecule = topology.molecule_of_atom
    lines, left = [], 0
    for segment in dict.fromkeys(segments.tolist()):
        atoms = np.nonzero(segments == segment)[0]
        pairs = np.unique(np.stack([system.resindex[atoms], molecule[atoms]]), axis=1)
        if len(np.unique(pairs[0])) == pairs.shape[1] == len(np.unique(pairs[1])):
            lines.append(f"image byres select segid {segment} end")
        else:
            left += 1
    if left:
        lines.insert(0, f"! {left} segment(s) of molecules with several residues: not re-centred")
    return lines


def _cutoffs(cutoff: float | None) -> tuple[float, float, float]:
    """Switch start, cut-off and list distance (angstrom).

    The default is 10, 12 and 14 A, as in the CHARMM36 parameter files; a
    cut-off given by the user keeps the same two widths.
    """
    check_cutoff(cutoff)
    off = 12.0 if cutoff is None else float(cutoff)
    return off - SWITCH_WIDTH, off, off + LIST_MARGIN


_KINDS = {
    "min": "minimization",
    "nvt": "constant-volume equilibration (100 ps, 300 K)",
    "npt": "constant-pressure equilibration (100 ps, 300 K, 1 atm)",
}


def format_charmm_input(
    system: System,
    topology: Topology,
    name: str,
    patches: ImagePatches | None = None,
    cutoff: float | None = None,
    kind: str = "min",
    only_z: bool = False,
) -> str:
    """A CHARMM input file that reads the files and minimizes (``kind``
    ``min``), or runs 100 ps at 300 K at constant volume (``nvt``) or at
    1 atm (``npt``).

    ``patches`` (from ``image_patches``) is needed for a structure with bonds
    across the box; the input then reads ``name_charmm.psf``. ``cutoff``
    (angstrom) replaces the 12 A of the CHARMM36 parameter files.

    The dynamics use the settings of the GROMACS and AMBER starter files: a
    time step of 2 fs with the bonds to hydrogen held fixed (SHAKE), 300 K
    with the Hoover thermostat, 50 000 steps. ``nvt`` starts from the
    coordinates the minimization wrote, ``npt`` from the restart file of
    ``nvt``. CHARMM changes the lengths of the box that its crystal type
    lets change: for the dynamics a box with right angles is named
    orthorhombic, so each length changes on its own (also in plain water);
    with ``only_z`` (a surface slab) the pistons of x and y have no mass and
    only z changes.
    """
    if kind not in ("min", "nvt", "npt"):
        raise ExportError(f"unknown run kind {kind!r}")
    if kind != "min" and system.box is None:
        raise ExportError("the nvt and npt inputs need a periodic box")
    on, off, reach = _cutoffs(cutoff)
    cuts = f"cutnb {reach:.1f} ctofnb {off:.1f} ctonnb {on:.1f}"
    if patches is None:
        patches = image_patches(system, topology)
    lines = [*_title(topology, f"{_KINDS[kind]} input"), "*", ""]
    lines += [
        f"read rtf card name {name}.rtf",
        f"read para card flex name {name}.prm",
        f"read psf card name {name}{'' if patches is None else '_charmm'}.psf",
        f"read coor card name {name}{'' if kind == 'min' else '_min'}.crd",
        "",
    ]
    if system.box is not None:
        a, b, c, alpha, beta, gamma = system.box.parameters
        shape = f"triclinic {a:.6f} {b:.6f} {c:.6f} {alpha:.6f} {beta:.6f} {gamma:.6f}"
        if kind != "min" and max(abs(angle - 90.0) for angle in (alpha, beta, gamma)) < 1e-6:
            # the crystal type decides which lengths the pressure may change, and
            # the restart file of nvt must name the type that npt uses
            shape = f"orthorhombic {a:.6f} {b:.6f} {c:.6f} 90.0 90.0 90.0"
        nonbonded = [
            f"atom vatom vfswitch {cuts} -",
            "       ewald pmewald kappa 0.34 order 6 "
            f"fftx {_fft_size(a)} ffty {_fft_size(b)} fftz {_fft_size(c)}",
        ]
        lines += [
            f"crystal define {shape}",
            f"crystal build cutoff {reach:.1f} noper 0",
            *_image_centering(system, topology),
        ]
        if patches is not None:
            # The image atoms must exist before a patch can name them. All of
            # them are kept (imall, with a cut-off beyond the box): when the
            # list of image atoms changed during a minimization, CHARMM c51b1
            # lost the exclusions of the patched bonds (172 000 kcal/mol).
            lines += [
                "",
                "! bonds between atoms and periodic images of atoms (see the PRES",
                f"! entries of {name}.rtf); {name}_charmm.psf leaves these terms out.",
                "! Every image atom is kept, so that the list never changes.",
                f"update {nonbonded[0]}",
                f"{nonbonded[1]} -",
                "       cutim 999.0 imall",
                *patches.commands,
                "",
            ]
        lines += [f"energy {nonbonded[0]}", nonbonded[1]]
    else:
        lines.append(f"energy atom vatom vfswitch {cuts}")
    if kind != "min":
        water = " fast" if len(find_waters(system, topology)) else ""
        lines += [
            "",
            "! bonds to hydrogen are held fixed, as the time step of 2 fs needs"
            + ("; water is rigid" if water else ""),
            f"shake bonh param{water}",
            "",
            *([f"open read unit 11 card name {name}_nvt.rst"] if kind == "npt" else []),
            f"open write unit 12 card name {name}_{kind}.rst",
            f"open write unit 13 file name {name}_{kind}.dcd",
        ]
        dynamics = [
            "     nprint 500 iprfrq 5000 ntrfrq 5000 -",
            "     iunwri 12 iuncrd 13 iunvel -1 kunit -1 nsavc 5000 nsavv 0 -",
            "     inbfrq -1 imgfrq -1 -",
        ]
        thermostat = "     hoover reft 300.0 tmass 2000.0 tbath 300.0 firstt 300.0"
        if kind == "nvt":
            lines += [
                "! change iseed for another set of starting velocities",
                "dyna cpt leap start timestep 0.002 nstep 50000 iseed 20261 -",
                "     iunrea -1 -",
                *dynamics,
                thermostat,
            ]
        else:
            if only_z:
                lines += [
                    "! a surface slab: only the piston of z has a mass, so x and y keep the",
                    "! lattice of the crystal",
                    "calc pmass = int ( ?natom * 0.12 )",
                ]
                piston = "pmxx 0.0 pmyy 0.0 pmzz @pmass"
            else:
                lines.append("calc pmass = int ( ?natom * 0.12 )")
                piston = "pmass @pmass"
            lines += [
                "dyna cpt leap restart timestep 0.002 nstep 50000 -",
                "     iunrea 11 -",
                *dynamics,
                f"     pcons pint pref 1.0 {piston} pgamma 20.0 -",
                thermostat,
            ]
        lines += [f"write coor card name {name}_{kind}.crd", "stop", ""]
        return "\n".join(lines)
    if len(find_waters(system, topology)):
        lines += ["", "! for dynamics, hold water rigid: shake bonh param fast"]
    lines += [
        "",
        "mini sd nstep 500",
        "mini abnr nstep 500",
        f"write coor card name {name}_min.crd",
        "stop",
        "",
    ]
    return "\n".join(lines)


def format_namd_input(
    system: System,
    topology: Topology,
    name: str,
    cutoff: float | None = None,
    kind: str = "min",
    only_z: bool = False,
) -> str:
    """A NAMD configuration that reads the files and minimizes (``kind``
    ``min``), or runs 100 ps at 300 K at constant volume (``nvt``) or at
    1 atm (``npt``).

    The dynamics use the settings of the GROMACS and AMBER starter files: a
    time step of 2 fs with the bonds to hydrogen held fixed, 300 K with the
    Langevin thermostat, 50 000 steps; ``npt`` adds the Langevin piston.
    ``nvt`` starts from what the minimization wrote, ``npt`` from what
    ``nvt`` wrote. With ``only_z`` (a surface slab) the box changes along z
    only; with chains bonded across the box each length changes on its own.
    """
    if kind not in ("min", "nvt", "npt"):
        raise ExportError(f"unknown run kind {kind!r}")
    if kind != "min" and system.box is None:
        raise ExportError("the nvt and npt inputs need a periodic box")
    on, off, reach = _cutoffs(cutoff)
    lines = [f"# {line[2:]}" for line in _title(topology, f"NAMD {_KINDS[kind]} input")]
    start = {"min": name, "nvt": f"{name}_min", "npt": f"{name}_nvt"}[kind]
    lines += [
        f"structure          {name}.psf",
        f"coordinates        {name}.pdb",
        f"binCoordinates     {start}.coor",
        "paraTypeCharmm     on",
        f"parameters         {name}.prm",
        "exclude            scaled1-4",
        "1-4scaling         1.0",
        f"cutoff             {off:.1f}",
        "switching          on",
        "vdwForceSwitching  on",
        f"switchdist         {on:.1f}",
        f"pairlistdist       {reach:.1f}",
    ]
    if kind == "min":
        lines.append("temperature        0")
        if len(find_waters(system, topology)):
            lines += ["rigidBonds         water", "useSettle          on"]
    else:
        lines += [
            "# bonds to hydrogen are held fixed, as the time step of 2 fs needs",
            "rigidBonds         all",
            "useSettle          on",
            "timestep           2.0",
            "langevin           on",
            "langevinDamping    1.0",
            "langevinTemp       300.0",
            "langevinHydrogen   off",
        ]
        if kind == "nvt":
            lines += [
                "# change the seed for another set of starting velocities",
                "temperature        300.0",
                "seed               20261",
            ]
        else:
            lines.append(f"binVelocities      {start}.vel")
    if system.box is not None:
        m = system.box.matrix
        if kind == "min":
            lines += [
                f"cellBasisVector1   {m[0, 0]:.6f} {m[0, 1]:.6f} {m[0, 2]:.6f}",
                f"cellBasisVector2   {m[1, 0]:.6f} {m[1, 1]:.6f} {m[1, 2]:.6f}",
                f"cellBasisVector3   {m[2, 0]:.6f} {m[2, 1]:.6f} {m[2, 2]:.6f}",
            ]
        else:
            lines.append(f"extendedSystem     {start}.xsc")
        lines += [
            "PME                yes",
            "PMEGridSpacing     1.0",
            "wrapAll            off",
        ]
    if kind == "npt":
        lines += [
            "useGroupPressure   yes",
            "langevinPiston        on",
            "langevinPistonTarget  1.01325",
            "langevinPistonPeriod  100.0",
            "langevinPistonDecay   50.0",
            "langevinPistonTemp    300.0",
        ]
        if only_z:
            lines += [
                "# a surface slab: the box changes along z only, so x and y keep the lattice",
                "useFlexibleCell    yes",
                "useConstantArea    yes",
            ]
        elif is_periodic_molecule(system):
            lines += [
                "# chains bonded across the box: each box length changes on its own",
                "useFlexibleCell    yes",
            ]
    lines.append(f"outputName         {name}_{kind}")
    if kind == "min":
        lines += ["minimize           1000", ""]
    else:
        lines += [
            "outputEnergies     500",
            "dcdFreq            5000",
            "run                50000   ;# 100 ps",
            "",
        ]
    return "\n".join(lines)


def _format_pdb(system: System, topology: Topology) -> str:
    """Coordinates for NAMD, with the atom and residue names of the PSF."""
    lines = []
    if system.box is not None:
        a, b, c, alpha, beta, gamma = system.box.parameters
        lines.append(f"CRYST1{a:9.3f}{b:9.3f}{c:9.3f}{alpha:7.2f}{beta:7.2f}{gamma:7.2f} P 1")
    segments = _segments(system)
    resid = system.res_seq[system.resindex].tolist()
    residue, names = topology.atom_residue_names.tolist(), topology.atom_names.tolist()
    elements = system.elements.tolist()
    for a in range(system.n_atoms):
        x, y, z = system.xyz[a]
        name = names[a] if len(names[a]) >= 4 else f" {names[a]}"
        lines.append(
            f"ATOM  {(a + 1) % 100000:5d} {name:<4.4s} {residue[a]:<4.4s} "
            f"{int(resid[a]) % 10000:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00      "
            f"{segments[a]:<4.4s}{elements[a]:>2s}"
        )
    return "\n".join([*lines, "END", ""])


def write_charmm(
    system: System,
    topology: Topology,
    directory: Path | str,
    name: str = "system",
    *,
    allow_incomplete: bool = False,
    cutoff: float | None = None,
    only_z: bool = False,
) -> dict[str, Path]:
    """Write ``name.psf``, ``name.crd``, ``name.pdb``, ``name.rtf``, ``name.prm`` (and
    ``name_charmm.psf`` for a structure with bonds across the box) and the
    starter inputs ``charmm_min.inp`` and ``namd_min.conf``; for a structure
    with a box also ``charmm_nvt.inp``, ``charmm_npt.inp``, ``namd_nvt.conf``
    and ``namd_npt.conf``. ``only_z`` (a surface slab) makes the ``npt``
    inputs change the box along z only.

    The PDB file carries the same coordinates as the CRD file, for NAMD, which
    takes the atom names from it and the full-precision coordinates from
    ``name.coor``.
    """
    check(system, topology, allow_incomplete)
    system = with_reduced_box(system)
    _require_charmm(topology)
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    patches = image_patches(system, topology)
    files = {
        "psf": directory / f"{name}.psf",
        **({"charmm_psf": directory / f"{name}_charmm.psf"} if patches is not None else {}),
        "crd": directory / f"{name}.crd",
        "pdb": directory / f"{name}.pdb",
        "coor": directory / f"{name}.coor",
        "rtf": directory / f"{name}.rtf",
        "prm": directory / f"{name}.prm",
        "charmm": directory / "charmm_min.inp",
        "namd": directory / "namd_min.conf",
    }
    write_text(files["psf"], format_psf(system, topology))
    write_text(files["crd"], format_crd(system, topology))
    write_text(files["pdb"], _format_pdb(system, topology))
    files["coor"].write_bytes(format_namd_coordinates(system))
    if patches is not None:
        write_text(files["charmm_psf"], format_psf(system, patches.topology))
    write_text(files["rtf"], format_rtf(topology, patches))
    write_text(files["prm"], format_prm(topology, find_waters(system, topology)))
    write_text(files["charmm"], format_charmm_input(system, topology, name, patches, cutoff))
    write_text(files["namd"], format_namd_input(system, topology, name, cutoff))
    if system.box is not None:
        for kind in ("nvt", "npt"):
            files[f"charmm_{kind}"] = directory / f"charmm_{kind}.inp"
            files[f"namd_{kind}"] = directory / f"namd_{kind}.conf"
            write_text(
                files[f"charmm_{kind}"],
                format_charmm_input(system, topology, name, patches, cutoff, kind, only_z),
            )
            write_text(
                files[f"namd_{kind}"],
                format_namd_input(system, topology, name, cutoff, kind, only_z),
            )
    return files
