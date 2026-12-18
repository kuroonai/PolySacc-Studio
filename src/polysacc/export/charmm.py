"""CHARMM and NAMD exporter: PSF, extended CRD, a parameter file holding
exactly the parameters the structure uses, and starter input files.

The file formats follow the CHARMM documentation (io.doc for the PSF and
coordinate cards, parmfile.doc for the parameter file;
https://academiccharmm.org/documentation). Numbers stay in the units of the
force field, which are CHARMM's own. Only a CHARMM-family force field can be
written here: the functional forms of other families differ.
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

import numpy as np

from polysacc import __version__
from polysacc.core.system import System
from polysacc.core.topology import ImproperParameter, Topology
from polysacc.export.common import (
    ExportError,
    Waters,
    check,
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
    """Segment name of every atom: the chain identifier."""
    chain = system.chain_ids[system.res_chain[system.resindex]]
    names = [str(c) for c in chain.tolist()]
    if any(len(n) > 8 for n in names):
        raise ExportError("a chain identifier is longer than 8 characters; CHARMM cannot hold it")
    return names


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


def format_rtf(topology: Topology) -> str:
    """A topology file that declares the atom types and their masses only.

    CHARMM needs the types declared before it reads the parameters; the
    structure itself comes from the PSF, so no residue is written.
    """
    lines = [*_title(topology, "atom types"), "*", "   36  1", ""]
    lines += _mass_lines(topology)
    lines += ["", "END", ""]
    return "\n".join(lines)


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
    lines = [*_title(topology, "coordinates"), "*", f"{system.n_atoms:10d}  EXT"]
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


def format_charmm_input(system: System, topology: Topology, name: str) -> str:
    """A CHARMM input file that reads the files and minimizes."""
    lines = [*_title(topology, "minimization input"), "*", ""]
    lines += [
        f"read rtf card name {name}.rtf",
        f"read para card flex name {name}.prm",
        f"read psf card name {name}.psf",
        f"read coor card name {name}.crd",
        "",
    ]
    if system.box is not None:
        a, b, c, alpha, beta, gamma = system.box.parameters
        if is_periodic_molecule(system):
            # without image patches CHARMM takes each such bond at its full
            # length across the box (19 million kcal/mol for a small crystal
            # in CHARMM c51b1), so the input stops instead of running wrongly
            lines += [
                "! Chains in this structure are bonded to their own periodic images.",
                "! CHARMM needs image patches (IMPATCH) for such bonds, and they are not",
                "! written here. Use the NAMD input, which handles bonds across the box.",
                "echo this structure has bonds across the box: use the NAMD input",
                "stop",
                "",
            ]
            return "\n".join(lines)
        lines += [
            f"crystal define triclinic {a:.6f} {b:.6f} {c:.6f} {alpha:.6f} {beta:.6f} {gamma:.6f}",
            "crystal build cutoff 14.0 noper 0",
            *_image_centering(system, topology),
            "energy atom vatom vfswitch cutnb 14.0 ctofnb 12.0 ctonnb 10.0 -",
            "       ewald pmewald kappa 0.34 order 6 "
            f"fftx {_fft_size(a)} ffty {_fft_size(b)} fftz {_fft_size(c)}",
        ]
    else:
        lines.append("energy atom vatom vfswitch cutnb 14.0 ctofnb 12.0 ctonnb 10.0")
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


def format_namd_input(system: System, topology: Topology, name: str) -> str:
    """A NAMD configuration that reads the files and minimizes."""
    lines = [f"# {line[2:]}" for line in _title(topology, "NAMD minimization input")]
    lines += [
        f"structure          {name}.psf",
        f"coordinates        {name}.pdb",
        f"binCoordinates     {name}.coor",
        "paraTypeCharmm     on",
        f"parameters         {name}.prm",
        "exclude            scaled1-4",
        "1-4scaling         1.0",
        "cutoff             12.0",
        "switching          on",
        "vdwForceSwitching  on",
        "switchdist         10.0",
        "pairlistdist       14.0",
        "temperature        0",
    ]
    if len(find_waters(system, topology)):
        lines += ["rigidBonds         water", "useSettle          on"]
    if system.box is not None:
        m = system.box.matrix
        lines += [
            f"cellBasisVector1   {m[0, 0]:.6f} {m[0, 1]:.6f} {m[0, 2]:.6f}",
            f"cellBasisVector2   {m[1, 0]:.6f} {m[1, 1]:.6f} {m[1, 2]:.6f}",
            f"cellBasisVector3   {m[2, 0]:.6f} {m[2, 1]:.6f} {m[2, 2]:.6f}",
            "PME                yes",
            "PMEGridSpacing     1.0",
            "wrapAll            off",
        ]
    lines += [f"outputName         {name}_min", "minimize           1000", ""]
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
) -> dict[str, Path]:
    """Write ``name.psf``, ``name.crd``, ``name.pdb``, ``name.rtf``, ``name.prm`` and the
    starter inputs ``charmm_min.inp`` and ``namd_min.conf``.

    The PDB file carries the same coordinates as the CRD file, for NAMD, which
    takes the atom names from it and the full-precision coordinates from
    ``name.coor``.
    """
    check(system, topology, allow_incomplete)
    system = with_reduced_box(system)
    _require_charmm(topology)
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    files = {
        "psf": directory / f"{name}.psf",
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
    write_text(files["rtf"], format_rtf(topology))
    write_text(files["prm"], format_prm(topology, find_waters(system, topology)))
    write_text(files["charmm"], format_charmm_input(system, topology, name))
    write_text(files["namd"], format_namd_input(system, topology, name))
    return files
