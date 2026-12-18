"""AMBER exporter: parameter-topology file (prmtop), coordinates (inpcrd) and
starter input files.

The prmtop format is the one documented in "AMBER parameter/topology file
specification" (https://ambermd.org/prmtop.pdf) and the inpcrd format in
https://ambermd.org/FileFormats.php. Conventions of the format:

- charges are multiplied by 18.2223, the square root of AMBER's Coulomb
  constant;
- atom indices in the bonded lists are (index from zero) x 3;
- a dihedral whose third atom is negative does not generate a 1-4
  interaction (used for the further terms of a multi-term dihedral and for a
  second dihedral over the same end atoms); a negative fourth atom marks an
  improper;
- Lennard-Jones parameters are stored as A = eps Rmin^12 and
  B = 2 eps Rmin^6 for every pair of atom types.

Only an AMBER-family force field is written. Generalized-Born radii are not
written, so the files are for explicit-solvent or vacuum calculations.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from pathlib import Path

import numpy as np

from polysacc import __version__
from polysacc.core.elements import ATOMIC_NUMBERS
from polysacc.core.system import System
from polysacc.core.topology import PeriodicImproperParameter, Topology
from polysacc.export.common import (
    AMBER_SCEE,
    AMBER_SCNB,
    ExportError,
    arrange_residues,
    check,
    check_cutoff,
    find_waters,
    is_periodic_molecule,
    molecule_blocks,
    pairs_14,
    residue_serial,
    with_reduced_box,
    write_text,
)

CHARGE_FACTOR = 18.2223


def _section(name: str, fmt: str, values: Iterable[object]) -> list[str]:
    """One %FLAG section in the Fortran format ``fmt`` (20a4, 10I8, 5E16.8, 1a80)."""
    items = list(values)
    lines = [f"%FLAG {name}", f"%FORMAT({fmt})"]
    if fmt == "20a4":
        per, cells = 20, [f"{v!s:<4.4s}" for v in items]
    elif fmt.endswith("I8"):
        per, cells = int(fmt[:-2]), [f"{int(v):8d}" for v in items]  # type: ignore[call-overload]
    elif fmt == "5E16.8":
        per, cells = 5, [f"{float(v):16.8E}" for v in items]  # type: ignore[arg-type]
    else:
        per, cells = 1, [f"{v!s:<80s}" for v in items]
    if not cells:
        lines.append("")
    for start in range(0, len(cells), per):
        lines.append("".join(cells[start : start + per]))
    return lines


def _require_amber(system: System, topology: Topology, allow_periodic_bonds: bool) -> None:
    if topology.family != "amber":
        raise ExportError(
            f"force field {topology.forcefield} belongs to the {topology.family} family; AMBER "
            "files are written for AMBER-family force fields only. Use the CHARMM or GROMACS "
            "exporter"
        )
    if is_periodic_molecule(system) and not allow_periodic_bonds:
        raise ExportError(
            "chains in this structure are bonded to their own periodic images. The AMBER "
            "programs compute bonded terms without applying the periodic box, so such a "
            "structure cannot be simulated correctly with them. Build finite chains, or use "
            "the GROMACS, NAMD or LAMMPS exporter (pass allow_periodic_bonds=True to write "
            "the files anyway)"
        )
    for label, names in (("atom", topology.atom_names), ("atom type", topology.types)):
        long = sorted({str(n) for n in names.tolist() if len(str(n)) > 4})
        if long:
            raise ExportError(f"{label} names longer than 4 characters: {', '.join(long)}")


def _unique(parameters: Sequence[tuple[float, ...]]) -> tuple[list[tuple[float, ...]], list[int]]:
    """Distinct parameter tuples and, for each input, its number among them."""
    table: dict[tuple[float, ...], int] = {}
    index = [table.setdefault(p, len(table)) for p in parameters]
    return list(table), index


def format_prmtop(system: System, topology: Topology, *, allow_periodic_bonds: bool = False) -> str:
    """The parameter-topology file as text."""
    _require_amber(system, topology, allow_periodic_bonds)
    n = system.n_atoms
    hydrogen = system.elements == "H"

    # atom types and the Lennard-Jones tables
    type_names = sorted(topology.nonbonded)
    type_number = {name: i for i, name in enumerate(type_names)}
    ntypes = len(type_names)
    eps = np.array([abs(topology.nonbonded[t].epsilon) for t in type_names])
    half = np.array([topology.nonbonded[t].rmin_half for t in type_names])
    acoef, bcoef, parm_index = [], [], [0] * (ntypes * ntypes)
    for j in range(ntypes):
        for i in range(j + 1):
            depth, rmin = float(np.sqrt(eps[i] * eps[j])), float(half[i] + half[j])
            acoef.append(depth * rmin**12)
            bcoef.append(2.0 * depth * rmin**6)
            parm_index[ntypes * i + j] = parm_index[ntypes * j + i] = len(acoef)

    # bonds and angles. Water is written the way LEaP writes it by default
    # (AmberTools 26, leap/src/leap/unit.c, zbUnitIgnoreAngle, FlexibleWater
    # off): the hydrogen-hydrogen distance is a bond and the molecule has no
    # angle term. The AMBER programs need that to hold water rigid.
    rigid = topology.rigid_bonds.tolist()
    rigid_pairs = {(min(i, j), max(i, j)) for i, j in rigid}
    bond_table, bond_of = _unique(
        [(p.k, p.b0) for _, p in topology.bond_parameters]
        + [(p.k, p.b0) for p in topology.rigid_bond_parameters]
    )
    rigid_of = bond_of[len(topology.bond_parameters) :]
    angle_table, angle_of = _unique([(p.k, p.theta0) for _, p in topology.angle_parameters] or [])
    with_h: dict[str, list[int]] = {"bond": [], "angle": [], "dihedral": []}
    without_h: dict[str, list[int]] = {"bond": [], "angle": [], "dihedral": []}
    for (i, j), index in zip(topology.bonds.tolist(), topology.bond_index.tolist()):
        target = with_h if hydrogen[i] or hydrogen[j] else without_h
        target["bond"] += [3 * i, 3 * j, bond_of[index] + 1]
    for (i, j), index in zip(rigid, rigid_of):
        target = with_h if hydrogen[i] or hydrogen[j] else without_h
        target["bond"] += [3 * i, 3 * j, index + 1]
    for (i, j, k), index in zip(topology.angles.tolist(), topology.angle_index.tolist()):
        if (min(i, k), max(i, k)) in rigid_pairs:
            continue
        target = with_h if hydrogen[i] or hydrogen[j] or hydrogen[k] else without_h
        target["angle"] += [3 * i, 3 * j, 3 * k, angle_of[index] + 1]

    # dihedrals: one entry per term
    pairs = pairs_14(topology)
    terms: list[tuple[float, ...]] = []
    entries: list[tuple[int, int, int, int, int]] = []  # i, j, signed k, signed l, term
    counted: set[tuple[int, int]] = set()
    valid = {(int(a), int(b)) for a, b in pairs.atoms.tolist()}

    def add(quad: Sequence[int], parameter: tuple[float, ...], improper: bool, first: bool) -> None:
        i, j, k, m = quad
        if k == 0 or m == 0:  # zero cannot carry a sign: write the dihedral reversed
            i, j, k, m = m, k, j, i
        pair = (min(i, m), max(i, m))
        with_14 = first and not improper and pair in valid and pair not in counted
        if with_14:
            counted.add(pair)
        entries.append((i, j, k if with_14 else -k, -m if improper else m, len(terms)))
        terms.append(parameter)

    for quad, index in zip(topology.dihedrals.tolist(), topology.dihedral_index.tolist()):
        for number, term in enumerate(topology.dihedral_parameters[index][1]):
            scee = term.scee if term.scee is not None else AMBER_SCEE
            scnb = term.scnb if term.scnb is not None else AMBER_SCNB
            add(quad, (term.k, float(term.n), term.delta, scee, scnb), False, number == 0)
    for quad, index in zip(topology.impropers.tolist(), topology.improper_index.tolist()):
        improper = topology.improper_parameters[index][1]
        if not isinstance(improper, PeriodicImproperParameter):
            raise ExportError("harmonic impropers cannot be written to an AMBER prmtop")
        add(
            quad,
            (improper.k, float(improper.n), improper.delta, AMBER_SCEE, AMBER_SCNB),
            True,
            False,
        )
    if counted != valid:
        raise ExportError("internal error: not every 1-4 pair is carried by a dihedral")
    dihedral_table, dihedral_of = _unique(terms)
    for i, j, k, m, term_number in entries:
        target = with_h if hydrogen[[i, j, abs(k), abs(m)]].any() else without_h
        sign_k, sign_m = (-1 if k < 0 else 1), (-1 if m < 0 else 1)
        target["dihedral"] += [
            3 * i, 3 * j, sign_k * 3 * abs(k), sign_m * 3 * abs(m), dihedral_of[term_number] + 1
        ]  # fmt: skip

    # excluded atoms: for each atom, the higher-numbered atoms 1, 2 or 3 bonds away
    excluded: list[set[int]] = [set() for _ in range(n)]
    for i, j in topology.bonds.tolist() + rigid:
        excluded[min(i, j)].add(max(i, j))
    for i, _, k in topology.angles.tolist():
        excluded[min(i, k)].add(max(i, k))
    for i, j in pairs.atoms.tolist():
        excluded[i].add(j)
    excluded_count, excluded_list = [], []
    for found in excluded:
        if found:
            excluded_count.append(len(found))
            excluded_list += [a + 1 for a in sorted(found)]
        else:  # the format wants one entry, zero, for an atom with no exclusions
            excluded_count.append(1)
            excluded_list.append(0)

    # residues
    serial = residue_serial(system, topology)
    starts = np.concatenate([[0], np.nonzero(np.diff(serial))[0] + 1]) if n else np.zeros(0, int)
    labels = topology.atom_residue_names[starts].tolist()
    sizes = np.diff(np.concatenate([starts, [n]]))
    box = system.box
    orthogonal = box is not None and np.allclose(box.matrix, np.diag(np.diag(box.matrix)))
    ifbox = 0 if box is None else (1 if orthogonal else 3)

    counts = {kind: (len(with_h[kind]), len(without_h[kind])) for kind in with_h}
    nbonh, nbona = counts["bond"][0] // 3, counts["bond"][1] // 3
    ntheth, ntheta = counts["angle"][0] // 4, counts["angle"][1] // 4
    nphih, nphia = counts["dihedral"][0] // 5, counts["dihedral"][1] // 5
    pointers = [
        n, ntypes, nbonh, nbona, ntheth, ntheta, nphih, nphia, 0, 0,
        len(excluded_list), len(starts), nbona, ntheta, nphia, len(bond_table), len(angle_table),
        len(dihedral_table), ntypes, 0, 0, 0, 0, 0, 0, 0, 0, ifbox,
        int(sizes.max()) if len(sizes) else 0, 0, 0, 0,
    ]  # fmt: skip

    title = f"PolySacc Studio {__version__}, force field {topology.forcefield}"
    if not topology.complete:
        title = "INCOMPLETE TOPOLOGY - DO NOT SIMULATE. " + title
    elements = system.elements.tolist()
    types = topology.types.tolist()
    # a fixed time stamp: the same input must give the same file everywhere
    lines = ["%VERSION  VERSION_STAMP = V0001.000  DATE = 01/01/00  00:00:00"]
    lines += _section("TITLE", "20a4", [title[i : i + 4] for i in range(0, len(title[:80]), 4)])
    lines += _section("POINTERS", "10I8", pointers)
    lines += _section("ATOM_NAME", "20a4", topology.atom_names.tolist())
    lines += _section("CHARGE", "5E16.8", topology.charges * CHARGE_FACTOR)
    lines += _section("ATOMIC_NUMBER", "10I8", [ATOMIC_NUMBERS[e] for e in elements])
    lines += _section("MASS", "5E16.8", topology.masses)
    lines += _section("ATOM_TYPE_INDEX", "10I8", [type_number[t] + 1 for t in types])
    lines += _section("NUMBER_EXCLUDED_ATOMS", "10I8", excluded_count)
    lines += _section("NONBONDED_PARM_INDEX", "10I8", parm_index)
    lines += _section("RESIDUE_LABEL", "20a4", labels)
    lines += _section("RESIDUE_POINTER", "10I8", (starts + 1).tolist())
    lines += _section("BOND_FORCE_CONSTANT", "5E16.8", [p[0] for p in bond_table])
    lines += _section("BOND_EQUIL_VALUE", "5E16.8", [p[1] for p in bond_table])
    lines += _section("ANGLE_FORCE_CONSTANT", "5E16.8", [p[0] for p in angle_table])
    lines += _section("ANGLE_EQUIL_VALUE", "5E16.8", [np.radians(p[1]) for p in angle_table])
    lines += _section("DIHEDRAL_FORCE_CONSTANT", "5E16.8", [p[0] for p in dihedral_table])
    lines += _section("DIHEDRAL_PERIODICITY", "5E16.8", [p[1] for p in dihedral_table])
    lines += _section("DIHEDRAL_PHASE", "5E16.8", [np.radians(p[2]) for p in dihedral_table])
    lines += _section("SCEE_SCALE_FACTOR", "5E16.8", [p[3] for p in dihedral_table])
    lines += _section("SCNB_SCALE_FACTOR", "5E16.8", [p[4] for p in dihedral_table])
    lines += _section("SOLTY", "5E16.8", [0.0] * ntypes)
    lines += _section("LENNARD_JONES_ACOEF", "5E16.8", acoef)
    lines += _section("LENNARD_JONES_BCOEF", "5E16.8", bcoef)
    lines += _section("BONDS_INC_HYDROGEN", "10I8", with_h["bond"])
    lines += _section("BONDS_WITHOUT_HYDROGEN", "10I8", without_h["bond"])
    lines += _section("ANGLES_INC_HYDROGEN", "10I8", with_h["angle"])
    lines += _section("ANGLES_WITHOUT_HYDROGEN", "10I8", without_h["angle"])
    lines += _section("DIHEDRALS_INC_HYDROGEN", "10I8", with_h["dihedral"])
    lines += _section("DIHEDRALS_WITHOUT_HYDROGEN", "10I8", without_h["dihedral"])
    lines += _section("EXCLUDED_ATOMS_LIST", "10I8", excluded_list)
    lines += _section("HBOND_ACOEF", "5E16.8", [])
    lines += _section("HBOND_BCOEF", "5E16.8", [])
    lines += _section("HBCUT", "5E16.8", [])
    lines += _section("AMBER_ATOM_TYPE", "20a4", types)
    lines += _section("TREE_CHAIN_CLASSIFICATION", "20a4", ["BLA"] * n)
    lines += _section("JOIN_ARRAY", "10I8", [0] * n)
    lines += _section("IROTAT", "10I8", [0] * n)
    if box is not None:
        blocks = molecule_blocks(topology)
        a, b, c, _alpha, beta, _gamma = box.parameters
        # last residue and first molecule of the solvent, when water ends the file
        solute_residues, first_solvent = len(starts), len(blocks) + 1
        water_atoms = find_waters(system, topology).atoms
        if len(water_atoms) and n - int(np.min(water_atoms)) == water_atoms.size:
            first = int(np.min(water_atoms))
            solute_residues = int(np.searchsorted(starts, first))
            first_solvent = next(m for m, blk in enumerate(blocks) if blk.start == first) + 1
        lines += _section("SOLVENT_POINTERS", "3I8", [solute_residues, len(blocks), first_solvent])
        lines += _section("ATOMS_PER_MOLECULE", "10I8", [blk.stop - blk.start for blk in blocks])
        lines += _section("BOX_DIMENSIONS", "5E16.8", [beta, a, b, c])
    return "\n".join(lines) + "\n"


def format_inpcrd(system: System, topology: Topology) -> str:
    """Coordinates, and the box if there is one, as an AMBER restart file."""
    title = f"PolySacc Studio {__version__}, force field {topology.forcefield}"
    lines = [title[:80], f"{system.n_atoms:6d}"]
    flat = system.xyz.reshape(-1).tolist()
    for start in range(0, len(flat), 6):
        lines.append("".join(f"{v:12.7f}" for v in flat[start : start + 6]))
    if system.box is not None:
        lines.append("".join(f"{v:12.7f}" for v in system.box.parameters))
    return "\n".join(lines) + "\n"


def format_mdin(kind: str, system: System, cutoff: float | None = None) -> str:
    """A starter input for sander or pmemd: ``min``, ``nvt`` or ``npt``.

    The cut-off of 8 A is AMBER's default for periodic runs (AMBER Reference
    Manual, &cntrl ``cut``) unless ``cutoff`` (angstrom) is given; without a
    box no cut-off is applied.
    """
    check_cutoff(cutoff)
    periodic = system.box is not None
    cut = f"cut = {8.0 if cutoff is None else cutoff:.1f}" if periodic else "cut = 9999.0"
    head = f"{kind} starter input written by PolySacc Studio {__version__}; review before use\n"
    if kind == "min":
        ntb = 1 if periodic else 0
        return (
            head + f" &cntrl\n  imin = 1, maxcyc = 2000, ncyc = 500,\n  ntb = {ntb}, {cut},\n /\n"
        )
    if kind not in ("nvt", "npt"):
        raise ExportError(f"unknown run kind {kind!r}")
    if not periodic:
        raise ExportError("the nvt and npt inputs need a periodic box")
    text = head + (
        " &cntrl\n  imin = 0, nstlim = 50000, dt = 0.002,\n  ntc = 2, ntf = 2,\n"
        f"  ntt = 3, gamma_ln = 2.0, temp0 = 300.0, ig = -1,\n  {cut},\n"
        "  ntpr = 500, ntwx = 5000,\n"
    )
    if kind == "nvt":
        return text + "  irest = 0, ntx = 1, tempi = 300.0, ntb = 1,\n /\n"
    return text + "  irest = 1, ntx = 5, ntb = 2, ntp = 1, barostat = 2, pres0 = 1.0,\n /\n"


def write_amber(
    system: System,
    topology: Topology,
    directory: Path | str,
    name: str = "system",
    *,
    allow_incomplete: bool = False,
    allow_periodic_bonds: bool = False,
    cutoff: float | None = None,
) -> dict[str, Path]:
    """Write ``name.prmtop``, ``name.inpcrd`` and starter inputs (``min.in``,
    and ``nvt.in``, ``npt.in`` for a periodic structure)."""
    check(system, topology, allow_incomplete)
    system = with_reduced_box(system)
    system, topology = arrange_residues(system, topology)
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    files = {
        "prmtop": directory / f"{name}.prmtop",
        "inpcrd": directory / f"{name}.inpcrd",
        "min": directory / "min.in",
    }
    write_text(
        files["prmtop"], format_prmtop(system, topology, allow_periodic_bonds=allow_periodic_bonds)
    )
    write_text(files["inpcrd"], format_inpcrd(system, topology))
    write_text(files["min"], format_mdin("min", system, cutoff))
    if system.box is not None:
        for kind in ("nvt", "npt"):
            files[kind] = directory / f"{kind}.in"
            write_text(files[kind], format_mdin(kind, system, cutoff))
    return files
