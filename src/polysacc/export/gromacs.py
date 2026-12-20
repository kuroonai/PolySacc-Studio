"""GROMACS exporter: a self-contained topology (.top), coordinates (.gro) and
starter run files (.mdp).

The topology needs no force-field directory: atom types and every bonded
parameter are written into it, converted from the units of the force-field
files (kcal/mol, angstrom, degrees) to those of GROMACS (kJ/mol, nm, degrees).
The functional forms and the conversion factors follow the GROMACS reference
manual, "Topologies" and "Interaction function and force fields"
(https://manual.gromacs.org):

==========================  ==========================================
bond, type 1                V = 1/2 k (b - b0)^2, so k = 2 k_file
angle, type 1               V = 1/2 k (theta - theta0)^2
angle, type 5               the same plus a Urey-Bradley term (CHARMM)
dihedral, type 9            V = k (1 + cos(n phi - phi0)), several terms
improper, type 2            V = 1/2 k (xi - xi0)^2 (CHARMM)
improper, type 4            periodic (AMBER)
Lennard-Jones               sigma = 2 (Rmin/2) / 2^(1/6), combination rule 2
==========================  ==========================================
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from polysacc import __version__
from polysacc.core.elements import ATOMIC_NUMBERS
from polysacc.core.system import System
from polysacc.core.topology import (
    ImproperParameter,
    PeriodicImproperParameter,
    Topology,
)
from polysacc.export.common import (
    AMBER_SCEE,
    AMBER_SCNB,
    KJ_PER_KCAL,
    SWITCH_WIDTH,
    ExportError,
    Waters,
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

_SIGMA = 2.0 / 2.0 ** (1.0 / 6.0) / 10.0  # Rmin/2 in angstrom -> sigma in nm
_BOND_K = 2.0 * KJ_PER_KCAL * 100.0  # kcal/mol/A^2 -> kJ/mol/nm^2, with the factor 1/2
_ANGLE_K = 2.0 * KJ_PER_KCAL


# GROMACS has no run mode without periodic boundaries (grompp of GROMACS 2025:
# "With Verlet lists only full pbc or pbc=xy with walls is supported"). A
# structure without a box is therefore written in an empty rectangular box that
# is this much longer than the structure along each axis, in angstrom, so that
# its periodic images stay beyond the cut-offs of the starter run files.
EMPTY_BOX_MARGIN = 30.0


def format_gro(system: System, topology: Topology, decimals: int = 3) -> str:
    """Coordinates with the residue names of the topology.

    A structure without a box gets an empty box, see ``EMPTY_BOX_MARGIN``, and
    is moved to its middle.
    """
    if decimals < 3:
        raise ExportError("a GRO file needs at least 3 decimals")
    width = decimals + 5
    serial = residue_serial(system, topology)
    lines = [f"PolySacc Studio {__version__}, force field {topology.forcefield}"]
    lines.append(f"{system.n_atoms:5d}")
    nm = system.xyz / 10.0
    if system.box is None and system.n_atoms:  # centred in the empty box
        nm = nm - nm.min(axis=0) + EMPTY_BOX_MARGIN / 20.0
    residue = topology.atom_residue_names.tolist()
    names = system.names.tolist()
    for i in range(system.n_atoms):
        x, y, z = nm[i]
        lines.append(
            f"{serial[i] % 100000:5d}{residue[i]:<5.5}{names[i]:>5.5}{(i + 1) % 100000:5d}"
            f"{x:{width}.{decimals}f}{y:{width}.{decimals}f}{z:{width}.{decimals}f}"
        )
    if system.box is None:
        extent = nm.max(axis=0) - nm.min(axis=0) if system.n_atoms else np.zeros(3)
        lines.append("".join(f"{v + EMPTY_BOX_MARGIN / 10.0:10.5f}" for v in extent))
    else:
        m = system.box.matrix / 10.0
        order = [m[0, 0], m[1, 1], m[2, 2], m[0, 1], m[0, 2], m[1, 0], m[1, 2], m[2, 0], m[2, 1]]
        lines.append("".join(f"{v:10.5f}" for v in order))
    return "\n".join(lines) + "\n"


def _defaults(topology: Topology, scaling: tuple[float | None, float | None]) -> list[str]:
    scee, scnb = scaling
    if topology.family == "charmm":
        # CHARMM does not scale 1-4 interactions (e14fac 1.0 in the parameter
        # files); types with special 1-4 parameters are in [ pairtypes ]
        fudge_lj, fudge_qq = 1.0, 1.0
    else:
        fudge_lj = 1.0 / (scnb if scnb is not None else AMBER_SCNB)
        fudge_qq = 1.0 / (scee if scee is not None else AMBER_SCEE)
    return [
        "[ defaults ]",
        "; nbfunc  comb-rule  gen-pairs  fudgeLJ  fudgeQQ",
        f"  1       2          yes        {fudge_lj:.10g}  {fudge_qq:.10g}",
        "",
    ]


def _atomtypes(system: System, topology: Topology) -> list[str]:
    lines = ["[ atomtypes ]", "; name  at.num  mass  charge  ptype  sigma (nm)  epsilon (kJ/mol)"]
    types = topology.types
    for name in sorted(topology.nonbonded):
        parameter = topology.nonbonded[name]
        first = int(np.nonzero(types == name)[0][0])
        number = ATOMIC_NUMBERS[str(system.elements[first])]
        lines.append(
            f"  {name:<6s} {number:3d} {topology.masses[first]:10.4f}  0.000  A  "
            f"{parameter.rmin_half * _SIGMA:.10e}  {abs(parameter.epsilon) * KJ_PER_KCAL:.10e}"
        )
    return [*lines, ""]


def _pair_tables(topology: Topology, pairs: np.ndarray) -> list[str]:
    """[ nonbond_params ] for pair-specific parameters (CHARMM NBFIX) and
    [ pairtypes ] for the 1-4 pairs whose parameters are not the plain
    combination of the two atom types."""
    lines: list[str] = []
    if topology.pairs:
        lines += ["[ nonbond_params ]", "; i  j  func  sigma (nm)  epsilon (kJ/mol)"]
        for (a, b), pair in sorted(topology.pairs.items()):
            lines.append(
                f"  {a:<6s} {b:<6s} 1  {pair.rmin * _SIGMA / 2.0:.10e}  "
                f"{abs(pair.epsilon) * KJ_PER_KCAL:.10e}"
            )
        lines.append("")
    types = topology.types
    special: dict[tuple[str, str], tuple[float, float]] = {}
    for i, j in pairs.tolist():
        a, b = sorted((str(types[i]), str(types[j])))
        if (a, b) in special:
            continue
        fixed = topology.pairs.get((a, b)) or topology.pairs.get((b, a))
        pa, pb = topology.nonbonded[a], topology.nonbonded[b]
        if fixed is not None:
            epsilon = fixed.epsilon_14 if fixed.epsilon_14 is not None else fixed.epsilon
            rmin = fixed.rmin_14 if fixed.rmin_14 is not None else fixed.rmin
        elif pa.epsilon_14 is not None or pb.epsilon_14 is not None:
            ea = pa.epsilon_14 if pa.epsilon_14 is not None else pa.epsilon
            eb = pb.epsilon_14 if pb.epsilon_14 is not None else pb.epsilon
            ra = pa.rmin_half_14 if pa.rmin_half_14 is not None else pa.rmin_half
            rb = pb.rmin_half_14 if pb.rmin_half_14 is not None else pb.rmin_half
            epsilon, rmin = float(np.sqrt(ea * eb)), ra + rb
        else:
            continue
        special[(a, b)] = (rmin * _SIGMA / 2.0, abs(epsilon) * KJ_PER_KCAL)
    if special:
        lines += ["[ pairtypes ]", "; i  j  func  sigma (nm)  epsilon (kJ/mol)"]
        lines += [
            f"  {a:<6s} {b:<6s} 1  {s:.10e}  {e:.10e}" for (a, b), (s, e) in sorted(special.items())
        ]
        lines.append("")
    return lines


def _split(table: np.ndarray, starts: np.ndarray) -> list[np.ndarray]:
    """Row numbers of ``table`` for each block, by the block of the first atom."""
    if len(table) == 0:
        return [np.zeros(0, dtype=np.int64) for _ in starts]
    block = np.searchsorted(starts, table[:, 0], side="right") - 1
    order = np.argsort(block, kind="stable")
    bounds = np.searchsorted(block[order], np.arange(len(starts) + 1))
    return [order[bounds[k] : bounds[k + 1]] for k in range(len(starts))]


def _molecule(
    system: System,
    topology: Topology,
    start: int,
    stop: int,
    serial: np.ndarray,
    rows: dict[str, np.ndarray],
    pairs: np.ndarray,
    water: Waters | None = None,
) -> str:
    """The sections of one molecule type, without its name.

    A water molecule is written rigid (``[ settles ]``) unless the run file
    defines FLEXIBLE, in which case its bonds and angle are used; this is the
    convention of the water topologies that come with GROMACS.
    """
    charmm = topology.family == "charmm"
    out = ["[ atoms ]", ";  nr  type  resnr  residue  atom  cgnr  charge  mass"]
    # only the atoms of this molecule are turned into lists: with the whole
    # arrays here, a system of many molecules took time with their square
    types = topology.types[start:stop].tolist()
    residue = topology.atom_residue_names[start:stop].tolist()
    names = system.names[start:stop].tolist()
    charges, masses = topology.charges[start:stop].tolist(), topology.masses[start:stop].tolist()
    numbers = (serial[start:stop] - int(serial[start]) + 1).tolist()
    for k in range(stop - start):
        n = k + 1
        out.append(
            f"{n:7d} {types[k]:<6s} {numbers[k]:6d} {residue[k]:<5s} "
            f"{names[k]:<5s} {n:7d} {charges[k]:12.6f} {masses[k]:10.4f}"
        )
    off = start - 1  # atom numbers in a molecule type start at 1
    if water is not None:
        out += [
            "",
            "#ifndef FLEXIBLE",
            "[ settles ]",
            ";  O  func  d(OH) (nm)  d(HH) (nm)",
            f"      1 1 {water.oh / 10.0:.8e} {water.hh / 10.0:.8e}",
            "",
            "[ exclusions ]",
            "      1 2 3",
            "      2 1 3",
            "      3 1 2",
            "#else",
        ]

    out += ["", "[ bonds ]", ";  i  j  func  b0 (nm)  k (kJ/mol/nm^2)"]
    # rows and indices are taken out of the arrays in one step each: reading
    # them element by element is the slow part for a large molecule
    picked = rows["bonds"]
    for (i, j), index in zip(topology.bonds[picked].tolist(), topology.bond_index[picked].tolist()):
        p = topology.bond_parameters[index][1]
        out.append(f"{i - off:7d} {j - off:7d} 1 {p.b0 / 10.0:.8e} {p.k * _BOND_K:.8e}")

    out += ["", "[ pairs ]", ";  i  j  func"]
    out += [f"{i - off:7d} {j - off:7d} 1" for i, j in pairs.tolist()]

    out += ["", "[ angles ]"]
    out.append(
        ";  i  j  k  func  theta0 (deg)  k (kJ/mol/rad^2)" + ("  r13 (nm)  kUB" if charmm else "")
    )
    picked = rows["angles"]
    for (i, j, k), index in zip(
        topology.angles[picked].tolist(), topology.angle_index[picked].tolist()
    ):
        q = topology.angle_parameters[index][1]
        text = f"{i - off:7d} {j - off:7d} {k - off:7d} "
        if charmm:
            text += (
                f"5 {q.theta0:.8e} {q.k * _ANGLE_K:.8e} {q.s0 / 10.0:.8e} {q.k_ub * _BOND_K:.8e}"
            )
        else:
            text += f"1 {q.theta0:.8e} {q.k * _ANGLE_K:.8e}"
        out.append(text)

    out += ["", "[ dihedrals ]", ";  i  j  k  l  func  phi0 (deg)  k (kJ/mol)  n"]
    picked = rows["dihedrals"]
    for (i, j, k, m), index in zip(
        topology.dihedrals[picked].tolist(), topology.dihedral_index[picked].tolist()
    ):
        head = f"{i - off:7d} {j - off:7d} {k - off:7d} {m - off:7d} 9 "
        for term in topology.dihedral_parameters[index][1]:
            out.append(head + f"{term.delta:.8e} {term.k * KJ_PER_KCAL:.8e} {term.n:d}")

    if water is not None:
        out += ["#endif"]
    if len(rows["impropers"]):
        out += ["", "[ dihedrals ]", "; impropers"]
        picked = rows["impropers"]
        for (i, j, k, m), index in zip(
            topology.impropers[picked].tolist(), topology.improper_index[picked].tolist()
        ):
            r = topology.improper_parameters[index][1]
            head = f"{i - off:7d} {j - off:7d} {k - off:7d} {m - off:7d} "
            if isinstance(r, ImproperParameter):
                out.append(head + f"2 {r.psi0:.8e} {r.k * _ANGLE_K:.8e}")
            elif isinstance(r, PeriodicImproperParameter):
                out.append(head + f"4 {r.delta:.8e} {r.k * KJ_PER_KCAL:.8e} {r.n:d}")
    return "\n".join(out) + "\n"


def format_top(system: System, topology: Topology, title: str = "PolySacc structure") -> str:
    """The complete topology as text."""
    pairs = pairs_14(topology)
    scaling = pairs.uniform_scaling()
    blocks = molecule_blocks(topology)
    starts = np.array([b.start for b in blocks], dtype=np.int64)
    split = {
        "bonds": _split(topology.bonds, starts),
        "angles": _split(topology.angles, starts),
        "dihedrals": _split(topology.dihedrals, starts),
        "impropers": _split(topology.impropers, starts),
    }
    pair_rows = _split(pairs.atoms, starts)
    serial = residue_serial(system, topology)
    waters = find_waters(system, topology)
    water_starts = set(waters.atoms[:, 0].tolist())
    for o, h1, h2 in waters.atoms.tolist():
        if (h1, h2) != (o + 1, o + 2):
            raise ExportError("a water molecule must be written as oxygen, hydrogen, hydrogen")

    lines = [
        f"; GROMACS topology written by PolySacc Studio {__version__}",
        f"; force field: {topology.forcefield}, read from the files",
    ]
    lines += [
        f";   {f.name}  SHA-1 {f.sha1}" + ("  (USER-SUPPLIED)" if f.user_supplied else "")
        for f in topology.files
    ]
    lines += ["; cite:"] + [f";   {c}" for c in topology.citations]
    if not topology.complete:
        lines.append(
            "; WARNING: INCOMPLETE TOPOLOGY, written on explicit request. Do not simulate."
        )
    lines.append("")
    lines += _defaults(topology, scaling)
    lines += _atomtypes(system, topology)
    lines += _pair_tables(topology, pairs.atoms)

    bodies: dict[str, str] = {}
    sequence: list[str] = []
    for number, block in enumerate(blocks):
        rows = {kind: split[kind][number] for kind in split}
        body = _molecule(
            system,
            topology,
            block.start,
            block.stop,
            serial,
            rows,
            pairs.atoms[pair_rows[number]],
            waters if block.start in water_starts and block.stop - block.start == 3 else None,
        )
        if body not in bodies:
            # GROMACS tools recognise the solvent by the name SOL
            is_water = block.start in water_starts and "SOL" not in bodies.values()
            bodies[body] = "SOL" if is_water else f"M{len(bodies) + 1}"
            lines += ["[ moleculetype ]", "; name  nrexcl", f"  {bodies[body]}  3", "", body]
        sequence.append(bodies[body])

    lines += ["[ system ]", title, "", "[ molecules ]", "; name  count"]
    run_name, run = None, 0
    for name in [*sequence, None]:
        if name == run_name:
            run += 1
            continue
        if run_name is not None:
            lines.append(f"  {run_name}  {run}")
        run_name, run = name, 1
    return "\n".join(lines) + "\n"


# Run settings. The CHARMM36 values are those the GROMACS manual gives for
# this force field ("Force fields": CHARMM36). For the AMBER family the
# manual names no single set; the values are the usual PME settings with a
# long-range dispersion correction, as AMBER applies by default (vdwmeth = 1).
_NONBONDED = {
    "charmm": """\
cutoff-scheme            = Verlet
coulombtype              = PME
rcoulomb                 = 1.2
vdwtype                  = cutoff
vdw-modifier             = force-switch
rvdw-switch              = 1.0
rvdw                     = 1.2
DispCorr                 = no
""",
    "amber": """\
cutoff-scheme            = Verlet
coulombtype              = PME
rcoulomb                 = 1.0
vdwtype                  = cutoff
rvdw                     = 1.0
DispCorr                 = EnerPres
""",
}


def format_mdp(
    kind: str,
    topology: Topology,
    periodic_molecules: bool,
    empty_box: bool = False,
    cutoff: float | None = None,
    only_z: bool = False,
) -> str:
    """A starter run file: ``em`` (minimization), ``nvt`` or ``npt``.

    ``only_z`` is for a surface slab: in ``npt`` the box may change along z
    only (semi-isotropic coupling with no compressibility in x and y), so that
    the lattice of the crystal is not strained by the pressure coupling.

    ``empty_box`` is for a structure that had no box: plain cut-off
    electrostatics in place of PME, and no pressure coupling. ``cutoff``
    (angstrom) replaces the cut-off of the force field's usual settings; the
    CHARMM-family force switch then starts ``SWITCH_WIDTH`` before it.
    """
    check_cutoff(cutoff)
    head = (
        f"; {kind} starter settings written by PolySacc Studio {__version__}.\n"
        "; Review them for your system before production use.\n"
    )
    common = _NONBONDED[topology.family] + "pbc                      = xyz\n"
    if cutoff is not None:
        for key, value in (
            ("rcoulomb", cutoff),
            ("rvdw-switch", cutoff - SWITCH_WIDTH),
            ("rvdw", cutoff),
        ):
            common = re.sub(
                rf"^({re.escape(key)} +)= .*$", rf"\g<1>= {value / 10.0:.3f}", common, flags=re.M
            )
    if empty_box:
        if kind == "npt":
            raise ExportError("constant pressure needs a filled box: solvate the structure first")
        head += (
            "; The structure has no box. GROMACS cannot run without periodic boundaries,\n"
            "; so the GRO file has an empty box around the structure, large enough that\n"
            "; the periodic images are beyond the cut-off. Electrostatics are a plain\n"
            "; cut-off: interactions beyond it are left out. Solvate the structure\n"
            "; for a real simulation.\n"
        )
        common = common.replace(
            "coulombtype              = PME\n",
            "coulombtype              = Cut-off\n",
        ).replace("DispCorr                 = EnerPres\n", "DispCorr                 = no\n")
    if periodic_molecules:
        common += "periodic-molecules       = yes   ; chains are bonded across the box\n"
    if kind == "em":
        return (
            head
            + "integrator               = steep\nemtol                    = 1000.0\n"
            + ("nsteps                   = 5000\n" + common)
        )
    if kind not in ("nvt", "npt"):
        raise ExportError(f"unknown run kind {kind!r}")
    text = head + (
        "integrator               = md\ndt                       = 0.002\n"
        "nsteps                   = 50000   ; 100 ps\nconstraints              = h-bonds\n"
        "tcoupl                   = v-rescale\ntc-grps                  = System\n"
        "tau-t                    = 0.1\nref-t                    = 300\n"
        "nstxout-compressed       = 5000\nnstenergy                = 500\n"
    )
    if kind == "nvt":
        text += "gen-vel                  = yes\ngen-temp                 = 300\n"
    else:
        # (barostat, coupling type, tau-p, reference pressures, compressibilities)
        if only_z:
            # xy and z: zero keeps x and y fixed
            barostat, scaling, tau = "c-rescale", "semiisotropic", "2.0"
            pressure, compressibility = "1.0 1.0", "0 4.5e-5"
            note = (
                "; A surface slab: the box changes along z only (compressibility 0 in\n"
                "; x and y), so x and y keep the lattice of the crystal.\n"
            )
        elif periodic_molecules:
            # xx yy zz xy xz yz. The c-rescale barostat has no anisotropic form
            # (GROMACS 2025), so Parrinello-Rahman is used; the box angles stay.
            barostat, scaling, tau = "Parrinello-Rahman", "anisotropic", "5.0"
            pressure, compressibility = "1.0 1.0 1.0 0 0 0", "4.5e-5 4.5e-5 4.5e-5 0 0 0"
            note = (
                "; Chains bonded across the box: each box length changes on its own,\n"
                "; the box angles stay (compressibility 0 for xy, xz, yz).\n"
            )
        else:
            barostat, scaling, tau = "c-rescale", "isotropic", "2.0"
            pressure, compressibility, note = "1.0", "4.5e-5", ""
        text += (
            f"continuation             = yes\npcoupl                   = {barostat}\n"
            f"pcoupltype               = {scaling}\ntau-p                    = {tau}\n"
            f"ref-p                    = {pressure}\n"
            f"{note}compressibility          = {compressibility}\n"
        )
    return text + common


def write_gromacs(
    system: System,
    topology: Topology,
    directory: Path | str,
    name: str = "system",
    *,
    decimals: int = 3,
    allow_incomplete: bool = False,
    cutoff: float | None = None,
    only_z: bool = False,
) -> dict[str, Path]:
    """Write ``name.top``, ``name.gro`` and starter ``em/nvt/npt.mdp`` files.

    ``only_z`` (a surface slab) makes ``npt.mdp`` change the box along z only.

    Returns the paths by kind. An incomplete topology is refused unless
    ``allow_incomplete`` is true, and is then marked in the file. A structure
    without a box is written in an empty box (see ``EMPTY_BOX_MARGIN``) and
    gets no ``npt.mdp``.
    """
    check(system, topology, allow_incomplete)
    system = with_reduced_box(system)
    system, topology = arrange_residues(system, topology)
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    periodic = is_periodic_molecule(system)
    files = {
        "top": directory / f"{name}.top",
        "gro": directory / f"{name}.gro",
    }
    empty_box = system.box is None
    kinds = ("em", "nvt") if empty_box else ("em", "nvt", "npt")
    write_text(files["top"], format_top(system, topology))
    write_text(files["gro"], format_gro(system, topology, decimals))
    for kind in kinds:
        files[kind] = directory / f"{kind}.mdp"
        write_text(files[kind], format_mdp(kind, topology, periodic, empty_box, cutoff, only_z))
    return files
