"""LAMMPS exporter: a data file (atom style ``full``), a settings file with
every coefficient, and a starter input that minimizes.

Units are LAMMPS ``real`` (kcal/mol, angstrom, degrees), the units of the
force-field files, so no energy conversion is needed. The styles and their
functional forms are those of the LAMMPS manual (https://docs.lammps.org):

==================  =========================================================
bond harmonic       E = K (r - r0)^2
angle charmm        E = K (theta - theta0)^2 + K_UB (r13 - r_UB)^2  (CHARMM)
angle harmonic      E = K (theta - theta0)^2                        (AMBER)
dihedral charmm     E = K (1 + cos(n phi - d)), d a whole number of degrees;
                    its last coefficient weights the 1-4 interaction of the
                    end atoms
improper harmonic   E = K (chi - chi0)^2                            (CHARMM)
improper cvff       E = K (1 + d cos(n phi)), d = +1 or -1          (AMBER)
pair lj/charmm...   epsilon, sigma, and epsilon, sigma for 1-4 pairs
==================  =========================================================

CHARMM family: 1-4 interactions are computed by the dihedral style (weight 1
on the first dihedral over each pair of end atoms, 0 on the others) with the
special 1-4 Lennard-Jones parameters, and ``special_bonds charmm`` removes
them from the pair style. AMBER family: all dihedral weights are 0 and
``special_bonds`` scales the 1-4 pairs by 1/SCNB and 1/SCEE.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from polysacc import __version__
from polysacc.core.system import System
from polysacc.core.topology import ImproperParameter, PeriodicImproperParameter, Topology
from polysacc.export.common import (
    AMBER_SCEE,
    AMBER_SCNB,
    SWITCH_WIDTH,
    ExportError,
    arrange_residues,
    check,
    check_cutoff,
    find_waters,
    is_periodic_molecule,
    pairs_14,
    with_reduced_box,
    write_text,
)

_SIGMA = 2.0 / 2.0 ** (1.0 / 6.0)  # Rmin/2 -> sigma


def _whole_degrees(value: float, what: str) -> int:
    if abs(value - round(value)) > 1e-6:
        raise ExportError(
            f"{what} has a phase of {value} degrees; the LAMMPS style needs a whole number"
        )
    return round(value)


class _Tables:
    """Numbered coefficient types for the data file."""

    def __init__(self) -> None:
        self.types: dict[str, dict[tuple[object, ...], int]] = {
            "bond": {}, "angle": {}, "dihedral": {}, "improper": {},
        }  # fmt: skip

    def number(self, kind: str, coefficients: tuple[object, ...]) -> int:
        table = self.types[kind]
        return table.setdefault(coefficients, len(table) + 1)


def _build(system: System, topology: Topology) -> tuple[str, str, dict[str, float]]:
    """The data file, the settings file and the 1-4 factors."""
    charmm = topology.family == "charmm"
    pairs = pairs_14(topology)
    scee, scnb = pairs.uniform_scaling()
    tables = _Tables()
    n = system.n_atoms

    type_names = sorted(topology.nonbonded)
    type_number = {name: i + 1 for i, name in enumerate(type_names)}
    types = topology.types.tolist()

    bonds = [
        (tables.number("bond", (p.k, p.b0)), i + 1, j + 1)
        for (i, j), p in (
            (row, topology.bond_parameters[index][1])
            for row, index in zip(topology.bonds.tolist(), topology.bond_index.tolist())
        )
    ]
    angles = []
    for (i, j, k), index in zip(topology.angles.tolist(), topology.angle_index.tolist()):
        q = topology.angle_parameters[index][1]
        angle_values = (q.k, q.theta0, q.k_ub, q.s0) if charmm else (q.k, q.theta0)
        angles.append((tables.number("angle", angle_values), i + 1, j + 1, k + 1))

    valid = {(int(a), int(b)) for a, b in pairs.atoms.tolist()}
    counted: set[tuple[int, int]] = set()
    dihedrals = []
    for (i, j, k, m), index in zip(topology.dihedrals.tolist(), topology.dihedral_index.tolist()):
        key = "-".join(topology.dihedral_parameters[index][0])
        for number, term in enumerate(topology.dihedral_parameters[index][1]):
            pair = (min(i, m), max(i, m))
            weight = 0.0
            if charmm and number == 0 and pair in valid and pair not in counted:
                counted.add(pair)
                weight = 1.0
            phase = _whole_degrees(term.delta, f"dihedral {key}")
            kind = tables.number("dihedral", (term.k, term.n, phase, weight))
            dihedrals.append((kind, i + 1, j + 1, k + 1, m + 1))
    if charmm and counted != valid:
        raise ExportError("internal error: not every 1-4 pair is carried by a dihedral")

    impropers = []
    for (i, j, k, m), index in zip(topology.impropers.tolist(), topology.improper_index.tolist()):
        key, r = topology.improper_parameters[index]
        if isinstance(r, ImproperParameter):
            coefficients: tuple[object, ...] = (r.k, r.psi0)
        elif isinstance(r, PeriodicImproperParameter):
            phase = _whole_degrees(r.delta, f"improper {'-'.join(key)}")
            if phase % 360 not in (0, 180):
                raise ExportError(
                    f"improper {'-'.join(key)} has a phase of {phase} degrees; the LAMMPS "
                    "cvff style holds only 0 and 180"
                )
            coefficients = (r.k, 1 if phase % 360 == 0 else -1, r.n)
        impropers.append((tables.number("improper", coefficients), i + 1, j + 1, k + 1, m + 1))

    # ----------------------------------------------------------- data file
    data = [
        f"LAMMPS data file written by PolySacc Studio {__version__}, "
        f"force field {topology.forcefield}"
        + ("" if topology.complete else " - INCOMPLETE TOPOLOGY, DO NOT SIMULATE"),
        "",
        f"{n} atoms",
        f"{len(bonds)} bonds",
        f"{len(angles)} angles",
        f"{len(dihedrals)} dihedrals",
        f"{len(impropers)} impropers",
        "",
        f"{len(type_names)} atom types",
        f"{len(tables.types['bond'])} bond types",
        f"{len(tables.types['angle'])} angle types",
        f"{len(tables.types['dihedral'])} dihedral types",
        f"{len(tables.types['improper'])} improper types",
        "",
    ]
    xyz = np.asarray(system.xyz, dtype=float)
    if system.box is not None:
        m = system.box.matrix
        data += [
            f"0.0 {m[0, 0]:.8f} xlo xhi",
            f"0.0 {m[1, 1]:.8f} ylo yhi",
            f"0.0 {m[2, 2]:.8f} zlo zhi",
        ]
        if abs(m[1, 0]) > 1e-9 or abs(m[2, 0]) > 1e-9 or abs(m[2, 1]) > 1e-9:
            data.append(f"{m[1, 0]:.8f} {m[2, 0]:.8f} {m[2, 1]:.8f} xy xz yz")
    else:  # a box around the structure; the boundary is not periodic
        low, high = xyz.min(axis=0) - 20.0, xyz.max(axis=0) + 20.0
        data += [f"{low[d]:.6f} {high[d]:.6f} {axis}lo {axis}hi" for d, axis in enumerate("xyz")]
    data += ["", "Masses", ""]
    for name in type_names:
        first = int(np.nonzero(topology.types == name)[0][0])
        data.append(f"{type_number[name]} {topology.masses[first]:.5f}  # {name}")
    data += ["", "Atoms  # full", ""]
    # plain lists: reading the arrays one element at a time is several times slower
    molecule = np.asarray(topology.molecule_of_atom).tolist()
    charges, positions = np.asarray(topology.charges).tolist(), xyz.tolist()
    residue, names = topology.atom_residue_names.tolist(), system.names.tolist()
    for a in range(n):
        x, y, z = positions[a]
        data.append(
            f"{a + 1} {int(molecule[a]) + 1} {type_number[types[a]]} {charges[a]:.6f} "
            f"{x:.6f} {y:.6f} {z:.6f}  # {types[a]} {residue[a]} {names[a]}"
        )
    for title, rows in (("Bonds", bonds), ("Angles", angles), ("Dihedrals", dihedrals),
                        ("Impropers", impropers)):  # fmt: skip
        if rows:
            data += ["", title, ""]
            data += [
                f"{number} " + " ".join(str(v) for v in row) for number, row in enumerate(rows, 1)
            ]

    # ------------------------------------------------------- settings file
    settings = [f"# coefficients written by PolySacc Studio {__version__}"]
    settings += [f"#   {f.name}  SHA-1 {f.sha1}" for f in topology.files]
    for name in type_names:
        p = topology.nonbonded[name]
        text = f"pair_coeff {type_number[name]} {type_number[name]} {abs(p.epsilon):.8f} "
        text += f"{p.rmin_half * _SIGMA:.8f}"
        if charmm and p.epsilon_14 is not None and p.rmin_half_14 is not None:
            text += f" {abs(p.epsilon_14):.8f} {p.rmin_half_14 * _SIGMA:.8f}"
        settings.append(text + f"  # {name}")
    for (first_type, second_type), fixed in sorted(topology.pairs.items()):
        i, j = sorted((type_number[first_type], type_number[second_type]))
        text = f"pair_coeff {i} {j} {abs(fixed.epsilon):.8f} {fixed.rmin * _SIGMA / 2.0:.8f}"
        if fixed.epsilon_14 is not None and fixed.rmin_14 is not None:
            text += f" {abs(fixed.epsilon_14):.8f} {fixed.rmin_14 * _SIGMA / 2.0:.8f}"
        settings.append(text + f"  # {first_type} {second_type} (pair-specific)")
    for style in ("bond", "angle", "dihedral", "improper"):
        for values, number in tables.types[style].items():
            shown = " ".join(f"{v:.8f}" if isinstance(v, float) else str(v) for v in values)
            settings.append(f"{style}_coeff {number} {shown}")

    factors = {"lj": 0.0, "coul": 0.0}
    if not charmm:
        factors = {
            "lj": 1.0 / (scnb if scnb is not None else AMBER_SCNB),
            "coul": 1.0 / (scee if scee is not None else AMBER_SCEE),
        }
    waters = find_waters(system, topology)
    if len(waters):
        o, h1, _ = waters.atoms[0].tolist()
        bond_row = next(r for r, (i, j) in enumerate(topology.bonds.tolist()) if {i, j} == {o, h1})
        angle_row = next(r for r, (_, j, _) in enumerate(topology.angles.tolist()) if j == o)
        factors["water_bond"], factors["water_angle"] = bonds[bond_row][0], angles[angle_row][0]
    return "\n".join(data) + "\n", "\n".join(settings) + "\n", factors


_KINDS = {
    "min": "minimization",
    "nvt": "constant-volume equilibration (100 ps, 300 K)",
    "npt": "constant-pressure equilibration (100 ps, 300 K, 1 atm)",
}


def format_lammps_input(
    system: System,
    topology: Topology,
    name: str,
    factors: dict[str, float],
    water_types: tuple[int, int] | None = None,
    cutoff: float | None = None,
    kind: str = "min",
    only_z: bool = False,
) -> str:
    """A starter input: styles, the data and settings files, and a
    minimization (``kind`` ``min``) or 100 ps at 300 K at constant volume
    (``nvt``) or at 1 atm (``npt``).

    ``cutoff`` (angstrom) replaces the usual cut-off of the force field: 12 A
    with the switch starting 2 A before it for CHARMM36, 10 A for GLYCAM06.

    The dynamics use the settings of the GROMACS and AMBER starter files: a
    time step of 2 fs with the bonds to hydrogen held fixed (``fix shake``,
    which also holds water rigid), 300 K, 50 000 steps. ``nvt`` starts from
    the structure ``in.min`` wrote, ``npt`` from that of ``nvt``. With
    ``only_z`` (a surface slab) the box changes along z only; with chains
    bonded across the box each box length changes on its own.
    """
    check_cutoff(cutoff)
    if kind not in ("min", "nvt", "npt"):
        raise ExportError(f"unknown run kind {kind!r}")
    if kind != "min" and system.box is None:
        raise ExportError("the nvt and npt inputs need a periodic box")
    charmm = topology.family == "charmm"
    periodic = system.box is not None
    lines = [
        f"# {_KINDS[kind]} input written by PolySacc Studio {__version__}; review before use",
        "units           real",
        "atom_style      full",
        f"boundary        {'p p p' if periodic else 'f f f'}",
        "bond_style      harmonic",
        f"angle_style     {'charmm' if charmm else 'harmonic'}",
    ]
    if charmm:
        # force switching between 10 and 12 A, as in the CHARMM36 parameter files
        lines.append("dihedral_style  charmmfsw")
        if len(topology.impropers):
            lines.append("improper_style  harmonic")
        off = 12.0 if cutoff is None else cutoff
        style = "lj/charmmfsw/coul/long" if periodic else "lj/charmmfsw/coul/charmmfsh"
        pair = f"{style} {off - SWITCH_WIDTH:.1f} {off:.1f}"
        lines += [
            f"pair_style      {pair}",
            "pair_modify     mix arithmetic",
            "special_bonds   charmm",
        ]
    else:
        lines.append("dihedral_style  charmm")
        if len(topology.impropers):
            lines.append("improper_style  cvff")
        if periodic:
            pair = f"lj/cut/coul/long {10.0 if cutoff is None else cutoff:.1f}"
        else:
            # no box: every pair is counted, as AMBER does without a box. A
            # truncated, unshifted Coulomb term makes the energy jump at the
            # cut-off and stops the minimizer (seen with LAMMPS 10 Dec 2025).
            xyz = np.asarray(system.xyz, dtype=float)
            reach = float(np.linalg.norm(xyz.max(axis=0) - xyz.min(axis=0))) if len(xyz) else 0.0
            lines.append("# the cut-off is longer than the structure: every pair is counted")
            pair = f"lj/cut/coul/cut {np.ceil(reach) + 1.0:.1f}"
        lines += [
            f"pair_style      {pair}",
            "pair_modify     mix arithmetic" + (" tail yes" if periodic else ""),
            f"special_bonds   lj 0.0 0.0 {factors['lj']:.10g} coul 0.0 0.0 {factors['coul']:.10g}",
        ]
    start = {"min": name, "nvt": f"{name}_min", "npt": f"{name}_nvt"}[kind]
    lines += [f"read_data       {start}.data", f"include         {name}.settings"]
    if periodic and kind != "min":
        lines.append("kspace_style    pppm 1.0e-5")
    if kind != "min":
        # bonds to hydrogen by the mass of hydrogen; the angle of water makes it rigid
        held = "m 1.008" + ("" if water_types is None else f" a {water_types[1]}")
        lines += [
            "# bonds to hydrogen are held fixed, as the time step of 2 fs needs"
            + ("" if water_types is None else "; water is rigid"),
            f"fix             constraints all shake 1.0e-6 200 0 {held}",
            "timestep        2.0",
            "thermo          500",
            "thermo_style    custom step temp pe ke etotal press vol lx ly lz",
        ]
        if kind == "nvt":
            lines += [
                "# change the number 20261 for another set of starting velocities",
                "velocity        all create 300.0 20261 dist gaussian mom yes rot no",
                "fix             thermostat all nvt temp 300.0 300.0 100.0",
            ]
        else:
            if only_z:
                lines.append(
                    "# a surface slab: the box changes along z only, so x and y keep the lattice"
                )
                coupling = "z 1.0 1.0 1000.0"
            elif is_periodic_molecule(system):
                lines.append("# chains bonded across the box: each box length changes on its own")
                coupling = "aniso 1.0 1.0 1000.0"
            else:
                coupling = "iso 1.0 1.0 1000.0"
            lines.append(f"fix             barostat all npt temp 300.0 300.0 100.0 {coupling}")
        lines += [
            "# a text trajectory, which every LAMMPS program can write",
            f"dump            trajectory all custom 5000 {name}_{kind}.lammpstrj "
            "id type x y z ix iy iz",
            "run             50000   # 100 ps",
            f"write_data      {name}_{kind}.data" + (" pair ij" if topology.pairs else ""),
            "",
        ]
        return "\n".join(lines)
    if water_types is not None:
        lines += [
            "# water is flexible during this minimization. For dynamics hold it rigid:",
            f"#   fix rigid_water all shake 1.0e-6 200 0 b {water_types[0]} a {water_types[1]}",
        ]
    if periodic:
        lines.append("kspace_style    pppm 1.0e-5")
    lines += [
        "thermo          50",
        "min_style       cg",
        "minimize        1.0e-6 1.0e-8 2000 20000",
        f"write_data      {name}_min.data" + (" pair ij" if topology.pairs else ""),
        "",
    ]
    return "\n".join(lines)


def write_lammps(
    system: System,
    topology: Topology,
    directory: Path | str,
    name: str = "system",
    *,
    allow_incomplete: bool = False,
    cutoff: float | None = None,
    only_z: bool = False,
) -> dict[str, Path]:
    """Write ``name.data``, ``name.settings`` and the starter inputs: ``in.min``
    and, for a structure with a box, ``in.nvt`` and ``in.npt``. ``only_z`` (a
    surface slab) makes ``in.npt`` change the box along z only."""
    check(system, topology, allow_incomplete)
    system = with_reduced_box(system)
    system, topology = arrange_residues(system, topology)
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    data, settings, factors = _build(system, topology)
    files = {
        "data": directory / f"{name}.data",
        "settings": directory / f"{name}.settings",
        "input": directory / "in.min",
    }
    if system.box is not None:
        files["nvt"], files["npt"] = directory / "in.nvt", directory / "in.npt"
    write_text(files["data"], data)
    write_text(files["settings"], settings)
    water_types = (
        (int(factors["water_bond"]), int(factors["water_angle"]))
        if "water_bond" in factors
        else None
    )
    write_text(
        files["input"], format_lammps_input(system, topology, name, factors, water_types, cutoff)
    )
    for kind in ("nvt", "npt"):
        if kind in files:
            text = format_lammps_input(
                system, topology, name, factors, water_types, cutoff, kind, only_z
            )
            write_text(files[kind], text)
    return files
