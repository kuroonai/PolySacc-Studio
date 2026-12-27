# Engine runs behind the paper

The files PolySacc Studio writes were run in every supported simulation
program, to answer two questions:

1. Does the same structure and force field give the same energy in every
   program, and the energy PolySacc Studio computes itself?
   (single-point energies, with the non-bonded settings made the same)
2. Does each program's starter minimization run as written, without editing?

This folder holds the scripts and the main results. The runs here were made on
2026-12-26 with the files of the development version after PolySacc Studio 0.4.2
(the fourth system needs it: see the note under the table).
`docs/EXPORT.md`, "Single-point energies across engines", describes the same
comparison as run on 2026-12-17 and explains the differences between programs.

## Systems

Written by `tools/engine_energies/make_systems.py`, four for each force field
(CHARMM36 carbohydrates and GLYCAM06j-1):

| Name in the files | System | Atoms | Box |
|---|---|---|---|
| `vacuum_functionalized_crystal` | finite cellulose I-beta crystal, 2 x 2 chains of 4 residues, sulfate and methyl groups on the surface (degree of substitution 0.2 each), sodium | 738 | none |
| `chain_in_water` | cellulose chain of 4 residues with one sulfate at O6, sodium, TIP3P water | 4741 | yes |
| `periodic_crystal` | cellulose I-beta crystal, 4 x 4 cells, 3 repeats, chains bonded across the box | 4032 | yes |
| `slabs_with_chains` | a system of several components (`tools/engine_energies/slabs_with_chains.yaml`): two (110) surface slabs of cellulose I-beta with sulfate groups, chains bonded across the box, the upper one turned over; three chains of methyl cellulose (8 residues, degree of substitution 1.8), TIP3P water and sodium between them; box 62.28 x 71.60 x 91.69 A | 35100 | yes |

CHARMM36 systems are written for GROMACS, LAMMPS, and CHARMM and NAMD (one
folder, `charmm`); GLYCAM06 systems for GROMACS, LAMMPS and AMBER. AMBER files
are not written for the crystal and the slabs, whose chains are bonded across
the box.

The fourth system was added on 2026-12-26. Its first run found a fault in the
CHARMM files: both slabs number their chains from 1, the segment names
repeated, and CHARMM applied the bonds across the box of the first slab twice
and those of the second not at all (bonded energy 589 kcal/mol too low, van
der Waals energy +218 642 instead of -4 222 kcal/mol). The exporter now gives
every chain a segment name of its own; the results here are from the corrected
files, and CHARMM agrees with the reference in every printed digit.

## Programs

From `results/versions.txt`; all in WSL 2 (Ubuntu) on Windows 11.

| Program | Version |
|---|---|
| GROMACS | 2025.4 (Ubuntu package), single precision, run on the CPU (`-nb cpu`) |
| LAMMPS | 10 Dec 2025 |
| NAMD | 3.0.3, Linux-x86_64-multicore-CUDA |
| CHARMM | c51b1 (free version, built without MPI) |
| sander | AmberTools 26.0 (conda-forge) |

## Settings

**Single points** (`tools/engine_energies/run_engines.sh` changes the starter
inputs to these; the changed inputs are kept next to the logs as `sp.mdp`,
`in.sp`, `namd_sp.conf`, `charmm_sp.inp`, `sp.in`):

- no box: every pair is counted, no cut-off, no switching;
- with a box: particle-mesh Ewald at tight accuracy; CHARMM36 with the
  Lennard-Jones force switch from 10 to 12 A; GLYCAM06 with Lennard-Jones cut
  at 10 A and the long-range correction;
- water is flexible (no constraints), so every program counts the same terms.

**Minimizations**: the starter files exactly as exported (`em.mdp`, `in.min`,
`namd_min.conf`, `charmm_min.inp`, `min.in`), with the commands of
`docs/EXPORT.md`, "Check the files in your engine". Their settings are not
matched between programs (cut-offs, minimizer, step limit, stopping test), so
the first energies and the paths differ; the figure shows each run relative to
its own first step. NAMD prints the energy of every trial step of its line
search, which shows as spikes.

The starter file of GROMACS ends at a largest force of 1000 kJ/mol/nm
(`emtol`), which these systems reach after 8 to 748 steps, while the energy
still falls. So that its curve can be compared with the others, GROMACS is
run a second time with that one setting changed to `emtol = 10`
(`em_tight.mdp`, made from `em.mdp` by `run_all.sh`; added on 2026-12-26).
The tables hold both runs, as `GROMACS` and `GROMACS (emtol 10)`; the figure
draws the second. With 5000 steps of steepest descent five of the eight reach
the limit of steps before 10 kJ/mol/nm; the energy is level by then.

The figure draws the first 1000 steps of every run, the shortest step limit
among the starter files (NAMD and CHARMM); a run that goes on has no marker
at its end, and its full series is in `minimization_series.csv`. For NAMD
the figure draws the lowest energy so far: NAMD prints the energy of every
trial position of its line search, also of those it does not keep, and
these show as peaks of up to 10 000 kcal/mol in the raw series.

Both figures are written as PNG (600 dpi) and PDF (the PDF files are not in
the repository; `python validation/plot.py` writes them). The colours are
those of Okabe and Ito (Wong, Nature Methods 8, 441, 2011), which stay apart
for readers with a colour-vision deficiency; each engine also has a marker
and a line style of its own, and all text is black. `plot.py` needs only
matplotlib and the CSV files: `--data` and `--out` name other folders.

## Results

| File | Content |
|---|---|
| `results/single_point_energies.csv` | per force field, system and program (or `reference`, the energy computed by PolySacc Studio): bonded, van der Waals, electrostatic and total energy in kcal/mol. Bonded is bonds, angles, Urey-Bradley, dihedrals and impropers; the other two include the 1-4 pairs. The reference has no non-bonded part with a box. |
| `results/minimization.csv` | per starter minimization: last step, the unit the program reports, first and last potential energy as reported and in kcal/mol (1 kcal = 4.184 kJ), whether the program's stopping test was met, and why it stopped. |
| `results/minimization_series.csv` | potential energy (kcal/mol) against the step, as often as each program prints it. |
| `results/energy_agreement.png` | bonded energy in each program minus the reference. |
| `results/minimization_energy.png` | potential energy against the step, relative to the first step. |
| `results/versions.txt` | date and program versions, written by `run_all.sh`. |

## Repeat the runs

On Linux (or WSL), from the repository root, with the force-field files in
`reference/forcefields` (see `docs/FORCEFIELDS.md`) and the package installed
(`pip install -e .`; the figures also need `matplotlib`):

```bash
python tools/engine_energies/make_systems.py validation/systems
NAMD=/path/to/namd3 CHARMM=/path/to/charmm bash validation/run_all.sh
python validation/extract.py
python validation/plot.py
```

`gmx`, `lmp` and `sander` are taken from `PATH`; a program that is missing is
skipped. All runs together took about fifty minutes on eight threads, nearly all of it
for the fourth system (the first three take under five minutes). The first
and the last two steps can be run on Windows or macOS as well; only
`run_all.sh` needs the programs. Under WSL, GROMACS and LAMMPS stop at start-up
in hardware detection unless this is set first:

```bash
export HWLOC_COMPONENTS=-gl,-opencl,-levelzero,-pci
```

## What is not in the repository

`validation/systems/` (the exported files, 59 MB) and `validation/runs/` (the
work directories with every input, settings file, log, energy file and
minimized structure, 134 MB) are listed in `.gitignore`: they are bulky and are
written again by the commands above. They are kept on the machine that made the
runs, to be shared as an archive with the paper.
