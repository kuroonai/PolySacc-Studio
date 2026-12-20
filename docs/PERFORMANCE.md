# Performance

Phase 9 of the roadmap: profile realistic large builds, record the results,
optimize the CPU path first, and add GPU code only where profiling shows a
clear gain. This file is the record. It was started on 2026-12-19.

## How it is measured

`python tools/profile_builds.py` runs three builds once each under cProfile
and prints the time of every stage and the ten functions with the most time
of their own. It can also be given recipe files. The builds:

| Name | What | Atoms |
| --- | --- | --- |
| `cnc_36x20` | sulfated I-beta nanocrystal, 36 chains of 20 residues, sodium, in water | 80,564 |
| `cnc_100x60` | the same with 100 chains of 60 residues | 417,923 |
| `slab_10x10x6` | sulfated (110) slab, 10 cells wide, 10 long, 6 planes thick, water above | 119,626 |

All with CHARMM36, files for GROMACS and LAMMPS, structure as mmCIF. Times
include the profiler, which adds roughly a third; a plain run is faster.

## Results

Windows 11, Python 3.12, one core of an AMD processor (the builds use one
core), 2026-12-19.

| Stage | `cnc_36x20` | `cnc_100x60` | `slab_10x10x6` |
| --- | --- | --- | --- |
| build | 0.4 s | 3.0 s | 1.4 s |
| functionalize | 1.8 s | 15.6 s | 6.3 s |
| solvate | 5.0 s | 12.1 s | 4.9 s |
| assign force field | 1.0 s | 5.5 s | 1.7 s |
| write GROMACS | 1.3 s | 7.9 s | 2.4 s |
| write LAMMPS | 1.2 s | 8.4 s | 2.8 s |
| write mmCIF | 0.2 s | 1.2 s | 0.3 s |
| **all** | **11.3 s** | **54.5 s** | **20.5 s** |

## What was found and changed

- **Writing the GROMACS topology took 87 % of the time** of `cnc_36x20`
  (68.7 of 78.9 s). For every molecule, the type, residue and atom names of
  the whole system were turned into Python lists, so the time grew with the
  number of atoms times the number of molecules, and water makes the latter
  large. Only the atoms of the molecule are converted now. The stage takes
  1.3 s, the whole build 11.3 s, and the file is the same byte for byte.

## What is left, in order of time

After that change no stage dominates. The largest items of `cnc_100x60`:

| Where | Time | What it is |
| --- | --- | --- |
| `System.validate` | 6.0 s | consistency checks of the structure after every edit |
| `exposure` | 5.9 s | solvent exposure of every polymer atom, one atom at a time, for the surface and its area |
| `excluded_volume` | 2.8 s | the grid count of the volume of the structure |
| topology writers | 3 s each | one formatted line per atom and term |

Candidates for the CPU path: run the exposure test for many atoms at once;
validate once per run in place of once per edit. Neither is done yet.

## GPU

Not justified by these numbers: a system of 418,000 atoms is built, solvated
and written for two engines in under a minute on one core, and the remaining
time is spread over many stages. The question is open again if builds of
several million atoms become a use case.
