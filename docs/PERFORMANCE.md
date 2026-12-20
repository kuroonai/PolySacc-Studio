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
| build | 0.4 s | 3.0 s | 1.5 s |
| functionalize | 0.5 s | 4.0 s | 1.6 s |
| solvate | 4.6 s | 6.2 s | 4.4 s |
| assign force field | 0.9 s | 5.6 s | 1.7 s |
| write GROMACS | 1.3 s | 7.9 s | 2.4 s |
| write LAMMPS | 1.2 s | 8.7 s | 2.8 s |
| write mmCIF | 0.2 s | 1.2 s | 0.3 s |
| **all** | **9.6 s** | **37.3 s** | **15.4 s** |

Before any change `cnc_36x20` took 78.9 s. The other two were first timed
after change 1 below: 54.5 s and 20.5 s.

## What was found and changed

Each change left the written files the same byte for byte (checked on the
slab of tutorial 4: PDB, GRO, GROMACS topology and LAMMPS data file).

1. **Writing the GROMACS topology took 87 % of the time** of `cnc_36x20`
   (68.7 of 78.9 s). For every molecule, the type, residue and atom names of
   the whole system were turned into Python lists, so the time grew with the
   number of atoms times the number of molecules, and water makes the latter
   large. Only the atoms of the molecule are converted now: 1.3 s.
2. **Solvent exposure** was tested one atom at a time (5.9 s of
   `cnc_100x60`). The test points of 20,000 atoms are now examined together,
   against one search tree per kind of atom. The accessible fractions are
   identical; the outward directions agree to the last bit but one
   (2 x 10^-16). About four times faster.
3. **Checking a structure** compared the atom names of every residue in a
   loop over residues, each pass reading all atoms (6.0 s of `cnc_100x60`,
   and it runs after every edit). It is one sort over all atoms now.

After these, `cnc_100x60` went from 54.5 s (with change 1 only) to 37.3 s.

## What is left, in order of time

No stage dominates. In `cnc_100x60` the two topology writers take 8 s each
(one formatted line per atom and term, in Python), the assignment of the force
field 5.6 s, solvation 6.2 s (of which the grid count of the volume 2.8 s).
The writers are the next candidates: formatting whole columns at once.

## GPU

Not justified by these numbers: a system of 418,000 atoms is built, solvated
and written for two engines in under a minute on one core, and the remaining
time is spread over many stages. The question is open again if builds of
several million atoms become a use case.
