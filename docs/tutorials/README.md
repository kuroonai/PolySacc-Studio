# Tutorials

Nineteen worked examples: nine for cellulose, from a dry nanocrystal to a
charged surface under water, three for other polysaccharides written by
the polymer generator, two for systems of several components in one box,
one that draws figures of a model for a paper, one for a bundle of
fibrils sized in angstrom, one for a crystal of chitin, one for an 18-chain
fibril from a ready-made cross-section, and one that uses most of the
program in a single project (tutorial 19; start there for an overview). Each has a recipe file in [recipes/](recipes/) that runs
as it is, the same build step by step on the command line, and the same build
in the window.

| # | What is built | Force field | Recipe |
| - | --- | --- | --- |
| 1 | [A finite nanocrystal, dry](01_nanocrystal.md) | CHARMM36 | `01_nanocrystal.yaml` |
| 2 | [A fibril of infinite chains in water](02_fibril_in_water.md) | CHARMM36 | `02_fibril_in_water.yaml` |
| 3 | [A sulfated nanocrystal with counterions, in water](03_sulfated_cnc.md) | CHARMM36 | `03_sulfated_cnc.yaml` |
| 4 | [A sulfated (110) surface under water](04_sulfated_110_slab.md) | GLYCAM06j-1 | `04_sulfated_110_slab.yaml` |
| 5 | [A slab oxidized on both faces, with water films placed by Packmol](05_slab_water_films.md) | CHARMM36 | `05_carboxylated_slab_water_films.yaml` |
| 6 | [A bulk crystal, periodic in all directions](06_bulk_crystal.md) | CHARMM36 | `06_bulk_crystal.yaml` |
| 7 | [A batch of runs](07_sweep.md) | none | `07_sweep.yaml` |
| 8 | [One chain in water, for AMBER](08_chain_in_water.md) | GLYCAM06j-1 | `08_chain_in_water.yaml` |
| 9 | [A methyl cellulose chain as a random coil, in water](09_methyl_cellulose_coil.md) | CHARMM36 | `09_methyl_cellulose_coil.yaml` |
| 10 | [A dextran from a named polysaccharide, in water](10_dextran.md) | GLYCAM06j-1 | `10_dextran.yaml` |
| 11 | [An arabinoxylan described by backbone and side chains](11_arabinoxylan.md) | CHARMM36 | `11_arabinoxylan.yaml` |
| 12 | [A chitosan chain with counterions, in water](12_chitosan.md) | CHARMM36 | `12_chitosan.yaml` |
| 13 | [Two charged surfaces with water, ions and chains between them](13_slabs_with_chains.md) | GLYCAM06j-1 | `13_slabs_with_chains.yaml` |
| 14 | [Several chains in salt water](14_chains_in_salt_water.md) | CHARMM36 | `14_chains_in_salt_water.yaml` |
| 15 | [Figures of a sulfated nanocrystal](15_figures.md) | CHARMM36 | `15_figures.yaml` |
| 16 | [A bundle of seven fibrils in water](16_fibril_bundle.md) | CHARMM36 | `16_fibril_bundle.yaml` |
| 17 | [A nanocrystal of alpha-chitin, its cross-section sheet by sheet](17_chitin_nanocrystal.md) | CHARMM36 | `17_chitin_nanocrystal.yaml` |
| 18 | [An 18-chain fibril in water, lengths in nanometres](18_fibril_18_chains.md) | CHARMM36 | `18_fibril_18_chains.yaml` |
| 19 | [One project with everything in it, saved and opened again](19_everything.md) | CHARMM36 | `19_everything.yaml` |

Tutorial 4 is the most detailed. Read it first if you want a surface for
adsorption studies.

## Before you start

1. Install the program (see the [README](../../README.md)). For the window:
   `pip install "polysacc[gui]"`.
2. Get the force-field files. They are not part of this package.
   - CHARMM36: the `toppar` directory from
     <https://mackerell.umaryland.edu/charmm_ff.shtml>.
   - GLYCAM06j-1: the directory of the release from
     <https://glycam.org/docs/forcefield/all-parameters/>, and for water and
     ions the directory `dat/leap` of AmberTools.
3. Say once where they are. The directory must be the one that holds the
   files themselves (for GLYCAM, the one with `GLYCAM_06j.dat`):

   ```
   polysacc config --ff-dir charmm36 /path/to/toppar
   polysacc config --ff-dir glycam06 /path/to/leaprc_GLYCAM_06j-1_2014-03-14
   polysacc config --water-dir glycam06 /path/to/amber/dat/leap
   ```

   In the window this is Tools > Settings, page "Force fields".
4. Optional, to run the starter minimizations from here: name the simulation
   programs, for example `polysacc config --engine gromacs gmx` (on Windows
   with the programs in WSL: `polysacc config --engine gromacs "wsl gmx"`).
5. Optional, for tutorial 5: Packmol, with
   `polysacc config --tool packmol packmol`.

`polysacc config` alone shows what is set.

## Running a recipe

```
cd docs/tutorials/recipes
polysacc run 04_sulfated_110_slab.yaml --dry-run    # check it; write nothing
polysacc run 04_sulfated_110_slab.yaml              # build and write the files
polysacc minimize out/04_sulfated_110_slab          # optional: starter minimization
```

The files go to `out/<name>/` next to the recipe: the structure, one
directory per simulation program, and a log with every number of the build,
the warnings and the citations. In the window: File > Open project, then
Build > Build and export (Ctrl+B), then Build > Run the minimization in.

## The box, periodic images and the cut-off

Every build is made with its periodic images in view: distances to new groups,
counterions and water are measured to the nearest image, and chains of a
periodic structure are bonded across the box. For the simulation, the box
must also be wide enough for the minimum-image convention: every periodic
width at least twice the non-bonded cut-off (24 A for CHARMM36 with its
12 A cut-off; 20 A for GLYCAM06 in GROMACS and LAMMPS, 16 A in AMBER). The
log says that this holds, or warns and names the direction that is too
narrow. Make the structure larger in that direction (`width`, `repeats`), or
lower the cut-off (`cutoff` under `export`).

## Checked

Every recipe was run, and the starter minimization of each system was run in
the programs below on 2026-12-19 (GROMACS 2025.4, LAMMPS 10 Dec 2025, NAMD
3.0.3, sander of AmberTools 26). "Converged" for GROMACS means that steepest
descent reached the force limit of the starter input, 1000 kJ/mol/nm.

| # | Atoms | Net charge | Minimization |
| - | --- | --- | --- |
| 1 | 15,228 | 0 | GROMACS: converged in 10 steps |
| 2 | 31,212 | 0 | GROMACS: converged in 61 steps; NAMD: 1000 steps without an error |
| 3 | 80,570 | 0 | GROMACS: converged in 1883 steps; LAMMPS: stopped at its energy tolerance after 1944 iterations, without an error |
| 4 | 13,723 | 0 | GROMACS: converged in 256 steps; LAMMPS: 2000 iterations without an error |
| 5 | 11,335 | 0 | GROMACS: converged in 699 steps (water placed by Packmol 100.4.0) |
| 6 | 5,376 | 0 | GROMACS: converged in 8 steps; LAMMPS: without an error |
| 7 | 6 structures | 0 | structures only, no force field |
| 8 | 6,966 | 0 | GROMACS: converged in 199 steps; sander: without an error |
| 9 | 127,656 | 0 | GROMACS: converged in 1812 steps |
| 13 | 17,581 | 0 | GROMACS: converged in 337 steps; LAMMPS: to the end without an error (run on 2026-12-23) |
| 14 | 34,354 | 0 | GROMACS: converged in 1173 steps; NAMD: 1000 steps without an error (run on 2026-12-23) |
| 15 | 5,505 | 0 | not minimized: the tutorial draws pictures of a small dry nanocrystal (`polysacc figure`) |

No build gave a warning. These are minimizations, not equilibrations: they
show that the files load and that the starting structures have no bad
contacts, not that the systems are at equilibrium.

## After the build

The files are a starting configuration. Minimize, then equilibrate (starter
inputs for both are written), and check density and temperature before a
production run. Water placed at 0.997 g/cm3 in the free volume is close to
equilibrium but not at it.
