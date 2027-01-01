# First steps

After [installing](install.md) the program and the force-field files.
`polysacc config` shows whether the files were found. No simulation program
is needed to build structures and write files; one is needed only to run
them.

| Step | Command | In the window |
| --- | --- | --- |
| Build a structure | `polysacc build` | page 2 Structure |
| Add groups | `polysacc functionalize` | page 3 Modifications |
| Force field, water, files | `polysacc export` | page 4 Force field and files |
| All of it from one file | `polysacc run recipe.yaml` | File > Open, Build and export |
| Minimize | `polysacc minimize` | Build > Run the minimization in |
| A picture | `polysacc figure` | the tab Figure |

## On the command line

```bash
# a cellulose I-beta crystal bounded by (110) and (1-10) faces, 20 residues long
polysacc build crystal cellulose_Ibeta --face 1 1 0 6 --face 1 -1 0 6 --dp 20 \
    --name cnc -p my_cnc
# sulfate half-esters on surface O6 groups, with sodium counterions
polysacc functionalize sulfate --ds 0.05 --positions O6 --location surface \
    --counterion sodium -p my_cnc
# CHARMM36 in water; files and starter inputs for GROMACS and NAMD
polysacc export gromacs namd --forcefield charmm36 --solvate 12 -p my_cnc
```

A size can be a length: `--face 1 1 0 35A` is a thickness of 35 Å and
`--length 100` a chain length of 100 Å, each rounded up to whole layers and
residues. `--section fibril_36_hexagonal` names a published cross-section,
and `--bundle 7 48` repeats the crystal seven times, 48 Å apart
([tutorial 16](tutorials/16_fibril_bundle.md)). These need version 0.6.0
or later. From 0.7.0 a length can also be written in nanometres
(`--face 1 1 0 3.5nm`, `--length 10nm`, `thickness: 3.5 nm` in a recipe), the
window shows lengths in the unit chosen under View > Lengths in,
`--sheets 3 4 4 4 3` gives any cross-section as the number of chains in each
sheet, `--section fibril_18_34443` and others name ready-made smaller
fibrils ([tutorial 18](tutorials/18_fibril_18_chains.md)), and
`chitin_alpha` and `chitin_beta` are crystals of chitin
([tutorial 17](tutorials/17_chitin_nanocrystal.md)).

Each command updates `my_cnc/recipe.yaml` and runs it. The directory then
holds the structure, one directory for each simulation program with topology,
coordinates and starter inputs for minimization and equilibration, and a log
with every number of the build, the warnings and the citations.

```text
my_cnc/
  recipe.yaml                   the recipe of the project
  cnc.pdb                       the structure
  cnc_functionalization.json    every modified site, the degree of substitution reached
  cnc.log                       version, inputs, seed, reports, warnings, citations
  gromacs/                      cnc.top cnc.gro em.mdp nvt.mdp npt.mdp
  charmm/                       cnc.psf cnc.crd cnc.pdb cnc.rtf cnc.prm; inputs for CHARMM and NAMD
```

Read the log first: under warnings it should say none, and the net charge of
the system must be 0. Add `--dry-run` to any command to see what it would do
without writing anything, and `--help` for its options.

`polysacc minimize my_cnc` runs the starter minimization in an installed
program. Then equilibrate with the written inputs, first at constant volume
(`nvt`), then at constant pressure (`npt`); they are starting points, so set
the temperature and the length of the run to what your study needs. See the
[command-line reference](reference/CLI.md).

## From a recipe

A recipe is one YAML file for a whole build:

```yaml
name: sulfated_cnc
seed: 3
structure:
  type: crystal
  crystal: cellulose_Ibeta
  faces:
  - {hkl: [1, 1, 0], layers: 6}
  - {hkl: [1, -1, 0], layers: 6}
  dp: 20
functionalize:
  steps:
  - {modification: sulfate, ds: 0.05, positions: [O6], location: surface}
  counterions: {ion: sodium}
solvate: {padding: 12.0}
forcefield: {id: charmm36}
export:
- {engine: gromacs}
```

```bash
polysacc run sulfated_cnc.yaml --dry-run     # check it; write nothing
polysacc run sulfated_cnc.yaml               # build and write the files
polysacc run sulfated_cnc.yaml --set structure.dp=10,20,40    # a batch
```

The same seed always gives the same structure. A batch writes one directory
for each value and one table with the results of all of them. Keep the recipe
and the log with the simulation: together they are the record of how the
system was made.

## In the window

`polysacc studio` (or the start-menu entry) opens a form with one page for
each stage: project, structure, modifications, force field and files, and
the system of several components. The 3D view and the summary follow every
change, and warnings about missing parameters appear before anything is
written. File > Save writes the same recipe file the command line reads.

![The page Modifications](img/window_modifications.png)

1. Page **2 Structure**: choose the crystal, its faces and its length.
2. Page **3 Modifications**: add a group, the positions and the degree of
   substitution; choose the counterion.
3. Page **4 Force field and files**: the force field, water, and the
   simulation programs.
4. **Build > Build and export** (Ctrl+B), then **Build > Run the
   minimization** if a program is linked.

**File > Save project** stores the form as a recipe file; the window opens
the project worked on last when it starts again, and the same file runs with
`polysacc run`.

The [tutorials](tutorials/index.md) go through nineteen examples step by step,
each on the command line and in the window;
[tutorial 19](tutorials/19_everything.md) uses most of the program in one
project.

## A picture of the model

```bash
# shaded, 85 mm wide at 600 dpi, seen down the chains
polysacc figure my_cnc/recipe.yaml --preset publication --along -z \
    -o cnc.png --width 85 --height 70 --dpi 600
# a line drawing that stays a vector drawing
polysacc figure my_cnc/recipe.yaml --preset diagram -o cnc.pdf
# the last frame of a simulation
polysacc figure after_md.gro --preset surface -o after.png
```

The tab **Figure** of the window makes the same pictures: layers of atoms
with their own look, a scale bar, a colour key, and the size and resolution
of the image. [Figures](reference/FIGURES.md) lists everything a picture
can hold; [tutorial 15](tutorials/15_figures.md) makes four of them.
