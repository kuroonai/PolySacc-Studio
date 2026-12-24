# PolySacc Studio

PolySacc Studio builds polysaccharide structures, functionalizes them
chemically, and writes complete input files for GROMACS, CHARMM, NAMD, AMBER
and LAMMPS that run without editing by hand.

![The window with a system of two sulfated surfaces, dextran chains and water](img/window_system.png)

## What it does

- **Cellulose crystals** Iα, Iβ, II and III_I from the published crystal
  structures: nanocrystals bounded by faces you choose, fibrils of infinite
  chains, surface slabs, bulk crystals.
- **Chains** of any length, straight or as a random coil, linear or branched,
  from a sequence such as `DManpa1-6[DManpa1-3]DManpb1-4DGlcpb1-OH`, and
  whole polysaccharides (dextran, glycogen, arabinoxylan, chitosan, alginate
  and others) from a description of backbone and side chains.
- **Functionalization**: sulfate, carboxylate, phosphate, amine, acetyl and
  methyl groups, placed by hydroxyl position, crystal face, surface or
  interior, or chain end, to a degree of substitution you ask for, with
  counterions and a report of what was placed.
- **Force fields**: CHARMM36 carbohydrates and GLYCAM06j-1. Every atom type,
  charge and parameter is assigned from the published files; anything missing
  is reported and nothing is guessed.
- **Solvent and ions**: water at a density you set, in the whole box or in a
  region, neutralizing ions and salt.
- **Systems of several components** in one box: surfaces, crystals and
  chains, each with its own modifications, placed by hand or at random
  without overlaps ([how](composer.md)). This is in the version after 0.3.1.
- **Three ways to use it**: the window (`polysacc studio`), the command line
  (`polysacc`), and recipe files that both read and write.

It is validated for cellulose. Other polysaccharides are built as single
chains; there are no crystal packings for them.

## Where to go

| | |
|---|---|
| [Install](install.md) | installers for Windows and Linux, or from source |
| [First steps](first_steps.md) | the force-field files, a first build on the command line and in the window |
| [Tutorials](tutorials/index.md) | fourteen worked examples with recipes |
| [Screenshots](screenshots.md) | the window, page by page |
| [Manual (PDF)](manual/polysacc_manual.pdf) | everything in one document |
| [Source](https://github.com/kuroonai/PolySacc-Studio) | code, definitions with their sources, tests |

## Citing

The repository has a
[`CITATION.cff`](https://github.com/kuroonai/PolySacc-Studio/blob/main/CITATION.cff)
that names the program and the force fields, crystal structures and methods
it relies on. Every run writes a log with the citations for what that build
used.
