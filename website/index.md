---
title: PolySacc Studio
template: home.html
hide:
  - navigation
  - toc
---

<div class="ps-row" markdown>
<div markdown>

## Crystals from the published structures

Cellulose Iα, Iβ, II and III_I, built from the diffraction structures:
nanocrystals bounded by the faces you choose, fibrils of infinite chains,
surface slabs and bulk crystals, sized in layers and residues or in ångström.
α- and β-chitin are built the same way. Any cross-section can be written as
the number of chains in each sheet, fibrils of 18, 24 and 36 chains are
ready-made, one line repeats a fibril as a bundle, and lengths are written
and shown in ångström or nanometres. Unit cells and densities are tested against the published
values.

Chains of any length come from a sequence such as
`DManpa1-6[DManpa1-3]DManpb1-4DGlcpb1-OH`, straight or as a random coil, and
whole polysaccharides (dextran, glycogen, arabinoxylan, chitosan, alginate)
from a description of backbone and side chains.

[All features](features.md) · [The sequence notation](reference/BUILDER.md)

</div>
<figure class="ps-plain" markdown>
![A sulfated cellulose nanocrystal seen down the chains and from the side](img/cover.png)
</figure>
</div>

<div class="ps-row" markdown>
<div markdown>

## Groups where the chemistry puts them

Sulfate, carboxylate, phosphate, amine, acetyl and methyl groups, placed by
hydroxyl position, crystal face, surface or interior, or chain end, to the
degree of substitution you ask for. Counterions are added, and a report
states what was placed: the degree reached, the content per mass and the
surface charge density.

The same seed always gives the same structure. A group for which the force
field has no published parameters is refused, not approximated.

[Tutorial: a sulfated nanocrystal](tutorials/03_sulfated_cnc.md)

</div>
<figure markdown>
![The page Modifications of the window, with a sulfated nanocrystal](img/window_modifications.png)
</figure>
</div>

<div class="ps-row" markdown>
<div markdown>

## Several components in one box

Two surfaces that enclose water, ions and chains; a number of chains in salt
water; a fibril with chains next to it. Each component is built and modified
on its own, then pinned where you drag it or placed at random without
overlaps. Water fills the box or only the region you name, and salt and
neutralizing ions take the places of water molecules.

[How systems are put together](composer.md)

</div>
<figure markdown>
![Six chains in a box with sodium and chloride ions](img/window_solution.png)
</figure>
</div>

<div class="ps-row" markdown>
<div markdown>

## One recipe, three ways to run it

A build is one YAML file. The window, the command line and the Python
library read and write the same file and give the same output, on Windows,
macOS and Linux. Every run writes a log with the version, the inputs, the
seed and the citations for the structures and force fields it used.

[First steps](first_steps.md)

</div>
<div markdown>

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

</div>
</div>

<div class="ps-band" markdown>
<div markdown>

### Nothing is guessed

Atom types, charges and parameters of CHARMM36 and GLYCAM06j-1 are read from
the original force-field files. A topology with a missing parameter is
refused, with the atoms named.

</div>
<div markdown>

### Checked in the engines

The written files were minimized in GROMACS, LAMMPS, NAMD, CHARMM and AMBER,
and their single-point energies agree across engines for the same force
field. The scripts, tables and figures of these runs are in the folder
[validation](https://github.com/kuroonai/PolySacc-Studio/tree/main/validation)
of the repository.

</div>
<div markdown>

### Validated for cellulose

Other polysaccharides are built as single chains from a sequence. There are
no crystal packings for them, and they are not validated beyond complete,
neutral topologies.

</div>
</div>

<div class="ps-row" markdown>
<div markdown>

## Figures for papers and talks

`polysacc figure` and the tab Figure of the window draw a model as PNG, JPEG,
TIFF, PDF, SVG or EPS at the size and resolution a journal asks for. A figure
is a small text file, so it is drawn again, the same, when the model changes.

- layers of atoms, each with its own look and colour
- rings, molecular surfaces, hydrogen bonds, labels and measurements
- colour by group, crystal face, charge or exposure, with a colour key
- a scale bar, crystal axes and several views in one picture
- a line drawing stays a vector drawing in PDF, SVG and EPS
- a turning movie and 3D model files

[Figures](reference/FIGURES.md) · [Tutorial 15](tutorials/15_figures.md)

</div>
<figure markdown>
![Three views of a sulfated nanocrystal, coloured by crystal face](tutorials/figures/15_three_views.png)
</figure>
</div>

## What is in the box

| | |
|---|---|
| Structures | cellulose Iα, Iβ, II, III_I and α- and β-chitin as nanocrystal, fibril, slab, bulk or bundle of fibrils; chains and branched molecules of 27 residues; 13 named polysaccharides |
| Groups | sulfate, carboxylate, phosphate (three protonation states), amine, acetyl, methyl; by position, face, surface, chain end or site |
| Systems | several components in one box, water in a region, salt, neutralizing ions |
| Force fields | CHARMM36 carbohydrates, GLYCAM06j-1 |
| Programs | GROMACS, CHARMM, NAMD, AMBER, LAMMPS, each with minimization, NVT and NPT inputs |
| Figures | PNG, JPEG, TIFF, PDF, SVG, EPS; movie; glTF and OBJ |
| Ways to work | the window (projects are saved and opened again), the command line, recipe files, batch runs |

[The full list, with what each part does](features.md)

## Where to go

| | |
|---|---|
| [Features](features.md) | everything the program does, stage by stage |
| [Install](install.md) | installers for Windows and Linux, or from source |
| [First steps](first_steps.md) | the force-field files, a first build on the command line and in the window |
| [Tutorials](tutorials/index.md) | nineteen worked examples with recipes and pictures |
| [Figures](reference/FIGURES.md) | pictures of a model for papers and talks |
| [Screenshots](screenshots.md) | the window, page by page |
| [Manual (PDF)](manual/polysacc_manual.pdf) | everything in one document |
| [Source](https://github.com/kuroonai/PolySacc-Studio) | code, definitions with their sources, tests |

To cite the program, use the
[`CITATION.cff`](https://github.com/kuroonai/PolySacc-Studio/blob/main/CITATION.cff)
of the repository; it also names the force fields, crystal structures and
methods the program relies on.
