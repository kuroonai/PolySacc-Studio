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
surface slabs and bulk crystals. Unit cells and densities are tested against
the published values.

Chains of any length come from a sequence such as
`DManpa1-6[DManpa1-3]DManpb1-4DGlcpb1-OH`, straight or as a random coil, and
whole polysaccharides (dextran, glycogen, arabinoxylan, chitosan, alginate)
from a description of backbone and side chains.

[The sequence notation](reference/BUILDER.md)

</div>
<figure class="ps-plain" markdown>
![A cellulose nanocrystal of 36 chains seen down the chain axis](img/structure_end.png)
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

The same seed always gives the same structure.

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

## Where to go

| | |
|---|---|
| [Install](install.md) | installers for Windows and Linux, or from source |
| [First steps](first_steps.md) | the force-field files, a first build on the command line and in the window |
| [Tutorials](tutorials/index.md) | fourteen worked examples with recipes |
| [Screenshots](screenshots.md) | the window, page by page |
| [Manual (PDF)](manual/polysacc_manual.pdf) | everything in one document |
| [Source](https://github.com/kuroonai/PolySacc-Studio) | code, definitions with their sources, tests |

To cite the program, use the
[`CITATION.cff`](https://github.com/kuroonai/PolySacc-Studio/blob/main/CITATION.cff)
of the repository; it also names the force fields, crystal structures and
methods the program relies on.
