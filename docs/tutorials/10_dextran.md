# Tutorial 10: a dextran from a named polysaccharide, in water

A branched dextran of 30 backbone units, in a box of TIP3P water, with
GLYCAM06j-1. The sequence is not written by hand: the polymer generator
writes it from the definition of dextran that comes with the program.

![The dextran molecule: the backbone with its short side chains, rings filled. The water is not drawn.](figures/10_dextran.png)

*The dextran molecule: the backbone with its short side chains, rings filled. The water is not drawn. Drawn with `polysacc figure` from [figures/10_dextran.yaml](figures/10_dextran.yaml).*

Recipe: [recipes/10_dextran.yaml](recipes/10_dextran.yaml)

```yaml
seed: 10                     # decides which residues carry a side chain
structure_files: [gro]
structure:
  type: polymer
  polysaccharide: dextran    # alpha-1,6 backbone, side chains on O3 of 5 % of the residues
  length: 30                 # backbone units; the definition has 100
solvate: {padding: 10.0}
forcefield: {id: glycam06}
export:
- {engine: gromacs}
- {engine: amber}
```

## What a named polysaccharide is

`polysacc list polysaccharides` shows the thirteen that come with the
program. Each is a small file with the units of the backbone, the kinds of
side chain and how many there are, and the publication each number was read
in. The one for dextran says: a backbone of alpha-1,6-linked glucose; on 5 %
of its residues a side chain bonded to O3, one or two residues long. The
recipe takes all of that and changes only the length. Any other key
(`backbone`, `branches`, `arrangement`, `end`) can be replaced in the same
way; see [POLYMERS.md](../POLYMERS.md) for the keys and for what each
definition leaves out.

The log says what was written:

```
polymer: dextran, sequence written with seed 10: 34 residues, 30 backbone units (30 residues), 2 branch points (0.059 per residue)
  side chain DGlcpa1-3 extended by DGlcpa1-6, generation 1: 2 on 30 residues that can carry it (0.067), 2 units long
  sequence: {DGlcpa1-6}7[DGlcpa1-6DGlcpa1-3]{DGlcpa1-6}10[DGlcpa1-6DGlcpa1-3]{DGlcpa1-6}12DGlcpa1-OH
```

Five percent of 30 residues is 1.5, so two side chains were placed; which
residues carry them is decided by the seed. The sequence in the log can be
kept and built again as it is with `type: chain`. The citations of the
definition are in the log with those of the force field.

With the starting torsions of the (1->6) linkage a long dextran folds onto
itself. The definition therefore asks for a torsion search
([BUILDER.md](../BUILDER.md), "Torsion search"), and the log reports it:

```
torsion search: 33 of 33 linkages are turned away from the torsions of their definitions (steps of 30 degrees; residues that are not linked are at least 3 A apart, heavy atoms; 1482 placements tried)
```

The result is a start without contacts, not a conformation of lowest energy.
Add `coil: {spread: 40}` to the structure for a random coil instead.

Result: 717 atoms and 34 residues in the molecule, 12,963 water molecules,
39,606 atoms in all, box 44.82 x 65.07 x 135.55 A, net charge 0. The starter
minimization of GROMACS converges in 622 steps.

## What is written

```text
10_dextran/
  dextran.gro
  dextran.log
  gromacs/  dextran.top dextran.gro em.mdp nvt.mdp npt.mdp
  amber/  dextran.prmtop dextran.inpcrd min.in nvt.in npt.in
```

From the log:

```text
structure: 717 atoms, 34 residues, 1 chains
solvent: 12963 molecules of water
final structure: 39606 atoms, 12997 residues
box: 44.8152 65.0656 135.5475 A, 90.000 90.000 90.000 degrees
  net charge +0.0000 (formal charge +0), molecules 12964
  complete: every atom has a type and every term has parameters
warnings:
  none
```

## Command line

```
polysacc build polymer dextran --length 30 --name dextran --seed 10 --format gro -p dextran
polysacc export gromacs amber --forcefield glycam06 --solvate 10 -p dextran
```

`polysacc build polymer dextran --length 30 --seed 10 --sequence-only` prints
the sequence and what was placed, and builds nothing: a quick way to try
seeds and lengths.

## Window

Structure: Type **Polysaccharide from backbone and side chains**. Choose
**Dextran** under Polysaccharide; the backbone unit and the side chain of the
definition appear in the two lists, with its sources below the name. Set
**Length of the backbone** to 30. The line **Sequence** shows what will be
built and follows every change. On the first page set the random seed to 10.
Last page: tick **Fill a box with water**, GLYCAM06j-1, GROMACS and AMBER.

## Notes

- The numbers of a definition describe one material as one publication
  reports it, and real samples differ. Change the fraction or the lengths in
  the recipe (`branches: [{link: DGlcpa1-3, extension: DGlcpa1-6, length: [1, 2], fraction: 0.1}]`)
  for another one.
- A short chain cannot hold a small fraction exactly: the number of side
  chains is the fraction times the number of residues, rounded. The log gives
  the fraction that was reached.
- For another arrangement with the same numbers, change the seed.
