# Tutorial 11: an arabinoxylan described by backbone and side chains

A piece of arabinoxylan: 24 xylose units with single arabinofuranose side
units, in water, with CHARMM36. No named polysaccharide is used; the recipe
gives the backbone and the side chains itself.

![Arabinoxylan coloured by residue: the xylose backbone (XYP) and the arabinose side chains (AHR).](figures/11_arabinoxylan.png)

*Arabinoxylan coloured by residue: the xylose backbone (XYP) and the arabinose side chains (AHR). Drawn with `polysacc figure` from [figures/11_arabinoxylan.yaml](figures/11_arabinoxylan.yaml).*

Recipe: [recipes/11_arabinoxylan.yaml](recipes/11_arabinoxylan.yaml)

```yaml
seed: 11                     # decides where the random side chains go
structure_files: [gro]
structure:
  type: polymer
  backbone:
  - {unit: DXylpb1-4}        # beta-1,4-linked xylose
  length: 24                 # backbone units
  branches:
  - {link: LArafa1-3, fraction: 0.25, pattern: uniform}   # every fourth xylose, on O3
  - {link: LArafa1-2, count: 2}                           # two more, on O2, at random
solvate: {padding: 10.0}
forcefield: {id: charmm36}
export:
- {engine: gromacs}
```

## Reading the recipe

A **unit** is a piece of a sequence in the condensed notation: a residue, its
anomer and the linkage to the next unit. `DXylpb1-4` is beta-D-xylopyranose
bonded from its C1 to position 4 of the next residue. The backbone is
`length` units in a row, with the reducing end last.

A **side chain** is named by its first residue and the position it bonds to:
`LArafa1-3` is alpha-L-arabinofuranose on O3. How many there are is given in
one of three ways:

| Key | Meaning |
| --- | --- |
| `fraction: 0.25` | on a quarter of the residues that can carry it |
| `count: 2` | exactly two |
| `positions: [3, 9]` | on the third and the ninth residue of the backbone, counted from the non-reducing end |

`pattern: uniform` spaces them evenly; without it they are placed at random
with the seed. A residue carries a side chain only where the position is
free, so the second kind (on O2) can share a xylose with the first (on O3),
as in the doubly substituted xylose of cereal arabinoxylans. Add
`spacing: 2` to a kind to keep at least two residues between its branch
points, `extension:` and `length:` for side chains longer than one residue,
and `generations: 2` for branches on branches
([POLYMERS.md](../POLYMERS.md) has every key).

The log:

```
polymer: sequence written with seed 11: 32 residues, 24 backbone units (24 residues), 8 branch points (0.250 per residue)
  side chain LArafa1-3, generation 1: 6 on 24 residues that can carry it (0.250), 1 unit long
  side chain LArafa1-2, generation 1: 2 on 24 residues that can carry it (0.083), 1 unit long
  sequence: {DXylpb1-4}2[LArafa1-3]{DXylpb1-4}4[LArafa1-3]{DXylpb1-4}4[LArafa1-3]{DXylpb1-4}4[LArafa1-3]{DXylpb1-4}4[LArafa1-3]{DXylpb1-4}3[LArafa1-2]DXylpb1-4[LArafa1-3]DXylpb1-4[LArafa1-2]DXylpb1-OH
```

Result: 547 atoms and 32 residues in the molecule, 26,359 water molecules,
79,624 atoms in all, box 91.61 x 116.05 x 74.86 A, net charge 0. The starter
minimization of GROMACS converges in 636 steps.

## What is written

```text
11_arabinoxylan/
  arabinoxylan.gro
  arabinoxylan.log
  gromacs/  arabinoxylan.top arabinoxylan.gro em.mdp nvt.mdp npt.mdp
```

From the log:

```text
structure: 547 atoms, 32 residues, 1 chains
solvent: 26359 molecules of water
final structure: 79624 atoms, 26391 residues
box: 91.6087 116.0494 74.8599 A, 90.000 90.000 90.000 degrees
  net charge +0.0000 (formal charge +0), molecules 26360
  complete: every atom has a type and every term has parameters
warnings:
  none
```

## Command line

```
polysacc build polymer --unit DXylpb1-4 --length 24 \
    --branch link=LArafa1-3,fraction=0.25,pattern=uniform \
    --branch link=LArafa1-2,count=2 \
    --name arabinoxylan --seed 11 --format gro -p ax
polysacc export gromacs --forcefield charmm36 --solvate 10 -p ax
```

## Window

Structure: Type **Polysaccharide from backbone and side chains**, and leave
**Polysaccharide** on **(own description)**.

1. Beside **Backbone units** press **Add unit...**. In the dialog choose
   beta-D-xylopyranose in the list of residues and **to position 4** in the
   list of positions, and press **Add residue**. The line above shows
   `DXylpb1-4`. Press OK.
2. Set **Length of the backbone** to 24.
3. Beside **Side chains** press **Add side chain...**. For **First residue
   and branching position** choose alpha-L-arabinofuranose and **to position
   3** and press **Add residue**. Set **Amount given as** to a fraction,
   **Fraction** to 0.25, **Placed** to **evenly along the chain**. Press OK.
4. Add the second side chain in the same way, to position 2, with the amount
   as a number, 2.

The line **Sequence** shows the result after every step. Set the random seed
on the first page to 11. Last page: tick **Fill a box with water**, CHARMM36,
GROMACS.

## Notes

- The numbers here are an example, not a measured composition: the ratio of
  arabinose to xylose and the shares of the O2, O3 and double substitution
  differ with the plant and the tissue. Put in the numbers of your material.
  This is why arabinoxylan is not among the named polysaccharides.
- The same recipe runs with `forcefield: {id: glycam06}`; both force fields
  have L-arabinofuranose.
- Modifications cannot be placed on the arabinofuranose units, and a
  structure with a modified furanose is refused; see
  [BUILDER.md](../BUILDER.md), "L-arabinofuranose", for what can and cannot
  be linked to a furanose.
