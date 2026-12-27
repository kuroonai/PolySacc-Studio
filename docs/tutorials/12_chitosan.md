# Tutorial 12: a chitosan chain with counterions, in water

A chitosan chain of 18 residues in which a third of the residues are
protonated glucosamine, half are neutral glucosamine and a sixth are
N-acetylglucosamine, with one chloride ion for each charged residue, in
water, with CHARMM36.

![Chitosan coloured by residue, glucosamine (GCS) and N-acetylglucosamine (NAG), with the chloride ions of the ammonium groups.](figures/12_chitosan.png)

*Chitosan coloured by residue, glucosamine (GCS) and N-acetylglucosamine (NAG), with the chloride ions of the ammonium groups. Drawn with `polysacc figure` from [figures/12_chitosan.yaml](figures/12_chitosan.yaml).*

Recipe: [recipes/12_chitosan.yaml](recipes/12_chitosan.yaml)

```yaml
seed: 12                     # decides the order of the three kinds of residue
structure:
  type: polymer
  backbone:
  - {unit: DGlcpNb1-4, share: 2}     # glucosamine, ammonium form (+1)
  - {unit: DGlcpN0b1-4, share: 3}    # glucosamine, neutral amine
  - {unit: DGlcpNAcb1-4, share: 1}   # N-acetylglucosamine
  length: 18
functionalize:
  counterions: {ion: chloride}       # one chloride for each ammonium group
solvate: {padding: 12.0}
forcefield: {id: charmm36}           # GLYCAM06j-1 has no glucosamine
export:
- {engine: gromacs}
- {engine: namd}
```

## Mixed backbone units

With more than one unit, `share` gives the ratio: 2 : 3 : 1 of 18 units is
6, 9 and 3. They are placed at random with the seed unless you say
otherwise:

| `arrangement` | Result |
| --- | --- |
| `random` (the default) | the units in a random order, in exactly the ratio of the shares |
| `blocks` | runs of `block_length` units (default 4) of one kind, the kinds in turn |
| `alternating` | one unit of each kind in turn |

```
polymer: sequence written with seed 12: 18 residues, 18 backbone units (18 residues), 0 branch points (0.000 per residue)
  backbone units (random): 6 x DGlcpNb1-4, 9 x DGlcpN0b1-4, 3 x DGlcpNAcb1-4
  sequence: DGlcpNAcb1-4DGlcpN0b1-4DGlcpNAcb1-4DGlcpNb1-4{DGlcpN0b1-4}3DGlcpNb1-4DGlcpN0b1-4DGlcpNb1-4DGlcpN0b1-4{DGlcpNb1-4}2DGlcpN0b1-4DGlcpNb1-4{DGlcpN0b1-4}2DGlcpNAcb1-OH
```

## Choosing the charge

The amine of chitosan has a pKa of about 6.5, so how many residues are
protonated depends on the pH of the solution you want to model. The program
does not decide this: `DGlcpN` is the protonated residue and `DGlcpN0` the
neutral one, and their shares are yours to set. The degree of acetylation is
the share of `DGlcpNAc` in the same way. Here the degree of acetylation is
3/18 = 0.17, and 6 of the 15 glucosamine residues (40 %) carry a charge.

The six ammonium groups give the chain a charge of +6. `counterions` places
six chloride ions near them, and the log reports

```
charge before counterions +6, counterions {'chloride': 6}, net charge +0
```

Result: 420 atoms in the chain, 6 chloride ions, 16,318 water molecules,
49,380 atoms in all, box 89.32 x 89.92 x 61.39 A, net charge 0. The starter
minimization of GROMACS converges in 1212 steps.

## What is written

```text
12_chitosan/
  chitosan.pdb
  chitosan_functionalization.json
  chitosan.log
  gromacs/  chitosan.top chitosan.gro em.mdp nvt.mdp npt.mdp
  charmm/  chitosan.psf chitosan.crd chitosan.pdb chitosan.coor chitosan.rtf chitosan.prm charmm_min.inp namd_min.conf charmm_nvt.inp namd_nvt.conf charmm_npt.inp namd_npt.conf
```

From the log:

```text
structure: 420 atoms, 18 residues, 1 chains
  substituents 0, degree of substitution 0.0000
  surface residues 18, surface degree of substitution 0.0000
  accessible surface area before the run 35.82 nm2, surface charge density +0.1675 e/nm2 (charge before counterions per that area)
    per area of the smooth outer shape (25.61 nm2): +0.2342 e/nm2
  charge before counterions +6, counterions {'chloride': 6}, net charge +0
solvent: 16318 molecules of water
final structure: 49380 atoms, 16342 residues
box: 89.3180 89.9171 61.3878 A, 90.000 90.000 90.000 degrees
  net charge +0.0000 (formal charge +0), molecules 16325
  complete: every atom has a type and every term has parameters
warnings:
  none
```

## Command line

```
polysacc build polymer --unit DGlcpNb1-4:2 --unit DGlcpN0b1-4:3 --unit DGlcpNAcb1-4:1 \
    --length 18 --counterion chloride --name chitosan --seed 12 -p chitosan
polysacc export gromacs namd --forcefield charmm36 --solvate 12 -p chitosan
```

## Window

Structure: Type **Polysaccharide from backbone and side chains**. Add three
backbone units with **Add unit...**: beta-D-glucosamine in its ammonium form
to position 4 with **Share** 2, the neutral amine to position 4 with share
3, and N-acetyl-beta-D-glucosamine to position 4 with share 1. Set **Length
of the backbone** to 18 and leave **Mixed units are placed** on random. Seed
12 on the first page. Modifications: add no step; set **Counterions for
charged groups** to chloride. Last page: tick **Fill a box with water**,
CHARMM36, GROMACS and NAMD.

## Notes

- CHARMM36 only. GLYCAM06j-1 has no glucosamine unit in the files the program
  reads, and the export is refused with a list of the residues.
- The parameters of the amine and ammonium groups are those of the CHARMM
  general force field, read from `par_all36_cgenff.prm` in the same `toppar`
  directory ([FORCEFIELDS.md](../FORCEFIELDS.md)).
- For a chitosan salt in a given ionic strength, add the salt with the tools
  of the simulation program after the export; the counterions here only make
  the system neutral.
- The straight chain is a starting shape. Add `coil: {spread: 40}` for a
  random coil, as in [tutorial 9](09_methyl_cellulose_coil.md).
