# Tutorial 9: a methyl cellulose chain as a random coil, in water

A chain of 40 residues, built as a random coil instead of a straight rod,
methylated to a degree of substitution of 1.8, in a box of TIP3P water, with
CHARMM36.

Recipe: [recipes/09_methyl_cellulose_coil.yaml](recipes/09_methyl_cellulose_coil.yaml)

```yaml
seed: 9                      # decides the coil and the methylated sites
structure_files: [gro]       # with the water there are more atoms than a PDB file holds
structure:
  type: chain
  sequence: "{DGlcpb1-4}39DGlcpb1-OH"
  coil:
    spread: 40.0             # each torsion phi, psi: definition value +/- at most 40 degrees
functionalize:
  steps:
  - modification: methyl
    ds: 1.8                  # methyl groups per residue
    positions: [O2, O3, O6]
solvate: {padding: 12.0}
forcefield: {id: charmm36}
export:
- {engine: gromacs}
```

## What `coil` does

Without `coil`, every linkage gets the two torsions (phi and psi) of its
definition, and the chain is a straight rod. With `coil`, each torsion of each
linkage is the definition value changed by a random angle between `-spread`
and `+spread` degrees, so the chain wanders. While it is built the chain
avoids itself: heavy atoms of residues that are not linked stay at least
`clearance` apart (3.5 A unless you set it). The seed of the recipe decides
the coil; the same seed gives the same coil on every computer, another seed
another coil.

A larger spread gives a more compact coil. The log gives the size of the one
that was built:

```
coil: the torsions of each linkage are those of its definition, each changed by a random angle of at most 40 degrees; residues that are not linked are at least 3.5 A apart (heavy atoms); 54 placements tried
  radius of gyration 55.85 A, first to last residue 180.32 A
  note: a coil is a starting shape drawn at random, not an equilibrium conformation; minimize and equilibrate it before use
```

The note matters. The angles are drawn evenly within the spread, not from the
energy of the linkage, so the coil is a reasonable place to start a
simulation from and not a sample of the shapes the chain has in solution.
Equilibrate before you measure anything.

Result: 843 atoms in the chain, 72 methyl groups (degree of substitution
1.8), 42,199 water molecules, 127,656 atoms in all, box
154.45 x 51.39 x 160.67 A, net charge 0.

## Command line

```
polysacc build chain "{DGlcpb1-4}39DGlcpb1-OH" --coil 40 --name mc_coil --seed 9 --format gro -p mc
polysacc functionalize methyl --ds 1.8 --positions O2 O3 O6 -p mc
polysacc export gromacs --forcefield charmm36 --solvate 12 -p mc
```

`--coil-clearance 4` sets another clearance.

## Window

Structure: Type **Molecule from a sequence**, paste the sequence, tick
**random coil** and set **Spread of the torsions** to 40 degrees. The 3D view
shows the coil; change the random seed on the first page for another one.
Modifications: add a step, methyl, degree of substitution 1.8, positions O2,
O3 and O6. Last page: tick **Fill a box with water**, CHARMM36, GROMACS.

## Notes

- The box follows the shape of the coil, with the padding on every side. A
  flexible chain turns during a run; for long runs use a cubic box:
  `cell: {x: 160, y: 160, z: 160}`.
- If no coil is found ("no coil without contacts was found"), use a larger
  spread, a smaller clearance or another seed.
- Branched molecules can be coiled in the same way.
