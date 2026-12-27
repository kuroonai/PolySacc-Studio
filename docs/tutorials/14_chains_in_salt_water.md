# Tutorial 14: several chains in salt water

Six chains of oxidized cellulose, each 16 residues long with a carboxylate
group on every second residue, as random coils in a box of 70 A of water
with sodium counterions and 0.1 mol/L sodium chloride. CHARMM36.

![The six oxidized chains in their box, one colour each, with sodium and chloride ions. The water is not drawn.](figures/14_chains_in_salt_water.png)

*The six oxidized chains in their box, one colour each, with sodium and chloride ions. The water is not drawn. Drawn with `polysacc figure` from [figures/14_chains_in_salt_water.yaml](figures/14_chains_in_salt_water.yaml).*

Recipe: [recipes/14_chains_in_salt_water.yaml](recipes/14_chains_in_salt_water.yaml)

```yaml
seed: 14
components:
- name: chain
  structure:
    type: chain
    sequence: "{DGlcpb1-4}15DGlcpb1-OH"
    coil: {spread: 40.0}
  functionalize:
    steps:
    - {modification: carboxylate, fraction: 0.5}
  copies: 6
box: {x: 70.0, y: 70.0, z: 70.0}
solvate: {}
ions:
  neutralize: true
  salt: {concentration: 0.1}
```

## One component, six different chains

There is one component and nothing says where it goes, so its six copies
are placed at random in the whole box. Because the component has a random
coil and a random substitution, every copy is built anew with its own random
numbers: six different coils with different residues oxidized. Add
`identical: true` to the component for six copies of one chain.

No component is periodic, so `box` gives all three lengths.

## Ions

Each chain has a charge of -8. The component asks for no counterions of its
own, so nothing is placed next to the groups. `ions` works on the whole box
after the water is there: `neutralize` adds the 48 sodium ions that bring
the charge to zero, and `salt` adds sodium chloride for 0.1 mol/L in the
volume the water fills. Each ion takes the place of a water molecule chosen
at random, at least 4 A from the chains and from the other ions.

```
placement: every component is a rigid body; no two atoms of different bodies are closer than 2 A, periodic images included
  smallest distance between two bodies: 2.62 A
  chain: 6 copies in the whole box, 17 placements tried
  formal charge: chain -48

solvent: 10864 molecules of water
ions: 68 sodium and 20 chloride, in the places of solvent molecules chosen at random, at least 4 A from the structure and from each other
  to bring the charge of -48 to zero: 48 sodium, 0 chloride
  salt: 20 formula units in 325.957 nm3 of solvent, 0.1019 mol/L
```

The concentration reached is not exactly the one asked for, because the
number of formula units is whole.

Result: 34,354 atoms; 10,864 water molecules before the ions took 88 of
their places; box 70 x 70 x 70 A; net charge 0. The starter minimization of
GROMACS converges in 1,173 steps, and that of NAMD runs to the end.

## What is written

```text
14_chains_in_salt_water/
  oxidized_solution.gro
  oxidized_solution_functionalization.json
  oxidized_solution.log
  gromacs/  oxidized_solution.top oxidized_solution.gro em.mdp nvt.mdp npt.mdp
  charmm/  oxidized_solution.psf oxidized_solution.crd oxidized_solution.pdb oxidized_solution.coor oxidized_solution.rtf oxidized_solution.prm charmm_min.inp namd_min.conf charmm_nvt.inp namd_nvt.conf charmm_npt.inp namd_npt.conf
```

From the log:

```text
solvent: 10864 molecules of water
final structure: 34354 atoms, 10960 residues
box: 70.0000 70.0000 70.0000 A, 90.000 90.000 90.000 degrees
  net charge +0.0000 (formal charge +0), molecules 10870
  complete: every atom has a type and every term has parameters
warnings:
  gromacs, namd: a molecule of 323 atoms in the component chain spans 78.1 A along c of a box 70.0 A wide there: it is longer than the box and lies beside its own periodic image. Make the box at least 90.1 A wide along c, or the molecule shorter
  gromacs, namd: a molecule of 323 atoms in the component chain spans 78.0 A along c of a box 70.0 A wide there: it is longer than the box and lies beside its own periodic image. Make the box at least 90.0 A wide along c, or the molecule shorter
  gromacs, namd: a molecule of 323 atoms in the component chain spans 74.8 A along b of a box 70.0 A wide there: it is longer than the box and lies beside its own periodic image. Make the box at least 86.8 A wide along b, or the molecule shorter
  gromacs, namd: a molecule of 323 atoms in the component chain spans 63.1 A along b of a box 70.0 A wide there: it comes within 6.9 A of its own periodic image, closer than the cut-off of 12.0 A. Make the box at least 75.1 A wide along b, or the molecule shorter
  gromacs, namd: a molecule of 323 atoms in the component chain spans 61.2 A along c of a box 70.0 A wide there: it comes within 8.8 A of its own periodic image, closer than the cut-off of 12.0 A. Make the box at least 73.2 A wide along c, or the molecule shorter
  gromacs, namd: and 1 more molecules like these
```

## Window

Page **2 Structure**: choose **Molecule from a sequence**, type the sequence
and tick **random coil**; page **3 Modifications**: add a carboxylate step
with fraction 0.5. Page **1 Project**: choose **A system of several
components in one box**; the chain is the first component. On the page
**2 System**: **Placed at random**, 6 copies, **The whole box**; box lengths
70, 70, 70. Page **5 Force field and files**: tick **Fill a box with water**,
CHARMM36, GROMACS and NAMD. Page System: tick **Bring the total charge to
zero** and **Add salt**, 0.1 mol/L.

## Notes

- A coil is a starting shape drawn at random, not an equilibrium
  conformation; minimize and equilibrate before use (tutorial 9).
- More chains or a smaller box make the placing harder. The build stops
  with the number placed when a copy finds no place in 1000 tries.
- Calcium in place of sodium: `ions: {neutralize: true, cation: calcium}` gives
  24 calcium ions.
