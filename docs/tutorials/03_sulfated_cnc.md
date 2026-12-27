# Tutorial 3: a sulfated nanocrystal with counterions, in water

The nanocrystal of tutorial 1 as it comes from sulfuric acid hydrolysis:
sulfate half-ester groups on O6 of surface chains, sodium counterions, water.

![The sulfated nanocrystal with its sodium ions. The water is not drawn.](figures/03_sulfated_cnc.png)

*The sulfated nanocrystal with its sodium ions. The water is not drawn. Drawn with `polysacc figure` from [figures/03_sulfated_cnc.yaml](figures/03_sulfated_cnc.yaml).*

Recipe: [recipes/03_sulfated_cnc.yaml](recipes/03_sulfated_cnc.yaml)

```yaml
functionalize:
  steps:
  - modification: sulfate
    surface_ds: 0.2
    positions: [O6]
  counterions: {ion: sodium}
  charge_area: outer
solvate: {padding: 12.0}
```

- `surface_ds` is the number of groups per surface residue. It is the
  number to compare with a degree of substitution measured on nanocrystals,
  where only the surface reacts. `ds` would count per residue of the whole
  crystal.
- The groups go to sites that are exposed, at random; `seed` fixes the
  choice. A site where the group would come too close to other atoms is
  skipped and another one taken.
- `charge_area` chooses the area for the surface charge density: `accessible`
  (the solvent-accessible area of the atoms) or `outer` (the smooth outer
  shape of the particle, as estimated from its dimensions). Both are always
  in the log.

Result: 86 sulfate groups (surface DS 0.2, DS of the whole crystal 0.119),
86 sodium ions, charge density -0.39 e/nm2 of accessible area and
-0.54 e/nm2 of outer shape, 21666 water molecules, 80570 atoms, net charge 0.

## What is written

```text
03_sulfated_cnc/
  sulfated_cnc.pdb
  sulfated_cnc_functionalization.json
  sulfated_cnc.log
  gromacs/  sulfated_cnc.top sulfated_cnc.gro em.mdp nvt.mdp npt.mdp
  lammps/  sulfated_cnc.data sulfated_cnc.settings in.min in.nvt in.npt
```

From the log:

```text
structure: 15228 atoms, 720 residues, 36 chains
  substituents 86, degree of substitution 0.1194
  surface residues 432, surface degree of substitution 0.1991
  accessible surface area before the run 220.01 nm2, surface charge density -0.3909 e/nm2 (charge before counterions per that area)
    per area of the smooth outer shape (157.86 nm2): -0.5448 e/nm2
  charge before counterions -86, counterions {'sodium': 86}, net charge +0
solvent: 21666 molecules of water
final structure: 80570 atoms, 22472 residues
box: 68.8982 84.0522 135.7855 A, 90.000 90.000 90.000 degrees
  net charge +0.0000 (formal charge +0), molecules 21788
  complete: every atom has a type and every term has parameters
warnings:
  none
```

## Command line

```
polysacc build crystal cellulose_Ibeta --face 1 1 0 6 --face 1 -1 0 6 --dp 20 \
    --name sulfated_cnc --seed 2026 -p cnc
polysacc functionalize sulfate --surface-ds 0.2 --positions O6 --counterion sodium \
    --charge-area outer -p cnc
polysacc export gromacs lammps --forcefield charmm36 --solvate 12 -p cnc
```

To put groups on chosen faces only, add `--face 1 1 0 --face -1 -1 0`. The
charge density of the outer shape is then given for those faces alone.

## Window

Build the crystal as in tutorial 1. Page Modifications: **Add...**, sulfate
half-ester, Amount **Surface degree of substitution** 0.2, Positions O6, OK.
Counterions: sodium. The summary shows the groups placed and both charge
densities while you edit. Last page: tick **Fill a box with water**, 12 A;
CHARMM36; GROMACS and LAMMPS.

## Notes

The file `sulfated_cnc_functionalization.json` lists every site that was
modified. If fewer groups were placed than asked for, the log warns and says
how many sites were in scope.
