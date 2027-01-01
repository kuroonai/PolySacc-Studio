# Tutorial 18: an 18-chain fibril in water

A fibril of cellulose I-beta with 18 infinite chains, the number now thought
to make up the elementary fibril of land plants, in a box of water. The
cross-section is one of the ready-made ones, and every length is written in
nanometres.

![The 18-chain fibril in its box of water: (a) down the chains, five sheets of 3, 4, 4, 4 and 3 chains; (b) from the side.](figures/18_fibril_18_chains.png)

*The 18-chain fibril in its box of water: (a) down the chains, five sheets of 3, 4, 4, 4 and 3 chains; (b) from the side. Drawn with `polysacc figure` from [figures/18_fibril_18_chains.yaml](figures/18_fibril_18_chains.yaml).*

Recipe: [recipes/18_fibril_18_chains.yaml](recipes/18_fibril_18_chains.yaml)

```yaml
seed: 1
structure:
  type: crystal
  crystal: cellulose_Ibeta
  section: fibril_18_34443
  length: 40
  periodic_chain: true
  padding: 12
solvate: {density: 0.997}
forcefield: {id: charmm36}
export:
- {engine: gromacs}
```

- `section` names a ready-made cross-section of the crystal.
  `polysacc list "crystal cross-sections"` shows them:

  | name | chains | sheets parallel to (1 0 0) | from |
  |---|---|---|---|
  | `fibril_36_hexagonal` | 36 | 3, 4, 5, 6, 6, 5, 4, 3 | Gomes and Skaf 2012, Figure 1 |
  | `fibril_36_diamond` | 36 | six layers of six between (1 1 0) and (1 -1 0) | Oehme et al. 2015 |
  | `fibril_18_hexagonal` | 18 | 2, 3, 4, 4, 3, 2 | Kubicki et al. 2018 |
  | `fibril_18_34443` | 18 | 3, 4, 4, 4, 3 | Kubicki et al. 2018 |
  | `fibril_24_hexagonal` | 24 | 3, 4, 5, 5, 4, 3 | laid out in PolySacc Studio |

  The two 18-chain ones take the numbers of chains in each layer from the
  abstract of Kubicki et al., Sci. Rep. 2018, 8, 13983
  (doi:10.1038/s41598-018-32211-w), which finds the 3-4-4-4-3 arrangement the
  most probable. The 24-chain one is not from the literature.
- Any other arrangement is written in the same way as these are defined:
  `sheets: {hkl: [1, 0, 0], chains: [2, 3, 4, 4, 3, 2]}` in place of
  `section` (tutorial 17).
- `length: 40` with `periodic_chain` is rounded up to whole unit cells, here
  4 cells of 10.38 A. `padding: 12` is the water between the fibril and
  the sides of the box. A number without a unit is in angstrom.

Result: 11553 atoms; 18 chains of 8 residues, bonded to their own images;
2843 water molecules; box 44.6 x 59.2 x 41.5 A; net charge 0.

## What is written

```text
18_fibril_18_chains/
  fibril18.log
  gromacs/  fibril18.top fibril18.gro em.mdp nvt.mdp npt.mdp
```

From the log:

```text
sizes and short forms:
  cross-section fibril_18_34443: 18-chain fibril, five sheets (3-4-4-4-3), 18 chains (five sheets parallel to (1 0 0) with 3, 4, 4, 4 and 3 chains); sheets (1 0 0) with 3, 4, 4, 4, 3
  chains: 40 A asked for; 4 cells of 10.380 A, 41.52 A

structure: 3024 atoms, 144 residues, 18 chains
solvent: 2843 molecules of water
final structure: 11553 atoms, 2987 residues
box: 44.5956 59.1726 41.5200 A, 90.000 90.000 90.000 degrees
  net charge +0.0000 (formal charge +0), molecules 2861
  complete: every atom has a type and every term has parameters
```

The log and the files are in angstrom (GROMACS files in nanometres, as that
program wants them), whatever unit the recipe used.

## Command line

```
polysacc build crystal cellulose_Ibeta --section fibril_18_34443 --length 40 \
    --periodic-chain --padding 12 --name fibril18 -p fibril18
polysacc export gromacs --forcefield charmm36 --solvate 0.997 --seed 1 -p fibril18
```

## Window

View > Lengths in > nanometres. Page Structure: Crystal, cellulose I-beta;
from the list **Ready-made cross-section...** choose "18-chain fibril, five
sheets (3-4-4-4-3)", which fills in **Chains in each sheet**. Length: **Unit
cells along the chain**, type 40 A into the size beside the count, and tick
infinite chains; padding 12 A. Page 4: water at 0.997 g/cm3, force field CHARMM36, GROMACS.
Build > Build and export.

## Notes

- The starter minimization of GROMACS ran on these files without changes.
- The chains have no ends, so the box is exactly as long as the chains and
  must stay so: use pressure coupling that leaves the chain direction alone
  or couples it separately.
