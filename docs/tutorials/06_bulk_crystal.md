# Tutorial 6: a bulk crystal, periodic in all directions

A block of 4 x 4 x 4 unit cells of cellulose I-beta that fills its box: no
surface, no water. Use it to test a force field against the crystal
structure (cell lengths, density, hydrogen bonds).

![The bulk crystal seen down the chains. The black frame is the box; one copy on each side is drawn to show that the crystal has no surface.](figures/06_bulk_crystal.png)

*The bulk crystal seen down the chains. The black frame is the box; one copy on each side is drawn to show that the crystal has no surface. Drawn with `polysacc figure` from [figures/06_bulk_crystal.yaml](figures/06_bulk_crystal.yaml).*

Recipe: [recipes/06_bulk_crystal.yaml](recipes/06_bulk_crystal.yaml)

```yaml
structure:
  type: crystal
  crystal: cellulose_Ibeta
  supercell: {na: 4, nb: 4, periodic: [true, true]}
  repeats: 4
  periodic_chain: true
```

Result: 5376 atoms, 32 chains, box 31.136 x 32.804 x 41.520 A with
gamma = 96.55 degrees: four times the cell of Nishiyama, Langan and Chanzy
(doi:10.1021/ja0257319). The box is monoclinic; all four engines take it.

## What is written

```text
06_bulk_crystal/
  bulk.pdb
  bulk.cif
  bulk.log
  gromacs/  bulk.top bulk.gro em.mdp nvt.mdp npt.mdp
  lammps/  bulk.data bulk.settings in.min in.nvt in.npt
```

From the log:

```text
structure: 5376 atoms, 256 residues, 32 chains
final structure: 5376 atoms, 256 residues
box: 31.1360 32.8040 41.5200 A, 90.000 90.000 96.550 degrees
  net charge +0.0000 (formal charge +0), molecules 32
  complete: every atom has a type and every term has parameters
warnings:
  none
```

## Command line

```
polysacc build crystal cellulose_Ibeta --supercell 4 4 --periodic-a --periodic-b \
    --repeats 4 --periodic-chain --name bulk --format pdb cif -p bulk
polysacc export gromacs lammps --forcefield charmm36 -p bulk
```

## Window

Structure: **Block of unit cells**, a: 4, b: 4, tick **periodic along a** and
**along b**; 4 unit cells along the chain, infinite chains.

## Notes

- With a 12 A cut-off every width of the box must be at least 24 A. Three
  cells along a (23.3 A) would be too few; the log warns in that case.
- Other allomorphs: `cellulose_Ialpha`, `cellulose_II`, `cellulose_III_I`.
- Run at constant pressure with all box lengths and angles free to compare
  the cell with the experimental one.
