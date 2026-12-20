# Tutorial 6: a bulk crystal, periodic in all directions

A block of 4 x 4 x 4 unit cells of cellulose I-beta that fills its box: no
surface, no water. Use it to test a force field against the crystal
structure (cell lengths, density, hydrogen bonds).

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
