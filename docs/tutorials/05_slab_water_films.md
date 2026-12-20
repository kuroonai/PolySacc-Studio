# Tutorial 5: a slab oxidized on both faces, with water films placed by Packmol

A (1-10) slab of cellulose I-beta with carboxylate groups (as from TEMPO
oxidation) on both faces, sodium counterions, and a film of water 15 A deep
on each face. The rest of the box is empty, so each film has a free surface.
The water molecules are placed by Packmol.

Recipe: [recipes/05_carboxylated_slab_water_films.yaml](recipes/05_carboxylated_slab_water_films.yaml)

```yaml
structure:
  type: crystal
  crystal: cellulose_Ibeta
  slab: {hkl: [1, -1, 0], width: 4, layers: 4}
  repeats: 4
  periodic_chain: true
functionalize:
  steps:
  - modification: carboxylate
    fraction: 0.5
    faces: [[1, -1, 0], [-1, 1, 0]]
  counterions: {ion: sodium}
  charge_area: outer
cell: {z: 100.0}
solvate:
  thickness: 15.0
  packer: packmol
```

- Both faces are named, so groups go to both, and the charge density is
  given for both faces together: 8 charges on 2 x 17.68 nm2, -0.23 e/nm2.
- `cell.z` sets the height of the box; without `position` the slab is in
  its middle.
- `thickness` limits the water to 15 A beyond the highest and the lowest
  atom. With `region: above` or `below` there would be one film only.
- `packer: packmol` runs Packmol. Its input, its output and what it printed
  are kept in `out/.../packmol/`. Leave the key out to use the built-in
  lattice, which needs no other program.

Result: 1989 water molecules in two films, box 41.52 x 42.57 x 100 A,
11335 atoms, net charge 0.

## What Packmol is given

`packmol/packmol.inp`, written for this build:

```
tolerance 2.0
filetype xyz
output packed.xyz
seed 6
pbc 0. 0. 0. 41.5200 42.5739 100.0000

structure structure.xyz
  number 1
  fixed 0. 0. 0. 0. 0. 0.
end structure

structure solvent.xyz
  number ...
  inside box 0. 0. ... 41.5200 42.5739 ...
end structure
```

The slab is a fixed structure, the box is periodic (`pbc`), and each film is
one group of water molecules in a range of z. The numbers of molecules are
worked out here, from the density and the free volume of each film. You can
change the file and run `packmol < packmol.inp` yourself. Packmol is used for
boxes with right angles only; for an oblique box (cellulose I-alpha slabs)
use the lattice.

## Command line

```
polysacc config --tool packmol packmol
polysacc build crystal cellulose_Ibeta --slab 1 -1 0 4 4 --repeats 4 --periodic-chain \
    --name slab_films --seed 5 -p films
polysacc functionalize carboxylate --fraction 0.5 --face 1 -1 0 --face -1 1 0 \
    --counterion sodium --charge-area outer -p films
polysacc export gromacs --forcefield charmm36 --cell 0 0 100 --solvate \
    --solvent-thickness 15 --packer packmol -p films
```

## Window

Structure: Surface slab `1 -1 0`, width 4, layers 4; 4 unit cells along the
chain, infinite chains. Modifications: carboxylate, Fraction of the sites in
scope 0.5, Crystal faces `1 -1 0; -1 1 0`; counterions sodium. Last page:
tick **Fill a box with water**; tick **Limit the layer of water to** 15 A;
**Water placed by** Packmol; Box lengths: tick z, 100. The command that starts
Packmol is set in Tools > Settings, page Simulation programs. The display
shows the lattice placement; Packmol runs when the files are written.

## Notes

- The empty space must be thicker than the cut-off, so that the two films do
  not interact through it more than intended. Here it is about 41 A.
- Run at constant volume. A barostat would close the empty space.
- Packmol: Martinez, Andrade, Birgin, Martinez, J. Comput. Chem. 2009, 30,
  2157-2164, doi:10.1002/jcc.21224. Cite it when you use this option.
