# Tutorial 2: a fibril of infinite chains in water

The same 36-chain cross-section, but the chains have no ends: each is bonded
to its own image across the box along z. Water fills the space around the
fibril. This is the usual model of the middle of a long fibril.

Recipe: [recipes/02_fibril_in_water.yaml](recipes/02_fibril_in_water.yaml)

```yaml
structure:
  type: crystal
  crystal: cellulose_Ibeta
  faces:
  - {hkl: [1, 1, 0], layers: 6}
  - {hkl: [1, -1, 0], layers: 6}
  repeats: 6
  periodic_chain: true
  padding: 12.0
solvate: {density: 0.997}
forcefield: {id: charmm36}
export:
- {engine: gromacs}
- {engine: namd}
```

- `repeats: 6` is six unit cells along the chain, 62.28 A (12 residues).
  With CHARMM36 keep this at 3 or more, so that the box is at least 24 A long.
- `padding` is the space between the fibril and each side of the box. The
  fibril and its image are then 24 A of water apart.
- The number of water molecules is the density times the free volume: the
  box less the solvent-excluded volume of the fibril.

Result: 9072 atoms of cellulose, 7380 water molecules, box
66.08 x 71.48 x 62.28 A, 31212 atoms.

## Command line

```
polysacc build crystal cellulose_Ibeta --face 1 1 0 6 --face 1 -1 0 6 --repeats 6 \
    --periodic-chain --padding 12 --name fibril --seed 1 -p fibril
polysacc export gromacs namd --forcefield charmm36 --solvate -p fibril
```

## Window

As tutorial 1, but Length: **Unit cells along the chain**, 6, with **infinite
chains (bonded across the box)** ticked and **Space around the crystal** 12.
On the last page tick **Fill a box with water**, and GROMACS and CHARMM and NAMD.

## Notes

- The AMBER programs cannot run this structure (bonds across the box); the
  export refuses it for them. CHARMM itself needs the image patches that are
  written for it; see [EXPORT.md](../EXPORT.md).
- At constant pressure, let the length along the chains change separately
  from the other two directions.
