# Tutorial 8: one chain in water, for AMBER

A single cellulose chain of eight residues in a box of TIP3P water, with
GLYCAM06j-1. The chain is finite, so the AMBER programs can run it.

Recipe: [recipes/08_chain_in_water.yaml](recipes/08_chain_in_water.yaml)

```yaml
structure:
  type: chain
  sequence: "DGlcpb1-4DGlcpb1-4DGlcpb1-4DGlcpb1-4DGlcpb1-4DGlcpb1-4DGlcpb1-4DGlcpb1-OH"
solvate: {padding: 12.0}
forcefield: {id: glycam06}
export:
- {engine: gromacs}
- {engine: amber}
```

The sequence is in condensed notation, from the non-reducing end to the
reducing end; `-OH` is the free reducing end. See [BUILDER.md](../BUILDER.md).

Result: 171 atoms in the chain, 2265 water molecules, box
30.94 x 33.31 x 67.33 A. The files in `amber/` are a `prmtop`, an `inpcrd`
and starter inputs for sander or pmemd.

## Command line

```
polysacc build chain "DGlcpb1-4DGlcpb1-4DGlcpb1-4DGlcpb1-4DGlcpb1-4DGlcpb1-4DGlcpb1-4DGlcpb1-OH" \
    --name chain --seed 8 -p chain
polysacc export gromacs amber --forcefield glycam06 --solvate 12 -p chain
```

## Window

Structure: Type **Molecule from a sequence**, paste the sequence. Last page:
tick **Fill a box with water**, GLYCAM06j-1, AMBER and GROMACS.

## Notes

The box is as long as the stretched chain plus the padding. A flexible chain
will turn and coil; for long runs use a cubic box with the longest length on
every side: `cell: {x: 67.3, y: 67.3, z: 67.3}`.
