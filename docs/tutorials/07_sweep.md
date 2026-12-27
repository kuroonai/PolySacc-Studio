# Tutorial 7: a batch of runs

Six builds from one recipe: three surface degrees of substitution, each with
two random arrangements of the groups.

Recipe: [recipes/07_sweep.yaml](recipes/07_sweep.yaml)

```yaml
sweep:
- {vary: functionalize.steps.0.surface_ds, values: [0.1, 0.2, 0.3]}
- {vary: seed, values: [1, 2]}
```

Each entry names a place in the recipe and the values it takes. Several
entries make a grid. `polysacc run 07_sweep.yaml` writes one directory per
run and a table, `cnc_sweep.csv`:

```
run,functionalize.steps.0.surface_ds,seed,atoms,residues,degree_of_substitution,surface_ds,charge_area,surface_charge_e_per_nm2,net_charge,warnings
surface_ds-0.1_seed-1,0.1,1,15400,763,0.059722,0.099537,accessible,-0.19545,0,0
...
```

The same from the command line, without the `sweep` key in the file:

```
polysacc run 07_sweep.yaml --set functionalize.steps.0.surface_ds=0.1,0.2,0.3 --set seed=1,2
```

Other places that are often varied: `structure.dp` (chain length),
`structure.faces.0.layers,structure.faces.1.layers` (crystal size; places
joined by a comma change together), `solvate.density`.

This recipe names no force field, so only structures are written and the
runs take seconds. Add `forcefield` and `export` to get simulation files for
every run. In the window a recipe with a sweep is opened and saved unchanged,
but the window builds one structure at a time; run the batch from the command
line.

## What is written

One directory for each run and one table of all of them, `cnc_sweep.csv`:

```text
07_sweep/
  cnc_sweep.csv
  surface_ds-0.1_seed-1/  cnc.pdb cnc.log cnc_functionalization.json
  surface_ds-0.1_seed-2/  ...
  surface_ds-0.2_seed-1/  ...
  ... six directories
```

The table, with some of its columns:

| run | atoms | DS | surface DS | charge density, e/nm2 | net charge | warnings |
| --- | --- | --- | --- | --- | --- | --- |
| surface_ds-0.1_seed-1 | 15400 | 0.060 | 0.100 | -0.195 | 0 | 0 |
| surface_ds-0.1_seed-2 | 15400 | 0.060 | 0.100 | -0.195 | 0 | 0 |
| surface_ds-0.2_seed-1 | 15572 | 0.119 | 0.199 | -0.391 | 0 | 0 |
| surface_ds-0.2_seed-2 | 15572 | 0.119 | 0.199 | -0.391 | 0 | 0 |
| surface_ds-0.3_seed-1 | 15748 | 0.181 | 0.301 | -0.591 | 0 | 0 |
| surface_ds-0.3_seed-2 | 15748 | 0.181 | 0.301 | -0.591 | 0 | 0 |

Two seeds at one surface degree of substitution give the same numbers and different sites.
