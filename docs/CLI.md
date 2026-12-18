# The command line

`polysacc` builds a structure, functionalizes it and writes the files of the
MD engines. It is installed with the package (`pip install -e .`); `python -m
polysacc` does the same.

There are two ways to work, and they give identical files:

- **step by step**, with `polysacc build`, `polysacc functionalize` and
  `polysacc export` in a project directory;
- **from a recipe file**, with `polysacc run recipe.yaml`.

The step-by-step commands work by writing a recipe (`recipe.yaml` in the
project directory) and running it, so a project can always be repeated,
shared, or edited by hand and run again.

Every command has `--help`. `polysacc list` shows the crystals, residues,
modifications, force fields, water models and engines that can be named.

## Step by step

```bash
# 1. a cellulose I-beta crystal: (110) and (1-10) faces, 6 layers each, 20 residues long
polysacc build crystal cellulose_Ibeta --face 1 1 0 6 --face 1 -1 0 6 --dp 20 \
    --name cnc --seed 2026 -p my_cnc

# 2. sulfate half-esters on O6 at the surface, DS 0.05, with sodium counterions
polysacc functionalize sulfate --ds 0.05 --positions O6 --location surface \
    --counterion sodium -p my_cnc

# 3. CHARMM36, in water, files for GROMACS and NAMD
polysacc export gromacs namd --forcefield charmm36 \
    --ff-dir /path/to/toppar --solvate 12 -p my_cnc
```

`my_cnc/` then holds:

```
recipe.yaml                   the recipe of the project
cnc.pdb                       the structure
cnc_functionalization.json    every modified site, the achieved degree of substitution
cnc.log                       version, inputs, seed, reports, citations
gromacs/  cnc.top cnc.gro em.mdp nvt.mdp npt.mdp
charmm/   cnc.psf cnc.crd cnc.pdb cnc.coor cnc.rtf cnc.prm charmm_min.inp namd_min.conf
```

Each command runs the whole recipe again, so the files always belong together.
The same recipe and seed always give the same files.

### `polysacc build`

`polysacc build crystal CRYSTAL` builds a crystal from unit-cell data.

| Option | Meaning |
|---|---|
| `--supercell NA NB` | a block of NA x NB unit cells; with `--periodic-a`, `--periodic-b` periodic sideways |
| `--face H K L LAYERS` | a pair of opposite faces with LAYERS chain layers between them; repeat for each pair |
| `--dp N` | residues per chain (finite chains) |
| `--repeats N` | unit cells along the chain; with `--periodic-chain` the chains are infinite |
| `--padding A` | empty space on each open side of the box, in angstrom (default 10) |

`polysacc build chain "SEQUENCE"` builds one linear or branched molecule from
a sequence in condensed notation, for example `"{DGlcpb1-4}9DGlcpb1-OH"`
(see `BUILDER.md`).

Both take `--name` (name of the files, default `system`), `--seed`
(default 0) and `--format pdb gro cif xyz` (structure files, default `pdb`).
`build` refuses to overwrite the recipe of an existing project.

### `polysacc functionalize`

`polysacc functionalize MODIFICATION` adds one modification step. Steps are
applied in the order they were added; `--replace` drops the earlier ones.

| Option | Meaning |
|---|---|
| `--ds X` | degree of substitution added by this step (substituents per residue of the whole structure) |
| `--fraction X` | share of the sites that are in scope |
| `--count N` | number of sites |
| `--site CHAIN RESIDUE POSITION` | one exact site; repeat for more |
| `--positions O2 O3 O6` | only these hydroxyl positions |
| `--location surface` / `bulk` | only chains at the surface, or inside |
| `--face H K L` | only sites on this crystal face; repeat for more |
| `--chains`, `--residues`, `--end` | only these chain indices, residue numbers, or chain ends |
| `--pattern random` / `uniform` / `blockwise` | how sites are chosen; `--block-length` for blockwise |
| `--counterion ION` | neutralize charged groups with this ion; `--no-counterions` removes it |
| `--min-distance A` | smallest allowed distance between a new group and other atoms (default 1.5) |

Give exactly one of `--ds`, `--fraction`, `--count`, `--site`.

### `polysacc export`

`polysacc export ENGINE [ENGINE ...]` assigns the force field and writes the
files. Engines: `gromacs`, `charmm`, `namd`, `amber`, `lammps` (`charmm` and
`namd` are one set of files; name one of them).

| Option | Meaning |
|---|---|
| `--forcefield ID` | `charmm36` or `glycam06`; remembered for later exports |
| `--ff-dir DIR` | where the force-field files are; or set `POLYSACC_FF_CHARMM36`, `POLYSACC_FF_GLYCAM06` |
| `--water MODEL`, `--water-dir DIR` | another water model; the directory of water and ion files when they are separate (GLYCAM06: `POLYSACC_FF_GLYCAM06_WATER`) |
| `--cutoff A` | non-bonded cut-off of the starter input files, in angstrom (see below) |
| `--solvate [PADDING]` | fill a box with water, PADDING angstrom around the structure (default 12); `--no-solvate` removes it |
| `--allow-incomplete` | write files even when parameters are missing; such files are not fit for simulation |
| `--allow-periodic-bonds` | AMBER only: write a topology with bonds across the box |

The force-field files are not part of PolySacc Studio; `FORCEFIELDS.md` says
where to get them. Export stops with a list of the atoms involved when a
parameter is missing, and the engine must fit the force field (CHARMM and NAMD
files only for CHARMM36, AMBER files only for GLYCAM06; GROMACS and LAMMPS
take both).

### The cut-off

Without `--cutoff`, each starter input uses the usual cut-off of the force
field in that engine:

| Force field | Engine | Default |
|---|---|---|
| CHARMM36 | GROMACS, CHARMM, NAMD, LAMMPS | 12 A, Lennard-Jones force switched off from 10 A |
| GLYCAM06 | AMBER (sander, pmemd) | 8 A |
| GLYCAM06 | GROMACS, LAMMPS | 10 A |

`--cutoff 10` sets the cut-off to 10 A. For CHARMM36 the switch then starts
2 A before it (8 A) and the pair list of CHARMM and NAMD reaches 2 A beyond
it. CHARMM36 was parameterized with 12 A; a shorter cut-off changes the
Lennard-Jones energy, so keep the default unless you have a reason. Values
under 6 A are refused. The cut-off only changes the starter input files; the
topology and parameter files are the same.

### Dry run

`--dry-run` on any command checks the request and prints the recipe, the files
that would be written and the citations, and writes nothing. Mistakes that can
be seen without building (an unknown crystal, modification, ion, force field
or water model; an engine that does not fit the force field) are all reported
at once.

## Recipe files

`polysacc run recipe.yaml` runs a recipe end to end; `-o DIR` writes somewhere
else than the recipe says; `--dry-run` as above. A complete recipe:

```yaml
kind: recipe
name: cnc                  # names the files; default: system
seed: 2026                 # fixes every random choice; default: 0
structure:
  type: crystal
  crystal: cellulose_Ibeta
  faces:                   # or  supercell: {na: 4, nb: 4, periodic: [true, true]}
  - {hkl: [1, 1, 0], layers: 6}
  - {hkl: [1, -1, 0], layers: 6}
  dp: 20                   # or  repeats: 10  (with  periodic_chain: true  for infinite chains)
functionalize:
  steps:
  - modification: sulfate
    ds: 0.05               # or fraction, count, sites: [[chain, residue, position], ...]
    positions: [O6]
    location: surface      # any (default), surface, bulk
    faces: [[1, 1, 0], [-1, -1, 0]]
  - modification: carboxylate
    ds: 0.08
    pattern: uniform       # random (default), uniform, blockwise
  counterions: {ion: sodium}
solvate: {padding: 12.0}
forcefield:
  id: charmm36
  directory: /path/to/toppar      # or the environment variable POLYSACC_FF_CHARMM36
export:
- {engine: gromacs}
- {engine: namd, cutoff: 12.0}
structure_files: [pdb, gro]       # pdb (default), gro, cif, xyz
output: runs/cnc                  # default: the directory of the recipe
```

Only `structure` is required. Further keys: `definitions` (directories with
your own definition files), `structure.padding`, `structure.center`; per step
`chains`, `residue_numbers`, `end`, `block_length`, `min_exposure`,
`face_depth`, `face_inset`; `functionalize.min_distance`;
`counterions.distance` and `clearance`; `solvate.solvent` and `clearance`;
`forcefield.water`, `water_directory`, `extra_files` (your own parameter
files, marked as user-supplied in the log); per export `allow_incomplete`
and `allow_periodic_bonds`. A single molecule is
`structure: {type: chain, sequence: "DGlcpb1-4DGlcpb1-OH"}`.

Relative paths in a recipe are taken from the directory of the recipe file. A
key that is not known is an error, with its place in the file.

From Python, the same thing is:

```python
from polysacc.recipe import load_recipe, run

result = run(load_recipe("recipe.yaml"), base=".")
print(result.log)          # result.system, result.topology, result.report, result.files
```

## The log

Every run writes `NAME.log` next to the files:

- the version of PolySacc Studio, of Python and NumPy, and the date;
- the random seed and the complete recipe;
- atom and residue counts, the box, the functionalization report (requested
  and achieved degree of substitution, sites skipped for clashes, charges);
- the topology report: the force-field files read with their checksums, the
  number of terms, the net charge, and anything missing;
- citations for the crystal structure, the residue and linkage data, each
  modification, the ions, the solvent, the force field and the water model;
- warnings (a net charge left on the system, a water model that is not the
  standard one of the force field, close contacts) and the list of files.

Warnings are also printed to the terminal. A failed command prints
`polysacc: error: ...` and returns status 2.

## Not yet available

Batch runs over a range of values (chain length, degree of substitution,
crystal size) are planned next; until then, write one recipe per value.
