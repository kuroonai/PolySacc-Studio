# Force fields

PolySacc assigns atom types, charges and bonded and non-bonded parameters to a
built structure, and refuses to hand over a topology that has gaps. This page
explains how to give it the force-field files, how to read its report, and how
to add parameters of your own.

Supported so far: **CHARMM36 carbohydrates** (release `toppar_c36_feb26`).
GLYCAM06 is planned next.

## 1. Get the force-field files

The force-field files are not shipped with PolySacc. Download the CHARMM
toppar archive `toppar_c36_feb26.tgz` from the MacKerell group page
(<https://mackerell.umaryland.edu/charmm_ff.shtml>) and unpack it. PolySacc
reads four files from the `toppar` directory:

```
top_all36_carb.rtf
par_all36_carb.prm
stream/carb/toppar_all36_carb_imlab.str
toppar_water_ions.str
```

Tell PolySacc where the directory is, either in the call (below) or with an
environment variable:

| System | Command |
|---|---|
| Windows (PowerShell) | `$env:POLYSACC_FF_CHARMM36 = "C:\path\to\toppar"` |
| macOS, Linux | `export POLYSACC_FF_CHARMM36=/path/to/toppar` |

Each file is checked against the SHA-1 recorded in
`src/polysacc/data/forcefields/charmm36.yaml`. A file from another release is
rejected, because atom types and patches change between releases. Pass
`verify=False` to use it anyway; the report then lists the checksums it found.

## 2. Assign

```python
from polysacc.build import build_chain
from polysacc.defs import Registry
from polysacc.ff import assign, load_forcefield

registry = Registry.default()
chain = build_chain(["bDGlcp"] * 8, "b14", registry=registry)

forcefield = load_forcefield("charmm36", "/path/to/toppar", registry=registry)
typed, topology = assign(chain, forcefield, registry=registry)
print(topology.report())
```

`typed` is the structure with types and charges filled in. `topology` holds
the bonds, angles, dihedrals and impropers with their parameters, the
non-bonded parameters, the charge of every residue and molecule, and the list
of files the numbers came from.

## 3. When something is missing

`assign` raises `IncompleteTopologyError` when any term has no parameters, when
a group sits at a position the force field has no patch for, or when the
charges do not add up to the formal charge. The message names the atoms:

```
INCOMPLETE: 0 problems, 1 kinds of terms without parameters
  no dihedral parameters for CT-OE-SU-OS (3 occurrences), for example:
    C6 (chain A, residue 2 BGC, atom 40)  O6 (...)  S6 (...)  OS62 (...)
```

To look at the incomplete result without an exception, pass
`allow_incomplete=True` and check `topology.complete`, `topology.missing` and
`topology.problems` yourself. Nothing is filled in with guessed values.

## 4. Add your own parameters

For a group that has no published parameters you can supply your own. Two
things are needed.

**The parameters**, in a CHARMM-format file (`.rtf`, `.prm` or `.str`) that
defines the patch and any new bond, angle, dihedral and non-bonded terms:

```python
forcefield = load_forcefield(
    "charmm36", "/path/to/toppar", registry=registry,
    extra_files=["my_group.str"],
)
```

**The mapping**, in your modification definition file, saying which patch
applies at which position:

```yaml
forcefields:
  charmm36: {O6: {patch: MYGRP}}
```

Atom names in the patch must match the atom names of the modification. Where
they differ, list them: `{patch: MYGRP, atoms: {OURNAME: THEIRNAME}}`. Load
your definition directory with `Registry.add_directory(...)`.

Files given this way are marked `USER-SUPPLIED` in every report, so a topology
built with them is never mistaken for the published force field. Keep all
parameters within one force-field family.

## 5. What is covered

| Structure | CHARMM36 |
|---|---|
| Cellulose Iα, Iβ, II, III_I (residue `BGLC`, linkage patch `14bb`) | yes |
| Sulfate at O2, O3, O6 (`2BSUF`, `3BSUF`, `6TSUF`) | yes |
| Methyl ether at O2, O3, O6 (`2BOME`, `3BOME`, `6TOME`) | yes |
| Acetyl ester at O2, O3, O6 (`2BAC`, `3BAC`, `6TAC`) | yes |
| Carboxylate at C6 (`6TCOO`) | yes |
| Na⁺, K⁺, Ca²⁺, Cl⁻ (`SOD`, `POT`, `CAL`, `CLA`) | yes |
| Any of the groups at O1 or O4 (chain ends) | no patch; refused |

The residues at the two ends of a finite chain each carry a small charge
(+0.18 and −0.18) that cancels over the chain. This follows from how the
CHARMM36 linkage patch assigns charges; the chain as a whole is neutral.
