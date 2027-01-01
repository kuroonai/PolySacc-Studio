# Force fields

PolySacc assigns atom types, charges and bonded and non-bonded parameters to a
built structure, and refuses to hand over a topology that has gaps. This page
explains how to give it the force-field files, how to read its report, and how
to add parameters of your own.

Supported: **CHARMM36 carbohydrates** (id `charmm36`, release
`toppar_c36_feb26`) and **GLYCAM06j-1** (id `glycam06`). The examples use
CHARMM36; GLYCAM06 works the same way, and section 6 lists what differs.

## 1. Get the force-field files

The force-field files are not shipped with PolySacc. Download the CHARMM
toppar archive `toppar_c36_feb26.tgz` from the MacKerell group page
(<https://mackerell.umaryland.edu/charmm_ff.shtml>) and unpack it. PolySacc
reads five files from the `toppar` directory:

```
top_all36_carb.rtf
par_all36_carb.prm
par_all36_cgenff.prm
stream/carb/toppar_all36_carb_imlab.str
toppar_water_ions.str
```

`par_all36_cgenff.prm` is the parameter file of the CHARMM general force
field of the same release (Vanommeslaeghe et al., J. Comput. Chem. 2010, 31,
671, doi:10.1002/jcc.21367). The carbohydrate files use some of its atom
types, for the amine and ammonium groups of glucosamine among others, and
leave their parameters to it; this is one force-field family, as the CHARMM
programs read the files together. It is read before the stream file, so
where both give a term the carbohydrate value is used. It is needed since version 0.3.0,
for every structure.

The last file holds the standard water model and the ions. With
`load_forcefield(..., water=...)` another water file of the release is read in
its place, for example `non_charmm/toppar_water_ions_spc_e.str`.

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
| α-chitin, β-chitin (residue `BGLCNA`, linkage patch `14bb`) | yes |
| Sulfate at O2, O3, O6 (`2BSUF`, `3BSUF`, `6TSUF`) | yes |
| Methyl ether at O2, O3, O6 (`2BOME`, `3BOME`, `6TOME`) | yes |
| Acetyl ester at O2, O3, O6 (`2BAC`, `3BAC`, `6TAC`) | yes |
| Carboxylate at C6 (`6TCOO`) | yes |
| Phosphate monoester at O2, O3 with charge −1, −2 or 0 (`2BPH1`, `3BPH1`; `2BPH`, `3BPH`; `2BPH0`, `3BPH0`) | yes; CHARMM36 only |
| Phosphate monoester at O6 or O4 | refused: the patches exist, but terms they need are not in the files read (see `reference/PARAMETER_COVERAGE.md`) |
| Amine in place of the C6 hydroxyl (`6TAM`, neutral) | yes; CHARMM36 only |
| Na⁺, K⁺, Ca²⁺, Cl⁻ (`SOD`, `POT`, `CAL`, `CLA`) | yes |
| Water: TIP3P (`TIP3`, the standard), SPC, SPC/E, TIP3P-PME B and F | yes; see `docs/EXPORT.md`, "Choosing the water model" |
| Water with four or five sites (TIP4P and TIP5P families) | refused: massless sites are not written yet |
| Chain ends: sulfate, methyl, phosphate at O1 of the reducing end (`1BSUF`, `1BOME`, `1BPH1`, `1BPH`, `1BPH0`); sulfate, methyl, acetyl at O4 of the non-reducing end (`4BSUF`, `4BOME`, `4BAC`) | yes; CHARMM36 only, but for the methyl group at O1 |
| Glucosamine: ammonium form (`BGLCN`, `AGLCN`, charge +1) and neutral amine (`2AGLC0`, beta) | CHARMM36 only; GLYCAM06j-1 has no unit in the files read and assignment is refused |
| L-arabinofuranose (`ALARB`, `BLARB`; GLYCAM06 units `aD`, `aU`) and linkages from it (`docs/BUILDER.md`) | yes, both force fields; unmodified only |
| A modification on a residue whose ring is not six-membered | refused: the patches and units of the modification definitions are those of pyranoses |
| Methyl glycoside (methyl at O1; the ending `-OME` of a sequence) | yes: CHARMM36 `1BOME` for an equatorial and `1AOME` for an axial O1; GLYCAM06 residue `OME` in place of `ROH` |

GLYCAM06 covers the cellulose crystals and the sulfate, methyl, acetyl and carboxylate groups at
O2, O3 and O6 (C6 for the carboxylate); it has no phosphate or amine group in its files, and the
chain-end sites are not assigned for it. Its ions (Na⁺, K⁺, Ca²⁺, Cl⁻) and TIP3P water
need the AmberTools files (section 6).

The residues at the two ends of a finite chain each carry a small charge
(+0.18 and −0.18) that cancels over the chain. This follows from how the
CHARMM36 linkage patch assigns charges; the chain as a whole is neutral.

## 6. GLYCAM06

Download `leaprc_GLYCAM_06j-1_2014-03-14.zip` from
<https://glycam.org/docs/forcefield/all-parameters/> and unpack it (the same
files ship with AmberTools). PolySacc reads `GLYCAM_06j.dat`,
`GLYCAM_06j-1.prep` and `leaprc.GLYCAM_06j-1`. Pass the directory to
`load_forcefield("glycam06", ...)` or set `POLYSACC_FF_GLYCAM06`.

How GLYCAM06 differs from CHARMM36:

- **Residue names carry the substitution pattern.** A glucose that is linked
  at O4 is `4GB`; linked at O4 and substituted at O6 it is `UGB`; unlinked it
  is `0GB`. PolySacc picks the residue of the family (`?GB`) whose atoms are
  exactly the atoms present. If the release has no residue for a pattern, the
  structure is refused.
- **The reducing-end hydroxyl group is its own residue**, `ROH`.
- **Added groups are residues of their own** (`SO3`, `MEX`, `ACX`), joined to
  the sugar by a bond. GLYCAM prescribes a small charge correction on the
  sugar for each: +0.031 on the linking oxygen for sulfate, -0.039 on the
  carbon for methyl, +0.008 on the carbon for acetyl. The values are those of
  the GLYCAM page "Adding chemical derivatives to GLYCAM residues"; they are
  recorded, with that source, in the modification files.
- **Carboxylate at C6 is the uronate residue** (`?ZB`).
- **Impropers** follow the AMBER program LEaP: every atom with three bonds
  gets one if the parameter file has an entry for its atom types.
- **1-4 scaling** is read per dihedral (`SCEE=1.0 SCNB=1.0` in the parameter
  file) and kept in the topology for the exporters.
- **Water and ions come from AmberTools.** The GLYCAM release contains neither. Pass the
  `dat/leap` directory of AmberTools as `water_directory` (or set
  `POLYSACC_FF_GLYCAM06_WATER`) to read TIP3P water and the ions that go with it; see
  `docs/EXPORT.md`, "Water and ions for GLYCAM06". Without it, a structure with water or
  counterions is refused.
- **Library files** (`*.lib`, `*.off`) are read for residues of one unit each: atom names,
  types, charges and bonds.

Your own parameters go in a `frcmod` file and, for new residues, a `prep`
file, passed as `extra_files`. In the modification file use
`{group: NAME, atoms: {...}, adjust: {atom: oxygen, charge: ..., source: "..."}}`
for a group that is a residue of its own, or `{residue: XX}` when the
modification turns the sugar into another residue family.
