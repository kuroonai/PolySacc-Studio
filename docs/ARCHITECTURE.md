# PolySacc Studio architecture

Status: **proposed, awaiting approval** (end of Phase 1). No builder code
exists yet. Evidence for the choices below is in `reference/FEATURES.md` and
`reference/PARAMETER_COVERAGE.md`.

## Summary of choices

| Area | Choice |
|---|---|
| Language | Python 3.11+ |
| Runtime dependencies | NumPy, SciPy, PyYAML, pydantic |
| GUI framework | PySide6 (Qt 6) with a VTK 3D view through PyVista |
| Definition format | YAML files validated against a schema, one object per file |
| Molecule representation | Our own array-based `System` (atoms, residues, chains, bonds with periodic image, triclinic box) |
| Force fields | Imported from the original files into validated data; fetched and checksum-verified at install time, not bundled |
| Coordinate formats | PDB, mmCIF, GRO, XYZ; engine formats in Phase 5 |
| Tests | pytest, layered from unit tests to MD-engine smoke tests |
| License | MIT, with no GPL code and no GPL-derived data |

## 1. Language and dependencies

**Choice: Python 3.11+.**

| Option | For | Against |
|---|---|---|
| Python | The four usable reference tools are Python. The checking tools we need as independent references (ParmEd, MDAnalysis, AmberTools) are Python. Runs unchanged on all three systems. Fast to write and to test. | Slow loops. Mitigated by doing all heavy work on arrays. |
| C++ or Rust core with Python bindings | Fastest. | A build toolchain on three systems before any science exists. Slower to change while the data model is still settling. |
| Julia | Fast and expressive. | Small user base in this field; weaker GUI and packaging story. |

The largest target (a fibril bundle of a few million atoms) is array work:
lattice replication, neighbour search, clash checks. NumPy and SciPy's
k-d tree handle that. If Phase 9 profiling finds a real bottleneck, that one
routine moves to a compiled extension or the GPU behind the same function.

**Runtime dependencies, kept to four:**

| Package | Used for | Alternative considered |
|---|---|---|
| NumPy | Coordinates, cell maths, all atom arrays | none |
| SciPy | Neighbour search (k-d tree with periodic images handled by us), rotations | Own cell-list code: more work, no gain until profiled |
| PyYAML | Reading definition and recipe files | TOML from the standard library: see section 4 |
| pydantic | Validating every definition and recipe, with precise error messages | Hand-written checks: fewer dependencies, much more code, worse messages |

Development-only tools: pytest, hypothesis, ruff, mypy, and gemmi (to convert
CIF files into our crystal definitions once, with the result reviewed and
committed). ParmEd is used in tests only, as an independent reader of the
files we write.

Not used at runtime: RDKit, OpenMM, MDAnalysis, pymatgen, AmberTools. Each is
large, and none models what we need (see section 5).

## 2. GUI framework

**Choice: PySide6 with a VTK view (PyVista).** Decision is not binding until
Phase 8; the core is designed so that the choice does not matter before then.

| Option | For | Against |
|---|---|---|
| PySide6 + VTK | LGPL. One language, one process. VTK renders several hundred thousand atoms and supports picking atoms, residues, and faces, which Phase 8 needs. Installers exist for all three systems. | Large download (about 200 MB installed). Plainer look unless styled. |
| Local web app (Python server + browser viewer such as Mol*) | Modern look; viewer is mature. | Two languages, a server process, and browser differences. Picking a crystal face and sending it back to Python is extra plumbing. |
| Tkinter | In the standard library. | No usable 3D view. |
| Jupyter widgets | Quick to build. | Not a standalone application; fails the "new user without the CLI" goal. |

## 3. Module layout

```
src/polysacc/
  core/        System, tables, bond graph, box, selections, units
  defs/        schema models and loader for residues, linkages, crystals,
               modifications, force-field mappings
  data/        the YAML definition files that ship with the tool
  build/       chain builder, crystal builder, face cutting, cross-sections
  chem/        functionalization: site query, selection, placement,
               counterions, build report
  ff/          force-field importers, patch application, typing,
               missing-parameter detection, charge checks
  io/          PDB, mmCIF, GRO, XYZ readers and writers
  export/      gromacs, charmm, amber, lammps
  validate/    geometry checks, published reference values, engine runners
  recipe/      the recipe file model and the function that runs one; the
               figure file model and what a figure selects and colours
  draw/        figures: pages of flat shapes (SVG, PDF, EPS), the 3D painter,
               image files (added with the figures, after version 0.4.2)
  cli/         argument parsing only
  gui/         widgets and 3D view only
tests/
docs/
```

Rules that keep the layers honest:

- `core` imports nothing from the other packages.
- `build`, `chem`, `ff`, `export` depend on `core` and `defs`, not on each
  other's internals.
- `cli` and `gui` call one entry point, `recipe.run(recipe)`, plus read-only
  queries for preview. They contain no science. A test fails the build if
  either imports NumPy-level science modules directly.
- `draw` depends on `core` and `recipe` only. It needs Pillow, and PyVista for
  everything painted in 3D; both come with the optional install. `cli` and
  `gui` call it for pictures (`polysacc figure`, the tab Figure), and it holds
  no science: what is selected, measured and coloured is decided in `core`
  and `recipe`.
- The GUI saves a recipe file and the CLI runs that same file. This is how
  "anything the GUI can do, the CLI can do" is enforced, and how identical
  output is tested.
- No cellulose-specific name appears in code. A test scans the source for
  residue names to keep it that way.

## 4. Data format for definitions

**Choice: YAML, one object per file, validated on load.**

| Option | For | Against |
|---|---|---|
| YAML | Readable for chemists, supports comments (needed for citations and notes), handles nested lists of atoms and bonds cleanly. | Loose typing (`NO` read as false, and similar). Removed by schema validation and by quoting names. |
| TOML | Strict types, in the standard library. | Awkward for lists of records such as atoms and bonds. |
| JSON | Strict, universal. | No comments; hard to hand-edit. CelluloseForge uses it and its files are hard to read. |
| Python modules | Most flexible. | Definitions become code; users cannot add a residue without programming, and loading runs arbitrary code. |

Every file has a `source` block with a DOI or URL. The loader rejects a
definition without one.

Illustrative shapes (field names are the proposal; no numeric values are
shown because none may be invented):

```yaml
# data/residues/bDGlcp.yaml
kind: residue
id: bDGlcp
name: beta-D-glucopyranose
source: {doi: "10.1021/ja0257319", note: "atom naming follows CHARMM36 BGLC"}
atoms:        # name, element
  - [C1, C]
  - [O5, O]
  # ...
bonds: [[C1, O5], [C1, C2]]   # ...
ring: [C1, C2, C3, C4, C5, O5]
sites:        # named places chemistry can happen
  O2: {oxygen: O2, hydrogen: HO2, carbon: C2}
  O3: {oxygen: O3, hydrogen: HO3, carbon: C3}
  O6: {oxygen: O6, hydrogen: HO6, carbon: C6}
  reducing_end: {carbon: C1, oxygen: O1, hydrogen: HO1}
  non_reducing_end: {oxygen: O4, hydrogen: HO4}
```

```yaml
# data/linkages/b14.yaml
kind: linkage
id: b14
donor: {site_carbon: C1, removes: [O1, HO1]}
acceptor: {site_oxygen: O4, removes: [HO4]}
torsions: {phi: [O5, C1, O4, C4], psi: [C1, O4, C4, C5]}
```

```yaml
# data/crystals/cellulose_Ibeta.yaml
kind: crystal
id: cellulose_Ibeta
source: {doi: "10.1021/ja0257319", cod: 4114994, license: CC0}
cell: {a: ..., b: ..., c: ..., alpha: ..., beta: ..., gamma: ...}   # from the CIF
chain_axis: c
symmetry: ["x,y,z", "-x,-y,z+1/2"]
asymmetric_unit: [...]          # fractional coordinates from the CIF
residue: bDGlcp
linkage: b14
reference_values: {density: {value: ..., doi: ...}}
```

```yaml
# data/modifications/sulfate.yaml  (format as implemented in Phase 3)
kind: modification
id: sulfate
removes: [hydrogen]            # of the hydroxyl site; also: oxygen, carbon_hydrogens
net_charge: -1
geometry_source: {...}         # where the internal coordinates come from
atoms:                         # each placed from three reference atoms
  - {name: "S{p}", element: S, refs: [oxygen, carbon, anchor],
     distance: 1.632, angle: 116.093, torsion: {rotor: 0}}
  - ...
```

`{p}` is the position of the site (`6` at O6). A torsion either is fixed or
follows one of two rotors that the placement scans. The force-field entries
(for example `charmm36: {O6: {patch: 6TSUF}}`) are added to these files in
Phase 4.

A modification with no entry for the chosen force field cannot be exported.
That is the mechanism behind "fail with a clear report instead of a wrong
topology".

**Force fields as data.** Phase 4 requires each force field to be represented
as data with citations. The proposal: an importer per family reads the
original files (CHARMM RTF/PRM/STR, AMBER prep/dat/frcmod, GROMOS mtb/ifp) and
produces one validated, versioned data set (types, charges, bonded and
non-bonded terms, residues, patches) with the file name, release, checksum,
and citations recorded. Assignment and export read only that data set.

| Option | For | Against |
|---|---|---|
| Import original files into our data model | Parameters are never retyped by hand; a new release is re-imported and diffed; one code path for all families. | We must write and test three parsers. |
| Hand-written YAML force fields | Simple to read. | Thousands of retyped numbers; certain to contain errors. Rejected. |
| Call each engine's own builder (pdb2gmx, tleap, psfgen) | No parsers. | pdb2gmx cannot apply CHARMM patches at arbitrary sites; tleap needs a full AmberTools install; no Windows support for some; missing-parameter reporting is out of our hands. |

User-supplied parameters use the same data model: a user file in the native
format of the family, imported the same way and marked "user-supplied" in the
build report.

## 5. Internal molecule representation

**Choice: our own `System`, stored as arrays, with an editing layer.**

```
System
  atoms      arrays, length N:
               name, element, xyz (float64, Å), residue_index,
               charge, type            (empty until force-field assignment)
               tags                    (surface, face id, added-by-modification)
  residues   arrays, length R:
               definition id, chain_index, sequence number,
               modifications           (site -> modification id)
  chains     arrays, length C:
               id, direction, periodic flag
  bonds      array, length B: (i, j, order, image[3])
               image = which periodic copy of j is bonded; (0,0,0) for
               ordinary bonds, non-zero for a chain bonded to itself
               across the box
  box        3x3 matrix (general triclinic) and periodic flags per axis
  provenance citations, definitions used, seed, tool version
```

Points that the surveyed tools got wrong or left out, and that this covers:

- **Bonds carry a periodic image.** Infinite chains are then ordinary data,
  not a special case, and every exporter can write the bond across the box.
- **Residues record their modifications.** Cellulose Modeler writes every
  modified residue as `BGLC`; downstream tools then have to guess.
- **Triclinic box from the start.** Cellulose Iα is triclinic.
- **Types and charges are separate, optional columns.** The same structure can
  be typed for CHARMM36 or GLYCAM06 without rebuilding it.
- **Edits go through an `Editor`** that adds and removes atoms and bonds, then
  compacts the arrays and re-checks that every residue still matches its
  definition plus its recorded modifications.

| Option | For | Against |
|---|---|---|
| Own array-based model | Exactly the fields we need; fast; no heavy dependency; deterministic ordering under our control. | We write it and its tests. |
| Python object per atom | Simplest to read. | Too slow and memory-hungry at millions of atoms. |
| ParmEd `Structure` | Already holds topology and parameters; reads and writes many formats. | Object-per-atom; no periodic image on bonds; editing large structures is slow; we would inherit its format quirks. |
| MDAnalysis or MDTraj | Fast arrays. | Built for reading trajectories; editing topology is awkward. |
| RDKit molecule | Strong chemistry. | No residues, no periodicity; not designed for million-atom crystals. |
| OpenMM `Topology` | Clean design. | Pulls in OpenMM; no periodic bond image. |

**Determinism.** Atom order is defined by the build (chain, residue, atom
order in the definition). Random choices use NumPy's `PCG64` generator with a
recorded seed. Coordinates are written with fixed formatting. These three
rules are what make "same seed, same structure" (Phase 3) and "identical
output on all three operating systems" (Phase 7) testable.

**Coordinate formats.** PDB (with CONECT and CRYST1), mmCIF (PDB cannot hold
more than 99,999 atoms without workarounds), GRO, and XYZ. Engine-native
coordinate files (CHARMM CRD, AMBER inpcrd, LAMMPS data) come with the
exporters in Phase 5.

## 6. Test strategy

Layers, from fastest to slowest. The first five run on every commit on
Windows, macOS, and Linux.

| Layer | What it checks | Example |
|---|---|---|
| Unit | One function | Cell matrix from a, b, c, α, β, γ; symmetry operation parsing |
| Definition | Every shipped YAML file loads, has a source, and is internally consistent | Bonds reference existing atoms; modification net charge is an integer |
| Property (hypothesis) | Rules that must hold for any input | Same seed gives identical output; achieved degree of substitution is within one site of the request; no atom closer than the clash threshold |
| Reference values | Built structures against published numbers, each with a DOI | Unit-cell dimensions and density of each cellulose allomorph; glycosidic torsions |
| Regression (golden files) | Output files do not change unintentionally | A small crystal's PDB and topology, compared byte for byte |
| Independent reader | Files we write load in a tool we did not write | ParmEd reads our GROMACS, AMBER, and CHARMM files and reports the same atom count, charge, and term counts |
| Reference topology | Our assignment against a trusted external topology | Unmodified cellulose chain against a `tleap` topology (GLYCAM) and a CHARMM-GUI topology (CHARMM36), stored as small fixtures |
| Engine smoke | The files actually run | Short minimization in GROMACS, CHARMM or NAMD, AMBER, LAMMPS. Skipped with a visible notice when the engine is not installed |
| Cross-engine | Same force field, same structure, same energy | Single-point energies agree within a stated tolerance (Phase 5) |

Two structural tests guard the architecture itself: the layering test and the
"no cellulose names in code" test from section 3. Phase 2's exit test (add a
second residue by writing a definition file only) is kept as a permanent test.

No MD engine is installed on the current development machine, so engine smoke
tests will first run in CI on Linux, where GROMACS, LAMMPS, and AmberTools
install freely. CHARMM itself needs a licence; NAMD or OpenMM reading CHARMM
files is the proposed stand-in unless you have CHARMM available.

## 7. Licensing consequences

- The repository is MIT. Cellulose-Builder and CelluloseForge are GPL-3:
  their methods are reimplemented from the publication, and neither their code
  nor their transcribed coordinate tables are copied.
- functionalizedCellulose has no licence: ideas only.
- Cellulose Modeler and Nanocraft are MIT and may be reused with attribution.
- Crystal data comes from COD (CC0) or is taken from the primary paper and
  cited.
- None of the three force fields states redistribution terms, so they are
  downloaded and checksum-verified at install time. This is reviewed again in
  Phase 10.

## 8. Decisions needed for approval

1. **Stack:** Python 3.11+, NumPy, SciPy, PyYAML, pydantic. Approve or change.
2. **GUI:** PySide6 with VTK. Can be deferred to Phase 8.
3. **Definition format:** YAML as sketched in section 4.
4. **Molecule representation:** own array-based `System` as in section 5.
5. **Force fields:** CHARMM36 first, GLYCAM06 second, GROMOS 56A6@CARBO as
   backbone-only later; imported from original files, not bundled.
6. **Groups with no published parameters** (carboxymethyl, hydroxyethyl,
   hydroxypropyl, quaternary ammonium, dialdehyde, grafts): unsupported by
   default, usable only through user-supplied parameter files, clearly marked
   in the report. Agree?
7. **First modifications in Phase 3:** sulfate half-ester and C6 carboxylate,
   then acetyl and methyl. Agree, or name others?
8. **Surface definition:** crystal face by Miller index, plus solvent exposure
   for shapes with no clean faces. Agree?
9. **Papers needed:** the primary papers for cellulose II and III_I (listed in
   `reference/INVENTORY.md`) so the transcribed coordinates can be verified.
   Without them, Phase 2 covers Iα and Iβ only.
10. **CHARMM engine check:** is a CHARMM licence available, or should NAMD or
    OpenMM stand in?
