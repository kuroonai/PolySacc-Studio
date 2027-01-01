# Developer guide

How to add a residue, a modification, a force field and an exporter. Read
`docs/ARCHITECTURE.md` first: section 3 gives the modules and which may
import which, section 4 the format of the definition files.

## Setting up

```
python -m venv .venv
.venv/Scripts/python -m pip install -e ".[dev,gui]"     # Windows
.venv/bin/python -m pip install -e ".[dev,gui]"         # macOS, Linux
```

Before a change is finished, all four must pass:

```
ruff format src tests tools
ruff check src tests tools
mypy
pytest
```

Tests that read force-field files are skipped unless `POLYSACC_FF_CHARMM36`,
`POLYSACC_FF_GLYCAM06` and `POLYSACC_FF_GLYCAM06_WATER` name the directories
(see `docs/FORCEFIELDS.md`). On a machine without a display set
`QT_QPA_PLATFORM=offscreen` for the window tests.

## Rules that the tests enforce

`tests/test_architecture.py` fails a change that breaks one of these.

- **Layers.** `core` imports nothing of the package; `defs` imports `core`;
  `build`, `chem`, `ff`, `export` and `validate` import `core` and `defs`;
  `io` imports `core`; `recipe` may import all of those; `cli` and `gui`
  import `recipe` only. Science belongs below `recipe`.
- **No polysaccharide in the code.** No Python file under `src/polysacc` may
  name a particular sugar, polymer, residue or linkage. What is particular to
  one polysaccharide goes into a definition file.

And the rules of the project that no test can check:

- Never invent a parameter, charge or atom type. A number in a data file
  names the file or paper it was taken from.
- Parameters of two force-field families are never mixed in one topology.
- No new runtime dependency without the owner's approval.
- Nothing is copied from the reference codes; see `docs/LICENSE_REVIEW.md`
  for what each licence allows.

## Adding a residue

Definitions are YAML files, read into the pydantic models of
`src/polysacc/defs/models.py` (`ResidueDef`, `LinkageDef`, `CrystalDef`,
`ModificationDef`, `ForceFieldDef`). A file that does not fit its model is
refused with the name of the field.

1. **A monosaccharide that the CHARMM36 carbohydrate topology contains.**
   Add a line to `RESIDUES` in `tools/make_carbohydrate_data.py` (CHARMM
   name, PDB name, GLYCAM code) and run the tool. It writes
   `src/polysacc/data/residues/<id>.yaml`. Do not edit the written file;
   change the tool.
2. **Any other residue.** Write the file by hand, following an existing one
   and `docs/ARCHITECTURE.md` section 4. It needs the atoms with elements and
   coordinates, the bonds, the sites (hydroxyl positions), the names of the
   residue in each force field (`forcefields:`), and its `source`.
3. **Use it without touching the package.** A recipe lists extra definition
   directories under `definitions:`; in Python,
   `Registry.default()` then `registry.add_directory(path)`.
   `tests/test_second_residue.py` shows a residue added in this way.
4. **Test.** Build a chain with it, assign each force field that should
   cover it, and check the net charge. Add the row to
   `reference/PARAMETER_COVERAGE.md`.

A linkage is the same: `l1n_*` files come from the tool; others are written
by hand. A linkage takes part in the automatic choice when its
`donor.orientation` and `acceptor.orientation` are set (`docs/BUILDER.md`).

## Adding a named cross-section of a crystal

A cross-section is an entry under `sections:` of a crystal definition: an
`id`, a `name`, either the pairs of faces with their layers (`faces`) or the
number of chains in each sheet (`sheets`: `hkl`, `chains`, optionally
`shift`), the number of `chains` it holds, a `layout` in words and its
`sources`. For the cellulose crystals
the entry goes into `tools/make_cellulose_data.py` (`IBETA_SECTIONS`), not
into the generated file. Add it with a published figure, table or statement that
the build has been checked against, or say in the source that it was laid
out here (one entry is); never take one from the code or data of another
program (a test looks for that); a test builds every section and compares
its number of chains (`tests/test_sizes_sections.py`). Recipes name it with
`section:`; `recipe/explicit.py` writes it out as faces or sheets before the build,
together with sizes in angstrom and bundles, so the builders themselves
take counts only.

## Adding a named polysaccharide

A file in `src/polysacc/data/polysaccharides/` (or in a directory given with
`--definitions`), `kind: polysaccharide`: the backbone units with their
shares, a default length, the side chains and at least one source for the
numbers. No code changes. The keys, an example and the rule for sources
(only numbers read in the cited work; say in `note` what the model leaves
out) are in `docs/POLYMERS.md`, "Adding a definition". `tests/test_polymer.py`
builds every shipped definition and checks that it gets a complete topology.

## Adding a modification

The files under `src/polysacc/data/modifications/` are written by hand.
`acetyl.yaml` is a short example, `sulfate.yaml` a charged one.

1. `id`, `name`, `net_charge`, and `removes` (what the group replaces at the
   site).
2. `atoms`: each new atom with its name, element, and its position by
   distance, angle and torsion from three atoms already there. Give the
   source of the geometry in `geometry_source`. `{p}` in a name stands for
   the position (2, 3, 6), so that names agree with the force-field patches.
3. `forcefields`: for each force field and each site, the patch (CHARMM) or
   the unit and the atom-name map with the documented charge adjustment
   (GLYCAM). **A site that is not listed has no parameters there, and the
   export refuses it.** That is the intended result when no published
   parameters exist; do not fill the gap with similar ones.
4. Tests in `tests/test_functionalize.py` (placement, no clashes, charge) and
   `tests/test_forcefield.py` (assignment complete, net charge whole).
5. For a group of the user's own with their own parameters, see
   `docs/FORCEFIELDS.md` section 4; such files are marked `USER-SUPPLIED` in
   every report.

## Adding a force field

A force field is a definition file plus a reader for its file format.

1. **Check the licence first** and record it in `reference/INVENTORY.md`.
   The files are never put into the package: the user gives a directory.
2. **A new release or variant in a format that is already read** (CHARMM
   `.rtf/.prm/.str`; AMBER `.dat/.prep/.lib/frcmod`). Write
   `src/polysacc/data/forcefields/<id>.yaml`: `family` (`charmm` or
   `amber`), `release`, `source`, `citations`, the `files` with their SHA-1,
   and the `water_models` (exactly one with status `standard`). Then add the
   names under `forcefields:` in each residue, linkage and modification that
   it covers.
3. **A new family** (for example GROMOS) needs more: a reader in
   `src/polysacc/ff/`, a typing class next to `_Typing` and `_UnitTyping` in
   `ff/assign.py`, the value in `ForceFieldDef.family`, the families each
   engine takes in `ENGINES` (`recipe/run.py`), and the usual cut-off in
   `export/common.py`. Propose the plan before starting.
4. **Done when** every cell of `reference/PARAMETER_COVERAGE.md` marked as
   supported assigns with no missing term, and an unsupported one fails with
   a report that names the atoms.

## Adding an exporter

1. Write `src/polysacc/export/<engine>.py` with a function
   `write_<engine>(system, topology, directory, name, *, allow_incomplete,
   cutoff)` that returns the files written, as the existing four do. Call
   `check` from `export/common.py` first; use `molecule_blocks`, `pairs_14`,
   `find_waters` and `with_reduced_box` from there. Export the function from
   `export/__init__.py`.
2. Say in the writer what the engine cannot do and refuse it (as the AMBER
   writer refuses bonds across the box), not write a file that runs wrongly.
3. Register it: `ENGINES` and `_export` in `recipe/run.py`; for running the
   starter minimization, the plan in `PLANS` and the program names in
   `recipe/engines.py`; the engine check box of the window reads the list
   from `recipe`.
4. Validate as `docs/EXPORT.md` describes: the three reference systems
   (plain crystal, functionalized crystal, chain in water) minimize without
   error in the engine, and single-point energies agree with another engine
   for the same force field (`tools/engine_energies/`). Record the engine
   version and the date.
5. Document the files and commands in `docs/EXPORT.md`, `docs/CLI.md` and
   the manual.

## Generated and hand-written data

| Files | Made by |
|---|---|
| crystal and cellulose residue files | `tools/make_cellulose_data.py`, from the CIF files in `reference/structures/` |
| other residues, `l1n_*` linkages | `tools/make_carbohydrate_data.py`, from the CHARMM36 topology file (`--toppar DIR --output DIR` to make them elsewhere from another copy) |
| modifications, ions, solvents, force fields, named polysaccharides | by hand; every number cites its source |

Installers and releases: `packaging/README.md`.

Other tools: `tools/profile_builds.py` (timings of `docs/PERFORMANCE.md`),
`tools/check_reference_overlap.py` (compares the source with the reference
codes, for `docs/LICENSE_REVIEW.md`).
