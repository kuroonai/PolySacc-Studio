# PolySacc Studio

Polysaccharide structure and simulation-input builder. It builds polysaccharide
structures, chemically functionalizes them, and writes complete, ready-to-run
structure and parameter files for GROMACS, CHARMM, AMBER, and LAMMPS.

## Current phase

**Version 0.7.1 was tagged on 2027-01-01 (0.7.0 the same day; 0.6.0 on 2026-12-31; 0.5.0 and 0.5.1 on 2026-12-27; 0.4.2 on 2026-12-26; 0.3.1, 0.4.0 and 0.4.1 on 2026-12-23, 0.1.0 to 0.3.0 on 2026-12-21); Phase 9 is approved, Phase 10 is
open only for macOS** (see the end of this section). Phase 6
(additional polysaccharides) was resumed on 2026-12-17, after
Phase 8 (GUI) was approved that day for cellulose: `polysacc studio` with the
form in pages, menus and toolbar, the live display, the 3D view with picking,
settings for force-field files and simulation programs, and running the
starter minimization (`polysacc minimize`); PySide6 with VTK through PyVista
as the optional install `polysacc[gui]`. A user manual is in `docs/manual/`. Phase 7 (CLI: recipe files,
`polysacc build`, `functionalize`, `export`, `run`, `list`, batch sweeps) was
approved on 2026-12-17 for cellulose. In Phase 6 the general builder
is done (2026-12-17); further residues and crystal packings are the open work. Phase 5
(exporters for GROMACS, CHARMM/NAMD, AMBER and LAMMPS) was approved on
2026-12-17. Phase 1 was completed and its architecture
(`docs/ARCHITECTURE.md`) approved on 2026-12-16. Phase 2 was approved and
merged to `main` on 2026-12-16. Phase 3 (functionalization engine) was
approved on 2026-12-16. Cellulose II and III_I (a Phase 2 item that waited
for the primary papers) were added afterwards. Phase 4 (force-field
assignment: CHARMM36 and GLYCAM06j-1) was approved on 2026-12-17; GLYCAM ions
and TIP3P water are read from AmberTools 26 files (`water_directory`), added
in Phase 5.
On 2026-12-19 the user asked to start the later phases while Phase 6 stays
open (other polysaccharides are parked; the work is on cellulose): from
Phase 10 the tutorials (`docs/tutorials/`, now nineteen worked examples; at first eight with
recipes; a ninth, a coiled chain, was added on 2026-12-19 with the random-coil
option for chains, `structure.coil`), from Phase 9 the first profiling (`docs/PERFORMANCE.md`,
`tools/profile_builds.py`), and later that day the license review
(`docs/LICENSE_REVIEW.md`, with open points for the owner), `CITATION.cff`,
`CHANGELOG.md`, the developer guide (`docs/DEVELOPER.md`) and the manual
chapter on installing and linking the simulation programs, and the installer
build (`packaging/`: PyInstaller one-directory bundle, Inno Setup on Windows,
`.dmg` on macOS, `.tar.gz` on Linux; `.github/workflows/release.yml` attaches
them to a GitHub release on a tag `v*`, and builds a trial on a push to a
branch named `installers`; installers are never committed). The Windows
installer (Inno Setup) and the Linux AppImage (in WSL) were built and run on
2026-12-19; the macOS build runs only in the workflow and its result has not
been seen; the first versioned release is open. Neither phase is complete or approved.
Also on 2026-12-19: the five publisher PDFs were purged from the git history
on the user's instruction (see `docs/LICENSE_REVIEW.md`, open point 2); the
CHARMM36-derived definitions stay in the repository by the user's decision,
who will ask for permission before a general release (do not make a general
release before that is recorded); Phase 9 was taken as far as the profile
justifies (`docs/PERFORMANCE.md`: no stage dominates, no GPU path).
On 2026-12-19 the user also closed Phase 6 as it stands (general builder done,
other polysaccharides deferred) and had `phase-6-builder` merged to `main`.
On 2026-12-21 the user approved Phase 9 as CPU only; decided that no
permission is needed for the CHARMM36-derived definitions (this lifts the
release block of 2026-12-19) and that the old PDFs behind GitHub's
pull-request references stay; and asked for the first release. Version 0.1.0
was tagged that day after the clean-system runs (`CHANGELOG.md`, "Checked
before the release"; `packaging/install_test.sh`; the Linux bundle needs
glibc 2.38 or newer and must be built with the Qt display libraries present).
Open in Phase 10: the macOS disk image has not been tried by a person;
installers are unsigned (`packaging/README.md`, "Signing"). The repository is
public (since 2026-12-23; it was private before). `gh` is not installed
here; the results of the workflows can be read through the public API of
GitHub. From the version after 0.4.1 the release workflow publishes the
release itself once the tutorials have passed with the installed program;
the drafts up to 0.4.1 are published by the user.
Next work, by the user's instruction of 2026-12-21: the builder gaps listed
in `docs/BUILDER.md` under "Not yet done" (chains of other polysaccharides
from a sequence). Crystals and surfaces stay cellulose-only. GROMOS
56A6_CARBO stays unsupported.
Version 0.2.0 was tagged on 2026-12-21 at the user's request: seven more
residues (L-fucose, L-rhamnose, N-acetylgalactosamine, alpha-L-iduronate), the
torsion search for sequences whose starting torsions overlap
(`structure.torsion_search`, `--torsion-search`), and corrected templates of
alpha-GlcNAc and the uronates (`tools/make_carbohydrate_data.py`:
`PLACEHOLDERS_FROM`, `CARBOXYLATE_CARBON`). The package is not on PyPI; the
user wants it there and uploads it with their own account
(`packaging/README.md`, "The Python package on PyPI"). The paper is outside
the repository, in `D:\OneDrive\BACKUP\ACADEMICS\papers\Polysacc-studio-paper`.
Version 0.3.0 was tagged on 2026-12-21 at the user's request:
the methyl glycoside ending `-OME`; the polymer generator (`docs/POLYMERS.md`:
recipe type `polymer`, `polysacc build polymer`, a third structure type in
the window, named polysaccharides in `data/polysaccharides/`, written by
hand with sources); glucosamine (CHARMM36 only; CHARMM36 now also reads
`par_all36_cgenff.prm`); L-arabinofuranose with linkages from a furanose;
tutorials 10 to 12. Open builder gaps are in `docs/BUILDER.md`, "Not yet
done". Version 0.3.1 (2026-12-23) is a correction release: the Windows
uninstaller clears the search path, and the page names stay above a large
3D view.
After 0.3.1, by the user's instruction of 2026-12-23 (design approved that
day, `docs/design/SYSTEM_COMPOSER.md`): systems of several components in one
box (`docs/COMPOSER.md`: recipe key `components`, pinned or placed at random
after the model of Packmol, `box`, `placement`, `solvate.within`, `ions`;
page 5 of the window with placement by dragging; tutorials 13 and 14), and a
website built from `website/` by `.github/workflows/pages.yml` (the
repository is public since 2026-12-23; switching GitHub Pages on is the
user's step). Released as version 0.4.0 on 2026-12-23 at the user's request;
the clean-system runs passed that day (`CHANGELOG.md`). Version 0.4.1 (same day, at
the user's request) changes the window only: structure or system is chosen on page 1
and the page System comes second. Version 0.4.2 (2026-12-26, at the user's
request): the tab Layout (components as rectangles that are dragged), names for
components, the faults found by an audit of the window by three testers, and
`validation/` (the engine runs behind the paper: scripts and result tables in
the repository, the full run directories only on this machine, git-ignored).
The first two release runs of 0.4.2 found no macOS runner on GitHub and published
nothing; the tag was moved a third time with, at the user's request: undo and
redo in the window, menus on a right click in the other lists, a build that is no
longer wanted is stopped (`core/cancel.py`), and a release workflow that publishes with
Linux and Windows when macOS has no runner (the macOS image is added by running the
failed jobs again).
After 0.4.2 (2026-12-26, not yet released; `CHANGELOG.md`, "Unreleased"): the box of a
system is fitted to its pinned components (`box.padding`) and the components lie
inside it; each molecule is checked against its own periodic image; starter inputs
for equilibration also for LAMMPS, CHARMM and NAMD; unique CHARMM segment names in
systems of several components (a fault found by the fourth validation system, two
slabs with chains, water and ions). By the user's instruction of
2026-12-26, visualization, all six steps of `docs/design/VISUALIZATION.md`, built on
2026-12-27 (`docs/FIGURES.md`: figure files, `polysacc figure`, the tab Figure, images
as PNG, JPEG, TIFF, PDF, SVG and EPS, a turning movie, 3D model files; the new package
`polysacc.draw`; tutorial 15; no trajectories; drawing needs `polysacc[gui]`, which now
includes Pillow; the tests that draw run only where those packages are, not in CI).
Released as version 0.5.0 on 2026-12-27 by the same instruction, with the manual
(chapter on figures, new first page from `docs/manual/figures/cover.yaml`) and the
website (page Features) brought up to it. Version 0.5.1 (same day, at the
user's request, because the open window of 0.5.0 had no icon on Windows and
Linux): the four faults left from the audit of the figures, every key of the
figure file and every option in the manual, a picture and the output in each of
tutorials 1 to 14 (`docs/tutorials/figures/NN_*.yaml`), and the icon in the window,
on the website, in the manual and in the Windows installer (`packaging/make_icon.py`).
Version 0.6.0 (2026-12-31, at the user's request), by the user's
instruction of 2026-12-31 after Nanopolysaccharide Builder was read for the paper
(`reference/FEATURES.md`): sizes in angstrom (`thickness`, `span`, `length`), named
cross-sections of a crystal (`section`; `sections:` in the crystal definition, each
with its source), and bundles of crystals (`bundle` on a component). All three are
short forms that `recipe/explicit.py` writes out into counts, pairs of faces and
pinned components before anything is built; tutorial 16 (a bundle of fibrils).
Version 0.7.0 (2027-01-01, at the user's request): lengths in angstrom or nanometres
(`recipe/units.py`: a length of a recipe or of the command line may carry its unit; the
window shows and takes the unit of the setting `length_unit`, `gui/units.py`; everything
inside stays in angstrom); window controls for the short forms (a size beside every
count on the page Structure, "Bundle..." on the page System); cross-sections sheet by
sheet (`sheets`: the number of chains in each sheet, `build.Sheets`, for any crystal);
ready-made cross-sections `fibril_18_hexagonal`, `fibril_18_34443` (numbers of chains per
layer from the abstract of Kubicki et al. 2018) and `fibril_24_hexagonal` (laid out
here, and says so). By the user's wish of 2027-01-01 nothing is taken from
Nanopolysaccharide Builder or any other program: no layouts, data or code (a test looks
at the sources of the sections). Crystals of chitin (`chitin_alpha`, `chitin_alpha_O6B`,
`chitin_beta`; `tools/make_chitin_data.py` from the deposited structures in
`reference/structures/chitin/`, which the user downloaded; this reverses "crystals stay
cellulose-only" for chitin). Projects in the window (File > Save project; the window
opens the last project at start, setting `reopen_last`). Tutorials 17 (chitin), 18
(18-chain fibril) and 19 (most of the program in one project). Version 0.7.1 (same day, at the user's request) corrects one command in the page of
tutorial 18, which the release run of 0.7.0 found after 0.7.0 was on PyPI; before a tag,
run `packaging/install_test.sh` locally. The protonated carboxyl
of Nanopolysaccharide Builder is not offered (`reference/FEATURES.md`: it is the
alchemical residue BGLCA0).
Update this section whenever a phase is approved and completed.

Approved stack: Python 3.11+, NumPy, SciPy, PyYAML, pydantic. Development
environment: `.venv/` in the repo root (see `README.md`).

## Priorities

These two outrank everything else, in every phase:

1. **Functionalization.** Site-selective and statistical substitution (degree
   of substitution, surface-only vs. bulk, per-face, per-hydroxyl position such
   as O2/O3/O6), reducing-end modification, grafting, and charged groups with
   counterions.
2. **Correct simulation inputs.** Every build produces matched coordinate and
   topology/parameter files that run without manual editing. Charges must sum
   correctly, and every atom type must exist in the chosen force field.

## Scope

- Cellulose and cellulose nanocrystals (CNC) are the first and best-supported
  case, but the design is general.
- Residues, linkages, crystal packings, and modifications are data-driven
  definitions. Never hard-code cellulose-specific logic into the core.
- Other targets: chitin/chitosan, hemicelluloses (xylan, mannan, xyloglucan),
  amylose/amylopectin, alginate, pectin, hyaluronan, and user-defined
  polysaccharides.
- Force fields: those designed for carbohydrates (e.g. CHARMM36 carbohydrates,
  GLYCAM06, GROMOS 56A_carbo). The supported list is confirmed in
  `reference/PARAMETER_COVERAGE.md`.

## Architecture rules

- One core library. The CLI and GUI are thin layers on top of it and contain no
  science logic.
- Anything the GUI can do must also be possible from the CLI.
- GPU acceleration is optional. The CPU path always works and is the reference
  implementation. Add GPU code only where profiling shows a real bottleneck.
- Must run on Windows, macOS, and Linux. No OS-specific paths or shell calls
  in the core.
- Language and dependencies are fixed by the approved `docs/ARCHITECTURE.md`.
  Do not add a runtime dependency without approval. The GUI framework choice
  (PySide6 with VTK) is proposed there and confirmed at the start of Phase 8.

## Naming

- Product name: PolySacc Studio
- Package and CLI command: `polysacc`
- Subcommands: `polysacc build`, `polysacc functionalize`, `polysacc export`
- GUI launcher: `polysacc studio`

## Repository layout

```
reference/
  sources.txt              list of existing codes and papers to build on
  INVENTORY.md             one row per collected item
  FEATURES.md              comparison of existing tools
  PARAMETER_COVERAGE.md    (polysaccharide or functional group) x (force field)
  code/<project>/          third-party source, unmodified
  papers/<project>/
  docs/<project>/
  forcefields/<name>/
  structures/<polysaccharide>/
```

Added in Phase 2 (module rules are in `docs/ARCHITECTURE.md`, section 3):

```
src/polysacc/   the library: core, defs, data, build, chem, ff, export, io, validate,
                recipe (recipe files and `run`; figure files), draw (figures: pages,
                vector files, the 3D painter), cli (argument parsing only),
                gui (widgets only; optional install)
tests/          pytest suite; run with .venv, see README.md
tools/          development scripts (regenerate data files; engine comparison; profiling)
validation/     engine runs behind the paper: run_all.sh, extract.py, plot.py, results/
                (systems/ and runs/ are git-ignored)
docs/           ARCHITECTURE.md, FORCEFIELDS.md, EXPORT.md, BUILDER.md, POLYMERS.md, COMPOSER.md, FIGURES.md, CLI.md, GUI.md,
                PERFORMANCE.md, DEVELOPER.md, LICENSE_REVIEW.md, manual/,
                tutorials/ (pages, recipes/, figures/, files/)
CITATION.cff, CHANGELOG.md
packaging/      installer build: build_installer.py, polysacc.spec, windows/polysacc.iss
pyproject.toml, requirements*.txt, .github/workflows/ci.yml, release.yml
```

The residue, linkage and crystal files under `src/polysacc/data/` are
generated: the cellulose ones by `tools/make_cellulose_data.py` from the CIF
files in `reference/structures/cellulose/`, the chitin crystals by
`tools/make_chitin_data.py` from `reference/structures/chitin/`, the other monosaccharides and the
`l1n_*` linkages by `tools/make_carbohydrate_data.py` from the CHARMM36
topology file; change the tool, not the files.
The files under `data/modifications/`, `data/ions/`, `data/solvents/` and
`data/polysaccharides/` are written by hand;
every number in them cites the file it was taken from. Before
finishing any change run `ruff format`, `ruff check`, `mypy`, and `pytest`.

## Rules for reference material

- Read `reference/sources.txt` and check what is already in the repo before
  downloading anything. Do not re-download or overwrite existing files.
- Clone code with git where possible and record the commit hash.
- Never modify code under `reference/code/`.
- If a paper is paywalled or a download fails, do not work around it. Record
  the DOI or URL under "Needs manual download" in `INVENTORY.md` and move on.
- Record the license of every code and force field. Flag anything GPL or
  non-commercial; it decides whether we reuse the code or only reimplement the
  method.
- Do not commit large binaries or PDFs. Keep them in `.gitignore`; the
  inventory is the record.
- Every row in `INVENTORY.md` has: project, type, URL, license, local path,
  status (downloaded / already present / failed).

## Rules for science and parameters

- Never invent or guess force-field parameters, charges, or atom types. If a
  parameter is missing, stop and report it.
- Every parameter set, crystal structure, and unit cell used in the code cites
  its source (DOI) in the data file or next to it.
- Do not mix parameters from different force-field families in one topology.
- Validate each exporter by running a short energy minimization in the target
  MD engine, when that engine is available.
- Test built structures against published reference values (unit-cell
  dimensions, densities, key torsions).

## Working style

- Stop at the end of each phase and wait for approval before starting the next.
- Propose a plan before large changes; keep changes small and reviewable.
- When something is ambiguous scientifically, ask rather than assume.
- Add tests alongside new functionality.

## Roadmap

Each phase ends with its "Done when" list met and a stop for approval. Work on
one phase at a time; do not start work from a later phase early.

### Phase 1: Reference collection and architecture proposal

- Collect code, docs, papers, force fields, and crystal structures per the
  rules above.
- Write `reference/INVENTORY.md`, `reference/FEATURES.md`, and
  `reference/PARAMETER_COVERAGE.md`.
- Write `docs/ARCHITECTURE.md` proposing: language and dependencies, GUI
  framework, module layout, the data format for residue/linkage/modification
  definitions, the internal molecule representation, and the test strategy.
  Give the trade-offs for each choice.

Done when: all four documents exist, every source in `sources.txt` has an
inventory row, and the architecture is approved.

### Phase 2: Core library and cellulose builder

- Set up the project skeleton, test runner, linting, and CI on Windows, macOS,
  and Linux.
- Implement the internal molecule representation (atoms, residues, bonds,
  connectivity, periodic box).
- Implement the data-driven definitions for residues and glycosidic linkages,
  and a loader that validates them.
- Build single chains of any length from a residue sequence and linkage list.
- Build cellulose crystals from unit-cell data: the allomorphs covered by the
  collected structures, chosen crystal faces, cross-section shapes, finite
  crystals, and periodic (infinite-chain) models.
- Read and write basic coordinate formats (PDB, and others chosen in the
  architecture).

Done when: built cellulose crystals reproduce published unit-cell dimensions
and densities in tests, and a second, non-cellulose residue can be added by
writing a definition file only, with no core code changes.

### Phase 3: Functionalization engine

- Define modifications as data: the group, its attachment atom, the atoms it
  replaces, and its net charge.
- Site selection: by residue, by hydroxyl position (O2/O3/O6), by crystal face,
  surface-only vs. bulk, reducing or non-reducing end.
- Substitution patterns: exact site lists, target degree of substitution,
  random with a seed, blockwise, and uniform.
- Mixed modifications on one structure, with rules to prevent clashes and
  double substitution.
- Counterion placement for charged groups, and total-charge reporting.
- A report for every build listing which sites were modified and the achieved
  degree of substitution.

Done when: the same seed always gives the same structure, achieved degree of
substitution matches the request within the limit set by the number of sites,
and modified structures have no steric clashes above a set threshold.

### Phase 4: Force-field assignment

- Represent each supported force field as data: atom types, charges, bonded
  and non-bonded parameters, and residue/patch definitions, each with its
  source citation.
- Assign atom types and charges to built and functionalized structures.
- Detect every missing parameter and report it with the exact atoms involved.
  Refuse to export an incomplete topology unless the user explicitly overrides.
- Check net charge per residue and for the whole system.
- Provide a documented way for users to add their own parameters for groups
  that have no published values.

Done when: for every supported cell of `PARAMETER_COVERAGE.md`, assignment
completes with no missing terms, and for unsupported cells the tool fails with
a clear report instead of a wrong topology.

### Phase 5: Exporters

- Write structure and topology/parameter files for GROMACS, CHARMM, AMBER, and
  LAMMPS in each engine's native formats.
- Handle periodic boundary conditions and bonds across the box for infinite
  chains.
- Optional solvation and ion addition, or clear hand-off instructions to each
  engine's own tools.
- Generate starter input files for minimization and equilibration per engine.

Done when: for each engine, a reference set of systems (plain cellulose
crystal, functionalized crystal, single chain in water) loads and completes a
short energy minimization without errors, and single-point energies agree
across engines for the same force field within a stated tolerance.

### Phase 6: Additional polysaccharides

- Add definitions, crystal data, and tests for each further polysaccharide, in
  the order agreed after Phase 5.
- Support branching and heteropolymers (mixed residue sequences, side chains).
- Support user-defined polysaccharides from a definition file.
- Fix any place where the core turned out to assume cellulose.

Done when: each added polysaccharide builds, functionalizes, and exports
through the same code paths as cellulose, with its own validation tests.

### Phase 7: CLI

- Implement `polysacc build`, `polysacc functionalize`, and `polysacc export`,
  plus a single-file recipe (config file) that runs a whole build end to end.
- Batch mode for parameter sweeps (chain length, degree of substitution,
  crystal size).
- Clear error messages, `--help` for every command, and a dry-run option.
- Every run writes a log with the tool version, inputs, random seed, and
  citations for the force fields and structures used.

Done when: every core feature is reachable from the CLI, and a recipe file
reproduces an identical output on all three operating systems.

### Phase 8: GUI

- `polysacc studio` launches the GUI.
- Workflow: choose polysaccharide and structure type, set dimensions, add
  modifications, choose force field and engine, export.
- 3D preview with selection of faces, residues, and sites for modification.
- Live display of atom count, net charge, degree of substitution, and any
  missing-parameter warnings before export.
- Save and load projects as the same recipe files the CLI uses.

Done when: a new user can go from launch to exported, runnable files for a
functionalized CNC without touching the CLI, and GUI and CLI give identical
output for the same recipe.

### Phase 9: Performance and GPU

- Profile realistic large builds (large fibril bundles, high atom counts) and
  record the results.
- Optimize the CPU path first.
- Add GPU acceleration only for steps where profiling shows a clear gain
  (e.g. clash detection, neighbor searches, optional built-in relaxation).
- GPU support is an optional install; the tool detects it and falls back to
  CPU automatically.

Done when: benchmarks are documented, GPU and CPU paths give matching results
within tolerance, and the tool works on machines with no GPU.

### Phase 10: Packaging, documentation, and release

- Installers or one-command installs for Windows, macOS, and Linux.
- User guide, tutorials (plain cellulose, functionalized CNC, one
  non-cellulose polysaccharide), and a CLI reference.
- Developer guide: how to add a residue, a modification, a force field, and an
  exporter.
- Final license review against everything flagged in `INVENTORY.md`, and a
  citation file listing the methods and parameters the tool relies on.
- Versioned release with a changelog.

Done when: a clean machine on each operating system can install the tool and
complete the tutorials.
