# System Composer Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** One recipe builds several components (pinned by hand or packed at random) into one box, with solvent and salt, and writes matched files through the existing force-field and export code.

**Architecture:** Each component is built and modified by the existing code, then a new placer in `build` positions rigid bodies under one distance rule, and a new `core` function merges them into one `System`. The recipe layer composes these steps; the window gets a "System" structure type that edits the same recipe.

**Tech Stack:** Python 3.11+, NumPy, SciPy (`Rotation`, `cKDTree` through `core.neighbors.Cloud`), pydantic, PySide6 + PyVista (window), MkDocs (website, in the workflow only).

**Spec:** `docs/design/SYSTEM_COMPOSER.md`

## Global Constraints

- Layers: `build` imports `core` and `defs` only; `recipe` composes; `cli` and `gui` call `recipe` only (`tests/test_architecture.py`). Forbidden words in `src/polysacc` source stay forbidden.
- No new runtime dependency.
- Existing one-structure recipes give byte-identical files.
- Never invent force-field parameters; defaults that only shape the start say so in a comment.
- Tolerance default `2.0` angstrom, attempts default `1000`.
- Rotation convention: `scipy.spatial.transform.Rotation.from_euler("xyz", angles, degrees=True)`, about the centre of the component's bounding box.
- Positions are in the box frame (origin at the box corner), in angstrom; `null` for an axis keeps the coordinate the component was built with.
- Before each commit: `ruff format`, `ruff check`, `mypy`, `pytest` (with `QT_QPA_PLATFORM=offscreen`).
- Commit and push only as the owner asked (after build and tests are done).

## Review Focus

1. A packed molecule longer than a periodic box length: must be refused in orientations where it meets its own image, never placed overlapping.
2. A pinned component partly outside the box: clear error naming the component and the axis.
3. `between: [a, b]` where `b` is below `a` in a box that is not periodic along z: clear error (no wrap possible).
4. Salt asked for with fewer free solvent molecules than ions: clear error with both numbers.
5. A composed recipe opened in a window whose form was built for one structure, and a one-structure recipe opened after a composed one: the form must switch both ways without stale values.

---

### Task 1: Merge systems (`core`)

**Files:** Modify `src/polysacc/core/system.py`, `src/polysacc/core/__init__.py`; Test `tests/test_system.py`.

**Produces:** `combine(parts: Sequence[System], labels: Sequence[str], box: Box | None) -> System`. Atoms, residues, chains and bonds are concatenated in order with indices shifted; chain ids are kept; `provenance["components"]` is a list of `{"name", "atoms": [start, stop], "residues": [start, stop], "chains": [start, stop]}`; each part's own provenance is kept under `provenance["parts"][name]` (copies of one component share the name and the first is kept).

- [ ] Test: two small chains combined; atom, residue, chain and bond counts add; bonds of the second part point at its own atoms; `validate()` passes; ranges in `provenance["components"]` are right; charges and types are carried.
- [ ] Implement, run, pass.

### Task 2: The placer (`build/place.py`)

**Files:** Create `src/polysacc/build/place.py`; Modify `src/polysacc/build/__init__.py`; Test `tests/test_place.py`.

**Produces:**

```python
class PlacementError(ValueError): ...
Slice = tuple[float, float]            # along z; low > high wraps through the boundary
@dataclass(frozen=True)
class Pinned:  name: str; system: System; position: tuple[float | None, float | None, float | None]; rotation: tuple[float, float, float]
@dataclass(frozen=True)
class Packed:  name: str; copies: tuple[System, ...]; region: Slice | None
@dataclass(frozen=True)
class Placement: systems: tuple[System, ...]; labels: tuple[str, ...]; box: Box; record: dict[str, Any]

def pin(system: System, position, rotation) -> System
def compose_box(pinned: Sequence[System], lengths: tuple[float | None, float | None, float | None], padding: float) -> Box
def free_slice(kind: Literal["between", "above", "below"], names: Sequence[str], placed: Mapping[str, System], box: Box, tolerance: float) -> Slice
def place(pinned: Sequence[Pinned], packed: Sequence[Packed], *, lengths=(None, None, None), padding=10.0, tolerance=2.0, attempts=1000, seed=0) -> Placement
```

Rules (spec sections 7 and 8): a periodic component must be pinned, its rotation must map each periodic box vector onto plus or minus itself; all periodic components agree in their periodic box vectors within `0.01`; the final box is periodic in all directions; pinned pairs and packed copies are checked with periodic images (`Cloud`), a copy also against its own images; every atom of a copy lies inside its region; the random draws come from `numpy.random.default_rng([seed, component index, copy index])`. `record` holds per component: copies, centres, tries; and the smallest distance between different bodies.

- [ ] Tests: same seed same coordinates, other seed different; smallest distance between bodies at least the tolerance (checked independently with a brute-force minimum-image loop); pinned centre equals the asked position; rotation of 180 degrees about x turns a marked atom over; copies inside their slice, including a wrapping slice; refusals: overlapping pinned pair (names in message), no room (message says how many were placed), mismatched periodic vectors, rotated periodic component, pinned component outside the box, `between` that would wrap in a non-periodic direction, molecule longer than the box in every orientation tried.
- [ ] Implement, run, pass.

### Task 3: Salt and neutralization (`build/ions.py`)

**Files:** Create `src/polysacc/build/ions.py`; Modify `build/__init__.py`, `build/solvate.py` (new keyword `zones: Sequence[Zone] | None = None` that sets the solvent ranges directly); Test `tests/test_ions.py`, `tests/test_solvate.py`.

**Produces:** `add_ions(system: System, registry: Registry, *, cation: str, anion: str, charge: int, neutralize: bool = False, concentration: float | None = None, count: int | None = None, distance: float = 4.0, seed: int = 0) -> System`. `charge` is the formal charge of the system before ions. Ions take the place of solvent molecules (at the position of the first atom of the molecule's definition whose element is not hydrogen), chosen at random among those at least `distance` from every atom that is neither solvent nor ion (a default that only shapes the start). Pairs from `concentration` are `round(c * N_A * free_volume)` with the free volume recorded by `solvate`. `provenance["ions"]` records counts, the volume and the concentration reached. Errors: no solvent; not enough eligible solvent molecules; a charge the ions cannot cancel exactly.

- [ ] Tests: neutralize a system of charge -6 with sodium gives 6 sodium and no chloride, and 6 fewer solvent molecules; concentration 0.15 mol/L in a known volume gives the expected pairs; calcium with an odd charge is refused; ions keep the distance; same seed same result; `solvate(zones=...)` puts no molecule outside the ranges.
- [ ] Implement, run, pass.

### Task 4: Recipe model

**Files:** Modify `src/polysacc/recipe/model.py`; Test `tests/test_recipe.py`.

**Produces:** `RegionSpec` (exactly one of `z: tuple[float, float]`, `between: tuple[str, str]`, `above: str`, `below: str`); `PinnedSpec(position: tuple[float | None, float | None, float | None] = (None, None, None), rotation: tuple[float, float, float] = (0, 0, 0))`; `PlaceSpec(pinned: PinnedSpec | None, region: RegionSpec | None)` (not both; neither means packed in the whole box); `ComponentSpec(name: Name, structure, functionalize: FunctionalizeSpec | None, copies: int = 1 (ge=1), identical: bool = False, place: PlaceSpec = PlaceSpec())`; `BoxSpec(x, y, z: float | None, padding: float = 10.0)`; `PlacementSpec(tolerance: float = 2.0, attempts: int = 1000, packer: Literal["builtin", "packmol"] = "builtin")`; `SaltSpec(cation: str = "sodium", anion: str = "chloride", concentration: float | None, count: int | None)`; `IonsSpec(neutralize: bool = False, salt: SaltSpec | None, distance: float = 4.0)`. `Recipe`: `structure` becomes optional; new `components`, `box`, `placement`, `ions`; `SolvateSpec.within: RegionSpec | None`. Validation: exactly one of `structure` and `components`; component names unique; `copies > 1` only for packed; regions name pinned components that exist; `functionalize`, `cell` at the top level and `solvate.region`/`thickness` are refused with `components`; `box`, `placement`, `within` refused without `components`; `ions` needs `solvate`.

- [ ] Tests: the spec's sketch loads; each refusal above gives a `RecipeError` that names the key; an existing recipe dumps exactly as before (no new keys in its saved form).
- [ ] Implement, run, pass.

### Task 5: Running a composed recipe

**Files:** Modify `src/polysacc/recipe/run.py`, `recipe/scene.py`, `recipe/sweep.py` if paths need it, `recipe/__init__.py`; Test `tests/test_compose.py`, existing `tests/test_recipe.py`, `tests/test_tutorials.py`.

**Produces:** the single-structure part of `_run` moved into `_make(structure, functionalize, seed: int, registry) -> tuple[System, Report | None, list[str]]` and used by both paths; `_compose(recipe, registry) -> tuple[System, list[dict[str, Any]], list[str]]` (build components with seeds `seed` for an `identical` or seed-independent component and a seed derived from `(seed, component index, copy index)` otherwise, resolve regions, `place`, `combine`); then solvent (with `within`), `add_ions`, force field and export as today. `Result.components: list[dict]` (name, kind pinned/packed, copies, atoms, formal charge, position) and `summary()["components"]`; `Scene.component` (index per atom) and `Scene.component_names`; `ions.salt` also allowed for a one-structure recipe with `solvate`. Everything that reads `recipe.structure` (check, citations, planned files, dry run, the slab-only engine settings) handles components. Log: one block per component, then a "placement" block (tolerance, tries, smallest distance), solvent, ions, charge per component.

- [ ] Tests: slabs-with-chains recipe and chains-in-salt-water recipe run; the same seed gives identical coordinate files, and `run` twice in two directories gives identical files; total formal charge zero after `neutralize`; smallest distance between components at least the tolerance; copies of a coiled chain differ, with `identical: true` they are congruent; a component the force field cannot describe is refused with its name; dry run lists components; a sweep over `components.2.copies` works; all existing tests pass unchanged.
- [ ] Engine check (WSL, not in pytest): both reference systems minimize in GROMACS with CHARMM36 and GLYCAM06, one in each other engine; record results for the changelog.
- [ ] Implement, run, pass.

### Task 6: Packmol for components

**Files:** Modify `src/polysacc/recipe/packmol.py`, `recipe/run.py`; Test `tests/test_compose.py`.

**Produces:** `format_components(pinned: Sequence[System], packed: Sequence[Packed-like], box, tolerance, seed) -> str` and `pack_components(...) -> Placement-compatible coordinates`; pinned as `fixed 0. 0. 0. 0. 0. 0.` structures, packed with `number` and `inside box` built from the slice, `pbc`. Oblique boxes refused as today; missing program gives the existing message.

- [ ] Tests: the input text for the reference system has one `structure` block per component with the right numbers and limits; a fake packer result is read back into the right components. Real run in WSL if Packmol is there.

### Task 7: The window

**Files:** Create `src/polysacc/gui/composer.py`; Modify `gui/panels.py`, `gui/window.py`, `gui/view.py`, `gui/status.py`; Test `tests/test_gui.py`.

**Produces:** `ComposerPanel(QWidget)` with `data() -> dict` and `load(data: dict)` for the keys `components`, `box`, `placement`, `ions`; signals `changed`, `selected(str)`. It holds the component list (add slab, crystal, chain, polymer; remove; duplicate; rename), per component the kind pinned/packed, copies, region, position and rotation fields, and a "Design" state in which the existing Structure and Modifications pages edit the selected component. The view draws the box and every pinned component from a quick build (`recipe.preview` of the component alone), packed components as a shaded slice with a label; dragging the selected pinned component moves it in the screen plane (Shift turns it) and writes the number fields; components that break the tolerance are drawn in the warning colour (check through a `recipe` function, not in the widget).

- [ ] Tests: structure type "System" shows the panel; adding two components and typing positions gives the recipe the command line runs to identical files; loading the reference recipe and saving it returns the same data; switching to "Chain" and back leaves no composed keys in a one-structure recipe; the overlap flag turns on for two components pinned at the same place; a simulated drag changes the position fields.

### Task 8: Documents, tutorials, manual, changelog

**Files:** Create `docs/COMPOSER.md`, `docs/tutorials/13_slabs_with_chains.md`, `14_chains_in_salt_water.md` and their recipes; Modify `docs/CLI.md`, `docs/GUI.md`, `docs/EXPORT.md`, `docs/BUILDER.md`, `docs/tutorials/README.md`, `README.md`, `CHANGELOG.md` ("Unreleased"), `CLAUDE.md`, `docs/manual/polysacc_manual.tex` (+ PDF, new screenshots), `tests/test_tutorials.py`, `tests/test_gui.py` (recipe counts).

### Task 9: Paper

Outside the repository: a section on composed systems with one figure of each reference system, numbers updated; PDF rebuilt. The version named stays the released one until the owner asks for a release.

### Task 10: Website

**Files:** Create `mkdocs.yml`, `website/` (index, install, quick start, the composer, tutorials, screenshots; tutorial pages and pictures copied from `docs/` by `tools/make_site.py` at build time), `.github/workflows/pages.yml` (build with MkDocs, publish with `actions/deploy-pages` on a push to `main`); README link. Checked by building the site locally in a scratch environment. Switching Pages on is the owner's step.

### Task 11: Finish

Full checks, commit in reviewable pieces, merge `builder-gaps` into `main`, push.
