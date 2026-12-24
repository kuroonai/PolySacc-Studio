# System composer: design

Status: approved by the owner on 2026-12-23, for the version after 0.3.1.
Hand placement is for pinned components only; packed copies are not moved
by hand in the first version (owner, 2026-12-23).

Lines marked **(call)** are decisions made by the writer of this document
and accepted with the approval.

## 1. Intent

A recipe holds one structure today (a crystal, a chain or a polymer), which
is modified, put in a box, solvated and exported. The owner wants to model
a wide variety of systems made of several components in one simulation
box, for example:

- two slabs that enclose water, ions and polymer chains;
- several chains with solvent and ions in a box;
- a fibril with chains placed next to it.

The way of working the owner described:

1. Lay out the system: put every component in the box and arrange them
   (box size, distances between components).
2. Design each component: chain length or sequence, slab face and size,
   modifications, number of copies; the solvent and the ions.
3. Put them together: one build that gives matched coordinate and
   topology files that minimize without blowing up.

## 2. Goals

- Several components in one box, each designed with everything a single
  structure has today (all structure types, all modifications,
  counterions).
- Two kinds of placement, after the model of Packmol:
  - **pinned**: an exact position and rotation, set by hand (dragged in the
    3D view or typed);
  - **packed**: a number of copies placed at random in a region.
- Hand placement is in the first version.
- One distance rule for the box: no two atoms of different components (or
  copies) closer than a tolerance. A build that breaks it is refused, and
  the message names the two components.
- Solvent fills the free volume; salt ions can be added and the box
  neutralized.
- One force field for the whole system. A component the force field cannot
  describe is refused with the usual report.
- Everything works from a recipe file with `polysacc run`; the window is a
  layer on top (project rule). The same recipe gives the same files from
  the window and the command line, and the same seed the same system.
- Works on every installation without Packmol. Packmol stays optional, for
  crowded boxes.

## 3. Non-goals

- Fitting a molecule's shape to the space (bending a chain into a gap).
  Molecules are rigid during placement, as in Packmol.
- A built-in packer that moves molecules to remove overlaps (approach C
  below).
- Bonds between components (grafting a chain onto a slab is a modification
  of one component, as today).
- New residues, groups, solvents or force fields. GROMOS stays unsupported.
- Straining a periodic slab to fit another one.
- Built-in relaxation or equilibration; the starter minimization inputs
  stay as they are.

## 4. Anti-goals

- A second code path for building, modifying, assigning or exporting. A
  composed system is merged into one `System` and then goes through the
  existing force-field and export code unchanged.
- Science logic in the window or the command line.
- Changed output for existing one-structure recipes. They must give
  byte-identical files.
- A requirement to install Packmol.
- Hard-coded cellulose logic in the placer.

## 5. Constraints

- Layering of `docs/ARCHITECTURE.md` (checked by
  `tests/test_architecture.py`): the placer belongs in `build` and may use
  `core` and `defs` only; the recipe layer composes; `cli` and `gui` call
  `recipe` only. The forbidden words apply to new source.
- No new runtime dependency (NumPy, SciPy, PyYAML, pydantic; PySide6 and
  PyVista for the window).
- A periodic slab fixes the box lengths along its surface, and its box may
  be oblique. A periodic chain fixes the box length along its axis.
- Every number used as a default cites its source or says that it only
  shapes the starting configuration.

## 6. Approaches considered

**A. Packmol does all placement.** The composer writes one Packmol input.
Proven and good for dense boxes, but Packmol would be required for every
composed system; it is optional today and not in the installers.

**B. Built-in placer, Packmol optional (chosen by the owner on
2026-12-23).** Pinned components go where they are put; packed copies are
placed by random trials that are kept only if they obey the tolerance;
solvent by the existing filler; ions replace solvent molecules. Works
everywhere. Random trials fail in crowded regions; the build then stops
with a clear message, and Packmol can be chosen for that build.

**C. Full built-in packer** that moves molecules to remove overlaps.
Handles crowded boxes without Packmol, but re-creates an existing tool at
a large cost.

B was chosen because the first version works on every installation and
covers the owner's examples (polymer solutions are dilute enough for
random trials), and Packmol remains for the hard cases.

## 7. The recipe

A recipe has either `structure` (as today, unchanged) or `components`
**(call)**. Sketch; key names are the builder's to refine:

```yaml
name: slabs_with_chains
seed: 7
components:
  - name: lower
    structure: {type: crystal, crystal: cellulose_Ibeta, slab: {hkl: [1, 1, 0], width: 6, layers: 4}, dp: 8, periodic_chain: true}
    functionalize: {steps: [{modification: sulfate, surface_ds: 0.1}], counterions: {ion: sodium}}
    place: {pinned: {position: [0, 0, 0]}}
  - name: upper
    structure: {...}            # the same keys as a recipe's `structure`
    place: {pinned: {position: [0, 0, 60], rotation: [180, 0, 0]}}
  - name: chains
    structure: {type: polymer, polysaccharide: dextran, length: 20}
    copies: 5
    place: {region: {between: [lower, upper]}}
box: {z: 95.0}                  # x and y come from the periodic slabs
placement: {tolerance: 2.0, attempts: 1000, packer: builtin}
solvate: {solvent: water}       # as today, applied to the whole box
ions: {neutralize: true, salt: {cation: sodium, anion: chloride, concentration: 0.15}}
forcefield: {id: charmm36}
export: [{engine: gromacs}]
```

### Components

- `name`: unique; used in regions, messages and the log.
- `structure`, `functionalize`: exactly the sections a recipe has today.
  Each component is built and modified on its own, before placement, so
  crystal faces, surface selection and counterions work as today.
- `copies` (default 1): only for packed components.
- **(call)** A component whose build depends on the seed (a coiled chain, a
  random polymer, a random substitution) is built anew for every copy, with
  a seed derived from the recipe seed, the component and the copy number.
  The copies of a solution then differ, as real chains do. A key
  `identical: true` builds it once and copies it.

### Placement

- `pinned`: `position` (angstrom; where the component's centre goes
  **(call)**: the centre of its bounding box) and `rotation` (three angles
  in degrees about x, y, z; the convention is written down in the user
  document and tested).
- `region`, one of:
  - the whole box (default);
  - a slice between two heights along z: `z: [low, high]`;
  - `between: [a, b]`, `above: a`, `below: a`: the free space along z
    relative to named pinned components, less the tolerance. **(call)**
    `between: [a, b]` is the space going up from the top of `a` to the
    bottom of `b`; when z is periodic and `b` lies below `a`, it goes
    through the box boundary. So with two slabs in a periodic box,
    `between: [lower, upper]` is the enclosed gap and
    `between: [upper, lower]` the other one. `above` and `below` end at
    the next pinned component or, in a periodic box, at its image.
  **(call)** Regions are slices along z in the first version. Spheres and
  cylinders, which Packmol has, can follow.
- Every atom of a packed copy lies inside its region. Across a periodic
  direction of the box the region wraps.

### Periodic components

- A component that is periodic (slab, periodic crystal, periodic chain)
  must be pinned, may be shifted but not rotated out of its periodic
  directions **(call)**: a turn of 180 degrees that keeps the box vectors
  (to face a second slab the other way) is allowed; other rotations are
  refused.
- All periodic components of one system must have the same box vectors in
  their periodic directions within 0.01 angstrom **(call)**; otherwise the
  build is refused with both sets of lengths in the message. The user makes
  them equal (the same slab twice) or makes one finite.
- With no periodic component, `box` gives all three lengths, or is left out
  and the box is the extent of the pinned components plus a padding.

### The box, solvent and ions

- `box`: lengths in angstrom for the directions no component fixes.
- `solvate`: the existing section and filler, on the merged system. The
  optional Packmol path for solvent stays as it is. **(call)** By default
  the solvent fills all free volume of the box; in a box that is periodic
  along z this includes the gap through the box boundary. For a composed
  system `solvate.region` takes the same region forms as a packed
  component (for example `between: [lower, upper]`), which leaves the rest
  of the box empty. The words `above`, `below` and `thickness` of a
  one-structure recipe keep their meaning there and are not used with
  `components`.
- `ions` (new) **(call)**:
  - `neutralize: true` adds the fewest ions of the salt that bring the
    total charge to zero;
  - `salt` adds pairs by `concentration` (mol/L, of the volume the placed
    solvent fills) or by `count`;
  - ions take the places of randomly chosen solvent molecules that are at
    least a set distance from every non-solvent atom, so it needs
    `solvate`;
  - only ions that exist in `data/ions/` and in the chosen force field.
  Counterions of a component's own charged groups stay with the component,
  placed next to the groups as today. **(call)** For a packed component
  they are part of each copy: they move with it as one rigid body and
  count in the region and the distance rule. A user who wants them free in
  the solvent leaves the component's `counterions` out and uses
  `ions.neutralize`.

## 8. The built-in placer

1. Build and modify every component (existing code).
2. Put the pinned components at their positions. Check every pair of
   pinned components against the tolerance, with periodic images. An
   overlap is an error that names the pair and the smallest distance.
3. Fix the box (section 7).
4. Place the packed components in the order of the recipe, copy by copy:
   draw a uniformly random rotation and a position at which the whole copy
   is inside its region; keep it if no atom is closer than the tolerance
   to any atom already placed, with periodic images; otherwise draw again,
   up to `attempts` times.
5. If a copy cannot be placed, stop: the message names the component, says
   how many copies were placed, and suggests fewer copies, a larger region
   or `packer: packmol`.
6. Merge everything into one `System` (new function in `core`): chains,
   residues and bonds renumbered, provenance kept per component so that
   the log and the window can say which atoms belong to which component.
7. Solvate, add ions, assign the force field, export (existing code).

- Tolerance: 2.0 angstrom by default, the value the Packmol documentation
  gives as usual and that `recipe/packmol.py` already uses and cites. It
  shapes the starting configuration only.
- The distance checks must work in the oblique boxes the slab builder
  makes. How (a neighbour search with images, or fractional coordinates)
  is the builder's choice.
- Hydrogen atoms count in the distance rule.
- A copy is also checked against its own periodic images, so a molecule
  longer than the box is refused in orientations in which it would meet
  itself. **(call)** There are no limits on orientation for packed
  components in the first version (Packmol's `constrain_rotation`); a
  molecule that must lie in a set direction is pinned. The reference
  systems and tutorials use chains that fit the box (coiled or short).
- The log lists each component with its copies, positions, the smallest
  distance found between components, and the tries needed.

### With Packmol (`placement.packer: packmol`)

One Packmol input for the non-solvent components: pinned ones as `fixed`,
packed ones with their number and region, the periodic box, the same
tolerance and seed. Right-angled boxes only, as today. The input file is
kept, as for solvent today. If Packmol is not installed the build stops
and says so.

## 9. The window

The structure-type choice gets a fourth entry, "System" **(call)**. With
it:

```
+------------------+--------------------------------------+
| Components       |  3D view: the box, every component   |
|  [+ Slab]        |                                      |
|  [+ Crystal]     |   +----------------------------+     |
|  [+ Chain]       |   |  upper (slab)              |     |
|  [+ Polymer]     |   +----------------------------+     |
|  ------------    |   |    chains x5  (region)     |     |
|  lower    pinned |   +----------------------------+     |
|  upper    pinned |   |  lower (slab)              |     |
|  chains x5 packed|   +----------------------------+     |
|  ------------    |                                      |
|  Selected: upper |  position x [ ] y [ ] z [ ]          |
|  [Design...]     |  rotation a [ ] b [ ] g [ ]          |
+------------------+--------------------------------------+
```

- **Lay out:** a component is added by dragging its button into the view
  or by a click. Pinned components are drawn as built; a packed component
  is drawn as its region (a shaded slice) with its name and number until
  the system is put together.
- **Hand placement:** the selected pinned component is dragged in the view
  (moves in the plane of the screen; with a modifier key it turns). The
  same position and angles are number fields, so a value can be typed
  exactly. While dragging, a component that breaks the tolerance with
  another is marked in a warning colour.
- **Design:** "Design" opens the existing Structure and Modifications
  pages for the selected component. The pages are reused, not copied.
- **Box, solvent, ions:** one page: box lengths (greyed where a periodic
  component fixes them), tolerance, solvent, salt, neutralize.
- **Put together:** the existing build button. The result is shown with
  the existing 3D view, live counts and missing-parameter warnings; the
  status also lists the components.
- Force field, export, settings, minimization: unchanged. The engine
  settings that depend on a slab today (such as pressure coupling along z
  only in GROMACS) apply when any component is a slab.
- Projects are saved and opened as the same recipe files.

How dragging is done in PyVista/VTK, and whether a large component is
drawn simplified while it is dragged, is the builder's choice.

## 10. Command line

`polysacc run system.yaml`, `--dry-run`, and sweeps work for a composed
recipe as for any other; sweep paths reach into components (for example
`components.2.copies`). **(call)** There is no `polysacc build system`
with options: a composed system has too many values for a command line,
and the recipe file is the command-line form. `polysacc list` is
unchanged.

## 11. Tests and checks

- The same seed gives the same coordinates; another seed gives others.
- After a build, the smallest distance between atoms of different
  components and copies is at least the tolerance, with periodic images.
- Pinned components are where the recipe says, to numerical precision.
- Refusals with clear messages: overlapping pinned components; a packed
  copy that cannot be placed; periodic components that do not match; a
  rotated periodic component; a region that names an unknown or packed
  component; ions without solvent; a component the force field cannot
  describe.
- Existing recipes give unchanged files (the existing tutorial tests).
- Window and command line give identical files for a composed recipe.
- With the engines in WSL: two reference systems (two sulfated slabs with
  water, sodium and dextran chains between them; coiled chains with salt
  in water) load and complete the starter minimization in GROMACS, and at
  least one of them in NAMD or CHARMM, AMBER and LAMMPS, with CHARMM36 and
  GLYCAM06 where the components allow it.
- Total charge is zero after `neutralize`, and the charge report lists
  each component.

## 12. Order of work

1. Core and recipe: merging systems, the placer, the recipe model, ions,
   the log, tests, engine checks. Usable from recipe files alone.
2. Packmol path for components.
3. The window: component list, placement in the view, the design pages
   per component, the box page.
4. Documents: `docs/COMPOSER.md`, CLI and GUI documents, a manual
   chapter, two tutorials (the two reference systems), changelog.

Each step ends with ruff, mypy and pytest clean, and a stop for the
owner's look before the next.

## 13. Left to the builder

- Names of modules, classes and recipe keys beyond the sketch.
- The neighbour search and how periodic images are handled.
- How the merged `System` records which atoms belong to which component.
- Chain identifiers in the written files when there are many chains
  (follow what crystals do today).
- The drawing and dragging technique in the 3D view.
- The smallest distance between an ion and a non-solvent atom (a default
  that only shapes the starting configuration, stated as such).

## 14. What was built differently (2026-12-23)

- The window has a fifth page, "System", with a tick that switches a recipe
  to a system, in place of a fourth structure type: pages 2 and 3 then
  design the selected component, so nothing of them had to be copied.
- Components placed at random are shown where the live preview puts them,
  not as a shaded region: the preview is quick enough, and it is what will
  be built.
- `box` gives lengths only. A length that no periodic component fixes has
  to be given; there is no box from the extent of the components plus a
  padding. The window starts with 60 A.
- A position left out for an axis means "as built" where the component is
  periodic and "the middle of the box" otherwise.
- Regions are given as the extent of the atoms of the pinned components;
  the tolerance is kept by the distance rule, not subtracted from the
  region.
- The box of a system is always periodic in all directions, so `between`
  always can go through the top of the box.
- A tolerance of 0 switches the distance check off (used by the window to
  show pinned components that still overlap).
- `ions` also has `cation` and `anion` beside `salt`, for neutralizing
  without salt, and works for a recipe with one structure.
- The user document is `docs/COMPOSER.md`.
