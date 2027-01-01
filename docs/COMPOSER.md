# Systems of several components

A recipe with one `structure` builds one crystal, chain or polysaccharide.
A recipe with `components` builds several of them into one simulation box:
two surfaces that enclose water, ions and chains; a number of chains in salt
water; a fibril with chains next to it. Every component is built and modified
exactly as a single structure is, then all are put together, solvent and
ions are added, and one set of files is written.

The way components are put together follows the program Packmol (Martinez,
Andrade, Birgin and Martinez, J. Comput. Chem. 2009, 30, 2157-2164,
doi:10.1002/jcc.21224): every component is a rigid body; it is either
*pinned* at a place you give or a number of copies are *placed at random* in
a region; and no two atoms of different bodies may be closer than a
tolerance. That rule is what keeps a box from blowing up in the first steps
of a minimization. The placing itself is built in, so Packmol is not needed;
it can be asked for when a region is crowded.

## A first example

```yaml
name: slabs_chains
seed: 13
components:
- name: lower
  structure:                     # the keys of a recipe's `structure`
    type: crystal
    crystal: cellulose_Ibeta
    slab: {hkl: [1, 1, 0], width: 4, layers: 4}
    repeats: 5
    periodic_chain: true
  functionalize:                 # the keys of a recipe's `functionalize`
    steps:
    - {modification: sulfate, fraction: 0.25, positions: [O6], faces: [[1, 1, 0]]}
    counterions: {ion: sodium}
  place:
    pinned: {position: [null, null, 14.0]}
- name: upper
  structure: {...}               # the same slab
  functionalize: {...}
  place:
    pinned: {position: [null, null, 76.0], rotation: [180, 0, 0]}
- name: chains
  structure: {type: polymer, polysaccharide: dextran, length: 8}
  copies: 4
  place:
    region: {between: [lower, upper]}
box: {padding: 10.0}
solvate:
  within: {between: [lower, upper]}
forcefield: {id: glycam06}
export:
- {engine: gromacs}
```

`polysacc run` builds it like any other recipe; `--dry-run`, sweeps
(`--set components.2.copies=2,4,8`) and the log work as they do for one
structure. Tutorials 13 and 14 are two complete examples.

## Components

| Key | Meaning |
| --- | --- |
| `name` | Used in regions, in messages and in the log. Unique. |
| `structure` | As in a recipe with one structure: `crystal`, `chain` or `polymer`. |
| `functionalize` | As in a recipe with one structure, for this component alone. |
| `place` | `pinned`, or `region`, or nothing (placed at random in the whole box). |
| `copies` | How many are placed at random (default 1). A pinned component is one copy. |
| `identical` | `true`: every copy is the same structure. |
| `bundle` | Several copies of a crystal side by side at given distances (see "Bundles"). |

Copies are built anew, each with its own random numbers, when the component
has anything random in it (a coil, a polysaccharide written by the
generator, a random substitution). The chains of a solution then differ, as
real chains do. The first copy is the structure the component gives when it
is built alone with the seed of the recipe. `identical: true` builds the
component once and places copies of it.

Counterions that a component's `functionalize` asks for stay next to their
groups and belong to the component: they move with every copy. To have the
counterions free in the solvent, leave `counterions` out and use
`ions: {neutralize: true}`.

## Bundles

A bundle is one crystal repeated side by side, all with their chains along
the same direction: the fibrils of a fibre, or crystallites next to each
other. It is written on the component and stands for pinned components:

```yaml
components:
- name: fibril
  structure:
    type: crystal
    crystal: cellulose_Ibeta
    section: fibril_36_hexagonal
    length: 40
    periodic_chain: true
  bundle: {count: 7, spacing: 48}
```

| Key | Meaning |
| --- | --- |
| `count` | How many crystals (2 or more). |
| `spacing` | Distance between the centres of neighbours, in angstrom. |
| `pattern` | `hexagonal` (default): one in the middle, the others around it in rings, each with six neighbours. `square`: rows and columns. `row`: a line along x. |
| `antiparallel` | `true`: every second crystal is turned over (by 180 degrees about x), so that its chains run the other way. In a square or a row all neighbours are opposite; in the hexagonal pattern the rows alternate. Default `false`. |
| `center` | `[x, y]` of the middle of the bundle in the box, in angstrom. Needed only when the recipe gives the box a length along x or y; otherwise the box is fitted around the bundle (`box.padding`). |

The crystals get the names `fibril_1`, `fibril_2`, ... in the order of their
distance from the middle; regions (`above: fibril_3`) and the log use these
names. The log lists what the bundle became, under "sizes and short forms".
Each crystal is built and functionalized on its own, with its own random
numbers, as copies are; their counterions stay with them.

The spacing is not chosen for you: crystals that come closer to each other
than the tolerance are refused with the two names and the distance. The
width of one crystal is in the log of a build of it alone. With infinite
chains the bundle is periodic along the chains and open sideways; water then
fills the space between and around the crystals (`solvate`). A component
with a bundle cannot have `copies` or `place`, and its crystal cannot be a
slab or be turned with `up`.

On the command line: `polysacc build crystal cellulose_Ibeta --section
fibril_36_hexagonal --length 40 --periodic-chain --bundle 7 48`, with
`--bundle-pattern` and `--antiparallel`. In the window: select a crystal on the
page System and press "Bundle..."; the crystals it makes are pinned components
that can then be moved one by one.

## Placing

### Pinned

```yaml
place:
  pinned:
    position: [null, null, 14.0]   # angstrom, from the corner of the box
    rotation: [180, 0, 0]          # degrees about x, then y, then z
```

`position` is where the centre of the component's bounding box goes. An axis
left out (`null`) puts it at the middle of the box (a periodic component
fills the box in its periodic directions; its atoms then reach over both
borders by the same small amount, because its molecules are kept whole). `rotation` turns the component about that centre: first about x,
then about y, then about z (the axes of the box).

A component that is periodic (a slab, a periodic crystal, infinite chains)
has to be pinned. It can be moved, and turned only so that each of its
periodic box vectors stays itself or becomes its opposite: `[180, 0, 0]`
turns a slab over, so that the face that looked up looks down.

### Placed at random

```yaml
copies: 4
place:
  region: {between: [lower, upper]}
```

Each copy is turned at random and tried at random places in its region until
one is found where every atom is at least the tolerance from every atom
placed before (and from the periodic images of the copy itself). After
`placement.attempts` tries without success the build stops and says how many
copies were placed. The same seed gives the same places.

Regions are ranges along z, the height of the box:

| Region | The space |
| --- | --- |
| none | the whole box |
| `z: [20, 60]` | between two heights, in angstrom |
| `between: [a, b]` | going up from the top of `a` to the bottom of `b` |
| `above: a` | from the top of `a` up to the next pinned component |
| `below: a` | from the bottom of `a` down to the next pinned component |

The box is periodic. If `b` lies below `a`, `between: [a, b]` therefore goes
through the top of the box: with two slabs, `between: [lower, upper]` is the
gap they enclose and `between: [upper, lower]` is the other gap, through the
box boundary. `above` and `below` end at the periodic image of the lowest or
highest component when there is no other one in the way. Every atom of a
copy lies inside its region. Only pinned components can be named.

## The box

Along a direction in which a pinned component is periodic, the box has the
length of that component, and `box` must not give one. Along the other
directions `box` gives the lengths, or they are fitted:

```yaml
box: {z: 120.0}            # two periodic slabs fix x and y
box: {x: 70, y: 70, z: 70} # chains only
box: {padding: 10.0}       # z fitted to the pinned components
```

A length that is left out, along a direction in which no component is
periodic, is taken from the pinned components: what they span there plus
`padding` (default 10 A, the default of `structure.padding`) on each side.
Their positions along such a direction say where they lie relative to each
other; the whole is moved so that the lowest atom is `padding` above the
bottom of the box. Two slabs then keep 2 x `padding` of empty space between
their backs across the top of the box; do not make it smaller than the
cut-off unless the backs are meant to interact. A system without a pinned
component has nothing to fit the box to and needs all three lengths.

Components placed at random lie wholly inside the box wherever they fit
(until version 0.4.2 only their centres did, and a periodic component kept
the coordinates it was built with; the files of an older recipe with a seed
therefore differ from those written now, and are as valid).

Two periodic components in one box must have the same box vectors along
their periodic directions (within 0.01 A). Two copies of the same slab do;
two different faces or crystals in general do not, and the build then stops
with both sets of lengths. Make them equal or build one of them finite.

The box of a system is periodic in all three directions.

## Tolerance, and Packmol

```yaml
placement:
  tolerance: 2.0     # angstrom; the default
  attempts: 1000     # tries for each copy; the default
  packer: builtin    # or packmol
```

2.0 A is the value the Packmol documentation gives as usual for systems at
room temperature. It shapes the starting configuration and is not a
force-field parameter. Hydrogen atoms count. Pinned components are checked
too: if two of them overlap, the build stops and names both with the
distance of their nearest atoms. A tolerance of 0 switches the check off.

Random tries find a place easily in a dilute system and fail in a crowded
one (many long chains in a narrow gap). `packer: packmol` then hands the
components that are not pinned to Packmol, which moves the molecules until
they fit. The pinned ones are still placed and checked here. Name the
program once with `polysacc config --tool packmol COMMAND`
([CLI.md](CLI.md), "Packmol"); its input and output are kept in `packmol/`
in the output directory. As for solvent, Packmol is used for boxes with
right angles only, and the live display of the window uses the built-in
placer.

## Solvent and ions

`solvate` fills the free volume of the box, as for one structure. In a
periodic box with two slabs that includes the gap through the box boundary.
`within` limits the solvent to a region; the rest of the box stays empty:

```yaml
solvate:
  within: {between: [lower, upper]}
```

An empty part of the box is vacuum. That is fine at constant volume; a run
with pressure coupling along z would close it. If you want no empty part and
both walls the same, one slab with water above it is enough: in the periodic
box its own image is the second wall (tutorial 4).

`ions` puts ions in the places of solvent molecules chosen at random, at
least `distance` (4 A by default) from every atom that is not solvent and
from each other:

```yaml
ions:
  neutralize: true              # the fewest ions that bring the charge to zero
  salt: {concentration: 0.15}   # mol/L of the volume the solvent fills; or count: 20
```

The species are sodium and chloride unless `salt` names others
(`salt: {cation: calcium, anion: chloride, count: 4}`), or, without salt,
`ions: {neutralize: true, cation: potassium}`. A formula unit of calcium
chloride is one calcium and two chloride ions. `ions` needs `solvate`, and
works for a recipe with one structure as well.

## What the log says

```
component lower (pinned):
  structure: 5376 atoms, 256 residues, 32 chains
  ...
component chains (4 placed at random):
  ...
  each of the 4 copies is built anew with its own random numbers; the lines above are those of the first

placement: every component is a rigid body; no two atoms of different bodies are closer than 2 A, periodic images included
  smallest distance between two bodies: 3.35 A
  lower: pinned, centre at 25.95 23.87 23.96 A
  upper: pinned, centre at 25.95 23.87 85.96 A
  chains: 4 copies in z from 37.92 to 72.00 A, 15 placements tried
  formal charge: lower +0, upper +0, chains +0
```

`NAME_functionalization.json` holds the report of every component (one for
each copy that was built).

## In the window

On page **1 Project**, under **What is built**, choose **A system of several
components in one box**. The pages are then 1 Project, 2 System, 3 Structure,
4 Modifications, 5 Force field and files, and the structure the form held is
the first component. (With **One structure** there is no page System.)

- **Adding:** on page **2 System**, double-click a kind (surface, crystal,
  chain, polysaccharide) in the row at the top, or drag it into the list or
  into the 3D view. The page System stays in front while you put the system
  together; a new component is a small default of its kind until you design
  it. The cursor is in **Name** with the name selected: type a name of your
  own (letters, digits, `_`, `.` and `-`; other characters become `_`, and a
  name that is taken gets a number). A right click on a component offers
  Rename (F2), Design, Duplicate, Move up, Move down, Remove (Del) and Add. A system
  keeps at least one component. A new pinned component, or a copy of one, is
  put 10 A above the ones that are there, and the box grows along z to hold
  it; next to a component that is periodic along z it is put beside the
  others, along x or else y. The same menu opens on a rectangle of the tab
  Layout, and Edit > Undo (Ctrl+Z) takes a change back. A box length that a periodic component
  fixes is unticked for you, and one that nothing fixes is ticked.
- **Designing:** the pages **3 Structure** and **4 Modifications** show one
  component at a time. The box **Component** at their top says which and
  switches to another; **Design this component...** on the page System leads
  there for the one selected in the list: there you choose what it is (which
  crystal and its size, the sequence of a chain, which polysaccharide and its
  length). Everything that can be set for one structure can be set for a
  component.
- **Arranging:** the tab **Layout**, beside the 3D view, draws the box and
  each component as a rectangle, seen along y, x or z (**Look**). Drag a
  pinned component to move it; the distances to its neighbours along both
  directions of the picture are written between the rectangles, also the one
  through the box boundary. A component cannot be moved along a direction in
  which it is periodic. Components placed at random are drawn with a broken
  line where the last build put them. On release the centre is written into
  **Centre at**. A component that was moved outside the box stays on the
  plan, so that it can be dragged back.
- **Placing:** choose **Pinned** or **Placed at random**. For a pinned
  component type the centre and the angles, or switch on **Move component**
  under the 3D view and drag it: a drag moves it across the picture, a drag
  with Shift turns it about the direction you look along. A box shows where
  it goes while you drag; on release the numbers are written into the fields
  and can be corrected there. Look along x, y or z first to move in a plane
  of the box.
- **Overlaps:** components that cannot be put together are marked in red in
  the list, the summary says which and by how much, and the view shows the
  pinned components where they are so that they can be moved apart.
- **Box, solvent, ions:** lower on the page System. Solvent itself is
  switched on at the page Force field and files.
- A click on an atom selects its component. Colour **Component** in the 3D
  view gives each component its own colour.

The recipe the window saves is the one the command line runs. A recipe that
was written by hand with a bundle, a named cross-section or sizes as lengths
is opened as what these stand for: the pinned crystals, the faces and the
counts, which the window then shows and saves. The window makes the same
things itself: "Bundle..." on this page, and on the page Structure the named
cross-sections and a size beside every count.

## Limits of this version

- Regions are ranges of z. Spheres, cylinders and limits on the orientation
  of a copy are not there; pin a molecule that has to lie a certain way.
- Molecules are rigid while they are placed. A chain is not bent to fit.
- Copies that were placed at random cannot be moved by hand afterwards.
- There are no bonds between components.
- AMBER files cannot be written for a system with infinite chains, as for
  one structure ([EXPORT.md](EXPORT.md)).
