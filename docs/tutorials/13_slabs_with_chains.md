# Tutorial 13: two charged surfaces with water, ions and chains between them

Two (110) surfaces of cellulose I-beta that face each other across a gap of
34 A. Each carries sulfate groups on the face that looks into the gap, with
sodium counterions. The gap holds four dextran chains and water. GLYCAM06j-1
and TIP3P. This is a system of several components
([COMPOSER.md](../COMPOSER.md)): each is built on its own and they are put
together.

Recipe: [recipes/13_slabs_with_chains.yaml](recipes/13_slabs_with_chains.yaml)

```yaml
seed: 13
components:
- name: lower
  structure:
    type: crystal
    crystal: cellulose_Ibeta
    slab: {hkl: [1, 1, 0], width: 4, layers: 4}
    repeats: 4
    periodic_chain: true
  functionalize:
    steps:
    - {modification: sulfate, fraction: 0.25, positions: [O6], faces: [[1, 1, 0]]}
    counterions: {ion: sodium}
  place:
    pinned: {position: [null, null, 14.0]}
- name: upper
  structure: {...}               # the same slab and groups
  place:
    pinned: {position: [null, null, 76.0], rotation: [180, 0, 0]}
- name: chains
  structure: {type: polymer, polysaccharide: dextran, length: 8}
  copies: 4
  place:
    region: {between: [lower, upper]}
box: {z: 120.0}
solvate:
  within: {between: [lower, upper]}
```

## The three components

`lower` and `upper` are the slab of tutorial 4 with a quarter of the O6
sites of its upper face sulfated. A slab is periodic along x and y and has
to be pinned. `position: [null, null, 14.0]` leaves x and y as built and
puts the centre of the slab at a height of 14 A. The second slab is turned
by 180 degrees about x, so the face that looked up, the one with the
sulfate groups, looks down into the gap.

`chains` is not pinned: four copies are placed at random in the region
`between: [lower, upper]`, the space from the top of the lower slab to the
bottom of the upper one. Each copy is written and built anew, so the four
chains are not the same.

The box has the lengths of the slabs along x and y; `box` gives the height.

## Where the water goes

The box is periodic, so there are two gaps: the one the slabs enclose, and
the one from the top of the upper slab through the top of the box to the
bottom of the lower slab. `within: {between: [lower, upper]}` puts water in
the first only; the other, 33 A wide, stays empty. Without `within` both are
filled. An empty gap is right for a run at constant volume; with pressure
coupling along z it would close.

## What the log says

```
placement: every component is a rigid body; no two atoms of different bodies are closer than 2 A, periodic images included
  smallest distance between two bodies: 2.20 A
  lower: pinned, centre at 18.07 23.78 14.00 A
  upper: pinned, centre at 18.07 23.78 76.00 A
  chains: 4 copies in z from 27.96 to 62.04 A, 7 placements tried
  formal charge: lower +0, upper +0, chains +0

solvent: 2027 molecules of water
  the solvent is in the region chosen, at z from 27.96 to 62.04 A; ...
```

Result: 17,581 atoms and 2,587 residues; each slab has 8 sulfate groups and
8 sodium ions; box 41.52 x 47.73 x 120.00 A; net charge 0. The starter
minimization of GROMACS converges in 337 steps, and that of LAMMPS runs to
the end.

AMBER files are not written: the chains of the slabs are bonded to their
periodic images, which the AMBER programs do not handle
([EXPORT.md](../EXPORT.md)).

## Window

Page **1 Project**: choose **A system of several components in one box**.
The page **2 System** appears, with the structure of the form as the first
component. Select it, name it `lower`, and press **Design this component...**:
on the page **Structure** choose **Surface slab**, the face (1 1 0), 4 cells
wide, 4 layers, 4 unit cells along the chain, infinite chains; on the page
**Modifications** add the sulfate step and sodium. Back on the page System
tick **z** under **Centre at** and type 14. **Duplicate**, name the copy
`upper`, set z to 76 and the first angle to 180. Double-click
**Polysaccharide** and press **Design this component...**; choose
dextran with length 8. On the page System set **Placed at random**, 4
copies, **Between two components**, lower and upper. Untick x and y under
**Box lengths** and set z to 120. Page **5 Force field and files**: tick
**Fill a box with water**, GLYCAM06j-1, GROMACS and LAMMPS. Page System:
**Solvent in** between lower and upper.

To move the upper slab by hand, open the tab **Layout** beside the 3D view
and drag its rectangle up or down: the gap to the lower slab is written
between them and the height appears under **Centre at**. (In the 3D view the
same is done with **Move component**.)

## Notes

- More chains in the same gap: raise `copies`. If a copy finds no place,
  the build stops and says so; `placement: {packer: packmol}` then lets
  Packmol place the chains (it placed 12 in this gap in under two seconds).
- Counterions in the water, not next to the groups: leave `counterions` out
  of both slabs and add `ions: {neutralize: true}`.
- A narrower or wider gap: change the height of `upper` and the box.
