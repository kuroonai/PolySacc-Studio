# Tutorial 16: a bundle of fibrils in water

Seven fibrils of 36 chains side by side, one in the middle and six around
it, with infinite chains and water between and around them. The recipe uses
three short forms: a named cross-section, a length in angstrom and a bundle.
CHARMM36.

![The seven fibrils in their box of water (thin blue lines), seen down the chains, one colour each. Every fibril has eight sheets of 3, 4, 5, 6, 6, 5, 4 and 3 chains.](figures/16_fibril_bundle.png)

*The seven fibrils in their box of water (thin blue lines), seen down the chains, one colour each. Every fibril has eight sheets of 3, 4, 5, 6, 6, 5, 4 and 3 chains. Drawn with `polysacc figure` from [figures/16_fibril_bundle.yaml](figures/16_fibril_bundle.yaml).*

Recipe: [recipes/16_fibril_bundle.yaml](recipes/16_fibril_bundle.yaml)

```yaml
seed: 16
components:
- name: fibril
  structure:
    type: crystal
    crystal: cellulose_Ibeta
    section: fibril_36_hexagonal
    length: 30.0
    periodic_chain: true
  bundle:
    count: 7
    spacing: 48.0
    pattern: hexagonal
box: {padding: 10.0}
solvate: {}
forcefield: {id: charmm36}
export:
- {engine: gromacs}
- {engine: namd}
```

## A named cross-section and a length

`section: fibril_36_hexagonal` stands for the three pairs of faces of a
published model of the fibril: (1 0 0) with 8 layers, (1 1 0) with 6 and
(1 -1 0) with 7. `polysacc list "crystal cross-sections"` prints the names
with their sources. `length: 30.0` is in angstrom. A crystal has whole unit
cells along infinite chains, so the program takes the smallest number that
reaches the length, here 3 cells (31.14 A), and says so. With CHARMM36 the
box must be at least 24 A long, twice the cut-off.

The thickness between two faces can be given the same way:
`{hkl: [1, 1, 0], thickness: 30}` in place of `layers`.

## The bundle

`bundle` repeats the crystal: `count` crystals, `spacing` angstrom between
the centres of neighbours. In the `hexagonal` pattern the first is in the
middle and the next six lie around it; `square` and `row` are the other
patterns. The crystals become pinned components named `fibril_1` to
`fibril_7`. Nothing says how long the box is along x and y, so it is fitted
around the bundle with the `padding` on each side.

The spacing is yours to choose. At 48 A the fibrils are 4.67 A apart at
their closest, and water fills the gaps between them; at 44 A
the build is refused, with the names of the two fibrils that touch. For a
bundle whose neighbours run opposite ways add `antiparallel: true`.

```
sizes and short forms:
  fibril: cross-section fibril_36_hexagonal: 36-chain fibril, hexagonal, 36 chains (eight sheets parallel to (1 0 0) with 3, 4, 5, 6, 6, 5, 4 and 3 chains); faces (1 0 0) 8 layers, (1 1 0) 6 layers, (1 -1 0) 7 layers
  fibril: chains: 30 A asked for; 3 cells of 10.380 A, 31.14 A
  bundle fibril: 7 crystals, hexagonal, 48 A from centre to centre; components fibril_1 to fibril_7

placement: every component is a rigid body; no two atoms of different bodies are closer than 2 A, periodic images included
  smallest distance between two bodies: 4.67 A
  fibril_1: pinned, centre at 74.36 78.08 15.57 A
  fibril_2: pinned, centre at 122.36 78.08 15.57 A
```

Result: 31,752 atoms of cellulose in 252 chains, 15,799 water molecules, box
148.72 x 156.17 x 31.14 A, 79,149 atoms. The starter minimization of GROMACS
converges in 53 steps.

## What is written

```text
16_fibril_bundle/
  bundle.gro
  bundle.log
  gromacs/  bundle.top bundle.gro em.mdp nvt.mdp npt.mdp
  charmm/  bundle.psf bundle_charmm.psf bundle.crd bundle.pdb bundle.coor bundle.rtf bundle.prm charmm_min.inp namd_min.conf charmm_nvt.inp namd_nvt.conf charmm_npt.inp namd_npt.conf
```

From the log:

```text
solvent: 15799 molecules of water
final structure: 79149 atoms, 17311 residues
box: 148.7183 156.1673 31.1400 A, 90.000 90.000 90.000 degrees
  net charge +0.0000 (formal charge +0), molecules 16051
  complete: every atom has a type and every term has parameters
minimum image: every periodic width of the box is at least twice the cut-off of 12.0 A (gromacs, namd)
warnings:
  none
```

## Command line

```
polysacc build crystal cellulose_Ibeta --section fibril_36_hexagonal --length 30 \
    --periodic-chain --bundle 7 48 --name bundle --seed 16 -p bundle
polysacc export gromacs namd --forcefield charmm36 --solvate -p bundle
```

## Window

File > Open project opens this recipe as what it stands for: seven pinned
crystals on the page **2 System**, each with its three pairs of faces and 3
unit cells, which can then be moved on the tab Layout. To start in the
window instead: on the page Structure, **Add faces** > **All faces of:
36-chain fibril, hexagonal** sets the cross-section of one crystal; a bundle
is then made by duplicating the component and pinning the copies.

## Notes

- Each fibril is built on its own. Give the component a `functionalize`
  block and every fibril gets its own random substitution.
- A sweep over the spacing: `polysacc run 16_fibril_bundle.yaml --set
  components.0.bundle.spacing=46,48,52`.
- The AMBER programs cannot run this structure (bonds across the box).
- The fibrils start as perfect crystals at a distance you chose. How close
  they come, and whether they twist, is for the simulation to find.
