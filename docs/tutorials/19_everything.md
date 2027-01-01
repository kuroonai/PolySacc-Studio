# Tutorial 19: one project with everything in it

The other tutorials show one thing each. This one goes through the whole
program with a single project: three oxidized 18-chain fibrils of cellulose
side by side, a small crystal of alpha-chitin, and four methylated chains, in
salt water, written for GROMACS, NAMD, CHARMM and LAMMPS. It is built in the
window, saved, closed, opened again and finished; the same recipe runs from
the command line.

![The project: (a) down the fibrils, (b) from the side. The three fibrils (one colour each) are pinned in a row, the chitin crystal and the chains were placed at random; sodium in purple, chloride in green, water as thin lines.](figures/19_everything.png)

*The project: (a) down the fibrils, (b) from the side. The three fibrils (one colour each) are pinned in a row, the chitin crystal and the chains were placed at random; sodium in purple, chloride in green, water as thin lines. Drawn with `polysacc figure` from [figures/19_everything.yaml](figures/19_everything.yaml).*

Recipe: [recipes/19_everything.yaml](recipes/19_everything.yaml)

## What the project uses

| part of the program | in this project | more in |
|---|---|---|
| crystals, ready-made cross-section | `section: fibril_18_34443` | tutorial 18 |
| cross-section sheet by sheet | chitin crystal, `sheets` | tutorial 17 |
| another polysaccharide's crystal | `chitin_alpha` | tutorial 17 |
| infinite and finite chains | fibrils and chitin crystal | tutorials 1, 2 |
| sizes as lengths in angstrom | every `length`, `spacing`, `padding` | tutorial 18 |
| a molecule from a sequence, random coil | `chains` | tutorials 8, 9 |
| functionalization of a surface | carboxylate, `surface_ds` | tutorials 3 to 5 |
| functionalization to a degree of substitution | methyl, `ds` | tutorial 9 |
| bundle | three fibrils in a row | tutorial 16 |
| several components, pinned and at random | `components` | tutorials 13, 14 |
| fitted box, water, counterions and salt | `box`, `solvate`, `ions` | tutorials 13, 14 |
| force field, three engines, starter inputs | `forcefield`, `export` | every tutorial |
| figure | `figures/19_everything.yaml` | tutorial 15 |
| saving a project and going on later | window, below | |
| a batch of runs | command line, below | tutorial 7 |

Not in it, because a recipe has one of each: GLYCAM06 (tutorials 4, 8, 10,
13), slabs (tutorials 4, 5, 13), polysaccharides from backbone and side
chains (tutorials 10, 11), water films placed by Packmol (tutorial 5).

## The recipe

```yaml
seed: 19
structure_files: [pdb, gro]
components:
- name: fibril
  structure:
    type: crystal
    crystal: cellulose_Ibeta
    section: fibril_18_34443
    length: 60
    periodic_chain: true
  functionalize:
    steps:
    - modification: carboxylate
      surface_ds: 0.25
      positions: [O6]
    min_distance: 1.5
  bundle:
    count: 3
    spacing: 36
    pattern: row
- name: chitin
  structure:
    type: crystal
    crystal: chitin_alpha
    sheets: {hkl: [0, 1, 0], chains: [2, 3, 2]}
    length: 25
- name: chains
  structure:
    type: chain
    sequence: "{DGlcpb1-4}7DGlcpb1-OH"
    coil: {spread: 40.0}
  functionalize:
    steps:
    - modification: methyl
      ds: 1.5
  copies: 4
box: {padding: 15}
solvate: {}
ions:
  neutralize: true
  salt: {concentration: 0.1}
forcefield: {id: charmm36}
export:
- {engine: gromacs}
- {engine: namd}
- {engine: lammps}
```

- **fibril.** A ready-made cross-section, infinite chains 60 A long (6 unit
  cells), a quarter of the surface residues oxidized at C6. `bundle` makes
  three of it, pinned 36 A apart; each gets its own oxidized sites.
- **chitin.** A finite crystal of 7 chains given sheet by sheet. It has no
  `place`, so it is put into the free space, turned at random.
- **chains.** Four copies of an 8-residue chain, each another random coil,
  each methylated anew to a degree of substitution of 1.5.
- **box, solvate, ions.** The box is fitted to the pinned fibrils with 15 A
  around them; along the chains it is exactly as long as they are. Water
  fills what is free; sodium balances the carboxylate groups and 0.1 mol/L
  sodium chloride is added.
- The force field is CHARMM36 because the chitin crystal is wanted in
  GROMACS and LAMMPS files, which GLYCAM06 cannot give for N-acetyl groups.

Result: 53740 atoms; 3 fibrils of 18 chains with 35 carboxylate groups each
(surface degree of substitution 0.254), a chitin crystal of 7 chains, 4
chains with 12 methyl groups each; 12799 water molecules, 128 sodium and 23
chloride ions (0.098 mol/L salt; the ions took the places of 151 of the
12950 water molecules); box 122.7 x 66.7 x 62.3 A; net charge 0;
every term has parameters.

## In the window, in two sittings

First sitting:

1. `polysacc studio`. View > Lengths in > nanometres.
2. Page Project: name `composite`, seed 19, **A system of several
   components in one box**.
3. Page System: **Add**, name `fibril`. On the page Structure: Crystal,
   cellulose I-beta; from **Ready-made cross-section...** choose "18-chain
   fibril, five sheets (3-4-4-4-3)"; Length: **Unit cells along the chain**,
   type 60 A into the size beside the count, tick infinite chains. Page
   Modifications: **Add**, carboxylate, surface degree of substitution 0.25,
   position O6.
4. Back on the page System, with `fibril` selected: **Bundle...**, 3
   crystals, 36 A, row. The list now has `fibril_1` to `fibril_3`, pinned.
5. File > **Save project** (Ctrl+S), for example as `composite.yaml`. The
   title of the window shows the file name, and a star whenever there are
   changes that are not saved. Close the window.

Second sitting:

6. `polysacc studio` opens the project worked on last. (Tools > Settings has
   the switch for this; File > Open recent lists the earlier ones, and
   `polysacc studio composite.yaml` opens a given one.) Edit > Undo and Redo
   work from here on as before.
7. Page System: **Add**, name `chitin`; Structure: Crystal, alpha-chitin,
   **Chains in each sheet**, sheets parallel to `(0 1 0)`, chains `2 3 2`;
   Residues per chain, type 25 A beside it. Placement: at random, 1 copy.
8. **Add**, name `chains`; Structure: Molecule from a sequence,
   `{DGlcpb1-4}7DGlcpb1-OH`, random coil with spread 40; Modifications:
   methyl, degree of substitution 1.5; 4 copies, at random.
9. Box: fitted, padding 15 A. The tab Layout shows the fibrils as
   rectangles in the box; they can be dragged.
10. Page Force field and files: water, neutralize with sodium, salt 0.1
    mol/L; CHARMM36; GROMACS, NAMD and LAMMPS; structure files pdb and gro.
    The panel on the right shows atoms, charge and degree of substitution
    as the form changes.
11. Build > **Build and export**; then Build > Run the minimization in, for
    the programs set under Tools > Settings.
12. Tab Figure: colour the molecules by component and add the ions as
    spheres; **Save image...** writes the picture and **Save figure...** the
    figure file that draws it again with `polysacc figure`.
13. File > Save project.

A project file is a recipe file: what the window saves is what `polysacc run`
takes, and the other way round. The window writes sizes as counts and a
bundle as its pinned crystals; the recipe above is the short way to write the
same by hand.

## From the recipe file

```
polysacc run 19_everything.yaml --dry-run      # what it would build and write
polysacc run 19_everything.yaml
polysacc minimize out/19_everything            # the starter minimization of each program
polysacc figure ../figures/19_everything.yaml
polysacc run 19_everything.yaml --set components.0.bundle.spacing=32,36,40 \
    --dry-run                                  # a batch: three spacings
```

## What is written

```text
19_everything/
  composite.pdb  composite.gro  composite.log  composite_functionalization.json
  gromacs/  composite.top composite.gro em.mdp nvt.mdp npt.mdp
  charmm/   composite.psf composite.crd composite.pdb composite.rtf composite.prm
            charmm_min.inp charmm_nvt.inp charmm_npt.inp
            namd_min.conf namd_nvt.conf namd_npt.conf
  lammps/   composite.data composite.settings in.min in.nvt in.npt
```

From the log:

```text
sizes and short forms:
  fibril: chains: 60 A asked for; 6 cells of 10.380 A, 62.28 A
  bundle fibril: 3 crystals, row, 36 A from centre to centre; components fibril_1 to fibril_3
  chitin: chains: 25 A asked for; 5 residues of 5.167 A, 25.83 A
placement: every component is a rigid body; no two atoms of different bodies are closer than 2 A, periodic images included
  formal charge: fibril_1 -35, fibril_2 -35, fibril_3 -35, chitin +0, chains +0
solvent: 12950 molecules of water
ions: 128 sodium and 23 chloride, in the places of solvent molecules chosen at random, at least 4 A from the structure and from each other
final structure: 53740 atoms, 13665 residues
box: 122.7345 66.7340 62.2800 A, 90.000 90.000 90.000 degrees
  net charge +0.0000 (formal charge +0), molecules 13015
  complete: every atom has a type and every term has parameters
minimum image: every periodic width of the box is at least twice the cut-off of 12.0 A (gromacs, namd, lammps)
```

## Notes

- The program warns when a molecule would lie beside its own periodic image.
  With fibrils of 40 A and chains of 12 residues this recipe gave such
  warnings; longer fibrils and shorter chains removed them.
- The fibrils have no ends, so the box must keep its length along the chains
  (z) in the first steps of a run.
- Everything placed at random, the substituted sites and the coils follow
  from `seed`: the same recipe gives the same files on every machine.
