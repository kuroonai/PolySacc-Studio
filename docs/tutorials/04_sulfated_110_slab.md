# Tutorial 4: a sulfated (110) surface of cellulose I-beta under water

The system for surface and adsorption studies: a slab of cellulose I-beta
whose (110) face looks along +z, with sulfate half-ester groups on that face,
sodium counterions, and water above it. The chains are infinite (bonded
across the box along x), the slab is infinite along y, and the crystal lies
at the bottom of the box with the water on top. GLYCAM06j-1 with TIP3P water.

![The slab seen along the chains: sulfate groups on the upper (110) face, sodium ions above them, water up to the top of the box.](figures/04_sulfated_110_slab.png)

*The slab seen along the chains: sulfate groups on the upper (110) face, sodium ions above them, water up to the top of the box. Drawn with `polysacc figure` from [figures/04_sulfated_110_slab.yaml](figures/04_sulfated_110_slab.yaml).*

Recipe: [recipes/04_sulfated_110_slab.yaml](recipes/04_sulfated_110_slab.yaml).
The files it writes are in [files/04_sulfated_110_slab/](files/04_sulfated_110_slab/),
so that you can compare yours with them or start a simulation at once.

## The recipe

```yaml
kind: recipe
name: slab110
seed: 2026
structure:
  type: crystal
  crystal: cellulose_Ibeta
  slab: {hkl: [1, 1, 0], width: 4, layers: 4}   # (110) looks along +z
  repeats: 4                     # unit cells along the chains, which run along x
  periodic_chain: true
functionalize:
  steps:
  - modification: sulfate
    fraction: 0.5                # half of the O6 sites of that face
    positions: [O6]
    faces: [[1, 1, 0]]           # the upper face only
  counterions: {ion: sodium}
  charge_area: outer             # charge per area of the face that carries the groups
cell:
  z: 65.0                        # height of the box, angstrom
  position: bottom               # the crystal sits at the bottom of the box
solvate:
  region: above                  # water only above the crystal
  density: 0.997
forcefield: {id: glycam06}
export:
- {engine: gromacs}
- {engine: lammps}
structure_files: [pdb, gro]
output: out/04_sulfated_110_slab
```

What each part does:

- **`slab`** builds lattice planes of the named face: 4 cells wide along y
  and 4 planes thick along z. The face is always turned to +z and the chains
  to x. Its opposite, (-1 -1 0), is the lower face.
- **`repeats` with `periodic_chain`** makes the chains infinite: 4 unit
  cells (8 residues, 41.52 A) along x, each chain bonded to its own image.
- **`faces: [[1, 1, 0]]`** limits the step to the upper face. Half of the
  hydroxymethyl groups of a (110) face point out of the crystal; these are
  the sites in scope, and `fraction: 0.5` takes half of them. To sulfate both
  faces, write `faces: [[1, 1, 0], [-1, -1, 0]]`.
- **`counterions`** puts one sodium ion next to each sulfate group, so the
  system is neutral.
- **`cell`** sets the height of the box and puts the crystal at its bottom
  (lowest atoms at z = 0). The lengths along x and y are those of the crystal
  and cannot be chosen, because the structure is periodic there.
- **`solvate.region: above`** puts water only above the crystal, from its
  surface to the top of the box, in between the sulfate groups and the ions.
  The number of molecules is the density times the free volume of that space.

## What the log says

```
structure: 5376 atoms, 256 residues, 32 chains
orientation: crystal face (1 1 0) looks along +z, the chains run along x; extent along z 21.78 A
  step 1: sulfate (random) requested {'fraction': 0.5}: target 16, sites in scope 32, placed 16, ...
  accessible surface area before the run 51.23 nm2, surface charge density -0.3123 e/nm2 ...
    per area of the faces (1 1 0) that the groups were put on, of the smooth outer shape (19.82 nm2): -0.8073 e/nm2
  charge before counterions -16, counterions {'sodium': 16}, net charge +0
cell: the structure is at the bottom of the box along z, ...
solvent: 2761 molecules of water
  the solvent is above the structure, ...
final structure: 13723 atoms, 3033 residues
box: 41.5200 47.7344 65.0000 A, 90.000 90.000 90.000 degrees
  net charge +0.0000 (formal charge +0), molecules 2809
  complete: every atom has a type and every term has parameters
minimum image: every periodic width of the box is at least twice the cut-off of 10.0 A (gromacs, lammps)
warnings:
  none
```

The surface charge density of the sulfated face is 16 charges on
41.52 x 47.73 A = 19.82 nm2, that is -0.81 e/nm2. Only the face that carries
the groups is counted. With both faces named in the step, both are counted.

## Things to know about this cell

- **Periodic in z as well.** Simulation programs repeat the box in all three
  directions. The water at the top of the box is therefore next to the lower
  face of the crystal in the box above. The lower face carries no groups, so
  this is a cellulose-water interface of the plain (-1 -1 0) face. If the
  lower face must not touch water, limit the water to a layer and leave empty
  space above it:

  ```yaml
  cell: {z: 100.0, position: bottom}
  solvate: {region: above, thickness: 35.0}
  ```

  The water then has a free surface, and the empty space must be thicker than
  the cut-off. Hold the lowest layer of the crystal in place in such a run.
- **Minimum image.** The box is 41.5 x 47.7 A across, more than twice the
  10 A cut-off of the GLYCAM starter files. For a longer cut-off make the
  slab larger: `width: 6` and `repeats: 6` give 62 x 72 A.
- **AMBER programs.** They cannot simulate chains bonded across the box, so
  this recipe exports for GROMACS and LAMMPS. For sander or pmemd build finite
  chains (`dp` in place of `repeats` and `periodic_chain`).
- **Thickness.** `layers` counts lattice planes of the face, each one chain
  thick for (110). Four planes are 22 A. Use more for a stiffer slab.

## On the command line, step by step

The same build without writing a recipe by hand. Each command adds to the
recipe in the project directory `slab110/`:

```
polysacc build crystal cellulose_Ibeta --slab 1 1 0 4 4 --repeats 4 --periodic-chain \
    --name slab110 --seed 2026 -p slab110

polysacc functionalize sulfate --fraction 0.5 --positions O6 --face 1 1 0 \
    --counterion sodium --charge-area outer -p slab110

polysacc export gromacs lammps --forcefield glycam06 \
    --cell 0 0 65 --position bottom --solvate --solvent-region above -p slab110

polysacc minimize slab110
```

`--cell 0 0 65` leaves x and y to the crystal and sets z. `slab110/recipe.yaml`
then holds the recipe above. Use `polysacc functionalize --help` and
`polysacc export --help` for every option.

## In the window

1. Start `polysacc studio`. On the page **Structure** choose Crystal,
   `cellulose I-beta`, cross-section **Surface slab**, surface `1 1 0`,
   width 4, layers 4. Under Length choose **Unit cells along the chain**, 4,
   and tick **infinite chains (bonded across the box)**.
2. On the page **Modifications** press **Add...**. Modification: sulfate
   half-ester. Amount: **Fraction of the sites in scope**, 0.5. Positions: O6.
   Crystal faces: `1 1 0`. Press OK. Set **Counterions for charged groups** to
   sodium and **Surface charge density per** to Smooth outer shape.
3. On page 4, **Force field and files**, tick **Fill a box with
   water**. Set **Water goes** to Only above the structure (along z). Under
   **Box lengths** tick z and enter 65. Set **Structure along z** to At the
   bottom of the box. Choose the force field GLYCAM06j-1 and tick GROMACS and
   LAMMPS.
4. The summary on the right shows the atoms, the box, the degree of
   substitution, the charge density of the sulfated face and any warning. The
   3D view shows the slab with the axes; press F5 if the view is not updated
   while editing.
5. File > Save project as, then Build > **Build and export** (Ctrl+B). To run
   the starter minimization: Build > Run the minimization in.

A recipe saved from the window and the recipe above give the same files.

## The files

[files/04_sulfated_110_slab/](files/04_sulfated_110_slab/) holds what this
recipe wrote, for comparison or to start from:

| File | What it is |
| --- | --- |
| `recipe.yaml` | the recipe |
| `slab110.log` | the log of the build, with warnings and citations |
| `slab110.pdb` | the structure, with the box |
| `slab110_functionalization.json` | every site that was modified |
| `gromacs/slab110.gro`, `slab110.top` | coordinates and topology |
| `gromacs/em.mdp`, `nvt.mdp`, `npt.mdp` | starter inputs: minimization, equilibration |
| `lammps/slab110.data`, `slab110.settings`, `in.min`, `in.nvt`, `in.npt` | data file, force-field settings, starter inputs: minimization, equilibration |
| `gromacs/minimize_gromacs.log`, `lammps/minimize_lammps.log` | what the programs printed in our run |

The force-field files themselves are not included; the topologies above
already carry every parameter the run needs.

## Checked

| Program | Starter minimization |
| --- | --- |
| GROMACS 2025.4 | steepest descent reached the force limit of the input (1000 kJ/mol/nm) in 256 steps; potential energy -2.398e4 kJ/mol |
| LAMMPS (10 Dec 2025) | conjugate gradient ran its 2000 iterations without an error; energy from 31498 to -15978 kcal/mol, largest force component from 92.8 to 6.4 kcal/mol/A |

The command-line steps above and the recipe give byte-identical topology and
data files.

## Running it

```
cd out/04_sulfated_110_slab/gromacs
gmx grompp -f em.mdp -c slab110.gro -p slab110.top -o em.tpr
gmx mdrun -deffnm em
```

In our run (GROMACS 2025.4 and LAMMPS, see "Checked" below) both starter
minimizations ended without an error. Then equilibrate: `nvt.mdp` first. For
constant pressure only the height of the box should change, because the x and y
lengths are those of the crystal lattice. For a slab `npt.mdp` is written that
way: semi-isotropic pressure coupling with no compressibility in x and y
(`pcoupltype = semiisotropic`, `compressibility = 0 4.5e-5`). The LAMMPS input
`in.npt` does the same with `fix npt ... z 1.0 1.0 1000.0`.
