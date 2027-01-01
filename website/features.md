# Features

What the program does, stage by stage. Each part links to the page that
explains it in full; the [manual](manual/polysacc_manual.pdf) has everything
in one document.

## At a glance

| Stage | What you get |
| --- | --- |
| [Build](#structures) | cellulose and chitin crystals, fibrils, surfaces and bulk crystals; chains and branched polysaccharides from a sequence; whole polysaccharides from a description |
| [Functionalize](#chemical-groups) | sulfate, carboxylate, phosphate, amine, acetyl and methyl groups at chosen positions, faces and amounts, with counterions |
| [Compose](#systems-of-several-components) | several structures in one box, with water in a chosen region, salt and neutralizing ions |
| [Parameterize](#force-fields) | CHARMM36 carbohydrates or GLYCAM06j-1, read from the original files; nothing guessed |
| [Export](#simulation-files) | matched topology and coordinates for GROMACS, CHARMM, NAMD, AMBER and LAMMPS, with starter inputs |
| [Draw](#figures) | pictures for papers and talks as PNG, JPEG, TIFF, PDF, SVG, EPS; movies and 3D model files |
| [Repeat](#recipes-and-reproducibility) | one recipe file and a seed give the same files in the window, on the command line and from Python |

## Structures

**Cellulose crystals.** Built from the published diffraction structures of
cellulose Iα, Iβ, II and III_I. The cross-section is set by the crystal faces
you name and the number of chain layers between them, or by unit cells.
Sizes can also be given in ångström (a thickness between two faces, the width
of a slab, the length of the chains); the program takes the smallest whole
number of layers or residues that reaches them and says what it built. Any
cross-section can also be written sheet by sheet, as the number of chains in
each sheet (`sheets: {hkl: [1, 0, 0], chains: [3, 4, 4, 4, 3]}`), and fibrils
of 18, 24 and 36 chains are ready-made (`section: fibril_18_34443`): the
36-chain ones follow published figures, the two 18-chain ones the numbers of
chains per layer of Kubicki et al. 2018, and the 24-chain one was laid out in
this project; each definition says which
([tutorial 18](tutorials/18_fibril_18_chains.md)). Lengths can be written and
shown in ångström or nanometres (`thickness: 3.5 nm`; View > Lengths in, in
the window); the window shows the size beside every count and takes a size
typed there.

| Model | What it is | Use it for |
| --- | --- | --- |
| Nanocrystal | a finite rod with side faces and two ends | a particle in water; chain ends matter |
| Fibril | the same cross-section with infinite chains, periodic along the chain axis | side faces without end effects |
| Surface slab | one crystal face as a surface, periodic in both directions along it | adsorption, interfaces, water on a face |
| Bulk crystal | periodic in all three directions | properties of the crystal itself |

**Bundles.** One line repeats a crystal side by side at a spacing you give,
in a hexagonal or square pattern or in a row, all parallel or every second
one turned over: the fibrils of a fibre, or crystallites next to each other.
[Tutorial 16: a bundle of seven fibrils in water](tutorials/16_fibril_bundle.md)

![Seven fibrils of 36 chains in water, seen down the chains](tutorials/figures/16_fibril_bundle.png){ width="60%" }

**Chitin crystals.** α-chitin (two antiparallel chains in the cell; Sikorski
et al. 2009) and β-chitin (parallel chains; Nishiyama et al. 2011), from the
deposited structures, built, cut, functionalized and exported like the
cellulose crystals. α-chitin comes with either of the two positions found for
its O6.
[Tutorial 17: a nanocrystal of α-chitin](tutorials/17_chitin_nanocrystal.md)

![A nanocrystal of alpha-chitin down its chains and from the side](tutorials/figures/17_chitin_nanocrystal.png){ width="70%" }

Any crystal can be turned so that a chosen face looks along z. Unit-cell
dimensions and densities of the built crystals are tested against the
published values.

**Everything at once.**
[Tutorial 19](tutorials/19_everything.md) builds one project with most of
the above and of what follows: oxidized fibrils in a bundle, a chitin
crystal and methylated chains in salt water, for three programs, saved in
the window and opened again.

![Three fibrils, a chitin crystal and four chains in salt water](tutorials/figures/19_everything.png){ width="70%" }

**Molecules from a sequence.** A chain is written as a sequence such as
`DManpa1-6[DManpa1-3]DManpb1-4DGlcpb1-OH`: linear or branched, of any length,
straight or as a random coil, with a free reducing end or a methyl glycoside.
Twenty-seven residues are defined: glucose, galactose, mannose, xylose,
fucose, rhamnose, arabinofuranose, N-acetylglucosamine and
N-acetylgalactosamine, glucosamine, and the uronates of glucose, galactose,
mannose, gulose and idose. Where the starting torsions of a branched sequence
make atoms overlap, a torsion search finds a free shape.
[The sequence notation](reference/BUILDER.md)

**Polysaccharides from a description.** Name the units of the backbone, the
number of residues and the side chains with how often they occur; the program
writes the sequence, at random with a seed or evenly spaced. Thirteen
polysaccharides come with numbers from the literature: dextran, amylopectin,
glycogen, pullulan, laminarin, barley β-glucan, guar and locust bean
galactomannan, konjac glucomannan, glucuronoxylan, homogalacturonan and two
alginates. [The polymer generator](reference/POLYMERS.md)

## Chemical groups

| Group | Charge | Positions with parameters |
| --- | --- | --- |
| Sulfate half-ester | −1 | O2, O3, O6; chain ends (CHARMM36) |
| Carboxylate (oxidized C6, as after TEMPO oxidation) | −1 | O6 |
| Phosphate monoester, three protonation states | 0, −1, −2 | O2, O3 (CHARMM36 only) |
| Amine | 0 | O6 (CHARMM36 only) |
| Acetyl ester | 0 | O2, O3, O6 |
| Methyl ether | 0 | O2, O3, O6 |

**Where.** By hydroxyl position, on one crystal face or on all, on the
surface or in the interior, on the reducing or the non-reducing end, or at
sites you name or pick in the 3D view.

**How much.** A degree of substitution, a degree of substitution counted over
the surface residues only, a fraction of the sites in scope, a number of
groups, or an exact list of sites; placed
at random with a seed, in blocks, or evenly. Several kinds of group go on one
structure in steps; no site is used twice and groups that would clash are
left out and counted.

**What is reported.** Every modified site, the degree of substitution
reached, the content in mmol per kg, the net charge, and the surface charge
density per accessible area and per outer area. Counterions (sodium,
potassium, calcium, chloride) neutralize the structure.
[Tutorial 3: a sulfated nanocrystal](tutorials/03_sulfated_cnc.md)

## Systems of several components

Surfaces, crystals and chains in one box, each built and modified on its own:

- a component is pinned at a position, or a number of copies are placed at
  random without overlaps;
- a crystal is repeated as a bundle, each copy built and modified on its own;
- the box is given or fitted to the pinned components with a padding;
- water fills the box or only a region you name, such as the gap between two
  surfaces;
- salt at a concentration and neutralizing ions take the places of water
  molecules;
- every box width is checked against the cut-off, and every molecule against
  its own periodic image.

In the window the components are rectangles that are dragged into place on
the tab Layout. [How systems are put together](composer.md)

## Force fields

| Force field | Simulation programs | Water |
| --- | --- | --- |
| CHARMM36 carbohydrates | GROMACS, CHARMM, NAMD, LAMMPS | TIP3P (CHARMM form); SPC, SPC/E and TIP3P-PME with a warning |
| GLYCAM06j-1 | AMBER, GROMACS, LAMMPS | TIP3P, with the water and ion files of AmberTools |

Atom types, charges and parameters are read from the force-field files you
download from their authors. A structure with a missing parameter is refused
and the report names the atoms; no value is filled in. Charges are summed for
every residue and for the system, and parameters of the two families are
never mixed. You can supply a parameter file of your own for a group that has
no published values. [Force fields](reference/FORCEFIELDS.md)

## Simulation files

| Program | Files written |
| --- | --- |
| GROMACS | `.top`, `.gro`, `em.mdp`, `nvt.mdp`, `npt.mdp` |
| CHARMM and NAMD | `.psf`, `.crd`, `.pdb`, `.rtf`, `.prm`, inputs for minimization, NVT and NPT |
| AMBER | `.prmtop`, `.inpcrd`, `min.in`, `nvt.in`, `npt.in` |
| LAMMPS | `.data`, `.settings`, `in.min`, `in.nvt`, `in.npt` |

- Bonds across the box are written for infinite chains, so a fibril or a
  slab is one periodic network.
- The structure itself is written as PDB, GRO, CIF or XYZ.
- `polysacc minimize`, or the menu Build of the window, runs the starter
  minimization in a program installed on your computer, also inside the
  Windows Subsystem for Linux.
- The written files were minimized in all five programs, and single-point
  energies agree across programs for the same force field. The scripts and
  tables are in the folder
  [validation](https://github.com/kuroonai/PolySacc-Studio/tree/main/validation).

[Written files](reference/EXPORT.md)

## Figures

![A sulfated nanocrystal seen down the chains and from the side](img/cover.png)

A figure is a small text file next to the recipe, drawn by `polysacc figure`
or on the tab Figure of the window, the same each time.

| | |
| --- | --- |
| Formats | PNG, JPEG, TIFF at a stated size in mm and resolution in dpi; PDF, SVG, EPS with text and lines as vector shapes; a transparent background |
| Layers | selections by kind, chain, residue, group, hydroxyl position, crystal face, surface or interior, distance from another layer, or a region; each with its own look |
| Looks | ball and stick, sticks, lines, spheres, a trace through the rings, filled rings; van der Waals, solvent-accessible and solvent-excluded surfaces |
| Colours | by element, residue, chain, component, group, position, crystal face, partial charge, exposure; palettes that stay apart for colour-blind readers |
| Marks | hydrogen bonds, the box, crystal axes, labels, distances and angles, a scale bar, a colour key, panel letters, free text and arrows |
| Views | along a box direction or the normal of a crystal face (hkl); several views in one picture; kept views |
| Light | matte, glossy, flat, or flat colours with black edges; ambient occlusion, shadows, fading with depth |
| Beyond images | a turning movie (GIF, numbered frames, or MP4 with the package imageio), and the model as glTF, GLB, OBJ, VRML or X3D for other programs |

Five presets (`publication`, `diagram`, `presentation_dark`, `surface`,
`rings`) give a whole look to start from. A figure can also be drawn from a
structure file (PDB, GRO, CIF, XYZ), such as the last frame of a simulation.
[Figures](reference/FIGURES.md) · [Tutorial 15](tutorials/15_figures.md)

## The window

`polysacc studio` opens a form with one page for each stage, and next to it:

- a **summary** that follows every change: atoms, box, degree of
  substitution, charge, and whether the force field is complete, before
  anything is written;
- a **3D view** with picking of atoms, residues, chains and crystal faces,
  measurements, and "use in a modification step" for what is selected;
- the tab **Layout** for the components of a system and the tab **Figure**
  for pictures;
- undo and redo, menus on a right click, and settings for the force-field
  directories and the simulation programs.

Everything the window does is also a command. [The window](reference/GUI.md) ·
[Screenshots](screenshots.md)

## Recipes and reproducibility

- A build is one YAML file. The window saves it and `polysacc run` reads it.
- The same recipe and seed give the same files on Windows, macOS and Linux.
- `--dry-run` checks a recipe and lists what would be written.
- `--set structure.dp=10,20,40` runs a batch and writes one table of the
  results.
- Every run writes a log with the version, the inputs, the seed, the
  warnings and the citations for the structures and force fields used.

[Command line](reference/CLI.md)

## Limits

- Crystals and surfaces exist for cellulose only. Other polysaccharides are
  built as single molecules and are not validated beyond complete, neutral
  topologies.
- CHARMM36 and GLYCAM06j-1 are the two force fields; GROMOS 56A6_CARBO is not
  supported.
- Phosphate at O6, the protonated amine and the protonated carboxylic acid
  have no published parameters in these files and are refused.
- The program writes the inputs and can run the minimization; equilibration
  and production are yours to run. Figures show one structure, not a
  trajectory.
