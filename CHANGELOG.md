# Changelog

All notable changes to PolySacc Studio. Versions follow
[semantic versioning](https://semver.org/); dates are year-month-day.

## 0.7.1 (2027-01-01)

A correction release; the program is that of 0.7.0.

- Tutorial 18: in the commands of the page, `--seed 1` stood on `polysacc
  export`, which has no such option; it belongs on `polysacc build`. The
  release run of 0.7.0 found it when it ran the tutorials with the installed
  program. Version 0.7.0 was already on PyPI with the old page in its source
  archive, which is why this has a number of its own.
- A new test gives every command printed in the README, the pages under
  `docs/` and `website/`, the tutorials and the manual to the argument
  parser, so that an option that does not exist is found before a release.
  All other printed commands passed it.

## 0.7.0 (2027-01-01)

- Crystals of chitin: `chitin_alpha` (Sikorski, Hori, Wada, Biomacromolecules
  2009, 10, 1100; two antiparallel chains in the cell), `chitin_alpha_O6B`
  (the same with O6 in the less populated of its two positions) and
  `chitin_beta` (Nishiyama, Noishiki, Wada, Macromolecules 2011, 44, 950;
  parallel chains), from the coordinates deposited with the articles
  (`tools/make_chitin_data.py`). They are built, cut, turned, functionalized
  and exported through the same code as the cellulose crystals; the built
  crystals have the densities of the deposited files (1.456 and 1.471 g/cm3)
  and were minimized in GROMACS with CHARMM36 and in sander with GLYCAM06j-1.
  With GLYCAM06 they are written for AMBER only, as every structure with
  N-acetyl groups. All their hydrogens are the calculated positions of the
  deposited models. A crystal of alpha-chitin with both positions of O6 is
  not offered. Tutorial 17.
- Cross-sections sheet by sheet: `sheets` (`--sheets 3 4 4 4 3`,
  `--sheet-face`, `--sheet-shift`; "Chains in each sheet" on the page
  Structure) gives the number of chains in each layer of chains parallel to
  a face, for any crystal; each sheet lies about the middle and can be moved
  by whole chains. Any arrangement can be built this way.
- Ready-made cross-sections of cellulose I-beta: next to the two 36-chain
  ones, `fibril_18_hexagonal` (sheets of 2, 3, 4, 4, 3, 2) and
  `fibril_18_34443` (3, 4, 4, 4, 3), whose numbers of chains per layer are
  those of Kubicki et al., Sci. Rep. 2018, 8, 13983, and `fibril_24_hexagonal`
  (3, 4, 5, 5, 4, 3), which was laid out in this project and says so. None is
  taken from another program. In the window they are the list "Ready-made
  cross-section...". Tutorial 18.
- Projects in the window: File > Save project, Save project as and Open
  project (the former "recipe" entries; a project is a recipe file, as
  before), and the window opens the project worked on last when it starts
  without a file. Tools > Settings and `polysacc config --reopen-last no`
  switch that off.
- Tutorial 19: one project that uses most of the program (a bundle of
  oxidized fibrils, a chitin crystal and methylated chains in salt water, for
  GROMACS, NAMD, CHARMM and LAMMPS, with a figure), built in the window in
  two sittings. Its starter minimizations ran in GROMACS, NAMD and LAMMPS.
- Nanometres or angstrom. The window shows and takes every length in the
  unit chosen under View > Lengths in (also Tools > Settings, and
  `polysacc config --length-unit nm`); the choice is kept in the settings.
  A length in a recipe may be written with its unit (`thickness: 3.5 nm`,
  `padding: 12 A`; a number alone is angstrom, as before), and so may every
  length of the command line (`--face 1 1 0 3.5nm`, `--length 10nm`,
  `--padding 1.2nm`, `--bundle 7 4.8nm`). Nothing that is built or written
  changes: a recipe holds angstrom, and the files are in the units of their
  formats.
- The window has controls for the short forms of 0.6.0. On the page
  Structure every count shows the size it stands for (the thickness between
  two faces, the width and thickness of a slab, the length along the
  chains); a size typed there sets the count to the smallest one that
  reaches it. On the
  page System, "Bundle..." (also in the menu of a right click) puts several
  of the selected crystal side by side as pinned components.
- The window opens with a wider form (the pages Structure and Force field
  and files no longer need a sideways scroll bar at the first size), and the
  note on the cut-off has its own line.
- The screenshots of the manual and the website were taken again with this
  version. `CITATION.cff` lists the two chitin structures and the article
  behind the 18-chain cross-sections.

## 0.6.0 (2026-12-31)

- Sizes in angstrom: the thickness between two faces (`thickness`,
  `--face 1 1 0 35A`), the width and thickness of a slab (`span`,
  `thickness`) and the length of the chains (`length`, `--length`) can be
  given as lengths. The program takes the smallest number of layers, cells or
  residues that reaches the length and says so in the log.
- Named cross-sections of a crystal (`section`, `--section`; `sections:` in a
  crystal definition): for cellulose I-beta the 36-chain fibril with hexagonal
  and with diamond cross-section, each with its source. In the window they are
  in the menu "Add faces".
- Bundles: a crystal repeated side by side (`bundle` on a component,
  `--bundle COUNT SPACING`), hexagonal, square or in a row, all parallel or
  every second one turned over.
- Tutorial 16: a bundle of seven 36-chain fibrils of infinite chains in
  water, written with a named cross-section, a length and a bundle; the
  website (page Features) names the three.
- Fault corrected: a structure that was turned in a system of several
  components so that a periodic direction with bonds across the box was
  reversed (infinite chains along x turned by 180 degrees about y or z, or
  along z about x) kept, for each such bond, the image on the wrong side,
  which the CHARMM image patches are written from. The image now turns with
  the structure. A slab turned about x, its chains along x, was not affected.
- The source passes the type check with NumPy 2.6 as well (its stricter type
  information had stopped the check on GitHub; the tests were not affected).
- Manual and website: the pictures of the window were taken again with the
  current program, so that they show the tab Figure and the button
  "Figure...".
- License review: the comparison of the source with the reference codes was
  repeated for version 0.5.1 (23 of 14,183 lines in common, single lines of
  general use; no run of three consecutive lines). The turning of the camera
  uses the rotation of SciPy; the result is the same to rounding.
- Reference material: Nanopolysaccharide Builder was read for the comparison
  with other tools (`reference/FEATURES.md`, `reference/INVENTORY.md`); the
  comparison of the source with the reference codes, repeated with it, is
  unchanged.

## 0.5.1 (2026-12-27)

- Figures, the four faults left from the audit of 0.5.0:
  - labels no longer lie on each other: a label moves up or down by one or two
    lines, and a note counts those for which no free place was found;
  - the scale bar, the colour key and the axes are stacked when they are given
    the same corner;
  - a scale bar longer than the picture is left out with a note that says
    what length fits;
  - shadows together with ambient occlusion no longer print warnings of VTK
    (the picture was right before, and is compared in a test);
  - an XYZ file is divided into its molecules, so that its ions and water
    are known and can be chosen with `kind`.
- Manual: every key of the figure file with its default and purpose, every
  option of `polysacc figure`, how the periodic box is drawn, and the recipe
  keys and options that were not named (`min_exposure`, `face_depth`,
  `face_inset`, `--allow-overlap`, the long forms `--project` and `--output`).
- Tutorials 1 to 14: each page opens with a picture of its system, drawn by
  `polysacc figure` from a figure file in `docs/tutorials/figures/` (the
  batch of tutorial 7 shows its table of results instead), and has a section
  "What is written" with the files and the lines of the log.
- **The icon of the window.** The open window had no icon of its own: on
  Windows the title bar and the task bar showed the general icon of the
  system, and on Linux the window carried none (read from the windows of
  0.5.0 on both). The window now sets the icon of the program, and names its
  desktop file for Wayland; the desktop file of the AppImage names the class
  of the window. The release workflow checks that the picture is in the
  bundle and that the macOS application names an icon file that is there.
- The icon is also the logo and the tab icon of the website, at the top of
  the README, on the pages of the Windows installer, and on the first page
  and in the page heads of the manual.
- Manual: pictures of the pages Structure and Force field and files and of
  the settings of the force fields.

## 0.5.0 (2026-12-27)

- **Figures.** Pictures of a model for a paper, from the program that built
  it (`docs/FIGURES.md`, tutorial 15):
  - `polysacc figure FILE` draws a recipe, a structure file (PDB, GRO, CIF,
    XYZ) or a figure file as PNG, JPEG, TIFF, PDF, SVG or EPS, at a size in
    mm, cm, inches or pixels and a resolution in dots per inch, which is
    written into the file.
  - A **figure file** (YAML, `kind: figure`) describes a picture completely,
    so that it is drawn again when the model changes: layers of atoms chosen
    by kind, component, chain, residue, modification, position, crystal face,
    exposure, distance from another layer or region, each with a style (ball
    and stick, sticks, lines, spheres, a trace through the rings, filled
    rings, a molecular surface), a colour scheme (element, residue, chain,
    component, modification, position, face, charge, exposure, place along
    the chain) with the colours of Okabe and Ito as default, opacity and
    labels; camera along an axis, a box vector or a crystal face; materials,
    ambient occlusion, shadows, black edges, fading with depth; periodic
    images, molecules made whole, a cutting plane; hydrogen bonds by a stated
    rule (3.5 A and 30 degrees by default); title, panel letter, scale bar,
    colour key, axes, box lengths, measurements, free text and arrows, all in
    points at the final size; several views in one picture; five presets.
  - PDF, SVG and EPS hold the model as shapes that can be edited (circles,
    lines, polygons) where the look allows it, and otherwise as a picture
    under vector text; the program says which.
  - The window has a tab **Figure** that shows the image exactly as the file
    will be, with pages for layers, view, look, notes and image, the figure
    file as text, and dragging to turn the model. "Save image" of the 3D
    view became "Figure...", which opens the tab with that view.
  - A movie of the turning model (GIF, numbered frames, MP4 with imageio) and
    the geometry for other programs (glTF, OBJ, VRML, X3D; a PDB file with
    the layers as chains).
  - Drawing needs the optional install `polysacc[gui]`, which now names
    Pillow. New package `polysacc.draw`.
  - The feature was audited before the release by a code review and by
    testers of the tab and of the command; the faults they found are
    corrected and have tests (`tests/test_figure.py`,
    `tests/test_figure_draw.py`).
- Manual: a chapter "Figures for papers and talks", the earlier chapters
  name the figures where they belong, and a new picture on the first page
  (`docs/manual/figures/cover.yaml`). Website: a page Features, a fuller home
  page and first steps.
- Installers: a bundle built where mypy is installed no longer fails when it
  draws (PyVista loads its mypy plug-in whenever mypy is found); the
  development tools are left out of the bundle.
- Starter inputs for equilibration for LAMMPS (`in.nvt`, `in.npt`), CHARMM
  (`charmm_nvt.inp`, `charmm_npt.inp`) and NAMD (`namd_nvt.conf`,
  `namd_npt.conf`), written for every structure with a box, as GROMACS and
  AMBER already had: 100 ps at constant volume, then 100 ps at constant
  pressure, at 300 K with a time step of 2 fs and the bonds to hydrogen held
  fixed. Each reads what the step before it wrote. For a surface slab only
  the height of the box changes at constant pressure. The commands and the
  settings are in `docs/EXPORT.md`, "Equilibration after the minimization".
- **Corrected: CHARMM input of a system with two components whose chains
  are bonded across the box** (two surface slabs, since 0.4.0). Both
  components number their chains alike, the segment names of the CHARMM
  files repeated, and CHARMM applied the bonds across the box of the first
  component twice and those of the second not at all: wrong energies at the
  start (found by the comparison of the engines on the new fourth system).
  Chains whose name is taken are now called `S` and their number in the
  system. NAMD, GROMACS, LAMMPS and AMBER files were not affected, nor were
  structures of one component.
- Systems of several components: a box length that is not given, along a
  direction in which no component is periodic, is fitted to the pinned
  components: what they span plus `box.padding` (10 A by default) on each
  side. Tutorial 13 no longer types the height of its box. A typed length
  is used as before.
- The components lie inside the box: a periodic component is centred along
  its periodic directions (it kept the coordinates it was built with, a few
  angstrom to one side), and a copy placed at random lies wholly inside the
  box where it fits (only its centre did). **The files of an existing
  recipe of a system with a seed differ from those of 0.4.2**; they are as
  valid. Recipes of one structure are not affected.
- Tutorial 13 has slabs of five unit cells (four before), so that its chains
  stay clear of their own periodic images: 21,956 atoms, box 51.90 x 47.73
  x 109.92 A.
- Each molecule is checked against its own periodic image. A box can be
  wide enough for the cut-off and still too small for a long chain in it:
  a molecule whose extent along a periodic direction plus the cut-off
  exceeds the width of the box there is named in a warning, with the
  component it belongs to and the width that would do. A chain or
  polysaccharide that fits as it lies but would meet its image when it
  turns is named as well. Chains bonded to their own image, water and ions
  are not looked at (`polysacc.export.molecule_image_problems`).
- `validation/`: a fourth reference system for the comparison of the
  engines, a system of several components: two sulfated (110) surfaces,
  three chains of methyl cellulose, water and sodium between them (35,100
  atoms; `tools/engine_energies/slabs_with_chains.yaml`). The figures are
  drawn with colours that stay apart for readers with a colour-vision
  deficiency, a line style for each engine and black text, as PNG and PDF.

## 0.4.2 (2026-12-26)

- **Undo** (Ctrl+Z) and **Redo** (Ctrl+Y) in the menu Edit take back and
  make again the changes of the form, up to 100 steps; changes that follow
  each other within 0.4 s are one step. Opening or starting a recipe is
  where undo ends.
- A right click gives a menu also in the list of modification steps (Edit,
  Duplicate, Move up, Move down, Remove, Add), in the lists of backbone
  units and side chains of a polysaccharide (Change, Remove, Add), and on a
  component in the tab Layout (the menu of the list of components). The
  steps have a button **Down** and can be duplicated.
- A build for the live display that is no longer wanted is stopped: a change
  of the form ends the build of the older form at its next step (it ran to
  its end before, and the display of a large system lagged behind by a whole
  build), and closing the window no longer waits for it. An export that is
  writing files is still waited for. In the library, `polysacc.core.cancel`
  (`stoppable`, `checkpoint`, `Cancelled`) does this; the command line is
  not changed.
- A new pinned component next to one that is periodic along z (a fibril, a
  periodic crystal) is put beside the others along x, or along y, with the
  same gap of 10 A; it was left inside them with a message. Only where every
  direction is taken does the message remain.
- The dialogs for a backbone unit and a side chain stay open when the unit
  is left empty and say that it is needed; the entry made a recipe that
  could not be read.
- The release workflow publishes a release when the tutorials have passed
  with the installed program on Linux and Windows. The macOS disk image is
  attached when its build and tutorials have passed too; when GitHub has no
  macOS runner, as on 2026-12-26, the release appears without it, says so in
  its notes, and "Re-run failed jobs" adds the image later. The first
  two runs for this version found no macOS runner and published nothing.
- The window, for a system: a tab **Layout** beside the 3D view draws the
  box and the components as rectangles, seen along x, y or z; a pinned
  component is moved by dragging its rectangle, and the distances between
  neighbours are shown. Adding a component leaves the page System in front
  (it went to the page Structure). A new pinned component is put 10 A above
  the others instead of into them, and the box grows to hold it. A box
  length that contradicts a periodic component is corrected instead of being
  reported as an error.
- Components are named by the user: after adding or duplicating one the
  cursor is in its name, a name is made one a recipe takes, and a name that
  is taken gets a number (it was refused without a word). A right click on
  a component lists Rename, Design, Duplicate, Move up, Move down, Remove
  and Add; F2 renames and Del removes. A button **Down** is beside **Up**.
- Closing the window with unsaved changes asks **Save**, **Discard** or
  **Cancel**; the earlier question was easy to answer the wrong way round,
  and the window then stayed open. **New**, **Open** and **Open recent**
  ask the same question; they discarded the changes before.
- Faults found in a test of the window by three testers, corrected:
  - a recipe with a seed above 2147483647 was half loaded, and saving then
    wrote the old form into that file; a recipe is now refused before
    anything is changed, and a file that is not text is named as such;
  - a settings file that could not be read was written over, losing the
    force-field directories; it is left alone now;
  - values of a recipe were changed without a word on saving from the
    window. The number fields now hold six decimals and show as many as the
    value has; a cut-off for each engine, CHARMM and NAMD both listed, the
    order of the engines and an empty list of structure files are kept. A
    value outside the range of a field is still changed: opening such a
    recipe says so in the log and marks the recipe as changed;
  - **Check the recipe** said "valid" for a recipe whose files cannot be
    written (force-field files not found, parameters missing); it now says
    so. A build that is refused at the force field no longer leaves the
    structure file behind (`polysacc run` as well);
  - with "Update while editing" off, the summary said "up to date" for a
    form changed during the build;
  - closing during a build froze the window; it is hidden at once now and
    only an export that is writing files ends out of sight;
  - a fault of the program in a build left "updating..." for ever; it is
    reported with its text;
  - removing every component left a system without components; renaming or
    removing a pinned component left regions that named it; a copy of a
    pinned component lay in its original; components added quickly, or
    renamed before they were built, landed in each other; the plan went
    empty when a component left the box; a drag in the 3D view started from
    an older build and fixed all three directions; selecting a component
    marked the recipe as changed and rebuilt it; a new recipe kept the box
    of the last system; work on one structure was lost on going back to the
    system;
  - check, export, the minimizations, New and Open stay disabled while a run
    is in progress; the page shortcuts bring a folded form back; a failure
    to save the picture of the view is reported; a recent file that is gone
    leaves the list; a step that is added is selected.
- The pictures of the window in the manual and on the website are of this
  version, drawn at twice the size of the screen (3000 pixels wide).
- `validation/`: the single-point energies and the starter minimizations in
  GROMACS, LAMMPS, NAMD, CHARMM and sander, run again on 2026-12-26, with
  the scripts that run them, extract the energies and draw the figures, and
  the tables (`validation/README.md`). GROMACS is also run with `emtol = 10`
  for the figure of the minimizations: its starter file ends at 1000
  kJ/mol/nm, after 8 to 503 steps, while the energy still falls. The full run directories are not in
  the repository. The table of `docs/EXPORT.md` has the chain in water as
  it is built now (4741 atoms).
- The release workflow publishes the release itself, as the latest and with
  the section of the changelog as its notes; it made a draft before.
  Its Windows job failed at a checksum tool that Git Bash does not have;
  corrected.
- The automated checks on GitHub had stopped at the type check, because the
  packages of the window are not installed there, and the tests did not run
  there; the type check has its own job now.

## 0.4.1 (2026-12-23)

- The window: what is built, one structure or a system of several
  components, is now the first choice on page 1 (it was a tick on a fifth
  page). For a system the page System comes second, before Structure and
  Modifications; for one structure it is not shown. The structure the form
  holds becomes the first component. A component that is added is shown on
  the page Structure at once, so that you choose what it is, and the pages
  Structure and Modifications have a box that says which component they
  show and switches to another. Recipes and the files written are unchanged.
- The manual has the pictures of the window as it is now.

The installers of this version were not run on clean systems: the builder,
the recipes and the files written are those of 0.4.0, which were run
(below); only the window differs, and its automated tests pass.

## 0.4.0 (2026-12-23)

- Systems of several components: a recipe with `components` builds several
  structures into one box (`docs/COMPOSER.md`). Each component has its own
  `structure` and `functionalize`; it is pinned at a position and rotation,
  or a number of copies are placed at random in the whole box or in a range
  of z (`z`, `between`, `above`, `below`). No two atoms of different
  components are closer than a tolerance (2.0 A, after Packmol); a build
  that cannot keep it stops and names the components. Copies of a component
  with anything random in it are built anew, each with its own random
  numbers. The placing is built in; `placement: {packer: packmol}` hands the
  components that are not pinned to Packmol.
- `solvate.within` limits the solvent of such a system to a region.
- `ions`: salt by concentration or number, and the fewest ions that bring
  the total charge to zero, in the places of solvent molecules; also for a
  recipe with one structure.
- The window: page 5, System. Components are added by dragging a kind into
  the list or the 3D view; pages 2 and 3 design the component that is
  selected; a pinned component is placed by typing or, with "Move
  component", by dragging it in the 3D view (Shift turns it); components
  that overlap are marked and still shown. The 3D view can colour by
  component.
- Tutorials 13 (two charged surfaces with water, ions and chains between
  them) and 14 (several chains in salt water).
- A website with the instructions, tutorials and screenshots is built from
  the repository (`website/`, `mkdocs.yml`, `.github/workflows/pages.yml`).

### Checked

Tutorial 13 (GLYCAM06j-1): GROMACS 2025.4 reads the files and the starter
minimization converges in 337 steps; LAMMPS runs its minimization to the
end. Tutorial 14 (CHARMM36): GROMACS converges in 1,173 steps without a
warning of grompp; NAMD 3.0.3 runs its 1,000 steps. The same slab system
with 12 chains was placed by Packmol 100.4.0 in under two seconds.

### Checked after the release (2026-12-23)

With `packaging/install_test.sh` as for 0.3.0: an empty home directory, a
search path of the system alone, the force-field files as a user downloads
them (CHARMM36, GLYCAM06j-1 and the AmberTools water files).

| System | What ran | Result |
| --- | --- | --- |
| Ubuntu 24.04, Debian 13, Fedora 43: bare container images, no Python | AppImage and `.tar.gz`; the fourteen recipes; the command-line steps of every tutorial that has them | passed; the same atom counts on every system, as in the tutorial pages |
| Ubuntu 24.04 with the base display libraries added | the window, offscreen, from the `.tar.gz` and from the AppImage | started and stayed open |
| Windows 11: the installer, silent, for the current user with the search-path entry; then a search path of Windows alone | the fourteen recipes; the command-line steps; the window, offscreen; the uninstaller | passed; the uninstaller removed the program and its entry on the search path |

Limits: the files tried were built from the source of the tag on this
computer (Windows) and in an Ubuntu 24.04 container (Linux), as the workflow
builds them; they are not the files attached to the release. The Windows run
was on a computer with the development tools installed, with the environment
stripped. Tutorial 5 ran with the built-in lattice in these runs. The macOS
disk image has not been tried.

Packmol 100.4.0, from the development environment with version 0.4.0:
tutorial 5 with its water placed by Packmol (11,335 atoms, net charge 0),
and the slabs of tutorial 13 with twelve chains placed by Packmol (17,710
atoms, net charge 0, smallest distance between components 4.59 A).

The pictures of the window in the manual and on the website were taken
again with 0.4.0 after the tag; the manual in the tagged source still has
those of 0.3.0 and of the development version.

## 0.3.1 (2026-12-23)

- The window: while the form is folded away (F9, or the largest 3D view,
  F11), the names of its pages stay in a row above the view; a click on one
  brings the form back at that page.
- The Windows uninstaller takes the installation directory off the search
  path again (it stayed there in 0.1.0 to 0.3.0).
- `packaging/install_test.sh` runs every tutorial (it left out those numbered
  10 and above) and, on Windows, ends the window it started.

## 0.3.0 (2026-12-21)

- Polymer generator: a polysaccharide is described by the units of its
  backbone (with shares, placed at random, in blocks or in turn), the number
  of units, and its side chains (a fraction of the residues, a number, or
  exact residues; random or evenly spaced; a smallest spacing; branches on
  branches), and the sequence is written from that, the same for the same
  seed. Recipe type `polymer`, `polysacc build polymer`, and a third
  structure type in the window where units are put together from lists and
  buttons. Thirteen named polysaccharides with numbers from the literature
  (`polysacc list polysaccharides`). See `docs/POLYMERS.md`.
- Glucosamine (CHARMM36 only): the ammonium form `DGlcpN` (alpha and beta,
  charge +1) and the neutral amine `DGlcpN0` (beta), for chitosan chains with
  any mix of the two and N-acetylglucosamine.
- L-arabinofuranose (`LAraf`, alpha and beta), the first five-membered ring,
  with linkages from it to positions 2, 3, 4 and 6 of a pyranose and to O5 of
  another arabinofuranose, in both force fields. Modifications on a furanose
  are refused.
- **CHARMM36 now reads a fifth file, `par_all36_cgenff.prm`,** from the same
  `toppar` directory. It is part of the same release; a directory that was
  unpacked from the archive has it.
- Sequences can be written back in the short form (`format_sequence`).
- `polysacc build chain` and `build polymer` take `--counterion ION` for
  molecules whose residues carry the charge themselves; the window keeps
  counterions that are chosen without a modification step (it dropped them
  before).
- Three more tutorials (10 to 12): a dextran from the named polysaccharide,
  an arabinoxylan from backbone and side chains, a chitosan chain with
  chloride counterions. Each was minimized in GROMACS as written.
- The manual has a section on the polymer generator.

- Methyl glycosides: a sequence that ends in `-OME` instead of `-OH` has a
  methyl group on O1 of the reducing end, with complete topologies in
  CHARMM36 (patch `1BOME` or `1AOME`, by the orientation of O1) and in
  GLYCAM06j-1 (residue `OME`; the AMBER files agree with the same molecule
  built by tleap). The methyl group at O1 was CHARMM36 only before. The end
  group is not counted in the degree of substitution.

- The release workflow uploads the Python package to PyPI (trusted publisher;
  `packaging/README.md`).

### Checked after the release (2026-12-22)

With `packaging/install_test.sh` as for 0.1.0: an empty home directory, a
search path of the system alone, the force-field files as a user downloads
them (CHARMM36, GLYCAM06j-1 and the AmberTools water files).

| System | What ran | Result |
| --- | --- | --- |
| Ubuntu 24.04, Debian 13, Fedora 43: bare container images, no Python | AppImage and `.tar.gz`; the twelve recipes; the command-line steps of every tutorial that has them | passed; the same atom counts on every system, as in the tutorial pages |
| Ubuntu 24.04 with the base display libraries added | the window, offscreen, from the `.tar.gz` and from the AppImage | started and stayed open |
| Windows 11: the installer, silent, for the current user; then a search path of Windows alone | the twelve recipes; the command-line steps; the window, offscreen; the uninstaller | passed, with one fault: the uninstaller left the installation directory on the search path (corrected in 0.3.1) |

Limits: the files tried were built from the source of the tag on this
computer (Windows) and in an Ubuntu 24.04 container (Linux), as the workflow
builds them; they are not the files attached to the release. The script used
was the corrected one of 0.3.1, since the one of the tag leaves out
tutorials 10 to 12. The Windows run was on a computer with the development
tools installed, with the environment stripped. Tutorial 5 ran with the
built-in lattice. The macOS disk image has not been tried. Tutorials 10 to
12 were minimized in GROMACS from the development environment, not from an
installed copy.

## 0.2.0 (2026-12-21)

More residues for molecules built from a sequence, a search for starting
torsions, and two corrections of residue templates. Cellulose crystals,
functionalization and the exporters are as in 0.1.0: the files written for
the nine tutorials are unchanged (the automated tests compare them), so the
tutorials were not run again on clean systems.

- Seven more residues for molecules built from a sequence, each with complete
  topologies in CHARMM36 and GLYCAM06j-1: alpha- and beta-L-fucose, alpha- and
  beta-L-rhamnose, N-acetyl-alpha- and -beta-D-galactosamine, and
  alpha-L-iduronate (`docs/BUILDER.md`). Their three-letter names in PDB
  files (FUC, FUL, RAM, RM4, A2G, NGA, IDR) were checked against the PDB
  Chemical Component Dictionary.
- Torsion search for molecules built from a sequence
  (`TorsionSearch`, `structure.torsion_search`, `--torsion-search`, and a box
  on the Structure page): where the torsions of the linkage definitions bring
  residues too close, the linkages are turned by the smallest step that
  separates them, the same turn for every linkage of the same kind. Chondroitin,
  dermatan, 2'-fucosyllactose and beta-(1->4)-galactan, which started with
  contacts of 0.5 to 1.6 A, are built without contacts. Nothing is random, and
  sequences without contacts are built as before.
- Fixed: the template of N-acetyl-alpha-D-glucosamine (`aDGlcpNAc`) had bonds
  of 1.0 A in its acetyl group and its carbonyl oxygen 1.62 A from O3, from
  placeholders in the internal-coordinate table of the CHARMM36 residue. The
  placeholders are now filled from the table of the beta anomer. Topologies
  were not affected; a minimization corrected the geometry.
- Fixed: the carboxylate groups of the six uronate templates (glucuronate,
  galacturonate, iduronate, mannuronate, guluronate) had the bond lengths of
  the internal-coordinate tables of the CHARMM36 residues, which are those of
  a hydroxymethyl group (C6-O61 1.416 A, C6-O62 1.094 A). They now have the
  equilibrium values of the CHARMM36 parameter file (C-O 1.260 A, O-C-O 132
  degrees). The bond energy of a glucuronate as built falls from 29 to 2
  kcal/mol in CHARMM36 and from 36 to 2 in GLYCAM06j-1. Topologies were not
  affected. The carboxylate group added to cellulose by functionalization is
  a separate definition and is unchanged.

## 0.1.0 (2026-12-21)

The first release. Validated for cellulose; installers for Windows and Linux
were tried on clean systems, the macOS disk image has not been tried yet.

### Structures

- Cellulose Iα, Iβ, II and III_I crystals from the published unit cells:
  finite crystals and nanocrystals with chosen faces and cross-sections,
  fibrils with chains bonded across the box, and bulk crystals.
- Surface slabs of a named face, turned so that the face normal is along z
  and the chains along x.
- Single chains and branched molecules from a sequence, for fifteen
  monosaccharides. Only cellulose is validated; the others are parked.

### Functionalization

- Sulfate half-ester, carboxylate, acetyl, methyl, amine and phosphate
  groups (each only at the positions for which the force field has documented
  parameters), by hydroxyl position, crystal face, surface or bulk, and chain end.
- Amounts as a degree of substitution, a surface degree of substitution, a
  count, or a surface charge density; random with a seed, blockwise or
  uniform.
- `surface_ds` in a step that names crystal faces is counted over the surface
  residues of those faces only; the log, the step dialog and the help say so,
  and the report gives the value over the whole surface and on the named faces.
  (Earlier development versions counted over the whole surface.)
- Random coils for molecules built from a sequence (`structure.coil`,
  `polysacc build chain --coil`, "random coil" in the window): the torsions
  of every linkage are drawn within a spread about those of its definition,
  the chain avoids itself, and the seed decides the coil.
- Counterions, a report of every modified site, and the surface charge
  density per accessible area, per outer area, or per area of the faces that
  carry the groups.

### Force fields and export

- CHARMM36 carbohydrates and GLYCAM06j-1, read from the user's own copy of
  the files and checked by checksum. A topology with a missing parameter is
  refused.
- Files and starter inputs for GROMACS, CHARMM, NAMD, AMBER and LAMMPS.
- Water at a set density, on all sides, above or below a slab, or as a layer
  of a set thickness; placed on a lattice or by Packmol. A simulation cell of
  set size with the structure at the centre, bottom or top.
- A warning when a box is narrower than twice the cut-off.
- GROMACS `npt.mdp`: z-only pressure coupling for slabs; Parrinello-Rahman for
  other structures with infinite chains (the earlier anisotropic c-rescale
  input was refused by GROMACS).

### Programs

- Command line: `polysacc build`, `functionalize`, `export`, `run`
  (recipes and batch sweeps), `minimize`, `list`, `config`.
- Window: `polysacc studio`, with the 3D view, live summary, settings and
  the starter minimization.
- Manual (`docs/manual/`) and nine tutorials (`docs/tutorials/`).
- Installer build (`packaging/`): Windows installer, macOS disk image, Linux
  AppImage; attached to releases by a workflow, with `SHA256SUMS.txt`. The
  installers are not code-signed.
- The Linux bundle is built with the display libraries of Qt present, so that
  it holds the X11 and Wayland plugins and `libxcb-cursor`; a bundle built
  without them had no display plugin and its window could not start.
- A window that cannot load Qt names the library that failed, instead of
  saying that PySide6 is not installed.

### Checked before the release (2026-12-21)

With `packaging/install_test.sh`: an empty home directory, a search path of
the system alone, the force-field files as a user downloads them.

| System | What ran | Result |
| --- | --- | --- |
| Ubuntu 24.04, Debian 13, Fedora 43: bare container images, no Python, nothing installed | AppImage and `.tar.gz`; the nine recipes; the command-line steps of every tutorial | passed; atom counts as in `docs/tutorials/README.md` |
| the same, with the base display libraries added | the window, offscreen and on an X11 display | started and stayed open |
| Ubuntu 24.04 with the GROMACS package of the distribution | starter minimization of tutorial 1 | ended without an error |
| Ubuntu 22.04 | AppImage | does not start: the bundle needs glibc 2.38 or newer |
| Windows 11: the installer, silent, for the current user; then a search path of Windows alone | the nine recipes; the command-line steps; the window, offscreen; the uninstaller | passed; the uninstaller left nothing |

Limits of these checks: the Windows run was on a computer that has the
development tools installed, with the environment stripped, not on a fresh
Windows; the release workflow repeats it on fresh runners for the CHARMM36
tutorials. The Linux files tried were built in an Ubuntu 24.04 container
from this source, as the workflow builds them. Tutorial 5 ran with the
built-in lattice, since Packmol is not part of a clean system. The macOS disk
image has not been tried.
