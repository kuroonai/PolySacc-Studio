# The graphical interface

`polysacc studio` opens PolySacc Studio's window; `polysacc studio
recipe.yaml` opens it with a recipe. It needs the optional packages:

```bash
pip install polysacc[gui]      # PySide6 (Qt 6), VTK, PyVista
```

The window is a form for a recipe, the same file `polysacc run` takes
(`CLI.md`). Whatever you set up in the window can be saved as a recipe and run
from the command line, and gives identical files there; a recipe written by
hand or by `polysacc build` can be opened in the window.

## The window

The form is on the left, one page for each stage: 1 Project, 2 Structure,
3 Modifications, 4 Force field and files. The first choice, on page 1, is
what is built: one structure, or a system of several components; for a
system a page System comes second (1 Project, 2 System, 3 Structure,
4 Modifications, 5 Force field and files). The summary of the structure, the 3D
view, the tab Figure for pictures, the plan of a system (Layout) and the log are on the right. The toolbar has New, Open, Save, Update the
preview, Check the recipe, Build and export, and Settings.

| Menu | What it holds |
| --- | --- |
| File | New, Open project, Open recent, Save project, Save project as, open the output folder, quit. A project is the form saved as a recipe file (the same file `polysacc run` takes); the title of the window shows its name and a star while there are changes that are not saved, and closing, opening or starting anew asks before such changes are lost. Started without a file, the window opens the project worked on last (switch: Tools > Settings, or `polysacc config --reopen-last no`) |
| Edit | undo (Ctrl+Z) and redo (Ctrl+Y) of the changes of the form, up to 100 steps; add a modification step; Settings |
| View | go to a page of the form (Ctrl+1 to Ctrl+4), the 3D view (F3), the log (F4) or the tab Figure (F6); hide the form (F9) or the summary (F10), largest 3D view (F11); drawing style, colouring, hydrogens, solvent, box; reset the view; make a figure of the view |
| Build | update the preview (F5), update while editing, check the recipe (Ctrl+T), build and export (Ctrl+B); run the minimization in the simulation programs; stop the running program |
| Tools | Settings; the installation report; what can be named in a recipe |
| Help | this guide, the command-line reference, about |

A right click gives a menu in each list of the form: the components of a
system (also on their rectangles in the tab Layout), the modification steps,
and the backbone units and side chains of a polysaccharide. A change of the
form while the live display is being built ends that build at its next step
and starts one of the form as it is now; closing the window does not wait for
it (an export that is writing files is waited for).

The mouse wheel scrolls the page. A box with choices or a number changes with
the wheel only after you have clicked it.

The 3D view can be given more of the window:

| What | How |
| --- | --- |
| Hide or show the form | the arrow on the strip between the form and the view, or F9 |
| Hide or show the summary | the arrow marked "Summary" above it, or F10 |
| Largest 3D view: hide both, and bring back what was there | View menu, or F11 |
| While the form is hidden, the names of its pages stay in a row above the view | click a name to bring the form back at that page |
| Any size in between | drag the edge between the form and the view |

## Settings: where files and programs are

The files of the force fields are not part of this program (their releases
have their own terms), so a force field can be assigned only after you say
where its files are. Do that once in Tools > Settings:

- **Force fields**: for each force field, the directory of its release, and
  the directory of its water and ion files where those are separate. The
  dialog shows where each release comes from.
- **Simulation programs**: the command that starts GROMACS, LAMMPS, AMBER,
  CHARMM and NAMD on this computer: a name on the search path, a full path, or
  a command such as `wsl gmx`. "Find" looks for the usual names. The dialog
  says whether the program can be found. The files written do not depend on
  these commands; they are used to run a minimization (see below). The same
  page has the command of Packmol, an optional program that can place the
  water molecules.
- **Installation**: the packages with their versions, and everything above,
  as one report (also Tools > Installation report).

Below the pages, **Lengths in the window in** chooses angstrom or nanometres
(also View > Lengths in). Every field for a length, the box in the live
display, the position of a picked atom and the distances in the tab Layout
then show and take that unit. The recipe is not changed by it: a recipe file
holds angstrom, and a file opened shows the same values in either unit.

The settings are kept in `.polysacc/settings.yaml` in your home directory, or
in the file named by the environment variable `POLYSACC_SETTINGS`;
`polysacc config` shows and changes the same file. A directory written in a
recipe comes first, then the environment variable `POLYSACC_FF_<ID>`, then the
settings. The page "Force field and files" says which directory is used, or
that the files have not been located.

## Running the simulation programs

After "Build and export", Build > "Run the minimization in" starts a
simulation program on the files just written: the starter energy minimization
of that engine, with the commands listed in `EXPORT.md`. "Every exported
engine" (Ctrl+Shift+M) runs each engine whose files are there and whose
program is set in the settings. What the program prints appears in the log
while it runs, and is kept in `minimize_<engine>.log` next to the files; the
status line says whether the run ended without an error. "Stop the running
program" ends it.

The programs are the commands of Tools > Settings > Simulation programs. For
programs inside the Windows Subsystem for Linux give `wsl` and the program,
for example `wsl gmx` or `wsl /home/me/namd/namd3 +p4`; a program that is not
on the search path there needs its full path. `polysacc minimize DIR` does
the same from the command line.

A run that ends without an error shows that the program accepted the files
and could minimize the structure; it is not a check of the physics. The
exported files are not changed; the program writes its own output files next
to them. Stopping a program inside the Windows Subsystem for Linux ends the
`wsl` call; the program there may run on for a moment.

## The form

| Panel | What it holds |
| --- | --- |
| Project | what is built: one structure, or a system of several components in one box; name of the files, random seed, output directory |
| Structure | the crystal; its cross-section, either pairs of crystal faces with the number of chain layers between them ("Add faces" offers the faces described in the literature for the chosen crystal, each with its character, and the ready-made cross-sections that are written as faces, which set all faces at once; each row shows the thickness its layers take, and a thickness typed there sets the layers to the smallest number that reaches it; `polysacc list "crystal faces"` and `polysacc list "crystal cross-sections"` print them with their sources), or the number of chains in each sheet ("Chains in each sheet": the face the sheets are parallel to, the numbers of chains one sheet after the other, such as `3 4 4 4 3`, and optionally whole chains by which each sheet is moved along itself; any cross-section of any crystal can be written this way), a block of unit cells, or a surface slab (a face, its width in cells and its thickness in lattice planes, each with its size, which can be typed instead; periodic along the surface, the face looking along +z); the list "Ready-made cross-section..." below the choices fills in one of the cross-sections the crystal definition names (for cellulose I-beta fibrils of 18, 24 and 36 chains), as faces or as sheets, which can then be changed; its length in residues or unit cells, with the length along the chains beside it, which can be typed instead; infinite chains; "Turn this face towards +z" for a crystal that is not a slab; or one molecule from a sequence, straight or, with "random coil", as a coil with a spread of the torsions and a clearance or with "search for torsions without contacts", turned at the linkages where residues come too close (the random seed of the first page decides the coil; a note says that a coil is a starting shape, not an equilibrium conformation); or a polysaccharide from its backbone and side chains: a named polysaccharide to start from or none, the units of the backbone (each put together with buttons from the list of residues and the list of positions, with its share), the number of units, how mixed units are arranged, the kinds of side chain (the unit bonded to the chain and the position, how many: a fraction, a number or exact residues; their length, pattern, spacing and generations), the end group, and below it the sequence that results, which changes as the numbers change and can be copied (see `POLYMERS.md`) |
| Modifications | the steps, applied from top to bottom, each edited in a dialog: modification, amount (degree of substitution, surface degree of substitution, fraction, number, or exact sites; see "Amounts on a surface" in `CLI.md`), positions, surface or interior, crystal faces, chains, residues, chain end, pattern; counterions; the smallest allowed distance to a new group; the area the surface charge density is given for |
| Solvent, force field and engines | water around the structure and its density (see `EXPORT.md`, "Adding water"); where the water goes (everywhere, only above or only below the structure), a limit on the depth of the water layer, and what places the molecules (the built-in lattice or Packmol); the lengths of the box along x, y and z, and whether the structure is in the middle, at the bottom or at the top of the box (see `CLI.md`, "The simulation cell and where the water goes"); the force field, its files and water model; the engines to write for; the cut-off; structure file formats |

| System | only for a system of several components (chosen on the page Project). The components (added by dragging a kind into the list or the 3D view, or by a double click), and for the one that is selected its name, whether it is pinned or placed at random, the centre and the angles or the number of copies and the region; the lengths of the box, the tolerance and what places the copies; the region of the solvent, neutralizing ions and salt. The page System stays in front while components are added; a new pinned component is put above the others, and the tab Layout beside the 3D view shows the components as rectangles that can be dragged, with the distances between them. Each component has a name of your own (the field Name, or Rename in the menu of a right click on the list, which also has Design, Duplicate, Make a bundle, Move up, Remove and Add). "Bundle..." replaces the selected crystal by several of it side by side, as pinned components: a number, the distance from centre to centre, a pattern (hexagonal, square, row) and whether every second one is turned over. What a component is, is chosen with Design this component; the pages Structure and Modifications show one component at a time, chosen in the box Component at their top or in the list (see `COMPOSER.md`) |

Engines that do not fit the chosen force field cannot be ticked. The positions
offered for a step are those of the chosen crystal.

**Check** runs a dry run: it checks the recipe and lists the files and
citations, and writes nothing. **Build and export** runs the recipe and writes
the files and the log to the output directory. Both run in the background; the
log of the run appears on the right, and the status line says where the files
went and how many warnings there were. A mistake is shown in the log pane with
what to change.

**File** opens and saves recipes. Relative paths in a recipe are taken from
the directory of its file, as on the command line.

## The live display

The panel at the top right, "Structure as set up", shows the structure the
form describes before anything is written:

| Row | What it shows |
| --- | --- |
| Size | atoms, residues and chains (counterions and water count as chains of their own) |
| Box | box lengths and angles, or none |
| Degree of substitution | the achieved value, the number of groups, and the value per position |
| On the surface | the surface degree of substitution and the number of surface residues, and, when every step names crystal faces, also the value over the surface residues of those faces; the content of each group in mmol/kg and the mass per cent of the elements the groups brought in; the surface charge density in charges per nm2 of the area chosen on the Modifications page, accessible area or smooth outer shape, with the other value in brackets (see `docs/CLI.md`, "Amounts on a surface") |
| Charge | the formal charge; with a force field also the sum of the partial charges; the counterions placed |
| Force field | not assigned, complete, or incomplete with the number of problems and of terms without parameters (in red) |
| Warnings | a net charge left on the system, fewer groups placed than requested, force-field files that were not found, a water model that is not the standard one |

Half a second after the last change the structure is built again in memory,
in the background, with the same code that writes the files, so the numbers
are those of the files **Build and export** would write. A form that cannot
be built says why in red at the top of the panel, and the old numbers stay.

Building takes well under a second for a crystal of a few thousand atoms and
a few seconds for one of 100 000. For larger structures untick **Update while
editing** and press **Update now** when you want the numbers.

## The 3D view

The "3D view" tab shows the same structure the live display counts, and
follows the form. Drag to turn, use the wheel to zoom, shift-drag or
middle-drag to move; **Reset view** fits the structure again and
**Figure...** opens the tab Figure with the view you have here.

| Control | Choices |
| --- | --- |
| Style | ball and stick, sticks, lines, spheres (van der Waals radii) |
| Colour | by element; by chain; by modification (added groups in colour, the rest grey); by partial charge (red negative, blue positive; needs a force field) |
| Hydrogens, Solvent, Box | show or hide them; solvent is hidden at first |
| Axes | the x, y and z directions, drawn in the corner of the view |
| Ruler | axes with lengths in angstrom around the structure |
| Perspective | off (the default): parallel projection, in which equal lengths look equal wherever they are; on: far things look smaller |
| Look along x, y, z | views along the box directions, with z upwards (y upwards when looking along z). Along x is the view down the chains of a crystal; along y shows a slab from the side |
| Details | show or hide the box with the details of the selection |

**Click selects** sets what a click on an atom means:

| Mode | What a click does |
| --- | --- |
| Atom | shows the atom: name, element, number, residue and chain, coordinates, what it is bonded to, the hydroxyl position or added group it belongs to, the modifications of its residue, and, with a force field, its atom type, its partial charge and the charge of its residue |
| Residue, Chain | selects and highlights the whole residue or chain |
| Crystal face | selects the bounding crystal face the atom lies under, highlights the atoms within 4 A of it, and shows what the crystal definition says about the face (hydrophilic or hydrophobic, with a note), where it says anything |
| Measure | two atoms give a distance, three an angle, four a torsion |

**Use in a modification step** turns the selection into where a modification
goes, so nothing has to be typed:

- an atom of a hydroxyl group or of an added group gives an exact site. If the
  step selected in the list is already a list of exact sites, the site is
  added to it; otherwise a new step opens with the site filled in;
- a residue, a chain or a crystal face opens a new step limited to it, set to
  every site in the selection; change the modification, the amount and the
  positions in the dialog.

The view only reads the structure; a selection changes nothing until you
confirm the step. Structures with more than 30 000 visible atoms are drawn as
lines so that they stay quick to turn.

## The tab Figure

The 3D view is for building. The tab **Figure** is for the picture that goes
into a paper: it shows the image exactly as the file will be, at the stated
size, and writes PNG, JPEG, TIFF, PDF, SVG and EPS.

- The picture is made of **layers**: choices of atoms (by kind, component,
  chain, residue, modification, position, crystal face, exposure, distance
  from another layer) each with its own style (ball and stick, sticks, lines,
  spheres, a trace through the rings, a molecular surface), colour scheme,
  opacity and labels.
- Drag the picture to turn the model, Shift and drag to move it, the wheel
  for its size; the page View looks along an axis, a box vector or at a
  crystal face, and keeps views under names.
- Looks: presets (publication, diagram, presentation dark, surface, rings),
  material, ambient occlusion, shadows, black edges, fading with depth,
  background.
- Notes: title, panel letter, scale bar, colour key, axes, box lengths,
  measurements, hydrogen bonds as dashed lines, arrows at the crystal faces.
- Image: width and height in mm, cm, inches or pixels with dots per inch,
  several views in one picture, a movie of the turning model, the geometry
  for other programs.
- **Save figure...** writes a figure file, which `polysacc figure` draws
  again without the window; **Open figure...** reads one. The page Text
  shows that file and takes changes to it.

The tab changes nothing of the recipe. All of it is described in
`FIGURES.md`, with worked examples in tutorial 15.

## Limits of this version

- In a system of components, copies placed at random cannot be moved by
  hand, and regions are ranges of z.
- The 3D view shows no hydrogen bonds or labels (the tab Figure does); for
  analysis of a trajectory use a molecular viewer.
- A crystal built as a block of unit cells has the faces (100) and (010) for
  face selection; other faces can be typed in the step dialog.
- Faces are described only where a source was found: four faces of
  cellulose I-beta and the sheet plane of I-alpha. For cellulose II and III_I
  any face can still be typed in, but the program says nothing about it.
- One cut-off for all engines. A recipe with different cut-offs per engine
  opens with the smallest.
- A recipe with a `sweep` can be opened and saved, but runs from the command
  line (`polysacc run`).
- Keys the form has no fields for (`definitions`, `sweep`, your own parameter
  files, the finer settings of a step) are kept as they are when a recipe is
  opened and saved.
