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

## The form

| Panel | What it holds |
| --- | --- |
| Project | name of the files, random seed, output directory |
| Structure | the crystal; its cross-section, either pairs of crystal faces with the number of chain layers between them or a block of unit cells; its length in residues or unit cells; infinite chains; or one molecule from a sequence |
| Modifications | the steps, applied from top to bottom, each edited in a dialog: modification, amount (degree of substitution, fraction, number, or exact sites), positions, surface or interior, crystal faces, chains, residues, chain end, pattern; counterions; the smallest allowed distance to a new group |
| Solvent, force field and engines | water around the structure; the force field, its files and water model; the engines to write for; the cut-off; structure file formats |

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

## Limits of this version

- No 3D view yet: that is the next step of the work. Until then, open the
  written PDB file in a viewer.
- One cut-off for all engines. A recipe with different cut-offs per engine
  opens with the smallest.
- A recipe with a `sweep` can be opened and saved, but runs from the command
  line (`polysacc run`).
- Keys the form has no fields for (`definitions`, `sweep`, your own parameter
  files, the finer settings of a step) are kept as they are when a recipe is
  opened and saved.
