# Visualization: design proposal

Status: built on 2026-12-27 (section 9 says what was built and where it
differs from this proposal; the reference is `docs/FIGURES.md`). The feature
list and the decisions of section 8 are the owner's (2026-12-26); the rest
was a proposal. Written on 2026-12-26 for the version after
0.4.2, from the owner's words of that day:

> for the next version, we should focus on visualization as well, so that
> the users can export publication quality images in the format they want,
> like png, pdf, jpeg. Add more of the visualization features, looks and
> other details.
>
> The general 3D view can have what is needed to model the system. A
> separate option, tab or tool can focus on hardcore visualization, so that
> the user can load the recipe and visualize and generate pictures of
> models for use.

Lines marked **(call)** are decisions of the writer that the owner has not
confirmed.

## 1. Intent

Figures of a model should come straight from the program that built it: a
user opens a recipe, arranges the picture, and saves an image that a
journal accepts, without a second program.

Two places, with two jobs:

- **The 3D view** stays the modelling view. It is fast, redraws after each
  change of the form, and carries only what building needs: picking,
  measuring, dragging components, simple styles.
- **A new tab "Figure"** is for pictures. It shows the same model with a
  full set of representations, colours, lighting, labels and cameras, and
  it exports images. It does not change the recipe.

## 2. Goals, and what is left out

Goals:

- Images at a size and resolution the user states (width in mm or inches
  and dots per inch, or pixels), in PNG, JPEG, TIFF, PDF, SVG and EPS.
- Looks that are usual in the literature for polysaccharides and
  materials: sticks, spheres, lines, surfaces, ribbons along a chain,
  with depth cues and soft shadows.
- A figure is reproducible: its settings are saved in a file and can be
  drawn again from the command line (architecture rule: what the window
  does, the command line does).
- Colours that stay apart for readers with a colour-vision deficiency are
  the default.

Left out of the first version **(call)**:

- Trajectories and animation of simulation output. A turntable movie of
  the still model is in; reading `.xtc`, `.dcd` or `.nc` is not.
- Ray tracing through an outside program (POV-Ray, Blender, Tachyon). An
  export of the geometry for those programs is in (section 5).
- Volumetric data (densities, electrostatic maps).

## 3. What the 3D view has today

Styles (ball and stick, sticks, spheres, lines), colouring (element,
residue, chain, modification, charge, component), hydrogens, solvent, box,
axes, ruler, perspective, looking along x, y or z, picking of atoms,
residues, chains and faces, measuring, moving a component, and "Save
image..." at the size of the window. That stays; "Save image..." there
becomes a shortcut to the Figure tab with the current camera.

## 4. The feature list of the tab Figure

### 4.1 What is drawn (selections)

- Named selections, each with its own look: by component, chain, residue
  range, residue kind, modification, position (O2, O3, O6), crystal face
  or surface layer, element, solvent, ions, within a distance of another
  selection, inside a box or a slab of z.
- Show, hide or fade each selection; hide hydrogens bound to carbon only.
- Solvent: all, none, a shell of a stated thickness around a selection, or
  a slice.
- Periodic images: draw the neighbours of the box (1 to 3 images along
  each direction), make molecules whole or fold them into the box, draw
  the bonds across the box.
- Clipping: one or two planes, or a slab, to open a crystal or a gap.

### 4.2 Representations

- Lines, sticks (licorice), ball and stick, spheres at van der Waals
  radii; radii and bond widths adjustable.
- Chain trace: a tube or ribbon through the ring centres of a chain; ring
  planes filled as flat polygons (the usual drawing of sugar rings).
- Surfaces: van der Waals, solvent-accessible and solvent-excluded
  (probe radius adjustable), opaque or transparent, for a selection.
- Hydrogen bonds as dashed lines, by a distance and an angle criterion
  that the user sets; the criterion is written into the figure file.
- Crystal: the unit cell and its repeats as wire frames, face planes with
  their Miller indices, the chain direction as an arrow.
- Box: full box, corners only, or none; line width and colour.
- Ions as spheres with their own scale; counterions linked to their group
  by a thin line on request.

### 4.3 Colour

- By element (with a carbon colour per selection), residue, chain,
  component, modification, position, charge, exposure (surface or bulk),
  face, residue number along the chain (a gradient), or one colour.
- Palettes: the Okabe-Ito set as default for categories; viridis and
  cividis for values; a diverging blue-white-red for charge. A custom
  palette can be typed as hex values.
- A colour key (legend) drawn into the image, with editable entries.
- Background: white, black, transparent, a colour, or a gradient.

### 4.4 Light and material

- Presets: flat (for diagrams), soft (matte with ambient occlusion),
  glossy, and outline (black edges, flat colours, as in textbook figures).
- Ambient occlusion, shadows, depth cueing (fog) with a start and an end,
  silhouette edges with a width, specular strength.
- Transparency per selection.
- Anti-aliasing level.

### 4.5 Camera

- Orthographic (default for figures, lengths stay comparable) or
  perspective with a field of view.
- Look along x, y, z, a box vector, a crystal direction [uvw] or the
  normal of a face (hkl); turn by a stated angle; centre on a selection.
- Saved views with names; copy the camera of the 3D view.
- A depth-of-field effect is left out **(call)**.

### 4.6 Annotation

- Labels on atoms, residues, chains, components, faces (hkl) and
  modifications; font, size in points at the final size, colour, a halo
  behind the text.
- Distances, angles and dihedrals with their values; box lengths.
- A scale bar with a length in A or nm; axes triad; a title and panel
  letter ((a), (b)).
- Free text and arrows placed by hand.

### 4.7 Export

- Raster: PNG (with or without transparent background), JPEG (quality
  setting), TIFF (LZW; journals ask for it).
- Vector: PDF, SVG and EPS. The 3D scene is sorted and written as vector
  shapes (GL2PS, part of VTK), with text kept as text; a mixed mode puts a
  raster picture of the model under vector labels, for scenes too large
  for vector output.
- Size given as width and height in mm, cm or inches with dots per inch
  (300, 600, 1200), or in pixels; presets for one column (85 mm) and two
  columns (170 mm). Fonts and line widths are given at the final size.
- Several views in one figure: a grid of panels (for example along x, y
  and z), each with its own camera, with panel letters.
- A turntable movie (MP4 or GIF) and a set of numbered frames.
- Geometry for other programs: glTF and OBJ (Blender), VRML/X3D, and a
  PDB or mmCIF with the selections as chains for PyMOL, VMD or ChimeraX.

### 4.8 Keeping and repeating a figure

- A figure file (YAML, kind `figure`) names the recipe, the selections,
  looks, camera, annotations and export size. It is saved next to the
  recipe and reopened in the tab.
- `polysacc figure FIGURE.yaml` draws it without the window (off-screen),
  so a figure is rebuilt when the recipe changes; `--format`, `--dpi` and
  `--width` override the file.
- `polysacc figure RECIPE.yaml --preset NAME` draws a recipe with a
  built-in look, for a quick picture.
- Presets of the whole look, built in ("publication", "diagram",
  "presentation dark") and the user's own.

### 4.9 Other sources

- A recipe (built in memory as the live display does).
- A structure file that PolySacc reads (PDB, GRO, and the others of
  `polysacc.io`), for a model after a simulation, without a recipe.

## 5. Approaches

1. **Extend the present view (PyVista on VTK).** Everything of section 4
   except true ray tracing is in VTK: ambient occlusion, shadows, depth
   peeling for transparency, silhouettes, GL2PS for vector output,
   off-screen drawing for the command line. No new dependency. Molecular
   surfaces and ring polygons are computed by the library (new code in
   `core`), drawn as meshes. Recommended.
2. **Hand over to an outside viewer** (PyMOL, ChimeraX, VMD) with a
   generated script. Best pictures for the least code, but the user needs
   that program, its license differs, and the selections of PolySacc
   (faces, modifications, components) must be translated for each.
   Offered only as the geometry export of 4.7.
3. **A web view (3Dmol.js, Mol\*) in a Qt web widget.** Good looks, but a
   large new dependency (Qt WebEngine adds about 150 MB to the installers)
   and no command-line path without a browser.

## 6. Where the code goes

- `core`: ring centres and planes, the solvent-accessible surface mesh
  (the exposure code has the accessible area already), hydrogen bonds by a
  geometric criterion.
- `recipe`: the figure file (model, load, save), `Scene` gains what the
  tab needs (periodic bonds, ring lists).
- A new module that draws a `Scene` with a figure description off-screen
  and writes the image. It needs VTK, so it lives behind the optional
  install, as the window does **(call)**; the command says so when VTK is
  missing.
- `gui`: the tab Figure, which only edits a figure description and shows
  the drawing.
- `cli`: `polysacc figure`.

## 7. Order of work (proposal)

1. Figure file, off-screen drawing, `polysacc figure`, export at a stated
   size in PNG, JPEG, TIFF and PDF/SVG, with the representations the view
   has today. This alone gives publication images.
2. The tab Figure: selections with looks, colour schemes and key, camera
   tools, saved views, presets.
3. Light and material presets, silhouettes, ambient occlusion, depth cue.
4. Annotation: labels, measurements, scale bar, panels.
5. Chain trace, ring polygons, surfaces, hydrogen bonds, periodic images,
   clipping.
6. Turntable movie, geometry export.

Each step ends with tests (an image of a fixed recipe compared with a
stored one within a tolerance; the figure file read and written unchanged)
and a page in the manual.

## 8. Decisions of the owner (2026-12-26)

1. Trajectories are left out for now: the tab shows still models.
2. `polysacc figure` may need the optional install; it says so when VTK is
   missing.
3. Hydrogen bonds: the default criterion is a donor-acceptor distance of
   at most 3.5 A and a hydrogen-donor-acceptor angle of at most 30 degrees
   (the default of `gmx hbond`); the user can change both, and they are
   written into the figure file.
4. All six steps of section 7 belong to the next version.

At that time still the writer's call (section 9 says what became of it):
vector output through GL2PS, with
the mixed mode (raster model under vector labels) for large scenes and for
looks that exist only in raster output (shadows, ambient occlusion).

## 9. What was built (2026-12-27)

All six steps of section 7. The reference for users is `docs/FIGURES.md`,
the worked example is tutorial 15. Where the work differs from the proposal:

- **Vector output is written by the program itself, not by GL2PS.** GL2PS
  as built into VTK turns the lit 3D model into a picture, so it would not
  have given vector atoms and bonds. `polysacc.draw.page` writes SVG, PDF
  and EPS from circles, lines, polygons and text, and the model is drawn as
  such shapes (a flat diagram, sorted by depth) when the figure allows it:
  a vector format, no surface, ambient occlusion, shadows or perspective,
  and at most 60,000 shapes. Otherwise the model is a picture under vector
  text (the mixed mode of section 4.7), and the command says so.
- **A new package `polysacc.draw`** holds the drawing (it may use `core` and
  `recipe`; `gui` and `cli` use it), so that the command does not depend on
  the window's package. The figure file and the choice of atoms are in
  `polysacc.recipe` (`figure.py`, `figure_data.py`), the geometry of rings,
  hydrogen bonds and surfaces in `polysacc.core.shapes`.
- **All text and marks** (titles, labels, scale bar, key, axes, arrows,
  measurements) are drawn by the page writer for every format, so they are
  vector in PDF, SVG and EPS and identical in raster files. VTK paints only
  the model.
- **Black edges** are found from the depth image of the painted model, not
  by VTK's silhouette filter, which was slow and gave lines that could not
  be seen at print sizes.
- **Tests** assert properties of the output (size, resolution, colours at
  known places, shapes on the page, the text of vector files) and do not
  compare with stored images: pictures painted through OpenGL differ between
  graphics drivers. The tests that paint need the window's packages and run
  on a developer's machine; those of the figure file and of the choices of
  atoms run everywhere.
- **Pillow** was added to the optional install `polysacc[gui]` (raster
  files with their resolution, TIFF, text in pictures).

Left out: wire frames of
single unit cells, an arrow for the direction of each chain, presets written
by the user (a figure file serves as one), mmCIF among the 3D model files,
and trajectories (decision 1 of section 8).
