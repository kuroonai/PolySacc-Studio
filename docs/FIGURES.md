# Figures

Pictures of a model for a paper, a poster or a slide, from the program that
built the model. A picture is described by a **figure file**; the command
`polysacc figure` and the tab **Figure** of the window draw the same file and
give the same image.

```bash
pip install "polysacc[gui]"     # PyVista, VTK and Pillow do the drawing
```

A line drawing written as PDF, SVG or EPS (the preset `diagram`) needs Pillow
only.

Contents: [the command](#the-command) · [the tab](#the-tab-figure) ·
[the figure file](#the-figure-file) · [layers](#layers) ·
[colours](#colours) · [camera](#camera) · [light](#light-and-material) ·
[annotations](#annotations) · [size and formats](#size-and-formats) ·
[movie and geometry](#movie-and-geometry) · [limits](#limits)

## The command

```bash
polysacc figure recipe.yaml                       # recipe.png, the default look
polysacc figure recipe.yaml --preset publication -o cnc.tif --width 85 --height 64 --dpi 600
polysacc figure recipe.yaml --preset diagram -o cnc.pdf --along -z
polysacc figure after_md.gro --preset surface     # a structure file: PDB, GRO, CIF, XYZ
polysacc figure figure.yaml                       # a figure file
polysacc figure figure.yaml --format svg --dpi 300
```

`FILE` is a figure file, a recipe, or a structure file. A recipe is built in
memory as the live display of the window builds it, without the force field
(its files are needed only when a layer is coloured by charge); nothing is
exported.

| Option | Meaning |
| --- | --- |
| `-o IMAGE` | the image; its ending names the format (a name without the ending of an image format gets it). Without it: `output.file` of the figure file, or the name of `FILE` with the ending of the format, in the current directory |
| `--preset NAME` | `publication`, `diagram`, `presentation_dark`, `surface`, `rings` |
| `--format` | `png`, `jpeg`, `tiff`, `pdf`, `svg`, `eps` |
| `--width`, `--height`, `--unit`, `--dpi` | the size (unit: `mm`, `cm`, `in`, `px`) |
| `--along DIRECTION` | look along `x`, `y`, `z`, `a`, `b`, `c`, or against them (`-z`) |
| `--transparent` | no background (PNG, TIFF, and the vector formats) |
| `--raster-model` | PDF, SVG, EPS: the model as a picture, text and lines as shapes |
| `--movie FILE` | also a turn of the model: `.gif`, `.mp4`, or a folder of numbered frames (a name without an ending) |
| `--geometry FILE` | also the model for another program: `.glb`, `.gltf`, `.obj`, `.wrl`, `.x3d`, `.pdb` |
| `--save-figure YAML` | also write the figure with the options of this run as a figure file |
| `--no-image` | write no image (with `--movie`, `--geometry` or `--save-figure`) |

The command prints what it wrote, the size in millimetres and pixels, and
notes: how many hydrogen bonds were found and by which rule, or that the
model went into a vector file as a picture and why.

## The tab Figure

The window (`polysacc studio`) has the tab **Figure** next to the 3D view. The
3D view stays the place to build: quick, with picking and dragging. The tab
Figure is for the picture: it shows the image exactly as the file will be, at
the shape of the stated size, with every annotation in place.

- It draws the structure of the form, and follows it when the form changes.
  **Open figure...** reads a figure file; when that names a source, the
  source is built and drawn instead, until **Draw the structure of the
  form** is pressed.
- **Drag** the picture to turn the model, **Shift and drag** (or the middle
  button) to move it, the **wheel** for larger and smaller. The button
  **Figure...** of the 3D view brings the tab to the front with the view of
  the 3D tab.
- **Save image...** writes PNG, JPEG, TIFF, PDF, SVG or EPS. **Save
  figure...** writes the figure file, which names the recipe when that is
  saved, so that `polysacc figure` draws the same image again later.
- The line under the picture gives the size in millimetres and pixels and
  the notes of the drawing.

| Page | What it holds |
| --- | --- |
| Layers | the list of layers (add, copy, remove, order) with the number of atoms of each; for the chosen layer: name, style, colour scheme or colour, carbon colour, palette, opacity, sizes, filled rings; which atoms it holds; its surface; its labels |
| View | look along an axis, a box vector or at a crystal face; turn, size, fit; projection; centre on a layer; take the view of the 3D tab; kept views; box and periodic images; hydrogen bonds, counterion links, ion size, face arrows; a cutting plane |
| Look | preset; background colour, gradient, transparent; material, ambient occlusion, shadows, black edges, shine, fading with depth, smoothing |
| Notes | title, panel letter, typeface; scale bar; colour key; axes; box lengths; measurements |
| Image | width, height, unit, dots per inch, the journal widths of 85 and 170 mm; format; several views in one picture; movie; geometry for other programs |
| Text | the figure file itself, which can be edited and applied; everything the file can say is reachable here |

A value that is not valid (a colour that does not exist, a resolution out of
range) is refused with a message, and the figure stays as it was.

## The figure file

YAML, like a recipe. Only what differs from the defaults has to be written.

```yaml
kind: figure
source: cnc.yaml                 # a recipe or a structure file, relative to this file
preset: publication              # optional: a whole look to start from
layers:
- name: crystal
  select: {kind: [polymer], hydrogens: polar}
  style: sticks
- name: sulfate
  select: {modification: [sulfate]}
  style: spheres
  colour: '#D55E00'
camera: {along: -z}
annotations:
  scale_bar: {length: 1.0, unit: nm}
  legend: {}
size: {width: 85.0, height: 64.0, unit: mm, dpi: 600.0}
output: {format: tiff}
```

| Key | Default | Meaning |
| --- | --- | --- |
| `source` | none | the recipe or structure file to draw (PDB, GRO, CIF, XYZ). A CIF file must list every atom, as those the program writes do; a unit cell with its symmetry is not expanded. An XYZ file names no residues: its atoms are divided into molecules by their distances, a lone atom is an ion and H2O is water |
| `preset` | none | see [presets](#presets) |
| `layers` | one layer of polymer and ions | see [layers](#layers) |
| `background` | `white` | a colour, `transparent`, or `[bottom, top]` for a gradient |
| `camera`, `views`, `panels`, `columns` | | see [camera](#camera) |
| `box` | `{show: full, colour: auto, width: 0.75}` | the box: `full`, `corners` or `none`; line width in points |
| `periodic` | | `images: [na, nb, nc]` copies beyond the box on each side (0 to 3); `molecules: as_built`, `whole` (each molecule in one piece; a chain without ends, bonded to its own image, stays as built) or `folded`; `bonds_across: true` draws the bonds to the next image |
| `clip` | none | a list of planes: `{axis: z, at: 20.0, keep: below}`. Whole residues stay or go, by their centre |
| `hydrogen_bonds` | off | `{}` switches them on: `distance` 3.5 A between donor and acceptor, `angle` 30 degrees hydrogen-donor-acceptor (the default rule of `gmx hbond`); `between: [a]` only among the atoms of layer `a`, `between: [a, b]` only from layer `a` to layer `b` or back; `colour`, `width`, `dash` |
| `counterion_links` | `false` | a thin line from each ion to the nearest charged group within 8 A |
| `ion_scale` | `1.0` | the size of ions |
| `crystal` | | `faces: true` draws an arrow along the outward normal of each face of a crystal, with its Miller indices |
| `light` | | see [light and material](#light-and-material) |
| `annotations`, `font` | | see [annotations](#annotations) |
| `size`, `output` | | see [size and formats](#size-and-formats) |
| `movie` | | see [movie and geometry](#movie-and-geometry) |

### Presets

A preset is a set of values a figure starts from; anything written in the
figure file replaces that part of it.

| Preset | Look |
| --- | --- |
| `publication` | white background, matte, ambient occlusion, 85 x 64 mm at 600 dpi |
| `diagram` | sticks with black edges and flat colours, hydrogens on carbon left out; stays a vector drawing in PDF, SVG and EPS |
| `presentation_dark` | black background, glossy, light carbon, 1920 x 1080 pixels |
| `surface` | the solvent-excluded surface of the polymer, coloured by element |
| `rings` | thin sticks with the sugar rings filled, one colour for each chain |

## Layers

A layer is a selection of atoms and how they are drawn. An atom that several
layers select is drawn by the last of them, so a figure usually starts with a
layer for everything and adds layers for what should stand out. Surfaces and
labels are drawn for every layer that asks for them.

```yaml
layers:
- name: water near the groups
  select:
    kind: [solvent]
    within: {of: sulfate, distance: 3.5}   # the layer sulfate comes before this one
  style: lines
```

### Which atoms (`select`)

Every condition that is given must hold. Nothing given selects every atom.

| Key | Meaning |
| --- | --- |
| `kind` | `polymer`, `ion`, `solvent` |
| `component` | names of components of a system |
| `chains` | numbers of chains, from 0 as in the 3D view |
| `chain_names`, `residue_names`, `elements` | names |
| `residues` | residue numbers, such as `"1-4,8"` |
| `modification` | names of modifications; `any` for every added group, `none` for the atoms that belong to no group |
| `position` | hydroxyl positions, such as `O6` |
| `face`, `depth` | atoms within `depth` (4 A) of a crystal face, `face: [1, 1, 0]` |
| `exposure` | `surface` or `bulk`, by the solvent-accessible area of the atoms |
| `within` | whole residues within `distance` of the atoms of an earlier layer `of`, without that layer itself |
| `region` | ranges along x, y, z: `{z: [10.0, 25.0]}`, an end may be `null` |
| `hydrogens` | `all`, `polar` (hydrogens on carbon are left out) or `none` |
| `invert` | every atom but these |

### How they are drawn

| Key | Default | Meaning |
| --- | --- | --- |
| `style` | `ball_and_stick` | `ball_and_stick`, `sticks`, `lines`, `spheres` (van der Waals radii), `trace` (a tube through the ring centres of each chain), `none` |
| `show` | `true` | |
| `opacity` | `1.0` | |
| `atom_scale` | `1.0` | size of balls and spheres |
| `bond_radius` | by the style | angstrom |
| `line_width` | `1.0` | points, for the style `lines` |
| `rings` | `false` | fill each ring as a flat polygon; `ring_colour` |
| `trace_radius` | `0.5` | angstrom |
| `surface` | none | `{kind: ses}`: `vdw`, `sas` (solvent accessible) or `ses` (solvent excluded); `probe` 1.4 A, `opacity`, `colour` (default: the colours of the atoms beneath), `spacing` of the grid 0.5 A |
| `label` | none | `{text: "{resname}{resseq}", per: residue}`; `per`: `atom`, `residue`, `chain`, `component`, `layer`; the text may use `{name}`, `{element}`, `{resname}`, `{resseq}`, `{chain}`, `{component}`, `{modification}`, `{position}`, `{layer}`, `{number}` (`{chain}` is the name of the chain in the structure; `{number}` counts the labels of the layer from 1 and is not the atom number); `size` in points, `colour`, `bold`, `halo` |

Van der Waals radii are those of Bondi (1964) as extended by Mantina et al.
(2009), from `core/elements.py`; bonds of a structure file that has none are
found from the covalent radii of Cordero et al. (2008), in
`recipe/figure_data.py`. These radii are for drawing only; no force-field
parameter comes from them.

## Colours

`colour` of a layer is a scheme or one colour (a name such as `black`, `grey`,
`orange`, or `#RRGGBB`).

| Scheme | Colours by |
| --- | --- |
| `element` | the element; `carbon` gives carbon another colour |
| `residue`, `chain`, `component` | the residue name, the chain, the component of a system |
| `modification` | the group an atom was added by; the rest is grey |
| `position` | the hydroxyl position an atom belongs to |
| `face` | the crystal face an atom lies on; inside is grey |
| `layer` | one colour for each layer |
| `charge` | the partial charge, blue (-1 e) over white to red (+1 e); needs a force field in the recipe |
| `exposure` | how much of the atom the solvent reaches |
| `number` | the place of the residue along its chain |

Categories take the colours of Okabe and Ito (2008), which stay apart for
readers with a colour-vision deficiency; values take viridis. `palette`
chooses another: `okabe_ito`, `tol_bright`, `viridis`, `cividis`,
`blue_white_red`, `grey`, or a list of colours.

## Camera

```yaml
camera:
  along: {hkl: [-1, -1, 0]}      # look at the (110) face
  up: z
  turn: [20.0, 10.0, 0.0]        # then turn about the vertical, the horizontal, the view
  zoom: 1.2
```

| Key | Default | Meaning |
| --- | --- | --- |
| `along` | `y` | the direction of view: `x`, `y`, `z`, a box vector `a`, `b`, `c`, a minus sign for the opposite, numbers `[u, v, w]`, or the normal of a crystal face `{hkl: [h, k, l]}`. The camera looks in this direction: to look at a face, name the opposite of its outward normal. Without a box, a, b and c are x, y and z |
| `up` | `z` (`y` when looking along z) | what points upwards in the picture |
| `turn` | `[0, 0, 0]` | degrees |
| `zoom` | `1.0` | the model fills the picture at 1 |
| `centre` | everything drawn | a layer to centre and fit on |
| `projection` | `orthographic` | lengths stay comparable; or `perspective` with `field_of_view` |
| `position`, `focus`, `scale` | | the exact camera, as the window records it after the model was turned by hand |

`views` keeps cameras by name (the tab offers them). `panels` puts several
views into one picture, in a grid of `columns` (default 3):

```yaml
panels:
- {camera: {along: -z}, letter: a, title: along the chains}
- {camera: {along: x}, letter: b}
columns: 2
```

Each panel has its own letter and title; `annotations.title` and `letter`
are those of a picture with one view. Free texts and arrows are placed on the
whole picture, once.

## Light and material

| Key | Default | Meaning |
| --- | --- | --- |
| `light.preset` | `soft` | `soft` (matte), `glossy`, `flat` (no shading), `outline` (flat colours with black edges) |
| `light.ambient_occlusion` | `false` | darker where atoms lie close, which shows depth |
| `light.shadows` | `false` | shadows cast by the light; may be combined with ambient occlusion |
| `light.outline` | by the preset | width of black edges in points, with any material |
| `light.depth_cue` | none | `[0.3, 1.0]`: fade to the background between these fractions of the depth |
| `light.specular` | by the preset | shine, 0 to 1 |
| `light.antialias` | `ssaa` | `ssaa`, `msaa`, `fxaa`, `none` |

## Annotations

All text and lines of the annotations are given in points at the final size
of the image, as a journal asks for them, and stay text in the vector formats.

| Key | Meaning |
| --- | --- |
| `annotations.title`, `letter` | a title at the top, the panel letter at the upper left |
| `annotations.size`, `colour` | of title and letter (10 points). The colour `auto`, the default of every text, mark and of the box, is black on a light background and white on a dark one; a mark with `auto` takes `annotations.colour` |
| `annotations.scale_bar` | `{length: 10.0, unit: A}`: `unit` `A` or `nm`, `position` (a corner), `colour`, `size`, `label: false` leaves the length unwritten |
| `annotations.legend` | `{}`: the colour key of the layers; `title`, `position`, `size`; `entries: [{label, colour}]` replaces the entries. A picture of several panels has the key once, in the last panel |
| `annotations.axes` | the directions x, y, z in the lower left corner |
| `annotations.box_lengths` | the lengths a, b, c at the edges of the box |
| `annotations.measurements` | `[{atoms: [12, 15]}]`: a distance (two atoms), an angle (three) or a torsion (four) with its value; atoms are numbered from 1 as in the written files |
| `annotations.texts` | `[{text: "(110)", at: [0.2, 0.8]}]`: free text; `at` in fractions of the picture from the lower left |
| `annotations.arrows` | `[{start: [0.2, 0.75], end: [0.35, 0.6]}]` |
| `font` | `arial`, `times` or `courier` (Helvetica, Times and Courier in PDF and EPS, where Greek letters and arrows are written with the font Symbol; a sign these fonts lack becomes `?`) |

A scale bar is true only with the orthographic projection. A bar longer than
the picture is wide is left out, with a note that says what length fits.

Marks that are given the same corner (the scale bar, the colour key, the axes
in the lower left) are stacked there. A label that would lie on another label
moves up or down by one or two lines; when no free place is found it stays
where it belongs and a note counts such labels.

## Size and formats

```yaml
size: {width: 85.0, height: 64.0, unit: mm, dpi: 600.0}
output: {format: tiff}
```

`unit` is `mm`, `cm`, `in` or `px`; `dpi` from 30 to 2400. The largest image
is 12000 pixels along a side.

| Format | Written as |
| --- | --- |
| `png` | with the resolution in the file; `output.transparent: true` for no background |
| `jpeg` | `output.quality` 1 to 100 (default 95); no transparency |
| `tiff` | LZW compression, with the resolution in the file |
| `pdf`, `svg`, `eps` | see below |

**Vector formats.** The model is written as circles, lines and polygons,
sorted from back to front, when it can be: no surface, no ambient occlusion
or shadows, orthographic projection, and not more than 60,000 shapes. Such a file can be edited in Inkscape or Illustrator, and the
preset `diagram` is made for it. Otherwise the model goes into the file as a
picture at the stated resolution, and the annotations stay vector text and
lines on top of it; the command and the tab say when and why. `output.raster_model:
true` asks for this.

The writer of the vector files is part of the program. The vector output of
VTK (GL2PS) was tried first and puts the 3D model into the file as a picture
in every case.

## Movie and geometry

```yaml
movie: {frames: 72, degrees: 360.0, axis: vertical, fps: 24.0, width: 800, height: 600}
```

`--movie turn.gif` writes an animated GIF, `--movie frames` numbered PNG
files in a folder, `--movie turn.mp4` an MP4 file when the package `imageio`
with ffmpeg is installed (`pip install "imageio[ffmpeg]"`). Trajectories of
simulations are not read.

`--geometry` writes the model for other programs: meshes with the colours of
the figure as glTF (`.glb`, `.gltf`), VRML (`.wrl`) or X3D, for Blender
and the like; OBJ, which has no colour for each atom, as plain meshes; or a
PDB file in which each layer is a chain (A, B, ...), for PyMOL, VMD or
ChimeraX. Mesh files of large models are large: for every thousand atoms as
balls and sticks about 8 MB as `.glb`, 35 MB as OBJ and 50 MB as VRML or X3D.

## Limits

- Still models only: no trajectories, no volumetric data.
- No ray tracing; the geometry export is the way to a ray tracer.
- The unit cell of a crystal and its repeats are not drawn as wire frames;
  the box of the system is.
- The tab draws in the thread of the window: the first picture of a model of
  some hundred thousand atoms takes a few seconds, turning it is quick.

## For developers

| Module | Holds |
| --- | --- |
| `core/shapes.py` | rings, hydrogen bonds, the field of a molecular surface |
| `recipe/figure.py` | the figure file: model, presets, load and save |
| `recipe/figure_data.py` | the structure of a figure, selections, colours and key |
| `draw/geometry.py` | everything a figure draws, as arrays |
| `draw/camera.py` | views |
| `draw/page.py` | a page of flat shapes, written as SVG, PDF, EPS or an image |
| `draw/flat.py` | annotations; the model as flat shapes |
| `draw/solid.py` | the 3D painter (PyVista) |
| `draw/export.py` | image files, movie, geometry, the pictures of the tab |
| `gui/figure.py` | the tab |

Tests (`tests/test_figure.py` for the figure file and the choice of atoms,
`tests/test_figure_draw.py` for the drawing, which needs the packages of the
window) check what must hold of an image (size,
resolution, vector or picture, colours, where the model lies) and do not
compare with stored pictures, which differ between graphics cards.
