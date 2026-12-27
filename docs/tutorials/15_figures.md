# Tutorial 15: pictures for a paper

Four pictures of one model, a small sulfated nanocrystal with its sodium
counterions: an overview, a line drawing of the cross-section that stays
editable, a picture that shows where the groups are, and three views side by
side. Each is a figure file, so it can be drawn again whenever the model
changes. The reference for everything a figure file can say is
[FIGURES.md](../FIGURES.md).

Recipe: [recipes/15_figures.yaml](recipes/15_figures.yaml) (a crystal of 5 by
5 layers, 10 residues long, sulfate on O6 of the surface at 0.25 groups per
surface residue).
Figure files: [figures/](figures/).

Drawing needs the optional packages: `pip install "polysacc[gui]"`. No force
field is needed for these pictures.

## Command line

A picture needs no figure file. These commands build the model and draw its
cross-section as a line drawing, in any directory:

```
polysacc build crystal cellulose_Ibeta --face 1 1 0 5 --face 1 -1 0 5 --dp 10 \
    --name cnc_for_figures --seed 2026 -p cnc
polysacc functionalize sulfate --surface-ds 0.25 --positions O6 --counterion sodium -p cnc
polysacc figure cnc/recipe.yaml --preset diagram --along -z -o cross_section.pdf
polysacc figure cnc/recipe.yaml --preset diagram --along -z -o cross_section.svg \
    --save-figure cross_section.yaml
```

## What the command does

`polysacc figure` takes a recipe (or a structure file: PDB, GRO, CIF, XYZ),
builds the model in memory and draws it with the look of `--preset`. It
prints what it wrote:

```
wrote cross_section.pdf
  cross_section.pdf: 85.0 x 64.0 mm, vector shapes
```

`--save-figure` writes the figure of the command as a figure file to start
from. Other looks, drawn in 3D (they need a graphics card or a software
renderer for OpenGL, as the 3D view of the window does):

```text
polysacc figure cnc/recipe.yaml --preset publication -o cnc.tif --width 85 --height 64 --dpi 600
polysacc figure cnc/recipe.yaml --preset surface -o surface.png
```

## The four figure files

```text
cd docs/tutorials/figures
polysacc figure 15_overview.yaml
polysacc figure 15_cross_section.yaml
polysacc figure 15_groups.yaml
polysacc figure 15_three_views.yaml
```

Each builds the model of the recipe in memory and draws the picture its file
describes, for example

```text
wrote 15_overview.png
  15_overview.png: 85.0 x 70.0 mm, 2008 x 1654 pixels at 600 dpi
```

The images are written into that folder, over the ones this page shows.
Those were drawn with `--dpi 200` to keep the page light, the cross-section
with `-o 15_cross_section.png` besides (its file asks for a PDF); add `-o`
with another name to keep them.

## 1. An overview

![The nanocrystal, turned a little](figures/15_overview.png)

```yaml
kind: figure
preset: publication
source: ../recipes/15_figures.yaml
camera:
  along: y
  turn: [25.0, 15.0, 0.0]
annotations:
  scale_bar: {length: 1.0, unit: nm}
size: {width: 85.0, height: 70.0, dpi: 600.0}
```

- `preset: publication` is a white background, a matte material and ambient
  occlusion, which darkens the places where atoms lie close and so shows
  depth without a shadow.
- The camera looks along y, across the chains, and is then turned by 25
  degrees about the vertical and 15 about the horizontal.
- The size is that of one journal column. Text and line widths are in points
  at that size: the 8-point label of the scale bar is 8 points in print.
- The projection is orthographic, so the scale bar holds everywhere in the
  picture.

For TIFF, as many journals ask: `polysacc figure 15_overview.yaml --format tiff`.

## 2. A cross-section that stays a drawing

![The cross-section as a line drawing](figures/15_cross_section.png)

```yaml
kind: figure
preset: diagram
source: ../recipes/15_figures.yaml
layers:
- name: chains
  select: {kind: [polymer], hydrogens: none}
  style: sticks
  rings: true
  ring_colour: '#D9D9D9'
- name: sulfate
  select: {modification: [sulfate], hydrogens: none}
  style: ball_and_stick
  colour: '#E69F00'
- name: sodium
  select: {kind: [ion]}
  colour: '#56B4E9'
camera: {along: -z, zoom: 0.85}
crystal: {faces: true}
annotations:
  scale_bar: {length: 1.0, unit: nm}
  legend:
    position: lower_left
    entries:
    - {label: sulfate, colour: '#E69F00'}
    - {label: sodium, colour: '#56B4E9'}
size: {width: 85.0, height: 80.0}
output: {format: pdf}
```

- A **layer** is a choice of atoms and how they are drawn. An atom that
  several layers choose is drawn by the last one: the sulfate groups belong
  to the polymer and to the layer `sulfate`, and are drawn as that layer
  says.
- `camera: {along: -z, zoom: 0.85}` looks down the chains, with x to the
  right and y upwards, and leaves room for the key (at 1 the model fills
  the picture).
- `crystal: {faces: true}` draws an arrow along the outward normal of each
  face with its Miller indices.
- The preset `diagram` draws flat colours with black edges. In PDF, SVG and
  EPS such a picture is made of circles, lines and polygons, not of pixels:
  it can be opened in Inkscape or Illustrator and every atom moved or
  recoloured. The command says `vector shapes` when that is so.

## 3. Where the groups are

![The crystal as a surface with its sulfate groups and counterions](figures/15_groups.png)

```yaml
kind: figure
source: ../recipes/15_figures.yaml
layers:
- name: crystal
  select: {kind: [polymer], modification: [none]}   # without the added groups
  style: none
  surface: {kind: ses, colour: '#D0D0D0'}
- name: sulfate
  select: {modification: [sulfate]}
  style: spheres
  colour: '#D55E00'
- name: sodium
  select: {kind: [ion]}
  style: spheres
  colour: '#0072B2'
counterion_links: true
camera:
  along: y
  turn: [25.0, 15.0, 0.0]
light: {preset: soft, ambient_occlusion: true}
annotations:
  legend:
    entries:
    - {label: sulfate, colour: '#D55E00'}
    - {label: sodium, colour: '#0072B2'}
size: {width: 85.0, height: 70.0, dpi: 600.0}
```

- The crystal is drawn as its solvent-excluded surface only (`style: none`
  with a `surface`), in one grey, so that the groups stand out.
  `modification: [none]` leaves the added groups out of that surface; they
  would lie inside it otherwise.
- `counterion_links` joins each sodium ion to the nearest charged group by a
  thin line. Here the ions were placed next to their groups, so the lines
  are hidden under the spheres; after a simulation they show which ion
  belongs to which group.
- The colours are from the set of Okabe and Ito, which readers with a
  colour-vision deficiency can tell apart.

## 4. Three views in one picture

![Three views coloured by crystal face](figures/15_three_views.png)

```yaml
kind: figure
source: ../recipes/15_figures.yaml
layers:
- name: crystal
  select: {kind: [polymer], hydrogens: none}
  style: sticks
  colour: face
panels:
- {camera: {along: -z}, letter: a, title: along the chains}
- {camera: {along: {hkl: [-1, -1, 0]}, up: z}, letter: b, title: the (110) face}
- {camera: {along: {hkl: [-1, 1, 0]}, up: z}, letter: c, title: the (1-10) face}
columns: 3
annotations:
  legend: {title: Face}
  scale_bar: {length: 1.0, unit: nm}
size: {width: 170.0, height: 70.0, dpi: 600.0}
```

- `colour: face` gives the atoms within 4 A of a crystal face the colour of
  that face; the inside is grey. The key is made from the layers, and a
  picture of several panels has it once, in the last panel.
- Each panel has a camera of its own. `{hkl: [-1, -1, 0]}` is the direction
  against the outward normal of the (110) face: the camera looks at that
  face.
- 170 mm is the width of two journal columns.

## Window

1. Open `recipes/15_figures.yaml` (File > Open) and wait for the 3D view.
2. Choose the tab **Figure** above the view, or press **Figure...** in the 3D
   view, which takes the view you have there.
3. Page **Look**: preset `publication`.
4. Drag the picture to turn the model; the wheel changes its size. Page
   **View** has the buttons to look along an axis or at a crystal face.
5. Page **Notes**: tick "Draw a scale bar", length 1, unit nm.
6. Page **Layers**: **Add**, name it `sulfate`, type `sulfate` under
   Modifications, choose `spheres` and a colour. The list shows how many
   atoms each layer holds.
7. Page **Image**: 85 by 70 mm at 600 dots per inch. **Save image...**
   writes the picture; **Save figure...** writes the figure file, which
   `polysacc figure` draws again.

**Open figure...** reads the four files of this tutorial; the page **Text**
shows the figure file and takes changes to it.

## More

- A model after a simulation: `polysacc figure after_md.gro --preset rings`.
  PDB, GRO, CIF and XYZ files are read; bonds are found from the distances
  when the file has none.
- Hydrogen bonds as dashed lines: `hydrogen_bonds: {}` (donor-acceptor
  distance up to 3.5 A, angle hydrogen-donor-acceptor up to 30 degrees; both
  can be set, and the command prints how many it found).
- Water around the groups only: a layer with
  `select: {kind: [solvent], within: {of: sulfate, distance: 3.5}}`.
- A turning model for a talk: `polysacc figure 15_overview.yaml --no-image --movie turn.gif`.
- The model for Blender or PyMOL: `--geometry model.glb`, `--geometry layers.pdb`.
