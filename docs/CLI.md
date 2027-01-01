# The command line

`polysacc` builds a structure, functionalizes it and writes the files of the
MD engines. It is installed with the package (`pip install -e .`); `python -m
polysacc` does the same.

There are two ways to work, and they give identical files:

- **step by step**, with `polysacc build`, `polysacc functionalize` and
  `polysacc export` in a project directory;
- **from a recipe file**, with `polysacc run recipe.yaml`, which also does
  batch runs over a range of values (see "Batch runs").

The step-by-step commands work by writing a recipe (`recipe.yaml` in the
project directory) and running it, so a project can always be repeated,
shared, or edited by hand and run again.

`polysacc figure` draws a picture of a structure (see "`polysacc figure`"
below and `FIGURES.md`).

Every command has `--help`. `polysacc list` shows the crystals, residues,
named polysaccharides (`polysacc list polysaccharides`), modifications, force fields, water models and engines that can be named.

## Step by step

```bash
# 1. a cellulose I-beta crystal: (110) and (1-10) faces, 6 layers each, 20 residues long
polysacc build crystal cellulose_Ibeta --face 1 1 0 6 --face 1 -1 0 6 --dp 20 \
    --name cnc --seed 2026 -p my_cnc

# 2. sulfate half-esters on O6 at the surface, DS 0.05, with sodium counterions
polysacc functionalize sulfate --ds 0.05 --positions O6 --location surface \
    --counterion sodium -p my_cnc

# 3. CHARMM36, in water, files for GROMACS and NAMD
polysacc export gromacs namd --forcefield charmm36 \
    --ff-dir /path/to/toppar --solvate 12 -p my_cnc
```

`my_cnc/` then holds:

```text
recipe.yaml                   the recipe of the project
cnc.pdb                       the structure
cnc_functionalization.json    every modified site, the achieved degree of substitution
cnc.log                       version, inputs, seed, reports, citations
gromacs/  cnc.top cnc.gro em.mdp nvt.mdp npt.mdp
charmm/   cnc.psf cnc.crd cnc.pdb cnc.coor cnc.rtf cnc.prm charmm_min.inp namd_min.conf
          charmm_nvt.inp charmm_npt.inp namd_nvt.conf namd_npt.conf
```

Each command runs the whole recipe again, so the files always belong together.
The same recipe and seed always give the same files.

### `polysacc build`

`polysacc build crystal CRYSTAL` builds a crystal from unit-cell data.

| Option | Meaning |
| --- | --- |
| `--supercell NA NB` | a block of NA x NB unit cells; with `--periodic-a`, `--periodic-b` periodic sideways |
| `--face H K L LAYERS` | a pair of opposite faces with LAYERS chain layers between them; repeat for each pair. LAYERS written with an A (`35A`) is a thickness in angstrom |
| `--sheets N N ...` | the cross-section sheet by sheet: the number of chains in each layer of chains, for example `--sheets 3 4 4 4 3`. `--sheet-face H K L` names the face the sheets are parallel to (default 1 0 0); `--sheet-shift N N ...` moves each sheet by whole chains along itself (see "Cross-sections sheet by sheet and ready-made ones") |
| `--section NAME` | a ready-made cross-section of the crystal, for example `fibril_18_34443` (see "Cross-sections sheet by sheet and ready-made ones") |
| `--slab H K L WIDTH LAYERS` | a slab with the face (H K L) as its surface, looking along +z: WIDTH cells along the surface (periodic), LAYERS lattice planes thick (see below). Either may be a length in angstrom, written with an A |
| `--up H K L` | turn the crystal so that this face looks along +z and the chains run along x (see below) |
| `--dp N` | residues per chain (finite chains) |
| `--repeats N` | unit cells along the chain; with `--periodic-chain` the chains are infinite |
| `--length A` | length of the chains in angstrom, instead of `--dp` or `--repeats` |
| `--bundle COUNT SPACING` | COUNT copies of the crystal side by side, SPACING angstrom from centre to centre; `--bundle-pattern hexagonal`, `square` or `row`; `--antiparallel` turns every second one over (see [COMPOSER.md](COMPOSER.md), "Bundles") |
| `--padding A` | empty space on each open side of the box, in angstrom (default 10) |

#### Sizes as lengths and named cross-sections

A crystal is made of whole chains and whole residues, so its size is a count.
Where a length is more convenient, give it with its unit, angstrom (`35A`) or
nanometres (`3.5nm`), and the program takes the smallest count that reaches
it:

| Command line | Recipe | Rounded up to whole |
| --- | --- | --- |
| `--face 1 1 0 35A` or `3.5nm` | `{hkl: [1, 1, 0], thickness: 35}` or `thickness: 3.5 nm` | chain layers of that face |
| `--slab 1 1 0 30A 20A` | `slab: {hkl: [1, 1, 0], span: 30, thickness: 20}` | cells along the surface; lattice planes |
| `--length 100` or `10nm` | `length: 100` or `length: 10 nm` | residues, or unit cells when `--repeats` would be used (infinite chains) |

The log says what was asked for and what was built, for example
`(1 1 0): 30 A asked for; 6 layers of 5.314 A, 31.89 A`. The spacing of the
layers is measured on the chains of the crystal, so it holds for every
crystal definition. A recipe written with lengths gives the same files as one
written with the counts the log names.

##### Angstrom or nanometres

Every length is in angstrom: a number alone, in a recipe or on the command
line, is angstrom. A length may also be written with its unit, and is then
converted when it is read:

| Where | Angstrom | Nanometres |
| --- | --- | --- |
| recipe | `padding: 12` or `padding: 12 A` | `padding: 1.2 nm` |
| command line | `--padding 12` or `--padding 12A` | `--padding 1.2nm` |

This holds for every length of a recipe (sizes, paddings, clearances,
distances, box lengths, positions, the cut-off) and of the command line. A
recipe that is saved or written into a log has numbers in angstrom only, so a
recipe in nanometres and the same one in angstrom give the same files. The
files written are in the units of their formats (a GROMACS `.gro` file in
nanometres, a PDB file in angstrom). In the window the unit that is shown is
a setting: View > Lengths in, or `polysacc config --length-unit nm`.

#### Cross-sections sheet by sheet and ready-made ones

`--sheets` (`sheets:` in a recipe) gives any cross-section as the number of
chains in each layer of chains parallel to a crystal face, one layer after the
other along the normal of that face:

```yaml
structure:
  type: crystal
  crystal: cellulose_Ibeta
  sheets:
    hkl: [1, 0, 0]              # the sheets are parallel to this face
    chains: [3, 4, 4, 4, 3]     # 18 chains in five sheets
    shift: [0, 0, 1, 0, 0]      # optional: the third sheet one chain further along
  dp: 20
```

```bash
polysacc build crystal cellulose_Ibeta --sheets 3 4 4 4 3 --dp 20
polysacc build crystal chitin_alpha --sheets 4 6 6 4 --sheet-face 0 1 0 --length 50
```

Every sheet lies as near to the middle of the cross-section as the lattice
allows. Where neighbouring sheets are offset by half the distance between two
chains, as in cellulose I-beta, a sheet cannot always be centred; it then
lies half a step to the side to which the other sheets lean. `shift` moves a
sheet from there by whole chains; a positive number moves it in the direction
c x n (c along the chains, n the normal of the face; for sheets parallel to
(1 0 0) that is towards +b). This works for every crystal and every face
parallel to the chains. Build with `--dry-run`, or look at the 3D view, to
see the result.

`--section NAME` (`section: NAME` in a recipe) stands for a ready-made
cross-section that the crystal definition names, written there as pairs of
faces or as sheets. `polysacc list "crystal cross-sections"` prints them with
their sources:

| Crystal | Name | Chains | Written as | Source |
| --- | --- | --- | --- | --- |
| `cellulose_Ibeta` | `fibril_36_hexagonal` | 36, in sheets of 3, 4, 5, 6, 6, 5, 4 and 3 | faces (1 0 0) 8, (1 1 0) 6, (1 -1 0) 7 | Gomes and Skaf 2012, doi:10.1002/jcc.22959 (the model of Ding and Himmel) |
| `cellulose_Ibeta` | `fibril_36_diamond` | 36, six layers of six | faces (1 1 0) 6, (1 -1 0) 6 | Oehme et al. 2015, doi:10.1104/pp.114.254664 |
| `cellulose_Ibeta` | `fibril_18_hexagonal` | 18, in sheets of 2, 3, 4, 4, 3 and 2 | sheets (1 0 0): 2 3 4 4 3 2 | the "234432 arrangement" of Kubicki et al. 2018, doi:10.1038/s41598-018-32211-w (abstract) |
| `cellulose_Ibeta` | `fibril_18_34443` | 18, in sheets of 3, 4, 4, 4 and 3 | sheets (1 0 0): 3 4 4 4 3 | the "34443 arrangement" of the same article, which it finds the most probable |
| `cellulose_Ibeta` | `fibril_24_hexagonal` | 24, in sheets of 3, 4, 5, 5, 4 and 3 | sheets (1 0 0): 3 4 5 5 4 3 | laid out in this project; no publication |

Of the two 18-chain ones only the numbers of chains in each layer are taken
from the article; that the layers are the sheets parallel to (1 0 0), and
where each sheet lies, is this program's reading. How many chains an
elementary fibril has, and in which arrangement, is an open question in the
literature. For another arrangement give `sheets` or pairs of faces, or name
it in a crystal file of your own.
the pairs of faces, or name it in a crystal file of your own.

```
polysacc build crystal cellulose_Ibeta --section fibril_36_hexagonal --length 100 -p fibril
```

A cross-section is data of the crystal definition (`sections:`), so your own
crystal file can name its own.

#### A surface along z

For a simulation of one surface, of adsorption for example, the surface of
interest should be perpendicular to z. There are two ways to get that.

`--up H K L` turns a crystal so that the outward normal of the face (H K L)
points along +z; the chains then run along x. It is the same crystal, only
turned: the face must be a free face of it. Opposite faces are different
choices: `--up 1 1 0` and `--up -1 -1 0` put opposite sides of the crystal on
top. Indices in proportion name the same face, so (2 0 0) is (1 0 0).

```
polysacc build crystal cellulose_Ibeta --face 1 1 0 6 --face 1 -1 0 6 --dp 20 --up 1 -1 0
```

`--slab H K L WIDTH LAYERS` builds a slab instead of a rod: it continues
without end along the surface, across the chains, and has the two faces
(H K L) and (-H -K -L) as its only surfaces. With `--repeats N
--periodic-chain` the chains are infinite too, and the slab is an unbroken
surface in x and y with `--padding` angstrom of empty space above and below.
Any face (H K 0) can be asked for; the slab is always the same crystal, cut
along another plane.

```
polysacc build crystal cellulose_Ibeta --slab 1 1 0 6 4 --repeats 4 --periodic-chain --padding 15
```

| Value | Meaning |
| --- | --- |
| WIDTH | lattice cells along the surface, across the chains; this direction is periodic |
| LAYERS | lattice planes of the face through the slab. One plane holds the chains of one primitive cell of the surface: one sheet of chains for (110) and (1-10) of cellulose I-beta, two for its (100) and (010) |

The box of a slab or a turned crystal has its first vector along x (the
chains), the second in the xy plane and the third along z. The log says which
face looks along +z and how thick the structure is along z. Steps of
`functionalize` limited to a face (`--faces`) work as before, in the turned
structure too.

Make the slab at least twice the cut-off wide in x and in y, or the engines
refuse the box (GROMACS: "The cut-off length is longer than half the shortest
box vector").

`polysacc build chain "SEQUENCE"` builds one linear or branched molecule from
a sequence in condensed notation, for example `"{DGlcpb1-4}9DGlcpb1-OH"`
(see `BUILDER.md`). A sequence that ends in `-OME` instead of `-OH` gives the
methyl glycoside.

| Option | Meaning |
| --- | --- |
| `--coil DEGREES` | build a random coil instead of a straight chain: each linkage torsion (phi, psi) is that of the linkage definition changed by a random angle of at most DEGREES (above 0, at most 180); the chain avoids itself; `--seed` decides the coil |
| `--coil-clearance A` | smallest distance between heavy atoms of residues of a coil that are not linked (default 3.5 A) |
| `--torsion-search [DEGREES]` | where residues come too close with the torsions of the linkage definitions, turn them about their linkages in steps of DEGREES (default 30), the smallest turn first, until they are apart; nothing is random; not together with `--coil`. Put it after the sequence |
| `--torsion-clearance A` | smallest distance between heavy atoms of residues that are not linked, in a torsion search (default 3.0 A) |
| `--allow-overlap` | build even if atoms come too close |
| `--counterion ION` | neutralize the charge that the residues carry themselves (uronates, protonated glucosamine) with this ion, for example `sodium` or `chloride`; no modification step is needed |

A larger spread gives a more compact coil; the log gives its radius of
gyration and the distance from the first to the last residue. A coil is a
starting shape drawn at random, not an equilibrium conformation: minimize and
equilibrate it (see `BUILDER.md`, "Random coils").

`polysacc build polymer [POLYSACCHARIDE]` writes the sequence itself, from
the units of the backbone, their number and the side chains, and builds it
(see `POLYMERS.md` for the rules and the named polysaccharides):

```
polysacc build polymer dextran --length 200 --seed 3 -p dextran
polysacc build polymer --unit DXylpb1-4 --length 24 \
    --branch link=LArafa1-3,fraction=0.25,pattern=uniform -p arabinoxylan
polysacc build polymer guar_galactomannan --length 40 --sequence-only
```

| Option | Meaning |
| --- | --- |
| `POLYSACCHARIDE` | a named polysaccharide of `polysacc list polysaccharides`; the options below replace its values |
| `--length N` | number of backbone units |
| `--unit UNIT[:SHARE]` | a repeating unit of the backbone, a piece of a sequence such as `DGlcpa1-6` or `'[DXylpa1-6]DGlcpb1-4'`, with its share where units are mixed; repeat for each unit |
| `--arrangement random\|blocks\|alternating` | how mixed units are placed: at random in the ratio of the shares, in blocks of `--block-length` units (default 4), or in turn |
| `--branch KEY=VALUE,...` | a kind of side chain: `link=` the unit bonded to the chain with the position it bonds to, and one of `fraction=`, `count=` or `positions=3+9`; optionally `extension=`, `length=3` or `length=1-4`, `pattern=random\|uniform`, `spacing=`, `generations=`, `on=` (residues that may carry it, joined by `+`); repeat for each kind |
| `--end OH\|OME` | free reducing end or methyl glycoside |
| `--sequence-only` | print the sequence and what was placed, and build nothing |

It takes the options of `build chain` for coils, torsion searches and
overlaps as well. The same `--seed` gives the same sequence.

All three take `--name` (name of the files, default `system`), `--seed`
(default 0) and `--format pdb gro cif xyz` (structure files, default `pdb`).
`build` refuses to overwrite the recipe of an existing project.

### `polysacc functionalize`

`polysacc functionalize MODIFICATION` adds one modification step. Steps are
applied in the order they were added; `--replace` drops the earlier ones.

| Option | Meaning |
| --- | --- |
| `--ds X` | degree of substitution added by this step (substituents per residue of the whole structure) |
| `--surface-ds X` | surface degree of substitution added by this step: substituents per surface residue; the step goes to the surface. With `--face`, the surface residues counted are those of the named faces only (see "Amounts on a surface" below) |
| `--fraction X` | share of the sites that are in scope |
| `--count N` | number of sites |
| `--site CHAIN RESIDUE POSITION` | one exact site; repeat for more |
| `--positions O2 O3 O6` | only these hydroxyl positions |
| `--location surface` / `bulk` | only chains at the surface, or inside |
| `--face H K L` | only sites on this crystal face; repeat for more |
| `--chains`, `--residues`, `--end` | only these chain indices, residue numbers, or chain ends |
| `--pattern random` / `uniform` / `blockwise` | how sites are chosen; `--block-length` for blockwise |
| `--counterion ION` | neutralize charged groups with this ion; `--no-counterions` removes it |
| `--min-distance A` | smallest allowed distance between a new group and other atoms (default 1.5) |

Give exactly one of `--ds`, `--surface-ds`, `--fraction`, `--count`, `--site`.

#### Amounts on a surface

Experiments report the groups on a nanocrystal per mass (mmol/kg, or sulfur in
wt%) or per surface unit, not per residue of the whole crystal. Three amounts
are therefore offered:

| Amount | Counted over | Use |
|---|---|---|
| `ds` | every residue of the structure | a bulk degree of substitution |
| `surface_ds` | the surface residues | the surface degree of substitution of Eyley and Thielemans, Nanoscale 2014, 6, 7764 (doi:10.1039/C4NR01756K) |
| `fraction` with `--location surface` | the exposed sites at the chosen positions | "every third exposed O6" |

A surface residue is a residue with at least one non-hydrogen atom accessible
to a water-sized probe: in a crystal, the residues of the outer chains and the
end residues of the inner ones. On a flat crystal face one O2, one O3 and one
O6 hydroxyl point outwards for every two surface residues (same reference), so
a surface degree of substitution cannot exceed about 1.5 over all positions
and about 0.5 at one position. Choose the positions with `--positions`; where
sulfate half-esters sit has not been established experimentally, and O6 is the
usual assumption. A request beyond the sites that exist is reported as a
warning.

**On named faces.** When a step names crystal faces (`--face`, `faces:`), its
`surface_ds` is counted over the surface residues of those faces only (the
outermost layer of chains of each; a corner chain once), not over the whole
surface. On a (110) slab with 128 surface residues, 64 on each face,
`surface_ds: 0.25` with `faces: [[1, 1, 0]]` places 16 groups on the upper
face; without `faces` it places 32 over both. The log says so under the step
("note: surface_ds of this step is counted over the 64 surface residues of
the faces (1 1 0) it names, not over all 128 surface residues of the
structure"), and when every step names faces it reports both values: over the
whole surface (`surface_ds`) and on the faces with groups
(`face_surface_ds`). Before 2026-12-19 the count was over the whole surface in
every case, so such a recipe now places fewer groups; leave out `faces` or use
`count` for the old number.

The log of every functionalized build gives, next to the degree of
substitution: the number of surface residues, the achieved surface degree of
substitution, the free exposed sites per position before the run, the content
of each group in mmol per kg of modified polymer (without counterions and
water), and the mass per cent of each element the groups brought in (for
example sulfur). A model crystal is usually thinner than a real one, so at the
same surface degree of substitution its content per mass is higher.

The log also gives the surface charge density in elementary charges per nm2:
the charge of the polymer before counterions, divided by an area of the
structure as it was before the run. Two areas are used, and they answer
different questions:

| Value | Area | Use |
|---|---|---|
| `surface_charge_e_per_nm2` | the solvent-accessible surface of all polymer atoms, for a probe of radius 1.4 A (Lee and Richards, J. Mol. Biol. 1971, 55, 379, doi:10.1016/0022-2836(71)90324-X; counted as in Shrake and Rupley 1973) | the area water actually meets; it follows the roughness of the surface and lies 1.4 A outside the atoms |
| `envelope_charge_e_per_nm2` | the smooth outer shape: the convex hull of the atom centres of a finite particle; for a rod of infinite chains the outline of its cross-section times its length; for a slab its two flat faces | comparison with values estimated from the dimensions of nanocrystals, which treat the particle as a smooth rod |

The accessible area is about 1.4 times the area of the outer shape for a
cellulose I-beta crystal of 36 chains, so the first density is lower by that
factor. The outer shape includes the two ends of a finite crystal. It is not
defined for a crystal that fills the box in all three directions; the value is
then 0. All the charge of the polymer is counted, also that of groups placed
in the interior.

**Only the faces that carry the groups.** When every step names crystal faces
(`--face`, `faces:` in a recipe), the area of the outer shape is that of those
faces alone, and the log names them:

    per area of the faces (1 1 0) that the groups were put on, of the smooth outer shape (19.82 nm2): -0.8073 e/nm2

A slab sulfated on its upper face is counted with one face; with both faces
named, with both. For a slab the area of a face is exact, the area of the box
along the surface. For a rod or a finite crystal it is the part of the convex
hull that looks along the normal of the face (within 20 degrees); the rounded
corners of a small crystal belong to no face, so this is an estimate, good to
about 10 to 20 % for crystals of a few nanometres. If a step names no face,
the whole outer shape is used.

Both values are always in the log and in the results. Which of them is *the*
surface charge density of a run, the one in the summary of the window and in
the column `surface_charge_e_per_nm2` of the table of a sweep (the column
`charge_area` beside it says which), is your choice:

    polysacc functionalize sulfate --surface-ds 0.15 --charge-area outer

or `functionalize.charge_area: outer` in a recipe. The choices are
`accessible` (the default) and `outer`.

### `polysacc export`

`polysacc export ENGINE [ENGINE ...]` assigns the force field and writes the
files. Engines: `gromacs`, `charmm`, `namd`, `amber`, `lammps` (`charmm` and
`namd` are one set of files; name one of them).

| Option | Meaning |
| --- | --- |
| `--forcefield ID` | `charmm36` or `glycam06`; remembered for later exports |
| `--ff-dir DIR` | where the force-field files are; or set `POLYSACC_FF_CHARMM36`, `POLYSACC_FF_GLYCAM06` |
| `--water MODEL`, `--water-dir DIR` | another water model; the directory of water and ion files when they are separate (GLYCAM06: `POLYSACC_FF_GLYCAM06_WATER`) |
| `--cutoff A` | non-bonded cut-off of the starter input files, in angstrom (see below) |
| `--solvate [PADDING]` | fill a box with water, PADDING angstrom around the structure (default 12); `--no-solvate` removes it |
| `--solvent-density G_PER_CM3` | density of the water in the free volume of the box (default 0.997, liquid water at 25 C); see `EXPORT.md`, "Adding water" |
| `--solvent-region all\|above\|below` | water everywhere in the box (default), or only above or only below the structure along z |
| `--solvent-thickness A` | limit the water to a layer this deep next to the structure; the rest of the box stays empty |
| `--packer lattice\|packmol` | what places the water molecules: the built-in lattice (default) or the program Packmol |
| `--cell X Y Z` | lengths of the box in angstrom; 0 for a length that the structure sets, as it always does in its periodic directions |
| `--position center\|bottom\|top`, `--gap A` | where the structure is in the box along z, and how far from that end |
| `--allow-incomplete` | write files even when parameters are missing; such files are not fit for simulation |
| `--allow-periodic-bonds` | AMBER only: write a topology with bonds across the box |

The force-field files are not part of PolySacc Studio; `FORCEFIELDS.md` says
where to get them. Export stops with a list of the atoms involved when a
parameter is missing, and the engine must fit the force field (CHARMM and NAMD
files only for CHARMM36, AMBER files only for GLYCAM06; GROMACS and LAMMPS
take both).

### `polysacc minimize`

`polysacc minimize DIR` starts the simulation programs on the files of a
finished run (`DIR` is its output directory): the starter energy minimization
of each engine, with the commands of `EXPORT.md`. It prints what the program
prints, keeps it in `minimize_<engine>.log` next to the files, and says how
the run ended. The exit status is 1 when a run fails.

| Option | Meaning |
|---|---|
| `--engine ENGINE` | `gromacs`, `lammps`, `amber`, `charmm` or `namd`; repeat for several. Default: every engine whose files are there and whose program is set |
| `--timeout SECONDS` | stop a run after this time |
| `--dry-run` | show the commands; start nothing |

The programs are those of `polysacc config --engine`, or the usual names on
the search path.

```bash
polysacc config --engine gromacs "wsl gmx"      # GROMACS inside WSL
polysacc minimize my_cnc --engine gromacs
```

### `polysacc figure`

`polysacc figure FILE` draws a picture of a structure: PNG, JPEG, TIFF, PDF,
SVG or EPS at a stated size and resolution. `FILE` is a figure file, a recipe,
or a structure file (PDB, GRO, CIF, XYZ). It needs the optional packages
(`pip install "polysacc[gui]"`) and says so when they are missing.

```bash
polysacc figure recipe.yaml --preset publication -o cnc.tif --width 85 --height 64 --dpi 600
polysacc figure recipe.yaml --preset diagram -o cnc.pdf --along -z    # stays a vector drawing
polysacc figure figure.yaml                                           # a figure file
```

| Option | Meaning |
|---|---|
| `-o IMAGE` | the image; its ending names the format |
| `--preset NAME` | `publication`, `diagram`, `presentation_dark`, `surface`, `rings` |
| `--format`, `--width`, `--height`, `--unit`, `--dpi` | format and size |
| `--along DIRECTION` | look along `x`, `y`, `z`, `a`, `b`, `c` or against them |
| `--transparent`, `--raster-model` | no background; the model as a picture in a vector file |
| `--movie FILE`, `--geometry FILE` | a turn of the model; the model for other programs |
| `--save-figure YAML`, `--no-image` | write the figure as a file; write no image |

A figure file describes a picture completely (layers of atoms with their
looks, colours, camera, light, annotations, size), so that it is drawn again
when the model changes. Everything about it is in `FIGURES.md`; tutorial 15
has four worked examples.

### `polysacc config`

Shows what is installed and set up on this computer (packages and versions,
the directory of each force field, the command of each simulation program),
and stores where things are, so that recipes need not name a directory.

| Option | Meaning |
|---|---|
| `--ff-dir FORCEFIELD DIR` | directory of the files of a force field |
| `--water-dir FORCEFIELD DIR` | directory of its water and ion files, where they are separate |
| `--engine ENGINE COMMAND` | the command that starts a simulation program, for example `gromacs gmx` or `gromacs "wsl gmx"` |
| `--find-engines` | store the programs found on the search path |
| `--length-unit angstrom` or `nm` | the unit in which the window shows and takes lengths (also View > Lengths in) |
| `--reopen-last yes` or `no` | whether the window opens the project worked on last when it starts without a file (default yes) |
| `--tool PROGRAM COMMAND` | the command that starts another, optional program: `packmol packmol` |

```bash
polysacc config --ff-dir charmm36 ~/toppar_c36 --find-engines
polysacc config          # show the report
```

The settings are one YAML file, `.polysacc/settings.yaml` in the home
directory or the file named by `POLYSACC_SETTINGS`; the window edits the same
file (Tools > Settings). A directory given in the recipe or with `--ff-dir` of
`polysacc export` comes first, then the environment variable
`POLYSACC_FF_<ID>`, then the settings. The commands of the programs are
used by `polysacc minimize` and by the Build menu of the window.

### The simulation cell and where the water goes

By default the box is the structure plus its padding, the structure is in the
middle, and water fills all the free space. Three settings change that:

- `cell` (`--cell`, `--position`, `--gap`): the length of the box in any
  direction in which the structure is not periodic, and the place of the
  structure along z: in the middle, or at the bottom or the top of the box.
- `solvate.region` (`--solvent-region`): water only above or only below the
  structure. The water starts inside the surface layer, so it reaches in
  between groups and counterions.
- `solvate.thickness` (`--solvent-thickness`): a layer of water of that depth
  beyond the outermost atoms; the rest of the box stays empty.

A crystal at the bottom of its box with water on top of it:

    polysacc export gromacs --forcefield glycam06 --cell 0 0 65 --position bottom \
        --solvate --solvent-region above

The box is periodic in the simulation, so water that reaches the top of the
box is next to the bottom of the structure in the box above. Use `thickness`
to leave empty space if that is not wanted. `docs/tutorials/` has complete
examples.

### Packmol

`--packer packmol` (`solvate.packer: packmol`) lets the program Packmol place
the water molecules. It is optional and not part of this package; install it
(`conda install -c conda-forge packmol`, or `pip install packmol`) and name
its command once with `polysacc config --tool packmol packmol`. The structure
is given to it as a fixed molecule in a periodic box, with the number of
molecules worked out here from the density. The input file and Packmol's
output are kept in `packmol/` of the output directory. It is used for boxes
with right angles only. Cite Martinez et al., J. Comput. Chem. 2009, 30, 2157
(doi:10.1002/jcc.21224) when you use it.

### The minimum-image convention

The log checks every periodic width of the box against the cut-off of each
engine: a width below twice the cut-off is a warning that names the
direction. Make the structure larger there, or lower the cut-off.

Each molecule is also checked against its own image: one whose extent along
a periodic direction plus the cut-off exceeds the width of the box there
would interact with itself, and is named in a warning with the width that
would do. A chain that fits as it lies but would meet its image when it
turns is named too. Chains bonded across the box are endless on purpose and
are not reported.

### The cut-off

Without `--cutoff`, each starter input uses the usual cut-off of the force
field in that engine:

| Force field | Engine | Default |
| --- | --- | --- |
| CHARMM36 | GROMACS, CHARMM, NAMD, LAMMPS | 12 A, Lennard-Jones force switched off from 10 A |
| GLYCAM06 | AMBER (sander, pmemd) | 8 A |
| GLYCAM06 | GROMACS, LAMMPS | 10 A |

`--cutoff 10` sets the cut-off to 10 A. For CHARMM36 the switch then starts
2 A before it (8 A) and the pair list of CHARMM and NAMD reaches 2 A beyond
it. CHARMM36 was parameterized with 12 A; a shorter cut-off changes the
Lennard-Jones energy, so keep the default unless you have a reason. Values
under 6 A are refused. The cut-off only changes the starter input files; the
topology and parameter files are the same.

### Dry run

`--dry-run` on any command checks the request and prints the recipe, the files
that would be written and the citations, and writes nothing. Mistakes that can
be seen without building (an unknown crystal, modification, ion, force field
or water model; an engine that does not fit the force field) are all reported
at once.

## Recipe files

`polysacc run recipe.yaml` runs a recipe end to end; `-o DIR` writes somewhere
else than the recipe says; `--dry-run` as above. A complete recipe:

```yaml
kind: recipe
name: cnc                  # names the files; default: system
seed: 2026                 # fixes every random choice; default: 0
structure:
  type: crystal
  crystal: cellulose_Ibeta
  faces:                   # or  supercell: {na: 4, nb: 4, periodic: [true, true]}
                           # or  slab: {hkl: [1, 1, 0], width: 6, layers: 4}
                           # or  section: fibril_36_hexagonal
  - {hkl: [1, 1, 0], layers: 6}      # or  thickness: 30  (angstrom) in place of layers
  - {hkl: [1, -1, 0], layers: 6}
  dp: 20                   # or  repeats: 10  (with  periodic_chain: true  for infinite chains)
                           # or  length: 100  (angstrom)
  up: [1, -1, 0]           # optional: this face looks along +z (a slab has its own face there)
functionalize:
  steps:
  - modification: sulfate
    ds: 0.05               # or surface_ds, fraction, count, sites: [[chain, residue, position], ...]
    positions: [O6]
    location: surface      # any (default), surface, bulk
    faces: [[1, 1, 0], [-1, -1, 0]]
  - modification: carboxylate
    ds: 0.08
    pattern: uniform       # random (default), uniform, blockwise
  counterions: {ion: sodium}
cell: {z: 80.0, position: bottom}          # optional: box lengths x, y, z; where the structure is along z
solvate: {padding: 12.0, density: 0.997}   # density in g/cm3; 0.997 if left out
                                           # region: above | below, thickness: 20.0, packer: packmol
forcefield:
  id: charmm36
  directory: /path/to/toppar      # or the environment variable POLYSACC_FF_CHARMM36
export:
- {engine: gromacs}
- {engine: namd, cutoff: 12.0}
structure_files: [pdb, gro]       # pdb (default), gro, cif, xyz
output: runs/cnc                  # default: the directory of the recipe
```

Only `structure` is required. Further keys: `definitions` (directories with
your own definition files), `structure.padding`, `structure.center`; per step
`chains`, `residue_numbers`, `end`, `block_length`, `min_exposure`,
`face_depth`, `face_inset`; `functionalize.min_distance`;
`counterions.distance` and `clearance`; `solvate.solvent` and `clearance`;
`cell.gap`;
`forcefield.water`, `water_directory`, `extra_files` (your own parameter
files, marked as user-supplied in the log); per export `allow_incomplete`
and `allow_periodic_bonds`. A single molecule is
`structure: {type: chain, sequence: "DGlcpb1-4DGlcpb1-OH"}`; add
`coil: {spread: 40}` (and `clearance`, default 3.5) for a random coil, decided
by the `seed` of the recipe, or `torsion_search: {}` (with `step`, default 30
degrees, and `clearance`, default 3.0) for a search for torsions without
contacts (`BUILDER.md`, "Torsion search"); not both. A generated
polysaccharide is `structure: {type: polymer, polysaccharide: dextran,
length: 200}` or, without a named one, `{type: polymer, backbone: [{unit:
DXylpb1-4}], length: 24, branches: [{link: LArafa1-3, fraction: 0.25}]}`;
the keys are in `POLYMERS.md`. The log gives the sequence, so the same
molecule can be kept as a `chain`.

A recipe can describe several structures in one box instead: `components`
(each with a `name`, a `structure`, its own `functionalize`, `copies` and
`place`) in place of `structure`, with `box`, `placement`,
`solvate.within` and `ions`. The keys are in `COMPOSER.md`. `ions`
(`neutralize`, `salt: {concentration: 0.15}`) also works with one structure
that is solvated.

Relative paths in a recipe are taken from the directory of the recipe file. A
key that is not known is an error, with its place in the file.

From Python, the same thing is:

```python
from polysacc.recipe import load_recipe, run

result = run(load_recipe("recipe.yaml"), base=".")
print(result.log)          # result.system, result.topology, result.report, result.files
```

## The log

Every run writes `NAME.log` next to the files:

- the version of PolySacc Studio, of Python and NumPy, and the date;
- the random seed and the complete recipe;
- atom and residue counts, the box, the functionalization report (requested
  and achieved degree of substitution, sites skipped for clashes, charges);
- the topology report: the force-field files read with their checksums, the
  number of terms, the net charge, and anything missing;
- citations for the crystal structure, the residue and linkage data, each
  modification, the ions, the solvent, the force field and the water model;
- warnings (a net charge left on the system, fewer groups placed than
  requested, a water model that is not the standard one of the force field,
  close contacts) and the list of files.

Warnings are also printed to the terminal. A failed command prints
`polysacc: error: ...` and returns status 2.

## Batch runs

A sweep runs one recipe for each of a set of values: chain length, degree of
substitution, crystal size, seed, or anything else in the recipe. Give it on
the command line,

```bash
# chain length
polysacc run recipe.yaml --set structure.dp=10,20,40
# degree of substitution of the first step, for each chain length: a grid of 9 runs
polysacc run recipe.yaml --set structure.dp=10,20,40 \
    --set functionalize.steps.0.ds=0.05,0.1,0.2
# crystal size: both pairs of faces change together
polysacc run recipe.yaml --set structure.faces.0.layers,structure.faces.1.layers=4,6,8
# five different random arrangements
polysacc run recipe.yaml --set seed=1,2,3,4,5
```

or in the recipe file, where it is kept with everything else:

```yaml
sweep:
- {vary: structure.dp, values: [10, 20, 40]}
- {vary: functionalize.steps.0.ds, values: [0.05, 0.1, 0.2]}
- {vary: [structure.faces.0.layers, structure.faces.1.layers], values: [4, 6, 8]}
```

A place is written as the keys that lead to it, joined by dots; entries of a
list are counted from 0 (`functionalize.steps.0` is the first step). Any
key the recipe can have there may be named, written in the file or not; the
section it belongs to (a step, `solvate`, `forcefield`) must exist. Places named together take the same value
together; separate variations are combined as a grid. A `--set` for a place
that the file also varies replaces the values of the file.

Each run goes to a directory of its own under the output directory, named by
its values (`dp-20_ds-0.1`), with its own log, which holds the complete recipe
of that run. `NAME_sweep.csv` in the output directory has one row per run: the
values, the number of atoms and residues, the achieved degree of substitution,
the net charge and the number of warnings. Any single run of a sweep is
identical to running its recipe alone.

All recipes of a sweep are checked before the first one is built, and
`--dry-run` lists the runs without writing. A request that cannot be met in
one of the runs (for example a degree of substitution higher than the sites
in scope allow) does not stop the sweep: it is a warning in that run's log and
on the terminal, and shows in the table.

From Python: `polysacc.recipe.sweep(recipe, base=".")`.
