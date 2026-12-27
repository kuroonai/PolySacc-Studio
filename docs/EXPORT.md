# Exporting simulation files

After a structure has a complete topology (see `docs/FORCEFIELDS.md`), an
exporter writes the files an MD engine reads. Phase 5 is in progress: the
writers below exist and are checked as described under "How the files are
checked". GROMACS, LAMMPS, AMBER (sander), CHARMM and NAMD have run the
reference systems (see "Runs in the engines").

```python
from polysacc.export import write_amber, write_charmm, write_gromacs, write_lammps

typed, topology = assign(structure, forcefield, registry=registry)
files = write_gromacs(typed, topology, "out/gromacs")   # returns {kind: path}
```

| Engine | Function | Files | Force fields |
|---|---|---|---|
| GROMACS | `write_gromacs` | `system.top`, `system.gro`, `em.mdp`, `nvt.mdp` (and `npt.mdp` with a box) | CHARMM36, GLYCAM06 |
| CHARMM, NAMD | `write_charmm` | `system.psf`, `system.crd`, `system.pdb`, `system.coor`, `system.rtf`, `system.prm`, `charmm_min.inp` (and `system_charmm.psf` with bonds across the box), `namd_min.conf` (and `charmm_nvt.inp`, `charmm_npt.inp`, `namd_nvt.conf`, `namd_npt.conf` with a box) | CHARMM36 |
| AMBER | `write_amber` | `system.prmtop`, `system.inpcrd`, `min.in` (and `nvt.in`, `npt.in` with a box) | GLYCAM06 |
| LAMMPS | `write_lammps` | `system.data`, `system.settings`, `in.min` (and `in.nvt`, `in.npt` with a box) | CHARMM36, GLYCAM06 |

Every topology file is self-contained: it holds exactly the parameters the
structure uses, so no force-field directory is needed at run time. The header
of each file names the force-field files (with checksums) it came from.

## Adding water

`polysacc.build.solvate` fills the box with three-site water before the force
field is assigned:

```python
from polysacc.build import solvate

wet = solvate(structure, padding=12.0, seed=0, registry=registry)
typed, topology = assign(wet, forcefield, registry=registry)
```

A structure without a box gets a rectangular one, `padding` angstrom larger
than the structure on every side. A structure with a box keeps it, with the
empty space it was built with (`structure.padding`). Counterions are added
before solvation, by the functionalization step.

### How many water molecules

The number of molecules follows from a density, `density` in g/cm3 (0.997,
liquid water at 25 C, unless you set another: `solvate.density` in a recipe,
`--solvent-density` on the command line, "Water density" in the window):

    molecules = density x free volume / mass of one molecule
    free volume = volume of the box - volume of the structure

The volume of the structure is its solvent-excluded volume: the space the
surface of a probe sphere of 1.4 A, the size of a water molecule, cannot
enter (Richards 1977, doi:10.1146/annurev.bb.06.060177.001055; Connolly 1983,
doi:10.1107/S0021889883010985). It is counted on a grid of 0.5 A. For a
crystal it comes out at the volume of its unit cells (within about 2 % for a
36-chain crystal, whose surface adds a little), so narrow gaps between chains
that no water molecule can enter are not counted as space for water.

The molecules are placed on a lattice with random orientations, and those
closer than `clearance` (2.4 A) to the structure are left out. Because that
leaves a thin empty shell around the structure, the lattice is made denser in
steps of 2 %, up to 1.35 times the density asked for, until enough molecules
remain; the surplus is then removed at random. If even that is not enough,
which happens for a layer of water only a few molecules thick, the molecules
are let nearer to the structure, down to 1.8 A at most (about the length of a
hydrogen bond from hydrogen to oxygen). The log gives the volumes, the number
of molecules, the density asked for and reached, and the clearance if it was
lowered:

    solvent: 1767 molecules of water
      box volume 94.371 nm3, volume of the structure 41.339 nm3 (solvent-excluded), free volume 53.031 nm3
      density in the free volume: requested 0.9970 g/cm3, reached 0.9968 g/cm3

If the molecules still do not fit, what fits is placed and a warning says how
many are missing; add space around the structure.

This is a starting configuration with the right amount of water, not an
equilibrated liquid: minimize, then equilibrate. For a slab, whose box cannot
change in x and y without straining the crystal, the amount of water decides
the pressure along z; let only z change during equilibration (semi-isotropic
or anisotropic pressure coupling), or check the density of the water far from
the surface after a run at constant volume.

### Water on one side, a layer of water, and Packmol

`solvate(..., region="above")` (or `"below"`) limits the water to one side of
the structure along z; `thickness=` limits it to a layer of that depth beyond
the outermost atoms. The free volume is then that of the zone, and the log
gives its range of z. The zone starts at the height of the centre of mass of
the structure, so that water goes in between groups and ions on the surface;
inside the structure there is no room for it. `polysacc.build.place_in_cell`
sets the lengths of the box and puts the structure at its bottom, middle or
top before the water is added.

Packmol (Martinez et al. 2009, doi:10.1002/jcc.21224; MIT license) can place
the molecules in place of the lattice: `solvate.packer: packmol` in a recipe.
It is optional, a separate program that you install. It is given the
structure as a fixed molecule, the periodic box (`pbc`), a tolerance of 2.0 A
(the usual value of its documentation), and the number of molecules worked
out as above. Checked with Packmol 100.4.0: a sulfated (110) slab with 4634
water molecules above it was packed in under a second and minimized in
GROMACS and LAMMPS without an error. It is used for boxes with right angles
only.

### The minimum-image convention

An atom must not be within the cut-off of two images of another atom, so
every periodic width of the box has to be at least twice the cut-off (Allen
and Tildesley, Computer Simulation of Liquids, 2nd ed., 2017, section 1.6.3).
A run of a recipe checks this for the cut-off of each engine and warns with
the direction that is too narrow. The builders themselves always look at the
nearest image when they measure distances.

A box that passes can still be too small for what is in it. A molecule whose
extent along a periodic direction plus the cut-off exceeds the width of the
box there has atoms within the cut-off of its own image: a long chain across
a narrow box, or one that links two surfaces and is longer than they are
wide. Such a molecule is named in a warning, with its component and the
width that would do (`molecule_image_problems`). A chain or polysaccharide
that fits as it lies, but is longer than the narrowest periodic width less
the cut-off, would meet its image when it turns; that is a warning as well.
Chains bonded to their own image along a direction are endless there by
design and are not looked at in it; water and ions are not looked at.

In the written files water is rigid, the way each engine expects it:
`[ settles ]` in GROMACS (with the flexible form under `#ifdef FLEXIBLE`), the
hydrogen-hydrogen bond and `rigidBonds water` for NAMD and CHARMM, and a
ready-made `fix shake` line, commented out for the minimization, for LAMMPS.

### Choosing the water model

A force-field release can provide several water models. `water_models` lists
them with their standing and a note for the user; `load_forcefield(...,
water=<id>)` reads one, and `solvate(..., solvent=<its solvent>)` places it:

```python
from polysacc.ff import load_forcefield, water_models

for model in water_models("charmm36"):
    print(model.id, model.status, model.solvent, model.note)

forcefield = load_forcefield("charmm36", directory, water="spce")   # warns
wet = solvate(structure, solvent="water_spce", registry=registry)
```

| CHARMM36 water model | `water=` | `solvent=` | Standing |
|---|---|---|---|
| TIP3P, CHARMM form (`TIP3`) | `tip3p` (default) | `water` | standard: the water of the force field |
| SPC | `spc` | `water_spc` | alternative; warning |
| SPC/E | `spce` | `water_spce` | alternative; warning |
| TIP3P-PME, models B and F | `tip3p_pme_b`, `tip3p_pme_f` | `water_tip3p_pme_b`, `water_tip3p_pme_f` | alternative; warning |
| TIP4P, TIP4P/2005, TIP4P-Ew, TIP5P, TIP5P-Ew | `tip4p`, ... | none | refused: they need massless sites, which PolySacc does not write yet |

- The standard model loads silently. An alternative gives a
  `WaterModelWarning` that says why: its file is in `toppar/non_charmm`, which
  the release describes as not part of the CHARMM force field development and
  not exhaustively tested with CHARMM, and the file itself says the ions have
  not been optimized for that water.
- Each water file also holds the ions, so the ion parameters follow the choice.
- The solvent must be the one of the model that was read; otherwise the
  assignment is refused and the message names the model.
- These standings come from the files of the release, not from tests of
  PolySacc. Whether a model suits a study is for the user to judge.

### Water and ions for GLYCAM06

GLYCAM06 names TIP3P as its water (`leaprc.GLYCAM_06j-1`: `HOH = TP3`,
"assumes most users want to use tip3p"), but the water residue and the ions
are not in the GLYCAM release. They are in AmberTools, in its `dat/leap`
directory. Give that directory as well:

```python
forcefield = load_forcefield(
    "glycam06", glycam_directory,
    water_directory="/path/to/ambertools/dat/leap",   # or POLYSACC_FF_GLYCAM06_WATER
)
```

With an installed AmberTools the directory is `$AMBERHOME/dat/leap`. The files
read are the ones `cmd/leaprc.water.tip3p` of AmberTools 26 loads:
`lib/atomic_ions.lib`, `lib/solvents.lib`, `parm/frcmod.tip3p`,
`parm/frcmod.ions1lm_126_tip3p`, `parm/frcmod.ionsjc_tip3p` and
`parm/frcmod.ions234lm_126_tip3p`, each checked against the checksum of that
release. Sodium, potassium and chloride then use the Joung-Cheatham parameters
for TIP3P, calcium the Li/Merz 12-6 set. Without the directory GLYCAM06 is read
as before, and a structure with water or ions is refused at assignment.

TIP3P is the only water model offered for GLYCAM06 so far. AmberTools has
files for others (SPC/E, OPC, TIP4P-Ew and more); they are not set up here.

The AMBER files hold water the way LEaP writes it: the hydrogen-hydrogen
distance is a third bond and the molecule has no angle term (LEaP source,
`unit.c`, `zbUnitIgnoreAngle`). The AMBER programs need that to keep water
rigid. In the structure itself, and in the GROMACS and LAMMPS files, flexible
water has two bonds and the angle of the parameter file instead; the two forms
give the same rigid molecule and slightly different energies when water is
left flexible.

Extra salt beyond the counterions is not added.

## Things to know

- **Incomplete topologies are refused.** Pass `allow_incomplete=True` to write
  one anyway; the files are then marked as not fit for simulation.
- **One family per format.** CHARMM/NAMD files are written only for
  CHARMM-family force fields and AMBER files only for AMBER-family ones. Use
  GROMACS or LAMMPS for either.
- **Chains bonded across the box** (infinite chains): GROMACS files set
  `periodic-molecules = yes`; NAMD and LAMMPS handle such bonds directly.
  CHARMM does not take the nearest image for bonded terms, so the CHARMM files
  use image patches (see "CHARMM: bonds across the box"). AMBER files are
  refused, because the AMBER programs do not apply
  the box to bonded terms (override with `allow_periodic_bonds=True`).
- **Box shape.** Engines want a box whose second and third vectors lean by at
  most half a box length. Where a crystal's box leans more (cellulose II), the
  exporters write the equivalent box that satisfies this; atoms are not moved.
- **Atom order (GLYCAM06).** GLYCAM keeps the reducing-end hydroxyl group and
  each added group as residues of their own. The exporters move their atoms so
  that every residue is one run of atoms; the written atom order can therefore
  differ from the structure's.
- **1-4 scaling.** GLYCAM06 asks for unscaled 1-4 interactions on its own
  dihedrals. AMBER files store the scaling per dihedral. GROMACS and LAMMPS
  files need one scaling for the whole structure and are refused if a
  structure mixes two.
- **GRO precision.** `system.gro` has 3 decimals (0.01 A) by default, the form
  every tool reads. Pass `decimals=` to `write_gromacs` for more.
- **Starter run files** carry conventional settings and a comment saying where
  they come from. Review them before production runs.
- **Cut-off.** The starter files use the usual cut-off of the force field in
  each engine: for CHARMM36 12 A with the Lennard-Jones force switched off
  from 10 A; for GLYCAM06 8 A in AMBER (its default) and 10 A in GROMACS and
  LAMMPS. Pass `cutoff=` (angstrom) to a `write_...` function, or `--cutoff`
  on the command line, to change it; for CHARMM36 the switch then starts 2 A
  before the cut-off and the pair list of CHARMM and NAMD reaches 2 A beyond
  it. Values under 6 A are refused. Only the starter files change.

## How the files are checked

`polysacc.validate.energy.single_point_energy` computes the energy of a finite
structure directly from the topology, with no cut-off. The tests require:

- OpenMM, an independent program, reading the GROMACS, CHARMM and AMBER files
  to reproduce that energy (within 0.001 kcal/mol for the made-up test force
  fields and 0.01 kcal/mol for CHARMM36 and GLYCAM06 on a functionalized
  chain and on a finite crystal with sulfate and methyl groups on its
  surface). OpenMM is installed with the development requirements; it is
  not needed to use PolySacc.
- the LAMMPS files, re-read by a small evaluator in the tests that follows the
  formulas of the LAMMPS manual, to reproduce it as well (finite structures
  only).
- for periodic structures (a crystal with chains bonded across the box; a
  chain with a counterion in water), OpenMM to reproduce the bonded energy from
  the GROMACS and CHARMM files, to give the same total energy with PME from
  both, and to complete a short minimization of the solvated chain.
- the topology files of two small test cases to stay byte-for-byte equal to
  the copies in `tests/golden` (update them with `POLYSACC_UPDATE_GOLDEN=1`
  after an intended change).

## Runs in the engines

On 2026-12-17 the reference systems were exported and run by hand in GROMACS
2025.4 and LAMMPS (10 Dec 2025), both from the Ubuntu 26.04 packages, with the
starter files as written (`gmx grompp -maxwarn 0`). These runs are not part of
the test suite.

| System | Force field | Atoms | GROMACS | LAMMPS |
|---|---|---|---|---|
| Cellulose I-beta crystal, 4 x 4 cells, chains bonded across the box | CHARMM36 | 4032 | minimized | minimized |
| same | GLYCAM06j-1 | 4032 | minimized | minimized |
| Finite crystal with sulfate and methyl groups (and sodium with CHARMM36) | CHARMM36 | 738 | minimized | minimized |
| same, without counterions | GLYCAM06j-1 | 732 | minimized | minimized |
| Sulfated chain with sodium in water | CHARMM36 | 4753 | minimized | minimized |
| same, in SPC/E water | CHARMM36 | 4750 | minimized | minimized |
| same, in TIP3P water with the AmberTools ions | GLYCAM06j-1 | 4753 | minimized | minimized |

Energies before the minimization, against `single_point_energy`:

- LAMMPS prints the bond, angle (with Urey-Bradley) and dihedral energies of
  all seven systems equal to the reference in every printed digit (8 significant
  digits), and the total energy of the finite GLYCAM06 crystal as well
  (6428.8682 kcal/mol), where every pair is counted.
- GROMACS (single precision, coordinates written with `decimals=6`) gives the
  bonded terms and the 1-4 terms within 0.2 kcal/mol of the reference, on
  terms of up to 8000 kcal/mol (2 parts in 100 000).
- Total energies with the same non-bonded treatment in every engine are in
  "Single-point energies across engines" below.

### AMBER: sander and tleap

AmberTools 26 (conda-forge package, in WSL) was used on 2026-12-17 in two ways.

`sander` read the GLYCAM06 files of four systems and minimized each for 2000
steps without errors: a chain in vacuum (87 atoms), a finite cellulose I-beta
crystal (696), the same crystal with sulfate and methyl groups and sodium (738),
and a sulfated chain with sodium in TIP3P water (4753). Before the
minimization its bond, angle, dihedral, van der Waals and 1-4 van der Waals
energies equal the reference in every printed digit (4 decimals). Its
electrostatic energies are lower in size by 3.4 parts in 100 000, because
AMBER's conversion factor (18.2223 squared = 332.0522) differs from the
332.0636 kcal A/mol/e^2 of the reference.

`tleap` built a topology for the same coordinates from a PDB file with the
GLYCAM names, and the two `prmtop` files were compared term by term: atom
types, masses, charges, Lennard-Jones coefficients, bonds, angles, every
dihedral term with its 1-4 scaling, impropers (central atom and parameters),
1-4 pairs, excluded atoms and, with water, the solvent pointers. Eight
structures were compared: a chain, a finite crystal of each of cellulose
I-alpha, II and III_I, a chain with methyl, sulfate, acetyl and carboxylate
groups, a chain with two or three groups on one residue, the functionalized
I-beta crystal, and a sulfated chain with sodium in water.

- The five structures without added groups on a linking oxygen or carbon are
  identical to tleap's in every compared term.
- The others differ only in the charges that PolySacc adjusts where a group
  is attached (+0.031, -0.039, +0.008; see `docs/FORCEFIELDS.md`). tleap leaves
  that adjustment to the user.
- This confirms the improper rule taken from LEaP and the way water is written.
  The order of the outer atoms within an improper was not compared.
- The comparison found one error, now fixed: two groups of the same kind on
  one residue (two sulfates) were written as a single residue with every atom
  name twice.

The atoms within a residue are in the order of the structure, not in the
order of the GLYCAM residue as tleap writes them.

What the runs changed in the exporters:

- GROMACS has no run mode without periodic boundaries. A structure without a
  box is now written in the middle of an empty box, 30 angstrom longer than
  the structure along each axis, with plain cut-off electrostatics in place of
  PME and no `npt.mdp`. Interactions beyond the cut-off are left out.
- LAMMPS with a truncated Coulomb term stopped minimizing the finite GLYCAM06
  crystal after 9 steps. For a GLYCAM06 structure without a box the cut-off is
  now longer than the structure, so every pair is counted. This costs time for
  large structures; solvate them instead.
- `write_data` in the LAMMPS input gets `pair ij` when the force field has
  pair-specific Lennard-Jones parameters, so that the written file keeps them.

Messages to expect:

- GROMACS refuses a box whose shortest side is under twice the cut-off (2.4 nm
  for CHARMM36, 2.0 nm for GLYCAM06). Build a larger crystal.
- GROMACS warns about a net charge with PME when a charged structure has no
  counterions.
- LAMMPS prints "Inconsistent image flags" for chains bonded across the box.
  That is expected for infinite chains.
- Under WSL both programs stopped at start-up in hardware detection (hwloc).
  `export HWLOC_COMPONENTS=-gl,-opencl,-levelzero,-pci` made them start.

## Check the files in your engine

Run this short check after exporting. Each command is run in the directory
the exporter wrote to. The run should finish without errors or warnings about
missing parameters, and the potential energy should fall during the
minimization.

### CHARMM

CHARMM c51b1 (built from source with gfortran 15 in WSL, without MPI) ran
`charmm_min.inp` for the CHARMM36 systems on 2026-12-17.

| System | Atoms | Result |
|---|---|---|
| Finite crystal with sulfate and methyl groups and sodium | 738 | minimized, 1000 steps, no warnings |
| Sulfated chain with sodium in TIP3P water | 4753 | minimized, 1000 steps, no warnings |
| Cellulose I-beta crystal, chains bonded across the box | 4032 | minimized, 1000 steps, no warnings (with image patches, see below) |

Energies before the minimization, against `single_point_energy`:

- The bond, angle, Urey-Bradley and dihedral energies of both minimized
  systems equal the reference in every printed digit (5 decimals).
- For the finite crystal with no truncation (`cutnb 999`), the van der Waals
  energy equals the reference (1919.3077 kcal/mol) and the electrostatic
  energy is 1747.2970 against 1747.2555: larger by 2.4 parts in 100 000,
  because CHARMM's conversion factor (332.0716) differs from the 332.0636 of
  the reference.
- With water, the non-bonded energy (PME) was not compared.

The first runs failed, and the exporter was changed for each cause:

- CHARMM stops on a line longer than its command line. The title lines,
  which list the force-field files, are now wrapped.
- CHARMM needs the atom types declared before it reads the parameters.
  `system.rtf` (types and masses only) is now written and read first.
- CHARMM reads one empty record for a PSF section with no entries. A PSF
  without impropers lacked it, and every later section was read one line off.
  NAMD and OpenMM do not mind either form.
- `image byres select all` re-centred the residues of the chain one by one
  and pulled them apart (bond energy 658 000 kcal/mol). Only segments of
  one-residue molecules (water, ions) are re-centred now.
- With chains bonded across the box, CHARMM ran with a bond energy of 19
  million kcal/mol. Image patches are now written (next section).

### CHARMM: bonds across the box

CHARMM computes a bond from the coordinates as they are, not to the nearest
periodic image. For a chain bonded to its own image, three things are written
(CHARMM documentation, `images.info`, "Image Structure File Patching"):

- `system_charmm.psf`: the PSF without the bonds, angles, dihedrals and
  impropers that cross the box. `system.psf`, which NAMD reads, keeps them.
- Patch residues (`PRES IM01`, ...) in `system.rtf` that list those terms
  between a residue (`1`) and a residue of an image (`2`). Chains with the
  same linkage share one patch.
- One `impatch` command per bond across the box in `charmm_min.inp`, which
  names the image (for example `Z0Z0P1R1`: one box length along the third
  lattice vector).

The command finds a residue by its segment and its number, so no two chains
may have the same segment name. A segment is named after its chain. In a
system of several components the names of chains repeat (two slabs both
number their chains from 1); each later chain of a name is then called `S`
and its number in the system (`S49`, ...). Before 2026-12-26 the names
repeated, and CHARMM patched the first slab twice and the second not at all
(van der Waals energy +218 642 instead of -4 222 kcal/mol at the start).

Two more things follow from how CHARMM treats a crystal:

- `system.crd` is turned to the orientation CHARMM gives a box without right
  angles (a symmetric matrix of lattice vectors; `crystl.info`, "The Lattice
  Coordinate System"). Its title says so. The PDB and `.coor` files keep the
  usual orientation, with the first lattice vector along x. Before this the
  CHARMM input was wrong for any box without right angles.
- The input keeps every image atom (`cutim 999.0 imall`). With only the image
  atoms near the box, CHARMM c51b1 lost the exclusions of the patched bonds
  when the list changed during a minimization (the energy rose by 172 000
  kcal/mol at step 50 of the second minimizer). This costs memory and time
  for large systems.

Checked in CHARMM c51b1 with the I-beta crystal of 4032 atoms: the bonded
energy equals the reference in every printed digit (16044.3985 kcal/mol), the
total is 25216.2292 against 25216.2779 from LAMMPS and 25216.0948 from NAMD,
and 1000 steps of minimization end at 15080.59 kcal/mol without warnings.

Not supported: a box so small that one bonded term reaches more than two
images (the exporter says so and points to the NAMD input).

### NAMD

NAMD 3.0.3 (Linux multicore CUDA build, in WSL) ran `namd_min.conf` for the
same three CHARMM36 systems on 2026-12-17, 1000 steps each, without errors.
This includes the crystal with chains bonded across the box, which CHARMM
could not run from these files at the time (it can now, with image patches).

Energies before the minimization, against `single_point_energy` (kcal/mol;
NAMD prints the angle and Urey-Bradley energies as one number):

| System | Term | NAMD | Reference |
|---|---|---|---|
| Crystal, chains across the box (4032 atoms) | bond | 8044.0945 | 8044.0989 |
| | angle | 1510.7982 | 1510.7985 |
| | dihedral | 6489.5018 | 6489.5011 |
| Functionalized crystal (738) | bond | 1347.7687 | 1347.7702 |
| | angle | 382.4737 | 382.4738 |
| | dihedral | 1133.5166 | 1133.5165 |
| Chain with sodium in water (4753) | bond | 165.9035 | 165.9036 |
| | angle | 51.0409 | 51.0409 |
| | dihedral | 142.1865 | 142.1865 |

- The largest difference is 0.0044 kcal/mol on 8044 (5 parts in 10 million).
- For the functionalized crystal NAMD and CHARMM use the same cut-off and
  force switching in the starter files, and their van der Waals energies
  agree: 1933.3932 and 1933.3871. Their electrostatic energies are not
  comparable (different shifting at the cut-off).
- The first NAMD run read the coordinates from the PDB file, whose three
  decimals moved the bond energy by up to 1.3 kcal/mol. `system.coor` (NAMD's
  binary coordinate file, full precision) is now written and named in
  `namd_min.conf`; the PDB file still supplies the atom names.
- NAMD 3 warns that `1-4scaling` is deprecated in favour of
  `oneFourScaling`. The old name is kept because NAMD 2 reads only that one.
- With water it reports "Ignored ... bonds with zero force constants" and
  that it takes the H-H distance from the angle: both are the rigid water.

### Single-point energies across engines

The same structure and force field should give the same energy in every
engine. On 2026-12-17 the energy before any minimization was computed for
three systems per force field, with the non-bonded settings made the same in
all engines:

- **No box** (finite functionalized crystal with sodium, 738 atoms): every
  pair counted, no cut-off, no switching.
- **With a box** (sulfated chain with sodium in water, 4741 atoms; cellulose
  I-beta crystal with chains bonded across the box, 4032 atoms): particle-mesh
  Ewald at tight accuracy, water flexible. CHARMM36: Lennard-Jones force
  switch from 10 to 12 A. GLYCAM06: Lennard-Jones cut at 10 A with the
  long-range correction.

The comparison was run again on 2026-12-26 with the files of version 0.4.1;
the scripts, the tables and the figures of that run are in `validation/`
(see its `README.md`), together with each program's starter minimization of
the same systems. The two crystals came out the same in every printed digit.
The chain in water has had 4741 atoms since the water placement was changed
(it had 4753, four more water molecules, on 2026-12-17), so its rows below
are those of the second run; its bonded energies did not change.

Energies in kcal/mol. "Bonded" is bonds, angles, Urey-Bradley, dihedrals and
impropers; the van der Waals and electrostatic columns include the 1-4 pairs.
The reference (`single_point_energy`) has no non-bonded part with a box.

**CHARMM36**

| System | Program | Bonded | van der Waals | Electrostatic | Total |
|---|---|---|---|---|---|
| Functionalized crystal, no box | reference | 2863.7605 | 1919.3077 | 1747.2555 | 6530.3238 |
| | GROMACS 2025.4 | 2863.7739 | 1919.2935 | 1747.2514 | 6530.3298 |
| | LAMMPS | 2863.7606 | 1919.3077 | 1747.2555 | 6530.3238 |
| | NAMD 3.0.3 | 2863.7590 | 1919.3139 | 1747.2645 | 6530.3374 |
| | CHARMM c51b1 | 2863.7605 | 1919.3077 | 1747.2970 | 6530.3653 |
| Chain in water | reference | 359.1310 | | | |
| | GROMACS | 359.1300 | -847.1635 | 748.1644 | 260.1291 |
| | LAMMPS | 359.1310 | -843.5590 | 748.0569 | 263.6289 |
| | NAMD | 359.1309 | -843.5432 | 748.2098 | 263.7974 |
| | CHARMM | 359.1310 | -843.5591 | 747.9117 | 263.4836 |
| Crystal, chains across the box | reference | 16044.3985 | | | |
| | GROMACS | 16044.2639 | -846.0899 | 10008.8623 | 25206.9790 |
| | LAMMPS | 16044.3985 | -837.1575 | 10009.0369 | 25216.2779 |
| | NAMD | 16044.3945 | -837.1363 | 10008.8367 | 25216.0948 |
| | CHARMM | 16044.3985 | -837.1576 | 10008.9882 | 25216.2292 |

**GLYCAM06**

| System | Program | Bonded | van der Waals | Electrostatic | Total |
|---|---|---|---|---|---|
| Functionalized crystal, no box | reference | 1476.8657 | 1792.8448 | 2429.4800 | 5699.1904 |
| | GROMACS | 1476.8831 | 1792.8346 | 2429.4694 | 5699.1874 |
| | LAMMPS | 1476.8656 | 1792.8447 | 2429.4800 | 5699.1904 |
| | sander (AmberTools 26) | 1476.8657 | 1792.8448 | 2429.3960 | 5699.1000 |
| Chain in water | reference | 180.5004 | | | |
| | GROMACS | 180.4989 | -527.2302 | 807.8705 | 461.1401 |
| | LAMMPS | 180.5004 | -527.2206 | 807.9468 | 461.2267 |
| | sander | 180.5782 | -527.2429 | 807.8409 | 461.1800 |
| Crystal, chains across the box | reference | 8658.5748 | | | |
| | GROMACS | 8658.4178 | -1421.6938 | 17326.8642 | 24563.5755 |
| | LAMMPS | 8658.5748 | -1421.9436 | 17326.8511 | 24563.4823 |

AMBER files are not written for the crystal with chains across the box (see
"Rules that apply to every format").

**A system of several components** (added on 2026-12-26;
`tools/engine_energies/slabs_with_chains.yaml`): two sulfated (110) surface
slabs with chains bonded across the box, three chains of methyl cellulose,
water and sodium between them, 35 100 atoms.

| Force field | Program | Bonded | van der Waals | Electrostatic | Total |
|---|---|---|---|---|---|
| CHARMM36 | reference | 99308.7808 | | | |
| | GROMACS | 99308.8432 | -4277.7008 | 67158.2218 | 162189.2925 |
| | LAMMPS | 99308.7803 | -4222.5376 | 67162.4930 | 162248.7358 |
| | NAMD | 99308.7520 | -4222.3778 | 67160.9897 | 162247.3639 |
| | CHARMM | 99308.7808 | -4222.5382 | 67161.8470 | 162248.0897 |
| GLYCAM06 | reference | 53463.0996 | | | |
| | GROMACS | 53463.3843 | -5332.8442 | 108424.6654 | 156555.2103 |
| | LAMMPS | 53463.0992 | -5332.7272 | 108423.9722 | 156554.3442 |

The first run of this system found the repeated segment names in the CHARMM
files ("CHARMM: bonds across the box" above); the row of CHARMM is from the
corrected files.

**Stated tolerance.** With the same functional form, the engines agree with
each other and with the reference within:

- 0.1 kcal/mol in the total energy without a box (largest difference 0.09,
  on 5699);
- 0.2 kcal/mol in the bonded energy, 0.05 in the van der Waals energy and
  0.35 in the electrostatic energy with a box, where the electrostatic energy
  is the sum of Ewald parts of up to 110 000 kcal/mol each.

**Differences larger than that, and their cause.** Each was traced to a
difference between the programs, not between the files:

- *GROMACS force switch (CHARMM36, with a box): -3.60 and -8.93 kcal/mol in
  the van der Waals energy (-3.62 for the chain in water as it was on
  2026-12-17, to which the formulas below were applied).* GROMACS switches the Lennard-Jones force with a
  different function from the one CHARMM, NAMD and LAMMPS (`charmmfsw`) use,
  and does not switch the 1-4 pairs. Evaluating both published formulas on
  the same pairs gives -3.62 and -8.91 kcal/mol, and for the crystal without
  a box the GROMACS formula gives 1932.55 against 1932.54 from GROMACS, the
  CHARMM formula 1933.3871 against 1933.3871 from CHARMM and LAMMPS. The
  forces inside 10 A are the same; `force-switch` is the setting GROMACS
  documents for CHARMM36.
- *Conversion factor of the electrostatic energy.* CHARMM uses 332.0716 and
  AMBER 332.0522 kcal A/mol/e^2, against 332.0636 or 332.0637 in the others:
  +0.042 (CHARMM) and -0.083 (sander) kcal/mol for the crystals without a box.
- *Long-range Lennard-Jones correction (GLYCAM06 crystal): 0.25 kcal/mol.*
  GROMACS and LAMMPS average the dispersion coefficient differently: their
  corrections are -232.39 and -232.65 kcal/mol, which accounts for it.
- *Water in sander: +0.078 kcal/mol bonded.* The AMBER file carries the
  hydrogen-hydrogen bond of TIP3P as LEaP writes it (1.5136 A); the built
  water has 1.5139 A, from the bond length and angle.
- *GROMACS bonded energy: up to 0.16 kcal/mol on 16 000.* Single precision.
  NAMD's GPU build shows the same effect at 0.02.

To repeat the comparison: `tools/engine_energies/make_systems.py` writes the
systems, `run_engines.sh` runs the engines that are installed, and
`collect.py` prints the tables above.

The starter files differ in one setting that these runs did not use: for
GLYCAM06 with a box the AMBER input cuts at 8 A (AMBER's default), the
GROMACS and LAMMPS inputs at 10 A.

**GROMACS**

```bash
gmx grompp -f em.mdp -c system.gro -p system.top -o em.tpr
gmx mdrun -deffnm em
```

**NAMD** (or CHARMM with `charmm -i charmm_min.inp`)

```bash
namd3 namd_min.conf
```

**AMBER**

```bash
sander -O -i min.in -p system.prmtop -c system.inpcrd -o min.out -r min.rst
```

**LAMMPS**

```bash
lmp -in in.min
```

### Equilibration after the minimization

For a structure with a box every engine also gets two starter inputs for
equilibration: 100 ps at constant volume, then 100 ps at constant pressure,
both at 300 K with a time step of 2 fs and the bonds to hydrogen held fixed.
Each reads what the step before it wrote, so they run in this order:

| Engine | Constant volume | Constant pressure |
|---|---|---|
| GROMACS | `gmx grompp -f nvt.mdp -c em.gro -p system.top -o nvt.tpr`, `gmx mdrun -deffnm nvt` | `gmx grompp -f npt.mdp -c nvt.gro -t nvt.cpt -p system.top -o npt.tpr`, `gmx mdrun -deffnm npt` |
| AMBER | `sander -O -i nvt.in -p system.prmtop -c min.rst -o nvt.out -r nvt.rst` | `sander -O -i npt.in -p system.prmtop -c nvt.rst -o npt.out -r npt.rst` |
| LAMMPS | `lmp -in in.nvt` (reads `system_min.data`) | `lmp -in in.npt` (reads `system_nvt.data`) |
| CHARMM | `charmm -i charmm_nvt.inp` (reads `system_min.crd`) | `charmm -i charmm_npt.inp` (reads `system_nvt.rst`) |
| NAMD | `namd3 namd_nvt.conf` (reads `system_min.coor`) | `namd3 namd_npt.conf` (reads `system_nvt.coor`, `.vel`, `.xsc`) |

What each engine uses:

| | Thermostat | Barostat | Bonds to hydrogen |
|---|---|---|---|
| LAMMPS | Nose-Hoover (`fix nvt`, 100 fs) | Nose-Hoover (`fix npt`, 1000 fs) | `fix shake` (hydrogens by their mass, water by its angle type) |
| CHARMM | Hoover (`dyna cpt`, `tmass 2000`) | Langevin piston (`pcons`, piston mass of 0.12 amu per atom, the rule of the inputs written by CHARMM-GUI) | `shake bonh param` |
| NAMD | Langevin (damping 1 /ps) | Langevin piston (period 100 fs, decay 50 fs) | `rigidBonds all` |

At constant pressure the box changes as the structure allows, in every engine
the same way: all lengths together for molecules in water; for a surface slab
only the height (`z` in LAMMPS, `useConstantArea` in NAMD, a piston mass along
z only in CHARMM), so that the crystal keeps its lattice; for other structures
with chains bonded across the box each length on its own. CHARMM is the one
exception: its crystal type decides what may change, so a box with right
angles is named orthorhombic and each length changes on its own, also in plain
water. A structure without
a box gets the minimization input only.

These files are starting points, not a protocol: temperature, length, output
and the coupling should be set to what the study needs. They were run in the
engines on 2026-12-26 (shortened to 500 steps each: a chain in water with both
force fields, a surface slab in water and a crystal of endless chains).

To compare numbers, not just see the run finish: for a finite structure, the
energy the engine prints at step 0 with no cut-off should match
`single_point_energy(typed, topology)["total"]` (kcal/mol; 1 kcal = 4.184 kJ).
With the starter files' cut-offs the non-bonded part differs slightly, so
compare the bond, angle and dihedral terms.

The energy checks against OpenMM can be run on any system:

```bash
python -m pip install -r requirements-dev.txt
python -m pytest tests/test_export.py
```

If a run fails or an energy disagrees, please report the engine version, the
command and the message.

The engine runs are not part of the test suite, because the engines are not
installed where the tests run; `tools/engine_energies/` repeats them.
