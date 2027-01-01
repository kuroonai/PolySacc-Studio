<img src="packaging/icon.png" alt="" width="72" align="right">

# PolySacc Studio

Polysaccharide structure and simulation-input builder. It builds
polysaccharide structures, functionalizes them chemically, and writes complete,
ready-to-run input files for GROMACS, CHARMM, NAMD, AMBER, and LAMMPS.

**Status: version 0.7.1 (2027-01-01).** It is validated
for cellulose: crystals, nanocrystals, surfaces, fibrils and chains. Other
polysaccharides can be built as single chains from a sequence; they are not
validated, and there are no crystal packings for them yet. `CHANGELOG.md`
lists what each version holds. What works:

- cellulose Iα, Iβ, II and III_I crystals of any size, from published crystal
  structures; since 0.7.0 also α-chitin and β-chitin (`chitin_alpha`,
  `chitin_alpha_O6B`, `chitin_beta`; tutorial 17)
- cross-sections bounded by chosen crystal faces, for example (110), (1-10),
  (100), (010)
- finite crystals and crystals with infinite (periodic) chains
- since 0.6.0: sizes in angstrom in
  place of counts (`thickness`, `span`, `length`; `--face 1 1 0 35A`,
  `--length 100`), rounded up to whole layers and residues; named
  cross-sections with their sources (`--section fibril_36_hexagonal`); and
  bundles of crystals side by side, hexagonal, square or in a row, parallel
  or antiparallel (`--bundle 7 48`; `docs/CLI.md`, `docs/COMPOSER.md`,
  tutorial 16)
- since 0.7.0: any cross-section sheet by sheet (`--sheets 3 4 4 4 3`: the
  number of chains in each sheet); ready-made 18- and 24-chain fibrils next
  to the 36-chain ones (`--section fibril_18_34443`; tutorial 18); lengths in
  angstrom or nanometres, written (`thickness: 3.5 nm`, `--length 10nm`) and
  shown in the window (View > Lengths in); window controls for sizes,
  ready-made cross-sections and bundles
- projects: the window saves its form as a recipe file (File > Save project)
  and opens the project worked on last when it starts, so work is picked up
  where it was left; the same file runs with `polysacc run`
- surface slabs: any face parallel to the chains as the surface, periodic
  along it and at right angles to z; or any crystal turned so that a chosen
  face looks along +z (`--slab`, `--up`; see `docs/CLI.md`)
- single chains of any length, straight or as a random coil that avoids
  itself (`--coil`; `docs/BUILDER.md`, "Random coils"); for sequences whose
  default torsions bring residues too close, a search for the nearest
  torsions without contacts (`--torsion-search`); a sequence ending in
  `-OME` gives the methyl glycoside
- PDB, mmCIF, GRO, and XYZ files
- a general builder for linear and branched oligo- and polysaccharides from
  a sequence such as `DManpa1-6[DManpa1-3]DManpb1-4DGlcpb1-OH`, with
  alpha/beta glucose, galactose, mannose and xylose, N-acetylglucosamine and
  the uronates of glucose, galactose, mannose and gulose (chitin, hyaluronan,
  pectin and alginate chains), and since 0.2.0 L-fucose, L-rhamnose,
  N-acetylgalactosamine and L-iduronate, and since 0.3.0 glucosamine
  (chitosan; CHARMM36) and L-arabinofuranose; and (1->2), (1->3),
  (1->4) and (1->6) linkages (see `docs/BUILDER.md`)
- a polymer generator that writes the sequence of a polysaccharide from the
  units of its backbone, their number and its side chains (share or number
  of branch points, random or evenly spaced, branches on branches), with
  thirteen named polysaccharides whose numbers come from the literature
  (dextran, amylopectin, glycogen, galactomannans, pullulan, laminarin,
  glucuronoxylan, alginates, homogalacturonan, konjac glucomannan, barley
  beta-glucan): `polysacc build polymer dextran --length 200`
  (see `docs/POLYMERS.md`)
- systems of several components in one box (since 0.4.0): surfaces, crystals
  and chains, each with its own modifications, pinned by hand or placed at
  random without overlaps, with solvent in a chosen region, salt and
  neutralizing ions; from a recipe file or the page System of the window
  (see `docs/COMPOSER.md`)
- functionalization: sulfate half-ester, carboxylate (oxidized C6), phosphate
  (three protonation states), amine (C6), acetyl and methyl groups, placed by
  hydroxyl position (O2, O3, O6; O1 and O4 on the chain ends), crystal face,
  surface or bulk, chain end, or an exact site list; to a target degree of
  substitution; random, uniform or blockwise; with counterions and a report

- force-field assignment with CHARMM36 carbohydrates and GLYCAM06j-1: atom
  types, charges and all bonded and non-bonded parameters, with a report of
  anything missing
  (see `docs/FORCEFIELDS.md`; the force-field files are downloaded separately)

- export to GROMACS, CHARMM/NAMD, AMBER and LAMMPS files, with starter inputs
  for minimization and equilibration (the files are checked by energy against
  an independent reader; GROMACS, LAMMPS, AMBER, CHARMM and NAMD have
  minimized the reference systems, and their single-point energies agree
  within the tolerance stated in `docs/EXPORT.md`; the scripts, tables and
  figures of these runs are in `validation/`)
- solvation with water at a density you set: the number of molecules is the
  density times the box volume less the solvent-excluded volume of the
  structure (`docs/EXPORT.md`, "Adding water") (CHARMM36: TIP3P by default; SPC, SPC/E and TIP3P-PME
  with a warning. GLYCAM06: TIP3P, with the water and ion files of AmberTools)
- a simulation cell you lay out: box lengths, the structure at the bottom,
  middle or top of the box, water everywhere or only above or below the
  structure, or as a layer of set depth; optionally placed by Packmol
  (`docs/CLI.md`, "The simulation cell and where the water goes")
- surface charge density per solvent-accessible area or per area of the outer
  shape, and for the crystal faces that carry the groups alone
- a check of the box against the minimum-image convention for each engine

- the `polysacc` command line, recipe files and batch runs (`docs/CLI.md`)
- figures for papers and talks: `polysacc figure` and the tab Figure of the
  window draw a model from a figure file (layers of atoms with their own look
  and colour, rings, surfaces, hydrogen bonds, labels, scale bar, colour key,
  several views) as PNG, JPEG, TIFF, PDF, SVG or EPS at a stated size, a
  turning movie, or a 3D model file (`docs/FIGURES.md`)
- the graphical interface, `polysacc studio`: a form, live counts and a 3D view
  with atom picking (`docs/GUI.md`); for a system of several components, a
  plan on which the named components are dragged into place
- running the starter minimization in an installed simulation program
  (`polysacc minimize`, or Build > Run the minimization in the window)

Not included: GROMOS 56A6_CARBO (it has no parameters for the functional
groups, and its files carry no license), a GPU path (a build of 418,000 atoms
takes under a minute on one core; `docs/PERFORMANCE.md`), and signed
installers.

Start with the tutorials in `docs/tutorials/`: nineteen worked examples with
recipes, pictures, command lines and the steps in the window, among them a
sulfated (110) surface under water, the figures of a nanocrystal for a paper,
a bundle of seven fibrils in water, a nanocrystal of chitin, and one project
that uses most of the program at once (tutorial 19).

Website with the instructions, tutorials and screenshots:
<https://kuroonai.github.io/PolySacc-Studio/> (built from `website/` and
`docs/` by `tools/make_site.py` and MkDocs).

See the manual (`docs/manual/polysacc_manual.pdf`), the roadmap in
`CLAUDE.md` and the design in `docs/ARCHITECTURE.md`.

## Install

Each release carries installers that need nothing else installed, not even
Python:

| System | File | Notes |
|---|---|---|
| Windows | `polysacc-studio-<version>-windows-x86_64-setup.exe` | Start-menu entry, optional `polysacc` on the search path, uninstaller. Also a `.zip` of the same directory. |
| Linux | `polysacc-studio-<version>-linux-x86_64.AppImage` | One file; make it executable and run it. `--cli` as first argument gives the command line. Needs a C library (glibc) of version 2.38 or newer: Ubuntu 24.04, Debian 13 and Fedora 43 were tried; Ubuntu 22.04 is too old. Also a `.tar.gz`. |
| macOS | `polysacc-studio-<version>-macos-arm64.dmg` | Apple silicon. Not yet tried on a Mac by a person. |

The installers are not code-signed. Windows shows "Windows protected your
PC": choose More info > Run anyway. macOS asks for right click > Open. Each
release has `SHA256SUMS.txt` to check a download against.

The force-field files are not part of the program. Download them once and say
where they are (`polysacc config`, or Tools > Settings in the window); the
tutorials start with these steps. The Windows installer and the Linux files
were tried on systems with nothing else installed, last for 0.4.0: all
fourteen tutorials of that version ran (`CHANGELOG.md`).

The installers are built from this source with
`python packaging/build_installer.py` (PyInstaller, and Inno Setup on
Windows); `packaging/README.md` describes that, how a release is published,
and what signing would need. The manual also explains how to install GROMACS,
LAMMPS, AmberTools, NAMD, CHARMM and Packmol on each system and how to link
them.

## Install from source

You need Python 3.11 or newer and git.

```bash
git clone https://github.com/kuroonai/PolySacc-Studio.git
cd PolySacc-Studio
python -m venv .venv
```

Activate the environment:

| System | Command |
|---|---|
| Windows (PowerShell) | `.venv\Scripts\Activate.ps1` |
| Windows (cmd) | `.venv\Scripts\activate.bat` |
| macOS, Linux | `source .venv/bin/activate` |

Then install:

```bash
python -m pip install --upgrade pip
python -m pip install -r requirements-dev.txt
```

That installs the dependencies, the development tools, and PolySacc itself in
editable mode. To install only what is needed to use the library:

```bash
python -m pip install .
```

`requirements-lock.txt` lists the exact versions the tests last passed with,
for a reproducible setup.

## Check the installation

```bash
pytest          # all tests
ruff check src tests tools
mypy
```

## Command line

```bash
# a cellulose I-beta crystal bounded by (110) and (1-10) faces, 20 residues long
polysacc build crystal cellulose_Ibeta --face 1 1 0 6 --face 1 -1 0 6 --dp 20 -p my_cnc
# sulfate half-esters on surface O6 groups, with sodium counterions
polysacc functionalize sulfate --ds 0.05 --positions O6 --location surface \
    --counterion sodium -p my_cnc
# CHARMM36 in water; files and starter inputs for GROMACS and NAMD
polysacc export gromacs namd --forcefield charmm36 --ff-dir /path/to/toppar \
    --solvate 12 -p my_cnc

# since 0.6.0: a named 36-chain cross-section, 100 A long
polysacc build crystal cellulose_Ibeta --section fibril_36_hexagonal --length 100 -p fibril
# seven such fibrils of infinite chains side by side, 48 A from centre to centre
polysacc build crystal cellulose_Ibeta --section fibril_36_hexagonal --length 30 \
    --periodic-chain --bundle 7 48 -p bundle
```

Each command updates `my_cnc/recipe.yaml` and runs it; `polysacc run
recipe.yaml` runs a recipe written by hand, `--set structure.dp=10,20,40` makes
it a batch run over those values, and `--dry-run` checks without writing. Every run writes a log with the version, the inputs, the seed and the
citations. See `docs/CLI.md`.

`polysacc studio` opens the same workflow as a window (`pip install
polysacc[gui]`); it reads and writes the same recipe files. See `docs/GUI.md`.

## Example (Python)

```python
from polysacc.build import Face, Faces, Supercell, build_chain, build_crystal
from polysacc.io import write_gro, write_pdb

# An 18-chain cellulose I-beta crystal, 20 residues long, with
# (110), (1-10) and (100) faces exposed.
section = Faces((Face((1, 1, 0), 4), Face((1, -1, 0), 5), Face((1, 0, 0), 6)))
crystal = build_crystal("cellulose_Ibeta", section, dp=20)
write_pdb(crystal, "cnc_18chain.pdb")

# Bulk cellulose I-alpha with infinite chains, periodic in all directions.
bulk = build_crystal(
    "cellulose_Ialpha", Supercell(4, 4, periodic=(True, True)), repeats=4, periodic_chain=True
)
print(bulk.density())  # g/cm^3
write_gro(bulk, "bulk.gro")

# A single chain of 12 residues.
chain = build_chain(["bDGlcp"] * 12, "b14")
```

Build other polysaccharides from a sequence (`docs/BUILDER.md`):

```python
from polysacc.build import build_glycan

amylose = build_glycan("{DGlcpa1-4}19DGlcpa1-OH")
branched = build_glycan("DManpa1-6[DManpa1-3]DManpb1-4DGlcpb1-OH")
```

Functionalize a crystal:

```python
from polysacc.chem import Counterions, Scope, Step, Target, functionalize

steps = [
    # sulfate half-esters on O6, only on the two (110) faces
    Step("sulfate", Target(ds=0.05), Scope(positions=("O6",), faces=((1, 1, 0), (-1, -1, 0)))),
    # then carboxylate groups anywhere on the surface, spread evenly
    Step("carboxylate", Target(ds=0.08), Scope(location="surface"), pattern="uniform"),
]
modified, report = functionalize(crystal, steps, seed=2026, counterions=Counterions("sodium"))
print(report.summary())     # sites, achieved degree of substitution, charges
write_pdb(modified, "cnc_modified.pdb")
```

The degree of substitution is the number of substituents per residue of the
whole structure. The same input and seed always give the same structure, and
`report.steps[i].sites` lists every modified site as (chain index, residue
number, position).

## How it is organized

```
src/polysacc/
  core/       molecule model (System), unit-cell mathematics
  defs/       schema and loader for definition files
  data/       residue, linkage, crystal, modification, ion and solvent definitions
              (YAML, each with its source)
  build/      chain and crystal builders, solvation
  chem/       functionalization: site selection, group placement, counterions
  ff/         force fields: CHARMM and AMBER file readers, type and parameter assignment
  export/     GROMACS, CHARMM/NAMD, AMBER and LAMMPS writers
  io/         PDB, mmCIF, GRO, XYZ
  validate/   checks on built structures
  recipe/     the recipe file (one file for a whole build) and the function that runs it;
              figure files
  draw/       figures: pages, vector files, the 3D painter
  cli/        the `polysacc` command: argument parsing only
  gui/        the `polysacc studio` window: widgets only (optional install)
tests/        test suite
tools/        development scripts (regenerate data files, engine comparison, profiling)
validation/   the engine runs behind the paper: scripts, result tables and figures
docs/         manual, tutorials, architecture, force fields, export, builder, command line,
              window, performance, developer guide, license review
packaging/    installer build and the install test
reference/    inventory of the codes, papers and force fields this work builds on
```

Residues, linkages, crystals and modifications are data, not code. A new one is added by
writing a YAML file and loading its directory with
`Registry.add_directory(...)`; no source change is needed.

## Sources and modelling choices

- Cellulose Iβ: Nishiyama, Langan, Chanzy, *J. Am. Chem. Soc.* 2002, 124, 9074
  (doi:10.1021/ja0257319), from Crystallography Open Database entry 4114994.
- Cellulose Iα: Nishiyama, Sugiyama, Chanzy, Langan, *J. Am. Chem. Soc.* 2003,
  125, 14300 (doi:10.1021/ja037055w), from COD entry 4114383.
- Cellulose II: Langan, Nishiyama, Chanzy, *Biomacromolecules* 2001, 2, 410
  (doi:10.1021/bm005612q), transcribed from the table in the paper. Two
  antiparallel chains. The table has no hydroxyl hydrogens; they are placed
  to follow the hydrogen bonds of the neutron study of cellulose II (Langan,
  Nishiyama, Chanzy, *J. Am. Chem. Soc.* 1999, 121, 9940,
  doi:10.1021/ja9916254), which differ between the two chains.
- Cellulose III_I: Wada, Chanzy, Nishiyama, Langan, *Macromolecules* 2004, 37,
  8548 (doi:10.1021/ma0485585), transcribed from the table in the paper,
  including its hydroxyl hydrogen positions.
- The Iβ database entry has no hydroxyl hydrogens. They are placed to follow
  the hydrogen-bond pattern published in the paper; where a chain has no
  neighbour to bond to (surfaces, chain ends) they are placed to avoid other
  atoms. These positions are modelled and should be relaxed by energy
  minimization. Each built structure records how many were placed each way.
- Carbon-bound hydrogens come from the crystal files as deposited.
- Substituent groups are placed with bond lengths and angles taken from
  force-field files (GLYCAM06 for sulfate and carboxylate, CHARMM36 for
  methyl and acetyl; each definition file names its source). This geometry
  only gives a starting structure. The torsions are scanned in 30 degree
  steps and the conformer with the most room is kept; a site is skipped when
  no conformer keeps every atom at least 1.5 A (adjustable) from the atoms
  around it.
- A site counts as "surface" when a water-sized probe (1.4 A) can touch its
  hydroxyl oxygen (Shrake and Rupley, doi:10.1016/0022-2836(73)90011-9, with
  Bondi radii, doi:10.1021/j100785a001). A site is on a crystal face when it
  is exposed, its chain is in the outermost layer of that face, and its
  oxygen is on the outer side of its residue.
- Counterions are placed 5 A from their group as a starting position only.

## Reference material

`reference/INVENTORY.md` lists every third-party code, paper and force field
studied, with its URL, version and checksum. That material is not stored in
this repository.

## License

MIT. See `LICENSE`.
