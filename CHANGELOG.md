# Changelog

All notable changes to PolySacc Studio. Versions follow
[semantic versioning](https://semver.org/); dates are year-month-day.

## Unreleased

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
| Windows 11: the installer, silent, for the current user; then a search path of Windows alone | the twelve recipes; the command-line steps; the window, offscreen; the uninstaller | passed, with one fault: the uninstaller left the installation directory on the search path (corrected after 0.3.0, see "Unreleased") |

Limits: the files tried were built from the source of the tag on this
computer (Windows) and in an Ubuntu 24.04 container (Linux), as the workflow
builds them; they are not the files attached to the release. The script used
was the corrected one of "Unreleased", since the one of the tag leaves out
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
