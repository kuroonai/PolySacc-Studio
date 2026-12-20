# Changelog

All notable changes to PolySacc Studio. Versions follow
[semantic versioning](https://semver.org/); dates are year-month-day.

## Unreleased (0.1.0.dev0)

Nothing has been released yet. This is what the development version holds.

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
  AppImage; attached to releases by a workflow.
