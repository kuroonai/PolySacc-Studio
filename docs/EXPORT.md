# Exporting simulation files

After a structure has a complete topology (see `docs/FORCEFIELDS.md`), an
exporter writes the files an MD engine reads. Phase 5 is in progress: the
writers below exist and are checked as described under "How the files are
checked"; runs in the engines themselves are still to be done.

```python
from polysacc.export import write_amber, write_charmm, write_gromacs, write_lammps

typed, topology = assign(structure, forcefield, registry=registry)
files = write_gromacs(typed, topology, "out/gromacs")   # returns {kind: path}
```

| Engine | Function | Files | Force fields |
|---|---|---|---|
| GROMACS | `write_gromacs` | `system.top`, `system.gro`, `em.mdp`, `nvt.mdp`, `npt.mdp` | CHARMM36, GLYCAM06 |
| CHARMM, NAMD | `write_charmm` | `system.psf`, `system.crd`, `system.pdb`, `system.prm`, `charmm_min.inp`, `namd_min.conf` | CHARMM36 |
| AMBER | `write_amber` | `system.prmtop`, `system.inpcrd`, `min.in` (and `nvt.in`, `npt.in` with a box) | GLYCAM06 |
| LAMMPS | `write_lammps` | `system.data`, `system.settings`, `in.min` | CHARMM36, GLYCAM06 |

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
than the structure on every side. A structure with a box keeps it. Water
molecules are placed on a lattice at the density of liquid water with random
orientations, and those closer than `clearance` (2.4 A) to the structure are
left out. This is a starting configuration, not an equilibrated liquid:
minimize, then equilibrate at constant pressure. Counterions are added before
solvation, by the functionalization step.

In the written files water is rigid, the way each engine expects it:
`[ settles ]` in GROMACS (with the flexible form under `#ifdef FLEXIBLE`), the
hydrogen-hydrogen bond and `rigidBonds water` for NAMD and CHARMM, and a
ready-made `fix shake` line, commented out for the minimization, for LAMMPS.

Water has parameters in CHARMM36 (residue `TIP3`). For GLYCAM06 the water
residue is in `solvents.lib` of AmberTools, which is not part of the GLYCAM
release read here, so a solvated GLYCAM structure is refused at assignment;
export the dry structure and add water with the AMBER tools. Extra salt beyond
the counterions is not added.

## Things to know

- **Incomplete topologies are refused.** Pass `allow_incomplete=True` to write
  one anyway; the files are then marked as not fit for simulation.
- **One family per format.** CHARMM/NAMD files are written only for
  CHARMM-family force fields and AMBER files only for AMBER-family ones. Use
  GROMACS or LAMMPS for either.
- **Chains bonded across the box** (infinite chains): GROMACS files set
  `periodic-molecules = yes`; NAMD and LAMMPS handle such bonds directly. The
  CHARMM input carries a note that image patches are needed and are not
  written. AMBER files are refused, because the AMBER programs do not apply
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

## Check the files in your engine

The files have not yet been run in the MD engines themselves. Until that is
done as part of the test suite, run this short check after exporting. Each
command is run in the directory the exporter wrote to. The run should finish
without errors or warnings about missing parameters, and the potential energy
should fall during the minimization.

**GROMACS**

```bash
gmx grompp -f em.mdp -c system.gro -p system.top -o em.tpr
gmx mdrun -deffnm em
```

A structure without a box (a single chain, a finite crystal) needs one first:
`gmx editconf -f system.gro -o system.gro -d 1.5`.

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

Not yet done: a minimization in GROMACS, NAMD or CHARMM, AMBER and LAMMPS
themselves (see the section above for how to run one), and any check of
periodic LAMMPS or AMBER files.
