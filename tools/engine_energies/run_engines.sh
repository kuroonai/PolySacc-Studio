#!/bin/bash
# Single-point energies of the systems written by make_systems.py, with the
# same non-bonded treatment in every engine.
#
# Usage: run_engines.sh SYSTEMS_DIR WORK_DIR
#
# Engines are taken from PATH (gmx, lmp, sander) and from the variables NAMD
# and CHARMM (paths of the namd3 and charmm programs); a missing engine is
# skipped. Outputs stay in WORK_DIR; collect.py reads them.
#
# Settings
#   no box:    every pair is counted, no cut-off, no switching.
#   with box:  particle-mesh Ewald at tight accuracy.
#              CHARMM36: Lennard-Jones force switch from 10 to 12 A.
#              GLYCAM06: Lennard-Jones cut at 10 A with the long-range correction.
#   Water is flexible (no constraints), so the same terms are counted everywhere.
set -u
src="$1"; work="$2"
rm -rf "$work"; mkdir -p "$work"; cp -r "$src"/charmm36 "$src"/glycam06 "$work"/
export GMX_MAXBACKUP=-1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}"
NAMD="${NAMD:-namd3}"; CHARMM="${CHARMM:-charmm}"
have() { command -v "$1" > /dev/null 2>&1; }

for d in "$work"/*/*; do
  name="${d#"$work"/}"; ff="${name%%/*}"; case="${name##*/}"
  echo "== $name"
  vacuum=0; [ "$case" = vacuum_functionalized_crystal ] && vacuum=1

  if have gmx; then ( cd "$d/gromacs" || exit
    if [ $vacuum = 1 ]; then
      # a 14 nm box and a 4.5 nm cut-off: every pair of the structure, no image.
      # Reaction-field with epsilon-rf = 1 is plain Coulomb; grompp warns about it.
      sed '$ s/.*/  14.00000  14.00000  14.00000/' system.gro > sp.gro
      printf '%s\n' 'integrator = md' 'nsteps = 0' 'continuation = yes' 'cutoff-scheme = Verlet' \
        'coulombtype = Reaction-Field' 'epsilon-rf = 1' 'coulomb-modifier = None' 'rcoulomb = 4.5' \
        'vdwtype = cutoff' 'vdw-modifier = None' 'rvdw = 4.5' 'DispCorr = no' 'pbc = xyz' > sp.mdp
      maxwarn=1
    else
      cp system.gro sp.gro
      { printf '%s\n' 'integrator = md' 'nsteps = 0' 'continuation = yes' 'coulomb-modifier = None' \
          'ewald-rtol = 1e-6' 'fourierspacing = 0.08' 'pme-order = 6'
        grep -q force-switch em.mdp || echo 'vdw-modifier = None'
        grep -vE '^(integrator|emtol|nsteps)' em.mdp
        grep -q settles system.top && echo 'define = -DFLEXIBLE'; } > sp.mdp
      maxwarn=0
    fi
    gmx grompp -f sp.mdp -c sp.gro -p system.top -o sp.tpr -maxwarn $maxwarn > grompp_sp.log 2>&1 \
      || echo "  grompp failed: see $d/gromacs/grompp_sp.log"
    gmx mdrun -deffnm sp -ntmpi 1 -pin off -nb cpu < /dev/null > mdrun_sp.log 2>&1 \
      || echo "  mdrun failed: see $d/gromacs/mdrun_sp.log"
  ) fi

  if have lmp; then ( cd "$d/lammps" || exit
    sed -e 's/^thermo  .*/thermo_style custom step pe ebond eangle edihed eimp evdwl ecoul elong etail\nthermo_modify format float %.6f/' \
        -e 's/^minimize.*/run 0/' -e '/^min_style/d' -e '/^write_data/d' \
        -e 's/pppm 1.0e-5/pppm 1.0e-7/' in.min > in.sp
    if [ $vacuum = 1 ] && [ "$ff" = charmm36 ]; then
      # switching beyond every distance in the structure: plain interactions
      sed -i -e 's/^pair_style .*/pair_style      lj\/charmm\/coul\/charmm 48.0 49.0/' \
             -e 's/^dihedral_style .*/dihedral_style  charmm/' in.sp
    fi
    lmp -in in.sp < /dev/null > lmp_sp.log 2>&1 || echo "  lammps failed: see $d/lammps/lmp_sp.log"
  ) fi

  if [ -d "$d/charmm" ]; then ( cd "$d/charmm" || exit
    if have "$NAMD"; then
      sed -e 's/^minimize.*/run 0/' \
          -e 's/^temperature .*/temperature 0\ntimestep 1.0\noutputEnergies 1\nPMETolerance 1.0e-7\nPMEInterpOrder 6/' \
          -e 's/^PMEGridSpacing.*/PMEGridSpacing 0.8/' -e '/^rigidBonds/d' -e '/^useSettle/d' \
          namd_min.conf > namd_sp.conf
      if [ $vacuum = 1 ]; then
        sed -i -e 's/^cutoff .*/cutoff 100.0/' -e 's/^switching .*/switching off/' \
               -e '/^vdwForceSwitching/d' -e '/^switchdist/d' \
               -e 's/^pairlistdist.*/pairlistdist 110.0/' -e '/^PME/d' namd_sp.conf
      fi
      "$NAMD" +p"$OMP_NUM_THREADS" namd_sp.conf > namd_sp.log 2>&1 < /dev/null \
        || echo "  namd failed: see $d/charmm/namd_sp.log"
    fi
    if have "$CHARMM"; then
      sed -e '/^mini/d' -e '/^write/d' charmm_min.inp > charmm_sp.inp
      if [ $vacuum = 1 ]; then
        sed -i 's/^energy atom.*/energy atom vatom switch vswitch cutnb 999.0 ctofnb 998.0 ctonnb 997.0/' charmm_sp.inp
      fi
      "$CHARMM" -i charmm_sp.inp -o charmm_sp.out < /dev/null || echo "  charmm failed"
    fi
  ) fi

  if [ -d "$d/amber" ] && have sander; then ( cd "$d/amber" || exit
    if [ $vacuum = 1 ]; then
      printf 'single point\n &cntrl\n  imin = 1, maxcyc = 1, ncyc = 1, ntb = 0, cut = 9999.0,\n /\n' > sp.in
    else
      printf 'single point\n &cntrl\n  imin = 1, maxcyc = 1, ncyc = 1, ntb = 1, cut = 10.0,\n /\n &ewald\n  dsum_tol = 1.0e-7, order = 6,\n /\n' > sp.in
    fi
    sander -O -i sp.in -p system.prmtop -c system.inpcrd -o sp.out -r sp.rst < /dev/null > sander_sp.log 2>&1 \
      || echo "  sander failed: see $d/amber/sander_sp.log"
  ) fi
done
