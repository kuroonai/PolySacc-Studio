#!/bin/bash
# Every engine run behind validation/results: the single-point energies with
# matched settings, then each engine's starter minimization exactly as the
# exporters wrote it.
#
# Usage: validation/run_all.sh [SYSTEMS_DIR [RUNS_DIR]]
#   SYSTEMS_DIR  output of tools/engine_energies/make_systems.py
#                (default validation/systems)
#   RUNS_DIR     work directory, replaced on every run (default validation/runs)
#
# Engines are taken from PATH (gmx, lmp, sander) and from the variables NAMD
# and CHARMM (paths of the namd3 and charmm programs). A missing engine is
# skipped with a message. Every input, settings file and log stays in
# RUNS_DIR; extract.py reads them.
set -u
here="$(cd "$(dirname "$0")" && pwd)"
src="${1:-$here/systems}"; runs="${2:-$here/runs}"
export GMX_MAXBACKUP=-1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}"
NAMD="${NAMD:-namd3}"; CHARMM="${CHARMM:-charmm}"
have() { command -v "$1" > /dev/null 2>&1; }
for engine in gmx lmp sander "$NAMD" "$CHARMM"; do
  have "$engine" || echo "$engine not found: its runs are skipped"
done

echo "#### single-point energies"
# run_engines.sh copies the systems into RUNS_DIR and runs there
bash "$here/../tools/engine_energies/run_engines.sh" "$src" "$runs"
cp "$src/summary.json" "$runs/"

echo "#### starter minimizations"
for d in "$runs"/*/*/; do
  d="${d%/}"; echo "== ${d#"$runs"/}"

  if have gmx; then ( cd "$d/gromacs" || exit
    gmx grompp -f em.mdp -c system.gro -p system.top -o em.tpr > grompp_em.log 2>&1 \
      || echo "  grompp failed: see $d/gromacs/grompp_em.log"
    gmx mdrun -deffnm em -ntmpi 1 -pin off -nb cpu < /dev/null > mdrun_em.log 2>&1 \
      || echo "  mdrun failed: see $d/gromacs/mdrun_em.log"
    # the potential energy of every accepted step, from the energy file
    echo Potential | gmx energy -f em.edr -o em_potential.xvg > energy_em.log 2>&1 \
      || echo "  gmx energy failed: see $d/gromacs/energy_em.log"
    # the starter file ends at a largest force of 1000 kJ/mol/nm, long before
    # the energy levels off; for the figure the same run with emtol = 10
    sed 's/^emtol .*/emtol                    = 10.0/' em.mdp > em_tight.mdp
    gmx grompp -f em_tight.mdp -c system.gro -p system.top -o em_tight.tpr \
      -po mdout_tight.mdp > grompp_em_tight.log 2>&1 \
      || echo "  grompp failed: see $d/gromacs/grompp_em_tight.log"
    gmx mdrun -deffnm em_tight -ntmpi 1 -pin off -nb cpu < /dev/null > mdrun_em_tight.log 2>&1 \
      || echo "  mdrun failed: see $d/gromacs/mdrun_em_tight.log"
    echo Potential | gmx energy -f em_tight.edr -o em_tight_potential.xvg \
      > energy_em_tight.log 2>&1 \
      || echo "  gmx energy failed: see $d/gromacs/energy_em_tight.log"
  ) fi

  if have lmp; then ( cd "$d/lammps" || exit
    lmp -in in.min -log lmp_min.log < /dev/null > lmp_min.out 2>&1 \
      || echo "  lammps failed: see $d/lammps/lmp_min.out"
  ) fi

  if [ -d "$d/charmm" ]; then ( cd "$d/charmm" || exit
    if have "$NAMD"; then
      "$NAMD" +p"$OMP_NUM_THREADS" namd_min.conf > namd_min.log 2>&1 < /dev/null \
        || echo "  namd failed: see $d/charmm/namd_min.log"
    fi
    if have "$CHARMM"; then
      "$CHARMM" -i charmm_min.inp -o charmm_min.out < /dev/null \
        || echo "  charmm failed: see $d/charmm/charmm_min.out"
    fi
  ) fi

  if [ -d "$d/amber" ] && have sander; then ( cd "$d/amber" || exit
    sander -O -i min.in -p system.prmtop -c system.inpcrd -o min.out -r min.rst \
      < /dev/null > sander_min.log 2>&1 || echo "  sander failed: see $d/amber/sander_min.log"
  ) fi
done

echo "#### versions"
first() { grep -h -m1 -e "$1" "${@:2}" 2> /dev/null | head -n 1 | sed 's/^ *//'; }
{
  echo "Runs of $(date +%Y-%m-%d) on $(uname -sr)"
  first 'written by PolySacc Studio' "$runs"/*/*/gromacs/em.mdp | sed 's/^; em starter settings/Input files/'
  have gmx && gmx --version 2> /dev/null | first 'GROMACS version' -
  have lmp && lmp -h < /dev/null 2> /dev/null | first 'Large-scale Atomic' -
  first 'Info: NAMD' "$runs"/*/*/charmm/namd_sp.log
  first '(CHARMM) - ' "$runs"/*/*/charmm/charmm_sp.out
  first 'Amber .* SANDER' "$runs"/*/*/amber/sp.out
  have conda && conda list 2> /dev/null | first '^ambertools ' -
} | tee "$runs/versions.txt"
