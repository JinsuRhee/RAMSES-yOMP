#!/bin/bash
#############################################################################
# test2_orbit: all runs (TEST ONLY)
#   For every N, eccentricity, assignment kernel and ghost option:
#     mg + exact ghosts   (mg_exact.nml, sub2_debug_bc='livebc')
#     mg + isolated       (mg_iso.nml,   sub2_debug_bc='isolated')
#   then a time-step series at N = NSTEP_N (exact ghosts, cic, e = 0).
#   Results: <t2_outdir>/<run>/orbit.txt, output_XXXXX/, summary.txt
#
# Usage (in this folder, after make):
#   ./run_all.sh
#   NLIST="32 64" ELIST="0.0" ALIST="cic tsc" NORBIT=5 ./run_all.sh
#   THREADS=4 STEPLIST="" ./run_all.sh          # skip the time-step series
#
# Cost (MG, 4 threads, tol 1e-10, 200 steps/orbit, 10 orbits):
#   N = 32 ~ 10 s, 64 ~ 1-2 min, 128 ~ 15 min per run
#############################################################################
NLIST=${NLIST:-"32 64 128"}
ELIST=${ELIST:-"0.0 0.5"}
ALIST=${ALIST:-"cic tsc"}
GLIST=${GLIST:-"exact iso"}
NORBIT=${NORBIT:-10}
NSTEP=${NSTEP:-200}
STEPLIST=${STEPLIST:-"25 50 100 400"}
NSTEP_N=${NSTEP_N:-64}
THREADS=${THREADS:-4}
EXEC=${EXEC:-./t2o_orbit_omp}

[ -x "$EXEC" ] || { echo "run_all: $EXEC not found (make first)"; exit 1; }

run() {   # run <ghost> <N> <e> <assign> <nstep>
  local nml=tmp_run_$$.nml
  sed -e "s/^sub2_nn=.*/sub2_nn=$2/" -e "s/^t2_init=.*/t2_init='kepler'/" -e "s/^t2_e=.*/t2_e=$3/" -e "s/^t2_assign=.*/t2_assign='$4'/" \
      -e "s/^t2_nstep=.*/t2_nstep=$5/" -e "s/^t2_norbit=.*/t2_norbit=$NORBIT/" mg_$1.nml > $nml
  echo "=== ghost=$1 N=$2 e=$3 assign=$4 steps/orbit=$5"
  OMP_NUM_THREADS=$THREADS $EXEC $nml | grep -E 'TEST2: (force|max|final)'
  rm -f $nml
}

for N in $NLIST; do
  for e in $ELIST; do
    for a in $ALIST; do
      for g in $GLIST; do
        run $g $N $e $a $NSTEP
      done
    done
  done
done

for s in $STEPLIST; do
  run exact $NSTEP_N 0.0 cic $s
done
