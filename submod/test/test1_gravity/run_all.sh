#!/bin/bash
#############################################################################
# test1_gravity: accuracy + OpenMP timing sweep (run in this folder after `make`)
#
#   For each N:
#     1. IC (t1g_ic, once per N)
#     2. sor, cg, mg with exact ghosts, for every thread count in TLIST
#     3. mg with the sub2 isolated boundary (multipoles), max thread count
#
#   Namelists are generated from ic.nml / <solver>.nml; only sub2_nn,
#   sub2_restart_dir, sub2_debug_bc, t1_ghost and t1_a change.
#   Results (in t1_outdir of mg.nml):
#     summary.txt   one line per solve from t1g_solve (errors, nthreads, solve wall time)
#     timing.txt    one line per program run from this script (total wall time,
#                   peak memory), so the solve time can be compared with I/O + setup
#
#   Memory: one N grid needs about 171 bytes per cell (ntot = (N+2)^3), mostly
#   because the restart read holds the grid and its read buffer at the same time
#   (N=256: ~3 GB, N=512: ~23 GB). An N whose estimate is above MEMFRAC of the
#   physical memory is skipped with a message.
#   Disk: the IC and each result output take ~48 bytes per cell
#   (N=256: 0.8 GB, N=512: 6.5 GB); a result folder is overwritten by the
#   next thread count of the same solver.
#
#   Usage: ./run_all.sh [exe_suffix] [a/L]          e.g. ./run_all.sh _omp 0.1
#   Environment overrides:
#     NLIST="16 32 64 128 256 512"   grid sizes
#     TLIST="1 2 4 8"                OpenMP thread counts
#     MEMFRAC=80                     % of physical memory allowed per run
#############################################################################
set -e
SUF=${1:-_omp}
A=${2:-0.1}
NLIST=${NLIST:-"16 32 64 128 256 512"}
TLIST=${TLIST:-"1 2 4 8"}
MEMFRAC=${MEMFRAC:-80}

#----- physical memory (bytes)
if [ "$(uname -s)" = "Darwin" ]; then
  MEMTOT=$(sysctl -n hw.memsize)
else
  MEMTOT=$(awk '/MemTotal/ {print $2*1024}' /proc/meminfo)
fi
MEMMAX=$((MEMTOT / 100 * MEMFRAC))

#----- max thread count of TLIST (isolated run, IC)
TMAX=1
for T in $TLIST; do
  if [ $T -gt $TMAX ]; then TMAX=$T; fi
done

#----- results folder (t1_outdir of mg.nml)
OUTDIR=$(sed -n "s/^t1_outdir='\(.*\)'.*/\1/p" mg.nml)
mkdir -p "$OUTDIR"
TIMING=${OUTDIR}timing.txt
if [ ! -f "$TIMING" ]; then
  echo "# program solver ghost N nthreads a/L total_wall[s] peak_rss[MB]" > "$TIMING"
fi

#----- namelist: src N bc ghost -> tmp.nml
gen() {
  local nn
  nn=$(printf "%03d" $2)
  sed -e "s/^sub2_nn=.*/sub2_nn=$2/" \
      -e "s#^sub2_restart_dir=.*#sub2_restart_dir='ic/N$nn/'#" \
      -e "s/^sub2_debug_bc=.*/sub2_debug_bc='$3'/" \
      -e "s/^t1_ghost=.*/t1_ghost='$4'/" \
      -e "s/^t1_a=.*/t1_a=$A/" "$1" > tmp.nml
}

#----- run: label solver ghost N nthreads exe -> program output to stdout,
#      total wall time and peak memory (from /usr/bin/time) to timing.txt
run() {
  local wall rss
  if [ "$(uname -s)" = "Darwin" ]; then
    OMP_NUM_THREADS=$5 /usr/bin/time -l ./$6 tmp.nml 2> time.log
    wall=$(awk '$2=="real" {print $1}' time.log)
    rss=$(awk '/maximum resident set size/ {printf "%.0f", $1/1048576}' time.log)
  else
    OMP_NUM_THREADS=$5 /usr/bin/time -f "%e real %M maxrss_kB" ./$6 tmp.nml 2> time.log
    wall=$(awk '$2=="real" {print $1}' time.log)
    rss=$(awk '$2=="real" {printf "%.0f", $3/1024}' time.log)
  fi
  echo "$1 $2 $3 $4 $5 $A $wall $rss" >> "$TIMING"
  rm -f time.log
}

for N in $NLIST; do
  NTOT=$(( (N+2)*(N+2)*(N+2) ))
  NEED=$(( NTOT * 171 ))
  if [ $NEED -gt $MEMMAX ]; then
    echo "run_all: skip N=$N (needs ~$((NEED/1048576)) MB, limit $((MEMMAX/1048576)) MB = ${MEMFRAC}% of memory)"
    continue
  fi
  echo "run_all: N=$N (~$((NEED/1048576)) MB per run)"

  gen ic.nml $N livebc exact
  run ic - exact $N $TMAX t1g_ic$SUF

  for T in $TLIST; do
    for s in sor cg mg; do
      gen $s.nml $N livebc exact
      run solve $s exact $N $T t1g_solve$SUF
    done
  done

  gen mg.nml $N isolated bc
  run solve mg bc $N $TMAX t1g_solve$SUF
done
rm -f tmp.nml
echo "run_all: results in $OUTDIR (summary.txt, timing.txt)"
