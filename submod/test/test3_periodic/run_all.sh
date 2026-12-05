#!/bin/bash
#############################################################################
# test3_periodic: all runs (TEST ONLY; run in this folder after `make`)
#
#   For every dimension d and N of its list, and every solver (sor, cg, mg):
#     modes   : plane waves (errors against the continuous and discrete solutions)
#     plummer : Plummer across the grid faces (reference: FFT in the notebook)
#   then the background test: mg, d = 3, N = NRHO, rho0 = RHOLIST.
#
#   Namelists are generated from <solver>.nml; only sub2_ndim, sub2_nn,
#   t3_case, t3_rho0 and t3_write change.
#   Results (t3_outdir of mg.nml):
#     summary.txt   one line per run from t3p_solve
#     iters.txt     iterations of every solve (from the sub2_debug output):
#                   solver case d N rho0 niter
#     <solver>_d<d>_N<nnnn>_<case>_rho<rho0>/output_00001/   SUB2 outputs:
#                   every plummer run with N <= NWRITE (3D), every mg run
#
#   Usage: ./run_all.sh [exe_suffix]          e.g. ./run_all.sh _omp
#   Environment overrides:
#     NLIST1="16 ... 1024"  NLIST2="16 ... 1024"  NLIST3="16 ... 256"
#     SLIST="sor cg mg"  CLIST="modes plummer"  THREADS=4
#     NWRITE=128 (3D outputs up to this N)  NRHO=64  RHOLIST="1.0 100.0"
#############################################################################
set -e
SUF=${1:-_omp}
NLIST1=${NLIST1:-"16 32 64 128 256 512 1024"}
NLIST2=${NLIST2:-"16 32 64 128 256 512 1024"}
NLIST3=${NLIST3:-"16 32 64 128 256"}
SLIST=${SLIST:-"sor cg mg"}
CLIST=${CLIST:-"modes plummer"}
THREADS=${THREADS:-4}
NWRITE=${NWRITE:-128}
NRHO=${NRHO:-64}
RHOLIST=${RHOLIST:-"1.0 100.0"}
EXEC=./t3p_solve$SUF

OUTDIR=$(sed -n "s/^t3_outdir='\(.*\)'.*/\1/p" mg.nml)
mkdir -p "$OUTDIR"
ITERS=${OUTDIR}iters.txt
if [ ! -f "$ITERS" ]; then
  echo "# solver case d N rho0 niter" > "$ITERS"
fi

#----- one run: solver case d N rho0 write
run() {
  sed -e "s/^sub2_ndim=.*/sub2_ndim=$3/" \
      -e "s/^sub2_nn=.*/sub2_nn=$4/" \
      -e "s/^t3_case=.*/t3_case='$2'/" \
      -e "s/^t3_rho0=.*/t3_rho0=$5/" \
      -e "s/^t3_write=.*/t3_write=$6/" "$1.nml" > tmp.nml
  OMP_NUM_THREADS=$THREADS $EXEC tmp.nml > run.log 2>&1 || { cat run.log; exit 1; }
  grep -E 'TEST3: (L2|mean)' run.log
  it=$(grep -o 'iter = *[0-9]*' run.log | tail -1 | awk '{print $3}')
  echo "$1 $2 $3 $4 $5 $it" >> "$ITERS"
}

for d in 1 2 3; do
  case $d in
    1) NLIST=$NLIST1 ;;
    2) NLIST=$NLIST2 ;;
    3) NLIST=$NLIST3 ;;
  esac
  for N in $NLIST; do
    for c in $CLIST; do
      for s in $SLIST; do
        w=.false.
        if [ "$s" = "mg" ]; then w=.true.; fi
        if [ "$c" = "plummer" ]; then w=.true.; fi
        if [ $d -eq 3 ] && [ $N -gt $NWRITE ]; then w=.false.; fi
        echo "run_all: d=$d N=$N $c $s"
        run $s $c $d $N 1.0 $w
      done
    done
  done
done

#----- background: phi must not depend on rho0
for c in $CLIST; do
  for r in $RHOLIST; do
    echo "run_all: background d=3 N=$NRHO $c mg rho0=$r"
    run mg $c 3 $NRHO $r .true.
  done
done

rm -f tmp.nml run.log
echo "run_all: results in $OUTDIR (summary.txt, iters.txt)"
