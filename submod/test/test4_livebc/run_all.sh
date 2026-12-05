#!/bin/bash
#############################################################################
# test4_livebc: all runs (TEST ONLY; run in this folder after `make`)
#
#   Same cell size dx everywhere (dx = 1/2048 for the defaults):
#     1. reference : both Plummer spheres inside one grid (lmax=LREF, N=NREF),
#                    exact ghosts; sphere 1 at -d/2, sphere 2 at +d/2
#     2. tests     : grid centred on sphere 1 with L = 1/2**lmax smaller, so the
#                    companion (at distance d) lies outside; its potential enters
#                    only through the ghosts. N = NREF * 2**(LREF - lmax).
#                    ghosts: exact | livebc1 | livebc2 | livebc3 | isolated,
#                    sink positions inside its RAMSES cell (SLIST), refinement
#                    radius of the finest RAMSES cells (RFLIST)
#     3. polynomial checks: poly2 / poly3 with livebc1/2/3 (livebc2 must be
#                    exact for poly2, livebc3 for poly2 and poly3)
#     4. realistic RAMSES phi (t4_case='sinks'): host sink (point mass in SUB2,
#                    cloud in RAMSES), companion sink at d = k L, optional gas
#                    Plummer sphere; RAMSES phi from cloud CIC + discrete Poisson.
#                    ghosts: SGLIST (exact livebc1-3 splitbc2-3 sinkbc2-3 massbc2-3 isolated)
#                      A host only        B companion only (d = DLIST L)
#                      C host + companion D host + companion (8L) + gas (ag = L/2)
#                      E as D with a compact gas sphere (ag = L/8)
#
#   Namelists are generated from <mode>.nml (livebc1.nml for exact and isolated).
#   Results (t4_outdir): summary.txt, SUB2 outputs (compared in the notebook).
#
#   Usage: ./run_all.sh [exe_suffix]
#   Environment overrides:
#     LREF=4 NREF=128 LLIST="5 6 7" GLIST="exact livebc1 livebc2 livebc3 isolated"
#     SLIST="0.5,0.5,0.5 0.0,0.0,0.0 0.3,0.7,0.15" RFLIST="4.0" THREADS=4
#     SGLIST="exact livebc1 livebc2 livebc3 splitbc2 splitbc3 sinkbc2 sinkbc3 massbc2 massbc3 isolated" DLIST="2 4 6 8 12"
#     SECTIONS="1 2 3 4"
#############################################################################
set -e
SUF=${1:-_omp}
LREF=${LREF:-4}
NREF=${NREF:-128}
LLIST=${LLIST:-"5 6 7"}
GLIST=${GLIST:-"exact livebc1 livebc2 livebc3 isolated"}
SLIST=${SLIST:-"0.5,0.5,0.5 0.0,0.0,0.0 0.3,0.7,0.15"}
RFLIST=${RFLIST:-"4.0"}
THREADS=${THREADS:-4}
SGLIST=${SGLIST:-"exact livebc1 livebc2 livebc3 splitbc2 splitbc3 sinkbc2 sinkbc3 massbc2 massbc3 isolated"}
DLIST=${DLIST:-"2 4 6 8 12"}
SECTIONS=${SECTIONS:-"1 2 3 4"}
EXEC=./t4l_solve$SUF

#----- one run: ghost(label) role case lmax N soff rfine
run() {
  local src bc gh
  case $1 in
    exact)    src=livebc1; bc=livebc1;  gh=exact ;;
    isolated) src=livebc1; bc=isolated; gh=bc ;;
    *)        src=$1;      bc=$1;       gh=bc ;;
  esac
  sed -e "s/^sub2_debug_bc=.*/sub2_debug_bc='$bc'/" \
      -e "s/^sub2_nn=.*/sub2_nn=$5/" \
      -e "s/^t4_role=.*/t4_role='$2'/" \
      -e "s/^t4_case=.*/t4_case='$3'/" \
      -e "s/^t4_ghost=.*/t4_ghost='$gh'/" \
      -e "s/^t4_lmax=.*/t4_lmax=$4/" \
      -e "s/^t4_soff=.*/t4_soff=$6/" \
      -e "s/^t4_rfine=.*/t4_rfine=$7/" "$src.nml" > tmp.nml
  OMP_NUM_THREADS=$THREADS $EXEC tmp.nml > run.log 2>&1 || { cat run.log; exit 1; }
  grep -E 'TEST4: (ghost|interior)' run.log | tr '\n' ' '; echo
}

#----- 'sinks' run: ghost(label) m1 m2 mg ag d soff   (lmax 5, N 64, rfine 6, nu 24)
run_s() {
  local src bc gh
  case $1 in
    exact)    src=livebc1; bc=livebc1;  gh=exact ;;
    isolated) src=livebc1; bc=isolated; gh=bc ;;
    *)        src=$1;      bc=$1;       gh=bc ;;
  esac
  sed -e "s/^sub2_debug_bc=.*/sub2_debug_bc='$bc'/" \
      -e "s/^t4_case=.*/t4_case='sinks'/" -e "s/^t4_ghost=.*/t4_ghost='$gh'/" \
      -e "s/^t4_lmax=.*/t4_lmax=5/" -e "s/^sub2_nn=.*/sub2_nn=64/" \
      -e "s/^t4_m1=.*/t4_m1=$2/" -e "s/^t4_m2=.*/t4_m2=$3/" -e "s/^t4_d=.*/t4_d=$6/" \
      -e "s/^t4_soff=.*/t4_soff=$7/" -e "s/^t4_rfine=.*/t4_rfine=6.0\nt4_mg=$4\nt4_ag=$5\nt4_nu=24/" \
      "$src.nml" > tmp.nml
  OMP_NUM_THREADS=$THREADS $EXEC tmp.nml > run.log 2>&1 || { cat run.log; exit 1; }
  grep -E 'TEST4: (ghost|interior)' run.log | tr '\n' ' '; echo
}

#----- 1. reference
if [[ " $SECTIONS " == *" 1 "* ]]; then
echo "run_all: reference lmax=$LREF N=$NREF"
run exact ref plummer $LREF $NREF 0.5,0.5,0.5 4.0
fi

#----- 2. companion outside the grid
[[ " $SECTIONS " == *" 2 "* ]] && for l in $LLIST; do
  N=$(( NREF * (1 << LREF) / (1 << l) ))
  for rf in $RFLIST; do
    for s in $SLIST; do
      for g in $GLIST; do
        echo "run_all: lmax=$l N=$N rfine=$rf soff=$s $g"
        run $g test plummer $l $N $s $rf
      done
    done
  done
done

#----- 3. polynomial checks
[[ " $SECTIONS " == *" 3 "* ]] && for c in poly2 poly3; do
  for s in $SLIST; do
    for g in livebc1 livebc2 livebc3; do
      echo "run_all: $c soff=$s $g"
      run $g test $c 5 32 $s 4.0
    done
  done
done

#----- 4. realistic RAMSES phi ('sinks'), L = 1/32
if [[ " $SECTIONS " == *" 4 "* ]]; then
L=0.03125
for s in $SLIST; do for g in $SGLIST; do
  echo "run_all: sinks A host only soff=$s $g";  run_s $g 1.0 0.0 0.0 0.015625 0.25 $s
done; done
for k in $DLIST; do d=$(echo "$k*$L" | bc -l); for s in $SLIST; do for g in $SGLIST; do
  echo "run_all: sinks B companion d=${k}L soff=$s $g";  run_s $g 1e-12 1.0 0.0 0.015625 $d $s
done; done; done
for k in $DLIST; do d=$(echo "$k*$L" | bc -l); for s in $SLIST; do for g in $SGLIST; do
  echo "run_all: sinks C host+companion d=${k}L soff=$s $g";  run_s $g 1.0 1.0 0.0 0.015625 $d $s
done; done; done
for ag in 0.015625 0.00390625; do for s in $SLIST; do for g in $SGLIST; do
  echo "run_all: sinks D/E host+companion(8L)+gas ag=$ag soff=$s $g";  run_s $g 1.0 1.0 1.0 $ag 0.25 $s
done; done; done
fi

rm -f tmp.nml run.log
echo "run_all: done"
