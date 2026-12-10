#!/bin/bash
# build.sh [DEBUG]: RAMSES-yOMP (with SUB2) + the test9 patch in ./build[_DEBUG]
#   -> ./build[_DEBUG]/ramses_refmask_omp_qhil3d
#   The Makefile is RAMSES bin/Makefile with the source paths made absolute and
#     PATCH = <here>/patch   (test objects: patch/Makefile, included by bin/Makefile)
#   so the test build does not mix its objects with those of RAMSES bin/.
#   DEBUG: -O0 -fbounds-check -ffpe-trap=invalid,zero,overflow
#   RAMSES location: RAMSES_DIR; default: the repository this folder is in
#   (sub2mod/test/test9_ramses -> ../../..), else ../../RAMSES-yOMP (copy outside the repo).
set -e
[ -d /Users/jinsurhee/opt/anaconda3/envs/subsub/bin ] && export PATH=/Users/jinsurhee/opt/anaconda3/envs/subsub/bin:$PATH
H=$(cd "$(dirname "$0")"; pwd)
if [ -z "$RAMSES_DIR" ]; then
  if [ -f "$H/../../../bin/Makefile" ]; then RAMSES_DIR=$H/../../..; else RAMSES_DIR=$H/../../RAMSES-yOMP; fi
fi
R=$(cd "$RAMSES_DIR"; pwd)
B=$H/build${1:+_$1}
mkdir -p $B
python3 - "$R" "$H" "$B" "$1" <<'PY'
import sys
R, H, B, dbg = sys.argv[1:5]
s = open(R + '/bin/Makefile').read()
s = s.replace('../', R + '/')
s = s.replace('#PATCH = ' + R + '/patch/debug', '#PATCH = ../patch/debug\nPATCH = %s/patch' % H, 1)
F = 'F90 = mpif90 -frecord-marker=4 -O3 -ffree-line-length-none -fallow-argument-mismatch -g -fbacktrace $(OMPFLAG)'
assert F in s, 'bin/Makefile: gfortran MPI line not found'
if dbg == 'DEBUG':
    s = s.replace(F, F.replace('-O3', '-O0').replace('-fbacktrace', '-fbacktrace -fbounds-check -ffpe-trap=invalid,zero,overflow'))
open(B + '/Makefile', 'w').write(s)
PY
cd $B && make -j1 2>&1 | grep -E "Error|error:" -A3 | head -40
ls -la $B/ramses_refmask_omp_qhil3d
