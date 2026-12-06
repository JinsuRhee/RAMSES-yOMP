#!/bin/bash
# build.sh [DEBUG]: RAMSES + SUB2 (+ test9 patch) in ./build -> ./build/ramses3d
#   Makefile = RAMSES bin/Makefile with the source paths made absolute, the patches
#     PATCH = <here>/patch : <submod>/ramses_patch
#   and their Makefile fragments included (the include line of bin/Makefile does not
#   work in this RAMSES version). RAMSES itself is not modified.
set -e
export PATH=/Users/jinsurhee/opt/anaconda3/envs/subsub/bin:$PATH
H=$(cd "$(dirname "$0")"; pwd)
R=$(cd "$H/../../.."; pwd)
B=$H/build${1:+_$1}
mkdir -p $B
python3 - "$R" "$H" "$B" "$1" <<'PY'
import sys, re
R, H, B, dbg = sys.argv[1:5]
s = open(R + '/bin/Makefile').read()
s = s.replace('../', R + '/')
s = s.replace('#PATCH = ' + R + '/patch/debug', '#PATCH = ../patch/debug\nPATCH = %s/patch:%s/submod/ramses_patch' % (H, R), 1)
s = s.replace('# Patch objects\n', '# Patch objects (test9: explicit include of the patch Makefile fragments)\ninclude %s/submod/ramses_patch/Makefile\ninclude %s/patch/Makefile\n' % (R, H), 1)
s = re.sub(r'\n\$\(foreach PP, .*\n', '\n', s)
# gfortran >= 10: RAMSES MPI calls pass buffers of different types/ranks
s = s.replace('-ffree-line-length-none -g -fbacktrace $(OMPFLAG)', '-ffree-line-length-none -fallow-argument-mismatch -g -fbacktrace $(OMPFLAG)', 1)
if dbg == 'DEBUG':
    s = s.replace('F90 = mpif90 -frecord-marker=4 -O3 -ffree-line-length-none -fallow-argument-mismatch -g -fbacktrace $(OMPFLAG)',
                  'F90 = mpif90 -frecord-marker=4 -O0 -ffree-line-length-none -fallow-argument-mismatch -g -fbacktrace -fbounds-check $(OMPFLAG)')
# macOS: libm etc. are in the SDK
import subprocess
try:
    sdk = subprocess.check_output(['xcrun', '--show-sdk-path']).decode().strip()
    s = s.replace('LIBS = $(LIBMPI) $(LIBS_GRACKLE)', 'LIBS = $(LIBMPI) $(LIBS_GRACKLE) -L%s/usr/lib -F%s/System/Library/Frameworks' % (sdk, sdk), 1)
except Exception:
    pass
open(B + '/Makefile', 'w').write(s)
PY
# The RAMSES Makefile does not track Fortran module dependencies: objects that use the
# SUB2 modules keep the old layout of sub2_gridtype after a change of sub2_commons
# (stale t9_diag.o -> segmentation fault). Rebuild them every time (a few files).
cd $B && rm -f sub2_*.o sub2_*.mod t9_diag.o amr_step.o adaptive_loop.o output_amr.o sink_particle.o godunov_fine.o star_formation.o force_fine.o condinit.o rho_ana.o
make -j1 2>&1 | grep -E "Error|error:" -A3 | head -40
ls -la $B/ramses_refmask_omp_qhil3d
