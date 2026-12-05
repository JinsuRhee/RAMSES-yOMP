#!/bin/bash
# run_t9.sh dir lev nn sub2(.true./.false.) tend [threads] [dtdump] [rho0] [sub2_gravity]
#   rho0 (default 1e-8): mean density; G = 1, c_s = 1, so G rho0 L^2/c_s^2 = rho0 sets the
#   strength of the self-gravity of RAMSES (poisson is always on: RAMSES-yOMP sinks need it).
#   sub2_gravity (default .false.): self-gravity of the SUB2 grids (kdk, livebc2 potential).
#   RAMSES (levelmin = levelmax = lev, uniform grid) + SUB2 (N = nn) around the
#   sinks of ic_sink (8 sinks at cell centres of level lev); results in dir.
#   RAMSES needs a large stack (automatic arrays of godfine1): ulimit -s 65520.
H=$(cd "$(dirname "$0")"; pwd)
D=$1; lev=$2; nn=$3; s2=$4; te=$5; th=${6:-4}; dtd=${7:-0.05}; rho0=${8:-1.0e-8}; grav=${9:-.false.}
mkdir -p $D; cd $D
ng=$(python3 -c "print(int(1.3*sum(8**l for l in range($lev))))")
sed "s/@LEV@/$lev/g; s/@NGRID@/$ng/; s/@TEND@/$te/; s/@SUB2@/$s2/; s/@NN@/$nn/; s/@RHO0@/$rho0/; s/@GRAV@/$grav/" $H/t9_template.nml > t9.nml
python3 - $lev <<'PY'
import sys
lev = int(sys.argv[1]); n = 2**lev
cells = [(10,20,30),(50,12,40),(33,33,33),(5,60,17),(45,45,8),(20,50,55),(60,30,25),(15,8,48)]
cells = [tuple(1 + (c - 1)*n//64 for c in cc) for cc in cells]
with open('ic_sink', 'w') as f:
    f.write('%d\n' % len(cells))
    for c in cells:
        f.write('1e-60,%.10f,%.10f,%.10f,0,0,0,0,0,0\n' % tuple((ci - 0.5)/n for ci in c))
PY
ulimit -s 65520
GFORTRAN_UNBUFFERED_ALL=y OMP_STACKSIZE=256M OMP_NUM_THREADS=$th T9_DTDUMP=$dtd \
  $H/build/ramses_refmask_omp_qhil3d t9.nml < /dev/null > log 2>&1
echo "run_t9 $D: rc=$? $(grep -c 'Fine step' log) fine steps, $(grep 'Run completed' log)"
