#!/bin/bash
# run_shu.sh dir model [threads] [bc] : truncated collapsing singular isothermal sphere,
#   RAMSES + SUB2 (case (b); SUB2-only counterpart: note/study_test10/scripts/run_shu_trunc.sh).
#   model: kang25_rc1, kang25_rc2, kang25_rc4, kang25rho_rc2, auto_rc16, bondi_rc4
#   bc   : sub2_debug_bc (default livebc2)
#   G = c = 1, gamma = 1.001, code units = cgs (ic_sink mass in M_sun -> M/2e33).
#   Box 1 (periodic; the ambient is uniform, so the mean-density subtraction is harmless),
#   levelmin LMIN (5) .. levelmax LMAX (8), nested spheres of radius 6 cells per level around
#   the sink (a finest cell centre next to the box centre). SUB2 grid = the host cell,
#   L = 2^-LMAX, N = NN (64). Sphere: Shu state at c t0 = L/NN (1 dx_sub), r <= R_s = L/2,
#   ambient outside (edge pressure, T x 100). RAMSES accretion and AGN off; SUB2 accretion,
#   sub2_active, point_mass_sink. t_end: c t = CTEND dx_sub (default 96 = 1.5 L). A (env, default 2.2).
#   Diagnostics: t9_sink.txt (sink mass every finest step), log.
H=${T9DIR:-$(cd "$(dirname "$0")/.." && pwd)}
[ -d /Users/jinsurhee/opt/anaconda3/envs/subsub/bin ] && export PATH=/Users/jinsurhee/opt/anaconda3/envs/subsub/bin:$PATH
D=$1; m=$2; th=${3:-8}; bc=${4:-livebc2}
LMIN=${LMIN:-5}; LMAX=${LMAX:-8}; NN=${NN:-64}; A=${A:-2.2}
mode=${m%%_rc*}; rc=${m##*_rc}; rho=.false.
[ "$mode" = kang25rho ] && { mode=kang25; rho=.true.; }
eval "$(python3 - "$LMIN" "$LMAX" "$NN" "$A" "${CTEND:-96}" <<'PY'
import sys, math
lmin, lmax, nn = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); A = float(sys.argv[4]); cte = float(sys.argv[5])
# Shu similarity solution: m0 (RK4 in ln x, as t9_shu.f90)
def rhs(lx, y):
    x = math.exp(lx); v, a = y; w = x - v; d = w*w - 1.0
    return (x*(a*w - 2.0/x)*w/d, x*(a - 2.0*w/x)*w*a/d)
n = 60000; h = (math.log(1e-4) - math.log(1e3))/n; lx = math.log(1e3); y = (-(A - 2.0)/1e3, A/1e6)
for i in range(n):
    k1 = rhs(lx, y); k2 = rhs(lx + h/2, [y[j] + h/2*k1[j] for j in (0, 1)])
    k3 = rhs(lx + h/2, [y[j] + h/2*k2[j] for j in (0, 1)]); k4 = rhs(lx + h, [y[j] + h*k3[j] for j in (0, 1)])
    y = [y[j] + h/6*(k1[j] + 2*k2[j] + 2*k3[j] + k4[j]) for j in (0, 1)]; lx += h
x = math.exp(lx); m0 = x*x*y[1]*(x - y[0])
L = 0.5**lmax; t0 = L/nn; M0 = m0*t0
xs = 0.5 + 0.5**(lmax + 1)
nref = lmax - lmin
print('XS=%.12g' % xs); print('M0=%.12g' % M0); print('M0SUN=%.12g' % (M0/2e33))
print('TE=%.12g' % (cte*L/nn))
print('RREF=%s' % ','.join('%.8g' % (6*0.5**(lmin + j)) for j in range(nref)))
print('NGRID=%d' % 200000)
PY
)"
mkdir -p $D; cd $D
cat > t9.nml <<NML
&RUN_PARAMS
hydro=.true.
pic=.true.
sink=.true.
poisson=.true.
nrestart=0
nremap=0
nsubcycle=30*1
nstepmax=10000000
/
&AMR_PARAMS
levelmin=$LMIN
levelmax=$LMAX
ngridmax=$NGRID
npartmax=200000
nsinkmax=20
boxlen=1.0
/
&REFINE_PARAMS
m_refine=30*0.0
r_refine=$RREF
x_refine=30*$XS
y_refine=30*$XS
z_refine=30*$XS
exp_refine=30*2.0
sink_refine=.true.
interpol_type=0
interpol_var=1
/
&INIT_PARAMS
nregion=1
region_type(1)='square'
x_center=0.5
y_center=0.5
z_center=0.5
length_x=10.0
length_y=10.0
length_z=10.0
exp_region=10.0
d_region=1.0
p_region=1.0
/
&OUTPUT_PARAMS
noutput=1
tout=$TE
/
&POISSON_PARAMS
gravity_type=0
/
&HYDRO_PARAMS
gamma=1.001
smallr=1.0e-30
smallc=1.0e-30
courant_factor=0.5
scheme='muscl'
riemann='hllc'
slope_type=1
/
&SMBH_PARAMS
agn=.false.
smbh=.false.
sink_AGN=.false.
bondi=.true.
drag=.false.
drag_part=.true.
eAGN_K=0.0
eAGN_T=0.0
mloadAGN=0.0
no_accretion=.false.
eddington_limit=.false.
fix_smbh_position=.true.
point_mass_sink=.true.
/
&T9_SHU_PARAMS
t9s_on=.true.
t9s_a=$A
t9s_ct0=$(python3 -c "print(1.0/$NN)")
t9s_rs=1.0
t9s_tamb=100.0
t9s_cs=1.0
t9s_x=$XS,$XS,$XS
t9s_nn=$NN
/
&SUB2_PARAMS
sub2_on=.true.
sub2_nn=$NN
sub2_ndim=3
sub2_debug_bc='$bc'
sub2_gravity=.true.
sub2_poisson_type='mg'
sub2_time_integ='kdk'
sub2_riemann='hllc'
sub2_slope_type=1
sub2_courant_factor=0.5
sub2_accretion='$mode'
sub2_acc_rhoinf=$rho
sub2_acc_rcells=$rc
sub2_active=.true.
sub2_log_fine=100
${SUB2_EXTRA}
/
NML
printf '1\n%s,%s,%s,%s,0,0,0,0,0,0\n' $M0SUN $XS $XS $XS > ic_sink
echo "M0=$M0 XS=$XS TE=$TE" > run.info
ulimit -s 65520
GFORTRAN_ERROR_BACKTRACE=0 GFORTRAN_UNBUFFERED_ALL=y OMP_STACKSIZE=512M OMP_NUM_THREADS=$th \
  ${NP:+mpirun -np $NP --oversubscribe} $H/${T9BUILD:-build}/ramses_refmask_omp_qhil3d t9.nml < /dev/null > log 2>&1
echo "run_shu $D: rc=$? $(grep -c 'Fine step' log) fine steps, $(grep 'Run completed' log)"
