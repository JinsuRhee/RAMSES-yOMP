#!/bin/bash
# run_reg.sh dir model [tend_Myr] [threads]
#   Self-regulated SMBH growth: hot gas in hydrostatic equilibrium in a fixed Hernquist
#   bulge (RAMSES gravity_type = -3, self-gravity kept), radiative cooling, AGN feedback,
#   the bulge force tapered linearly to 0 between RT1 and RT2 kpc (sub2_extpot; beyond RT2
#   no force and uniform gas, so the periodic box has no kink of the potential at its faces),
#   no star formation and no stellar feedback. The sink is fixed at the centre of the
#   potential (centre of a finest cell next to the box centre).
#   model: ref  = RAMSES alone (Bondi without density boost, RAMSES AGN_feedback)
#          sub2 = RAMSES + SUB2 (auto accretion, active mode, feedback in the grid)
#   Periodic box of LBOX kpc, AMR levelmin LMIN .. levelmax LMAX, nested spheres around
#   the centre (m_refine = 0 inside r_refine): level LMIN+j is refined within the radius
#   RREF/2^j kpc; sink_refine. One time step for all levels (nsubcycle = 1).
#   Code units: L = LBOX kpc, rho = 2.2008e-23 g/cm^3 (n_H = 10 cm^-3), t = 26.15 Myr
#   (G = 1), v = 37.397 LBOX km/s.
#   Gas: isothermal hydrostatic (test 9 condinit t9_hyd), T0 [K] (mu = 0.6), central
#   n_H = N0 [cm^-3], solar metallicity (ZAVE), velocity perturbations of rms Mach MACH
#   with KMIN <= |k| <= KMAX (units 2 pi/L).
#   Env (defaults): LBOX 16, LMIN 6, LMAX 9, RREF LBOX/4, RT1 LBOX/4, RT2 3 LBOX/8 [kpc]
#   (RT2 < LBOX/2), NN 32, MH 1e10 [M_sun],
#   AH 0.5 [kpc], T0 1e6, N0 0.1, MACH 0.1, KMIN 2, KMAX 8, MBH 1e6 [M_sun], ZAVE 1,
#   T2STAR 1e4 (polytropic floor T/mu), NOAGN=1 (feedback off), NP (MPI ranks),
#   DUMP_MYR 5 (t9_dump), REG_MYR 0 (t9_reg.txt, 0: every coarse step), LEAF_MYR 5
#   (t9_leaf), SUB2_EXTRA, SMBH_EXTRA (more namelist lines), T9BUILD (build folder).
#   Diagnostics: t9_sink.txt, t9_reg.txt (radii RREG kpc), t9_leaf_*.bin, t9_fb_*.txt.
#   Analysis: reg_ana.py (same folder). Build first: ../build.sh (-> ../build; T9BUILD=build_X for ./build.sh X).
# test9_ramses folder (this script is in its reg/ sub-folder); T9DIR (env) overrides it
H=${T9DIR:-$(cd "$(dirname "$0")/.." && pwd)}
[ -d /Users/jinsurhee/opt/anaconda3/envs/subsub/bin ] && export PATH=/Users/jinsurhee/opt/anaconda3/envs/subsub/bin:$PATH
D=$1; model=$2; tmyr=${3:-50}; th=${4:-8}
LB=${LBOX:-16}; LMIN=${LMIN:-6}; LMAX=${LMAX:-9}; RREF=${RREF:-$(python3 -c "print($LB/4)")}
NN=${NN:-32}
RT1=${RT1:-$(python3 -c "print($LB/4)")}; RT2=${RT2:-$(python3 -c "print(3*$LB/8)")}
case $model in
  ref)  S2=.false. ;;
  sub2) S2=.true. ;;
  *) echo "model: ref, sub2"; exit 1 ;;
esac
# all derived numbers in one place
eval "$(python3 - "$LB" "$LMIN" "$LMAX" "$RREF" "${MH:-1e10}" "${AH:-0.5}" "${T0:-1e6}" "${N0:-0.1}" \
        "$tmyr" "${DUMP_MYR:-5}" "${REG_MYR:-0}" "${LEAF_MYR:-5}" "${RREG:-0.03,0.1,0.3,1,3}" "$RT1" "$RT2" <<'PY'
import sys
LB,lmin,lmax,rref,MH,AH,T0,N0,tmyr,dmp,reg,leaf=[float(x) for x in sys.argv[1:13]]
rreg=[float(x) for x in sys.argv[13].split(',')]
rt1,rt2=float(sys.argv[14]),float(sys.argv[15])
lmin,lmax=int(lmin),int(lmax)
TU=26.14650720810655                         # Myr per code time unit
rho_u=2.2007894736842103e-23; L=3.0857e21*LB; Msun=1.989e33
vu=L/825121015870543.2/1e5                   # km/s
kB,mH,mu,gam=1.380649e-16,1.6726e-24,0.6,5.0/3.0
xs=0.5+0.5**(lmax+1)                         # centre of a finest cell next to the box centre
GM=MH*Msun/(rho_u*L**3)
cs=(gam*kB*T0/(mu*mH))**0.5/1e5/vu
nref=lmax-lmin                               # levels lmin .. lmax-1 may refine
rr=','.join('%.8g'%(2*rref/2**j/LB) for j in range(nref))
print('TE=%.10g'%(tmyr/TU)); print('XS=%.10g'%xs); print('GM=%.10g'%GM); print('A=%.10g'%(AH/LB))
print('CS=%r'%cs); print('RHO0=%.10g'%(N0/10.0))
print('RREF_LIST=%s'%rr); print('MREF_LIST=%s'%','.join(['0.0']*max(nref,1)))
print('DTD=%.8g'%(dmp/TU)); print('DTR=%.8g'%(reg/TU)); print('DTL=%.8g'%(leaf/TU))
print('RREG_LIST=%s'%','.join('%.8g'%(r/LB) for r in rreg))
print('LUNIT=%.10g'%(3.0857e21*LB))
print('RT=%.10g,%.10g'%(rt1/LB,rt2/LB))
PY
)"
if [ -z "$NOAGN" ]; then
  AGNL="sink_AGN=.true."
else
  AGNL="sink_AGN=.false.
eAGN_K=0.0
eAGN_T=0.0
mloadAGN=0.0"
fi
mkdir -p $D; cd $D
cat > t9.nml <<NML
&RUN_PARAMS
hydro=.true.
pic=.true.
sink=.true.
poisson=.true.
nrestart=${NR:-0}
nremap=10
nsubcycle=30*1
nstepmax=10000000
/
&AMR_PARAMS
levelmin=$LMIN
levelmax=$LMAX
ngridmax=${NGRIDMAX:-400000}
npartmax=200000
nsinkmax=20
boxlen=1.0
/
&REFINE_PARAMS
m_refine=$MREF_LIST
r_refine=$RREF_LIST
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
d_region=$RHO0
p_region=1.0
/
&OUTPUT_PARAMS
noutput=1
tout=$TE
/
&POISSON_PARAMS
gravity_type=-3
gravity_params=$GM,$A,$XS,$XS,$XS,$RT
/
&UNITS_PARAMS
units_density=2.2007894736842103e-23
units_time=825121015870543.2
units_length=$LUNIT
/
&HYDRO_PARAMS
gamma=1.6666667
smallr=1.0e-12
smallc=1.0e-10
courant_factor=0.5
scheme='muscl'
riemann='hllc'
slope_type=1
/
&COOLING_PARAMS
cooling=.true.
z_ave=${ZAVE:-1.0}
/
&SF_PARAMS
T2_star=${T2STAR:-1e4}
g_star=1.0
/
&SMBH_PARAMS
agn=.false.
smbh=.false.
bondi=.true.
boost_acc=0.0
drag=.false.
drag_part=.true.
$AGNL
${SMBH_EXTRA}
no_accretion=.false.
eddington_limit=.true.
fix_smbh_position=.true.
/
&T9_PARAMS
t9_mach=${MACH:-0.1}
t9_kmin=${KMIN:-2.0}
t9_kmax=${KMAX:-8.0}
t9_zeta=1.0
t9_seed=12345
t9_rho0=$RHO0
t9_cs=$CS
t9_hyd=.true.
/
&T9_REG_PARAMS
t9_rreg=$RREG_LIST
t9_tcold=5.0e4
/
&SUB2_PARAMS
sub2_on=$S2
sub2_nn=$NN
sub2_ndim=3
sub2_debug_bc='massbc3'
sub2_gravity=.true.
sub2_poisson_type='mg'
sub2_time_integ='kdk'
sub2_riemann='hllc'
sub2_slope_type=1
sub2_courant_factor=0.5
sub2_accretion='auto'
sub2_acc_rcells=$(( NN/4 ))
sub2_active=.true.
sub2_bc_atm=.true.
sub2_nsub_cap=200
sub2_log_fine=100
${SUB2_EXTRA}
/
NML
[ "${NR:-0}" = "0" ] && printf '1\n%s,%s,%s,%s,0,0,0,0,0,0\n' "${MBH:-1e6}" $XS $XS $XS > ic_sink
ulimit -s 65520
GFORTRAN_ERROR_BACKTRACE=0 GFORTRAN_UNBUFFERED_ALL=y OMP_STACKSIZE=512M OMP_NUM_THREADS=$th \
  T9_DTDUMP=$DTD T9_DTREG=$DTR T9_DTLEAF=$DTL \
  ${NP:+mpirun -np $NP --oversubscribe} $H/${T9BUILD:-build}/ramses_refmask_omp_qhil3d t9.nml < /dev/null > log 2>&1
echo "run_reg $D: rc=$? $(grep -c 'Fine step' log) fine steps, $(grep 'Run completed' log)"
