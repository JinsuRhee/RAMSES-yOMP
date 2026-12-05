!!-----
!! TEST ONLY (test2_orbit): RAMSES stand-ins, test setup and the two test
!! particles (never ported).
!!
!!   RAMSES modules used by the SUB2 core, with RAMSES names / types / meanings:
!!     amr_commons, pm_commons, hydro_commons, poisson_commons, cmp_cpumap
!!   (same content as test/ramses_stub.f90; separate copy so that this test
!!    builds on its own, see Makefile in this folder)
!!
!!   t2o_commons : &TEST2_PARAMS and the particle state of this test
!!   t2o_init    : plays RAMSES read_params / init_sink for this test
!!                 (one sink at the box centre, uniform AMR tree to t2_lmax)
!!   t2o_place   : the two particles on a Kepler orbit (after sub2_init)
!!   (grid helpers that need sub2_commons: t2o_util.f90, compiled after the core)
!!
!!   The particles are test state, not RAMSES particles: the SUB2 core does
!!   not use RAMSES particles, so they are not put into pm_commons.
!!-----
module amr_commons
    implicit none

    integer, parameter :: dp      = kind(1.0D0)
    integer, parameter :: ndim    = 3
    integer, parameter :: nvector = 500

    integer            :: nlevelmax = 1
    real(dp)           :: boxlen    = 1.0D0
    logical            :: sink      = .false.
    integer            :: myid      = 1
    character(LEN=80)  :: namelist_file = ''
    integer            :: nrestart = 0
    integer            :: ncpu = 1
    integer            :: nlevelsheld = 0
    integer            :: levelmin = 1
    logical            :: sink_refine = .true.        ! SUB2 needs it when nlevelmax > levelmin
    logical            :: bondi = .true., no_accretion = .false.   ! RAMSES accretion switches
    logical            :: maximum_accretion = .false., force_accretion = .false.
    logical            :: eddington_limit = .false.
    logical            :: sink_AGN = .false., spin_bh = .true., mad_jet = .false.   ! RAMSES AGN feedback (off)
    real(dp)           :: eAGN_T = 0.15D0, eAGN_K = 1.0D0, X_floor = 1.0D-2, TAGN = 0.0D0, T2maxAGN = 1.0D10
    real(dp)           :: f_ekAGN = 1.0D0, mloadAGN = 1.0D2, jetfrac = 0.0D0
    real(dp), dimension(1:100) :: m_refine = 0.0D0  ! RAMSES MAXLEVEL = 100
    integer            :: IOGROUPSIZEREP = 0
    real(dp)           :: aexp = 1.0D0                ! non-cosmological test
    logical            :: cosmo = .false.             ! -> factG = 1 (G = 1 code units)
    real(dp)           :: omega_m = 1.0D0
    real(dp)           :: rho_tot = 0.0D0             ! isolated (RAMSES nboundary > 0)

    !! Coarse grid
    integer :: nx = 1, ny = 1, nz = 1
    integer :: icoarse_min = 0, icoarse_max = 0
    integer :: jcoarse_min = 0, kcoarse_min = 0
    integer :: ncoarse = 1

    !! AMR tree: cell index = ncoarse + (ind-1)*ngridmax + igrid
    integer :: ngridmax = 0
    integer,  allocatable, dimension(:)   :: son
    real(dp), allocatable, dimension(:,:) :: xg
    integer,  allocatable, dimension(:)   :: cpu_map

    logical            :: cooling = .false., isothermal = .false., neq_chem = .false., delayed_cooling = .false.
    logical            :: dust = .false., dust_chem = .false., dust_cooling = .false., dust_dest_within_cool = .false.
    logical            :: metal = .false., self_shielding = .false.
    real(dp)           :: n_star = 0.1D0, T2_star = 0.0D0, g_star = 1.6D0, jeans_ncells = -1.0D0, del_star = 2.0D2
    real(dp)           :: z_ave = 0.0D0, T2max = huge(1.0D0), omega_b = 0.045D0, h0 = 1.0D0
    integer, parameter :: ndust = 0, nchem = 0
    logical            :: stub_cpusplit = .false.     ! test: domains are x slabs (test_cpusplit), else rank 1
    real(dp)           :: t = 0.0D0                  ! RAMSES time (sub2_updatetime)
    integer            :: nstep_coarse = 0           ! RAMSES coarse step counter (sub2_foutput)
    end module amr_commons

module pm_commons
    use amr_commons, ONLY: dp
    implicit none

    integer :: nsinkmax = 0
    integer :: nsink    = 0
    integer :: ir_cloud = 4
    real(dp), dimension(:), allocatable :: dMEdoverdt, Esave   ! RAMSES accretion limit (not allocated)
    real(dp), dimension(:), allocatable :: eps_sink, spinmag     ! RAMSES AGN feedback (not allocated)
    real(dp), dimension(:,:), allocatable :: bhspin, jsink
    real(dp), dimension(:), allocatable :: msink
    integer, dimension(:), allocatable :: idsink
    real(dp), dimension(:,:), allocatable :: xsink
    real(dp), dimension(:,:), allocatable :: vsink

end module pm_commons

module hydro_commons
    use amr_commons, ONLY: dp
    implicit none

    real(dp), allocatable, dimension(:,:) :: uold

    ! RAMSES hydro_parameters (defaults)
    real(dp) :: gamma = 1.4d0
    real(dp) :: smallc = 1.d-10
    real(dp) :: smallr = 1.d-10

    integer  :: imetal = 6
    end module hydro_commons

!! RAMSES hydro/cooling_module.f90: constants and solve_cooling (no cooling in the stub)
module cooling_module
    use amr_commons, only: dp, nvector, ndust
    implicit none
    real(kind=8)           :: X = 0.76D0
    real(kind=8), parameter :: rhoc = 1.88D-29, mH = 1.66D-24, T2_min_fix = 1.0D-2
contains
    subroutine solve_cooling(nH, T2, zsolar, fdust, sigma, boost, dt, deltaT2, ncell, ilevel)
        integer :: ncell, ilevel
        real(kind=8) :: dt
        real(kind=8), dimension(1:nvector) :: nH, T2, deltaT2, zsolar, boost, sigma
        real(kind=8), dimension(1:nvector,1:max(ndust,1)) :: fdust
        deltaT2(1:ncell) = 0.0D0
    end subroutine solve_cooling
end module cooling_module

module poisson_commons
    use amr_commons
    implicit none

    real(dp), allocatable, dimension(:)   :: phi
    real(dp), allocatable, dimension(:,:) :: f
    real(dp), allocatable, dimension(:)   :: rho     ! RAMSES Poisson source (not allocated in the test)
    integer :: gravity_type = 0                      ! RAMSES analytic gravity (sub2_comm)
    real(dp), dimension(1:10) :: gravity_params = 0.0d0

end module poisson_commons

!! RAMSES amr/load_balance.f90: rank 1 owns the whole domain in this test
subroutine cmp_cpumap(x, c, nn)
    use amr_commons, only: dp, ndim, nvector
    implicit none
    integer, intent(in) :: nn
    real(dp), dimension(1:nvector,1:ndim), intent(in) :: x
    integer,  dimension(1:nvector), intent(out) :: c

    c(1:nn) = 1
    if(.false.) c(1) = int(x(1,1))

end subroutine cmp_cpumap
!################################################################
!################################################################
!################################################################
!################################################################
!! &TEST2_PARAMS (same namelist file as &SUB2_PARAMS) and particle state
module t2o_commons
    implicit none

    integer, parameter :: t2_dp = kind(1.0D0)

    integer            :: t2_lmax   = 4         !! RAMSES nlevelmax -> grid box L = 0.5**t2_lmax (boxlen = 1)
    real(t2_dp)        :: t2_m1     = 1.0D0     !! particle masses (code unit)
    real(t2_dp)        :: t2_m2     = 1.0D0
    character(len=8)   :: t2_init   = 'manual'  !! initial state: 'manual' (t2_x1, t2_x2, t2_v1, t2_v2)
                                                !!                'kepler' (apocentre of an orbit with t2_d, t2_e)
    !! 'manual': positions relative to the grid centre in units of L, velocities in code units
    real(t2_dp), dimension(1:3) :: t2_x1 = (/-0.2D0, 0.0D0, 0.0D0/)
    real(t2_dp), dimension(1:3) :: t2_x2 = (/ 0.2D0, 0.0D0, 0.0D0/)
    real(t2_dp), dimension(1:3) :: t2_v1 = (/ 0.0D0, -4.472135955D0, 0.0D0/)   !! circular for the defaults
    real(t2_dp), dimension(1:3) :: t2_v2 = (/ 0.0D0,  4.472135955D0, 0.0D0/)   !! (m = 1, r = 0.4 L, L = 1/16)
    !! 'kepler': centre of mass at the grid centre, at rest, orbit in the x-y plane
    real(t2_dp)        :: t2_d      = 0.4D0     !! apocentre separation in units of L
    real(t2_dp)        :: t2_e      = 0.0D0     !! eccentricity, 0 <= e < 1
    integer            :: t2_norbit = 10        !! number of orbital periods
    integer            :: t2_nstep  = 200       !! time steps per period
    real(t2_dp)        :: t2_margin = 4.0D0     !! min. distance of a particle to the grid faces (cells);
                                                !! closer -> the run ends (ghost phi of the particle itself
                                                !! is singular there, see README)
    character(len=8)   :: t2_assign = 'cic'     !! mass assignment / force interpolation: ngp | cic | tsc
    character(len=16)  :: t2_ghost  = 'exact'   !! 'exact': analytic point-mass phi in the ghosts (sub2_debug_bc='livebc')
                                                !! 'bc'   : sub2 boundary of sub2_debug_bc (e.g. 'isolated')
    integer            :: t2_nlog   = 1         !! orbit.txt line every t2_nlog steps
    integer            :: t2_nsnap  = 0         !! SUB2 output every t2_nsnap steps (0: first and last only)
    character(len=128) :: t2_outdir = '/Users/jinsurhee/data/SUBSUB/test/test2_orbit/'   !! results

    namelist/test2_params/t2_lmax, t2_m1, t2_m2, t2_init, t2_x1, t2_x2, t2_v1, t2_v2, &
        & t2_d, t2_e, t2_norbit, t2_nstep, t2_margin, t2_assign, t2_ghost, t2_nlog, t2_nsnap, t2_outdir

    !! t2_assign as an integer code (t2o_init)
    integer, parameter :: t2_ngp = 0, t2_cic = 1, t2_tsc = 2
    integer :: t2_amode = t2_cic

    !! Particles: positions relative to the grid centre (= sink), sink frame
    integer, parameter :: t2_np = 2
    real(t2_dp), dimension(1:3, 1:t2_np) :: t2_xp = 0.0D0   !! position
    real(t2_dp), dimension(1:3, 1:t2_np) :: t2_vp = 0.0D0   !! velocity
    real(t2_dp), dimension(1:3, 1:t2_np) :: t2_gp = 0.0D0   !! acceleration from the grid
    real(t2_dp), dimension(1:t2_np)      :: t2_mp = 0.0D0   !! mass

    !! Relative two-body orbit, from the initial state (t2o_place)
    real(t2_dp) :: t2_gm     = 0.0D0        !! G (m1 + m2)
    real(t2_dp), dimension(1:3) :: t2_r0 = 0.0D0   !! initial x2 - x1
    real(t2_dp), dimension(1:3) :: t2_u0 = 0.0D0   !! initial v2 - v1
    real(t2_dp) :: t2_alpha  = 0.0D0        !! 1/a = 2/r0 - u0^2/(G M)  (> 0: bound)
    real(t2_dp) :: t2_ecc    = 0.0D0        !! eccentricity
    real(t2_dp) :: t2_sma    = 0.0D0        !! semi-major axis (bound), 0 otherwise
    real(t2_dp) :: t2_period = 0.0D0        !! time unit of t2_nstep / t2_norbit: orbital period (bound),
                                            !! circular period at r0 (unbound)
    real(t2_dp) :: t2_rref   = 0.0D0        !! length unit of the position error: a (bound), r0 (unbound)

end module t2o_commons
!################################################################
!################################################################
!################################################################
!################################################################
!! RAMSES read_params / init_sink for this test (nrestart = 0)
!!   Command line: [namelist] (default mg_exact.nml)
subroutine t2o_init()
  use amr_commons
  use pm_commons
  use hydro_commons
  use poisson_commons
  use t2o_commons
  implicit none

  integer :: ilun, ierr, l, ind, ii, jj, kk, igrid, ng, icell
  integer, dimension(:), allocatable :: glev
  logical :: ok

  if(command_argument_count() >= 1) then
     call get_command_argument(1, namelist_file)
  else
     namelist_file = 'mg_exact.nml'
  end if

  !! &TEST2_PARAMS
  inquire(file=trim(namelist_file), exist=ok)
  if(.not. ok) then
     if(myid == 1) write(*,*) 'TEST2: namelist file not found: ', trim(namelist_file)
     call sub2_cleanstop()
  end if
  open(newunit=ilun, file=trim(namelist_file), status='old', action='read')
  read(ilun, nml=test2_params, iostat=ierr)
  close(ilun)
  if(ierr /= 0) then
     if(myid == 1) write(*,*) 'TEST2: error reading &TEST2_PARAMS in ', trim(namelist_file)
     call sub2_cleanstop()
  end if
  if(t2_lmax < 1 .or. t2_lmax > 7) then
     if(myid == 1) write(*,*) 'TEST2: t2_lmax must be between 1 and 7'
     call sub2_cleanstop()
  end if
  if(t2_m1 <= 0.0D0 .or. t2_m2 <= 0.0D0) then
     if(myid == 1) write(*,*) 'TEST2: t2_m1 and t2_m2 must be > 0'
     call sub2_cleanstop()
  end if
  select case(trim(t2_init))
  case('manual')
     if(all(t2_x1 == t2_x2)) then
        if(myid == 1) write(*,*) 'TEST2: t2_x1 and t2_x2 must differ'
        call sub2_cleanstop()
     end if
     if(any(abs(t2_x1) >= 0.5D0) .or. any(abs(t2_x2) >= 0.5D0)) then
        if(myid == 1) write(*,*) 'TEST2: t2_x1, t2_x2 must be inside the grid (|x| < 0.5 L)'
        call sub2_cleanstop()
     end if
  case('kepler')
     if(t2_d <= 0.0D0 .or. t2_e < 0.0D0 .or. t2_e >= 1.0D0) then
        if(myid == 1) write(*,*) 'TEST2: kepler needs t2_d > 0 and 0 <= t2_e < 1'
        call sub2_cleanstop()
     end if
  case default
     if(myid == 1) write(*,*) "TEST2: t2_init must be 'manual' or 'kepler'"
     call sub2_cleanstop()
  end select
  if(t2_norbit < 1 .or. t2_nstep < 8 .or. t2_nlog < 1 .or. t2_nsnap < 0 .or. t2_margin < 0.0D0) then
     if(myid == 1) write(*,*) 'TEST2: need t2_norbit >= 1, t2_nstep >= 8, t2_nlog >= 1, t2_nsnap >= 0, t2_margin >= 0'
     call sub2_cleanstop()
  end if
  select case(trim(t2_assign))
  case('ngp'); t2_amode = t2_ngp
  case('cic'); t2_amode = t2_cic
  case('tsc'); t2_amode = t2_tsc
  case default
     if(myid == 1) write(*,*) "TEST2: t2_assign must be 'ngp', 'cic' or 'tsc'"
     call sub2_cleanstop()
  end select
  if(trim(t2_ghost) /= 'exact' .and. trim(t2_ghost) /= 'bc') then
     if(myid == 1) write(*,*) "TEST2: t2_ghost must be 'exact' or 'bc'"
     call sub2_cleanstop()
  end if

  nrestart  = 0
  nlevelmax = t2_lmax
  boxlen    = 1.0D0
  sink      = .true.
  nsinkmax  = 10

  !! One sink at the box centre, at rest (centre of the sub2 grid)
  allocate(msink(1:nsinkmax), idsink(1:nsinkmax))
  allocate(xsink(1:nsinkmax, 1:ndim), vsink(1:nsinkmax, 1:ndim))
  nsink      = 1
  idsink(1)  = 1
  msink(1)   = 0.0D0      !! no sink potential in this test (SUB2 adds -G msink/r)
  xsink(1,:) = 0.5D0*boxlen
  vsink      = 0.0D0

  !! Uniform AMR tree down to t2_lmax (host cell of the sink for sub2_coarse);
  !! uold / phi / f values do not matter: the density is replaced by the particles
  nx = 1; ny = 1; nz = 1
  icoarse_min = 0; icoarse_max = 0; jcoarse_min = 0; kcoarse_min = 0
  ncoarse  = 1
  ngridmax = 0
  do l=0, t2_lmax-1
     ngridmax = ngridmax + 8**l
  end do
  allocate(son(1:ncoarse+2**ndim*ngridmax), cpu_map(1:ncoarse+2**ndim*ngridmax))
  allocate(xg(1:ngridmax, 1:ndim), glev(1:ngridmax))
  son = 0; cpu_map = 1
  son(1) = 1; xg(1,:) = 0.5D0; glev(1) = 0
  ng = 1; igrid = 0
  do while(igrid < ng)
     igrid = igrid + 1
     if(glev(igrid)+1 >= t2_lmax) cycle
     do ind=1, 2**ndim
        ii = mod(ind-1, 2); jj = mod((ind-1)/2, 2); kk = (ind-1)/4
        icell      = ncoarse + (ind-1)*ngridmax + igrid
        ng         = ng + 1
        son(icell) = ng
        xg(ng,:)   = xg(igrid,:) + dble((/2*ii-1, 2*jj-1, 2*kk-1/))*0.5D0**(glev(igrid)+2)
        glev(ng)   = glev(igrid) + 1
     end do
  end do
  deallocate(glev)

  allocate(uold(1:ncoarse+2**ndim*ngridmax, 1:5))
  uold(:,1) = 1.0D0; uold(:,2:4) = 0.0D0; uold(:,5) = 1.0D0
  allocate(phi(1:ncoarse+2**ndim*ngridmax), f(1:ncoarse+2**ndim*ngridmax, 1:ndim))
  phi = 0.0D0; f = 0.0D0

end subroutine t2o_init
!################################################################
!################################################################
!################################################################
!################################################################
!! Initial state of the two particles (after sub2_init: L, G known)
!!   t2_init = 'manual' : x_p = t2_x<p> L (relative to the grid centre), v_p = t2_v<p>
!!   t2_init = 'kepler' : apocentre of a Kepler orbit in the x-y plane, centre of
!!                        mass at the grid centre, at rest:
!!       r_a = t2_d L, relative speed v = sqrt(G M (1-e)/r_a) (vis-viva)
!!       x2 - x1 = (r_a, 0, 0), v2 - v1 = (0, v, 0)
!!   Then the relative orbit (reference solution, t2o_kepler) from
!!   r0 = x2 - x1, u0 = v2 - v1, M = m1 + m2:
!!       1/a = 2/r0 - u0^2/(G M),  e = |((u0^2 - GM/r0) r0 - (r0.u0) u0)/(G M)|
!!       T = 2 pi sqrt(a^3/(G M))  (bound);  2 pi sqrt(r0^3/(G M)) otherwise
!!   L : grid box length, G : factG (sub2_ramparam)
subroutine t2o_place(L, G)
  use t2o_commons
  implicit none

  real(t2_dp), intent(in) :: L, G

  real(t2_dp) :: mt, ra, v, r0
  real(t2_dp), dimension(1:3) :: ev

  t2_mp = (/t2_m1, t2_m2/)
  mt    = t2_m1 + t2_m2
  t2_gm = G*mt
  t2_gp = 0.0D0

  if(trim(t2_init) == 'kepler') then
     ra = t2_d*L
     v  = sqrt(t2_gm*(1.0D0 - t2_e)/ra)
     t2_xp = 0.0D0;  t2_vp = 0.0D0
     t2_xp(1,1) = -t2_m2/mt*ra;   t2_vp(2,1) = -t2_m2/mt*v
     t2_xp(1,2) =  t2_m1/mt*ra;   t2_vp(2,2) =  t2_m1/mt*v
  else
     t2_xp(:,1) = t2_x1*L;  t2_xp(:,2) = t2_x2*L
     t2_vp(:,1) = t2_v1;    t2_vp(:,2) = t2_v2
  end if

  !! Relative orbit
  t2_r0 = t2_xp(:,2) - t2_xp(:,1)
  t2_u0 = t2_vp(:,2) - t2_vp(:,1)
  r0    = sqrt(sum(t2_r0**2))
  t2_alpha = 2.0D0/r0 - sum(t2_u0**2)/t2_gm
  ev = ((sum(t2_u0**2) - t2_gm/r0)*t2_r0 - sum(t2_r0*t2_u0)*t2_u0)/t2_gm
  t2_ecc = sqrt(sum(ev**2))
  if(t2_alpha > 0.0D0) then
     t2_sma    = 1.0D0/t2_alpha
     t2_period = 2.0D0*acos(-1.0D0)*sqrt(t2_sma**3/t2_gm)
     t2_rref   = t2_sma
  else
     t2_sma    = 0.0D0
     t2_period = 2.0D0*acos(-1.0D0)*sqrt(r0**3/t2_gm)
     t2_rref   = r0
  end if

end subroutine t2o_place

!! RAMSES units (amr/units.f90): code units in the stub
subroutine units(scale_l, scale_t, scale_d, scale_v, scale_nH, scale_T2)
    use amr_commons, only: dp
    implicit none
    real(dp) :: scale_l, scale_t, scale_d, scale_v, scale_nH, scale_T2
    scale_l = 1.0D0;  scale_t = 1.0D0;  scale_d = 1.0D0;  scale_v = 1.0D0
    scale_nH = 1.0D0; scale_T2 = 1.0D0
end subroutine units

!! RAMSES amr/get_cell_index: used by sub2_get_pdens only with RAMSES Poisson arrays
!! (rho allocated), which this stub never has; stops if called.
subroutine get_cell_index(ci, cl, xpos, ilevel, np)
    use amr_commons, only: dp
    implicit none
    integer, intent(in) :: ilevel, np
    integer, dimension(:) :: ci, cl
    real(dp), dimension(:,:) :: xpos
    write(*,*) 'stub: get_cell_index is not available in this test'
    stop 1
end subroutine get_cell_index
