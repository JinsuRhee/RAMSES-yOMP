!!-----
!! TEST ONLY (test5_hydro): RAMSES stand-ins and test setup (never ported).
!!
!!   RAMSES modules used by the SUB2 core, with RAMSES names / types / meanings:
!!     amr_commons, pm_commons, hydro_commons, poisson_commons, cmp_cpumap
!!   (same content as test1_gravity/stub.f90; separate copy so that this test
!!    builds on its own, see Makefile in this folder)
!!
!!   t5h_commons : &TEST5_PARAMS of this test
!!   t5h_init    : plays RAMSES read_params / init_sink for this test
!!                 (one massless sink at the box centre at rest, uniform AMR tree to t5_lmax)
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
!################################################################
!! &TEST5_PARAMS (same namelist file as &SUB2_PARAMS)
module t5h_commons
    implicit none

    integer, parameter :: t5_dp = kind(1.0D0)

    integer            :: t5_lmax  = 4          !! RAMSES nlevelmax -> grid box L = 0.5**t5_lmax (boxlen = 1)
    character(len=16)  :: t5_case  = 'sod'      !! 'sod'    : Sod shock tube (riemann with the Sod states)
                                                !! 'riemann': Riemann problem t5_ql | t5_qr at s = 0 (isolated)
                                                !! 'advect' : rho = 1 + 0.2 sin(2 pi s/L), v = 1 along s, P = 1 (periodic)
                                                !! 'sedov'  : point explosion E0 = 1 in rho = 1, P = 1e-5 (isolated)
                                                !! 'gresho' : Gresho vortex in the x-y plane (d >= 2, periodic)
                                                !! 'live'   : RAMSES gas of t5_u0, t5_rgrad (livebc2/3, d = 3)
                                                !! 'polytrope': n = 1 polytrope with self-gravity (isolated, d = 3)
    integer            :: t5_axis  = 1          !! direction s: 1, 2, 3 (x, y, z), 0: diagonal (sum of the active axes)
    real(t5_dp), dimension(1:3) :: t5_ql = (/1.0D0, 0.0D0, 1.0D0/)    !! riemann: left  (rho, v_s, P)
    real(t5_dp), dimension(1:3) :: t5_qr = (/0.125D0, 0.0D0, 0.1D0/)  !! riemann: right (rho, v_s, P)
    real(t5_dp)        :: t5_tend  = 0.0D0      !! end time in units of L (velocity unit 1); 0: case default
                                                !! (sod/riemann 0.2, advect 1, gresho 1, sedov: shock radius 0.35 L)
    real(t5_dp)        :: t5_gamma = 1.4D0      !! RAMSES gamma (polytrope: 2)
    real(t5_dp), dimension(1:3) :: t5_u0    = 0.0D0   !! live: velocity of the RAMSES gas (uniform)
    real(t5_dp), dimension(1:3) :: t5_rgrad = 0.0D0   !! live: RAMSES rho = 1 + t5_rgrad . (x - x_sink)/L, P = 1
    real(t5_dp), dimension(1:3) :: t5_vsink = 0.0D0   !! live: sink velocity (position fixed)
    integer            :: t5_nfine = 1          !! live, polytrope: fine steps (ghosts / RAMSES values renewed)
    real(t5_dp)        :: t5_rpoly = 0.35D0     !! polytrope: radius R in units of L (rho_c = 1, K = 2 G R^2/pi)
    real(t5_dp)        :: t5_floor = 1.0D-5     !! polytrope: density outside R (P = K floor^2)
    logical            :: t5_freebc = .false.   !! isolated: ghosts = nearest interior cell after sub2_boundary
                                                !! (transmissive, inflow allowed; Riemann problems with v /= 0)
    character(len=32)  :: t5_tag   = ''         !! file name prefix of the results ('' -> t5_case)
    character(len=128) :: t5_outdir = './'      !! results: summary.txt, <tag>.prof (profile), <tag>.bin (all cells)

    namelist/test5_params/t5_lmax, t5_case, t5_axis, t5_ql, t5_qr, t5_tend, t5_gamma, t5_u0, t5_rgrad, &
        & t5_vsink, t5_nfine, t5_rpoly, t5_floor, t5_freebc, t5_tag, t5_outdir

end module t5h_commons
!################################################################
!################################################################
!################################################################
!################################################################
!! RAMSES read_params / init_sink / AMR tree for this test (as test3)
!!   Command line: [namelist] (default sod.nml)
subroutine t5h_init()
  use amr_commons
  use pm_commons
  use hydro_commons
  use poisson_commons, only: phi, f
  use t5h_commons
  implicit none

  integer :: ilun, ierr, l, ind, ii, jj, kk, igrid, ng, icell
  integer, dimension(:), allocatable :: glev
  real(dp) :: rho
  real(dp), dimension(1:3) :: xc
  logical :: ok

  if(command_argument_count() >= 1) then
     call get_command_argument(1, namelist_file)
  else
     namelist_file = 'sod.nml'
  end if
  inquire(file=trim(namelist_file), exist=ok)
  if(.not. ok) then
     if(myid == 1) write(*,*) 'TEST5: namelist file not found: ', trim(namelist_file)
     call sub2_cleanstop()
  end if
  open(newunit=ilun, file=trim(namelist_file), status='old', action='read')
  read(ilun, nml=test5_params, iostat=ierr)
  close(ilun)
  if(ierr /= 0) then
     if(myid == 1) write(*,*) 'TEST5: error reading &TEST5_PARAMS in ', trim(namelist_file)
     call sub2_cleanstop()
  end if
  if(t5_lmax < 1 .or. t5_lmax > 7 .or. t5_axis < 0 .or. t5_axis > 3 .or. t5_tend < 0.0D0) then
     if(myid == 1) write(*,*) 'TEST5: need 1 <= t5_lmax <= 7, 0 <= t5_axis <= 3, t5_tend >= 0'
     call sub2_cleanstop()
  end if
  if(trim(t5_case) /= 'sod' .and. trim(t5_case) /= 'riemann' .and. trim(t5_case) /= 'advect' .and. &
   & trim(t5_case) /= 'sedov' .and. trim(t5_case) /= 'gresho' .and. trim(t5_case) /= 'live' .and. &
   & trim(t5_case) /= 'polytrope') then
     if(myid == 1) write(*,*) "TEST5: t5_case must be 'sod', 'riemann', 'advect', 'sedov', 'gresho', 'live' or 'polytrope'"
     call sub2_cleanstop()
  end if
  if(t5_gamma <= 1.0D0 .or. t5_nfine < 1 .or. t5_rpoly <= 0.0D0 .or. t5_rpoly >= 0.5D0 .or. t5_floor <= 0.0D0) then
     if(myid == 1) write(*,*) 'TEST5: need t5_gamma > 1, t5_nfine >= 1, 0 < t5_rpoly < 0.5, t5_floor > 0'
     call sub2_cleanstop()
  end if
  if(t5_ql(1) <= 0.0D0 .or. t5_qr(1) <= 0.0D0 .or. t5_ql(3) <= 0.0D0 .or. t5_qr(3) <= 0.0D0) then
     if(myid == 1) write(*,*) 'TEST5: t5_ql, t5_qr need rho > 0 and P > 0'
     call sub2_cleanstop()
  end if
  if(trim(t5_case) == 'sod') then
     t5_ql = (/1.0D0, 0.0D0, 1.0D0/)
     t5_qr = (/0.125D0, 0.0D0, 0.1D0/)
  end if
  if(len_trim(t5_tag) == 0) t5_tag = t5_case

  nrestart  = 0
  gamma     = t5_gamma
  nlevelmax = t5_lmax
  boxlen    = 1.0D0
  sink      = .true.
  nsinkmax  = 10

  !! One sink at the box centre, at rest, without mass (no point-mass potential)
  allocate(msink(1:nsinkmax), idsink(1:nsinkmax))
  allocate(xsink(1:nsinkmax, 1:ndim), vsink(1:nsinkmax, 1:ndim))
  nsink      = 1
  idsink(1)  = 1
  msink(1)   = 0.0D0
  xsink(1,:) = 0.5D0*boxlen
  vsink      = 0.0D0
  vsink(1,:) = t5_vsink

  !! Uniform AMR tree down to t5_lmax (host cell of the sink for sub2_coarse)
  nx = 1; ny = 1; nz = 1
  icoarse_min = 0; icoarse_max = 0; jcoarse_min = 0; kcoarse_min = 0
  ncoarse  = 1
  ngridmax = 0
  do l=0, t5_lmax-1
     ngridmax = ngridmax + 8**l
  end do
  allocate(son(1:ncoarse+2**ndim*ngridmax), cpu_map(1:ncoarse+2**ndim*ngridmax))
  allocate(xg(1:ngridmax, 1:ndim), glev(1:ngridmax))
  son = 0; cpu_map = 1
  son(1) = 1; xg(1,:) = 0.5D0; glev(1) = 0
  ng = 1; igrid = 0
  do while(igrid < ng)
     igrid = igrid + 1
     if(glev(igrid)+1 >= t5_lmax) cycle
     do ind=1, 2**ndim
        ii = mod(ind-1, 2); jj = mod((ind-1)/2, 2); kk = (ind-1)/4
        icell      = ncoarse + (ind-1)*ngridmax + igrid
        ng         = ng + 1
        son(icell) = ng
        xg(ng,:)   = xg(igrid,:) + dble((/2*ii-1, 2*jj-1, 2*kk-1/))*0.5D0**(glev(igrid)+2)
        glev(ng)   = glev(igrid) + 1
     end do
  end do

  !! RAMSES gas (used by the live boundary): rho = max(1 + t5_rgrad . (x - x_sink)/L, 0.1),
  !! v = t5_u0, P = 1 at the cell centres
  allocate(uold(1:ncoarse+2**ndim*ngridmax, 1:5))
  uold(:,1) = 1.0D0; uold(:,2:4) = 0.0D0; uold(:,5) = 1.0D0/(gamma - 1.0D0)
  do igrid=1, ng
     do ind=1, 2**ndim
        ii = mod(ind-1, 2); jj = mod((ind-1)/2, 2); kk = (ind-1)/4
        icell = ncoarse + (ind-1)*ngridmax + igrid
        xc    = xg(igrid,:) + dble((/2*ii-1, 2*jj-1, 2*kk-1/))*0.5D0**(glev(igrid)+2)
        rho   = max(1.0D0 + sum(t5_rgrad*(xc - xsink(1,:)))/0.5D0**t5_lmax, 0.1D0)
        uold(icell,1)   = rho
        uold(icell,2:4) = rho*t5_u0
        uold(icell,5)   = 1.0D0/(gamma - 1.0D0) + 0.5D0*rho*sum(t5_u0**2)
     end do
  end do
  allocate(phi(1:ncoarse+2**ndim*ngridmax), f(1:ncoarse+2**ndim*ngridmax, 1:ndim))
  phi = 0.0D0; f = 0.0D0
  deallocate(glev)

end subroutine t5h_init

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
