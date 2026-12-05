!!-----
!! TEST ONLY (test1_gravity): RAMSES stand-ins and test setup (never ported).
!!
!!   RAMSES modules used by the SUB2 core, with RAMSES names / types / meanings:
!!     amr_commons, pm_commons, hydro_commons, poisson_commons, cmp_cpumap
!!   (same content as test/ramses_stub.f90; separate copy so that this test
!!    builds on its own, see Makefile in this folder)
!!
!!   t1g_commons : &TEST1_PARAMS of this test
!!   t1g_init    : plays RAMSES read_params / init_sink for this test
!!                 (one sink at the box centre, uniform AMR tree to t1_lmax)
!!   (grid helpers that need sub2_commons: t1g_util.f90, compiled after the core)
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
!! &TEST1_PARAMS (same namelist file as &SUB2_PARAMS)
module t1g_commons
    implicit none

    integer, parameter :: t1_dp = kind(1.0D0)

    integer            :: t1_lmax  = 4          !! RAMSES nlevelmax -> grid box L = 0.5**t1_lmax (boxlen = 1)
    real(t1_dp)        :: t1_m     = 1.0D0      !! Plummer mass M (code unit)
    real(t1_dp)        :: t1_a     = 0.1D0      !! Plummer radius a in units of L
    character(len=16)  :: t1_ghost = 'exact'    !! 'exact': analytic phi in the ghosts (sub2_debug_bc='livebc')
                                                !! 'bc'   : sub2 boundary of sub2_debug_bc (e.g. 'isolated')
    integer            :: t1_iout  = 1          !! output number of the initial condition (sub2_restart_dir)
    character(len=128) :: t1_outdir = '/Users/jinsurhee/data/SUBSUB/test/test1_gravity/'   !! results

    !! Cosmological variant (C-12): RAMSES cosmo, aexp, omega_m, rho_tot of the stub, so
    !! that factG = 3/(8 pi) omega_m aexp and the solver subtracts rho_tot; t1_aexp2 > 0:
    !! a second solve after aexp -> t1_aexp2 and sub2_updateaexp (as every fine step)
    logical            :: t1_cosmo   = .false.
    real(t1_dp)        :: t1_aexp    = 1.0D0
    real(t1_dp)        :: t1_aexp2   = 0.0D0
    real(t1_dp)        :: t1_omega_m = 0.3D0
    real(t1_dp)        :: t1_rhobar  = 0.0D0

    namelist/test1_params/t1_lmax, t1_m, t1_a, t1_ghost, t1_iout, t1_outdir, t1_cosmo, t1_aexp, t1_aexp2, &
        & t1_omega_m, t1_rhobar

end module t1g_commons
!################################################################
!################################################################
!################################################################
!################################################################
!! RAMSES read_params / init_sink for this test
!!   solve : .false. for the IC program (nrestart = 0),
!!           .true.  for the solve program (nrestart = t1_iout: reads the IC)
!!   Command line: [namelist] (default ic.nml)
subroutine t1g_init(solve)
  use amr_commons
  use pm_commons
  use hydro_commons
  use poisson_commons
  use t1g_commons
  implicit none

  logical, intent(in) :: solve

  integer :: ilun, ierr, l, ind, ii, jj, kk, igrid, ng, icell
  integer, dimension(:), allocatable :: glev
  logical :: ok

  if(command_argument_count() >= 1) then
     call get_command_argument(1, namelist_file)
  else
     namelist_file = 'ic.nml'
  end if

  !! &TEST1_PARAMS
  inquire(file=trim(namelist_file), exist=ok)
  if(.not. ok) then
     if(myid == 1) write(*,*) 'TEST1: namelist file not found: ', trim(namelist_file)
     call sub2_cleanstop()
  end if
  open(newunit=ilun, file=trim(namelist_file), status='old', action='read')
  read(ilun, nml=test1_params, iostat=ierr)
  close(ilun)
  if(ierr /= 0) then
     if(myid == 1) write(*,*) 'TEST1: error reading &TEST1_PARAMS in ', trim(namelist_file)
     call sub2_cleanstop()
  end if
  if(t1_lmax < 1 .or. t1_lmax > 7) then
     if(myid == 1) write(*,*) 'TEST1: t1_lmax must be between 1 and 7'
     call sub2_cleanstop()
  end if
  if(t1_m <= 0.0D0 .or. t1_a <= 0.0D0) then
     if(myid == 1) write(*,*) 'TEST1: t1_m and t1_a must be > 0'
     call sub2_cleanstop()
  end if
  if(trim(t1_ghost) /= 'exact' .and. trim(t1_ghost) /= 'bc') then
     if(myid == 1) write(*,*) "TEST1: t1_ghost must be 'exact' or 'bc'"
     call sub2_cleanstop()
  end if
  if(t1_iout < 1) then
     if(myid == 1) write(*,*) 'TEST1: t1_iout must be >= 1'
     call sub2_cleanstop()
  end if

  cosmo   = t1_cosmo
  aexp    = t1_aexp
  omega_m = t1_omega_m
  rho_tot = t1_rhobar
  nrestart  = 0
  if(solve) nrestart = t1_iout
  nlevelmax = t1_lmax
  boxlen    = 1.0D0
  sink      = .true.
  nsinkmax  = 10

  !! One sink at the box centre, at rest
  allocate(msink(1:nsinkmax), idsink(1:nsinkmax))
  allocate(xsink(1:nsinkmax, 1:ndim), vsink(1:nsinkmax, 1:ndim))
  nsink      = 1
  idsink(1)  = 1
  msink(1)   = 0.0D0      !! no sink potential in this test (SUB2 adds -G msink/r)
  xsink(1,:) = 0.5D0*boxlen
  vsink      = 0.0D0

  !! Uniform AMR tree down to t1_lmax (host cell of the sink for sub2_coarse);
  !! uold / phi / f values do not matter: the density is replaced by Plummer
  nx = 1; ny = 1; nz = 1
  icoarse_min = 0; icoarse_max = 0; jcoarse_min = 0; kcoarse_min = 0
  ncoarse  = 1
  ngridmax = 0
  do l=0, t1_lmax-1
     ngridmax = ngridmax + 8**l
  end do
  allocate(son(1:ncoarse+2**ndim*ngridmax), cpu_map(1:ncoarse+2**ndim*ngridmax))
  allocate(xg(1:ngridmax, 1:ndim), glev(1:ngridmax))
  son = 0; cpu_map = 1
  son(1) = 1; xg(1,:) = 0.5D0; glev(1) = 0
  ng = 1; igrid = 0
  do while(igrid < ng)
     igrid = igrid + 1
     if(glev(igrid)+1 >= t1_lmax) cycle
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

end subroutine t1g_init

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
