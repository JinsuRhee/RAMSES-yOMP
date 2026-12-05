!!-----
!! TEST ONLY: minimal stand-ins for the RAMSES modules used by the SUB2 core.
!!   - Never ported to RAMSES (RAMSES provides the real modules).
!!   - Names, types and meanings MUST match RAMSES exactly, so the core
!!     compiles unchanged against either this stub or the real RAMSES.
!!   - Add a variable here only when the core starts to use it.
!!   - Values are set by the test setup (test/sub2_modinit.f90), the way
!!     RAMSES sets them in read_params / init / init_sink.
!!   - In the core, only sub2_comm.f90 reads these variables.
!!
!! RAMSES origin of each symbol:
!!   amr_commons   : dp, ndim, nvector                   (amr_parameters)
!!                   nlevelmax, boxlen, sink, nrestart    (amr_parameters)
!!                   nx, ny, nz, ngridmax                 (amr_parameters)
!!                   nlevelsheld, aexp, IOGROUPSIZEREP    (amr_parameters)
!!                   cosmo, omega_m                       (amr_parameters)
!!                   rho_tot                              (amr_commons)
!!                   icoarse_min/max, jcoarse_min,        (amr_parameters)
!!                   kcoarse_min
!!                   myid, ncpu, namelist_file, ncoarse   (amr_commons)
!!                   son, xg, cpu_map  (AMR tree)         (amr_commons)
!!   pm_commons    : nsinkmax, nsink, ir_cloud            (pm_parameters)
!!                   msink, idsink, xsink, vsink          (pm_commons)
!!                   (allocated 1:nsinkmax, valid in 1:nsink)
!!   hydro_commons : uold                                 (hydro_commons)
!!                   imetal                               (hydro_parameters)
!!   amr_commons   : cooling switches and parameters      (amr_parameters)
!!   cooling_module: X, mH, rhoc, T2_min_fix, solve_cooling (hydro/cooling_module.f90;
!!                   the stub does not cool)
!!   poisson_commons : phi, f, rho, gravity_type, gravity_params (poisson_commons, poisson_parameters)
!!   cmp_cpumap    : external subroutine                  (amr/load_balance.f90)
!!   mpi_mod       : compiled from RAMSES amr/mpi_mod.f90 itself (see Makefile)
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
    integer            :: IOGROUPSIZEREP = 0          ! output subfolder size (0: no group_ folders)
    real(dp)           :: aexp = 1.0D0                ! fixed: non-cosmological test
    logical            :: cosmo = .false.             ! non-cosmological test -> factG = 1 (G = 1 code units)
    real(dp)           :: omega_m = 1.0D0
    real(dp)           :: rho_tot = 0.0D0             ! amr_commons: isolated test (RAMSES nboundary > 0)
    !! RAMSES cooling switches and parameters (amr_parameters; cooling off in the tests)
    logical            :: cooling = .false., isothermal = .false., neq_chem = .false., delayed_cooling = .false.
    logical            :: dust = .false., dust_chem = .false., dust_cooling = .false., dust_dest_within_cool = .false.
    logical            :: metal = .false., self_shielding = .false.
    real(dp)           :: n_star = 0.1D0, T2_star = 0.0D0, g_star = 1.6D0, jeans_ncells = -1.0D0, del_star = 2.0D2
    real(dp)           :: z_ave = 0.0D0, T2max = huge(1.0D0), omega_b = 0.045D0, h0 = 1.0D0
    integer, parameter :: ndust = 0, nchem = 0

    !! Coarse grid
    integer :: nx = 1, ny = 1, nz = 1
    integer :: icoarse_min = 0, icoarse_max = 0
    integer :: jcoarse_min = 0, kcoarse_min = 0
    integer :: ncoarse = 1                     ! nx*ny*nz

    !! AMR tree: cell index = ncoarse + (ind-1)*ngridmax + igrid
    integer :: ngridmax = 0
    integer,  allocatable, dimension(:)   :: son   ! (1:ncoarse+2**ndim*ngridmax) son grid of each cell
    real(dp), allocatable, dimension(:,:) :: xg    ! (1:ngridmax,1:ndim) grid centre (coarse-grid units)
    integer,  allocatable, dimension(:)   :: cpu_map  ! (1:ncell) domain (cpu) of each cell
    logical            :: stub_cpusplit = .false.     ! test: domains are x slabs (test_cpusplit), else rank 1

    real(dp)           :: t = 0.0D0                  ! RAMSES time (sub2_updatetime)
    integer            :: nstep_coarse = 0           ! RAMSES coarse step counter (sub2_foutput)
end module amr_commons

module pm_commons
    use amr_commons, ONLY: dp
    implicit none

    integer :: nsinkmax = 0     ! Maximum number of sinks
    integer :: nsink    = 0     ! Actual number of sinks
    integer :: ir_cloud = 4     ! Cloud radius in units of dx_min
    real(dp), dimension(:), allocatable :: dMEdoverdt, Esave   ! RAMSES accretion limit (not allocated)
    real(dp), dimension(:), allocatable :: eps_sink, spinmag     ! RAMSES AGN feedback (not allocated)
    real(dp), dimension(:,:), allocatable :: bhspin, jsink
    real(dp), dimension(:), allocatable :: msink
    integer, dimension(:), allocatable :: idsink
    real(dp), dimension(:,:), allocatable :: xsink   ! (1:nsinkmax,1:ndim) code unit
    real(dp), dimension(:,:), allocatable :: vsink   ! (1:nsinkmax,1:ndim) code unit

end module pm_commons

module hydro_commons
    use amr_commons, ONLY: dp
    implicit none

    real(dp), allocatable, dimension(:,:) :: uold    ! (1:ncell,1:nvar) rho, rho*v(1:ndim), E, ...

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

    real(dp), allocatable, dimension(:)   :: phi     ! (1:ncell) potential
    real(dp), allocatable, dimension(:)   :: rho     ! (1:ncell) Poisson source (gas and particles)
    real(dp), allocatable, dimension(:,:) :: f       ! (1:ncell,1:ndim) gravitational acceleration
    integer :: gravity_type = 0                      ! poisson_parameters: analytic gravity type
    real(dp), dimension(1:10) :: gravity_params = 0.0d0

end module poisson_commons

!! RAMSES amr/load_balance.f90: domain owner (cpu) of positions x (coarse-grid units)
!!   Test: rank 1 owns the whole domain, or (stub_cpusplit) the domains are ncpu
!!   slabs in x of equal width (as cpu_map of the stub tree).
subroutine cmp_cpumap(x, c, nn)
    use amr_commons, only: dp, ndim, nvector, ncpu, stub_cpusplit
    implicit none
    integer, intent(in) :: nn
    real(dp), dimension(1:nvector,1:ndim), intent(in) :: x
    integer,  dimension(1:nvector), intent(out) :: c

    if(stub_cpusplit) then
        c(1:nn) = min(ncpu, 1 + int(x(1:nn,1)*dble(ncpu)))
    else
        c(1:nn) = 1
    end if

end subroutine cmp_cpumap

!! RAMSES units (amr/units.f90): code units in the stub
subroutine units(scale_l, scale_t, scale_d, scale_v, scale_nH, scale_T2)
    use amr_commons, only: dp
    implicit none
    real(dp) :: scale_l, scale_t, scale_d, scale_v, scale_nH, scale_T2
    scale_l = 1.0D0;  scale_t = 1.0D0;  scale_d = 1.0D0;  scale_v = 1.0D0
    scale_nH = 1.0D0; scale_T2 = 1.0D0
end subroutine units
!! RAMSES amr/get_cell_index: used by sub2_get_pdens only with RAMSES Poisson arrays
!! (rho allocated), which the stub never has; stops if called.
subroutine get_cell_index(ci, cl, xpos, ilevel, np)
    use amr_commons, only: dp
    implicit none
    integer, intent(in) :: ilevel, np
    integer, dimension(:) :: ci, cl
    real(dp), dimension(:,:) :: xpos
    write(*,*) 'ramses_stub: get_cell_index is not available in the standalone build'
    stop 1
end subroutine get_cell_index
