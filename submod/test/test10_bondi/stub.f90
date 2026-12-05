!!-----
!! TEST ONLY (test10_bondi): RAMSES stand-ins and test setup (never ported).
!!
!!   RAMSES modules used by the SUB2 core, with RAMSES names / types / meanings:
!!     amr_commons, pm_commons, hydro_commons, poisson_commons, cmp_cpumap
!!   (same content as test5_hydro/stub.f90; separate copy so that this test
!!    builds on its own, see Makefile in this folder)
!!
!!   t10_commons : &TEST10_PARAMS of this test
!!   t10_init    : plays RAMSES read_params / init_sink for this test
!!                 (one sink at the box centre at rest, uniform AMR tree to t10_lmax,
!!                  uniform gas at rest, RAMSES phi and f of the sink as a point mass)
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
!! &TEST10_PARAMS (same namelist file as &SUB2_PARAMS)
module t10_commons
    implicit none

    integer, parameter :: t10_dp = kind(1.0D0)

    integer            :: t10_lmax   = 4          !! RAMSES nlevelmax -> grid box L = 0.5**t10_lmax (boxlen = 1)
    real(t10_dp)       :: t10_rbondi = 0.125D0    !! Bondi radius G M/c_inf^2 in units of L (sets the sink mass)
    real(t10_dp)       :: t10_rhoinf = 1.0D-3     !! ambient density (gas self-gravity negligible against the sink)
    real(t10_dp)       :: t10_cinf   = 1.0D0      !! ambient sound speed (adiabatic, c^2 = gamma P/rho)
    real(t10_dp)       :: t10_gamma  = 1.001D0    !! nearly isothermal (Bondi lambda -> e^1.5/4)
    real(t10_dp)       :: t10_tend   = 20.0D0     !! end time in t_B = r_B/c_inf
    integer            :: t10_nout   = 100        !! outputs up to t10_tend
    integer            :: t10_nfine  = 10         !! RAMSES fine steps per output (sub2_fine calls)
    character(len=32)  :: t10_tag    = 'bondi'    !! file name prefix
    !! RAMSES gas: 'uniform' (rho_inf at rest; the grid then sees rho_inf at L/2) or
    !! 'bondi' (transonic isothermal Bondi solution, rho_inf y(r/r_B), v_r = -u c_inf,
    !! at the RAMSES cell centres; the boundary then carries the Bondi inflow, also
    !! supersonic when r_B > L)
    character(len=16)  :: t10_ambient = 'uniform'
    character(len=128) :: t10_outdir = './'

    namelist/test10_params/t10_lmax, t10_rbondi, t10_rhoinf, t10_cinf, t10_gamma, t10_tend, t10_nout, &
        & t10_nfine, t10_tag, t10_outdir, t10_ambient

end module t10_commons
!################################################################
!################################################################
!################################################################
!################################################################
!! RAMSES read_params / init_sink / AMR tree for this test (as test7)
!!   Command line: [namelist] (default bondi.nml)
!!   Sink mass M = r_B c_inf^2 / G (G = 1); RAMSES gas uniform at rest (rho_inf, P_inf =
!!   rho_inf c_inf^2/gamma), RAMSES phi = -G M/r and f = -G M x/r^3 at the cell centres
!!   (the potential of the sink as RAMSES would have it, without the gas).
subroutine t10_init()
  use amr_commons
  use pm_commons
  use hydro_commons
  use poisson_commons
  use t10_commons
  implicit none

  integer :: ilun, ierr, l, ind, ii, jj, kk, igrid, ng, icell
  integer, dimension(:), allocatable :: glev
  real(dp) :: GM, r, yb, ub
  real(dp), dimension(1:3) :: x
  logical :: ok

  if(command_argument_count() >= 1) then
     call get_command_argument(1, namelist_file)
  else
     namelist_file = 'bondi.nml'
  end if
  inquire(file=trim(namelist_file), exist=ok)
  if(.not. ok) then
     if(myid == 1) write(*,*) 'TEST10: namelist file not found: ', trim(namelist_file)
     call sub2_cleanstop()
  end if
  open(newunit=ilun, file=trim(namelist_file), status='old', action='read')
  read(ilun, nml=test10_params, iostat=ierr)
  close(ilun)
  if(ierr /= 0) then
     if(myid == 1) write(*,*) 'TEST10: error reading &TEST10_PARAMS in ', trim(namelist_file)
     call sub2_cleanstop()
  end if
  if(t10_lmax < 1 .or. t10_lmax > 7 .or. t10_rbondi <= 0.0D0 .or. t10_rhoinf <= 0.0D0 .or. t10_cinf <= 0.0D0 .or. &
   & t10_gamma <= 1.0D0 .or. t10_tend <= 0.0D0 .or. t10_nout < 1 .or. t10_nfine < 1) then
     if(myid == 1) write(*,*) 'TEST10: invalid &TEST10_PARAMS'
     call sub2_cleanstop()
  end if

  nrestart  = 0
  gamma     = t10_gamma
  smallr    = 1.0D-30
  smallc    = 1.0D-30
  nlevelmax = t10_lmax
  boxlen    = 1.0D0
  sink      = .true.
  nsinkmax  = 10
  GM        = t10_rbondi*0.5D0**t10_lmax*t10_cinf**2

  !! One sink at the box centre (a corner of the finest cells), at rest
  allocate(msink(1:nsinkmax), idsink(1:nsinkmax))
  allocate(xsink(1:nsinkmax, 1:ndim), vsink(1:nsinkmax, 1:ndim))
  nsink      = 1
  idsink(1)  = 1
  msink(1)   = GM
  xsink(1,:) = 0.5D0*boxlen
  vsink      = 0.0D0

  !! Uniform AMR tree down to t10_lmax
  nx = 1; ny = 1; nz = 1
  icoarse_min = 0; icoarse_max = 0; jcoarse_min = 0; kcoarse_min = 0
  ncoarse  = 1
  ngridmax = 0
  do l=0, t10_lmax-1
     ngridmax = ngridmax + 8**l
  end do
  allocate(son(1:ncoarse+2**ndim*ngridmax), cpu_map(1:ncoarse+2**ndim*ngridmax))
  allocate(xg(1:ngridmax, 1:ndim), glev(1:ngridmax))
  son = 0; cpu_map = 1
  son(1) = 1; xg(1,:) = 0.5D0; glev(1) = 0
  ng = 1; igrid = 0
  do while(igrid < ng)
     igrid = igrid + 1
     if(glev(igrid)+1 >= t10_lmax) cycle
     do ind=1, 2**ndim
        ii = mod(ind-1, 2); jj = mod((ind-1)/2, 2); kk = (ind-1)/4
        icell      = ncoarse + (ind-1)*ngridmax + igrid
        ng         = ng + 1
        son(icell) = ng
        xg(ng,:)   = xg(igrid,:) + dble((/2*ii-1, 2*jj-1, 2*kk-1/))*0.5D0**(glev(igrid)+2)
        glev(ng)   = glev(igrid) + 1
     end do
  end do

  !! RAMSES gas (ambient at rest, or the Bondi solution) and the potential of the
  !! sink at the cell centres
  allocate(uold(1:ncoarse+2**ndim*ngridmax, 1:5))
  uold(:,1) = t10_rhoinf; uold(:,2:4) = 0.0D0
  uold(:,5) = t10_rhoinf*t10_cinf**2/(gamma*(gamma - 1.0D0))
  allocate(phi(1:ncoarse+2**ndim*ngridmax), f(1:ncoarse+2**ndim*ngridmax, 1:ndim))
  phi = 0.0D0; f = 0.0D0
  do igrid=1, ng
     do ind=1, 2**ndim
        ii = mod(ind-1, 2); jj = mod((ind-1)/2, 2); kk = (ind-1)/4
        icell = ncoarse + (ind-1)*ngridmax + igrid
        x = xg(igrid,:) + dble((/2*ii-1, 2*jj-1, 2*kk-1/))*0.5D0**(glev(igrid)+2) - xsink(1,:)
        r = sqrt(sum(x**2))
        phi(icell)  = -GM/r
        f(icell,:)  = -GM*x/r**3
        if(trim(t10_ambient) == 'bondi') then
           call bondi_yu(r*t10_cinf**2/GM, yb, ub)
           uold(icell,1)   = t10_rhoinf*yb
           uold(icell,2:4) = -uold(icell,1)*ub*t10_cinf*x/r
           uold(icell,5)   = uold(icell,1)*t10_cinf**2/(gamma*(gamma - 1.0D0)) &
                & + 0.5D0*uold(icell,1)*(ub*t10_cinf)**2
        end if
     end do
  end do
  deallocate(glev)

contains
  !! Transonic isothermal Bondi flow at x = r/r_B: y = rho/rho_inf, u = |v|/c,
  !! u^2/2 + ln(lambda/(u x^2)) - 1/x = 0, subsonic for x > 1/2, supersonic inside
  subroutine bondi_yu(xx, y, u)
    real(dp), intent(in)  :: xx
    real(dp), intent(out) :: y, u
    real(dp) :: lam, a, b, m, fa, fm
    integer :: it
    lam = 0.25D0*exp(1.5D0)
    if(xx > 0.5D0) then
       a = -40.0D0; b = 0.0D0            ! ln u
    else
       a = 0.0D0;   b = 20.0D0
    end if
    fa = 0.5D0*exp(2.0D0*a) + log(lam/(xx*xx)) - a - 1.0D0/xx
    do it=1, 200
       m  = 0.5D0*(a + b)
       fm = 0.5D0*exp(2.0D0*m) + log(lam/(xx*xx)) - m - 1.0D0/xx
       if((fm > 0.0D0) .eqv. (fa > 0.0D0)) then
          a = m; fa = fm
       else
          b = m
       end if
    end do
    u = exp(0.5D0*(a + b))
    y = lam/(u*xx*xx)
  end subroutine bondi_yu

end subroutine t10_init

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
