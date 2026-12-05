!!-----
!! TEST ONLY (test4_livebc): RAMSES stand-ins and test setup (never ported).
!!
!!   RAMSES modules used by the SUB2 core, with RAMSES names / types / meanings:
!!     amr_commons, pm_commons, hydro_commons, poisson_commons, cmp_cpumap
!!   (same content as test1_gravity/stub.f90; separate copy so that this test
!!    builds on its own, see Makefile in this folder)
!!
!!   t4l_commons : &TEST4_PARAMS of this test, analytic fields (t4l_field)
!!   t4l_init    : plays RAMSES read_params / init_sink / the AMR tree:
!!                 one sink, a tree refined to t4_lmax only around the sink
!!                 (t4_rfine), phi and f of every cell
!!                   plummer, poly2, poly3: analytic field at the cell centre
!!                   sinks: as RAMSES computes it (t4l_ramses_phi): the sinks
!!                          spread by cloud CIC, cell-averaged gas, the
!!                          discrete Poisson equation solved on the finest cells
!!                 so that the live boundary (sub2_get_bccells,
!!                 sub2_set_ghost_live) can be tested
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
!! &TEST4_PARAMS (same namelist file as &SUB2_PARAMS) and the analytic fields
module t4l_commons
    implicit none

    integer, parameter :: t4_dp = kind(1.0D0)

    character(len=8)   :: t4_role  = 'test'     !! 'ref' : sink (grid centre) at the midpoint of the two spheres
                                                !! 'test': sink at sphere 1
    integer            :: t4_lmax  = 5          !! RAMSES nlevelmax -> grid box L = 0.5**t4_lmax (boxlen = 1)
    character(len=8)   :: t4_case  = 'plummer'  !! 'plummer': two Plummer spheres
                                                !! 'poly2'  : quadratic phi (livebc2 must be exact)
                                                !! 'poly3'  : cubic phi (livebc3 must be exact)
                                                !! 'sinks'  : host sink t4_m1 (point mass in SUB2) + companion
                                                !!            t4_m2 at t4_d + optional gas Plummer spheres
                                                !!            (t4_mg, t4_ag) around the host and (t4_mg2,
                                                !!            t4_ag2) around the companion; RAMSES phi as
                                                !!            RAMSES computes it (cloud CIC, discrete Poisson)
    character(len=8)   :: t4_ghost = 'bc'       !! 'exact': analytic phi in the ghosts (needs a livebc mode)
                                                !! 'bc'   : sub2 boundary of sub2_debug_bc
    !! Plummer spheres (code units); sphere 2 at sphere 1 + t4_d * t4_e
    real(t4_dp)        :: t4_m1 = 1.0D0, t4_m2 = 1.0D0
    real(t4_dp)        :: t4_a  = 1.0D0/1024.0D0    !! scale radius of both spheres
    real(t4_dp)        :: t4_d  = 1.0D0/32.0D0      !! separation
    real(t4_dp), dimension(1:3) :: t4_e = (/1.0D0, 0.0D0, 0.0D0/)   !! direction (normalised in t4l_init)
    !! Sink position inside its finest RAMSES cell, in units of L (0: cell corner, 0.5: centre)
    real(t4_dp), dimension(1:3) :: t4_soff = (/0.5D0, 0.5D0, 0.5D0/)
    !! Cells are refined to t4_lmax only within t4_rfine*L (+ their own size) of the sink
    real(t4_dp)        :: t4_rfine = 4.0D0
    !! 'sinks': gas Plummer sphere around the host (mass, scale radius), density floor
    !! (everywhere, in RAMSES and in SUB2), half width of the finest-cell region where
    !! RAMSES phi is solved (units of L; Dirichlet from the continuum potential outside)
    real(t4_dp)        :: t4_mg = 0.0D0, t4_ag = 1.0D0/64.0D0
    !! 'sinks': gas Plummer sphere around the companion (mass, scale radius)
    real(t4_dp)        :: t4_mg2 = 0.0D0, t4_ag2 = 1.0D0/64.0D0
    real(t4_dp)        :: t4_floor = 1.0D-10
    !! truncation radius of the gas spheres around their centres (code units; 0: none).
    !! rt < L/2 keeps the host gas inside the SUB2 box (no sub-L gas structure outside)
    real(t4_dp)        :: t4_rt = 0.0D0
    !! SUB2 gas density: cell average (.true., consistent with the RAMSES cell average)
    !! or the value at the cell centre (.false.)
    logical            :: t4_sub2avg = .true.
    !! write phi and the analytic phi of every SUB2 cell (ghosts included) to the
    !! output folder (phi.bin: (N+2)^3 float64 x 2, x fastest)
    logical            :: t4_dump = .false.
    !! 'sinks': RAMSES phi, f of the finest cells = continuum field at the cell centres
    !! (ideal RAMSES, no discretisation error; uold unchanged) instead of the discrete
    !! solve. Meaningful for the external field only (split modes assume the discrete phi)
    logical            :: t4_rideal = .false.
    integer            :: t4_nu = 24
    character(len=128) :: t4_outdir = '/Users/jinsurhee/data/SUBSUB/test/test4_livebc/'   !! results

    namelist/test4_params/t4_role, t4_lmax, t4_case, t4_ghost, t4_m1, t4_m2, t4_a, t4_d, t4_e, &
        & t4_soff, t4_rfine, t4_outdir, t4_mg, t4_ag, t4_floor, t4_nu, t4_rt, t4_sub2avg, &
        & t4_mg2, t4_ag2, t4_dump, t4_rideal

    !! Set by t4l_init: sink position, sphere centres relative to the sink, L
    real(t4_dp), dimension(1:3) :: t4_xs, t4_x1, t4_x2
    real(t4_dp) :: t4_L
    !! Stub tree level of every grid (t4l_setfield) and the RAMSES sink acceleration
    !! of the last discrete solve (t4l_ramses_phi)
    integer :: t4_ng = 0
    integer, dimension(:), allocatable :: t4_glev
    real(t4_dp), dimension(1:3) :: t4_asink = 0.0D0
    logical :: t4_verbose = .true.                   !! log of the RAMSES solve (t4l_move: off)

contains
    !! Analytic potential phi, acceleration g = -grad phi and density at r
    !! (relative to the sink; G = 1, i.e. factG of the stub)
    subroutine t4l_field(r, ph, g, rho)
        real(t4_dp), dimension(1:3), intent(in) :: r
        real(t4_dp), intent(out) :: ph, rho
        real(t4_dp), dimension(1:3), intent(out) :: g
        real(t4_dp), dimension(1:3) :: s
        real(t4_dp) :: q, pi4, x, y, z

        pi4 = 4.0D0*acos(-1.0D0)
        select case(trim(t4_case))
        case('poly2', 'poly3')
            !! phi = [0.7 x^2 + 0.4 y^2 - 0.3 z^2 + 0.5 x y]/L^2 + 0.2 x/L
            !!     (+ [0.6 x^3 - 0.4 x y^2 + 0.5 x y z + 0.3 z^3]/L^3 for poly3)
            x = r(1)/t4_L;  y = r(2)/t4_L;  z = r(3)/t4_L
            ph  = 0.7D0*x*x + 0.4D0*y*y - 0.3D0*z*z + 0.5D0*x*y + 0.2D0*x
            s   = (/1.4D0*x + 0.5D0*y + 0.2D0, 0.8D0*y + 0.5D0*x, -0.6D0*z/)
            rho = (1.4D0 + 0.8D0 - 0.6D0)/t4_L**2/pi4
            if(trim(t4_case) == 'poly3') then
                ph  = ph + 0.6D0*x**3 - 0.4D0*x*y*y + 0.5D0*x*y*z + 0.3D0*z**3
                s   = s + (/1.8D0*x*x - 0.4D0*y*y + 0.5D0*y*z, -0.8D0*x*y + 0.5D0*x*z, 0.5D0*x*y + 0.9D0*z*z/)
                rho = rho + (3.6D0*x - 0.8D0*x + 1.8D0*z)/t4_L**2/pi4
            end if
            g = -s/t4_L
        case('sinks')
            !! continuum: point-mass host and companion, gas Plummer spheres around both
            ph = 0.0D0;  g = 0.0D0
            q  = sqrt(sum(r*r))
            if(q > 0.0D0) then
                ph = ph - t4_m1/q
                g  = g - t4_m1*r/q**3
            end if
            s  = r - t4_x2
            q  = sqrt(sum(s*s))
            if(q > 0.0D0) then
                ph = ph - t4_m2/q
                g  = g - t4_m2*s/q**3
            end if
            call t4l_gas(r, q, s, rho)
            ph  = ph + q
            g   = g + s
            rho = rho + t4_floor
        case default
            ph = 0.0D0;  g = 0.0D0;  rho = 0.0D0
            s  = r - t4_x1
            q  = sum(s*s) + t4_a**2
            ph = ph - t4_m1/sqrt(q)
            g  = g - t4_m1*s/q**1.5D0
            rho = rho + 3.0D0*t4_m1/(pi4*t4_a**3)*(1.0D0 + sum(s*s)/t4_a**2)**(-2.5D0)
            s  = r - t4_x2
            q  = sum(s*s) + t4_a**2
            ph = ph - t4_m2/sqrt(q)
            g  = g - t4_m2*s/q**1.5D0
            rho = rho + 3.0D0*t4_m2/(pi4*t4_a**3)*(1.0D0 + sum(s*s)/t4_a**2)**(-2.5D0)
        end select
    end subroutine t4l_field

    !! 'sinks': gas density averaged over the cube of size sz centred at r
    !! (relative to the sink), as RAMSES holds it (cell average, not the value at
    !! the centre): both gas Plummer spheres + floor
    real(t4_dp) function t4l_gas_avg(r, sz)
        real(t4_dp), dimension(1:3), intent(in) :: r
        real(t4_dp), intent(in) :: sz
        t4l_gas_avg = t4_floor
        if(t4_mg  > 0.0D0) t4l_gas_avg = t4l_gas_avg + pl_avg(r, sz, t4_mg, t4_ag)
        if(t4_mg2 > 0.0D0) t4l_gas_avg = t4l_gas_avg + pl_avg(r - t4_x2, sz, t4_mg2, t4_ag2)
    end function t4l_gas_avg

    !! One Plummer sphere (mass m, scale a, truncated at t4_rt) averaged over the cube
    !! of size sz centred at r (relative to the sphere): ns^3 sub-cubes, 3^3
    !! Gauss-Legendre points each; ns grows when the cube is large compared with a
    !! or its distance to the sphere
    real(t4_dp) function pl_avg(r, sz, m, a)
        real(t4_dp), dimension(1:3), intent(in) :: r
        real(t4_dp), intent(in) :: sz, m, a
        real(t4_dp), dimension(1:3), parameter :: gx = (/-0.7745966692414834D0, 0.0D0, 0.7745966692414834D0/)
        real(t4_dp), dimension(1:3), parameter :: gw = (/5.0D0/9.0D0, 8.0D0/9.0D0, 5.0D0/9.0D0/)
        real(t4_dp), dimension(1:3) :: q, x
        real(t4_dp) :: dmin, h, s, pi4
        integer :: ns, i, j, k, ia, ib, ic

        pi4  = 4.0D0*acos(-1.0D0)
        q    = max(abs(r) - 0.5D0*sz, 0.0D0)
        dmin = sqrt(sum(q*q))
        ns   = max(1, min(16, ceiling(2.0D0*sz/max(a, dmin))))
        h    = sz/dble(ns)
        s    = 0.0D0
        do k=1, ns
          do j=1, ns
            do i=1, ns
              do ic=1, 3
                do ib=1, 3
                  do ia=1, 3
                    x = r - 0.5D0*sz + h*(dble((/i, j, k/)) - 0.5D0) + 0.5D0*h*(/gx(ia), gx(ib), gx(ic)/)
                    if(t4_rt > 0.0D0 .and. sum(x*x) >= t4_rt**2) cycle
                    s = s + gw(ia)*gw(ib)*gw(ic)*(1.0D0 + sum(x*x)/a**2)**(-2.5D0)
                  end do
                end do
              end do
            end do
          end do
        end do
        pl_avg = 3.0D0*m/(pi4*a**3)*s/(8.0D0*dble(ns)**3)
    end function pl_avg

    !! Both gas Plummer spheres (host: t4_mg, t4_ag at 0; companion: t4_mg2, t4_ag2
    !! at t4_x2): potential ph, acceleration g, density rho (no floor) at r (G = 1)
    subroutine t4l_gas(r, ph, g, rho)
        real(t4_dp), dimension(1:3), intent(in) :: r
        real(t4_dp), intent(out) :: ph, rho
        real(t4_dp), dimension(1:3), intent(out) :: g
        real(t4_dp), dimension(1:3) :: g2
        real(t4_dp) :: ph2, rho2
        ph = 0.0D0;  g = 0.0D0;  rho = 0.0D0
        if(t4_mg > 0.0D0) call pl_field(r, t4_mg, t4_ag, ph, g, rho)
        if(t4_mg2 > 0.0D0) then
            call pl_field(r - t4_x2, t4_mg2, t4_ag2, ph2, g2, rho2)
            ph = ph + ph2;  g = g + g2;  rho = rho + rho2
        end if
    end subroutine t4l_gas

    !! One Plummer sphere (mass m, scale a), truncated at t4_rt if t4_rt > 0, at r
    !! relative to its centre:
    !!   r < rt : ph = -[M(r)/r + (m/a)((1 + r^2/a^2)^(-3/2) - (1 + rt^2/a^2)^(-3/2))]
    !!   r >= rt: ph = -M(rt)/r,   M(r) = m r^3/(r^2 + a^2)^(3/2)
    subroutine pl_field(r, m, a, ph, g, rho)
        real(t4_dp), dimension(1:3), intent(in) :: r
        real(t4_dp), intent(in) :: m, a
        real(t4_dp), intent(out) :: ph, rho
        real(t4_dp), dimension(1:3), intent(out) :: g
        real(t4_dp) :: q2, q, mt, pi4
        pi4 = 4.0D0*acos(-1.0D0)
        q2  = sum(r*r)
        if(t4_rt <= 0.0D0) then
            ph  = -m/sqrt(q2 + a**2)
            g   = -m*r/(q2 + a**2)**1.5D0
            rho = 3.0D0*m/(pi4*a**3)*(1.0D0 + q2/a**2)**(-2.5D0)
        else if(q2 < t4_rt**2) then
            ph  = -(m*q2/(q2 + a**2)**1.5D0 + m/a*((1.0D0 + q2/a**2)**(-1.5D0) &
                & - (1.0D0 + t4_rt**2/a**2)**(-1.5D0)))
            g   = -m*r/(q2 + a**2)**1.5D0
            rho = 3.0D0*m/(pi4*a**3)*(1.0D0 + q2/a**2)**(-2.5D0)
        else
            q   = sqrt(q2)
            mt  = m*t4_rt**3/(t4_rt**2 + a**2)**1.5D0
            ph  = -mt/q
            g   = -mt*r/q**3
            rho = 0.0D0
        end if
    end subroutine pl_field

end module t4l_commons
!################################################################
!################################################################
!################################################################
!################################################################
!! RAMSES read_params / init_sink / AMR tree for this test
!!   Command line: [namelist] (default test.nml)
!!   Tree: a cell of level l (size s = 0.5**l) is refined if l < t4_lmax and it
!!   overlaps the cube of half width R_l around the sink (max norm), with
!!     R_l = t4_rfine*L          for l = t4_lmax - 1 (parents of the finest cells)
!!     R_l = t4_rfine*L + s      for coarser levels (one-cell buffer, ~ RAMSES 2:1)
!!   The finest cells therefore cover at least t4_rfine*L around the sink (up to
!!   t4_rfine*L + 2L); small t4_rfine puts coarser cells into the stencils.
!!   phi, f of every cell: the analytic field at its centre (ideal RAMSES).
subroutine t4l_init()
  use amr_commons
  use pm_commons
  use hydro_commons
  use poisson_commons
  use t4l_commons
  implicit none

  integer :: ilun, ierr, l, ind, ii, jj, kk, igrid, ng, icell, nb
  integer, dimension(:), allocatable :: glev
  real(dp) :: sz, rr
  real(dp), dimension(1:3) :: xc
  logical :: ok

  if(command_argument_count() >= 1) then
     call get_command_argument(1, namelist_file)
  else
     namelist_file = 'test.nml'
  end if

  !! &TEST4_PARAMS
  inquire(file=trim(namelist_file), exist=ok)
  if(.not. ok) then
     if(myid == 1) write(*,*) 'TEST4: namelist file not found: ', trim(namelist_file)
     call sub2_cleanstop()
  end if
  open(newunit=ilun, file=trim(namelist_file), status='old', action='read')
  read(ilun, nml=test4_params, iostat=ierr)
  close(ilun)
  if(ierr /= 0) then
     if(myid == 1) write(*,*) 'TEST4: error reading &TEST4_PARAMS in ', trim(namelist_file)
     call sub2_cleanstop()
  end if
  if(t4_lmax < 1 .or. t4_lmax > 10) then
     if(myid == 1) write(*,*) 'TEST4: t4_lmax must be between 1 and 10'
     call sub2_cleanstop()
  end if
  if(trim(t4_role) /= 'ref' .and. trim(t4_role) /= 'test') then
     if(myid == 1) write(*,*) "TEST4: t4_role must be 'ref' or 'test'"
     call sub2_cleanstop()
  end if
  if(trim(t4_case) /= 'plummer' .and. trim(t4_case) /= 'poly2' .and. trim(t4_case) /= 'poly3' .and. &
     & trim(t4_case) /= 'sinks') then
     if(myid == 1) write(*,*) "TEST4: t4_case must be 'plummer', 'poly2', 'poly3' or 'sinks'"
     call sub2_cleanstop()
  end if
  if(trim(t4_case) == 'sinks') then
     if(trim(t4_role) /= 'test' .or. t4_mg < 0.0D0 .or. t4_ag <= 0.0D0 .or. t4_mg2 < 0.0D0 .or. t4_ag2 <= 0.0D0 .or. t4_floor <= 0.0D0 .or. t4_rt < 0.0D0 .or. &
        & dble(t4_nu) < t4_rfine + 4.0D0 .or. dble(t4_nu) < t4_d/0.5D0**t4_lmax + dble(ir_cloud) + 3.0D0) then
        if(myid == 1) write(*,*) "TEST4: 'sinks' needs role 'test', mg, mg2, rt >= 0, ag, ag2, floor > 0, ", &
             & 'nu >= rfine + 4 and nu >= d/L + ir_cloud + 3'
        call sub2_cleanstop()
     end if
  end if
  if(trim(t4_ghost) /= 'exact' .and. trim(t4_ghost) /= 'bc') then
     if(myid == 1) write(*,*) "TEST4: t4_ghost must be 'exact' or 'bc'"
     call sub2_cleanstop()
  end if
  if(t4_m1 <= 0.0D0 .or. t4_m2 < 0.0D0 .or. t4_a <= 0.0D0 .or. t4_d < 0.0D0 .or. &
     & sqrt(sum(t4_e**2)) == 0.0D0 .or. any(t4_soff < 0.0D0) .or. any(t4_soff >= 1.0D0) .or. &
     & t4_rfine < 0.0D0) then
     if(myid == 1) write(*,*) 'TEST4: need m1, a > 0, m2, d, rfine >= 0, |e| > 0, 0 <= soff < 1'
     call sub2_cleanstop()
  end if

  nrestart  = 0
  nlevelmax = t4_lmax
  boxlen    = 1.0D0
  sink      = .true.
  nsinkmax  = 10
  t4_L      = 0.5D0**t4_lmax
  t4_e      = t4_e/sqrt(sum(t4_e**2))

  !! Sink: inside the finest cell whose lower corner is the box centre; spheres
  !! relative to the sink
  t4_xs = 0.5D0 + t4_soff*t4_L
  if(trim(t4_role) == 'ref') then
     t4_x1 = -0.5D0*t4_d*t4_e
  else
     t4_x1 = 0.0D0
  end if
  t4_x2 = t4_x1 + t4_d*t4_e

  allocate(msink(1:nsinkmax), idsink(1:nsinkmax))
  allocate(xsink(1:nsinkmax, 1:ndim), vsink(1:nsinkmax, 1:ndim))
  nsink      = 1
  idsink(1)  = 1
  msink(1)   = 0.0D0      !! plummer/poly: sphere 1 is gas on the grid; no sink potential (SUB2 adds -G msink/r)
  if(trim(t4_case) == 'sinks') msink(1) = t4_m1    !! host sink: point mass in SUB2, cloud in RAMSES
  xsink(1,:) = t4_xs
  vsink      = 0.0D0

  !! Tree, pass 1: count the grids (a refined cell holds one grid of 8 cells)
  nx = 1; ny = 1; nz = 1
  icoarse_min = 0; icoarse_max = 0; jcoarse_min = 0; kcoarse_min = 0
  ncoarse  = 1
  nb = 1
  do l=1, t4_lmax-1
     sz = 0.5D0**l
     rr = t4_rfine*t4_L + sz
     nb = nb + min(2**(3*l), (2*ceiling(rr/sz) + 3)**3)
  end do
  ngridmax = nb

  allocate(son(1:ncoarse+2**ndim*ngridmax), cpu_map(1:ncoarse+2**ndim*ngridmax))
  allocate(xg(1:ngridmax, 1:ndim), glev(1:ngridmax))
  son = 0; cpu_map = 1
  son(1) = 1; xg(1,:) = 0.5D0; glev(1) = 0
  ng = 1; igrid = 0
  do while(igrid < ng)
     igrid = igrid + 1
     l  = glev(igrid) + 1                       !! level of the cells of this grid
     sz = 0.5D0**l
     if(l >= t4_lmax) cycle
     do ind=1, 2**ndim
        ii = mod(ind-1, 2); jj = mod((ind-1)/2, 2); kk = (ind-1)/4
        icell = ncoarse + (ind-1)*ngridmax + igrid
        xc    = xg(igrid,:) + dble((/2*ii-1, 2*jj-1, 2*kk-1/))*0.5D0*sz
        rr = t4_rfine*t4_L
        if(l < t4_lmax - 1) rr = rr + sz
        if(maxval(abs(xc - t4_xs)) - 0.5D0*sz >= rr) cycle
        ng = ng + 1
        if(ng > ngridmax) then
           write(*,*) 'TEST4: ngridmax too small'
           call sub2_cleanstop()
        end if
        son(icell) = ng
        xg(ng,:)   = xc
        glev(ng)   = l
     end do
  end do

  t4_ng = ng
  call move_alloc(glev, t4_glev)
  call t4l_setfield()
  if(myid == 1) write(*,'(a,i8,a,i8)') ' TEST4: AMR grids =', ng, '   ngridmax =', ngridmax

end subroutine t4l_init
!################################################################
!################################################################
!################################################################
!################################################################
!! Cell values of the stub tree for the current setup (t4l_init; t4l_move calls it
!! again whenever the companion moves): uold at rest (rho = 1; 'sinks': the gas
!! density), phi and f analytic at every cell centre ('sinks': finest cells within
!! t4_nu*L from the discrete RAMSES solve, t4l_ramses_phi; other cells: continuum)
subroutine t4l_setfield()
  use amr_commons
  use hydro_commons
  use poisson_commons, only: phi, f
  use t4l_commons
  implicit none

  integer :: igrid, ind, ii, jj, kk, icell, nu
  integer, dimension(1:3) :: mm
  real(dp) :: sz, ph, rho, xc0
  real(dp), dimension(1:3) :: xc, g
  real(dp), dimension(:,:,:), allocatable :: phu

  if(.not. allocated(uold)) allocate(uold(1:ncoarse+2**ndim*ngridmax, 1:5))
  if(.not. allocated(phi)) allocate(phi(1:ncoarse+2**ndim*ngridmax), f(1:ncoarse+2**ndim*ngridmax, 1:ndim))
  uold(:,1) = 1.0D0; uold(:,2:4) = 0.0D0; uold(:,5) = 1.0D0
  phi = 0.0D0; f = 0.0D0
  nu = t4_nu
  if(trim(t4_case) == 'sinks') then
     allocate(phu(-nu:nu, -nu:nu, -nu:nu))
     call t4l_ramses_phi(nu, phu)
  end if
  xc0 = 0.5D0 + 0.5D0*t4_L                      !! centre of the finest cell m = 0 (holds the sink)
  do igrid=1, t4_ng
     sz = 0.5D0**(t4_glev(igrid) + 1)
     do ind=1, 2**ndim
        ii = mod(ind-1, 2); jj = mod((ind-1)/2, 2); kk = (ind-1)/4
        icell = ncoarse + (ind-1)*ngridmax + igrid
        xc    = xg(igrid,:) + dble((/2*ii-1, 2*jj-1, 2*kk-1/))*0.5D0*sz
        call t4l_field(xc - t4_xs, ph, g, rho)
        phi(icell)  = ph
        f(icell,:)  = g
        if(trim(t4_case) == 'sinks') then
           uold(icell,1) = t4l_gas_avg(xc - t4_xs, sz)     !! cell average, as RAMSES
           mm = nint((xc - xc0)/t4_L)
           if(t4_glev(igrid) + 1 == t4_lmax .and. maxval(abs(mm)) <= nu - 1 .and. .not. t4_rideal) then
              phi(icell) = phu(mm(1), mm(2), mm(3))
              f(icell,1) = -(phu(mm(1)+1,mm(2),mm(3)) - phu(mm(1)-1,mm(2),mm(3)))/(2.0D0*t4_L)
              f(icell,2) = -(phu(mm(1),mm(2)+1,mm(3)) - phu(mm(1),mm(2)-1,mm(3)))/(2.0D0*t4_L)
              f(icell,3) = -(phu(mm(1),mm(2),mm(3)+1) - phu(mm(1),mm(2),mm(3)-1))/(2.0D0*t4_L)
           end if
        end if
     end do
  end do
  if(allocated(phu)) deallocate(phu)

end subroutine t4l_setfield
!################################################################
!################################################################
!################################################################
!################################################################
!! 'sinks': RAMSES phi on the finest cells around the host, as RAMSES computes it
!!   Nodes m in [-nu, nu]^3, centres x_c0 + m L (x_c0: finest cell holding the sink).
!!   Source (mass per node): host and companion sinks as RAMSES clouds (same
!!   construction as create_cloud_from_sink: lattice (i,j,k) dx_min/2,
!!   |x| <= ir_cloud dx_min, mass M/ncloud, CIC on the finest cells) + gas
!!   <rho>_m L^3 (gas Plummer + floor averaged over the cell, the uold of the cells).
!!   Discrete Poisson (7-point, as RAMSES) on the interior nodes by CG,
!!   Dirichlet on the outer layer: continuum potential of the cloud masses (point
!!   masses at the node centres) + both gas Plummer spheres (truncated at t4_rt if > 0)
!!   (floor neglected).
!!   Independent of the SUB2 split boundary (no lattice Green function here).
!!   Also the host sink acceleration as RAMSES computes it (asink.txt, see below).
subroutine t4l_ramses_phi(nu, phu)
  use amr_commons, only: dp
  use pm_commons, only: ir_cloud
  use t4l_commons
  implicit none
  integer, intent(in) :: nu
  real(dp), dimension(-nu:nu,-nu:nu,-nu:nu), intent(out) :: phu

  integer :: i, j, k, ii, jj, kk, a, b, c, ncl, isk, it, ns, js
  integer, dimension(1:3) :: i0
  real(dp) :: lf, pi4, rcl, mcl, ms, rz, rzold, r0, alpha, beta, ph, q
  real(dp), dimension(1:3) :: p, u, fr, xs, xm, g3
  real(dp) :: rho3
  real(dp), dimension(1:3) :: asink, fr4
  integer :: ilun
  real(dp), dimension(1:2,1:3) :: wc
  real(dp), dimension(:,:,:), allocatable :: mass, r, pp, ap
  real(dp), dimension(:,:), allocatable :: xsrc
  real(dp), dimension(:), allocatable :: msrc

  lf  = t4_L
  pi4 = 4.0D0*acos(-1.0D0)
  rcl = dble(ir_cloud)*lf                        !! dx_min = L (boxlen 1, aexp 1, nlevelsheld 0)
  allocate(mass(-nu:nu,-nu:nu,-nu:nu), r(-nu:nu,-nu:nu,-nu:nu), pp(-nu:nu,-nu:nu,-nu:nu), ap(-nu:nu,-nu:nu,-nu:nu))
  mass = 0.0D0

  !! Clouds (position of the sink relative to the centre of cell m = 0)
  ncl = 0
  do kk=-2*ir_cloud, 2*ir_cloud
     do jj=-2*ir_cloud, 2*ir_cloud
        do ii=-2*ir_cloud, 2*ir_cloud
           p = (/dble(ii), dble(jj), dble(kk)/)*lf/2.0D0
           if(sqrt(sum(p**2)) <= rcl) ncl = ncl + 1
        end do
     end do
  end do
  do isk=1, 2
     if(isk == 1) then
        ms = t4_m1;  xs = (t4_soff - 0.5D0)*lf
     else
        ms = t4_m2;  xs = (t4_soff - 0.5D0)*lf + t4_x2
     end if
     if(ms == 0.0D0) cycle
     mcl = ms/dble(ncl)
     do kk=-2*ir_cloud, 2*ir_cloud
        do jj=-2*ir_cloud, 2*ir_cloud
           do ii=-2*ir_cloud, 2*ir_cloud
              p = (/dble(ii), dble(jj), dble(kk)/)*lf/2.0D0
              if(sqrt(sum(p**2)) > rcl) cycle
              u  = (xs + p)/lf
              i0 = floor(u)
              fr = u - dble(i0)
              wc(1,:) = 1.0D0 - fr;  wc(2,:) = fr
              do c=1, 2
                 do b=1, 2
                    do a=1, 2
                       mass(i0(1)+a-1,i0(2)+b-1,i0(3)+c-1) = mass(i0(1)+a-1,i0(2)+b-1,i0(3)+c-1) &
                            & + mcl*wc(a,1)*wc(b,2)*wc(c,3)
                    end do
                 end do
              end do
           end do
        end do
     end do
  end do

  !! Point sources for the Dirichlet layer (cloud masses only; gas analytic)
  ns = count(mass /= 0.0D0)
  allocate(xsrc(1:3,1:max(ns,1)), msrc(1:max(ns,1)))
  js = 0
  do k=-nu, nu
     do j=-nu, nu
        do i=-nu, nu
           if(mass(i,j,k) == 0.0D0) cycle
           js = js + 1
           xsrc(:,js) = dble((/i, j, k/))*lf
           msrc(js)   = mass(i,j,k)
        end do
     end do
  end do

  !! Gas: cell-averaged rho of the finest cells (relative to the sink: x_m - x_s)
  xs = (t4_soff - 0.5D0)*lf
  do k=-nu, nu
     do j=-nu, nu
        do i=-nu, nu
           xm = dble((/i, j, k/))*lf - xs
           mass(i,j,k) = mass(i,j,k) + t4l_gas_avg(xm, lf)*lf**3
        end do
     end do
  end do

  !! Dirichlet layer
  phu = 0.0D0
  do k=-nu, nu
     do j=-nu, nu
        do i=-nu, nu
           if(max(abs(i), abs(j), abs(k)) < nu) cycle
           xm = dble((/i, j, k/))*lf
           ph = 0.0D0
           do js=1, ns
              ph = ph - msrc(js)/sqrt(sum((xm - xsrc(:,js))**2))
           end do
           call t4l_gas(xm - xs, q, g3, rho3)
           ph = ph + q
           phu(i,j,k) = ph
        end do
     end do
  end do

  !! CG on A = -Lap:  (6 phi - sum nb) = -4 pi m / L
  r = 0.0D0
  do k=-nu+1, nu-1
     do j=-nu+1, nu-1
        do i=-nu+1, nu-1
           r(i,j,k) = -pi4*mass(i,j,k)/lf - (6.0D0*phu(i,j,k) - phu(i-1,j,k) - phu(i+1,j,k) &
                    & - phu(i,j-1,k) - phu(i,j+1,k) - phu(i,j,k-1) - phu(i,j,k+1))
        end do
     end do
  end do
  pp = r;  ap = 0.0D0
  rz = sum(r*r);  r0 = sqrt(rz)
  do it=1, 20000
     do k=-nu+1, nu-1
        do j=-nu+1, nu-1
           do i=-nu+1, nu-1
              ap(i,j,k) = 6.0D0*pp(i,j,k) - pp(i-1,j,k) - pp(i+1,j,k) - pp(i,j-1,k) - pp(i,j+1,k) &
                        & - pp(i,j,k-1) - pp(i,j,k+1)
           end do
        end do
     end do
     alpha = rz/sum(pp*ap)
     phu   = phu + alpha*pp
     r     = r - alpha*ap
     rzold = rz
     rz    = sum(r*r)
     if(sqrt(rz) <= 1.0D-13*r0) exit
     beta = rz/rzold
     pp   = r + beta*pp
  end do
  if(t4_verbose) write(*,'(a,i6,a,es11.3,a,i6)') ' TEST4: RAMSES phi (discrete Poisson) CG iterations =', it, &
       & '   residual =', sqrt(rz)/r0, '   cloud particles per sink =', ncl
  !! Host sink acceleration as RAMSES computes it: force of the finest cells (4th-order
  !! gradient of force_fine, a = 4/3/(2L), b = 1/3/(4L)) CIC-interpolated to the cloud
  !! particles and averaged; written to <t4_outdir>asink.txt (code units)
  xs = (t4_soff - 0.5D0)*lf
  asink = 0.0D0
  do kk=-2*ir_cloud, 2*ir_cloud
     do jj=-2*ir_cloud, 2*ir_cloud
        do ii=-2*ir_cloud, 2*ir_cloud
           p = (/dble(ii), dble(jj), dble(kk)/)*lf/2.0D0
           if(sqrt(sum(p**2)) > rcl) cycle
           u  = (xs + p)/lf
           i0 = floor(u)
           fr = u - dble(i0)
           wc(1,:) = 1.0D0 - fr;  wc(2,:) = fr
           do c=1, 2
              do b=1, 2
                 do a=1, 2
                    i = i0(1)+a-1;  j = i0(2)+b-1;  k = i0(3)+c-1
                    fr4(1) = -(4.0D0/3.0D0*(phu(i+1,j,k) - phu(i-1,j,k))/(2.0D0*lf) &
                           & - 1.0D0/3.0D0*(phu(i+2,j,k) - phu(i-2,j,k))/(4.0D0*lf))
                    fr4(2) = -(4.0D0/3.0D0*(phu(i,j+1,k) - phu(i,j-1,k))/(2.0D0*lf) &
                           & - 1.0D0/3.0D0*(phu(i,j+2,k) - phu(i,j-2,k))/(4.0D0*lf))
                    fr4(3) = -(4.0D0/3.0D0*(phu(i,j,k+1) - phu(i,j,k-1))/(2.0D0*lf) &
                           & - 1.0D0/3.0D0*(phu(i,j,k+2) - phu(i,j,k-2))/(4.0D0*lf))
                    asink = asink + wc(a,1)*wc(b,2)*wc(c,3)*fr4/dble(ncl)
                 end do
              end do
           end do
        end do
     end do
  end do
  call execute_command_line('mkdir -p '//trim(t4_outdir))
  open(newunit=ilun, file=trim(t4_outdir)//'asink.txt', status='replace', action='write')
  write(ilun,'(3es24.15)') asink
  close(ilun)
  t4_asink = asink
  if(t4_verbose) write(*,'(a,3es12.4)') ' TEST4: RAMSES sink acceleration =', asink
  deallocate(mass, r, pp, ap, xsrc, msrc)
end subroutine t4l_ramses_phi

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
