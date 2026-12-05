!!-----
!! TEST ONLY (test5_hydro): SUB2 hydro (sub2_godunov) without gravity on one grid
!! (never ported).
!!
!!   t5h_init -> sub2_init -> sub2_coarse (one massless sink -> one grid)
!!   hydro = initial state of t5_case, then the sub-cycle loop of sub2_fine_compute
!!   without Poisson and kicks, inside one parallel region:
!!     sub2_courant -> dt = min(dt_cfl, tend - t) -> sub2_boundary -> sub2_godunov
!!
!!   Cases (s = coordinate along the axis t5_axis from the grid centre; t5_axis = 0:
!!   s = sum_d x_d/sqrt(d), the diagonal):
!!     sod    : (rho, P) = (1, 1) for s < 0, (0.125, 0.1) for s > 0, v = 0
!!              (sub2_debug_bc = 'isolated'; default tend = 0.2 L)
!!     riemann: (rho, v_s, P) = t5_ql for s < 0, t5_qr for s > 0 (v along e/|e|)
!!              (sub2_debug_bc = 'isolated'; default tend = 0.2 L)
!!     advect : rho = 1 + 0.2 sin(2 pi sum_d e_d x_d / L), v = e, P = 1
!!              (e = unit vector of the axis, or (1,..,1) for t5_axis = 0;
!!               sub2_debug_bc = 'periodic'; default tend = L: one period)
!!     sedov  : rho = 1, P = 1e-5, E0 = 1 spread over the 2^d cells at the centre
!!              (sub2_debug_bc = 'isolated'; default tend: shock radius ~ 0.35 L, xi = 1.15)
!!     gresho : Gresho vortex in the x-y plane (d >= 2), r = sqrt(x^2 + y^2)/L, rho = 1,
!!              v_phi = 5r, P = 5 + 12.5 r^2                               (r < 0.2)
!!              v_phi = 2 - 5r, P = 9 + 12.5 r^2 - 20 r + 4 ln(5r)        (0.2 <= r < 0.4)
!!              v_phi = 0, P = 3 + 4 ln 2                                 (r >= 0.4)
!!              (stationary solution; default tend = L, 0.8 turns at r = 0.2 L)
!!     live   : livebc2/3 (d = 3): RAMSES gas rho = 1 + t5_rgrad . x/L, v = t5_u0, P = 1
!!              (static stub cells), sink velocity t5_vsink; SUB2 starts from the same
!!              field in the sink frame. t5_nfine fine steps: sub2_fine_update (frame,
!!              RAMSES cells, live ghosts with reconstruction) + hydro sub-steps.
!!              Uniform flow, or a static density gradient (t5_u0 = 0): the exact
!!              solution is the initial state.
!!     polytrope: n = 1 polytrope (t5_gamma = 2), rho = sin(k r)/(k r), k = pi/R,
!!              R = t5_rpoly L, P = K rho^2, K = 2 G R^2/pi; rho = t5_floor outside R;
!!              isolated (d = 3); t5_nfine calls of sub2_fine_compute (kdk with the
!!              Poisson solver), i.e. gravity and hydro as in a run.
!!   t5_freebc (isolated): the ghosts are overwritten after sub2_boundary with the nearest
!!   interior cell (transmissive boundary; sub2_boundary removes inflow).
!!   Times: t5_tend in units of L (velocity unit 1, rho unit 1); polytrope: in units
!!   of 1/sqrt(G rho_c) (sound crossing of R: 0.886).
!!
!!   Measures: relative change of total mass and energy, max transverse deviation
!!   (sod/riemann/advect along one axis: the solution depends on s only), L1 error
!!   against the exact solution (advect: rho of the shifted profile; gresho: v_phi of
!!   the initial state), gresho: relative change of the kinetic energy.
!!   live: transverse = max |q - q_exact| (q = rho, v_i, P), L1 = mass balance
!!         (M1 - M0 + F_out)/M0 with F_out the outflow summed from bflux, dekin = the
!!         same for the total energy.
!!   polytrope: transverse = max |v|/c_c, L1 = rms |v|/c_c (cells with rho > 0.01),
!!         dekin = rho_max - 1; c_c = central sound speed.
!!   live, polytrope: <tag>.hist, one line per fine step.
!!   Results in t5_outdir:
!!     summary.txt   one line per run (appended)
!!     <tag>.bin     all interior cells: header (int32 ndim, N; real64 L, t, gamma),
!!                   then per cell (i fastest): x, y, z, rho, vx, vy, vz, P
!!     <tag>.prof    t5_axis > 0: the line through the centre along the axis
!!                   (s, rho, v_s, P)
!!
!!   Usage: ./t5h_run[_omp...] [namelist]   (e.g. sod.nml)
!!-----
program t5h_run
  use sub2_commons
  use t5h_commons
  use amr_commons, only: myid
#ifndef WITHOUTMPI
  use amr_commons, only: ncpu
  use mpi_mod
#endif
!$ use omp_lib, only: omp_get_max_threads
  implicit none

  integer :: key, m, nthr, nstep, ilun, i, j, k, nd, ie, ic, kline
  integer, dimension(1:3) :: idx
  integer(kind=8) :: c0, c1, crate
  real(sub2_dp) :: t, dt, dt_cfl, tend, L, dx, gam, pi, rho, p, s, v(1:3), e(1:3), x(1:3)
  real(sub2_dp) :: mass0, mass1, ener0, ener1, dtrans, l1, ref, twall, dekin, ek0, ek1
  real(sub2_dp) :: tf, fin, rpoly, kpoly, cc
  real(sub2_dp), dimension(1:5) :: fout
  integer :: ifine, ihist
  character(len=256) :: fname, tag
  character(len=8) :: cn
  logical :: exists
#ifndef WITHOUTMPI
  integer :: ierr
#endif

#ifndef WITHOUTMPI
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, myid, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, ncpu, ierr)
  myid = myid + 1
#endif

  call t5h_init()
  call sub2_init()
  call sub2_coarse()

#ifndef WITHOUTMPI
  if(ncpu > 1) then
     if(myid == 1) write(*,*) 'TEST5: run with one MPI rank'
     call sub2_cleanstop()
  end if
#endif
  if(sub2_info%indend /= 1) then
     write(*,*) 'TEST5: expected one grid on rank 1, indend =', sub2_info%indend
     call sub2_cleanstop()
  end if
  if(t5_axis > sub2_ndim) then
     write(*,*) 'TEST5: t5_axis > sub2_ndim'
     call sub2_cleanstop()
  end if
  if(trim(t5_case) == 'advect' .and. sub2_bc_mode /= sub2_bc_periodic) then
     write(*,*) "TEST5: advect needs sub2_debug_bc='periodic'"
     call sub2_cleanstop()
  end if
  if(t5_freebc .and. sub2_bc_mode /= sub2_bc_isolated) then
     write(*,*) "TEST5: t5_freebc needs sub2_debug_bc='isolated'"
     call sub2_cleanstop()
  end if
  if(trim(t5_case) == 'live' .and. (.not. sub2_bc_islive .or. sub2_bc_issplit .or. sub2_ndim /= 3)) then
     write(*,*) "TEST5: live needs sub2_debug_bc='livebc1', 'livebc2' or 'livebc3' and d = 3"
     call sub2_cleanstop()
  end if
  if(trim(t5_case) == 'polytrope' .and. (sub2_bc_mode /= sub2_bc_isolated .or. sub2_ndim /= 3)) then
     write(*,*) "TEST5: polytrope needs sub2_debug_bc='isolated' and d = 3"
     call sub2_cleanstop()
  end if
  if(trim(t5_case) /= 'advect' .and. trim(t5_case) /= 'gresho' .and. trim(t5_case) /= 'live' .and. &
   & sub2_bc_mode /= sub2_bc_isolated) then
     write(*,*) "TEST5: sod/riemann/sedov need sub2_debug_bc='isolated'"
     call sub2_cleanstop()
  end if
  if(trim(t5_case) == 'gresho' .and. sub2_ndim < 2) then
     write(*,*) 'TEST5: gresho needs sub2_ndim >= 2'
     call sub2_cleanstop()
  end if

  nd  = sub2_ndim
  ie  = nd + 2
  L   = sub2_info%boxlen
  dx  = sub2_info%dx
  gam = sub2_ramparam%gamma
  pi  = acos(-1.0D0)

  !! direction vector e
  e = 0.0D0
  if(t5_axis > 0) then
     e(t5_axis) = 1.0D0
  else
     e(1:nd) = 1.0D0
  end if

  tend = t5_tend*L
  if(trim(t5_case) == 'polytrope') tend = t5_tend/sqrt(sub2_ramparam%factG)
  rpoly = t5_rpoly*L
  kpoly = 2.0D0*sub2_ramparam%factG*rpoly**2/pi
  cc    = 2.0D0*rpoly*sqrt(sub2_ramparam%factG/pi)
  if(tend <= 0.0D0) then
     select case(trim(t5_case))
     case('sod', 'riemann'); tend = 0.2D0*L
     case('advect', 'gresho', 'live'); tend = L
     case('polytrope'); tend = 5.0D0
     case default;   tend = (0.35D0*L/1.15D0)**(0.5D0*dble(sub2_ndim + 2))   !! R ~ xi (E t^2/rho)^(1/(d+2))
     end select
  end if

  !!----- Initial state (ghosts included; the boundary overwrites them)
  associate(h => sub2_array(1)%hydro)
  do key=1, sub2_info%ntot
     call cellx(key, x)
     v = 0.0D0
     select case(trim(t5_case))
     case('sod', 'riemann')
        s = sum(e*x)/sqrt(sum(e))
        if(s < 0.0D0) then
           rho = t5_ql(1); v = t5_ql(2)*e/sqrt(sum(e)); p = t5_ql(3)
        else
           rho = t5_qr(1); v = t5_qr(2)*e/sqrt(sum(e)); p = t5_qr(3)
        end if
     case('advect')
        rho = 1.0D0 + 0.2D0*sin(2.0D0*pi*sum(e*x)/L)
        v   = e
        p   = 1.0D0
     case('gresho')
        rho = 1.0D0
        call gresho(x, v, p)
     case('live')
        call livefield(x, rho, v, p)
     case('polytrope')
        s = sqrt(sum(x**2))*pi/rpoly
        if(s < 1.0D-12) then
           rho = 1.0D0
        else if(s < pi) then
           rho = max(sin(s)/s, t5_floor)
        else
           rho = t5_floor
        end if
        p = kpoly*rho**2
     case default
        rho = 1.0D0
        p   = 1.0D-5
        if(all(abs(x(1:nd)) < dx)) p = (gam - 1.0D0)*1.0D0/(2.0D0**nd*dx**nd)
     end select
     h(key,1) = rho
     h(key,2:1+nd) = rho*v(1:nd)
     h(key,ie) = p/(gam - 1.0D0) + 0.5D0*rho*sum(v(1:nd)**2)
  end do
  end associate
  sub2_array(1)%phi = 0.0D0
  call totals(mass0, ener0)

  !!----- Time loop (as sub2_fine_compute, hydro only)
  nthr = 1
!$ nthr = omp_get_max_threads()
  t = 0.0D0; dt = 0.0D0; dt_cfl = 0.0D0; nstep = 0
  fout = 0.0D0; fin = 0.0D0; ihist = 0
  if(trim(t5_case) == 'live' .or. trim(t5_case) == 'polytrope') then
     call execute_command_line('mkdir -p '//trim(t5_outdir))
     open(newunit=ihist, file=trim(t5_outdir)//trim(t5_tag)//'_hist.tmp', status='replace', action='write')
  end if
  call system_clock(c0, crate)
  do ifine=1, merge(t5_nfine, 1, trim(t5_case) == 'live' .or. trim(t5_case) == 'polytrope')
     tf = tend
     if(trim(t5_case) == 'live' .or. trim(t5_case) == 'polytrope') tf = tend*dble(ifine)/dble(t5_nfine)
     if(trim(t5_case) == 'polytrope') then
        !! gravity + hydro as in a run (kdk, Poisson with the isolated boundary)
        call sub2_fine_compute(1, tf - t)
        t = tf
        nstep = nstep + 1
     else
        !! live: frame, RAMSES cells and ghost cells, once per fine step (bflux reset)
        if(trim(t5_case) == 'live') call sub2_fine_update()
        !$omp parallel default(shared)
        do while(t < tf)
           call sub2_courant(1, dt_cfl)
           !$omp single
           dt = min(dt_cfl, tf - t)
           !$omp end single
           call sub2_boundary(1)
           if(t5_freebc) then
              !! transmissive: ghost = nearest interior cell, inflow kept (test only)
              !$omp do schedule(static)
              do m=1, sub2_nghost
                 sub2_array(1)%hydro(sub2_ghostkey(m),:) = sub2_array(1)%hydro(sub2_ghostsrc(m),:)
              end do
              !$omp end do
           end if
           call sub2_godunov(1, dt)
           !$omp single
           if(dt >= tf - t) then
              t = tf
           else
              t = t + dt
           end if
           nstep = nstep + 1
           !$omp end single
        end do
        !$omp end parallel
     end if
     if(trim(t5_case) == 'live') then
        do m=1, sub2_nhydro
           fout(m) = fout(m) + sum(sub2_array(1)%bflux(:,m))
        end do
        fin = fin + sum(min(sub2_array(1)%bflux(:,1), 0.0D0))
        call totals(mass1, ener1)
        call errlive(dtrans)
        write(ihist,'(i6,es14.6,5es14.6)') ifine, t, dtrans, (mass1 - mass0 + fout(1))/mass0, &
             & (ener1 - ener0 + fout(ie))/ener0, fout(1), fin
     else if(trim(t5_case) == 'polytrope') then
        call vpoly(dtrans, l1, dekin)
        write(ihist,'(i6,es14.6,3es14.6,i6,i8)') ifine, t, dtrans, l1, dekin, sub2_pois_ncall, sub2_pois_itot
     end if
  end do
  if(trim(t5_case) == 'live' .or. trim(t5_case) == 'polytrope') close(ihist)
  call system_clock(c1)
  twall = dble(c1 - c0)/dble(crate)
  call totals(mass1, ener1)

  !!----- Measures
  dtrans = -1.0D0; l1 = -1.0D0; dekin = -1.0D0
  if(trim(t5_case) == 'live') then
     call errlive(dtrans)
     l1    = (mass1 - mass0 + fout(1))/mass0
     dekin = (ener1 - ener0 + fout(ie))/ener0
  else if(trim(t5_case) == 'polytrope') then
     call vpoly(dtrans, l1, dekin)
  end if
  associate(h => sub2_array(1)%hydro)
  if(t5_axis > 0 .and. (trim(t5_case) == 'sod' .or. trim(t5_case) == 'riemann' .or. trim(t5_case) == 'advect')) then
     !! max |rho - rho of the cell with the same s on the centre line|
     dtrans = 0.0D0
     do key=1, sub2_info%ntot
        if(.not. interior(key)) cycle
        idx = (/sub2_key1tox(key), sub2_key1toy(key), sub2_key1toz(key)/)
        do m=1, nd
           if(m /= t5_axis) idx(m) = sub2_nn/2
        end do
        kline  = sub2_keynto1(idx(1), idx(2), idx(3))
        dtrans = max(dtrans, abs(h(key,1) - h(kline,1)))
     end do
  end if
  if(trim(t5_case) == 'advect') then
     !! exact: initial profile shifted by e t (cell average of the sine)
     l1 = 0.0D0; ic = 0
     do key=1, sub2_info%ntot
        if(.not. interior(key)) cycle
        call cellx(key, x)
        ref = 1.0D0 + 0.2D0*sin(2.0D0*pi*sum(e*(x - e*t))/L)
        !! cell average: each active direction with e_d = 1 contributes sinc(pi dx/L)
        ref = 1.0D0 + (ref - 1.0D0)*(sin(pi*dx/L)/(pi*dx/L))**nint(sum(e))
        l1  = l1 + abs(h(key,1) - ref)
        ic  = ic + 1
     end do
     l1 = l1/dble(ic)
  end if
  if(trim(t5_case) == 'gresho') then
     !! L1 of v_phi against the initial (stationary) profile, kinetic energy change
     l1 = 0.0D0; ic = 0; ek0 = 0.0D0; ek1 = 0.0D0
     do key=1, sub2_info%ntot
        if(.not. interior(key)) cycle
        call cellx(key, x)
        call gresho(x, v, ref)
        ek0 = ek0 + 0.5D0*sum(v**2)
        ref = sqrt(v(1)**2 + v(2)**2)
        call prim(key, rho, v, p)
        ek1 = ek1 + 0.5D0*rho*sum(v**2)
        s   = sqrt(x(1)**2 + x(2)**2)
        if(s > 0.0D0) then
           l1 = l1 + abs((x(1)*v(2) - x(2)*v(1))/s - ref)
        else
           l1 = l1 + abs(ref)
        end if
        ic = ic + 1
     end do
     l1    = l1/dble(ic)
     dekin = (ek1 - ek0)/ek0
  end if
  end associate

  write(cn, '(i0)') sub2_nn
  write(tag, '(a,a,i0,a,a,a,i0,a,a,a,i0)') trim(t5_tag), '_d', nd, '_N', trim(cn), '_ax', t5_axis, &
       & '_', trim(sub2_riemann), '_sl', sub2_slope_type

  write(*,'(a,a,a,i3,a,i6,a,es12.4,a,i7)') ' TEST5: ', trim(tag), '  threads=', nthr, '  N=', sub2_nn, &
       & '  t=', t, '  steps=', nstep
  write(*,'(a,es12.4,a,es12.4,a,es12.4,a,es12.4,a,es12.4,a,f9.3,a)') ' TEST5: dmass/mass =', (mass1-mass0)/mass0, &
       & '   dE/E =', (ener1-ener0)/ener0, '   transverse =', dtrans, '   L1 =', l1, '   dEkin =', dekin, '   wall =', twall, ' s'

  !!----- Results
  call execute_command_line('mkdir -p '//trim(t5_outdir))
  fname = trim(t5_outdir)//'summary.txt'
  inquire(file=trim(fname), exist=exists)
  if(exists) then
     open(newunit=ilun, file=trim(fname), status='old', position='append', action='write')
  else
     open(newunit=ilun, file=trim(fname), status='new', action='write')
     write(ilun,'(a)') '# tag d N axis riemann slope nthreads nstep t dmass dener transverse L1 dekin wall[s]'
  end if
  write(ilun,'(a,i3,i6,i3,1x,a5,i3,i4,i8,es14.6,5es12.4,f10.3)') trim(t5_tag), nd, sub2_nn, t5_axis, &
       & trim(sub2_riemann), sub2_slope_type, nthr, nstep, t, (mass1-mass0)/mass0, (ener1-ener0)/ener0, &
       & dtrans, l1, dekin, twall
  close(ilun)

  associate(h => sub2_array(1)%hydro)
  open(newunit=ilun, file=trim(t5_outdir)//trim(tag)//'.bin', access='stream', status='replace', action='write')
  write(ilun) int(nd, 4), int(sub2_nn, 4), L, t, gam
  do k=1, merge(sub2_nn, 1, nd >= 3)
     do j=1, merge(sub2_nn, 1, nd >= 2)
        do i=1, sub2_nn
           key = sub2_keynto1(i, j, k)
           call cellx(key, x)
           call prim(key, rho, v, p)
           write(ilun) x, rho, v, p
        end do
     end do
  end do
  close(ilun)

  if(trim(t5_case) == 'live' .or. trim(t5_case) == 'polytrope') then
     call execute_command_line('mv '//trim(t5_outdir)//trim(t5_tag)//'_hist.tmp '//trim(t5_outdir)//trim(tag)//'.hist')
  end if
  if(t5_axis > 0) then
     open(newunit=ilun, file=trim(t5_outdir)//trim(tag)//'.prof', status='replace', action='write')
     write(ilun,'(a,es14.6,a,f6.3)') '# s rho v_s P   t =', t, '  gamma =', gam
     do i=1, sub2_nn
        idx = sub2_nn/2
        idx(t5_axis) = i
        do m=nd+1, 3
           idx(m) = 1
        end do
        key = sub2_keynto1(idx(1), idx(2), idx(3))
        call cellx(key, x)
        call prim(key, rho, v, p)
        write(ilun,'(4es16.8)') x(t5_axis), rho, v(t5_axis), p
     end do
     close(ilun)
  end if
  end associate
  write(*,*) 'TEST5: results in ', trim(t5_outdir)//trim(tag)

  call sub2_deinit()
#ifndef WITHOUTMPI
  call MPI_Finalize(ierr)
#endif

contains

  !! cell centre relative to the grid centre (inactive components 0)
  subroutine cellx(key, x)
    integer, intent(in) :: key
    real(sub2_dp), dimension(1:3), intent(out) :: x
    integer :: m
    integer, dimension(1:3) :: idx
    idx = (/sub2_key1tox(key), sub2_key1toy(key), sub2_key1toz(key)/)
    x = 0.0D0
    do m=1, sub2_ndim
       x(m) = (dble(idx(m)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
    end do
  end subroutine cellx

  logical function interior(key)
    integer, intent(in) :: key
    integer :: m
    integer, dimension(1:3) :: idx
    idx = (/sub2_key1tox(key), sub2_key1toy(key), sub2_key1toz(key)/)
    interior = .true.
    do m=1, sub2_ndim
       if(idx(m) < 1 .or. idx(m) > sub2_nn) interior = .false.
    end do
  end function interior

  subroutine prim(key, rho, v, p)
    integer, intent(in) :: key
    real(sub2_dp), intent(out) :: rho, p
    real(sub2_dp), dimension(1:3), intent(out) :: v
    associate(h => sub2_array(1)%hydro)
    rho = h(key,1)
    v = 0.0D0
    v(1:sub2_ndim) = h(key,2:1+sub2_ndim)/rho
    p = (sub2_ramparam%gamma - 1.0D0)*(h(key,sub2_ndim+2) - 0.5D0*rho*sum(v**2))
    end associate
  end subroutine prim

  !! Gresho vortex at x (x-y plane, r in units of L): velocity and pressure
  subroutine gresho(x, v, p)
    real(sub2_dp), dimension(1:3), intent(in)  :: x
    real(sub2_dp), dimension(1:3), intent(out) :: v
    real(sub2_dp), intent(out) :: p
    real(sub2_dp) :: r, vphi
    r = sqrt(x(1)**2 + x(2)**2)/sub2_info%boxlen
    if(r < 0.2D0) then
       vphi = 5.0D0*r
       p    = 5.0D0 + 12.5D0*r**2
    else if(r < 0.4D0) then
       vphi = 2.0D0 - 5.0D0*r
       p    = 9.0D0 + 12.5D0*r**2 - 20.0D0*r + 4.0D0*log(5.0D0*r)
    else
       vphi = 0.0D0
       p    = 3.0D0 + 4.0D0*log(2.0D0)
    end if
    v = 0.0D0
    if(r > 0.0D0) then
       v(1) = -vphi*x(2)/(r*sub2_info%boxlen)
       v(2) =  vphi*x(1)/(r*sub2_info%boxlen)
    end if
  end subroutine gresho

  !! live: RAMSES field at x (relative to the sink) in the sink frame
  subroutine livefield(x, rho, v, p)
    real(sub2_dp), dimension(1:3), intent(in)  :: x
    real(sub2_dp), intent(out) :: rho, p
    real(sub2_dp), dimension(1:3), intent(out) :: v
    rho = max(1.0D0 + sum(t5_rgrad*x)/sub2_info%boxlen, 0.1D0)
    v   = t5_u0 - t5_vsink
    p   = 1.0D0
  end subroutine livefield

  !! live: max |q - q_exact| over the interior (q = rho, v_i, P)
  subroutine errlive(err)
    real(sub2_dp), intent(out) :: err
    integer :: key
    real(sub2_dp) :: r0, p0, r1, p1
    real(sub2_dp), dimension(1:3) :: xx, v0, v1
    err = 0.0D0
    do key=1, sub2_info%ntot
       if(.not. interior(key)) cycle
       call cellx(key, xx)
       call livefield(xx, r0, v0, p0)
       call prim(key, r1, v1, p1)
       err = max(err, abs(r1 - r0), maxval(abs(v1 - v0)), abs(p1 - p0))
    end do
  end subroutine errlive

  !! polytrope: max and rms |v|/c_c over the cells with rho > 0.01, rho_max - 1
  subroutine vpoly(vmax, vrms, drho)
    real(sub2_dp), intent(out) :: vmax, vrms, drho
    integer :: key, nc
    real(sub2_dp) :: r1, p1, rmax
    real(sub2_dp), dimension(1:3) :: v1
    vmax = 0.0D0; vrms = 0.0D0; nc = 0; rmax = 0.0D0
    do key=1, sub2_info%ntot
       if(.not. interior(key)) cycle
       call prim(key, r1, v1, p1)
       rmax = max(rmax, r1)
       if(r1 < 0.01D0) cycle
       vmax = max(vmax, sqrt(sum(v1**2)))
       vrms = vrms + sum(v1**2)
       nc   = nc + 1
    end do
    vmax = vmax/cc
    vrms = sqrt(vrms/dble(max(nc,1)))/cc
    drho = rmax - 1.0D0
  end subroutine vpoly

  subroutine totals(mass, ener)
    real(sub2_dp), intent(out) :: mass, ener
    integer :: key
    mass = 0.0D0; ener = 0.0D0
    do key=1, sub2_info%ntot
       if(.not. interior(key)) cycle
       mass = mass + sub2_array(1)%hydro(key,1)
       ener = ener + sub2_array(1)%hydro(key,sub2_ndim+2)
    end do
    mass = mass*sub2_info%dx**sub2_ndim
    ener = ener*sub2_info%dx**sub2_ndim
  end subroutine totals

end program t5h_run
