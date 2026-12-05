!!-----
!! TEST ONLY (test7_sink): gas in equilibrium around the host sink (point mass
!! -G M/r of sub2_poisson at the grid centre), isolated boundary, gas self-gravity
!! included (multigrid, multipole boundary).
!!
!!   t7_case = 'atmos': hydrostatic polytropic atmosphere (P = K rho^gamma, at rest)
!!       h = gamma/(gamma-1) P/rho = G M/r + (beta - 1) G M/r_b,   r_b = L/2
!!       rho = rho_b (h/h_b)^(1/(gamma-1)),  h_b = beta G M/r_b  (rho ~ r^-3/2 inside)
!!       time unit t_b = sqrt(r_b^3/(G M))
!!   t7_case = 'torus': polytropic torus with specific angular momentum l = sqrt(A) R^q
!!       (q = t7_qrot; q = 0: Papaloizou-Pringle, constant l), A = G M r0^(1-2q) so that
!!       the pressure maximum is at r0, inner edge rin, v_phi = l/R,
!!       h = C + G M/sqrt(R^2 + z^2) + A R^(2q-2)/(2q-2),  C from h(rin, 0) = 0,
!!       rho = rho_t at r0; outside the torus (where its P is below the atmosphere's)
!!       the atmosphere at rest. Time unit: the orbital period 2 pi sqrt(r0^3/(G M)).
!!   Both are exact equilibria without gas self-gravity (gas mass << M).
!!   Sink potential phi_s(r) of the equilibria:
!!     t7_soft = 0 : the one of SUB2, -G M sub2_sinkrinv(r) (point mass, or the spline
!!                   softening of sub2_sink_soft)
!!     t7_soft > 0 : Plummer, -G M/sqrt(r^2 + eps^2), eps = t7_soft L, added by this
!!                   driver to phi after every sub2_poisson (the SUB2 sink mass is 0)
!!   In the formulas below G M/r stands for -phi_s(r), and the torus has
!!   A = g_s(r0) r0^(3-2q), g_s = |d phi_s/dr| (pressure maximum at r0).
!!   Cell averages of (rho, rho v, E) from t7_nsamp^3 sub-samples.
!!
!!   Time loop: the kick-drift-kick sub-step of sub2_fine_compute, written out so
!!   that the ghosts can be reset after sub2_boundary to the initial state
!!   (t7_fixbc: Dirichlet boundary = the analytic equilibrium; the isolated
!!   zero-gradient boundary would not hold a stratified atmosphere):
!!     sub2_courant -> kick(dt/2) -> sub2_boundary [-> fixed ghosts] -> sub2_hydro
!!     -> sub2_poisson -> kick(dt/2) [-> sub2_grav_ecorr with sub2_grav_econs]
!!
!!   Diagnostics after every output (interior cells):
!!     M, K, U, Ws = sum rho phi_sink dV, Wg = 1/2 sum rho phi_gas dV, E = K + U + Ws + Wg,
!!     Lz = sum rho (x vy - y vx) dV, Mach_max and mass-weighted rms Mach,
!!     rho_max, <R> and sigma_R (mass-weighted cylindrical radius; torus),
!!     sub-steps, Poisson solves and iterations, wall time.
!!   Outputs in t7_outdir:
!!     <tag>.hist   one line per output
!!     <tag>.prof   per output: t, nb, spherical bins (r, vol, mass, sum P dV,
!!                  sum rho v_r dV, sum rho v_r^2 dV, sum rho |v_t|^2 dV) and cylindrical
!!                  bins (R, mass, Lz, sum rho v_R dV) of width dx
!!     <tag>.slice  per output: t, plane z = dx/2 (rho, P, vx, vy), plane y = dx/2
!!                  (rho, P, vx, vz), real32 N x N each
!!
!!   Usage: ./t7_run_omp [namelist]   (atmos.nml, torus.nml)
!!-----
program t7_run
  use sub2_commons
  use t7_commons
#ifndef WITHOUTMPI
  use amr_commons, only: myid, ncpu
  use mpi_mod
#endif
!$ use omp_lib, only: omp_get_max_threads
  implicit none

  integer :: key, nthr, iout, i, j, k, a, b, c, nn, ilh, ilp, ils, n, nsub, nsubtot
  integer(kind=8) :: c0, c1, crate, ct0
  real(sub2_dp) :: t, tt, dt, dtc, L, dx, gam, pi, GM, rb, hb, aq, ct, h0t, kt, tunit, twall, eps2, qr
  real(sub2_dp) :: mass0, e0, lz0
  real(sub2_dp), dimension(1:3) :: x, xs
  real(sub2_dp), dimension(1:5) :: u, q
  real(sub2_dp), dimension(1:16) :: dg
  real(sub2_dp), dimension(:,:), allocatable :: g0
  real(sub2_dp), external :: sub2_sinkrinv
  character(len=8) :: cn
  character(len=256) :: tag
#ifndef WITHOUTMPI
  integer :: ierr
#endif

#ifndef WITHOUTMPI
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, myid, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, ncpu, ierr)
  myid = myid + 1
#endif

  call t7_init()
  call sub2_init()
  call sub2_coarse()

#ifndef WITHOUTMPI
  if(ncpu > 1) then
     if(myid == 1) write(*,*) 'TEST7: run with one MPI rank'
     call sub2_cleanstop()
  end if
#endif
  if(sub2_info%indend /= 1) then
     write(*,*) 'TEST7: expected one grid on rank 1, indend =', sub2_info%indend
     call sub2_cleanstop()
  end if
  if(sub2_bc_mode /= sub2_bc_isolated .or. sub2_ndim /= 3 .or. sub2_integ_mode /= sub2_integ_kdk) then
     write(*,*) "TEST7: needs sub2_debug_bc='isolated', sub2_ndim = 3 and sub2_time_integ='kdk'"
     call sub2_cleanstop()
  end if

  nn  = sub2_nn
  L   = sub2_info%boxlen
  dx  = sub2_info%dx
  gam = sub2_ramparam%gamma
  pi  = acos(-1.0D0)
  GM  = sub2_ramparam%factG*t7_msink
  eps2 = (t7_soft*L)**2
  rb  = 0.5D0*L
  hb  = t7_beta*GM/rb
  qr  = t7_qrot
  aq  = (phis(1.000001D0*t7_r0*L) - phis(0.999999D0*t7_r0*L))/(2.0D-6*t7_r0*L)*(t7_r0*L)**(3.0D0 - 2.0D0*qr)
  ct  = phis(t7_rin*L) - aq*(t7_rin*L)**(2.0D0*qr - 2.0D0)/(2.0D0*qr - 2.0D0)
  h0t = ct - phis(t7_r0*L) + aq*(t7_r0*L)**(2.0D0*qr - 2.0D0)/(2.0D0*qr - 2.0D0)
  kt  = (gam - 1.0D0)*h0t/(gam*t7_rhot**(gam - 1.0D0))
  if(trim(t7_case) == 'atmos') then
     tunit = sqrt(rb**3/GM)
  else
     tunit = 2.0D0*pi*sqrt((t7_r0*L)**3/GM)
  end if
  if(trim(t7_case) == 'torus' .and. h0t <= 0.0D0) then
     write(*,*) 'TEST7: torus with h <= 0 at r0 (rin too close to r0?)'
     call sub2_cleanstop()
  end if

  nthr = 1
!$ nthr = omp_get_max_threads()

  !!----- Initial state: cell averages of the conservative variables
  associate(h => sub2_array(1)%hydro)
  do key=1, sub2_info%ntot
     call cellx(key, x)
     u = 0.0D0
     do c=1, t7_nsamp
        do b=1, t7_nsamp
           do a=1, t7_nsamp
              xs = x + dx*((/dble(a), dble(b), dble(c)/) - 0.5D0)/dble(t7_nsamp) - 0.5D0*dx
              call equil(xs, q)
              u(1)   = u(1) + q(1)
              u(2:4) = u(2:4) + q(1)*q(2:4)
              u(5)   = u(5) + q(5)/(gam - 1.0D0) + 0.5D0*q(1)*sum(q(2:4)**2)
           end do
        end do
     end do
     h(key,1:5) = u/dble(t7_nsamp)**3
  end do
  end associate
  sub2_array(1)%phi = 0.0D0
  allocate(g0(1:sub2_nghost, 1:5))
  do n=1, sub2_nghost
     g0(n,:) = sub2_array(1)%hydro(sub2_ghostkey(n), 1:5)
  end do
  !$omp parallel default(shared)
  call sub2_poisson(1)
  call addsoft(-1.0D0)
  !$omp end parallel

  !!----- Outputs
  write(cn, '(i0)') nn
  write(tag, '(a,a,a,a,a,a,i0)') trim(t7_tag), '_N', trim(cn), '_', trim(sub2_riemann), '_sl', sub2_slope_type
  call execute_command_line('mkdir -p '//trim(t7_outdir))
  open(newunit=ilh, file=trim(t7_outdir)//trim(tag)//'.hist', status='replace', action='write')
  write(ilh,'(a)') '# t/tunit M K U Ws Wg Lz mach_max mach_rms rho_max Rmean sigR nsub psolve piter wall[s]'
  write(ilh,'(a,6es16.8)') '# units: GM L tunit dx gamma r0 =', GM, L, tunit, dx, gam, t7_r0*L
  open(newunit=ilp, file=trim(t7_outdir)//trim(tag)//'.prof', access='stream', status='replace', action='write')
  open(newunit=ils, file=trim(t7_outdir)//trim(tag)//'.slice', access='stream', status='replace', action='write')
  write(ils) int(nn, 4), L, dx, GM, tunit, t7_r0*L, gam

  t = 0.0D0
  call diag(dg)
  mass0 = dg(1);  e0 = sum(dg(2:5));  lz0 = dg(6)
  write(ilh,'(f12.6,11es20.12,3i10,f10.3)') 0.0D0, dg(1:11), 0, 0, 0, 0.0D0
  call write_prof()
  call write_slice()

  call system_clock(c0, crate)
  nsubtot = 0
  dt = 0.0D0; dtc = 0.0D0
  do iout=1, t7_nout
     tt = t7_tend*tunit*dble(iout)/dble(t7_nout)
     sub2_pois_ncall = 0;  sub2_pois_itot = 0;  sub2_pois_imax = 0
     nsub = 0
     call system_clock(ct0)
     !$omp parallel default(shared)
     do while(t < tt)
        call sub2_courant(1, dtc)
        !$omp single
        if(.not. (dtc > 0.0D0)) then
           write(*,*) 'TEST7: non-positive or NaN time step at t =', t
           call sub2_cleanstop()
        end if
        dt = min(dtc, tt - t)
        !$omp end single
        call sub2_kick(1, 0.5D0*dt)
        call sub2_boundary(1)
        if(t7_fixbc) then
           !$omp do schedule(static)
           do n=1, sub2_nghost
              sub2_array(1)%hydro(sub2_ghostkey(n), 1:5) = g0(n,:)
           end do
           !$omp end do
        end if
        call sub2_hydro(1, dt)
        if(sub2_grav_econs) call sub2_grav_keepphi(1)
        call addsoft(1.0D0)
        call sub2_poisson(1)
        call addsoft(-1.0D0)
        call sub2_kick(1, 0.5D0*dt)
        if(sub2_grav_econs) call sub2_grav_ecorr(1, dt)
        !$omp single
        if(dt >= tt - t) then
           t = tt
        else
           t = t + dt
        end if
        nsub = nsub + 1
        !$omp end single
     end do
     !$omp end parallel
     call system_clock(c1)
     nsubtot = nsubtot + nsub
     call diag(dg)
     write(ilh,'(f12.6,11es20.12,3i10,f10.3)') t/tunit, dg(1:11), nsub, sub2_pois_ncall, sub2_pois_itot, &
          & dble(c1 - ct0)/dble(crate)
     flush(ilh)
     call write_prof()
     call write_slice()
     if(mod(iout, max(t7_nout/10, 1)) == 0) write(*,'(a,f8.3,a,i7,a,es11.3,a,es11.3,a,es11.3,a,es10.3)') &
          & ' TEST7: t =', t/tunit, '   nsub =', nsub, '   dM/M =', (dg(1)-mass0)/mass0, &
          & '   dE/|E0| =', (sum(dg(2:5)) - e0)/abs(e0), '   dLz/Lz =', (dg(6) - lz0)/max(abs(lz0), tiny(1.0D0)), &
          & '   Mach_max =', dg(7)
  end do
  call system_clock(c1)
  twall = dble(c1 - c0)/dble(crate)
  close(ilh); close(ilp); close(ils)
  write(*,'(a,a,a,i3,a,i6,a,i9,a,f10.2,a)') ' TEST7: ', trim(tag), '  threads=', nthr, '  N=', nn, &
       & '  sub-steps=', nsubtot, '  wall=', twall, ' s'
  write(*,*) 'TEST7: results in ', trim(t7_outdir)//trim(tag)

  call sub2_deinit()
#ifndef WITHOUTMPI
  call MPI_Finalize(ierr)
#endif

contains

  !! sink potential at a distance r (equilibria)
  real(sub2_dp) function phis(r)
    real(sub2_dp), intent(in) :: r
    if(t7_soft > 0.0D0) then
       phis = -GM/sqrt(r**2 + eps2)
    else
       phis = -GM*sub2_sinkrinv(max(r, 1.0D-3*sub2_info%dx))
    end if
  end function phis

  !! potential of the sink at a key: SUB2 point mass, or the softened one
  real(sub2_dp) function sinkphi(key)
    integer, intent(in) :: key
    if(t7_soft > 0.0D0) then
       sinkphi = -GM/sqrt(sub2_dist2(key) + eps2)
    else
       sinkphi = -GM*sub2_rinv(key)
    end if
  end function sinkphi

  !! softened sink (inside the parallel region): phi <- phi + sg G M/sqrt(r^2 + eps^2);
  !! sg = +1 before sub2_poisson (warm start with phi_gas only), -1 after it
  subroutine addsoft(sg)
    real(sub2_dp), intent(in) :: sg
    integer :: kk
    if(t7_soft <= 0.0D0) return
    !$omp do schedule(static)
    do kk=1, sub2_info%ntot
       sub2_array(1)%phi(kk) = sub2_array(1)%phi(kk) + sg*GM/sqrt(sub2_dist2(kk) + eps2)
    end do
    !$omp end do
  end subroutine addsoft

  !! cell centre relative to the grid centre (= sink)
  subroutine cellx(key, x)
    integer, intent(in) :: key
    real(sub2_dp), dimension(1:3), intent(out) :: x
    x(1) = (dble(sub2_key1tox(key)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
    x(2) = (dble(sub2_key1toy(key)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
    x(3) = (dble(sub2_key1toz(key)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
  end subroutine cellx

  !! equilibrium at a point: q = (rho, vx, vy, vz, P)
  subroutine equil(xp, q)
    real(sub2_dp), dimension(1:3), intent(in) :: xp
    real(sub2_dp), dimension(1:5), intent(out) :: q
    real(sub2_dp) :: r, rc, ha, ht, rhoa, pa, rhot, pt
    r  = sqrt(sum(xp**2))
    rc = max(sqrt(xp(1)**2 + xp(2)**2), 1.0D-3*sub2_info%dx)
    ha = -phis(r) + (t7_beta - 1.0D0)*GM/rb
    rhoa = t7_rhob*(max(ha, 0.0D0)/hb)**(1.0D0/(gam - 1.0D0))
    rhoa = max(rhoa, 1.0D-3*t7_rhob)
    pa   = rhoa*max(ha, 0.0D0)*(gam - 1.0D0)/gam
    pa   = max(pa, 1.0D-3*t7_rhob*hb*(gam - 1.0D0)/gam)
    q = 0.0D0
    q(1) = rhoa;  q(5) = pa
    if(trim(t7_case) == 'torus') then
       ht = ct - phis(r) + aq*rc**(2.0D0*qr - 2.0D0)/(2.0D0*qr - 2.0D0)
       if(ht > 0.0D0) then
          rhot = (ht*(gam - 1.0D0)/(gam*kt))**(1.0D0/(gam - 1.0D0))
          pt   = kt*rhot**gam
          if(pt > pa) then
             q(1) = rhot;  q(5) = pt
             q(2) = -xp(2)/rc*sqrt(aq)*rc**(qr - 1.0D0)
             q(3) =  xp(1)/rc*sqrt(aq)*rc**(qr - 1.0D0)
          end if
       end if
    end if
  end subroutine equil

  !! primitive variables of a key
  subroutine prim(key, rho, v, p)
    integer, intent(in) :: key
    real(sub2_dp), intent(out) :: rho, p
    real(sub2_dp), dimension(1:3), intent(out) :: v
    associate(h => sub2_array(1)%hydro)
    rho = h(key,1)
    v   = h(key,2:4)/rho
    p   = (gam - 1.0D0)*(h(key,5) - 0.5D0*rho*sum(v**2))
    end associate
  end subroutine prim

  !! dg = (M, K, U, Ws, Wg, Lz, Mach_max, Mach_rms, rho_max, Rmean, sigma_R)
  subroutine diag(dg)
    real(sub2_dp), dimension(1:16), intent(out) :: dg
    real(sub2_dp) :: dv, rr, pp, ps, mach, rc, m2, mr, mr2
    real(sub2_dp), dimension(1:3) :: v
    dg = 0.0D0
    dv = dx**3
    m2 = 0.0D0; mr = 0.0D0; mr2 = 0.0D0
    do k=1, nn
       do j=1, nn
          do i=1, nn
             key = sub2_keynto1(i, j, k)
             call cellx(key, x)
             call prim(key, rr, v, pp)
             ps = sinkphi(key)
             mach = sqrt(sum(v**2))/sqrt(gam*max(pp, tiny(1.0D0))/rr)
             rc = sqrt(x(1)**2 + x(2)**2)
             dg(1) = dg(1) + rr*dv
             dg(2) = dg(2) + 0.5D0*rr*sum(v**2)*dv
             dg(3) = dg(3) + pp/(gam - 1.0D0)*dv
             dg(4) = dg(4) + rr*ps*dv
             dg(5) = dg(5) + 0.5D0*rr*(sub2_array(1)%phi(key) - ps)*dv
             dg(6) = dg(6) + rr*(x(1)*v(2) - x(2)*v(1))*dv
             dg(7) = max(dg(7), mach)
             m2    = m2 + rr*mach**2*dv
             dg(9) = max(dg(9), rr)
             mr    = mr + rr*rc*dv
             mr2   = mr2 + rr*rc**2*dv
          end do
       end do
    end do
    dg(8)  = sqrt(m2/dg(1))
    dg(10) = mr/dg(1)
    dg(11) = sqrt(max(mr2/dg(1) - dg(10)**2, 0.0D0))
  end subroutine diag

  !! spherical bins (7 quantities) and cylindrical bins (4 quantities) of width dx
  subroutine write_prof()
    real(sub2_dp), dimension(:,:), allocatable :: pb, cb
    real(sub2_dp) :: dv, rr, pp, rad, rc
    real(sub2_dp), dimension(1:3) :: v, er
    integer :: nb, ib, ic
    nb = int(sqrt(3.0D0)*0.5D0*dble(nn)) + 2
    allocate(pb(1:nb, 1:7), cb(1:nb, 1:4))
    pb = 0.0D0; cb = 0.0D0
    dv = dx**3
    do ib=1, nb
       pb(ib,1) = (dble(ib) - 0.5D0)*dx
       cb(ib,1) = (dble(ib) - 0.5D0)*dx
    end do
    do k=1, nn
       do j=1, nn
          do i=1, nn
             key = sub2_keynto1(i, j, k)
             call cellx(key, x)
             call prim(key, rr, v, pp)
             rad = sqrt(sum(x**2))
             er  = x/rad
             ib  = min(int(rad/dx) + 1, nb)
             pb(ib,2) = pb(ib,2) + dv
             pb(ib,3) = pb(ib,3) + rr*dv
             pb(ib,4) = pb(ib,4) + pp*dv
             pb(ib,5) = pb(ib,5) + rr*sum(v*er)*dv
             pb(ib,6) = pb(ib,6) + rr*sum(v*er)**2*dv
             pb(ib,7) = pb(ib,7) + rr*(sum(v**2) - sum(v*er)**2)*dv
             rc = sqrt(x(1)**2 + x(2)**2)
             ic = min(int(rc/dx) + 1, nb)
             cb(ic,2) = cb(ic,2) + rr*dv
             cb(ic,3) = cb(ic,3) + rr*(x(1)*v(2) - x(2)*v(1))*dv
             cb(ic,4) = cb(ic,4) + rr*(x(1)*v(1) + x(2)*v(2))/rc*dv
          end do
       end do
    end do
    write(ilp) t/tunit, int(nb, 4), pb, cb
    deallocate(pb, cb)
  end subroutine write_prof

  !! planes z = dx/2 (rho, P, vx, vy) and y = dx/2 (rho, P, vx, vz)
  subroutine write_slice()
    real(4), dimension(:,:,:), allocatable :: sl
    real(sub2_dp) :: rr, pp
    real(sub2_dp), dimension(1:3) :: v
    allocate(sl(1:nn, 1:nn, 1:8))
    do j=1, nn
       do i=1, nn
          key = sub2_keynto1(i, j, nn/2 + 1)
          call prim(key, rr, v, pp)
          sl(i,j,1:4) = real((/rr, pp, v(1), v(2)/), 4)
          key = sub2_keynto1(i, nn/2 + 1, j)
          call prim(key, rr, v, pp)
          sl(i,j,5:8) = real((/rr, pp, v(1), v(3)/), 4)
       end do
    end do
    write(ils) t/tunit, sl
    deallocate(sl)
  end subroutine write_slice

end program t7_run
