!!-----
!! TEST ONLY (test6_collapse): adiabatic collapse of a self-gravitating gas sphere
!! (Evrard 1988) on one grid with the isolated boundary, advanced by
!! sub2_fine_compute itself (kick-drift-kick with the multigrid Poisson solver and
!! the multipole boundary), i.e. gravity and hydro as in a run.
!!
!!   Initial state (G = 1, M = t6_mass, R = t6_rsph L, gamma = t6_gamma):
!!     rho = M/(2 pi R^2 r)         (r < R; M(<r) = M r^2/R^2)
!!     rho = t6_floor rho(R)        (r > R, background)
!!     u   = t6_u0 G M/R            (specific internal energy, everywhere), v = 0
!!   cell averages from t6_nsamp^3 sub-samples (the cusp at r = 0).
!!   Time unit t_dyn = sqrt(R^3/(G M)); t6_nout calls of sub2_fine_compute up to t6_tend.
!!
!!   Diagnostics after every call (interior cells, dV = dx^3):
!!     M      = sum rho dV
!!     K      = sum rho v^2/2 dV,      U = sum P/(gamma-1) dV
!!     Wpot   = 1/2 sum rho phi dV     (phi of the last Poisson solve)
!!     Wvir   = sum rho x.g dV,  g = -grad phi (central difference, as sub2_kick)
!!     Pi     = 3 sum P dV
!!     S      = surface term of the box, sum over the boundary cells of
!!              [P (x.n) + rho (x.v)(v.n)] dA   (x.n = L/2)
!!     Gv     = sum rho x.v dV  (= 1/2 dI/dt)
!!   Virial theorem (box): dGv/dt = 2K + Pi + Wvir - S
!!   E = K + U + Wpot (conserved up to the outflow through the box faces)
!!
!!   Outputs in t6_outdir:
!!     <tag>.hist   one line per output (t, M, K, U, Wpot, Wvir, Pi, S, Gv, rho_max,
!!                  sub-steps, Poisson solves and iterations, wall time of the call)
!!     <tag>.prof   per output, spherical bins of width dx about the centre
!!                  (stream: t, nb, then r, vol, mass, sum P dV, sum rho v_r dV,
!!                  sum rho^2 dV, sum rho g_r dV, sum dP/dr dV, sum rho v_r^2 dV,
!!                  sum rho |v_t|^2 dV per bin; v_t = v - v_r e_r)
!!     <tag>.slice  per output, the plane z = dx/2: t, then rho, P, vx, vy (real32, N x N)
!!     summary.txt  one line per run
!!
!!   Usage: ./t6_run_omp [namelist]   (e.g. evrard.nml)
!!-----
program t6_run
  use sub2_commons
  use t6_commons
#ifndef WITHOUTMPI
  use amr_commons, only: myid, ncpu
  use mpi_mod
#endif
!$ use omp_lib, only: omp_get_max_threads
  implicit none

  integer :: key, nthr, iout, i, j, k, a, b, c, nb, ib, nn, ilh, ilp, ils, ilun
  integer(kind=8) :: c0, c1, crate, ct0
  integer :: nsubtot
  real(sub2_dp) :: t, tnext, L, dx, gam, pi, G, Rs, Ms, tdyn, rhoR, u0, rad0, rho, wsub
  real(sub2_dp) :: mass0, e0, twall
  real(sub2_dp), dimension(1:3) :: x, xs
  real(sub2_dp), dimension(1:16) :: dg
  character(len=8) :: cn
  character(len=256) :: tag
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

  call t6_init()
  call sub2_init()
  call sub2_coarse()

#ifndef WITHOUTMPI
  if(ncpu > 1) then
     if(myid == 1) write(*,*) 'TEST6: run with one MPI rank'
     call sub2_cleanstop()
  end if
#endif
  if(sub2_info%indend /= 1) then
     write(*,*) 'TEST6: expected one grid on rank 1, indend =', sub2_info%indend
     call sub2_cleanstop()
  end if
  if(sub2_bc_mode /= sub2_bc_isolated .or. sub2_ndim /= 3) then
     write(*,*) "TEST6: needs sub2_debug_bc='isolated' and sub2_ndim = 3"
     call sub2_cleanstop()
  end if

  nn   = sub2_nn
  L    = sub2_info%boxlen
  dx   = sub2_info%dx
  gam  = sub2_ramparam%gamma
  pi   = acos(-1.0D0)
  G    = sub2_ramparam%factG
  Rs    = t6_rsph*L
  Ms    = t6_mass
  tdyn = sqrt(Rs**3/(G*Ms))
  rhoR = Ms/(2.0D0*pi*Rs**3)
  u0   = t6_u0*G*Ms/Rs

  nthr = 1
!$ nthr = omp_get_max_threads()

  !!----- Initial state (ghosts included; the boundary overwrites them)
  associate(h => sub2_array(1)%hydro)
  do key=1, sub2_info%ntot
     call cellx(key, x)
     rho = 0.0D0
     do c=1, t6_nsamp
        do b=1, t6_nsamp
           do a=1, t6_nsamp
              xs = x + dx*((/dble(a), dble(b), dble(c)/) - 0.5D0)/dble(t6_nsamp) - 0.5D0*dx
              rad0 = sqrt(sum(xs**2))
              if(rad0 < Rs) then
                 rho = rho + Ms/(2.0D0*pi*Rs**2*rad0)
              else
                 rho = rho + t6_floor*rhoR
              end if
           end do
        end do
     end do
     rho = rho/dble(t6_nsamp)**3
     h(key,1)   = rho
     h(key,2:4) = 0.0D0
     h(key,5)   = rho*u0
  end do
  end associate
  sub2_array(1)%phi = 0.0D0

  !! Potential of the initial state (diagnostics at t = 0 and warm start)
  call sub2_poisson(1)

  !!----- Outputs
  write(cn, '(i0)') nn
  write(tag, '(a,a,a,a,a,a,i0)') trim(t6_tag), '_N', trim(cn), '_', trim(sub2_riemann), '_sl', sub2_slope_type
  call execute_command_line('mkdir -p '//trim(t6_outdir))
  open(newunit=ilh, file=trim(t6_outdir)//trim(tag)//'.hist', status='replace', action='write')
  write(ilh,'(a)') '# t/tdyn M K U Wpot Wvir Pi S Gv rho_max nsub psolve piter wall[s]'
  write(ilh,'(a,6es16.8)') '# units: G M R tdyn rho(R) u0 =', G, Ms, Rs, tdyn, rhoR, u0
  open(newunit=ilp, file=trim(t6_outdir)//trim(tag)//'.prof', access='stream', status='replace', action='write')
  open(newunit=ils, file=trim(t6_outdir)//trim(tag)//'.slice', access='stream', status='replace', action='write')
  write(ils) int(nn, 4), L, dx, Rs, tdyn, Ms, gam

  t = 0.0D0
  call diag(dg)
  mass0 = dg(1);  e0 = dg(2) + dg(3) + dg(4)
  write(ilh,'(f12.6,9es20.12,3i9,f10.3)') 0.0D0, dg(1:9), 0, 0, 0, 0.0D0
  call write_prof()
  call write_slice()

  call system_clock(c0, crate)
  nsubtot = 0
  do iout=1, t6_nout
     tnext = t6_tend*tdyn*dble(iout)/dble(t6_nout)
     call sub2_lg_reset(sub2_lgstep)
     call system_clock(ct0)
     call sub2_fine_compute(1, tnext - t)
     call system_clock(c1)
     t = tnext
     wsub = sub2_lgstep(sub2_lg_nsub)
     nsubtot = nsubtot + nint(wsub)
     call diag(dg)
     write(ilh,'(f12.6,9es20.12,3i9,f10.3)') t/tdyn, dg(1:9), nint(wsub), sub2_pois_ncall, sub2_pois_itot, &
          & dble(c1 - ct0)/dble(crate)
     flush(ilh)
     call write_prof()
     call write_slice()
     if(mod(iout, max(t6_nout/10, 1)) == 0) write(*,'(a,f8.4,a,i7,a,es12.4,a,es12.4)') ' TEST6: t/tdyn =', t/tdyn, &
          & '   nsub =', nint(wsub), '   dE/|E0| =', (dg(2)+dg(3)+dg(4) - e0)/abs(e0), '   dM/M =', (dg(1)-mass0)/mass0
  end do
  call system_clock(c1)
  twall = dble(c1 - c0)/dble(crate)
  close(ilh); close(ilp); close(ils)

  write(*,'(a,a,a,i3,a,i6,a,i9,a,f10.2,a)') ' TEST6: ', trim(tag), '  threads=', nthr, '  N=', nn, &
       & '  sub-steps=', nsubtot, '  wall=', twall, ' s'
  fname_block: block
    character(len=256) :: fname
    fname = trim(t6_outdir)//'summary.txt'
    inquire(file=trim(fname), exist=exists)
    if(exists) then
       open(newunit=ilun, file=trim(fname), status='old', position='append', action='write')
    else
       open(newunit=ilun, file=trim(fname), status='new', action='write')
       write(ilun,'(a)') '# tag N riemann slope nthreads nsub t/tdyn dM/M dE/|E0| wall[s]'
    end if
    write(ilun,'(a,i6,1x,a5,i3,i4,i9,f9.4,2es12.4,f10.2)') trim(t6_tag), nn, trim(sub2_riemann), sub2_slope_type, &
         & nthr, nsubtot, t/tdyn, (dg(1)-mass0)/mass0, (dg(2)+dg(3)+dg(4)-e0)/abs(e0), twall
    close(ilun)
  end block fname_block
  write(*,*) 'TEST6: results in ', trim(t6_outdir)//trim(tag)

  call sub2_deinit()
#ifndef WITHOUTMPI
  call MPI_Finalize(ierr)
#endif

contains

  !! cell centre relative to the grid centre
  subroutine cellx(key, x)
    integer, intent(in) :: key
    real(sub2_dp), dimension(1:3), intent(out) :: x
    x(1) = (dble(sub2_key1tox(key)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
    x(2) = (dble(sub2_key1toy(key)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
    x(3) = (dble(sub2_key1toz(key)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
  end subroutine cellx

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

  !! g = -grad phi and grad P (central differences) at an interior key
  subroutine grads(key, g, gp)
    integer, intent(in) :: key
    real(sub2_dp), dimension(1:3), intent(out) :: g, gp
    integer :: d, st
    real(sub2_dp) :: r1, p1, r2, p2
    real(sub2_dp), dimension(1:3) :: v1
    do d=1, 3
       st = merge(1, merge(sub2_mg(0)%sy, sub2_mg(0)%sz, d == 2), d == 1)
       g(d) = -(sub2_array(1)%phi(key+st) - sub2_array(1)%phi(key-st))/(2.0D0*dx)
       call prim(key+st, r1, v1, p1)
       call prim(key-st, r2, v1, p2)
       gp(d) = (p1 - p2)/(2.0D0*dx)
    end do
  end subroutine grads

  !! dg = (M, K, U, Wpot, Wvir, Pi, S, Gv, rho_max)
  subroutine diag(dg)
    real(sub2_dp), dimension(1:16), intent(out) :: dg
    real(sub2_dp) :: dv, rr, pp, da, half
    real(sub2_dp), dimension(1:3) :: v, g, gp
    integer :: d
    integer, dimension(1:3) :: idx
    dg = 0.0D0
    dv = dx**3
    da = dx**2
    half = 0.5D0*L
    do k=1, nn
       do j=1, nn
          do i=1, nn
             key = sub2_keynto1(i, j, k)
             call cellx(key, x)
             call prim(key, rr, v, pp)
             call grads(key, g, gp)
             dg(1) = dg(1) + rr*dv
             dg(2) = dg(2) + 0.5D0*rr*sum(v**2)*dv
             dg(3) = dg(3) + pp/(gam - 1.0D0)*dv
             dg(4) = dg(4) + 0.5D0*rr*sub2_array(1)%phi(key)*dv
             dg(5) = dg(5) + rr*sum(x*g)*dv
             dg(6) = dg(6) + 3.0D0*pp*dv
             dg(8) = dg(8) + rr*sum(x*v)*dv
             dg(9) = max(dg(9), rr)
             !! surface term: faces of the box (x.n = L/2 at the face)
             idx = (/i, j, k/)
             do d=1, 3
                if(idx(d) == 1)  dg(7) = dg(7) + (pp*half + rr*sum(x*v)*(-v(d)))*da
                if(idx(d) == nn) dg(7) = dg(7) + (pp*half + rr*sum(x*v)*v(d))*da
             end do
          end do
       end do
    end do
  end subroutine diag

  !! spherical bins of width dx: r, vol, mass, sum P dV, sum rho v_r dV, sum rho^2 dV,
  !! sum rho g_r dV, sum dP/dr dV, sum rho v_r^2 dV, sum rho |v_t|^2 dV
  subroutine write_prof()
    real(sub2_dp), dimension(:,:), allocatable :: pb
    real(sub2_dp) :: dv, rr, pp, rad
    real(sub2_dp), dimension(1:3) :: v, g, gp, er
    nb = int(sqrt(3.0D0)*0.5D0*dble(nn)) + 2
    allocate(pb(1:nb, 1:10))
    pb = 0.0D0
    dv = dx**3
    do ib=1, nb
       pb(ib,1) = (dble(ib) - 0.5D0)*dx
    end do
    do k=1, nn
       do j=1, nn
          do i=1, nn
             key = sub2_keynto1(i, j, k)
             call cellx(key, x)
             rad = sqrt(sum(x**2))
             er  = x/rad
             ib  = min(int(rad/dx) + 1, nb)
             call prim(key, rr, v, pp)
             call grads(key, g, gp)
             pb(ib,2) = pb(ib,2) + dv
             pb(ib,3) = pb(ib,3) + rr*dv
             pb(ib,4) = pb(ib,4) + pp*dv
             pb(ib,5) = pb(ib,5) + rr*sum(v*er)*dv
             pb(ib,6) = pb(ib,6) + rr**2*dv
             pb(ib,7) = pb(ib,7) + rr*sum(g*er)*dv
             pb(ib,8) = pb(ib,8) + sum(gp*er)*dv
             pb(ib,9) = pb(ib,9) + rr*sum(v*er)**2*dv
             pb(ib,10) = pb(ib,10) + rr*(sum(v**2) - sum(v*er)**2)*dv
          end do
       end do
    end do
    write(ilp) t/tdyn, int(nb, 4), pb
    deallocate(pb)
  end subroutine write_prof

  !! plane z = dx/2 (k = N/2 + 1): rho, P, vx, vy
  subroutine write_slice()
    real(4), dimension(:,:,:), allocatable :: sl
    real(sub2_dp) :: rr, pp
    real(sub2_dp), dimension(1:3) :: v
    allocate(sl(1:nn, 1:nn, 1:4))
    k = nn/2 + 1
    do j=1, nn
       do i=1, nn
          key = sub2_keynto1(i, j, k)
          call prim(key, rr, v, pp)
          sl(i,j,:) = real((/rr, pp, v(1), v(2)/), 4)
       end do
    end do
    write(ils) t/tdyn, sl
    deallocate(sl)
  end subroutine write_slice

end program t6_run
