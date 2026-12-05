!!-----
!! TEST ONLY (test2_orbit): two self-gravitating particles on the SUB2 grid,
!! integrated with the SUB2 Poisson solver and compared with the Kepler orbit
!! (never ported).
!!
!!   t2o_init -> sub2_init -> sub2_coarse  (one sink at the box centre -> one grid)
!!   t2o_place: initial state from the namelist (t2_init = 'manual': t2_x1, t2_x2,
!!              t2_v1, t2_v2; 'kepler': apocentre of an orbit with t2_d, t2_e)
!!
!!   Every step (leapfrog, kick-drift-kick, dt = T/t2_nstep; T = orbital period,
!!   or the circular period at the initial separation for an unbound pair):
!!     v += g dt/2,  x += v dt,
!!     density = particle masses assigned to the grid (t2_assign),
!!     ghost phi:  'exact' -> analytic point-mass phi (sub2_debug_bc='livebc')
!!                 'bc'    -> SUB2 boundary of sub2_debug_bc ('isolated': multipoles)
!!     sub2_poisson(1) (warm start from the previous phi, one parallel region),
!!     g = -grad(phi) interpolated to the particles (same kernel),
!!     v += g dt/2
!!   The grid gas does not move (no sub2_fine, no hydro): only the potential
!!   of the deposited density is used.
!!
!!   Diagnostics (E with the point-mass potential -G m1 m2/r, J = total angular
!!   momentum vector about the grid centre, P = total momentum vector):
!!     dE   = (E - E0)/|E0|,  dL = |J - J0|/J_ref,  P = |P - P0|/p_ref
!!       J_ref = |J0| (mu r0 sqrt(GM/r0) if J0 = 0),  p_ref = mu sqrt(GM/r0)
!!     err  = |(x2 - x1) - (x2 - x1)_Kepler| / r_ref   (relative orbit; r_ref = a, or r0 if unbound)
!!     Fratio = grid force / analytic force between the particles at t = 0
!!
!!   Results in t2_outdir/<solver>_<ghost>_<assign>_N<nnnn>_<init>_e<e>_s<nstep>/
!!   (<init> = man | kep, e = eccentricity of the initial relative orbit):
!!     orbit.txt        one line every t2_nlog steps
!!     output_XXXXX/    SUB2 outputs (density + phi): step 0, every t2_nsnap
!!                      steps, and the last step
!!   and one line per run appended to t2_outdir/summary.txt.
!!
!!   One MPI rank only (the grid is on rank 1).
!!   Usage: ./t2o_orbit[_omp...] [namelist]   (e.g. mg_exact.nml)
!!-----
program t2o_orbit
  use sub2_commons
  use t2o_commons
  use amr_commons, only: myid, ncpu
#ifndef WITHOUTMPI
  use mpi_mod
#endif
!$ use omp_lib, only: omp_get_max_threads
  implicit none

  integer :: ilun, istep, nsteptot, nthr, isnap, nlast
  real(kind(1.0D0)), dimension(1:3,1:2) :: xsave, vsave
  integer(kind=8) :: c0, c1, crate, cs0, cs1
  real(sub2_dp) :: L, G, dt, t, mu, e0, lref, pref, ek, ep, rr, err, r0
  real(sub2_dp), dimension(1:3) :: jv, jv0, pv, pv0
  real(sub2_dp) :: de_max, dl_max, err_max, p_max, fratio, tsolve, twall
  real(sub2_dp), dimension(1:3) :: rrel, rkep, gdir
  character(len=256) :: rundir, fname
  character(len=16)  :: cn, ce, cs, ci
  logical :: ok, exists
#ifndef WITHOUTMPI
  integer :: ierr
#endif

#ifndef WITHOUTMPI
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, myid, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, ncpu, ierr)
  myid = myid + 1
#endif

  call t2o_init()
  call sub2_init()
  call sub2_coarse()

  if(ncpu /= 1) then
     if(myid == 1) write(*,*) 'TEST2: run with one MPI rank'
     call sub2_cleanstop()
  end if
  if(sub2_ndim /= 3) then
     if(myid == 1) write(*,*) 'TEST2: sub2_ndim must be 3'
     call sub2_cleanstop()
  end if
  if(trim(t2_ghost) == 'exact' .and. .not. sub2_bc_islive) then
     if(myid == 1) write(*,*) "TEST2: t2_ghost='exact' needs sub2_debug_bc='livebc'"
     call sub2_cleanstop()
  end if
  if(sub2_bc_mode == sub2_bc_periodic) then
     write(*,*) 'TEST2: periodic boundary is not an isolated two-body system'
     call sub2_cleanstop()
  end if
  if(sub2_info%indend /= 1) then
     write(*,*) 'TEST2: expected one grid, indend =', sub2_info%indend
     call sub2_cleanstop()
  end if

  nthr = 1
!$ nthr = omp_get_max_threads()
  call system_clock(c0, crate)

  L = sub2_info%boxlen
  G = sub2_ramparam%factG
  call t2o_place(L, G)
  dt       = t2_period/dble(t2_nstep)
  nsteptot = t2_norbit*t2_nstep
  mu       = t2_m1*t2_m2/(t2_m1 + t2_m2)

  write(cn, '(i4.4)') sub2_nn
  write(ce, '(f4.2)') min(t2_ecc, 9.99D0)
  write(cs, '(i0)')   t2_nstep
  ci = 'man'
  if(trim(t2_init) == 'kepler') ci = 'kep'
  rundir = trim(t2_outdir)//trim(sub2_poisson_type)//'_'//trim(t2_ghost)//'_'//trim(t2_assign)// &
         & '_N'//trim(cn)//'_'//trim(ci)//'_e'//trim(ce)//'_s'//trim(cs)//'/'
  call execute_command_line('mkdir -p '//trim(rundir))

  r0 = sqrt(sum(t2_r0**2))
  write(*,'(a,a,a,a,a,a,a,a,a,i5,a,i6)') ' TEST2: solver=', trim(sub2_poisson_type), &
       & '  ghost=', trim(t2_ghost), '  bc=', trim(sub2_debug_bc), '  assign=', trim(t2_assign), &
       & '  N=', sub2_nn, '  steps/T=', t2_nstep
  write(*,'(a,a,a,f8.4,a,f7.2,a,es11.4,a,es11.4,a,l2)') ' TEST2: init=', trim(t2_init), '  e=', t2_ecc, &
       & '  r0/dx=', r0/sub2_info%dx, '  a=', t2_sma, '  T=', t2_period, '  bound=', t2_alpha > 0.0D0
  write(*,'(a,es11.4,a)') ' TEST2: circular relative speed at r0 =', sqrt(t2_gm/r0), ' (code unit)'

  !!----- Initial state
  sub2_array(1)%hydro = 0.0D0
  sub2_array(1)%phi   = 0.0D0
  tsolve = 0.0D0
  call deposit_solve_force(ok)
  if(.not. ok) then
     write(*,*) 'TEST2: a particle is closer than t2_margin cells to the boundary at t = 0'
     call sub2_cleanstop()
  end if

  rrel = t2_xp(:,2) - t2_xp(:,1)
  rr   = sqrt(sum(rrel**2))
  gdir = t2_gp(:,2) - t2_gp(:,1)                        !! relative acceleration, analytic -G M r/r^3
  fratio = -sum(gdir*rrel)/rr/(t2_gm/rr**2)
  call energies(ek, ep, jv, pv)
  e0   = ek + ep
  jv0  = jv
  pv0  = pv
  pref = mu*sqrt(t2_gm/r0)
  lref = sqrt(sum(jv0**2))
  if(lref == 0.0D0) lref = pref*r0
  de_max = 0.0D0; dl_max = 0.0D0; err_max = 0.0D0; p_max = 0.0D0; err = 0.0D0
  write(*,'(a,f10.6)') ' TEST2: force ratio (grid/analytic) at t=0 =', fratio

  open(newunit=ilun, file=trim(rundir)//'orbit.txt', status='replace', action='write')
  write(ilun,'(a)') '# step t t/T x1 y1 z1 x2 y2 z2 vx1 vy1 vz1 vx2 vy2 vz2 r dE dL P err'
  t = 0.0D0
  call logline(0)
  isnap = 1
  call snapshot(isnap)

  !!----- Leapfrog (KDK)
  !! A particle closer than t2_margin cells to a face ends the run at the previous step
  !! (results and summary are still written).
  nlast = nsteptot
  do istep=1, nsteptot
     xsave = t2_xp
     vsave = t2_vp
     t2_vp = t2_vp + 0.5D0*dt*t2_gp
     t2_xp = t2_xp + dt*t2_vp
     call deposit_solve_force(ok)
     if(.not. ok) then
        nlast = istep - 1
        t2_xp = xsave
        t2_vp = vsave
        call t2o_deposit(ok)                    !! density of the last completed step
        write(*,'(a,i8,a,f10.4)') ' TEST2: a particle reached t2_margin: run ended at step', &
             & nlast, ',  t/T =', t/t2_period
        if(mod(nlast, t2_nlog) /= 0) call logline(nlast)
        exit
     end if
     t2_vp = t2_vp + 0.5D0*dt*t2_gp
     t = dble(istep)*dt

     call energies(ek, ep, jv, pv)
     call t2o_kepler(t, rkep)
     err    = sqrt(sum((t2_xp(:,2) - t2_xp(:,1) - rkep)**2))/t2_rref
     de_max = max(de_max, abs(ek + ep - e0)/abs(e0))
     dl_max = max(dl_max, sqrt(sum((jv - jv0)**2))/lref)
     err_max = max(err_max, err)
     p_max  = max(p_max, sqrt(sum((pv - pv0)**2))/pref)

     if(mod(istep, t2_nlog) == 0 .or. istep == nsteptot) call logline(istep)
     if(t2_nsnap > 0) then
        if(mod(istep, t2_nsnap) == 0 .and. istep /= nsteptot) then
           isnap = isnap + 1
           call snapshot(isnap)
        end if
     end if
     if(mod(istep, t2_nstep) == 0) write(*,'(a,i5,a,es11.3,a,es11.3,a,es11.3)') ' TEST2: orbit', istep/t2_nstep, &
          & '   dE =', (ek + ep - e0)/abs(e0), '   dL =', sqrt(sum((jv - jv0)**2))/lref, '   err =', err
  end do
  close(ilun)
  isnap = isnap + 1
  call snapshot(isnap)

  call system_clock(c1)
  twall = dble(c1 - c0)/dble(crate)

  write(*,'(a,4es12.4)') ' TEST2: max |dE|, |dL|, err, P =', de_max, dl_max, err_max, p_max
  write(*,'(a,f9.3,a,es12.4,a,f9.3,a,f9.3,a,i4)') ' TEST2: t_end/T =', t/t2_period, '   final err =', err, '   wall =', twall, &
       & ' s   Poisson =', tsolve, ' s   threads =', nthr

  fname = trim(t2_outdir)//'summary.txt'
  inquire(file=trim(fname), exist=exists)
  if(exists) then
     open(newunit=ilun, file=trim(fname), status='old', position='append', action='write')
  else
     open(newunit=ilun, file=trim(fname), status='new', action='write')
     write(ilun,'(a)') '# solver ghost bc assign init N nthreads r0/L r0/dx e m2/m1 steps/T norbit t_end/T '// &
          & 'Fratio dE_max dL_max err_max err_end P_max tol wall[s] poisson[s]'
  end if
  write(ilun,'(a5,1x,a6,1x,a9,1x,a4,1x,a3,i6,i4,f7.3,f8.2,f7.4,f7.3,i7,i5,f9.3,f10.6,6es12.4,2f10.3)') &
       & trim(sub2_poisson_type), trim(t2_ghost), trim(sub2_debug_bc), trim(t2_assign), trim(ci), sub2_nn, nthr, &
       & r0/L, r0/sub2_info%dx, t2_ecc, t2_m2/t2_m1, t2_nstep, t2_norbit, t/t2_period, fratio, de_max, dl_max, &
       & err_max, err, p_max, sub2_poisson_tol, twall, tsolve
  close(ilun)
  write(*,*) 'TEST2: results in ', trim(rundir)

  call sub2_deinit()
#ifndef WITHOUTMPI
  call MPI_Finalize(ierr)
#endif

contains

  !! density -> ghost phi -> Poisson -> particle accelerations
  !! okd = .false.: a particle kernel is outside the interior (nothing solved)
  subroutine deposit_solve_force(okd)
    logical, intent(out) :: okd
    call t2o_deposit(okd)
    if(.not. okd) return
    if(trim(t2_ghost) == 'exact') call t2o_ghost_exact()
    call system_clock(cs0)
    !$omp parallel default(shared)
    call sub2_poisson(1)
    !$omp end parallel
    call system_clock(cs1)
    tsolve = tsolve + dble(cs1 - cs0)/dble(crate)
    call t2o_force()
  end subroutine deposit_solve_force

  !! kinetic and point-mass potential energy, total angular momentum and
  !! momentum vectors (about the grid centre)
  subroutine energies(ekin, epot, jt, pt)
    real(sub2_dp), intent(out) :: ekin, epot
    real(sub2_dp), dimension(1:3), intent(out) :: jt, pt
    integer :: p
    real(sub2_dp), dimension(1:3) :: x, v
    ekin = 0.0D0; jt = 0.0D0; pt = 0.0D0
    do p=1, t2_np
       x = t2_xp(:,p);  v = t2_vp(:,p)
       ekin = ekin + 0.5D0*t2_mp(p)*sum(v**2)
       jt   = jt + t2_mp(p)*(/x(2)*v(3) - x(3)*v(2), x(3)*v(1) - x(1)*v(3), x(1)*v(2) - x(2)*v(1)/)
       pt   = pt + t2_mp(p)*v
    end do
    epot = -G*t2_mp(1)*t2_mp(2)/sqrt(sum((t2_xp(:,2) - t2_xp(:,1))**2))
  end subroutine energies

  subroutine logline(is)
    integer, intent(in) :: is
    real(sub2_dp), dimension(1:3) :: rk
    real(sub2_dp), dimension(1:3) :: jl, pl
    call energies(ek, ep, jl, pl)
    call t2o_kepler(t, rk)
    write(ilun,'(i8,es22.14,f12.6,12es22.14,5es14.6)') is, t, t/t2_period, t2_xp(:,1), t2_xp(:,2), &
         & t2_vp(:,1), t2_vp(:,2), sqrt(sum((t2_xp(:,2) - t2_xp(:,1))**2)), (ek + ep - e0)/abs(e0), &
         & sqrt(sum((jl - jv0)**2))/lref, sqrt(sum((pl - pv0)**2))/pref, &
         & sqrt(sum((t2_xp(:,2) - t2_xp(:,1) - rk)**2))/t2_rref
  end subroutine logline

  !! SUB2 output of the current density and potential
  subroutine snapshot(iout)
    integer, intent(in) :: iout
    character(len=5)   :: nchar
    character(len=256) :: filedir
    write(nchar, '(I5.5)') iout
    filedir = trim(rundir)//'output_'//nchar//'/'
    call execute_command_line('mkdir -p '//trim(filedir))
    call sub2_restart_write(trim(filedir), nchar)
  end subroutine snapshot

end program t2o_orbit
