!!-----
!! TEST ONLY (test8_turb): decaying turbulence in a periodic grid (hydro only, no gravity)
!!
!!   Initial state: rho = 1, P = 1/gamma (c_s = 1), velocity = sum of Fourier modes with
!!   t8_kmin <= |k| <= t8_kmax (k in units of 2 pi/L), random complex amplitudes (Gaussian,
!!   seed t8_seed, own xorshift generator -> reproducible on every compiler), projected
!!   with the weight t8_zeta (Federrath et al. 2008):
!!       a = zeta a_sol + (1 - zeta) a_comp,  a_comp = k (k.a)/k^2,  a_sol = a - a_comp,
!!   then the mean removed and scaled to the rms Mach number t8_mach.
!!   Time unit t_c = L/v_rms(0).
!!
!!   Time loop: the hydro part of the sub-step of sub2_fine_compute,
!!       sub2_courant -> sub2_boundary (periodic) -> sub2_hydro
!!   (no gravity: the sink is massless and no Poisson solve is done), or with
!!   t8_gravity sub2_fine_compute itself (self-gravity, kdk, periodic Poisson; G = 1;
!!   rho = t8_rho0). The energies of the history then leave out W.
!!
!!   Outputs in t8_outdir:
!!     <tag>.hist   per output: t/t_c, M, px, py, pz, Ekin, Eint, Etot, v_rms (mass weighted),
!!                  sigma_s (volume std of ln rho), rho_min, rho_max, sub-steps, wall
!!     <tag>.slice  header (int32 N; L, t_c, gamma, mach), per output t/t_c and rho of the
!!                  plane z = dx/2 (real32 N x N)
!!     <tag>_dNN.bin 3D dump at t = NN t8_tend/t8_ndump: header (int32 N; t/t_c, L, gamma),
!!                  rho, vx, vy, vz (real32, x fastest)
!!
!!   Usage: ./t8_run_omp [namelist]   (turb.nml)
!!-----
program t8_run
  use sub2_commons
  use t8_commons
#ifndef WITHOUTMPI
  use amr_commons, only: myid, ncpu
  use mpi_mod
#endif
!$ use omp_lib, only: omp_get_max_threads
  implicit none

  integer :: nn, nthr, iout, idump, i, j, k, key, m, nmode, kx, ky, kz, km, nsub, nsubtot, ilh, ils
  integer(kind=8) :: c0, c1, crate, ct0, rng
  real(sub2_dp) :: t, tt, dt, dtc, L, dx, gam, pi, tc, vrms, s2, twall, kk, tdump, e0
  real(sub2_dp), dimension(1:3) :: vmean
  real(sub2_dp), dimension(1:16) :: dg
  real(sub2_dp), dimension(:,:), allocatable :: kv
  complex(sub2_dp), dimension(:,:), allocatable :: amp, ex, ey, ez
  real(sub2_dp), dimension(:,:), allocatable :: vel
  complex(sub2_dp) :: e3
  complex(sub2_dp), dimension(1:3) :: a3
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

  call t8_init()
  call sub2_init()
  call sub2_coarse()

#ifndef WITHOUTMPI
  if(ncpu > 1) then
     if(myid == 1) write(*,*) 'TEST8: run with one MPI rank'
     call sub2_cleanstop()
  end if
#endif
  if(sub2_info%indend /= 1) then
     write(*,*) 'TEST8: expected one grid on rank 1, indend =', sub2_info%indend
     call sub2_cleanstop()
  end if
  if(t8_gravity .neqv. sub2_gravity) then
     write(*,*) 'TEST8: t8_gravity and sub2_gravity must agree'
     call sub2_cleanstop()
  end if
  if(sub2_bc_mode /= sub2_bc_periodic .or. sub2_ndim /= 3) then
     write(*,*) "TEST8: needs sub2_debug_bc='periodic' and sub2_ndim = 3"
     call sub2_cleanstop()
  end if

  nn  = sub2_nn
  L   = sub2_info%boxlen
  dx  = sub2_info%dx
  gam = sub2_ramparam%gamma
  pi  = acos(-1.0D0)
  nthr = 1
!$ nthr = omp_get_max_threads()

  !!----- Modes: integer k with kmin <= |k| <= kmax, one of each pair +-k
  km = ceiling(t8_kmax)
  allocate(kv(1:3, 1:(2*km+1)**3), amp(1:3, 1:(2*km+1)**3))
  rng = int(t8_seed, 8)*2654435761_8 + 88172645463325252_8
  nmode = 0
  do kz=0, km
     do ky=-km, km
        do kx=-km, km
           if(kz == 0 .and. (ky < 0 .or. (ky == 0 .and. kx <= 0))) cycle
           kk = sqrt(dble(kx*kx + ky*ky + kz*kz))
           if(kk < t8_kmin - 1.0D-12 .or. kk > t8_kmax + 1.0D-12) cycle
           nmode = nmode + 1
           kv(:,nmode) = (/dble(kx), dble(ky), dble(kz)/)
           do m=1, 3
              a3(m) = cmplx(gauss(), gauss(), kind=sub2_dp)
           end do
           !! projection: compressive part k (k.a)/k^2
           e3 = sum(kv(:,nmode)*a3)/kk**2
           amp(:,nmode) = t8_zeta*(a3 - kv(:,nmode)*e3) + (1.0D0 - t8_zeta)*kv(:,nmode)*e3
        end do
     end do
  end do
  if(nmode == 0) then
     write(*,*) 'TEST8: no Fourier mode in [t8_kmin, t8_kmax]'
     call sub2_cleanstop()
  end if

  !!----- Velocity field on the interior cells: v = sum_k Re[a_k exp(i 2 pi k.x/L)]
  allocate(ex(-km:km, 1:nn), ey(-km:km, 1:nn), ez(-km:km, 1:nn))
  do i=1, nn
     do m=-km, km
        ex(m,i) = exp(cmplx(0.0D0, 2.0D0*pi*dble(m)*(dble(i) - 0.5D0)/dble(nn), kind=sub2_dp))
     end do
  end do
  ey = ex;  ez = ex
  allocate(vel(1:3, 1:sub2_info%ntot))
  vel = 0.0D0
  !$omp parallel do private(i,j,k,key,m,e3) schedule(static)
  do k=1, nn
     do j=1, nn
        do i=1, nn
           key = sub2_keynto1(i, j, k)
           do m=1, nmode
              e3 = ex(nint(kv(1,m)),i)*ey(nint(kv(2,m)),j)*ez(nint(kv(3,m)),k)
              vel(:,key) = vel(:,key) + real(amp(:,m)*e3, kind=sub2_dp)
           end do
        end do
     end do
  end do
  !$omp end parallel do
  vmean = 0.0D0;  s2 = 0.0D0
  do k=1, nn
     do j=1, nn
        do i=1, nn
           key = sub2_keynto1(i, j, k)
           vmean = vmean + vel(:,key)
        end do
     end do
  end do
  vmean = vmean/dble(nn)**3
  do k=1, nn
     do j=1, nn
        do i=1, nn
           key = sub2_keynto1(i, j, k)
           vel(:,key) = vel(:,key) - vmean
           s2 = s2 + sum(vel(:,key)**2)
        end do
     end do
  end do
  vrms = sqrt(s2/dble(nn)**3)
  associate(h => sub2_array(1)%hydro)
  h(:,1) = t8_rho0
  h(:,2:4) = 0.0D0
  h(:,5) = t8_rho0/(gam*(gam - 1.0D0))
  do k=1, nn
     do j=1, nn
        do i=1, nn
           key = sub2_keynto1(i, j, k)
           h(key,2:4) = t8_rho0*vel(:,key)*t8_mach/vrms
           h(key,5)   = h(key,5) + 0.5D0*sum(h(key,2:4)**2)/t8_rho0
        end do
     end do
  end do
  end associate
  deallocate(vel, ex, ey, ez)
  sub2_array(1)%phi = 0.0D0
  tc = L/t8_mach

  !!----- Outputs
  write(cn, '(i0)') nn
  write(tag, '(a,a,a,a,a,a,i0)') trim(t8_tag), '_N', trim(cn), '_', trim(sub2_riemann), '_sl', sub2_slope_type
  call execute_command_line('mkdir -p '//trim(t8_outdir))
  open(newunit=ilh, file=trim(t8_outdir)//trim(tag)//'.hist', status='replace', action='write')
  write(ilh,'(a)') '# t/tc M px py pz Ekin Eint Etot vrms sigma_s rho_min rho_max nsub wall[s]'
  write(ilh,'(a,i6,a,3es14.6)') '# modes =', nmode, '   L, tc, gamma =', L, tc, gam
  open(newunit=ils, file=trim(t8_outdir)//trim(tag)//'.slice', access='stream', status='replace', action='write')
  write(ils) int(nn, 4), L, tc, gam, t8_mach

  t = 0.0D0
  call diag(dg)
  e0 = dg(7)
  write(ilh,'(f12.6,11es22.14,i9,f10.3)') 0.0D0, dg(1:11), 0, 0.0D0
  call write_slice()
  idump = 0
  if(t8_ndump > 0) call write_dump(0)

  call system_clock(c0, crate)
  nsubtot = 0
  dt = 0.0D0; dtc = 0.0D0
  do iout=1, t8_nout
     tt = t8_tend*tc*dble(iout)/dble(t8_nout)
     nsub = 0
     call system_clock(ct0)
     if(t8_gravity) then
        !! gravity: the sub-step loop of a run (kdk with the periodic Poisson solver)
        call sub2_lg_reset(sub2_lgstep)
        call sub2_fine_compute(1, tt - t)
        t = tt
        nsub = nint(sub2_lgstep(sub2_lg_nsub))
     else
     !$omp parallel default(shared)
     do while(t < tt)
        call sub2_courant(1, dtc)
        !$omp single
        if(.not. (dtc > 0.0D0)) then
           write(*,*) 'TEST8: non-positive or NaN time step at t =', t
           call sub2_cleanstop()
        end if
        dt = min(dtc, tt - t)
        !$omp end single
        call sub2_boundary(1)
        call sub2_hydro(1, dt)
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
     end if
     call system_clock(c1)
     nsubtot = nsubtot + nsub
     call diag(dg)
     write(ilh,'(f12.6,11es22.14,i9,f10.3)') t/tc, dg(1:11), nsub, dble(c1 - ct0)/dble(crate)
     flush(ilh)
     call write_slice()
     if(t8_ndump > 0) then
        tdump = t8_tend*tc*dble(idump + 1)/dble(t8_ndump)
        if(t >= tdump*(1.0D0 - 1.0D-12)) then
           idump = idump + 1
           call write_dump(idump)
        end if
     end if
     if(mod(iout, max(t8_nout/8, 1)) == 0) write(*,'(a,f8.3,a,es11.3,a,es11.3,a,f7.3,a,f7.3)') ' TEST8: t/tc =', t/tc, &
          & '   Ekin =', dg(5), '   dEtot/Etot =', (dg(7) - e0)/e0, '   Mach_rms =', dg(8), '   sigma_s =', dg(9)
  end do
  call system_clock(c1)
  twall = dble(c1 - c0)/dble(crate)
  close(ilh); close(ils)
  write(*,'(a,a,a,i3,a,i6,a,i4,a,i9,a,f10.2,a)') ' TEST8: ', trim(tag), '  threads=', nthr, '  N=', nn, &
       & '  modes=', nmode, '  sub-steps=', nsubtot, '  wall=', twall, ' s'
  write(*,*) 'TEST8: results in ', trim(t8_outdir)//trim(tag)

  call sub2_deinit()
#ifndef WITHOUTMPI
  call MPI_Finalize(ierr)
#endif

contains

  !! xorshift64* uniform in (0, 1), then Box-Muller
  real(sub2_dp) function urand()
    integer(kind=8) :: x
    x = rng
    x = ieor(x, ishft(x, -12))
    x = ieor(x, ishft(x, 25))
    x = ieor(x, ishft(x, -27))
    rng = x
    urand = (dble(ishft(x*2685821657736338717_8, -11)) + 0.5D0)/9007199254740992.0D0
  end function urand

  real(sub2_dp) function gauss()
    real(sub2_dp) :: u1, u2
    u1 = urand();  u2 = urand()
    gauss = sqrt(-2.0D0*log(u1))*cos(2.0D0*acos(-1.0D0)*u2)
  end function gauss

  !! dg = (M, px, py, pz, Ekin, Eint, Etot, Mach_rms, sigma_s, rho_min, rho_max)  (c_s0 = 1)
  subroutine diag(dg)
    real(sub2_dp), dimension(1:16), intent(out) :: dg
    real(sub2_dp) :: dv, rr, ek, ls, ls2
    integer :: ii, jj, kk2, kq
    dg = 0.0D0
    dv = dx**3
    ls = 0.0D0;  ls2 = 0.0D0
    dg(10) = huge(1.0D0)
    associate(h => sub2_array(1)%hydro)
    do kk2=1, nn
       do jj=1, nn
          do ii=1, nn
             kq = sub2_keynto1(ii, jj, kk2)
             rr = h(kq,1)
             ek = 0.5D0*sum(h(kq,2:4)**2)/rr
             dg(1)   = dg(1) + rr*dv
             dg(2:4) = dg(2:4) + h(kq,2:4)*dv
             dg(5)   = dg(5) + ek*dv
             dg(6)   = dg(6) + (h(kq,5) - ek)*dv
             dg(7)   = dg(7) + h(kq,5)*dv
             dg(8)   = dg(8) + 2.0D0*ek*dv
             ls      = ls + log(rr)
             ls2     = ls2 + log(rr)**2
             dg(10)  = min(dg(10), rr)
             dg(11)  = max(dg(11), rr)
          end do
       end do
    end do
    end associate
    dg(8) = sqrt(dg(8)/dg(1))
    ls = ls/dble(nn)**3;  ls2 = ls2/dble(nn)**3
    dg(9) = sqrt(max(ls2 - ls**2, 0.0D0))
  end subroutine diag

  subroutine write_slice()
    real(4), dimension(:,:), allocatable :: sl
    integer :: ii, jj
    allocate(sl(1:nn, 1:nn))
    do jj=1, nn
       do ii=1, nn
          sl(ii,jj) = real(sub2_array(1)%hydro(sub2_keynto1(ii, jj, nn/2 + 1), 1), 4)
       end do
    end do
    write(ils) t/tc, sl
    deallocate(sl)
  end subroutine write_slice

  subroutine write_dump(id)
    integer, intent(in) :: id
    real(4), dimension(:,:,:,:), allocatable :: d
    integer :: ii, jj, kk2, kq, ild
    character(len=8) :: cd
    allocate(d(1:nn, 1:nn, 1:nn, 1:4))
    do kk2=1, nn
       do jj=1, nn
          do ii=1, nn
             kq = sub2_keynto1(ii, jj, kk2)
             d(ii,jj,kk2,1)   = real(sub2_array(1)%hydro(kq,1), 4)
             d(ii,jj,kk2,2:4) = real(sub2_array(1)%hydro(kq,2:4)/sub2_array(1)%hydro(kq,1), 4)
          end do
       end do
    end do
    write(cd, '(i2.2)') id
    open(newunit=ild, file=trim(t8_outdir)//trim(tag)//'_d'//trim(cd)//'.bin', access='stream', status='replace', action='write')
    write(ild) int(nn, 4), t/tc, L, gam
    write(ild) d
    close(ild)
    deallocate(d)
  end subroutine write_dump

end program t8_run
