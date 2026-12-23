!!-----
!! TEST ONLY (test9_ramses): RAMSES initial condition of a decaying turbulent box,
!! the same field as test8_turb (t8_run.f90):
!!   rho = rho0, P = rho0 cs^2/gamma (sound speed cs, default 1), velocity = sum of the Fourier modes with
!!   kmin <= |k| <= kmax (units 2 pi/boxlen), Gaussian amplitudes from the same
!!   xorshift64* generator and seed, projection zeta (1 solenoidal, 0 compressive),
!!   scaled to the rms Mach number mach (v_rms = mach cs). The rms of the mode sum is exact on any grid
!!   with more than 2 kmax cells per dimension: v_rms^2 = sum_modes |a|^2/2.
!!   Parameters: &T9_PARAMS t9_mach, t9_kmin, t9_kmax, t9_zeta, t9_seed, t9_rho0, t9_cs in the
!!   RAMSES namelist file (defaults 2, 1, 2, 1, 12345, 1, 1). Passive scalars from
!!   region_condinit. rho0 << 1 makes the self-gravity of RAMSES negligible (G rho0 L^2/c_s^2
!!   = rho0 in code units), as needed when the sinks of RAMSES-yOMP require poisson.
!!   t9_hyd = .true. with RAMSES gravity_type < 0 (external analytic potential, sub2_extpot):
!!   isothermal hydrostatic gas in that potential, rho = rho0 exp(-gamma (phi_ext - phi_c)/cs^2),
!!   phi_c at the centre of the potential, the same cs everywhere (default .false.).
!!   t9_omega, t9_rrot, t9_rotax(1:3), t9_rotc(1:3): rotation Omega x (x - c) with
!!   Omega(r) = t9_omega exp(-r^2/2 t9_rrot^2) about the axis t9_rotax through t9_rotc (code
!!   units; default off); used by the jsink / spin alignment test.
!!   t9_vbulk(1:3): uniform bulk velocity added to the gas (code units, default 0); used by the
!!   Galilean-invariance test (gas moving past a sink at rest vs. a sink moving through gas at rest).
!!-----
subroutine condinit(x,u,dx,nn)
  use amr_parameters
  use amr_commons, only: namelist_file
  use hydro_parameters
  use poisson_parameters, only: gravity_type, gravity_params
  use t9_shu, only: t9s_on, t9_shu_init, t9_shu_cell     ! TEST ONLY: truncated Shu sphere (t9_shu.f90)
  implicit none
  integer ::nn                            ! Number of cells
  real(dp)::dx                            ! Cell size
  real(dp),dimension(1:nvector,1:nvar)::u ! Conservative variables
  real(dp),dimension(1:nvector,1:ndim)::x ! Cell center position.
  integer::ivar, i, m, kx, ky, kz, km, ilun, ierr
  real(dp),dimension(1:nvector,1:nvar),save::q   ! Primitive variables
  real(dp),save::t9_mach=2.0d0, t9_kmin=1.0d0, t9_kmax=2.0d0, t9_zeta=1.0d0, t9_rho0=1.0d0, t9_cs=1.0d0
  integer,save::t9_seed=12345
  logical,save::t9_hyd=.false.
  real(dp),dimension(1:3),save::t9_vbulk=0.0d0
  real(dp),save::t9_omega=0.0d0, t9_rrot=1.0d0
  real(dp),dimension(1:3),save::t9_rotax=(/0.0d0,0.0d0,1.0d0/), t9_rotc=(/0.5d0,0.5d0,0.5d0/)
  namelist/t9_params/t9_mach, t9_kmin, t9_kmax, t9_zeta, t9_seed, t9_rho0, t9_cs, t9_hyd, t9_vbulk, &
       & t9_omega, t9_rrot, t9_rotax, t9_rotc
  real(dp),dimension(1:3)::rv, ax
  real(dp)::pe, pc, fr
  real(dp),dimension(1:3)::ge, xx
  real(dp),dimension(1:10)::par
  integer,save::nmode=0
  logical,save::first=.true.
  real(dp),dimension(:,:),allocatable,save::kv
  complex(dp),dimension(:,:),allocatable,save::amp
  real(dp),save::vnorm
  integer(kind=8)::rng
  complex(dp),dimension(1:3)::a3
  complex(dp)::e3
  real(dp)::kk, th, pi

  pi = acos(-1.0d0)
  if(first)then
     first = .false.
     open(newunit=ilun, file=trim(namelist_file), status='old', action='read', iostat=ierr)
     if(ierr==0)then
        read(ilun, nml=t9_params, iostat=ierr)
        close(ilun)
     end if
     km = ceiling(t9_kmax)
     allocate(kv(1:3,1:(2*km+1)**3), amp(1:3,1:(2*km+1)**3))
     rng = int(t9_seed,8)*2654435761_8 + 88172645463325252_8
     do kz=0,km
        do ky=-km,km
           do kx=-km,km
              if(kz==0 .and. (ky<0 .or. (ky==0 .and. kx<=0))) cycle
              kk = sqrt(dble(kx*kx+ky*ky+kz*kz))
              if(kk < t9_kmin-1.0d-12 .or. kk > t9_kmax+1.0d-12) cycle
              nmode = nmode + 1
              kv(:,nmode) = (/dble(kx), dble(ky), dble(kz)/)
              do m=1,3
                 a3(m) = cmplx(gauss(), gauss(), kind=dp)
              end do
              e3 = sum(kv(:,nmode)*a3)/kk**2
              amp(:,nmode) = t9_zeta*(a3 - kv(:,nmode)*e3) + (1.0d0 - t9_zeta)*kv(:,nmode)*e3
           end do
        end do
     end do
     vnorm = t9_mach*t9_cs/sqrt(0.5d0*sum(abs(amp(:,1:nmode))**2))
  end if

  !! Truncated collapsing SIS (&T9_SHU_PARAMS t9s_on): ambient + sphere excess in the host cell
  call t9_shu_init()
  if(t9s_on)then
     do i=1,nn
        xx = 0.0d0
        xx(1:ndim) = x(i,1:ndim)
        call t9_shu_cell(xx, dx, u(i,1:5))
     end do
     if(nvar > 5) u(1:nn,6:nvar) = 0.0d0
     return
  end if

  call region_condinit(x,q,dx,nn)
  par=0.0d0
  par(1:min(10,size(gravity_params)))=gravity_params(1:min(10,size(gravity_params)))
  pc=0.0d0
  if(t9_hyd .and. gravity_type<0)call sub2_extpot(-gravity_type,par,boxlen,par(3:5),pc,ge)
  do i=1,nn
     fr = 1.0d0
     if(t9_hyd .and. gravity_type<0)then
        xx = 0.0d0
        xx(1:ndim) = x(i,1:ndim)
        call sub2_extpot(-gravity_type,par,boxlen,xx,pe,ge)
        fr = exp(-gamma*(pe - pc)/t9_cs**2)
     end if
     q(i,1) = t9_rho0*fr
     q(i,ndim+2) = t9_rho0*fr*t9_cs**2/gamma
     q(i,2:ndim+1) = t9_vbulk(1:ndim)
     if(t9_omega /= 0.0d0 .and. ndim == 3)then     ! rotation Omega(r) = t9_omega exp(-r^2/2 t9_rrot^2)
        ax = t9_rotax/sqrt(sum(t9_rotax**2))
        rv = x(i,1:3) - t9_rotc
        rv = rv - boxlen*anint(rv/boxlen)
        q(i,2) = q(i,2) + t9_omega*exp(-0.5d0*sum(rv**2)/t9_rrot**2)*(ax(2)*rv(3) - ax(3)*rv(2))
        q(i,3) = q(i,3) + t9_omega*exp(-0.5d0*sum(rv**2)/t9_rrot**2)*(ax(3)*rv(1) - ax(1)*rv(3))
        q(i,4) = q(i,4) + t9_omega*exp(-0.5d0*sum(rv**2)/t9_rrot**2)*(ax(1)*rv(2) - ax(2)*rv(1))
     end if
     do m=1,nmode
        th = 2.0d0*pi*sum(kv(1:ndim,m)*x(i,1:ndim))/boxlen
        e3 = cmplx(cos(th), sin(th), kind=dp)
        q(i,2:ndim+1) = q(i,2:ndim+1) + real(amp(1:ndim,m)*e3, kind=dp)*vnorm
     end do
  end do

  u(1:nn,1)=q(1:nn,1)
  u(1:nn,2)=q(1:nn,1)*q(1:nn,2)
#if NDIM>1
  u(1:nn,3)=q(1:nn,1)*q(1:nn,3)
#endif
#if NDIM>2
  u(1:nn,4)=q(1:nn,1)*q(1:nn,4)
#endif
  u(1:nn,ndim+2)=0.0d0
  u(1:nn,ndim+2)=u(1:nn,ndim+2)+0.5*q(1:nn,1)*q(1:nn,2)**2
#if NDIM>1
  u(1:nn,ndim+2)=u(1:nn,ndim+2)+0.5*q(1:nn,1)*q(1:nn,3)**2
#endif
#if NDIM>2
  u(1:nn,ndim+2)=u(1:nn,ndim+2)+0.5*q(1:nn,1)*q(1:nn,4)**2
#endif
  u(1:nn,ndim+2)=u(1:nn,ndim+2)+q(1:nn,ndim+2)/(gamma-1.0d0)
#if NVAR>NDIM+2+NENER
  do ivar=ndim+3+nener,nvar
     u(1:nn,ivar)=q(1:nn,1)*q(1:nn,ivar)
  end do
#endif

contains
  real(dp) function urand()
    integer(kind=8)::xs
    xs = rng
    xs = ieor(xs, ishft(xs, -12))
    xs = ieor(xs, ishft(xs, 25))
    xs = ieor(xs, ishft(xs, -27))
    rng = xs
    urand = (dble(ishft(xs*2685821657736338717_8, -11)) + 0.5d0)/9007199254740992.0d0
  end function urand
  real(dp) function gauss()
    real(dp)::u1, u2
    u1 = urand(); u2 = urand()
    gauss = sqrt(-2.0d0*log(u1))*cos(2.0d0*acos(-1.0d0)*u2)
  end function gauss
end subroutine condinit
