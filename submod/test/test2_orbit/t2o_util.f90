!!-----
!! TEST ONLY (test2_orbit): particle <-> grid routines on the SUB2 grid layout
!! (compiled after the SUB2 core, used by t2o_orbit).
!!
!!   Cell centres: x_i = (i - 1/2) dx - L/2, i = 1..N (0, N+1: ghosts), so the
!!   continuous index of a position x is s = (x + L/2)/dx + 1/2.
!!   Kernels (per dimension, product in 3D), the same for mass assignment and
!!   force interpolation (no self-force on an unbounded grid):
!!     ngp : nearest cell
!!     cic : 2 cells,  w = 1 - |s - i|
!!     tsc : 3 cells,  w = 3/4 - f^2 (centre), (1/2 -+ f)^2/2 (neighbours), f = s - nint(s)
!!   The kernel cells must be interior: the force of a cell uses phi(i +- 1)
!!   (ghost phi = boundary value), exactly as sub2_kick.
!!-----
!################################################################
!################################################################
!################################################################
!################################################################
!! Kernel cells and weights of position x (relative to the grid centre)
!!   ik(1:nk, d), wk(1:nk, d) : indices and weights in dimension d
!!   ok = .false. if a kernel cell is outside the interior
subroutine t2o_kernel(x, ik, wk, nk, ok)
  use sub2_commons
  use t2o_commons, only: t2_amode, t2_ngp, t2_cic
  implicit none

  real(sub2_dp), dimension(1:3), intent(in) :: x
  integer, dimension(1:3,1:3), intent(out) :: ik
  real(sub2_dp), dimension(1:3,1:3), intent(out) :: wk
  integer, intent(out) :: nk
  logical, intent(out) :: ok

  integer :: d, i0
  real(sub2_dp) :: s, f

  ik = 1;  wk = 0.0D0
  do d=1, 3
     s = (x(d) + 0.5D0*sub2_info%boxlen)/sub2_info%dx + 0.5D0
     select case(t2_amode)
     case(t2_ngp)
        nk = 1
        ik(1,d) = nint(s);  wk(1,d) = 1.0D0
     case(t2_cic)
        nk = 2
        i0 = floor(s);  f = s - dble(i0)
        ik(1:2,d) = (/i0, i0+1/)
        wk(1:2,d) = (/1.0D0 - f, f/)
     case default
        nk = 3
        i0 = nint(s);  f = s - dble(i0)
        ik(1:3,d) = (/i0-1, i0, i0+1/)
        wk(1:3,d) = (/0.5D0*(0.5D0 - f)**2, 0.75D0 - f*f, 0.5D0*(0.5D0 + f)**2/)
     end select
  end do
  ok = all(ik(1:nk,:) >= 1) .and. all(ik(1:nk,:) <= sub2_nn)

end subroutine t2o_kernel
!################################################################
!################################################################
!################################################################
!################################################################
!! Density of the particles on sub2_array(1): hydro(:,1) = sum m w / dx^3,
!! other hydro variables 0, mass_tot = sum m.  ok = .false. if a particle
!! is closer than t2_margin cells to a grid face or its kernel is not interior.
subroutine t2o_deposit(ok)
  use sub2_commons
  use t2o_commons
  implicit none

  logical, intent(out) :: ok

  integer :: p, a, b, c, nk, key
  integer, dimension(1:3,1:3) :: ik
  real(sub2_dp), dimension(1:3,1:3) :: wk
  real(sub2_dp) :: vol
  logical :: okp

  vol = sub2_info%dx**3
  sub2_array(1)%hydro(:,1) = 0.0D0
  ok = .true.
  do p=1, t2_np
     call t2o_kernel(t2_xp(:,p), ik, wk, nk, okp)
     okp = okp .and. all(abs(t2_xp(:,p)) <= 0.5D0*sub2_info%boxlen - t2_margin*sub2_info%dx)
     if(.not. okp) then
        ok = .false.
        cycle
     end if
     do c=1, nk
        do b=1, nk
           do a=1, nk
              key = sub2_keynto1(ik(a,1), ik(b,2), ik(c,3))
              sub2_array(1)%hydro(key,1) = sub2_array(1)%hydro(key,1) &
                   & + t2_mp(p)*wk(a,1)*wk(b,2)*wk(c,3)/vol
           end do
        end do
     end do
  end do
  sub2_array(1)%mass_tot = sum(t2_mp)

end subroutine t2o_deposit
!################################################################
!################################################################
!################################################################
!################################################################
!! Acceleration of every particle, t2_gp: g = -grad(phi) by central difference
!! at the kernel cells (as sub2_kick), interpolated with the same kernel.
subroutine t2o_force()
  use sub2_commons
  use t2o_commons
  implicit none

  integer :: p, a, b, c, nk, key, d
  integer, dimension(1:3) :: str
  integer, dimension(1:3,1:3) :: ik
  real(sub2_dp), dimension(1:3,1:3) :: wk
  real(sub2_dp) :: w, fac
  logical :: okp

  str = (/1, sub2_mg(0)%sy, sub2_mg(0)%sz/)
  fac = 0.5D0/sub2_info%dx
  associate(phi => sub2_array(1)%phi)
  do p=1, t2_np
     t2_gp(:,p) = 0.0D0
     call t2o_kernel(t2_xp(:,p), ik, wk, nk, okp)    !! interior checked by t2o_deposit
     do c=1, nk
        do b=1, nk
           do a=1, nk
              key = sub2_keynto1(ik(a,1), ik(b,2), ik(c,3))
              w   = wk(a,1)*wk(b,2)*wk(c,3)
              do d=1, 3
                 t2_gp(d,p) = t2_gp(d,p) - w*fac*(phi(key+str(d)) - phi(key-str(d)))
              end do
           end do
        end do
     end do
  end do
  end associate

end subroutine t2o_force
!################################################################
!################################################################
!################################################################
!################################################################
!! Analytic potential of the point masses at the ghost centres
!!   phi = -G sum_p m_p / |x_ghost - x_p|
subroutine t2o_ghost_exact()
  use sub2_commons
  use t2o_commons
  implicit none

  integer :: n, key, p
  real(sub2_dp), dimension(1:3) :: xg
  real(sub2_dp) :: s

  do n=1, sub2_nghost
     key = sub2_ghostkey(n)
     xg  = (dble((/sub2_key1tox(key), sub2_key1toy(key), sub2_key1toz(key)/)) - 0.5D0)*sub2_info%dx &
         & - 0.5D0*sub2_info%boxlen
     s = 0.0D0
     do p=1, t2_np
        s = s + t2_mp(p)/sqrt(sum((xg - t2_xp(:,p))**2))
     end do
     sub2_array(1)%phi(key) = -sub2_ramparam%factG*s
  end do

end subroutine t2o_ghost_exact
!################################################################
!################################################################
!################################################################
!################################################################
!! Relative vector x2 - x1 of the two-body (Kepler) solution at time t, from
!! the initial relative state r0 = t2_r0, u0 = t2_u0 (any orbit: bound or
!! not, any plane). Universal variable chi with Stumpff functions C, S
!! (Curtis, Orbital Mechanics, Alg. 3.3), Lagrange coefficients f, g:
!!   sqrt(GM) t = r0.u0/sqrt(GM) chi^2 C + (1 - alpha r0) chi^3 S + r0 chi,  z = alpha chi^2
!!   x2 - x1 = f r0 + g u0,  f = 1 - chi^2 C/r0,  g = t - chi^3 S/sqrt(GM)
!! Bound orbits: t is first reduced modulo the period.
subroutine t2o_kepler(t, rrel)
  use t2o_commons
  implicit none

  real(t2_dp), intent(in) :: t
  real(t2_dp), dimension(1:3), intent(out) :: rrel

  integer :: it
  real(t2_dp) :: tt, sq, r0, vr, chi, z, c, s, fn, dfn, dchi, f, g

  tt = t
  if(t2_alpha > 0.0D0) tt = modulo(t, t2_period)
  sq = sqrt(t2_gm)
  r0 = sqrt(sum(t2_r0**2))
  vr = sum(t2_r0*t2_u0)/r0

  chi = sq*abs(t2_alpha)*tt
  if(t2_alpha <= 0.0D0) chi = sq*tt/r0
  do it=1, 100
     z = t2_alpha*chi*chi
     call stumpff(z, c, s)
     fn  = r0*vr/sq*chi*chi*c + (1.0D0 - t2_alpha*r0)*chi**3*s + r0*chi - sq*tt
     dfn = r0*vr/sq*chi*(1.0D0 - z*s) + (1.0D0 - t2_alpha*r0)*chi*chi*c + r0
     dchi = fn/dfn
     chi  = chi - dchi
     if(abs(dchi) <= 1.0D-14*max(abs(chi), 1.0D-300)) exit
  end do
  z = t2_alpha*chi*chi
  call stumpff(z, c, s)
  f = 1.0D0 - chi*chi*c/r0
  g = tt - chi**3*s/sq
  rrel = f*t2_r0 + g*t2_u0

contains
  subroutine stumpff(zz, cc, ss)
    real(t2_dp), intent(in) :: zz
    real(t2_dp), intent(out) :: cc, ss
    real(t2_dp) :: q
    if(abs(zz) < 1.0D-3) then
       cc = 1.0D0/2.0D0 - zz/24.0D0 + zz**2/720.0D0 - zz**3/40320.0D0
       ss = 1.0D0/6.0D0 - zz/120.0D0 + zz**2/5040.0D0 - zz**3/362880.0D0
    else if(zz > 0.0D0) then
       q = sqrt(zz)
       cc = (1.0D0 - cos(q))/zz
       ss = (q - sin(q))/q**3
    else
       q = sqrt(-zz)
       cc = (cosh(q) - 1.0D0)/(-zz)
       ss = (sinh(q) - q)/q**3
    end if
  end subroutine stumpff
end subroutine t2o_kepler
