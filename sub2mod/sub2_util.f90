subroutine sub2_log(message, rname)
  use sub2_commons
  implicit none
  character(LEN=*)::message
  character(LEN=*)::rname
  

  write(*,*) '!!----- SUBSUB log'
  write(*,*) '   in ', trim(rname)
  write(*,*) '      ', trim(message)
  write(*,*) '   myid = ', sub2_ramparam%myid
  write(*,*) '!!-----'
  flush(6)

end subroutine sub2_log

!! Entry k of id in the list ids(1:n) (sink ids), trying kguess first; 0: not in it.
!! The one id look-up of the plain id lists (hand-over, exchange, satellites, mergers,
!! RAMSES idsink); sub2_sink_index looks up sub2_sinkarray.
integer function sub2_find_id(id, ids, n, kguess)
    implicit none
    integer, intent(in) :: id, n, kguess
    integer, dimension(*), intent(in) :: ids
    integer :: k
    if(kguess >= 1 .and. kguess <= n) then
        if(ids(kguess) == id) then
            sub2_find_id = kguess
            return
        end if
    end if
    do k=1, n
        if(ids(k) == id) then
            sub2_find_id = k
            return
        end if
    end do
    sub2_find_id = 0
end function sub2_find_id

!! Radiative efficiency of a thin disc around a black hole of spin a (prograde a >= 0),
!! 1 - sqrt(1 - 2/(3 r_lso)), as RAMSES grow_bondi and growspin (eps_sink).
real(kind=8) function sub2_eps_spin(a)
    implicit none
    real(kind=8), intent(in) :: a
    real(kind=8) :: z1, z2, r_lso, third
    third = 1.0D0/3.0D0
    z1 = 1.0D0 + (1.0D0 - a**2)**third*((1.0D0 + a)**third + (1.0D0 - a)**third)
    z2 = sqrt(3.0D0*a**2 + z1**2)
    if(a >= 0.0D0) then
        r_lso = 3.0D0 + z2 - sqrt((3.0D0 - z1)*(3.0D0 + z1 + 2.0D0*z2))
    else
        r_lso = 3.0D0 + z2 + sqrt((3.0D0 - z1)*(3.0D0 + z1 + 2.0D0*z2))
    end if
    sub2_eps_spin = 1.0D0 - sqrt(1.0D0 - 2.0D0/(3.0D0*r_lso))
end function sub2_eps_spin

subroutine sub2_cleanstop()
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
    
#endif

    implicit none

#ifndef WITHOUTMPI
    integer::info
#endif
    
    
    write(*,*) '!!----- SUBSUB cleanstop'
    write(*,*) '   myid = ', sub2_ramparam%myid
    write(*,*) '!!-----'
    flush(6)                                   !! before MPI_Abort (redirected output)
    
    call sub2_deinit()

#ifndef WITHOUTMPI
    call MPI_Abort(MPI_COMM_WORLD, 1, info)
#else
    stop 1
#endif

end subroutine sub2_cleanstop!################################################################
!################################################################
!################################################################
!################################################################
!! int dV / |r - x| over the rectangular prism [lo, hi] (closed form, valid inside,
!! on and outside the prism): sum over the 8 corners of the antiderivative of 1/R.
!! Used by sub2_split_prism (massbc) and sub2_pg_selfexact (cube kernel).
real(kind=8) function sub2_prismint(lo, hi, r)
    implicit none
    real(kind=8), dimension(1:3), intent(in) :: lo, hi, r
    real(kind=8), dimension(1:2,1:3) :: e
    integer :: i, i2, i3
    e(1,:) = lo - r
    e(2,:) = hi - r
    sub2_prismint = 0.0D0
    do i3=1, 2
        do i2=1, 2
            do i=1, 2
                sub2_prismint = sub2_prismint + dble((2*i-3)*(2*i2-3)*(2*i3-3))*fcorner(e(i,1), e(i2,2), e(i3,3))
            end do
        end do
    end do

contains
    !! Antiderivative of 1/R in x, y, z
    real(kind=8) function fcorner(x1, y1, z1)
        real(kind=8), intent(in) :: x1, y1, z1
        real(kind=8) :: rr
        rr = sqrt(x1*x1 + y1*y1 + z1*z1)
        fcorner = 0.0D0
        if(rr == 0.0D0) return
        if(x1*y1 /= 0.0D0) fcorner = fcorner + x1*y1*lnp(z1, rr, x1*x1 + y1*y1)
        if(y1*z1 /= 0.0D0) fcorner = fcorner + y1*z1*lnp(x1, rr, y1*y1 + z1*z1)
        if(z1*x1 /= 0.0D0) fcorner = fcorner + z1*x1*lnp(y1, rr, z1*z1 + x1*x1)
        if(x1 /= 0.0D0) fcorner = fcorner - 0.5D0*x1*x1*atan(y1*z1/(x1*rr))
        if(y1 /= 0.0D0) fcorner = fcorner - 0.5D0*y1*y1*atan(z1*x1/(y1*rr))
        if(z1 /= 0.0D0) fcorner = fcorner - 0.5D0*z1*z1*atan(x1*y1/(z1*rr))
    end function fcorner

    !! log(t + R), without cancellation for t < 0 (s2 = R^2 - t^2 > 0 there)
    real(kind=8) function lnp(t, rr, s2)
        real(kind=8), intent(in) :: t, rr, s2
        if(t >= 0.0D0) then
            lnp = log(t + rr)
        else
            lnp = log(s2/(rr - t))
        end if
    end function lnp
end function sub2_prismint
!################################################################
!################################################################
!################################################################
!################################################################
!! Wall clock [s] (system_clock, 64-bit counter; also without OpenMP)
real(kind=8) function sub2_wtime()
    implicit none
    integer(kind=8) :: cnt, rate
    call system_clock(cnt, rate)
    sub2_wtime = dble(cnt)/dble(rate)
end function sub2_wtime
!################################################################
!################################################################
!################################################################
!################################################################
!! Run log accumulators (sub2_commons): reset, and add the counters of a step
!! (sums, except min and max of the sub-steps and the max of the Poisson iterations)
subroutine sub2_lg_reset(a)
    use sub2_commons
    implicit none
    real(sub2_dp), dimension(1:sub2_nlg), intent(out) :: a
    a = 0.0D0
    a(sub2_lg_nsubmin) = huge(1.0D0)
end subroutine sub2_lg_reset

subroutine sub2_lg_merge(acc, st)
    use sub2_commons
    implicit none
    real(sub2_dp), dimension(1:sub2_nlg), intent(inout) :: acc
    real(sub2_dp), dimension(1:sub2_nlg), intent(in)    :: st
    real(sub2_dp) :: smin, smax, pmax
    smin = min(acc(sub2_lg_nsubmin), st(sub2_lg_nsubmin))
    smax = max(acc(sub2_lg_nsubmax), st(sub2_lg_nsubmax))
    pmax = max(acc(sub2_lg_pimax),   st(sub2_lg_pimax))
    acc  = acc + st
    acc(sub2_lg_nsubmin) = smin
    acc(sub2_lg_nsubmax) = smax
    acc(sub2_lg_pimax)   = pmax
end subroutine sub2_lg_merge
!################################################################
!################################################################
!################################################################
!################################################################
!! Effective inverse distance of the host sink potential, phi_sink = -G M sub2_sinkrinv(r)
!!   sub2_sink_soft = 0 : 1/max(r, dx/2)                    (point mass)
!!   h = sub2_sink_soft dx > 0 : cubic spline kernel (Monaghan 1992; Springel et al. 2001),
!!     u = r/h,
!!     u < 1/2  : (14/5 - 16/3 u^2 + 48/5 u^4 - 32/5 u^5)/h
!!     u < 1    : (16/5 - 1/(15 u) - 32/3 u^2 + 16 u^3 - 48/5 u^4 + 32/15 u^5)/h
!!     u >= 1   : 1/r                                         (Newtonian beyond h)
!!   The force is continuous, finite at r = 0, and the potential is -2.8 G M/h there.
real(kind=8) function sub2_sinkrinv(r)
    use sub2_commons
    implicit none
    real(kind=8), intent(in) :: r
    real(kind=8) :: h, u
    if(sub2_sink_soft <= 0.0D0) then
        sub2_sinkrinv = 1.0D0/max(r, 0.5D0*sub2_info%dx)
        return
    end if
    h = sub2_sink_soft*sub2_info%dx
    u = r/h
    if(u < 0.5D0) then
        sub2_sinkrinv = (14.0D0/5.0D0 - 16.0D0/3.0D0*u**2 + 48.0D0/5.0D0*u**4 - 32.0D0/5.0D0*u**5)/h
    else if(u < 1.0D0) then
        sub2_sinkrinv = (16.0D0/5.0D0 - 1.0D0/(15.0D0*u) - 32.0D0/3.0D0*u**2 + 16.0D0*u**3 &
            & - 48.0D0/5.0D0*u**4 + 32.0D0/15.0D0*u**5)/h
    else
        sub2_sinkrinv = 1.0D0/r
    end if
end function sub2_sinkrinv
!################################################################
!################################################################
!################################################################
!################################################################
!! External analytic potential at x (code unit), the same for RAMSES (test9 patch,
!! force_fine with gravity_type < 0) and the grids (sub2_poisson, sub2_comm):
!!   itype = 3, Hernquist: par = (G M, a, x_c, y_c, z_c, r1, r2),
!!     phi_H = -G M/(r + a),  g = -dphi/dr = -G M/(r + a)^2   (g = 0 at r = 0)
!!     taper (0 < r1 < r2): the force falls linearly from its value at r1 to 0 at r2,
!!       phi = phi_H(r1) + phi_H'(r1) (r - r1) - phi_H'(r1) (r - r1)^2/(2 (r2 - r1)),
!!       r1 < r < r2; phi = phi(r2), g = 0 beyond (phi and g continuous), so that a
!!       periodic box larger than 2 r2 has no kink of the potential at its faces
!!     (r2 <= 0: no taper)
!!   r from the centre, nearest periodic image in a box of size boxlen.
!!   itype = 0: phi = 0, g = 0. Other types: phi = 0, g = 0 (sub2_init rejects them).
subroutine sub2_extpot(itype, par, boxlen, x, phiv, g)
    implicit none
    integer, intent(in) :: itype
    real(kind=8), dimension(1:10), intent(in) :: par
    real(kind=8), intent(in) :: boxlen
    real(kind=8), dimension(1:3), intent(in) :: x
    real(kind=8), intent(out) :: phiv
    real(kind=8), dimension(1:3), intent(out) :: g
    real(kind=8), dimension(1:3) :: dr
    real(kind=8) :: r, ra, r1, r2, w, d1, gr, s
    phiv = 0.0D0
    g    = 0.0D0
    select case(itype)
    case(3)
        dr = x - par(3:5)
        dr = dr - boxlen*anint(dr/boxlen)
        r  = sqrt(sum(dr**2))
        r1 = par(6)
        r2 = par(7)
        if(r2 > r1 .and. r1 > 0.0D0 .and. r > r1) then
            w  = r2 - r1
            d1 = par(1)/(r1 + par(2))**2                 !! phi_H'(r1)
            s  = min(r, r2) - r1
            phiv = -par(1)/(r1 + par(2)) + d1*s - d1*s**2/(2.0D0*w)
            gr = -d1*(1.0D0 - s/w)                       !! radial component of g
        else
            ra = r + par(2)
            phiv = -par(1)/ra
            gr = -par(1)/ra**2
        end if
        if(r > 0.0D0) g = gr*dr/r
    end select
end subroutine sub2_extpot
