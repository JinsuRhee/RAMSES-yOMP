!################################################################
!! SUB2 dynamical friction from collisionless matter (sub2_df; see sub2_parameters.f90).
!!   sub2_df_accel : friction acceleration of one sink (host or nbody satellite)
!!   sub2_df_hosts : velocity change of every host over the last fine step -> sub2_dfdv,
!!                   applied to vsink and its cloud by sub2_sink_update
!! The particle profiles are measured by sub2_df_measure (sub2_comm.f90, every coarse
!! step). Satellites get their friction in sub2_nbody_step.
!################################################################
!################################################################
!! Friction acceleration of a sink of mass m at x with velocity v (code units), over a
!! step dt (implicit: a = -k v_rel/(1 + k dt) per background, so that the relative
!! velocity is not reversed). ih: sink index of the host (satellite, lsat) or of the
!! sink itself (host).
subroutine sub2_df_accel(m, x, v, ih, lsat, dt, a)
    use sub2_commons
    implicit none
    real(sub2_dp), intent(in) :: m, dt
    real(sub2_dp), dimension(1:3), intent(in) :: x, v
    integer, intent(in) :: ih
    logical, intent(in) :: lsat
    real(sub2_dp), dimension(1:3), intent(out) :: a

    real(sub2_dp) :: bl, gc, dxmin, rsh, rc, rho, sig2, bmax, xx, gmh, menc, mh, w, slope
    real(sub2_dp), dimension(1:3) :: d, vbg, ac
    real(sub2_dp), dimension(1:6) :: p1, p2
    real(sub2_dp) :: r1, r2, gam, mm, ra, rb
    integer :: j1, j2, ja, jb, j

    a = 0.0D0
    if(sub2_df_mode == 0 .or. m <= 0.0D0) return
    bl    = sub2_ramparam%boxlen
    gc    = sub2_ramparam%factG
    !! finest RAMSES cell = SUB2 box (comoving code length, like the positions; the sink
    !! dx_min of RAMSES, scale 0.5**(lmax - nlevelsheld)/aexp, is larger by 2**nlevelsheld/aexp
    !! in cosmo runs and is not the PM resolution)
    dxmin = sub2_info%boxlen
    mh    = sub2_sinkarray(ih)%sink_mass
    rsh   = 0.0D0
    if(lsat) then
        d   = x - sub2_sinkarray(ih)%sink_pos
        d   = d - bl*nint(d/bl)
        rsh = max(sqrt(sum(d**2)), tiny(1.0D0))
    end if

    !!----- analytic background: the Hernquist potential (ext_type 3), v_bg = 0
    if(sub2_df_ana) then
        gmh = sub2_ramparam%ext_par(1)
        ra  = sub2_ramparam%ext_par(2)
        d   = x - sub2_ramparam%ext_par(3:5)
        d   = d - bl*nint(d/bl)
        rc  = max(sqrt(sum(d**2)), 1.0D-6*ra)
        xx  = rc/ra
        rho = (gmh/gc)*ra/(2.0D0*acos(-1.0D0)*rc*(rc + ra)**3)
        if(xx < 100.0D0) then
            sig2 = gmh/(12.0D0*ra)*(12.0D0*xx*(1.0D0 + xx)**3*log((1.0D0 + xx)/xx) &
                & - xx/(1.0D0 + xx)*(25.0D0 + 52.0D0*xx + 42.0D0*xx**2 + 12.0D0*xx**3))
        else
            sig2 = gmh/(5.0D0*rc)
        end if
        sig2  = max(sig2, 0.0D0)
        slope = 1.0D0 + 3.0D0*xx/(1.0D0 + xx)                  !! -dln rho/dln r
        vbg   = 0.0D0
        if(lsat) then
            !! stars bound to the host near it: its Kepler term and its velocity
            menc = (gmh/gc)*(rsh/ra)**2/(1.0D0 + rsh/ra)**2
            sig2 = sig2 + gc*mh/(2.5D0*rsh)
            w    = mh/(mh + menc)
            vbg  = w*sub2_sinkarray(ih)%sink_vel
            bmax = rsh
        else
            bmax = rc
        end if
        if(sub2_df_mode == 2) bmax = min(bmax, rc/slope)
        call chandra(rho, sig2, vbg, bmax, ac)
        a = a + ac
    end if

    !!----- particle background: profile around the host
    if(sub2_df_par .and. allocated(sub2_dfp)) then
        if(sub2_dfpid(ih) /= sub2_sinkarray(ih)%sink_id .or. sub2_dfpid(ih) == 0) return
        j1 = 0
        do j=1, sub2_dfnb
            if(sub2_dfp(j,1,ih) >= dble(sub2_df_nmin)) then
                j1 = j
                exit
            end if
        end do
        if(j1 == 0) return
        p1 = sub2_dfp(j1,:,ih)
        r1 = sub2_dfr(j1)
        if(.not. lsat) then
            !! host: means within r1
            rho = p1(2)/(4.0D0/3.0D0*acos(-1.0D0)*r1**3)
            call moments(p1, vbg, sig2)
            bmax = min(r1, dxmin)
        else if(rsh <= r1) then
            !! inside r1: power law from M(<r1) and M(<r2), N(<r2) >= 4 nmin
            j2 = sub2_dfnb
            do j=j1+1, sub2_dfnb
                if(sub2_dfp(j,1,ih) >= 4.0D0*dble(sub2_df_nmin)) then
                    j2 = j
                    exit
                end if
            end do
            gam = 0.0D0
            p2  = sub2_dfp(j2,:,ih)
            r2  = sub2_dfr(j2)
            if(j2 > j1 .and. p2(2) > p1(2)) gam = min(max(3.0D0 - log(p2(2)/p1(2))/log(r2/r1), 0.0D0), 2.5D0)
            rho = (3.0D0 - gam)*p1(2)/(4.0D0*acos(-1.0D0)*r1**3)*(rsh/r1)**(-gam)
            call moments(p1, vbg, sig2)
            sig2  = sig2 + gc*mh/(2.5D0*rsh)
            slope = max(gam, 0.05D0)
            bmax  = rsh
            if(sub2_df_mode == 2) bmax = min(bmax, rsh/slope)
            bmax  = min(bmax, dxmin)
        else
            if(rsh > sub2_dfr(sub2_dfnb)) return
            jb = j1
            do while(sub2_dfr(jb) < rsh .and. jb < sub2_dfnb)
                jb = jb + 1
            end do
            ja = jb - 1
            do while(ja > 0 .and. sub2_dfp(jb,1,ih) - sub2_dfp(ja,1,ih) < dble(sub2_df_nmin))
                ja = ja - 1
            end do
            do while(jb < sub2_dfnb .and. sub2_dfp(jb,1,ih) - sub2_dfp(ja,1,ih) < dble(sub2_df_nmin))
                jb = jb + 1
            end do
            ra = sub2_dfr(ja);  rb = sub2_dfr(jb)
            mm = sub2_dfp(jb,2,ih) - sub2_dfp(ja,2,ih)
            rho = mm/(4.0D0/3.0D0*acos(-1.0D0)*(rb**3 - ra**3))
            slope = 0.05D0
            if(ja > 0 .and. sub2_dfp(ja,2,ih) > 0.0D0) &
                & slope = max(3.0D0 - log(sub2_dfp(jb,2,ih)/sub2_dfp(ja,2,ih))/log(rb/ra), 0.05D0)
            p2 = sub2_dfp(jb,:,ih)
            call moments(p2, vbg, sig2)
            bmax = rsh
            if(sub2_df_mode == 2) bmax = min(bmax, rsh/slope)
            bmax = min(bmax, dxmin)
        end if
        call chandra(rho, sig2, vbg, bmax, ac)
        a = a + ac
    end if

contains
    !! mean velocity and 1D dispersion of cumulative moments q (number, mass, mv, mv^2)
    subroutine moments(q, vm, s2)
        real(sub2_dp), dimension(1:6), intent(in) :: q
        real(sub2_dp), dimension(1:3), intent(out) :: vm
        real(sub2_dp), intent(out) :: s2
        vm = 0.0D0;  s2 = 0.0D0
        if(q(2) <= 0.0D0) return
        vm = q(3:5)/q(2)
        s2 = max((q(6)/q(2) - sum(vm**2))/3.0D0, 0.0D0)
    end subroutine moments

    !! Chandrasekhar acceleration (implicit over dt) for background rho, sigma^2, v_bg
    subroutine chandra(rh, s2, vb, bx, acc)
        real(sub2_dp), intent(in) :: rh, s2, bx
        real(sub2_dp), dimension(1:3), intent(in) :: vb
        real(sub2_dp), dimension(1:3), intent(out) :: acc
        real(sub2_dp), dimension(1:3) :: vr
        real(sub2_dp) :: vv, sg, bmin, lnl, xq, fv3, k
        acc = 0.0D0
        if(rh <= 0.0D0 .or. bx <= 0.0D0) return
        vr = v - vb
        vv = sqrt(sum(vr**2))
        sg = sqrt(max(s2, tiny(1.0D0)))
        bmin = max(gc*m/max(vv**2, s2, tiny(1.0D0)), 2.0D0*gc*m/sub2_ramparam%clight**2)
        if(sub2_df_lnlam > 0.0D0) then
            lnl = sub2_df_lnlam
        else
            lnl = max(log(bx/bmin), 0.0D0)
        end if
        if(lnl <= 0.0D0 .or. vv <= 0.0D0) return
        xq = vv/(sqrt(2.0D0)*sg)
        if(xq < 1.0D-3) then
            fv3 = 4.0D0/(3.0D0*sqrt(acos(-1.0D0)))/(sqrt(2.0D0)*sg)**3       !! F(X)/v^3, small X
        else
            fv3 = (erf(xq) - 2.0D0*xq/sqrt(acos(-1.0D0))*exp(-xq*xq))/vv**3
        end if
        k   = 4.0D0*acos(-1.0D0)*gc*gc*m*rh*lnl*fv3
        acc = -k*vr/(1.0D0 + k*dt)
    end subroutine chandra
end subroutine sub2_df_accel
!################################################################
!################################################################
!################################################################
!################################################################
!! Friction on every host (sink that is not an nbody satellite nor absorbed) over the
!! last fine step (sub2_dtlast): sub2_dfdv(:,i) (every rank, the same numbers; applied
!! by sub2_sink_update to vsink and the cloud).
subroutine sub2_df_hosts()
    use sub2_commons
    implicit none
    integer :: i
    real(sub2_dp), dimension(1:3) :: a

    sub2_dfdv = 0.0D0
    if(sub2_df_mode == 0) return
    if(sub2_dtlast <= 0.0D0) return
    do i=1, sub2_ramparam%nsink
        if(any(sub2_satid(1:sub2_nsat) == sub2_sinkarray(i)%sink_id)) cycle
        if(any(sub2_mrgid(1:sub2_nmrg) == sub2_sinkarray(i)%sink_id)) cycle
        call sub2_df_accel(sub2_sinkarray(i)%sink_mass, sub2_sinkarray(i)%sink_pos, sub2_sinkarray(i)%sink_vel, &
            & i, .false., sub2_dtlast, a)
        sub2_dfdv(:,i) = a*sub2_dtlast
    end do
end subroutine sub2_df_hosts
