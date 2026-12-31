!!-----
!! SUB2 hydrodynamics: unsplit MUSCL-Hancock scheme (second order), as the RAMSES
!! 'muscl' scheme (hydro/umuscl.f90), on the interior cells of one grid.
!!
!!   Conservative variables (hydro): rho, rho v(1:d), E   (sink rest frame, d = sub2_ndim)
!!   Primitive variables (q)       : rho, v(1:d), P,      P = (gamma - 1)(E - rho v^2/2)
!!
!!   One step dt:
!!     1. q of every cell (ghosts included), with the RAMSES floors smallr and
!!        smallp = smallc^2/gamma (as sub2_courant and RAMSES ctoprim)
!!     2. limited slopes dq (per cell width) in every direction (sub2_slope_type:
!!        0 none, 1 minmod, 2 monotonized central); in the ghost cells:
!!          periodic : the slope of the wrapped interior cell
!!          live     : gslope, from the RAMSES cells (sub2_set_ghost_live)
!!          isolated : the slope of the nearest interior cell along the boundary,
!!                     0 across it (zero gradient)
!!     3. predictor (Hancock): q at t + dt/2 from the primitive equations,
!!          qh = q - dt/(2 dx) sum_d A_d(q) dq_d
!!        (no gravity here: the gravity kicks of sub2_fine_compute bracket the step)
!!     4. per direction: face states qh +- dq_d/2 of the two cells, Riemann solver
!!        (sub2_riemann: llf, hll, hllc) -> flux F at every face of the interior cells
!!     5. U <- U - dt/dx [F(i+1/2) - F(i-1/2)] for every direction (all fluxes from
!!        the predicted state: unsplit)
!!     6. floors: rho >= smallr, internal energy >= rho smallp/(gamma - 1).
!!        A cell whose density falls below smallr is set to rho = smallr and keeps
!!        its momentum, but each velocity component is capped at |v_d^n| + 2 c^n/
!!        (gamma - 1), the largest speed of a gas expanding into vacuum (without the
!!        cap v = m/smallr is unbounded and the CFL time step can collapse).
!!     Pressure fix (sub2_pfix_eta > 0, as RAMSES pressure_fix): the internal energy
!!        is also advanced non-conservatively,
!!          e* = e^n - dt/dx sum_d [Fe]_d - dt P^(n+1/2) sum_d [u]_d / dx,
!!        Fe = mass flux x specific internal energy of the upwind face state, u =
!!        normal velocity at the face (HLLC: contact speed or the upwind state;
!!        LLF, HLL: mean of the two states). Where E - rho v^2/2 < sub2_pfix_eta E
!!        (internal energy lost in the round-off of a kinetic-dominated flow), it is
!!        replaced by e* and E is changed (not conservative; not in bflux).
!!   sub2_grav_econs: the face mass fluxes are kept per direction in sub2_hfm for the
!!   energy-conserving gravity source (sub2_grav_ecorr).
!!   Live modes: the mass, momentum and energy through the boundary faces are added
!!   to bflux of the ghost (outflow > 0), for the feedback to RAMSES.
!!
!!   Speed: every loop runs over contiguous keys (x fastest) with one variable at a
!!   time and, except in HLLC, no branches (branch-free limiters; LLF and HLL as
!!   weighted sums, below), so that the compiler vectorises it. The fluxes are
!!   computed per row of faces along x (thread-private row buffers): face states,
!!   solver, store in f. The predictor is one pass over the keys, written out for
!!   d = 3. HLLC keeps its branches (a branch-free version does not vectorise with
!!   gfortran and was slower).
!!   Cost (Apple M3, gfortran 13 -O3, 3D, HLLC): ~90 ns per cell and step on one
!!   core (previous per-face version ~170 ns), the same for N = 32 (in cache) and
!!   64: compute bound, not memory bound.
!!   LLF and HLL are written as F = a F_L + b F_R + c (U_R - U_L) with per-face
!!   weights; HLLC computes mass, normal momentum and energy fluxes from the star
!!   states, and the tangential momentum flux as F_mass times the upwind tangential
!!   velocity (exact for HLLC).
!!
!!   OpenMP: called inside the sub-cycle parallel region (orphaned !$omp do, the
!!   work arrays of sub2_commons are shared; loops over the same key range with
!!   schedule(static) give every thread the same keys, hence nowait between them);
!!   also works serially.
!!-----
subroutine sub2_godunov(sind, dt)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind
    real(sub2_dp), intent(in) :: dt

    integer :: nv, nd, ie, ntot, key, i, j, k, d, dd, m, n, iv, kr0, s, nn, nrow, ig
    integer, dimension(1:3) :: str, lo, hi, idx
    real(sub2_dp) :: gam, gm1, smallr, smallp, dx, c, area, dtdx, efloor, ekin, eint, vesc, vmax
    logical :: lflux, lpfix, lecons, lsync
    integer :: ip, mp, e1, e2, a1, a2, l, ii(1:3), q1, q2, c1, c2   !! active mode: plane accumulation
    real(sub2_dp) :: w1, w2, ww1, ww2, wd, wwd, xf
    integer :: ic0, cd
    real(sub2_dp) :: fl1, fr1, dl, dr, facl, facr
    !! row buffers (thread-private: locals of a routine called in the parallel region)
    real(sub2_dp), dimension(1:sub2_nn+1, 1:5) :: ql, qr, fr
    real(sub2_dp), dimension(1:sub2_nn+1) :: rl, rr, vl, vr, pl, pr, el, er, cl, cr, &
        & wa, wb, wc, wl, sa, sb, ss

    if(dt <= 0.0D0) return

    nv     = sub2_nhydro
    nd     = sub2_ndim
    ie     = nd + 2
    ntot   = sub2_info%ntot
    nn     = sub2_nn
    gam    = sub2_ramparam%gamma
    gm1    = gam - 1.0D0
    smallr = sub2_ramparam%smallr
    smallp = sub2_ramparam%smallp
    dx     = sub2_info%dx
    str    = (/1, sub2_mg(0)%sy, sub2_mg(0)%sz/)
    c      = 0.5D0*dt/dx
    dtdx   = dt/dx
    area   = dx**(nd - 1)
    lflux  = allocated(sub2_array(sind)%bflux)
    lsync  = allocated(sub2_array(sind)%bstate)
    lpfix  = sub2_pfix_eta > 0.0D0
    lecons = sub2_grav_econs

    associate(h => sub2_array(sind)%hydro, q => sub2_hq, qh => sub2_hqh, dq => sub2_hdq, f => sub2_hf)

    !!----- 1. Primitive variables (all cells; same key range below -> nowait)
    !$omp do schedule(static)
    do key=1, ntot
        q(key,1) = max(h(key,1), smallr)
        q(key,ie) = h(key,ie)
    end do
    !$omp end do nowait
    do d=1, nd
        !$omp do schedule(static)
        do key=1, ntot
            q(key,1+d)  = h(key,1+d)/q(key,1)
            q(key,ie)   = q(key,ie) - 0.5D0*q(key,1)*q(key,1+d)**2
        end do
        !$omp end do nowait
    end do
    !$omp do schedule(static)
    do key=1, ntot
        q(key,ie) = max(gm1*q(key,ie), q(key,1)*smallp)
    end do
    !$omp end do

    !!----- 2. Slopes: every key with both neighbours in the array (the values of
    !!          the ghost keys are replaced below), branch-free limiters
    do d=1, nd
        s = str(d)
        do iv=1, nv
            select case(sub2_slope_type)
            case(0)
                !$omp do schedule(static)
                do key=1, ntot
                    dq(key,iv,d) = 0.0D0
                end do
                !$omp end do nowait
            case(1)
                !! minmod: (sgn a + sgn b)/2 min(|a|, |b|)
                !$omp do schedule(static)
                do key=1+s, ntot-s
                    dq(key,iv,d) = 0.5D0*(sign(1.0D0, q(key,iv) - q(key-s,iv)) + sign(1.0D0, q(key+s,iv) - q(key,iv))) &
                        & *min(abs(q(key,iv) - q(key-s,iv)), abs(q(key+s,iv) - q(key,iv)))
                end do
                !$omp end do nowait
            case default
                !! monotonized central: (sgn a + sgn b)/2 min(2|a|, 2|b|, |a + b|/2)
                !$omp do schedule(static)
                do key=1+s, ntot-s
                    dq(key,iv,d) = 0.5D0*(sign(1.0D0, q(key,iv) - q(key-s,iv)) + sign(1.0D0, q(key+s,iv) - q(key,iv))) &
                        & *min(2.0D0*abs(q(key,iv) - q(key-s,iv)), 2.0D0*abs(q(key+s,iv) - q(key,iv)), &
                        &      0.5D0*abs(q(key+s,iv) - q(key-s,iv)))
                end do
                !$omp end do nowait
            end select
        end do
    end do
    !$omp barrier
    !! ghost cells (keys 1..s and ntot-s+1..ntot are ghosts, so all of them are set here)
    !$omp do private(n,key,d,idx) schedule(static)
    do n=1, sub2_nghost
        key = sub2_ghostkey(n)
        idx = (/sub2_key1tox(key), sub2_key1toy(key), sub2_key1toz(key)/)
        do d=1, nd
            if(sub2_slope_type == 0) then
                dq(key,1:nv,d) = 0.0D0
            else if(sub2_bc_mode == sub2_bc_periodic) then
                dq(key,1:nv,d) = dq(sub2_ghostsrc(n),1:nv,d)
            else if(sub2_bc_mode == sub2_bc_isolated) then
                !! ghost = copy of the nearest interior cell: its slope along the
                !! boundary (tangential d), 0 across it (zero gradient)
                if(idx(d) >= 1 .and. idx(d) <= nn) then
                    dq(key,1:nv,d) = dq(sub2_ghostsrc(n),1:nv,d)
                else
                    dq(key,1:nv,d) = 0.0D0
                end if
            else if(allocated(sub2_array(sind)%gslope)) then
                dq(key,1:nv,d) = sub2_array(sind)%gslope(n,1:nv,d)
                !! ghost depletion: rho and P of the ghost x gscl, so their slopes too
                if(allocated(sub2_array(sind)%gscl)) then
                    dq(key,1,d)  = sub2_array(sind)%gscl(n)*dq(key,1,d)
                    dq(key,ie,d) = sub2_array(sind)%gscl(n)*dq(key,ie,d)
                end if
            else
                dq(key,1:nv,d) = 0.0D0
            end if
        end do
    end do
    !$omp end do

    !!----- 3. Predictor (Hancock): q at t + dt/2 (primitive equations), all keys,
    !!          one pass over memory (the arrays exceed the cache for N >~ 32)
    if(nd == 3) then
        !! d = 3 written out (vectorised single pass)
        !$omp do schedule(static)
        do key=1, ntot
            qh(key,1) = max(q(key,1) - c*(q(key,2)*dq(key,1,1) + q(key,3)*dq(key,1,2) + q(key,4)*dq(key,1,3) &
                & + q(key,1)*(dq(key,2,1) + dq(key,3,2) + dq(key,4,3))), smallr)
            qh(key,2) = q(key,2) - c*(q(key,2)*dq(key,2,1) + q(key,3)*dq(key,2,2) + q(key,4)*dq(key,2,3) &
                & + dq(key,5,1)/q(key,1))
            qh(key,3) = q(key,3) - c*(q(key,2)*dq(key,3,1) + q(key,3)*dq(key,3,2) + q(key,4)*dq(key,3,3) &
                & + dq(key,5,2)/q(key,1))
            qh(key,4) = q(key,4) - c*(q(key,2)*dq(key,4,1) + q(key,3)*dq(key,4,2) + q(key,4)*dq(key,4,3) &
                & + dq(key,5,3)/q(key,1))
            qh(key,5) = max(q(key,5) - c*(q(key,2)*dq(key,5,1) + q(key,3)*dq(key,5,2) + q(key,4)*dq(key,5,3) &
                & + gam*q(key,5)*(dq(key,2,1) + dq(key,3,2) + dq(key,4,3))), qh(key,1)*smallp)
        end do
        !$omp end do
    else
    !$omp do private(key,d,dd,iv) schedule(static)
    do key=1, ntot
        do iv=1, nv
            qh(key,iv) = q(key,iv)
        end do
        do d=1, nd
            !! d rho = - (v_d drho_d + rho dv_d,d);  d P = - (v_d dP_d + gamma P dv_d,d)
            qh(key,1)  = qh(key,1)  - c*(q(key,1+d)*dq(key,1,d) + q(key,1)*dq(key,1+d,d))
            qh(key,ie) = qh(key,ie) - c*(q(key,1+d)*dq(key,ie,d) + gam*q(key,ie)*dq(key,1+d,d))
            !! d v_dd = - v_d dv_dd,d - delta_d,dd dP_d/rho
            do dd=1, nd
                qh(key,1+dd) = qh(key,1+dd) - c*q(key,1+d)*dq(key,1+dd,d)
            end do
            qh(key,1+d) = qh(key,1+d) - c*dq(key,ie,d)/q(key,1)
        end do
        qh(key,1)  = max(qh(key,1), smallr)
        qh(key,ie) = max(qh(key,ie), qh(key,1)*smallp)
    end do
    !$omp end do
    end if

    !! pressure fix: non-conservative internal energy, from e^n
    if(lpfix) then
        !$omp do schedule(static)
        do key=1, ntot
            sub2_hei(key) = q(key,ie)/gm1
        end do
        !$omp end do
    end if

    !!----- 4.-5. Fluxes and update, one direction at a time
    do d=1, nd
        s = str(d)
        !! faces (left | right): right cells with index_d in 1..N+1, the others
        !! interior; rows along x (contiguous keys); flux of the face at the right cell
        lo = 1;  hi = 1
        lo(1:nd) = 1;  hi(1:nd) = nn
        hi(d) = nn + 1
        nrow = hi(1) - lo(1) + 1
        !$omp do collapse(2) private(k,j,i,iv,m,kr0,idx,ig,fl1,fr1,dl,dr,facl,facr) &
        !$omp& schedule(static)
        do k=lo(3), hi(3)
            do j=lo(2), hi(2)
                kr0 = sub2_keynto1(lo(1),j,k) - 1          !! key of face i = kr0 + i
                !! face states (floored)
                do iv=1, nv
                    do i=1, nrow
                        ql(i,iv) = qh(kr0+i-s,iv) + 0.5D0*dq(kr0+i-s,iv,d)
                        qr(i,iv) = qh(kr0+i,iv)   - 0.5D0*dq(kr0+i,iv,d)
                    end do
                end do
                do i=1, nrow
                    rl(i) = max(ql(i,1), smallr);       rr(i) = max(qr(i,1), smallr)
                    pl(i) = max(ql(i,ie), rl(i)*smallp); pr(i) = max(qr(i,ie), rr(i)*smallp)
                    vl(i) = ql(i,1+d);                   vr(i) = qr(i,1+d)
                    el(i) = 0.0D0;                       er(i) = 0.0D0
                end do
                do m=1, nd
                    do i=1, nrow
                        el(i) = el(i) + ql(i,1+m)**2
                        er(i) = er(i) + qr(i,1+m)**2
                    end do
                end do
                do i=1, nrow
                    el(i) = pl(i)/gm1 + 0.5D0*rl(i)*el(i)      !! total energy
                    er(i) = pr(i)/gm1 + 0.5D0*rr(i)*er(i)
                    cl(i) = sqrt(gam*pl(i)/rl(i))
                    cr(i) = sqrt(gam*pr(i)/rr(i))
                end do

                select case(sub2_riem_mode)
                case(sub2_riem_llf, sub2_riem_hll)
                    !! F = wa F_L + wb F_R + wc (U_R - U_L)
                    if(sub2_riem_mode == sub2_riem_llf) then
                        do i=1, nrow
                            wa(i) = 0.5D0
                            wb(i) = 0.5D0
                            wc(i) = -0.5D0*max(abs(vl(i)) + cl(i), abs(vr(i)) + cr(i))
                        end do
                    else
                        do i=1, nrow
                            sa(i) = min(min(vl(i) - cl(i), vr(i) - cr(i)), 0.0D0)
                            sb(i) = max(max(vl(i) + cl(i), vr(i) + cr(i)), 0.0D0)
                            !! sa = 0: F_L, sb = 0: F_R (supersonic); sb - sa > 0
                            wa(i) = sb(i)/(sb(i) - sa(i))
                            wb(i) = -sa(i)/(sb(i) - sa(i))
                            wc(i) = sa(i)*sb(i)/(sb(i) - sa(i))
                        end do
                    end if
                    do i=1, nrow                                       !! mass
                        fr(i,1) = wa(i)*rl(i)*vl(i) + wb(i)*rr(i)*vr(i) + wc(i)*(rr(i) - rl(i))
                    end do
                    do m=1, nd                                         !! momentum
                        do i=1, nrow
                            fr(i,1+m) = wa(i)*rl(i)*ql(i,1+m)*vl(i) + wb(i)*rr(i)*qr(i,1+m)*vr(i) &
                                & + wc(i)*(rr(i)*qr(i,1+m) - rl(i)*ql(i,1+m))
                        end do
                    end do
                    do i=1, nrow
                        fr(i,1+d) = fr(i,1+d) + wa(i)*pl(i) + wb(i)*pr(i)
                        fr(i,ie)  = wa(i)*(el(i) + pl(i))*vl(i) + wb(i)*(er(i) + pr(i))*vr(i) &
                            & + wc(i)*(er(i) - el(i))
                    end do

                case default
                    !! HLLC (Toro 2009, Davis wave speeds)
                    do i=1, nrow
                        sa(i) = min(vl(i) - cl(i), vr(i) - cr(i))
                        sb(i) = max(vl(i) + cl(i), vr(i) + cr(i))
                        ss(i) = (pr(i) - pl(i) + rl(i)*vl(i)*(sa(i) - vl(i)) - rr(i)*vr(i)*(sb(i) - vr(i))) &
                            & /(rl(i)*(sa(i) - vl(i)) - rr(i)*(sb(i) - vr(i)))
                    end do
                    do i=1, nrow
                        if(sa(i) >= 0.0D0) then
                            fl1 = rl(i)*vl(i)
                            fr(i,1)   = fl1
                            fr(i,1+d) = fl1*vl(i) + pl(i)
                            fr(i,ie)  = (el(i) + pl(i))*vl(i)
                            wl(i) = 1.0D0
                        else if(sb(i) <= 0.0D0) then
                            fr1 = rr(i)*vr(i)
                            fr(i,1)   = fr1
                            fr(i,1+d) = fr1*vr(i) + pr(i)
                            fr(i,ie)  = (er(i) + pr(i))*vr(i)
                            wl(i) = 0.0D0
                        else if(ss(i) >= 0.0D0) then
                            !! left star state: F_L + S_L (U*_L - U_L)
                            fl1  = rl(i)*vl(i)
                            dl   = sa(i) - vl(i)
                            facl = rl(i)*dl/(sa(i) - ss(i))
                            fr(i,1)   = fl1 + sa(i)*(facl - rl(i))
                            fr(i,1+d) = fl1*vl(i) + pl(i) + sa(i)*(facl*ss(i) - fl1)
                            fr(i,ie)  = (el(i) + pl(i))*vl(i) &
                                & + sa(i)*(facl*(el(i)/rl(i) + (ss(i) - vl(i))*(ss(i) + pl(i)/(rl(i)*dl))) - el(i))
                            wl(i) = 1.0D0
                        else
                            !! right star state
                            fr1  = rr(i)*vr(i)
                            dr   = sb(i) - vr(i)
                            facr = rr(i)*dr/(sb(i) - ss(i))
                            fr(i,1)   = fr1 + sb(i)*(facr - rr(i))
                            fr(i,1+d) = fr1*vr(i) + pr(i) + sb(i)*(facr*ss(i) - fr1)
                            fr(i,ie)  = (er(i) + pr(i))*vr(i) &
                                & + sb(i)*(facr*(er(i)/rr(i) + (ss(i) - vr(i))*(ss(i) + pr(i)/(rr(i)*dr))) - er(i))
                            wl(i) = 0.0D0
                        end if
                    end do
                    do m=1, nd                                         !! tangential momentum
                        if(m == d) cycle
                        do i=1, nrow
                            fr(i,1+m) = fr(i,1)*(wl(i)*ql(i,1+m) + (1.0D0 - wl(i))*qr(i,1+m))
                        end do
                    end do
                end select

                do iv=1, nv
                    do i=1, nrow
                        f(kr0+i,iv) = fr(i,iv)
                    end do
                end do
                if(lecons) then
                    do i=1, nrow
                        sub2_hfm(kr0+i,d) = fr(i,1)
                    end do
                end if

                !! pressure fix: internal energy flux and normal velocity at the faces
                if(lpfix) then
                    if(sub2_riem_mode == sub2_riem_hllc) then
                        do i=1, nrow
                            sub2_hfu(kr0+i) = merge(vl(i), merge(vr(i), ss(i), sb(i) <= 0.0D0), sa(i) >= 0.0D0)
                        end do
                    else
                        do i=1, nrow
                            sub2_hfu(kr0+i) = 0.5D0*(vl(i) + vr(i))
                        end do
                    end if
                    do i=1, nrow
                        sub2_hfe(kr0+i) = fr(i,1)*merge(pl(i)/rl(i), pr(i)/rr(i), fr(i,1) >= 0.0D0)/gm1
                    end do
                end if

                !! boundary faces of a live grid: outflow through the ghost face
                if(lflux) then
                    idx = (/1, j, k/)
                    if(d == 1) then
                        ig = sub2_ghostidx(kr0+1-s)
                        sub2_array(sind)%bflux(ig,1:nv) = sub2_array(sind)%bflux(ig,1:nv) - fr(1,1:nv)*dt*area
                        if(lsync) sub2_array(sind)%bstate(ig,1:nv) = sub2_array(sind)%bstate(ig,1:nv) &
                            & + 0.5D0*(h(kr0+1-s,1:nv) + h(kr0+1,1:nv))*dt*area
                        ig = sub2_ghostidx(kr0+nrow)
                        sub2_array(sind)%bflux(ig,1:nv) = sub2_array(sind)%bflux(ig,1:nv) + fr(nrow,1:nv)*dt*area
                        if(lsync) sub2_array(sind)%bstate(ig,1:nv) = sub2_array(sind)%bstate(ig,1:nv) &
                            & + 0.5D0*(h(kr0+nrow-s,1:nv) + h(kr0+nrow,1:nv))*dt*area
                    else if(idx(d) == 1) then
                        do i=1, nrow
                            ig = sub2_ghostidx(kr0+i-s)
                            sub2_array(sind)%bflux(ig,1:nv) = sub2_array(sind)%bflux(ig,1:nv) - fr(i,1:nv)*dt*area
                            if(lsync) sub2_array(sind)%bstate(ig,1:nv) = sub2_array(sind)%bstate(ig,1:nv) &
                                & + 0.5D0*(h(kr0+i-s,1:nv) + h(kr0+i,1:nv))*dt*area
                        end do
                    else if(idx(d) == nn + 1) then
                        do i=1, nrow
                            ig = sub2_ghostidx(kr0+i)
                            sub2_array(sind)%bflux(ig,1:nv) = sub2_array(sind)%bflux(ig,1:nv) + fr(i,1:nv)*dt*area
                            if(lsync) sub2_array(sind)%bstate(ig,1:nv) = sub2_array(sind)%bstate(ig,1:nv) &
                                & + 0.5D0*(h(kr0+i-s,1:nv) + h(kr0+i,1:nv))*dt*area
                        end do
                    end if
                end if
            end do
        end do
        !$omp end do

        !! active mode: flux and face state through the RAMSES cell faces inside the box
        !! (plane m between the interior indices pidx(m,d) and pidx(m,d)+1; pidx 0 or N:
        !! in the first or last interior cell, -1: no face), per lateral RAMSES cell
        !! l = 1 + r_e1 + nl r_e2
        if(lsync) then
            !$omp single
            e1 = 1 + mod(d, 3)
            e2 = 1 + mod(d+1, 3)
            do mp=1, sub2_npl
                ip = sub2_array(sind)%pidx(mp,d)
                if(ip < 0) cycle
                !! along d: the RAMSES face lies in grid cell ic0 (ip or ip+1), part wd of it
                !! below; the restriction splits ic0 the same way, so the transport that
                !! matches it is (1 - wd) F(lower face of ic0) + wd F(upper face of ic0),
                !! the box face flux when ic0 is the first (lower face) or the last (upper
                !! face) interior cell
                xf = dble(ip)*dx - 0.5D0*sub2_info%boxlen
                if(sub2_array(sind)%pface(mp,d) <= xf) then
                    ic0 = ip
                    wd  = (sub2_array(sind)%pface(mp,d) - (xf - dx))/dx
                else
                    ic0 = ip + 1
                    wd  = (sub2_array(sind)%pface(mp,d) - xf)/dx
                end if
                wd = min(max(wd, 0.0D0), 1.0D0)
                do cd=0, 1
                wwd = merge(1.0D0 - wd, wd, cd == 0)
                if(wwd <= 0.0D0) cycle
                do a2=1, nn
                    call sub2_lsplit((dble(a2) - 0.5D0)*dx - 0.5D0*sub2_info%boxlen, sub2_array(sind)%pface(:,e2), &
                        & q2, w2)
                    do a1=1, nn
                        call sub2_lsplit((dble(a1) - 0.5D0)*dx - 0.5D0*sub2_info%boxlen, sub2_array(sind)%pface(:,e1), &
                            & q1, w1)
                        ii(d) = ic0 + cd;  ii(e1) = a1;  ii(e2) = a2
                        key = sub2_keynto1(ii(1), ii(2), ii(3))
                        !! a face across a lateral RAMSES face is split by its overlap
                        do c2=0, 1
                            ww2 = merge(w2, 1.0D0 - w2, c2 == 0)
                            if(ww2 <= 0.0D0) cycle
                            do c1=0, 1
                                ww1 = merge(w1, 1.0D0 - w1, c1 == 0)
                                if(ww1 <= 0.0D0) cycle
                                l = 1 + (q1 + c1) + sub2_nl*(q2 + c2)
                                sub2_array(sind)%pflux(1:nv,l,mp,d)  = sub2_array(sind)%pflux(1:nv,l,mp,d) &
                                    & + wwd*ww1*ww2*f(key,1:nv)*dt*area
                                sub2_array(sind)%pstate(1:nv,l,mp,d) = sub2_array(sind)%pstate(1:nv,l,mp,d) &
                                    & + wwd*ww1*ww2*0.5D0*(h(key-s,1:nv) + h(key,1:nv))*dt*area
                            end do
                        end do
                    end do
                end do
                end do
            end do
            !$omp end single
        end if

        !! update of the interior cells, rows along x
        lo = 1;  hi = 1
        lo(1:nd) = 1;  hi(1:nd) = nn
        !$omp do collapse(2) private(k,j,i,iv,kr0) schedule(static)
        do k=lo(3), hi(3)
            do j=lo(2), hi(2)
                kr0 = sub2_keynto1(1,j,k) - 1
                do iv=1, nv
                    do i=1, nn
                        h(kr0+i,iv) = h(kr0+i,iv) - dtdx*(f(kr0+i+s,iv) - f(kr0+i,iv))
                    end do
                end do
                if(lpfix) then
                    do i=1, nn
                        sub2_hei(kr0+i) = sub2_hei(kr0+i) - dtdx*(sub2_hfe(kr0+i+s) - sub2_hfe(kr0+i)) &
                            & - dtdx*qh(kr0+i,ie)*(sub2_hfu(kr0+i+s) - sub2_hfu(kr0+i))
                    end do
                end if
            end do
        end do
        !$omp end do
    end do

    !!----- 6. Floors
    efloor = smallp/gm1
    !$omp do private(key,ekin,eint,d,vesc,vmax) schedule(static)
    do key=1, ntot
        if(sub2_ghostidx(key) /= 0) cycle
        if(h(key,1) < smallr) then
            !! density floor: rho = smallr, momentum kept, but each velocity component
            !! capped at |v_d^n| + 2 c^n/(gamma - 1) (start of the step; the largest
            !! speed of a gas expanding into vacuum); internal energy as without the cap
            h(key,1) = smallr
            ekin = 0.0D0
            do d=1, nd
                ekin = ekin + h(key,1+d)**2
            end do
            eint = h(key,ie) - 0.5D0*ekin/smallr
            vesc = 2.0D0*sqrt(gam*q(key,ie)/q(key,1))/gm1
            ekin = 0.0D0
            do d=1, nd
                vmax = smallr*(abs(q(key,1+d)) + vesc)
                if(abs(h(key,1+d)) > vmax) h(key,1+d) = sign(vmax, h(key,1+d))
                ekin = ekin + h(key,1+d)**2
            end do
            h(key,ie) = 0.5D0*ekin/smallr + max(eint, smallr*efloor)
            cycle
        end if
        ekin = 0.0D0
        do d=1, nd
            ekin = ekin + h(key,1+d)**2
        end do
        ekin = 0.5D0*ekin/h(key,1)
        eint = h(key,ie) - ekin
        if(lpfix) then
            if(eint < sub2_pfix_eta*h(key,ie)) then
                eint = sub2_hei(key)
                h(key,ie) = ekin + eint
            end if
        end if
        if(eint < h(key,1)*efloor) h(key,ie) = ekin + h(key,1)*efloor
    end do
    !$omp end do

    end associate

end subroutine sub2_godunov
