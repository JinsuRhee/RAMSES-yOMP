!################################################################
!################################################################
!################################################################
!################################################################
!! B. Advance sub2_array(sind) by dt with internal sub-cycling.
!!   The grid cell is ~sub2_nn times smaller than the RAMSES cell, so its
!!   CFL time step is much smaller than dt: sub-cycle with dt_sub until dt.
!!   Each grid has its own dt_sub (no waiting between grids).
!!   Time integration (sub2_time_integ):
!!     euler : Poisson, kick(dt_sub), boundary, hydro(dt_sub), accretion(dt_sub)
!!     kdk   : kick(dt_sub/2), boundary, hydro(dt_sub), accretion(dt_sub), Poisson,
!!             kick(dt_sub/2)   (+ one Poisson solve before the loop)
!!     accretion: sub2_accrete (sub2_accretion /= 'none'), timed with the hydro
!!   Poisson solver and kick: sub2_fine_potential.f90.
!!
!!   OpenMP: ONE parallel region around the whole sub-cycle loop (opened once
!!   per grid and fine step, not once per sub-step). Every thread runs the
!!   loop; the routines called inside must use ORPHANED work-sharing:
!!     - loops over cells     : !$omp do  ... !$omp end do   (never "parallel do")
!!     - scalar results       : write a dummy argument that is shared here
!!                              (e.g. !$omp do reduction(min:dt_cfl)) or
!!                              inside !$omp single
!!     - local variables of the called routines are private to each thread.
!!   t_sub, dt_sub, nsub are shared and changed only inside !$omp single
!!   (its implicit barrier keeps every thread on the same iteration).
!!   The same routines also work when called outside a parallel region.
subroutine sub2_fine_compute(sind, dt)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind
    real(sub2_dp), intent(in) :: dt

    !! Local variables
    integer :: nsub, i, j, k, key0
    real(sub2_dp) :: t_sub, dt_sub, dt_cfl, dt_ghost, msum, macc0
    logical :: lpois                    !! Poisson solve in this sub-step (sub2_poisson_every)
    character(len=160) :: msg
    real(sub2_dp) :: tl                 !! run log: wall clock of the last lap (master thread)
    real(sub2_dp), external :: sub2_wtime

    if(dt <= 0.0D0) return

    t_sub    = 0.0D0
    dt_sub   = 0.0D0
    dt_cfl   = 0.0D0
    dt_ghost = huge(1.0D0)
    msum     = 0.0D0
    nsub     = 0
    macc0    = sub2_array(sind)%acc_m       !! accretion of this fine step -> acc_dmstep
    if(sub2_nsat > 0) call sub2_sat_fine(sind, dt, .false.)
    lpois    = .true.

    !! AGN feedback budget of this fine step: the accreted mass that the time step limit
    !! assumed (sub2_dtcap_update), plus the mass deferred from the last fine step
    if(sub2_fb_on .and. sub2_nsub_cap > 0) then
        sub2_array(sind)%fb_mbud = sub2_array(sind)%fb_mdp*dt + sub2_array(sind)%fb_mdef
    else
        sub2_array(sind)%fb_mbud = huge(1.0D0)
    end if

    !! Poisson iteration counters of this grid and fine step
    sub2_pois_ncall = 0
    sub2_pois_itot  = 0
    sub2_pois_imax  = 0

    sub2_tsub = 0.0D0                   !! time of the density of the next solve (E extrapolation)
    sub2_tbnd = 0.0D0                   !! time of the live ghost state (sub2_boundary)

    !! sub2_gravity = .false.: no Poisson solve and no kick (hydro only; phi stays as it
    !! is, 0 for a new grid, so the gravity term of the Courant condition vanishes).
    !! Run log: the master thread times each routine (lap); every routine ends with
    !! a barrier (or does no work), so the lap covers all threads.
    tl = sub2_wtime()

    !$omp parallel default(shared)

    !! kdk: potential of the current density and boundary (new RAMSES values at
    !! every fine step), needed by the first half kick
    if(sub2_integ_mode == sub2_integ_kdk .and. sub2_gravity) then
        call sub2_poisson(sind)
        !$omp master
        call lap(sub2_lg_pois)
        !$omp end master
    end if

    !! live modes: CFL of the face ghosts (constant during the sub-steps)
    call sub2_courant_ghost(sind, dt, dt_ghost)

    do while(t_sub < dt)
        !! time step: CFL of this grid, not beyond dt
        call sub2_courant(sind, dt_cfl)
        !$omp master
        call lap(sub2_lg_cfl)
        !$omp end master
        !$omp single
        !! non-positive or NaN time step: always fatal (a NaN t_sub would end the loop)
        if(.not. (dt_cfl > 0.0D0)) then
            write(msg,'(a,i6,a,es12.4,a,es12.4)') 'non-positive or NaN CFL time step: grid', sind, &
                & '   t_sub =', t_sub, '   dt_cfl =', dt_cfl
            call sub2_log(trim(msg), 'sub2_fine_compute')
            call sub2_cleanstop()
        end if
        dt_sub = min(dt_cfl, dt_ghost, dt - t_sub)
        sub2_tbnd = t_sub
        !! Poisson every sub2_poisson_every sub-steps and in the last one
        lpois = mod(nsub + 1, sub2_poisson_every) == 0 .or. dt_sub >= dt - t_sub .or. nsub == 0
        !! euler solves the density at t_sub, kdk the density after the drift
        if(sub2_integ_mode == sub2_integ_euler) then
            sub2_tsub = t_sub
        else
            sub2_tsub = min(t_sub + dt_sub, dt)
        end if
        !$omp end single

        select case(sub2_integ_mode)
        case(sub2_integ_euler)
            !! Forward Euler (first-order splitting): gravity of the state at the
            !! start of the sub-step, then hydro. The boundary follows the kick, so
            !! that the periodic / isolated ghosts copy the kicked interior.
            if(sub2_gravity) then
                if(lpois) call sub2_poisson(sind)
                !$omp master
                call lap(sub2_lg_pois)
                !$omp end master
                call sub2_kick(sind, dt_sub)
                !$omp master
                call lap(sub2_lg_kick)
                !$omp end master
            end if
            call sub2_boundary(sind)
            !$omp master
            call lap(sub2_lg_bnd)
            !$omp end master
            call sub2_hydro(sind, dt_sub)
            if(sub2_visc_mode /= sub2_visc_none) then
                !$omp master
                call lap(sub2_lg_hydro)
                !$omp end master
                call sub2_viscosity(sind, dt_sub)
                !$omp master
                call lap(sub2_lg_visc)
                !$omp end master
            end if
            if(sub2_acc_mode == sub2_acc_bondi) call sub2_accrete(sind, dt_sub)
            if(sub2_acc_mode == sub2_acc_auto)  call sub2_accrete_auto(sind, dt_sub)
            if(sub2_acc_mode == sub2_acc_kang25) call sub2_accrete_kang25(sind, dt_sub)
            if(sub2_acc_mode == sub2_acc_custom) call sub2_accrete_custom(sind, dt_sub)
            if(sub2_fb_on) call sub2_feedback(sind, dt_sub)
            if(sub2_nsat > 0) call sub2_sat_accrete(sind, dt_sub)
            !$omp master
            call lap(sub2_lg_hydro)
            !$omp end master

        case default
            !! Kick-drift-kick (second order): phi at the start of the sub-step is
            !! the one of the previous Poisson solve
            if(sub2_gravity) then
                call sub2_kick(sind, 0.5D0*dt_sub)
                !$omp master
                call lap(sub2_lg_kick)
                !$omp end master
            end if
            call sub2_boundary(sind)
            !$omp master
            call lap(sub2_lg_bnd)
            !$omp end master
            call sub2_hydro(sind, dt_sub)
            if(sub2_visc_mode /= sub2_visc_none) then
                !$omp master
                call lap(sub2_lg_hydro)
                !$omp end master
                call sub2_viscosity(sind, dt_sub)
                !$omp master
                call lap(sub2_lg_visc)
                !$omp end master
            end if
            !! accretion of the drifted state, before the Poisson solve (the potential
            !! and the second half kick see the gas that is left)
            if(sub2_acc_mode == sub2_acc_bondi) call sub2_accrete(sind, dt_sub)
            if(sub2_acc_mode == sub2_acc_auto)  call sub2_accrete_auto(sind, dt_sub)
            if(sub2_acc_mode == sub2_acc_kang25) call sub2_accrete_kang25(sind, dt_sub)
            if(sub2_acc_mode == sub2_acc_custom) call sub2_accrete_custom(sind, dt_sub)
            if(sub2_fb_on) call sub2_feedback(sind, dt_sub)
            if(sub2_nsat > 0) call sub2_sat_accrete(sind, dt_sub)
            !$omp master
            call lap(sub2_lg_hydro)
            !$omp end master
            if(sub2_gravity) then
                if(sub2_grav_econs) call sub2_grav_keepphi(sind)
                if(lpois) call sub2_poisson(sind)
                !$omp master
                call lap(sub2_lg_pois)
                !$omp end master
                call sub2_kick(sind, 0.5D0*dt_sub)
                if(sub2_grav_econs) call sub2_grav_ecorr(sind, dt_sub)
                !$omp master
                call lap(sub2_lg_kick)
                !$omp end master
            end if
        end select

        !$omp single
        if(dt_sub >= dt - t_sub) then
            t_sub = dt                  !! last sub-step: end exactly at dt
        else
            t_sub = t_sub + dt_sub
        end if
        nsub  = nsub + 1
        !! dt collapse guard
        if(nsub >= sub2_nsub_max .and. t_sub < dt) then
            write(msg,'(a,i9,a,i6,a,es12.4,a,es12.4,a,es12.4)') 'sub2_nsub_max reached:', nsub, &
                & ' sub-steps, grid', sind, '   t_sub/dt =', t_sub/dt, '   dt_sub =', dt_sub, '   dt =', dt
            call sub2_log(trim(msg), 'sub2_fine_compute')
            call sub2_cleanstop()
        end if
        !$omp end single
    end do

    !! Interior mass of the grid at the end of the fine step (mass_tot)
    associate(lv => sub2_mg(0), h => sub2_array(sind)%hydro)
    !$omp do collapse(2) private(i,j,k,key0) reduction(+:msum) schedule(static)
    do k=1, lv%khi
        do j=1, lv%jhi
            key0 = 1 + lv%nx*((j-lv%jlo) + lv%ny*(k-lv%klo))
            do i=1, lv%n
                msum = msum + h(key0+i,1)
            end do
        end do
    end do
    !$omp end do
    end associate
    !$omp end parallel

    !! Radiative cooling over the fine step (RAMSES cooling, once per fine step as RAMSES)
    if(sub2_ramparam%cooling) call sub2_cool(sind, dt)

    sub2_array(sind)%mass_tot = msum*sub2_info%dx**sub2_ndim
    if(sub2_acc_mode /= sub2_acc_none) then
        sub2_array(sind)%acc_dmstep   = sub2_array(sind)%acc_dmstep + (sub2_array(sind)%acc_m - macc0)
        sub2_array(sind)%acc_mdotstep = (sub2_array(sind)%acc_m - macc0)/dt
    end if
    if(sub2_nsat > 0) call sub2_sat_fine(sind, dt, .true.)

    !! Run log counters of this fine step
    sub2_lgstep(sub2_lg_nsub)    = sub2_lgstep(sub2_lg_nsub) + dble(nsub)
    sub2_lgstep(sub2_lg_nsubmin) = min(sub2_lgstep(sub2_lg_nsubmin), dble(nsub))
    sub2_lgstep(sub2_lg_nsubmax) = max(sub2_lgstep(sub2_lg_nsubmax), dble(nsub))
    sub2_lgstep(sub2_lg_psolve)  = sub2_lgstep(sub2_lg_psolve) + dble(sub2_pois_ncall)
    sub2_lgstep(sub2_lg_piter)   = sub2_lgstep(sub2_lg_piter) + dble(sub2_pois_itot)
    sub2_lgstep(sub2_lg_pimax)   = max(sub2_lgstep(sub2_lg_pimax), dble(sub2_pois_imax))

    if(sub2_debug) then
        write(*,'(a,i6,a,i6,a,i6,a,i6,a,i9,a,i6)') ' SUBSUB sub2_fine_compute: myid =', sub2_ramparam%myid, &
            & '   grid =', sind, '   nsub =', nsub, '   poisson: solves =', sub2_pois_ncall, &
            & '   iter total =', sub2_pois_itot, '   max =', sub2_pois_imax
    end if


contains
    !! Run log: time since the last lap -> routine ilg (master thread only)
    subroutine lap(ilg)
        integer, intent(in) :: ilg
        real(sub2_dp) :: tn
        tn = sub2_wtime()
        sub2_lgstep(ilg) = sub2_lgstep(ilg) + (tn - tl)
        tl = tn
    end subroutine lap
end subroutine sub2_fine_compute
!################################################################
!################################################################
!################################################################
!################################################################
!! CFL time step of sub2_array(sind)  (called inside the parallel region)
!!   Same rule as RAMSES cmpdt (hydro/godunov_utils.f90), interior cells:
!!     rho  = max(rho, smallr),  v = m/rho
!!     P    = max((gamma-1)(E - rho v^2/2), rho*smallp),  smallp = smallc^2/gamma
!!     w    = ndim*c_s + sum_d |v_d|                     (c_s = sqrt(gamma P/rho))
!!     r    = max(sum_d |g_d| dx / w^2, 1e-4)            (gravity strength ratio)
!!     dt   = dx/w * (sqrt(1 + 2 C r) - 1)/r             (-> C dx/w for weak gravity)
!!     dt_cfl = min(C dx/smallc, min over cells dt),     C = sub2_courant_factor
!!   g = -grad phi (central difference, as sub2_kick) of the last Poisson solve.
!!   The gravity term covers the kick: dt solves w dt + |g| dt^2/2 = C dx, the
!!   distance per dt with the velocity v + g dt/2 that the hydro of kdk sees after
!!   the first half kick (same phi as that kick) -> no CFL after the kick.
!!   Ghost cells of the live modes: sub2_courant_ghost.
!!   gamma, smallr, smallc: RAMSES values (sub2_ramparam); C: sub2 namelist.
!!   Orphaned: single (reset, implicit barrier) + do reduction(min:dt_cfl).
subroutine sub2_courant(sind, dt_cfl)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind
    real(sub2_dp), intent(inout) :: dt_cfl      !! shared in the caller

    !! Local variables
    integer :: i, j, k, key, key0, idim, ie
    integer, dimension(1:3) :: str
    real(sub2_dp) :: dx, gam, cfl, smallr, smallp, ndimr
    real(sub2_dp) :: rho, irho, v, ekin, vsum, gsum, p, w, ratio, dtcell

    dx     = sub2_info%dx
    gam    = sub2_ramparam%gamma
    cfl    = sub2_courant_factor
    smallr = sub2_ramparam%smallr
    smallp = sub2_ramparam%smallp
    ndimr  = dble(sub2_ndim)
    str    = (/1, sub2_mg(0)%sy, sub2_mg(0)%sz/)
    ie     = sub2_ndim + 2

    !$omp single
    dt_cfl = cfl*dx/sub2_ramparam%smallc
    !$omp end single

    associate(lv => sub2_mg(0), h => sub2_array(sind)%hydro, phi => sub2_array(sind)%phi)
    !$omp do collapse(2) private(i,j,k,key,key0,idim,rho,irho,v,ekin,vsum,gsum,p,w,ratio,dtcell) &
    !$omp& reduction(min:dt_cfl) schedule(static)
    do k=1, lv%khi
        do j=1, lv%jhi
            key0 = 1 + lv%nx*((j-lv%jlo) + lv%ny*(k-lv%klo))
            do i=1, lv%n
                key  = key0 + i
                rho  = max(h(key,1), smallr)
                irho = 1.0D0/rho
                ekin = 0.0D0
                vsum = 0.0D0
                gsum = 0.0D0
                do idim=1, sub2_ndim
                    v    = h(key,1+idim)*irho
                    ekin = ekin + v*v
                    vsum = vsum + abs(v)
                    gsum = gsum + abs(phi(key+str(idim)) - phi(key-str(idim)))   !! 2 dx |g_d|
                end do
                p      = max((gam - 1.0D0)*(h(key,ie) - 0.5D0*rho*ekin), rho*smallp)
                w      = ndimr*sqrt(gam*p*irho) + vsum
                ratio  = max(0.5D0*gsum/w**2, 1.0D-4)                           !! sum|g| dx / w^2
                dtcell = dx/w*(sqrt(1.0D0 + 2.0D0*cfl*ratio) - 1.0D0)/ratio
                dt_cfl = min(dt_cfl, dtcell)
            end do
        end do
    end do
    !$omp end do
    end associate

end subroutine sub2_courant
!################################################################
!################################################################
!################################################################
!################################################################
!! CFL time step of the face ghost cells of sub2_array(sind), live modes only
!! (called inside the parallel region, once per sub2_fine_compute)
!!   The live ghosts come from RAMSES and can be faster than the interior (inflow):
!!   their signal speed enters the Riemann problem of the boundary faces, so it
!!   must limit dt too. Face ghosts only (one index outside the interior): edge and
!!   corner ghosts take no part in the fluxes. Ghosts are not kicked -> no gravity
!!   term; computed once per fine step:
!!     dt_ghost = min over face ghosts  C dx / (ndim*c_s + sum_d |v_d|)
!!   (same floors as sub2_courant) of the state at t^n and, when the ghosts are
!!   extrapolated in time (sub2_ghost_state), also of the state at t^n + dt (the
!!   extrapolation is linear in rho, v, P, so the end points bound the speed).
!!   periodic / isolated: ghosts are copies of interior cells, already covered by
!!   sub2_courant -> dt_ghost unchanged.
!!   Orphaned: do reduction(min:dt_ghost); dt_ghost is set by the caller.
subroutine sub2_courant_ghost(sind, dt, dt_ghost)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind
    real(sub2_dp), intent(in) :: dt
    real(sub2_dp), intent(inout) :: dt_ghost    !! shared in the caller

    !! Local variables
    integer :: n, key, idim, nout
    integer, dimension(1:3) :: idx
    real(sub2_dp) :: cfl
    real(sub2_dp), dimension(1:5) :: hg
    logical :: lend

    if(sub2_bc_mode == sub2_bc_periodic .or. sub2_bc_mode == sub2_bc_isolated) return

    cfl  = sub2_courant_factor*sub2_info%dx
    lend = sub2_array(sind)%gdot_on

    !$omp do private(n,key,idim,nout,idx,hg) reduction(min:dt_ghost) schedule(static)
    do n=1, sub2_nghost
        key  = sub2_ghostkey(n)
        idx  = (/sub2_key1tox(key), sub2_key1toy(key), sub2_key1toz(key)/)
        nout = 0
        do idim=1, sub2_ndim
            if(idx(idim) < 1 .or. idx(idim) > sub2_nn) nout = nout + 1
        end do
        if(nout /= 1) cycle
        dt_ghost = min(dt_ghost, cfl/wspeed(sub2_array(sind)%hydro(key,1:sub2_nhydro)))
        if(lend) then
            call sub2_ghost_state(sind, n, dt, hg)
            dt_ghost = min(dt_ghost, cfl/wspeed(hg(1:sub2_nhydro)))
        end if
    end do
    !$omp end do

contains
    !! ndim*c_s + sum_d |v_d| of a conservative state (floors of sub2_courant)
    real(sub2_dp) function wspeed(hh)
        real(sub2_dp), dimension(1:sub2_nhydro), intent(in) :: hh
        integer :: dd
        real(sub2_dp) :: rho, irho, v, ekin, vsum, p, gam
        gam  = sub2_ramparam%gamma
        rho  = max(hh(1), sub2_ramparam%smallr)
        irho = 1.0D0/rho
        ekin = 0.0D0
        vsum = 0.0D0
        do dd=1, sub2_ndim
            v    = hh(1+dd)*irho
            ekin = ekin + v*v
            vsum = vsum + abs(v)
        end do
        p      = max((gam - 1.0D0)*(hh(sub2_ndim+2) - 0.5D0*rho*ekin), rho*sub2_ramparam%smallp)
        wspeed = dble(sub2_ndim)*sqrt(gam*p*irho) + vsum
    end function wspeed
end subroutine sub2_courant_ghost
!################################################################
!################################################################
!################################################################
!################################################################
!! Conservative state (sink frame) of the live ghost n of sub2_array(sind) at the
!! time tau since the start of the fine step (sub2_bc_tinterp):
!!   q = gq + tau gqdot                (rho, lab-frame v, P; sub2_set_ghost_live)
!!   rho, P limited to [1/2, 2] x their value at t^n (a larger change within one
!!   fine step is not resolved in time; the limit keeps them positive)
!!   v -> sink frame: v - vframe (the frame is fixed during the fine step)
subroutine sub2_ghost_state(sind, n, tau, hg)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind, n
    real(sub2_dp), intent(in) :: tau
    real(sub2_dp), dimension(1:5), intent(out) :: hg

    integer :: d, ie
    real(sub2_dp) :: rho, p, v, ekin

    ie  = sub2_ndim + 2
    associate(g => sub2_array(sind)%gq, gd => sub2_array(sind)%gqdot)
    rho  = min(max(g(n,1) + tau*gd(n,1), 0.5D0*g(n,1)), 2.0D0*g(n,1))
    p    = min(max(g(n,ie) + tau*gd(n,ie), 0.5D0*g(n,ie)), 2.0D0*g(n,ie))
    hg   = 0.0D0
    hg(1) = rho
    ekin = 0.0D0
    do d=1, sub2_ndim
        v = g(n,1+d) + tau*gd(n,1+d) - sub2_array(sind)%vframe(d)
        hg(1+d) = rho*v
        ekin = ekin + v*v
    end do
    hg(ie) = p/(sub2_ramparam%gamma - 1.0D0) + 0.5D0*rho*ekin
    end associate

end subroutine sub2_ghost_state
!################################################################
!################################################################
!################################################################
!################################################################
!! Fill the ghost cells of sub2_array(sind) at every sub-step (sub2_debug_bc)
!!   periodic : ghost = wrapped interior cell
!!   isolated : zero-gradient outflow, inflow suppressed
!!   live     : filled once per fine step in sub2_fine_update; with
!!              sub2_bc_tinterp extrapolated in time here (sub2_ghost_state)
!!   Hydro variables only; phi boundary belongs to sub2_poisson.
!!   Called inside the parallel region of sub2_fine_compute: orphaned !$omp do.
subroutine sub2_boundary(sind)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind

    !! Local variables
    integer :: n, key, src, idim
    integer, dimension(1:3) :: idx
    real(sub2_dp), dimension(1:5) :: h        !! sub2_nhydro <= 5
    logical :: ldep, lext

    select case(sub2_bc_mode)

    case(sub2_bc_periodic)
        !! Ghost = wrapped interior cell (sub2_ghostsrc, set in sub2_init)
        !$omp do schedule(static)
        do n=1, sub2_nghost
            sub2_array(sind)%hydro(sub2_ghostkey(n), 1:sub2_nhydro) = &
                & sub2_array(sind)%hydro(sub2_ghostsrc(n), 1:sub2_nhydro)
        end do
        !$omp end do

    case(sub2_bc_isolated)
        !! Outflow without inflow: ghost = nearest interior cell (zero gradient),
        !! and a normal velocity pointing into the grid is set to 0 (its kinetic
        !! energy is removed from E). No advective inflow; a rarefaction (interior
        !! gas moving away from the face) can still draw mass in.
        !$omp do schedule(static)
        do n=1, sub2_nghost
            key = sub2_ghostkey(n)
            src = sub2_ghostsrc(n)
            h(1:sub2_nhydro) = sub2_array(sind)%hydro(src, 1:sub2_nhydro)
            idx = (/sub2_key1tox(key), sub2_key1toy(key), sub2_key1toz(key)/)
            do idim=1, sub2_ndim
                if((idx(idim) == 0 .and. h(1+idim) > 0.0D0) .or. &
                 & (idx(idim) == sub2_nn+1 .and. h(1+idim) < 0.0D0)) then
                    h(sub2_ndim+2) = h(sub2_ndim+2) - 0.5D0*h(1+idim)**2/h(1)
                    h(1+idim) = 0.0D0
                end if
            end do
            sub2_array(sind)%hydro(key, 1:sub2_nhydro) = h(1:sub2_nhydro)
        end do
        !$omp end do

    case default
        !! live modes: ghost cells filled once per fine step (sub2_set_ghost_live,
        !! called in sub2_fine_update); with sub2_bc_tinterp extrapolated in time
        !! to the start of the sub-step, sub2_tbnd (the state at tau = 0 is the
        !! one of sub2_set_ghost_live, kept as it is)
        !! Ghost depletion (sub2_bc_deplete, active mode): the ghosts of each donor cell
        !! x s (sub2_deplete_scale) from the mass that entered the grid so far
        ldep = allocated(sub2_array(sind)%gdon)
        lext = sub2_array(sind)%gdot_on .and. sub2_tbnd > 0.0D0
        if(ldep) call sub2_deplete_scale(sind)
        if(lext .or. ldep) then
            !$omp do private(n,h) schedule(static)
            do n=1, sub2_nghost
                if(lext) then
                    call sub2_ghost_state(sind, n, sub2_tbnd, h)
                else
                    h(1:sub2_nhydro) = sub2_array(sind)%ghyd0(n, 1:sub2_nhydro)
                end if
                if(ldep) h(1:sub2_nhydro) = sub2_array(sind)%gscl(n)*h(1:sub2_nhydro)
                sub2_array(sind)%hydro(sub2_ghostkey(n), 1:sub2_nhydro) = h(1:sub2_nhydro)
            end do
            !$omp end do
        end if
    end select

end subroutine sub2_boundary
!################################################################
!################################################################
!################################################################
!################################################################
!! Ghost depletion (sub2_bc_deplete > 0, active mode, live lattice modes), at the start
!! of every sub-step (sub2_boundary; inside the parallel region, work in !$omp single):
!!   m_in(b) = - sum over the ghosts n of donor b of (bflux(n,1) + gvn(n) bstate(n,1)),
!!             the mass that entered the grid from RAMSES cell b through the fixed faces
!!             since the start of the fine step
!!   s(b)    = max(0, min(1, 1 - m_in(b)/(f M_b))),  f = sub2_bc_deplete,
!!             M_b = dep_m(b) (s = 1 for a donor of unknown mass)
!!   gscl(n) = s(gdon(n)), 1 for the other ghosts.
!! Scaling the conservative ghost state by s scales rho and P (and E) and keeps v and
!! T; sub2_godunov scales the ghost slopes of rho and P by gscl too. The work is
!! O(sub2_nghost) per sub-step, small next to the hydro of the interior.
subroutine sub2_deplete_scale(sind)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind

    integer :: n, b
    real(sub2_dp), dimension(1:64) :: min_b, s

    !$omp single
    associate(g => sub2_array(sind))
    min_b = 0.0D0
    do n=1, sub2_nghost
        b = g%gdon(n)
        if(b == 0) cycle
        min_b(b) = min_b(b) - (g%bflux(n,1) + g%gvn(n)*g%bstate(n,1))
    end do
    do b=1, 64
        s(b) = 1.0D0
        if(g%dep_m(b) > 0.0D0) s(b) = max(0.0D0, min(1.0D0, 1.0D0 - min_b(b)/(sub2_bc_deplete*g%dep_m(b))))
    end do
    do n=1, sub2_nghost
        if(g%gdon(n) > 0) then
            g%gscl(n) = s(g%gdon(n))
        else
            g%gscl(n) = 1.0D0
        end if
    end do
    end associate
    !$omp end single

end subroutine sub2_deplete_scale
!################################################################
!################################################################
!################################################################
!################################################################
!! Hydro update of sub2_array(sind) over dt (no gravity: sub2_kick)
!!   Unsplit MUSCL-Hancock with a Riemann solver (sub2_godunov.f90).
!!   Called inside the parallel region.
subroutine sub2_hydro(sind, dt)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind
    real(sub2_dp), intent(in) :: dt

    if(sind < 1 .or. dt <= 0.0D0) return
    call sub2_godunov(sind, dt)

end subroutine sub2_hydro
!################################################################
!################################################################
!################################################################
!################################################################
!! Accretion onto the host sink over dt (sub2_accretion = 'bondi'), once per sub-step
!!   (called inside the parallel region; the work is in !$omp single: the region holds
!!   ~ 4/3 pi sub2_acc_rcells^3 cells, and the serial sums do not depend on the
!!   number of threads)
!!   Bondi-Hoyle rate as RAMSES grow_bondi / average_density, with the SUB2 cells n of
!!   the accretion region (sub2_acckey, r_n <= sub2_acc_rcells dx) and the kernel
!!   w_n = exp(-r_n^2/r_k^2):
!!     rho   = sum w rho / sum w                         (kernel average)
!!     v     = sum w rho v / sum w rho                   (mass weighted, sink frame
!!                                                        = velocity relative to the sink)
!!     c^2   = sum w rho c_s^2 / sum w rho               (c_s^2 = gamma P/rho)
!!     Mdot  = sub2_acc_alpha 4 pi rho (G M)^2/(c^2 + v^2)^(3/2)
!!   Removal: sub2_acc_frac/sub2_acc_apply with the kernel weight,
!!   dm_n = Mdot dt w_n/sum w, at most a quarter of the cell mass (RAMSES: the density
!!   stays above 3/4 of its value); velocity and specific energy unchanged (as RAMSES
!!   accrete_sink). The removed mass and momentum are summed in acc_m, acc_p.
!!   Kernel width for the next sub-step (RAMSES r2k): r_k = G M/(c^2 + v^2), limited to
!!   [dx/4, sub2_acc_rcells dx/2] (RAMSES: [dx/4, 2 dx] with ir_cloud = 4); the first
!!   sub-step of a grid uses the upper limit.
!!   Not in RAMSES grow_bondi here: the density boost (alpha is a constant), the cap
!!   of v by sigmav_max, the Eddington limit and the radiative efficiency (the sink
!!   gets the removed mass through the feedback, not done yet).
subroutine sub2_accrete(sind, dt)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind
    real(sub2_dp), intent(in) :: dt

    integer :: n, key, rm
    real(sub2_dp) :: gm, gam, smallr, smallp, vol, r2k, rkmax2, w, wsum, wrho, wc2, rho, ek, p
    real(sub2_dp) :: rhom, c2m, v2m, mdot, dm
    real(sub2_dp), dimension(1:3) :: wm, vm
    real(sub2_dp), dimension(1:sub2_nacc) :: frac

    !$omp single
    associate(g => sub2_array(sind), h => sub2_array(sind)%hydro)
    gm     = sub2_ramparam%factG*g%sink_mass
    gam    = sub2_ramparam%gamma
    smallr = sub2_ramparam%smallr
    smallp = sub2_ramparam%smallp
    vol    = sub2_info%dx**3
    rkmax2 = (0.5D0*sub2_acc_rcells*sub2_info%dx)**2
    r2k    = g%acc_r2k
    if(r2k <= 0.0D0) r2k = rkmax2

    if(gm > 0.0D0 .and. dt > 0.0D0 .and. sub2_nacc > 0) then
        !! kernel averages
        wsum = 0.0D0;  wrho = 0.0D0;  wc2 = 0.0D0;  wm = 0.0D0
        do n=1, sub2_nacc
            key  = sub2_acckey(n)
            w    = exp(-sub2_accr2(n)/r2k)
            rho  = max(h(key,1), smallr)
            ek   = 0.5D0*sum(h(key,2:4)**2)/rho
            p    = max((gam - 1.0D0)*(h(key,5) - ek), rho*smallp)
            wsum = wsum + w
            wrho = wrho + w*rho
            wm   = wm + w*(h(key,2:4) - h(key,1)*sub2_pt_vel)
            wc2  = wc2 + w*gam*p
        end do
        rhom = wrho/wsum
        vm   = wm/wrho
        c2m  = wc2/wrho
        v2m  = sum(vm**2)
        mdot = sub2_acc_alpha*4.0D0*acos(-1.0D0)*rhom*gm**2/(c2m + v2m)**1.5D0
        if(g%acc_mdotmax >= 0.0D0) mdot = min(mdot, g%acc_mdotmax)   !! RAMSES limit (Eddington)

        !! removal with the kernel weight
        frac = 0.0D0
        rm = sub2_rm_kernel
        call sub2_acc_frac(sind, rm, mdot*dt, huge(1.0D0), r2k, frac)
        call sub2_acc_apply(sind, frac, dm)

        g%acc_mdot = mdot
        g%acc_rho  = rhom
        g%acc_c2   = c2m
        g%acc_v2   = v2m
        g%acc_r2k  = min(max((gm/(c2m + v2m))**2, (0.25D0*sub2_info%dx)**2), rkmax2)
    else
        g%acc_mdot = 0.0D0
    end if
    end associate
    !$omp end single

end subroutine sub2_accrete
!################################################################
!################################################################
!################################################################
!################################################################
!! Removal fractions of the accretion cells for the mass mdt = Mdot dt of a rate-based
!! model (scheme rm: sub2_rm_kernel, sub2_rm_uniform, sub2_rm_mass), added to frac(n) (fraction of cell n). Region:
!! the cells n of sub2_acckey with r_n^2 < r2max; sums over all of them (density at
!! least smallr), cells at smallr give nothing:
!!   kernel : dm_n = mdt w_n/sum w, w_n = exp(-r_n^2/r2k)
!!   uniform: dm_n = mdt/N
!!   mass   : dm_n = f m_n, f = mdt/M
!! at most a quarter of the cell (the excess is not taken). Called inside !$omp single.
subroutine sub2_acc_frac(sind, rm, mdt, r2max, r2k, frac)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind, rm
    real(sub2_dp), intent(in) :: mdt, r2max, r2k
    real(sub2_dp), dimension(1:sub2_nacc), intent(inout) :: frac

    integer :: n
    real(sub2_dp) :: smallr, vol, rho, ws

    if(mdt <= 0.0D0) return
    associate(h => sub2_array(sind)%hydro)
    smallr = sub2_ramparam%smallr
    vol    = sub2_info%dx**3
    ws = 0.0D0
    do n=1, sub2_nacc
        if(sub2_accr2(n) >= r2max) cycle
        ws = ws + acc_w(n)
    end do
    if(ws > 0.0D0) then
        do n=1, sub2_nacc
            if(sub2_accr2(n) >= r2max) cycle
            rho = h(sub2_acckey(n),1)
            if(rho <= smallr) cycle
            if(rm == sub2_rm_kernel .or. rm == sub2_rm_uniform) then
                frac(n) = frac(n) + min(mdt*acc_w(n)/ws, 0.25D0*rho*vol)/(rho*vol)
            else
                frac(n) = frac(n) + min(mdt/(ws*vol), 0.25D0)
            end if
        end do
    end if
    end associate

contains
    real(sub2_dp) function acc_w(m)
        integer, intent(in) :: m
        select case(rm)
        case(sub2_rm_kernel)
            acc_w = exp(-sub2_accr2(m)/r2k)
        case(sub2_rm_uniform)
            acc_w = 1.0D0
        case default
            acc_w = max(sub2_array(sind)%hydro(sub2_acckey(m),1), sub2_ramparam%smallr)
        end select
    end function acc_w

end subroutine sub2_acc_frac
!################################################################
!################################################################
!################################################################
!################################################################
!! Take the fraction frac(n) of every accretion cell n (velocity and specific energy
!! kept, as RAMSES accrete_sink): the cell is scaled by (1 - frac); mass and momentum
!! are summed in acc_m, acc_p and split over the RAMSES cells the cell overlaps (acc_dmbin,
!! acc_dpbin; sub2_keysplit, the shares of the restriction), so that RAMSES takes them
!! from those cells. dmtot: the mass taken.
!! Called inside !$omp single.
subroutine sub2_acc_apply(sind, frac, dmtot)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind
    real(sub2_dp), dimension(1:sub2_nacc), intent(in) :: frac
    real(sub2_dp), intent(out) :: dmtot

    integer :: n, key, j, nw
    integer, dimension(1:8) :: bw
    real(sub2_dp), dimension(1:8) :: ww
    real(sub2_dp) :: smallr, vol, rho, fac, dm
    real(sub2_dp), dimension(1:3) :: vs, dpm, r

    associate(g => sub2_array(sind), h => sub2_array(sind)%hydro)
    smallr = sub2_ramparam%smallr
    vol    = sub2_info%dx**3
    dmtot  = 0.0D0
    !! velocity of the accreting sink in the grid frame (satellite: sub2_pt_vel); the cell
    !! offsets sub2_accoff are from that sink (host: the grid centre)
    if(sub2_pt_on) then
        vs = sub2_pt_vel
    else
        vs = sub2_sinkarray(g%sink_ind)%sink_vel - g%vframe
    end if
    do n=1, sub2_nacc
        fac = frac(n)
        if(fac <= 0.0D0) cycle
        key = sub2_acckey(n)
        rho = h(key,1)
        if(rho <= smallr) cycle
        dm  = fac*rho*vol
        g%acc_p = g%acc_p + fac*h(key,2:4)*vol
        g%acc_m = g%acc_m + dm
        dmtot   = dmtot + dm
        call sub2_keysplit(sind, key, bw, ww, nw)   !! RAMSES cells of the removed gas
        do j=1, nw
            g%acc_dmbin(bw(j))   = g%acc_dmbin(bw(j)) + ww(j)*dm
            g%acc_dpbin(:,bw(j)) = g%acc_dpbin(:,bw(j)) + ww(j)*fac*h(key,2:4)*vol
        end do
        !! angular momentum of the accreted gas about the sink (jsink)
        dpm = fac*h(key,2:4)*vol - dm*vs
        r   = sub2_accoff(:,n)
        g%acc_jg(1) = g%acc_jg(1) + r(2)*dpm(3) - r(3)*dpm(2)
        g%acc_jg(2) = g%acc_jg(2) + r(3)*dpm(1) - r(1)*dpm(3)
        g%acc_jg(3) = g%acc_jg(3) + r(1)*dpm(2) - r(2)*dpm(1)
        h(key,1:5) = (1.0D0 - fac)*h(key,1:5)
    end do
    end associate

end subroutine sub2_acc_apply
!################################################################
!################################################################
!################################################################
!################################################################
!! Accretion onto the host sink over dt (sub2_accretion = 'auto'), once per sub-step.
!! The regime follows q = r_B/dx (dx = SUB2 cell):
!!   ambient state : shell 2 dx < r <= 4 dx around the sink (outside the accretion
!!                   region for small r_B): rho_s (volume average), c_s^2 and v_s
!!                   (mass weighted, v relative to the sink), r_B = G M/(c_s^2 + v_s^2);
!!                   for r_B < 2 dx converted to the ambient (infinity) state with the
!!                   hydrostatic outer Bondi profile (Bernoulli), iterated with r_B
!!   (a) q < 1.5, r_B not resolved: sub-grid Bondi rate
!!         Mdot_a = sub2_acc_alpha 4 pi lambda(gamma) rho_s (G M)^2/(c_s^2 + v_s^2)^(3/2)
!!       (lambda = 1/4 (2/(5-3 gamma))^((5-3 gamma)/(2 (gamma-1))): e^1.5/4 for
!!       gamma -> 1, 1/4 for 5/3), taken from the cells within dx of the sink
!!       in proportion to their mass
!!   (b, c) q >= 1.5, r_B resolved or larger than the box: flow-limited sink. Inside
!!       r_acc = min(max(r_B/2, 2 dx), sub2_acc_rcells dx) a cell gives the fraction
!!       min(1/4, dt/t_ff), t_ff = (r^3/G M)^(1/2), if its gas falls in (v_r < 0), is
!!       bound (v^2/2 + c_s^2 - G M/r < 0) and has j = |r x v| < (G M r_acc)^(1/2)
!!       (the rest stays, e.g. as a disc). No rate formula: the rate is the inflow.
!!   switch at q = 1.5: (a) below, (b, c) above (test 10: both give the Bondi rate
!!   to 3% near the switch; a blend over-accretes).
!! Then the removal is limited by acc_mdotmax (Eddington, from RAMSES) and to a
!! quarter of a cell per sub-step. Bookkeeping as sub2_accrete: acc_m, acc_p,
!! acc_dmbin; acc_mdot = removed mass/dt, acc_rho, acc_c2, acc_v2 = ambient state,
!! acc_r2k = r_acc^2 (diagnostic). Serial (!$omp single), as sub2_accrete.
subroutine sub2_accrete_auto(sind, dt)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind
    real(sub2_dp), intent(in) :: dt

    integer :: n, key, it, nsh, rm
    real(sub2_dp) :: gm, gam, smallr, smallp, vol, dx, rho, ek, p, c2, r, r2
    real(sub2_dp) :: ms, rhos, c2s, v2s, rb, q, w, racc, lam, mdota
    real(sub2_dp) :: sy, sm, sc, tt
    real(sub2_dp) :: vr, ebind, jj, tff, dmtot, scal
    real(sub2_dp), dimension(1:3) :: ps, v, x
    real(sub2_dp), dimension(1:sub2_nacc) :: frac

    !$omp single
    associate(g => sub2_array(sind), h => sub2_array(sind)%hydro)
    gm     = sub2_ramparam%factG*g%sink_mass
    gam    = sub2_ramparam%gamma
    smallr = sub2_ramparam%smallr
    smallp = sub2_ramparam%smallp
    dx     = sub2_info%dx
    vol    = dx**3
    g%acc_mdot = 0.0D0

    if(gm > 0.0D0 .and. dt > 0.0D0 .and. sub2_nacc > 0) then
        !! ambient state in the shell 2 dx < r <= 4 dx
        ms = 0.0D0;  nsh = 0;  rhos = 0.0D0;  c2s = 0.0D0;  ps = 0.0D0
        do n=1, sub2_nacc
            if(sub2_accr2(n) <= 4.0D0*dx*dx .or. sub2_accr2(n) > 16.0D0*dx*dx) cycle
            key  = sub2_acckey(n)
            rho  = max(h(key,1), smallr)
            ek   = 0.5D0*sum(h(key,2:4)**2)/rho
            p    = max((gam - 1.0D0)*(h(key,5) - ek), rho*smallp)
            nsh  = nsh + 1
            rhos = rhos + rho
            ms   = ms + rho
            c2s  = c2s + gam*p
            ps   = ps + h(key,2:4) - h(key,1)*sub2_pt_vel
        end do
        rhos = rhos/dble(nsh)
        c2s  = c2s/ms
        v2s  = sum((ps/ms)**2)
        rb   = gm/(c2s + v2s)
        !! r_B < 2 dx: the shell lies in the outer, nearly hydrostatic part of the Bondi
        !! flow, rho = rho_inf T^(1/(gamma-1)) and c^2 = c_inf^2 T, T = 1 + (gamma-1) r_B/r
        !! (Bernoulli, v^2 neglected; exp(r_B/r) for gamma -> 1): convert the shell to the
        !! ambient state rho_inf, c_inf^2 and r_B, iterated
        if(rb < 2.0D0*dx) then
            do it=1, 4
                sy = 0.0D0;  sm = 0.0D0;  sc = 0.0D0
                do n=1, sub2_nacc
                    if(sub2_accr2(n) <= 4.0D0*dx*dx .or. sub2_accr2(n) > 16.0D0*dx*dx) cycle
                    key = sub2_acckey(n)
                    rho = max(h(key,1), smallr)
                    ek  = 0.5D0*sum(h(key,2:4)**2)/rho
                    p   = max((gam - 1.0D0)*(h(key,5) - ek), rho*smallp)
                    r   = sqrt(sub2_accr2(n))
                    tt  = 1.0D0 + (gam - 1.0D0)*rb/r
                    if(gam - 1.0D0 < 1.0D-6) then
                        sy = sy + exp(rb/r)
                    else
                        sy = sy + tt**(1.0D0/(gam - 1.0D0))
                    end if
                    sm = sm + rho
                    sc = sc + gam*p/tt
                end do
                rhos = sm/sy
                c2s  = sc/sm
                rb   = gm/(c2s + v2s)
            end do
        end if
        q    = rb/dx
        !! regime switch at q = 1.5 (both give the Bondi rate near it; a linear blend
        !! over-accretes, since the flow-limited part takes the whole inflow at any weight)
        w    = 0.0D0
        if(q >= 1.5D0) w = 1.0D0
        racc = min(max(0.5D0*rb, 2.0D0*dx), sub2_acc_rcells*dx)
        frac = 0.0D0

        !! (a) sub-grid Bondi, from the cells within dx of the sink
        if(w < 1.0D0) then
            if(abs(5.0D0 - 3.0D0*gam) < 1.0D-6) then
                lam = 0.25D0
            else if(gam - 1.0D0 < 1.0D-6) then
                lam = 0.25D0*exp(1.5D0)
            else
                lam = 0.25D0*(2.0D0/(5.0D0 - 3.0D0*gam))**((5.0D0 - 3.0D0*gam)/(2.0D0*(gam - 1.0D0)))
            end if
            mdota = sub2_acc_alpha*4.0D0*acos(-1.0D0)*lam*rhos*gm**2/(c2s + v2s)**1.5D0
            !! removal in proportion to the mass
            rm = sub2_rm_mass
            call sub2_acc_frac(sind, rm, (1.0D0 - w)*mdota*dt, dx*dx, 0.25D0*dx*dx, frac)
        end if

        !! (b, c) flow-limited sink inside r_acc
        if(w > 0.0D0) then
            do n=1, sub2_nacc
                r2 = sub2_accr2(n)
                if(r2 > racc*racc) cycle
                key = sub2_acckey(n)
                rho = h(key,1)
                if(rho <= smallr) cycle
                v   = h(key,2:4)/rho
                p   = max((gam - 1.0D0)*(h(key,5) - 0.5D0*rho*sum(v**2)), rho*smallp)
                v   = v - sub2_pt_vel               !! relative to the accretion point
                x   = sub2_accoff(:,n)
                r   = max(sqrt(r2), 0.5D0*dx)
                vr  = sum(v*x)/r
                if(vr >= 0.0D0) cycle
                ek  = 0.5D0*sum(v**2)
                c2  = gam*p/rho
                ebind = ek + c2 - gm/r
                if(ebind >= 0.0D0) cycle
                jj  = sqrt((x(2)*v(3) - x(3)*v(2))**2 + (x(3)*v(1) - x(1)*v(3))**2 + (x(1)*v(2) - x(2)*v(1))**2)
                if(jj >= sqrt(gm*racc)) cycle
                tff = sqrt(r**3/gm)
                frac(n) = frac(n) + w*min(0.25D0, dt/tff)
            end do
        end if

        !! limits: a quarter of a cell, and the RAMSES rate limit
        dmtot = 0.0D0
        do n=1, sub2_nacc
            frac(n) = min(frac(n), 0.25D0)
            if(frac(n) > 0.0D0) dmtot = dmtot + frac(n)*max(h(sub2_acckey(n),1), 0.0D0)*vol
        end do
        scal = 1.0D0
        if(g%acc_mdotmax >= 0.0D0 .and. dmtot > g%acc_mdotmax*dt) then
            scal = 0.0D0
            if(dmtot > 0.0D0) scal = g%acc_mdotmax*dt/dmtot
        end if

        !! removal (velocity and specific energy kept), binned by RAMSES cell
        frac = scal*frac
        call sub2_acc_apply(sind, frac, dmtot)

        g%acc_mdot = dmtot/dt
        g%acc_rho  = rhos
        g%acc_c2   = c2s
        g%acc_v2   = v2s
        g%acc_r2k  = racc*racc
    end if
    end associate
    !$omp end single

end subroutine sub2_accrete_auto
!################################################################
!################################################################
!################################################################
!################################################################
!! Accretion onto the host sink over dt (sub2_accretion = 'kang25'), once per sub-step:
!! the sink accretion of Kang et al. (2025, A&A 693, A149; Sect. 2.2.2 and App. A.1.2,
!! after Bleuler & Teyssier 2014 and Krumholz et al. 2004) on the SUB2 cells.
!!   accretion zone: the cells n with r_n <= r_acc = sub2_acc_rcells dx (the paper:
!!     2 dx_min; sub2_acckey); c_s^2 and v (relative to the sink) mass weighted over it
!!     (not stated in the paper: as RAMSES compute_accretion_rate)
!!   switch: flux scheme if r_sonic = G M_sink/(2 c_s^2) > r_acc, else Bondi-Hoyle
!!   (flux) Eq. (11): Mdot = - (net mass flux out of the zone) = - sum over the faces
!!     between a zone cell and a cell outside it of rho v . n_out dx^2, with the mean of
!!     the two cells (the paper: "the inflowing mass flux at the boundary"; clipped at 0,
!!     not stated in the paper)
!!   (Bondi-Hoyle) Eq. (10) without lambda: Mdot = sub2_acc_alpha 4 pi rho_k (G M)^2/
!!     (c_s^2 + v^2)^(3/2), M = M_sink + M_gas(zone) (App. A.1.2), rho_k the mean with
!!     the kernel exp(-r^2/r_k^2) of Krumholz et al. (2004): r_k = r_BH = G M/(c_s^2 + v^2)
!!     limited to [dx/4, r_acc/2]; sub2_acc_rhoinf: rho_k/alpha(r_acc/r_BH), alpha the
!!     isothermal Bondi density rho/rho_inf (Krumholz et al. 2004, as RAMSES bondi_alpha)
!!   removal (not stated in the paper): the same fraction of every zone cell,
!!     dm_n = f m_n, f = min(Mdot dt/M_gas(zone), 1/4) per sub-step, velocity and
!!     specific energy kept; the RAMSES rate limit (acc_mdotmax, Eddington) applies to Mdot.
!!   The paper's time step limit (no doubling of the sink mass in one fine step) is not
!!   applied: the quarter-cell cap per sub-step limits the removal instead.
!! Bookkeeping as sub2_accrete: acc_m, acc_p, acc_dmbin; acc_mdot = Mdot of the formula,
!! acc_rho = rho_k (flux scheme: volume mean of the zone), acc_c2, acc_v2 = zone means,
!! acc_r2k = r_k^2 (flux scheme: -r_acc^2, i.e. negative marks the flux scheme).
!! Serial (!$omp single), as sub2_accrete.
subroutine sub2_accrete_kang25(sind, dt)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind
    real(sub2_dp), intent(in) :: dt

    integer :: n, key, nb, d, s, i, j, k, nz, rm
    integer, dimension(1:3) :: e
    real(sub2_dp) :: gms, gmt, gam, smallr, smallp, vol, dx, racc, racc2, rho, ek, p
    real(sub2_dp) :: mg, wc2, c2m, v2m, rson, fout, mdot, rbh, rk, w, wsum, wrho, rhok, dm
    real(sub2_dp), dimension(1:3) :: pm
    real(sub2_dp), dimension(1:sub2_nacc) :: frac
    real(sub2_dp), external :: sub2_bondi_alpha
    real(sub2_dp), external :: sub2_ptdist2
    logical :: lflux

    !$omp single
    associate(g => sub2_array(sind), h => sub2_array(sind)%hydro)
    gms    = sub2_ramparam%factG*g%sink_mass
    gam    = sub2_ramparam%gamma
    smallr = sub2_ramparam%smallr
    smallp = sub2_ramparam%smallp
    dx     = sub2_info%dx
    vol    = dx**3
    racc   = sub2_acc_rcells*dx
    racc2  = racc*racc
    g%acc_mdot = 0.0D0

    if(gms > 0.0D0 .and. dt > 0.0D0 .and. sub2_nacc > 0) then
        !! zone means: c_s^2 and v mass weighted, gas mass
        mg = 0.0D0;  wc2 = 0.0D0;  pm = 0.0D0;  nz = 0
        do n=1, sub2_nacc
            key = sub2_acckey(n)
            rho = max(h(key,1), smallr)
            ek  = 0.5D0*sum(h(key,2:4)**2)/rho
            p   = max((gam - 1.0D0)*(h(key,5) - ek), rho*smallp)
            mg  = mg + rho
            wc2 = wc2 + gam*p
            pm  = pm + h(key,2:4) - h(key,1)*sub2_pt_vel
            nz  = nz + 1
        end do
        c2m  = wc2/mg
        v2m  = sum((pm/mg)**2)
        rson = gms/(2.0D0*c2m)
        lflux = rson > racc

        if(lflux) then
            !! (flux) net mass flux through the faces of the zone boundary
            fout = 0.0D0
            do n=1, sub2_nacc
                key = sub2_acckey(n)
                i = sub2_key1tox(key);  j = sub2_key1toy(key);  k = sub2_key1toz(key)
                do d=1, 3
                    do s=-1, 1, 2
                        e = 0;  e(d) = s
                        nb = sub2_keynto1(i+e(1), j+e(2), k+e(3))
                        if(sub2_ptdist2(nb) <= racc2) cycle
                        fout = fout + dble(s)*0.5D0*(h(key,1+d) + h(nb,1+d) &
                            & - (h(key,1) + h(nb,1))*sub2_pt_vel(d))*dx*dx
                    end do
                end do
            end do
            mdot = max(-fout, 0.0D0)
            rhok = mg/dble(nz)
            rk   = -racc
        else
            !! (Bondi-Hoyle) Krumholz kernel density, M = M_sink + M_gas(zone)
            gmt = sub2_ramparam%factG*(g%sink_mass + mg*vol)
            rbh = gmt/(c2m + v2m)
            rk  = min(max(rbh, 0.25D0*dx), 0.5D0*racc)
            wsum = 0.0D0;  wrho = 0.0D0
            do n=1, sub2_nacc
                w    = exp(-sub2_accr2(n)/(rk*rk))
                wsum = wsum + w
                wrho = wrho + w*max(h(sub2_acckey(n),1), smallr)
            end do
            rhok = wrho/wsum
            if(sub2_acc_rhoinf) rhok = rhok/sub2_bondi_alpha(racc/rbh)
            mdot = sub2_acc_alpha*4.0D0*acos(-1.0D0)*rhok*gmt**2/(c2m + v2m)**1.5D0
        end if
        if(g%acc_mdotmax >= 0.0D0) mdot = min(mdot, g%acc_mdotmax)   !! RAMSES limit (Eddington)

        !! removal: the same fraction of every zone cell (the cells that receive the
        !! inflow give it up; equal amounts per cell let gas pile up in the central cells
        !! once the outer ones reach the 1/4 cap)
        frac = 0.0D0
        rm = sub2_rm_mass
        if(lflux) then
            call sub2_acc_frac(sind, rm, mdot*dt, huge(1.0D0), (0.5D0*racc)**2, frac)
        else
            call sub2_acc_frac(sind, rm, mdot*dt, huge(1.0D0), rk*rk, frac)
        end if
        call sub2_acc_apply(sind, frac, dm)

        g%acc_mdot = mdot
        g%acc_rho  = rhok
        g%acc_c2   = c2m
        g%acc_v2   = v2m
        g%acc_r2k  = sign(rk*rk, rk)
    end if
    end associate
    !$omp end single

end subroutine sub2_accrete_kang25
!################################################################
!################################################################
!################################################################
!################################################################
!! Isothermal transonic Bondi flow (lambda = e^1.5/4) at x = r/r_BH: rho/rho_inf = y,
!! from u^2/2 + ln(lambda/(u x^2)) - 1/x = 0 (u = |v|/c; subsonic for x > 1/2),
!! bisection in ln u
real(kind(1.0D0)) function sub2_bondi_alpha(xx)
    implicit none
    integer, parameter :: sub2_dp = kind(1.0D0)
    real(sub2_dp), intent(in) :: xx
    real(sub2_dp) :: lam, a, bb, m, fa, fm, u
    integer :: it
    lam = 0.25D0*exp(1.5D0)
    if(xx > 0.5D0) then
        a = -40.0D0;  bb = 0.0D0
    else
        a = 0.0D0;    bb = 20.0D0
    end if
    fa = 0.5D0*exp(2.0D0*a) + log(lam/(xx*xx)) - a - 1.0D0/xx
    do it=1, 100
        m  = 0.5D0*(a + bb)
        fm = 0.5D0*exp(2.0D0*m) + log(lam/(xx*xx)) - m - 1.0D0/xx
        if((fm > 0.0D0) .eqv. (fa > 0.0D0)) then
            a = m;  fa = fm
        else
            bb = m
        end if
    end do
    u = exp(0.5D0*(a + bb))
    sub2_bondi_alpha = lam/(u*xx*xx)
end function sub2_bondi_alpha
!################################################################
!################################################################
!################################################################
!################################################################
!! Accretion onto the host sink over dt (sub2_accretion = 'custom'), once per sub-step,
!! from four choices (sub2_parameters):
!!   (1) zone r <= r_acc (sub2_acc_radius): fixed sub2_acc_rcells dx, or
!!       min(max(r_B/2, 2 dx), sub2_acc_rcells dx) with r_B from the state measured in
!!       the largest zone with M_sink
!!   (2) state rho, c^2, v (sub2_acc_sample): kernel (as bondi), zone (as kang25) or
!!       shell (as auto); M = M_sink (+ M_gas(zone) with sub2_acc_mgas)
!!   (3) rate (sub2_acc_rate): bhl (lambda, rhoinf, alpha options), flux (net inflow
!!       through the zone faces) or sonic (flux if G M_sink/(2 c^2) > r_acc, else bhl)
!!   (4) removal (sub2_acc_removal): kernel, uniform or mass over the zone (sub2_acc_frac)
!! then the RAMSES rate limit (acc_mdotmax, Eddington) on Mdot. bondi = fixed + kernel +
!! bhl + kernel; kang25 = fixed + zone + sonic + mass with sub2_acc_mgas.
!! Bookkeeping as sub2_accrete; acc_r2k: kernel width^2 of the next sub-step (sample
!! kernel), else r_k^2, or -r_acc^2 when the flux rate was used.
!! Serial (!$omp single), as sub2_accrete.
subroutine sub2_accrete_custom(sind, dt)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind
    real(sub2_dp), intent(in) :: dt

    integer :: n, key, nb, d, s, i, j, k, it
    integer, dimension(1:3) :: e
    real(sub2_dp) :: gms, gm, gam, smallr, smallp, vol, dx, racc, racc2, mg, rho, ek, p
    real(sub2_dp) :: rhos, c2s, v2s, r2k, r2kn, rbh, lam, mdot, fout, dm
    real(sub2_dp), dimension(1:sub2_nacc) :: frac
    real(sub2_dp), external :: sub2_bondi_alpha
    real(sub2_dp), external :: sub2_ptdist2
    logical :: lflux

    !$omp single
    associate(g => sub2_array(sind), h => sub2_array(sind)%hydro)
    gms    = sub2_ramparam%factG*g%sink_mass
    gam    = sub2_ramparam%gamma
    smallr = sub2_ramparam%smallr
    smallp = sub2_ramparam%smallp
    dx     = sub2_info%dx
    vol    = dx**3
    g%acc_mdot = 0.0D0

    if(gms > 0.0D0 .and. dt > 0.0D0 .and. sub2_nacc > 0) then
        !! (1) zone
        racc = sub2_acc_rcells*dx
        if(sub2_acc_rad == sub2_ar_bondi) then
            call measure(racc*racc, gms)
            racc = min(max(0.5D0*gms/(c2s + v2s), 2.0D0*dx), sub2_acc_rcells*dx)
        end if
        racc2 = racc*racc*(1.0D0 + 1.0D-12)
        mg = 0.0D0
        do n=1, sub2_nacc
            if(sub2_accr2(n) <= racc2) mg = mg + max(h(sub2_acckey(n),1), smallr)
        end do
        gm = gms
        if(sub2_acc_mgas) gm = sub2_ramparam%factG*(g%sink_mass + mg*vol)

        !! (2) state
        call measure(racc2, gm)

        !! (3) rate
        lflux = sub2_acc_rt == sub2_at_flux .or. &
            & (sub2_acc_rt == sub2_at_sonic .and. gms/(2.0D0*c2s) > racc)
        if(lflux) then
            fout = 0.0D0
            do n=1, sub2_nacc
                if(sub2_accr2(n) > racc2) cycle
                key = sub2_acckey(n)
                i = sub2_key1tox(key);  j = sub2_key1toy(key);  k = sub2_key1toz(key)
                do d=1, 3
                    do s=-1, 1, 2
                        e = 0;  e(d) = s
                        nb = sub2_keynto1(i+e(1), j+e(2), k+e(3))
                        if(sub2_ptdist2(nb) <= racc2) cycle
                        fout = fout + dble(s)*0.5D0*(h(key,1+d) + h(nb,1+d) &
                            & - (h(key,1) + h(nb,1))*sub2_pt_vel(d))*dx*dx
                    end do
                end do
            end do
            mdot = max(-fout, 0.0D0)
        else
            rho = rhos
            rbh = gm/(c2s + v2s)
            if(sub2_acc_rhoinf) rho = rho/sub2_bondi_alpha(racc/rbh)
            lam = 1.0D0
            if(sub2_acc_lambda) then
                if(abs(5.0D0 - 3.0D0*gam) < 1.0D-6) then
                    lam = 0.25D0
                else if(gam - 1.0D0 < 1.0D-6) then
                    lam = 0.25D0*exp(1.5D0)
                else
                    lam = 0.25D0*(2.0D0/(5.0D0 - 3.0D0*gam))**((5.0D0 - 3.0D0*gam)/(2.0D0*(gam - 1.0D0)))
                end if
            end if
            mdot = sub2_acc_alpha*4.0D0*acos(-1.0D0)*lam*rho*gm**2/(c2s + v2s)**1.5D0
        end if
        if(g%acc_mdotmax >= 0.0D0) mdot = min(mdot, g%acc_mdotmax)   !! RAMSES limit (Eddington)

        !! (4) removal: kernel width of the sample (r_acc/2 for the flux rate and the shell)
        if(lflux .or. sub2_acc_smp == sub2_as_shell) r2k = 0.25D0*racc*racc
        frac = 0.0D0
        call sub2_acc_frac(sind, sub2_acc_rmode, mdot*dt, racc2, r2k, frac)
        call sub2_acc_apply(sind, frac, dm)

        g%acc_mdot = mdot
        g%acc_rho  = rhos
        g%acc_c2   = c2s
        g%acc_v2   = v2s
        if(sub2_acc_smp == sub2_as_kernel) then
            g%acc_r2k = r2kn
        else if(lflux) then
            g%acc_r2k = -racc*racc
        else
            g%acc_r2k = r2k
        end if
    end if
    end associate
    !$omp end single

contains
    !! rhos, c2s, v2s of the cells with r^2 <= r2max (sample kernel, zone) or of the
    !! shell 2 dx < r <= 4 dx (sample shell), with G M = gmm; r2k: kernel width^2 used,
    !! r2kn: kernel width^2 of the next sub-step (sample kernel)
    subroutine measure(r2max, gmm)
        real(sub2_dp), intent(in) :: r2max, gmm
        real(sub2_dp) :: w, ws, wr, wc, mz, rk, rk2max, sy, sm, sc, tt, r, rb
        real(sub2_dp), dimension(1:3) :: wm
        integer :: nsh
        associate(hh => sub2_array(sind)%hydro)
        rk2max = 0.25D0*r2max
        select case(sub2_acc_smp)
        case(sub2_as_kernel)
            r2k = sub2_array(sind)%acc_r2k
            if(r2k <= 0.0D0) r2k = rk2max
            ws = 0.0D0;  wr = 0.0D0;  wc = 0.0D0;  wm = 0.0D0
            do n=1, sub2_nacc
                if(sub2_accr2(n) > r2max) cycle
                key = sub2_acckey(n)
                w   = exp(-sub2_accr2(n)/r2k)
                rho = max(hh(key,1), smallr)
                ek  = 0.5D0*sum(hh(key,2:4)**2)/rho
                p   = max((gam - 1.0D0)*(hh(key,5) - ek), rho*smallp)
                ws  = ws + w
                wr  = wr + w*rho
                wm  = wm + w*(hh(key,2:4) - hh(key,1)*sub2_pt_vel)
                wc  = wc + w*gam*p
            end do
            rhos = wr/ws
            c2s  = wc/wr
            v2s  = sum((wm/wr)**2)
            r2kn = min(max((gmm/(c2s + v2s))**2, (0.25D0*dx)**2), rk2max)
        case(sub2_as_zone)
            mz = 0.0D0;  wc = 0.0D0;  wm = 0.0D0
            do n=1, sub2_nacc
                if(sub2_accr2(n) > r2max) cycle
                key = sub2_acckey(n)
                rho = max(hh(key,1), smallr)
                ek  = 0.5D0*sum(hh(key,2:4)**2)/rho
                p   = max((gam - 1.0D0)*(hh(key,5) - ek), rho*smallp)
                mz  = mz + rho
                wc  = wc + gam*p
                wm  = wm + hh(key,2:4) - hh(key,1)*sub2_pt_vel
            end do
            c2s = wc/mz
            v2s = sum((wm/mz)**2)
            rk  = min(max(gmm/(c2s + v2s), 0.25D0*dx), sqrt(rk2max))
            r2k = rk*rk
            ws = 0.0D0;  wr = 0.0D0
            do n=1, sub2_nacc
                if(sub2_accr2(n) > r2max) cycle
                w  = exp(-sub2_accr2(n)/r2k)
                ws = ws + w
                wr = wr + w*max(hh(sub2_acckey(n),1), smallr)
            end do
            rhos = wr/ws
        case default
            mz = 0.0D0;  nsh = 0;  wr = 0.0D0;  wc = 0.0D0;  wm = 0.0D0
            do n=1, sub2_nacc
                if(sub2_accr2(n) <= 4.0D0*dx*dx .or. sub2_accr2(n) > 16.0D0*dx*dx) cycle
                key = sub2_acckey(n)
                rho = max(hh(key,1), smallr)
                ek  = 0.5D0*sum(hh(key,2:4)**2)/rho
                p   = max((gam - 1.0D0)*(hh(key,5) - ek), rho*smallp)
                nsh = nsh + 1
                wr  = wr + rho
                mz  = mz + rho
                wc  = wc + gam*p
                wm  = wm + hh(key,2:4) - hh(key,1)*sub2_pt_vel
            end do
            rhos = wr/dble(nsh)
            c2s  = wc/mz
            v2s  = sum((wm/mz)**2)
            rb   = gmm/(c2s + v2s)
            if(rb < 2.0D0*dx) then
                do it=1, 4
                    sy = 0.0D0;  sm = 0.0D0;  sc = 0.0D0
                    do n=1, sub2_nacc
                        if(sub2_accr2(n) <= 4.0D0*dx*dx .or. sub2_accr2(n) > 16.0D0*dx*dx) cycle
                        key = sub2_acckey(n)
                        rho = max(hh(key,1), smallr)
                        ek  = 0.5D0*sum(hh(key,2:4)**2)/rho
                        p   = max((gam - 1.0D0)*(hh(key,5) - ek), rho*smallp)
                        r   = sqrt(sub2_accr2(n))
                        tt  = 1.0D0 + (gam - 1.0D0)*rb/r
                        if(gam - 1.0D0 < 1.0D-6) then
                            sy = sy + exp(rb/r)
                        else
                            sy = sy + tt**(1.0D0/(gam - 1.0D0))
                        end if
                        sm = sm + rho
                        sc = sc + gam*p/tt
                    end do
                    rhos = sm/sy
                    c2s  = sc/sm
                    rb   = gmm/(c2s + v2s)
                end do
            end if
            r2k = rk2max
        end select
        end associate
    end subroutine measure

end subroutine sub2_accrete_custom
!################################################################
!################################################################
!################################################################
!################################################################
!! AGN feedback of the host sink (sub2_fb_on: RAMSES sink_AGN and SUB2 accretion),
!! every sub-step after the accretion. The energy comes from the mass accreted in the
!! sub-step, with the model of RAMSES AGN_feedback/AGN_blast:
!!   dM_BH = (1 - eps_r) dm,  eps_r = eps_sink (spin_bh) or 0.1, times X/X_floor below
!!   X_floor with mad_jet; X = Mdot/Mdot_Edd of the last fine step (fb_x)
!!   thermal (X >= X_floor): E = eAGN_T eps_r dM_BH c^2 is added to fb_ewait and released
!!     when it heats the gas of the sphere r <= r_fb above TAGN, as energy per mass
!!   jet (X < X_floor): E = eAGN_K eps_r dM_BH c^2 (mad_jet: the McKinney et al. 2012
!!     efficiency) and dM_BH are added to fb_ejet, fb_mjet; when fb_mjet/(M - fb_mjet) >=
!!     jetfrac the mass m = min(mloadAGN fb_mjet, M(r <= r_fb)/4) is taken from the gas
!!     of the sphere r <= r_fb, the same fraction of every cell (velocity and internal
!!     energy per volume kept, as RAMSES in the sink cell) and put into the cylinder
!!     |z| <= r_fb, R <= r_fb along the axis (spin or gas angular momentum) with the
!!     velocity +-u_jet z (+ sink velocity), u_jet = sqrt(2 f_ekAGN E/m), shared by mass:
!!     weight rho exp(-R^2/(2 r_fb^2)), so every cell of the cylinder gets the same
!!     fraction of its mass and the same velocity kick (a volume weight would give the
!!     nearly empty cells the jet speed, which then sets the sub-step); (1 - f_ekAGN) E
!!     heats the cylinder (per mass). As in RAMSES AGN_blast the total energy of a cell
!!     gains the jet kinetic energy and the heating, so the kinetic energy that the
!!     mixing with the cell gas does not keep heats it. No axis: all thermal in the
!!     sphere.
!!   With sub2_nsub_cap > 0 only the accreted mass that sub2_dtcap_update assumed for
!!   the fine step gives energy (fb_mbud); the rest waits in fb_mdef for the next one.
!!   A cell is heated at most to T2maxAGN; the rest is held back in fb_esave, released
!!   first in the next sub-step (thermal), and the accretion stops while it is > 0 (as
!!   RAMSES Esave).
!! The changes of mass, momentum and energy are summed per RAMSES cell (fb_du, grid
!! frame; a cell across a RAMSES face split by the overlap, sub2_keysplit), which RAMSES adds to the same cells (sub2_acc_handover, accrete_sub2), so
!! both codes get the same source. Serial (!$omp single), as the accretion.
subroutine sub2_feedback(sind, dt)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind
    real(sub2_dp), intent(in) :: dt

    integer :: k, n
    real(sub2_dp) :: dm, dmbh, x, eps, c2l, gam, smallr, vol, dx, mfb, e, tb, ej, mtot
    real(sub2_dp), dimension(1:3) :: jhl              !! jhl: jet axis for gload
    logical :: saved

    !$omp single
    associate(g => sub2_array(sind), h => sub2_array(sind)%hydro)
    k      = g%sink_ind
    gam    = sub2_ramparam%gamma
    smallr = sub2_ramparam%smallr
    dx     = sub2_info%dx
    vol    = dx**3
    c2l    = sub2_ramparam%clight**2
    dm     = max(g%acc_m - g%fb_mprev, 0.0D0)
    g%fb_mprev = g%acc_m
    !! budget of the fine step (sub2_nsub_cap): mass beyond it waits in fb_mdef
    dm        = dm + g%fb_mdef
    g%fb_mdef = max(dm - g%fb_mbud, 0.0D0)
    dm        = dm - g%fb_mdef
    g%fb_mbud = g%fb_mbud - dm
    x      = g%fb_x
    eps    = sub2_sinkarray(k)%eps_r
    if(sub2_agn%mad_jet .and. x < sub2_agn%x_floor) eps = eps*x/sub2_agn%x_floor
    dmbh   = (1.0D0 - eps)*dm

    !! energy held back by the temperature cap: released first (RAMSES: the saved energy
    !! replaces a new blast in that step; the new energy keeps accumulating)
    saved = g%fb_esave > 0.0D0
    if(saved) then
        e = g%fb_esave
        g%fb_esave = 0.0D0
        call thermal(e)
    end if

    if(x >= sub2_agn%x_floor) then
        !! thermal (quasar) mode
        g%fb_ewait = g%fb_ewait + sub2_agn%eagn_t*eps*dmbh*c2l
        if(.not. saved .and. g%fb_ewait > 0.0D0) then
            mfb = 0.0D0
            do n=1, sub2_nfb
                if(sum(sub2_fboff(:,n)**2) <= sub2_fbr**2) mfb = mfb + max(h(sub2_fbkey(n),1), smallr)*vol
            end do
            tb = (gam - 1.0D0)*g%fb_ewait/max(mfb, tiny(1.0D0))*sub2_ramparam%scale_t2
            if(tb > sub2_agn%tagn) then
                e = g%fb_ewait
                g%fb_ewait = 0.0D0
                call thermal(e)
            end if
        end if
    else
        !! jet (radio) mode
        if(sub2_agn%mad_jet) then
            ej = (4.10507D0 + 0.328712D0*sub2_sinkarray(k)%spinmag + 76.0849D0*sub2_sinkarray(k)%spinmag**2 &
                & + 47.9235D0*sub2_sinkarray(k)%spinmag**3 + 3.86634D0*sub2_sinkarray(k)%spinmag**4)/100.0D0*dmbh*c2l
        else
            ej = sub2_agn%eagn_k*eps*dmbh*c2l
        end if
        g%fb_ejet = g%fb_ejet + ej
        g%fb_mjet = g%fb_mjet + dmbh
        mtot = sub2_sinkarray(k)%sink_mass
        if(.not. saved .and. g%fb_mjet > 0.0D0 .and. mtot > g%fb_mjet) then
            if(g%fb_mjet/(mtot - g%fb_mjet) >= sub2_agn%jetfrac) then
                call jet(g%fb_ejet, g%fb_mjet)
                g%fb_ejet = 0.0D0
                g%fb_mjet = 0.0D0
            end if
        end if
    end if
    end associate
    !$omp end single

contains
    !! change du (per cell, mass units) of interior key kk to fb_du of the RAMSES cells it
    !! overlaps, in the shares of the restriction (sub2_keysplit)
    subroutine addbin(kk, du)
        integer, intent(in) :: kk
        real(sub2_dp), dimension(1:5), intent(in) :: du
        integer :: j, nw
        integer, dimension(1:8) :: bw
        real(sub2_dp), dimension(1:8) :: ww
        call sub2_keysplit(sind, kk, bw, ww, nw)
        do j=1, nw
            sub2_array(sind)%fb_du(:,bw(j)) = sub2_array(sind)%fb_du(:,bw(j)) + ww(j)*du
        end do
    end subroutine addbin

    !! internal energy per volume to add to cell key (per volume de), capped at T2maxAGN;
    !! returns what is added, the rest goes to fb_esave
    real(sub2_dp) function heat(key, de)
        integer, intent(in) :: key
        real(sub2_dp), intent(in) :: de
        real(sub2_dp) :: rho, eint, emax
        rho  = max(sub2_array(sind)%hydro(key,1), smallr)
        eint = sub2_array(sind)%hydro(key,5) - 0.5D0*sum(sub2_array(sind)%hydro(key,2:4)**2)/rho
        emax = sub2_agn%t2max/sub2_ramparam%scale_t2/(gam - 1.0D0)*rho
        heat = max(min(de, emax - eint), 0.0D0)
        sub2_array(sind)%fb_esave = sub2_array(sind)%fb_esave + (de - heat)*vol
    end function heat

    !! energy e as energy per mass in the sphere r <= r_fb
    subroutine thermal(e)
        real(sub2_dp), intent(in) :: e
        integer :: n, key
        real(sub2_dp) :: mfb, de
        mfb = 0.0D0
        do n=1, sub2_nfb
            if(sum(sub2_fboff(:,n)**2) <= sub2_fbr**2) mfb = mfb + max(sub2_array(sind)%hydro(sub2_fbkey(n),1), smallr)*vol
        end do
        if(mfb <= 0.0D0) then
            sub2_array(sind)%fb_esave = sub2_array(sind)%fb_esave + e
            return
        end if
        do n=1, sub2_nfb
            if(sum(sub2_fboff(:,n)**2) > sub2_fbr**2) cycle
            key = sub2_fbkey(n)
            de  = heat(key, e*max(sub2_array(sind)%hydro(key,1), smallr)/mfb)
            sub2_array(sind)%hydro(key,5) = sub2_array(sind)%hydro(key,5) + de
            call addbin(key, (/0.0D0, 0.0D0, 0.0D0, 0.0D0, de*vol/))
            sub2_array(sind)%fb_e = sub2_array(sind)%fb_e + de*vol
        end do
    end subroutine thermal

    !! bipolar jet of energy e and black-hole mass gain mbh (see above)
    subroutine jet(e, mbh)
        real(sub2_dp), intent(in) :: e, mbh
        integer :: n, key
        real(sub2_dp) :: jt, rc2, mc, ml, f, rho, ek, eint, ub, eth, psy, norm, mcyl, dz, rr2, dg, de, ub2
        real(sub2_dp), dimension(1:3) :: jh, vs, u, xo
        real(sub2_dp), dimension(1:5) :: u0
        jt = sqrt(sum(sub2_sinkarray(k)%jaxis**2))
        if(jt <= 0.0D0) then
            call thermal(e)
            return
        end if
        jh = sub2_sinkarray(k)%jaxis/jt
        jhl = jh
        vs = sub2_sinkarray(k)%sink_vel - sub2_array(sind)%vframe        !! sink velocity in the grid frame
        !! mass loading from the gas of the sphere r <= r_fb (the RAMSES sink cell is the
        !! whole grid; the gas within a few dx is mostly removed by the accretion, and a
        !! small reservoir would cap the loading and raise u_jet)
        !! (sub2_agn_msrc = 'jet': weighted to the cells near the jet, g = 1 for R <= r_jet,
        !! Gaussian in R - r_jet beyond; mc is then the weighted mass)
        rc2 = sub2_fbr**2
        mc = 0.0D0
        do n=1, sub2_nfb
            if(sum(sub2_fboff(:,n)**2) <= rc2) mc = mc + max(sub2_array(sind)%hydro(sub2_fbkey(n),1), 0.0D0)*vol*gload(n)
        end do
        ml = min(sub2_agn%mload*mbh, 0.25D0*mc)
        if(ml <= 0.0D0) then
            call thermal(e)
            return
        end if
        do n=1, sub2_nfb
            if(sum(sub2_fboff(:,n)**2) > rc2) cycle
            key = sub2_fbkey(n)
            rho = sub2_array(sind)%hydro(key,1)
            if(rho <= 0.0D0) cycle
            f   = ml/mc*gload(n)
            if(f <= 0.0D0) cycle
            u0  = sub2_array(sind)%hydro(key,1:5)
            ek  = 0.5D0*sum(u0(2:4)**2)/rho
            eint = u0(5) - ek
            sub2_array(sind)%hydro(key,1:4) = (1.0D0 - f)*u0(1:4)
            sub2_array(sind)%hydro(key,5)   = eint + (1.0D0 - f)*ek          !! internal energy kept
            call addbin(key, (sub2_array(sind)%hydro(key,1:5) - u0)*vol)
            sub2_array(sind)%fb_e = sub2_array(sind)%fb_e + (sub2_array(sind)%hydro(key,5) - u0(5))*vol
        end do
        !! cylinder weights (mass), from the gas after the loading: weights from the gas
        !! before it would inject ml(1 - f) and eth(1 - f), not ml and eth, f = ml/mc. The
        !! cylinder is never empty (r_jet >= dx; the 8 cells around the centre are within
        !! sqrt(3)/2 dx of it), and rho >= smallr, so norm > 0.
        norm = 0.0D0;  mcyl = 0.0D0
        do n=1, sub2_nfb
            xo = sub2_fboff(:,n)
            dz = sum(xo*jh);  rr2 = sum(xo**2) - dz*dz
            if(abs(dz) > sub2_fbr .or. rr2 > sub2_jetr**2) cycle
            rho  = max(sub2_array(sind)%hydro(sub2_fbkey(n),1), smallr)
            norm = norm + rho*exp(-0.5D0*rr2/sub2_jetr**2)*vol
            mcyl = mcyl + rho*vol
        end do
        ub  = sqrt(2.0D0*sub2_agn%f_ek*e/ml)
        eth = (1.0D0 - sub2_agn%f_ek)*e
        do n=1, sub2_nfb
            xo = sub2_fboff(:,n)
            dz = sum(xo*jh);  rr2 = sum(xo**2) - dz*dz
            if(abs(dz) > sub2_fbr .or. rr2 > sub2_jetr**2) cycle
            key = sub2_fbkey(n)
            psy = exp(-0.5D0*rr2/sub2_jetr**2)
            u   = vs
            if(dz > 0.0D0) u = u + ub*jh
            if(dz < 0.0D0) u = u - ub*jh
            u0  = sub2_array(sind)%hydro(key,1:5)
            rho = max(u0(1), smallr)
            dg  = ml*rho*psy/norm
            ek  = 0.5D0*sum(u0(2:4)**2)/rho
            eint = u0(5) - ek
            !! energy as RAMSES AGN_blast: the total energy gains the jet kinetic energy and
            !! the heating; what the mixing does not keep as kinetic energy heats the cell
            !! (up to T2maxAGN, the rest to fb_esave)
            sub2_array(sind)%hydro(key,1)   = u0(1) + dg
            sub2_array(sind)%hydro(key,2:4) = u0(2:4) + dg*u
            ub2 = 0.5D0*sum(sub2_array(sind)%hydro(key,2:4)**2)/max(sub2_array(sind)%hydro(key,1), smallr)
            sub2_array(sind)%hydro(key,5)   = eint + ub2
            de  = heat(key, ek + 0.5D0*dg*sum(u**2) + eth*rho/mcyl - ub2)
            sub2_array(sind)%hydro(key,5)   = sub2_array(sind)%hydro(key,5) + de
            call addbin(key, (sub2_array(sind)%hydro(key,1:5) - u0)*vol)
            sub2_array(sind)%fb_e = sub2_array(sind)%fb_e + (sub2_array(sind)%hydro(key,5) - u0(5))*vol
        end do
    end subroutine jet

    !! weight of offset n in the jet mass loading (sub2_agn_msrc): 1 ('sphere'), or by the
    !! distance R from the jet axis jh ('jet')
    real(sub2_dp) function gload(n)
        integer, intent(in) :: n
        real(sub2_dp) :: dzl, rl
        gload = 1.0D0
        if(sub2_agn%msrc /= 1) return
        dzl = sum(sub2_fboff(:,n)*jhl)
        rl  = sqrt(max(sum(sub2_fboff(:,n)**2) - dzl*dzl, 0.0D0))
        if(rl > sub2_jetr) gload = exp(-0.5D0*((rl - sub2_jetr)/sub2_jetr)**2)
    end function gload
end subroutine sub2_feedback
!################################################################
!################################################################
!################################################################
!################################################################
!! Upper limit of the next RAMSES fine step (sub2_nsub_cap > 0), collective:
!! sub2_dtcap = MIN over the grids of all ranks of the step tau that a grid covers in
!! n = sub2_nsub_cap sub-steps, tau = n C dx / w(tau) (C = sub2_courant_factor):
!!   w_now : signal speed of the grid now (sub2_courant: dt_cfl = C dx / w_now)
!!   thermal AGN feedback (sub2_fb_on, X_p >= X_floor): the gas within r_fb heated by
!!           the energy of the predicted rate over tau,
!!             e(tau) = e_fb + eAGN_T eps_r Mdot_p c^2 tau / M_fb   (at most the
!!             T2maxAGN value; e_fb, M_fb: mean internal energy per mass and mass now),
!!           w = max(w_now, ndim sqrt(gamma (gamma - 1) e(tau)))   (tau by bisection)
!!   jet (X_p < X_floor, Mdot_p > 0): the jet shares its momentum by mass over the
!!           cylinder, whose mass is at least M_fb: after tau the kick is at most
!!             u_k(tau) = u_jet q/(1 + q),  q = mloadAGN (1 - eps_r) Mdot_p tau / M_fb,
!!           u_jet = c sqrt(2 f_ek eAGN_K eps_r / mloadAGN) (the uncapped loading gives
!!           the largest momentum); the energy that the mixing does not keep as kinetic
!!           energy heats it, at most all of it (eAGN_K in e(tau)):
!!             w = max(w_now + sqrt(ndim) u_k, ndim sqrt(gamma (gamma - 1) e(tau)))
!!   Mdot_p = 2 x the rate of the last fine step; Eddington rate while the grid has
!!   accreted nothing yet (new grid: the step in which the feedback starts),
!!   X_p = Mdot_p / Mdot_Edd (Mdot_Edd from RAMSES, or its formula before RAMSES has
!!   set it: eddpref M / eps_r).
!!   The accreted mass of tau is Mdot_p tau + fb_mdef (deferred), and the energy and
!!   jet mass kept in the grid (fb_ewait, fb_esave, fb_ejet; fb_mjet) are added to e
!!   and q. Mdot_p is stored in fb_mdp: in the next fine step sub2_feedback releases
!!   the energy of at most fb_mdp dt + fb_mdef of accreted mass (fb_mbud), the rest
!!   waits, so that a jump of the accretion cannot break the limit.
!! Called at the end of sub2_fine and of sub2_coarse (every rank); RAMSES applies it
!! after newdt_fine at nlevelmax (amr/amr_step.f90).
subroutine sub2_dtcap_update()
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none

    integer :: i, k, n, key, it, s
    real(sub2_dp) :: dtl, dtc, cdx, wnow, gam, vol, mfb, efb, rho, eint, emax, mdp, xp, eps, qh
    real(sub2_dp) :: tlo, thi, tm, ujet, medd, qk, q0, mdef, jt, dz, rr2, psy
    real(sub2_dp), dimension(1:3) :: jh
#ifndef WITHOUTMPI
    integer :: info
    real(sub2_dp) :: dtg
#endif

    dtl = huge(1.0D0)
    gam = sub2_ramparam%gamma
    cdx = dble(sub2_nsub_cap)*sub2_courant_factor*sub2_info%dx
    vol = sub2_info%dx**sub2_ndim
    do i=1, sub2_info%indend
        dtc = 0.0D0
        call sub2_courant(i, dtc)
        wnow = sub2_courant_factor*sub2_info%dx/dtc
        thi  = cdx/wnow
        if(sub2_fb_on) then
            !! the host, then every satellite inside this grid (their feedback goes to the same
            !! cells; sub2_pt_begin swaps their state and cell lists in)
            call fbcap(i)
            do s=1, sub2_nsat
                if(sub2_sathost(s) /= sub2_array(i)%sink_id) cycle
                call sub2_pt_begin(i, s)
                if(.not. sub2_pt_on) cycle
                call fbcap(i)
                call sub2_pt_end(i, s)
            end do
        end if
        dtl = min(dtl, thi)
    end do

#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(dtl, dtg, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, info)
    dtl = dtg
#endif
    sub2_dtcap = dtl

contains
    !! limit thi by the feedback of the accretion point now in grid i (host or swapped-in
    !! satellite): the step tau such that the signal speed after its feedback covers
    !! sub2_nsub_cap sub-steps
    subroutine fbcap(i)
        integer, intent(in) :: i
        k   = sub2_array(i)%sink_ind
        eps = sub2_sinkarray(k)%eps_r
        if(eps <= 0.0D0) eps = 0.1D0                  !! spin efficiency not yet set by RAMSES
        medd = sub2_sinkarray(k)%mdot_edd
        if(medd <= 0.0D0) medd = sub2_ramparam%eddpref*sub2_sinkarray(k)%sink_mass/eps   !! not yet set by RAMSES
        mdp = 2.0D0*sub2_array(i)%acc_mdotstep
        if(sub2_array(i)%acc_m <= 0.0D0) mdp = max(mdp, medd)
        xp  = huge(1.0D0)
        if(medd > 0.0D0) xp = mdp/medd
        sub2_array(i)%fb_mdp = mdp                    !! budget of the next fine step
        mdef = sub2_array(i)%fb_mdef
        if((mdp > 0.0D0 .or. mdef > 0.0D0) .and. &
            & (xp >= sub2_agn%x_floor .or. sub2_agn%mload > 0.0D0)) then
            !! mass and internal energy within r_fb now
            mfb = 0.0D0;  efb = 0.0D0
            associate(h => sub2_array(i)%hydro)
            do n=1, sub2_nfb
                if(sum(sub2_fboff(:,n)**2) > sub2_fbr**2) cycle
                key  = sub2_fbkey(n)
                rho  = max(h(key,1), sub2_ramparam%smallr)
                eint = max(h(key,5) - 0.5D0*sum(h(key,2:4)**2)/rho, 0.0D0)
                mfb  = mfb + rho*vol
                efb  = efb + eint*vol
            end do
            !! jet narrower than r_fb (sub2_jet_rcells): the jet heat goes to the cylinder
            !! R <= r_jet with the weight exp(-R^2/2 r_jet^2) (sub2_feedback, jet), so the
            !! heating per mass on the axis is that of this weighted mass
            jt = sqrt(sum(sub2_sinkarray(k)%jaxis**2))
            if(sub2_jetr < sub2_fbr .and. xp < sub2_agn%x_floor .and. jt > 0.0D0) then
                jh  = sub2_sinkarray(k)%jaxis/jt
                mfb = 0.0D0;  efb = 0.0D0
                do n=1, sub2_nfb
                    dz  = sum(sub2_fboff(:,n)*jh);  rr2 = sum(sub2_fboff(:,n)**2) - dz*dz
                    if(abs(dz) > sub2_fbr .or. rr2 > sub2_jetr**2) cycle
                    key  = sub2_fbkey(n)
                    rho  = max(h(key,1), sub2_ramparam%smallr)
                    eint = max(h(key,5) - 0.5D0*sum(h(key,2:4)**2)/rho, 0.0D0)
                    psy  = exp(-0.5D0*rr2/sub2_jetr**2)
                    mfb  = mfb + rho*psy*vol
                    efb  = efb + eint*psy*vol
                end do
            end if
            end associate
            if(mfb > 0.0D0) then
                efb  = efb/mfb
                emax = sub2_agn%t2max/sub2_ramparam%scale_t2/(gam - 1.0D0)
                !! energy and jet mass kept in the grid now (released at any time)
                efb = efb + (sub2_array(i)%fb_ewait + sub2_array(i)%fb_esave + sub2_array(i)%fb_ejet)/mfb
                if(xp >= sub2_agn%x_floor) then
                    !! thermal (per accreted mass)
                    qh = sub2_agn%eagn_t*eps*sub2_ramparam%clight**2/mfb
                    ujet = 0.0D0;  qk = 0.0D0;  q0 = 0.0D0
                else
                    !! jet (per accreted mass)
                    qh   = sub2_agn%eagn_k*eps*(1.0D0 - eps)*sub2_ramparam%clight**2/mfb
                    ujet = sub2_ramparam%clight*sqrt(2.0D0*sub2_agn%f_ek*sub2_agn%eagn_k*eps &
                        & /sub2_agn%mload)
                    qk   = sub2_agn%mload*(1.0D0 - eps)/mfb
                    q0   = sub2_agn%mload*sub2_array(i)%fb_mjet/mfb
                end if
                if(tau_w(thi)*thi > cdx) then
                    tlo = 0.0D0
                    do it=1, 60
                        tm = 0.5D0*(tlo + thi)
                        if(tau_w(tm)*tm > cdx) then
                            thi = tm
                        else
                            tlo = tm
                        end if
                    end do
                    thi = tlo
                end if
            end if
        end if
    end subroutine fbcap

    !! signal speed after the feedback of the mass accreted in tau (mdp tau, plus the
    !! deferred mdef; heating; jet kick, q0: the jet mass kept)
    real(sub2_dp) function tau_w(tau)
        real(sub2_dp), intent(in) :: tau
        real(sub2_dp) :: m, q
        m = mdp*tau + mdef
        q = qk*m + q0
        tau_w = max(wnow + sqrt(dble(sub2_ndim))*ujet*q/(1.0D0 + q), &
            & dble(sub2_ndim)*sqrt(gam*(gam - 1.0D0)*min(efb + qh*m, emax)))
    end function tau_w
end subroutine sub2_dtcap_update
!################################################################
!################################################################
!################################################################
!################################################################
!! Radiative cooling of the interior of sub2_array(sind) over the fine step dt
!! (RAMSES cooling): once per fine step, after the sub-cycle and before stage C,
!! as RAMSES cools its cells once per fine step (implicit solver, sub-cycled
!! inside). Internal energy per row of cells -> sub2_cool_cells (sub2_comm, the RAMSES
!! routine, metallicity cool_z of the grid); kinetic energy kept. Removed energy in
!! cool_e. Own parallel region (rows over the threads).
subroutine sub2_cool(sind, dt)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind
    real(sub2_dp), intent(in) :: dt

    integer :: j, k, i, i0, nc, key0, ie
    real(sub2_dp) :: de
    real(sub2_dp), dimension(1:sub2_ramparam%nvector) :: rho, eint, ekin

    ie = sub2_ndim + 2
    de = 0.0D0
    associate(lv => sub2_mg(0), h => sub2_array(sind)%hydro)
    !$omp parallel do collapse(2) private(j,k,i,i0,nc,key0,rho,eint,ekin) reduction(+:de) schedule(static)
    do k=1, lv%khi
        do j=1, lv%jhi
            key0 = 1 + lv%nx*((j-lv%jlo) + lv%ny*(k-lv%klo))
            do i0=1, lv%n, sub2_ramparam%nvector
                nc = min(sub2_ramparam%nvector, lv%n - i0 + 1)
                do i=1, nc
                    rho(i)  = max(h(key0+i0+i-1,1), sub2_ramparam%smallr)
                    ekin(i) = 0.5D0*sum(h(key0+i0+i-1,2:sub2_ndim+1)**2)/rho(i)
                    eint(i) = max(h(key0+i0+i-1,ie) - ekin(i), 0.0D0)
                end do
                do i=1, nc
                    de = de + eint(i)
                end do
                call sub2_cool_cells(nc, rho(1:nc), eint(1:nc), sub2_array(sind)%cool_z, dt)
                do i=1, nc
                    de = de - eint(i)
                    h(key0+i0+i-1,ie) = eint(i) + ekin(i)
                end do
            end do
        end do
    end do
    !$omp end parallel do
    end associate
    sub2_array(sind)%cool_e = sub2_array(sind)%cool_e + de*sub2_info%dx**sub2_ndim

end subroutine sub2_cool
!################################################################
!################################################################
!################################################################
!################################################################
!! nbody satellites (stage 3): accretion and AGN feedback of the satellites of grid
!! sind that are inside its box, with the models of the host (outside the box a
!! satellite neither accretes nor feeds back; the energy stored by its former grid is
!! released by its own feedback once inside, the rest by the host at absorption).
!! Called by every thread
!! of the parallel region of sub2_fine_compute after the host's accretion and
!! feedback: for each satellite the grid fields of the accretion and feedback state
!! and the cell lists are swapped for the satellite's (sub2_pt_begin), the same
!! routines run, and the swap is undone (sub2_pt_end). The models then see the
!! satellite mass, offsets and distances from the satellite, velocities relative to
!! it, and its RAMSES properties (sub2_sinkarray(sink_ind): spin, jet axis, position
!! for the RAMSES cells the gas is taken from).
subroutine sub2_sat_accrete(sind, dt)
    use sub2_commons
    implicit none
    integer, intent(in) :: sind
    real(sub2_dp), intent(in) :: dt
    integer :: s

    do s=1, sub2_nsat
        if(sub2_sathost(s) /= sub2_array(sind)%sink_id) cycle
        !$omp single
        call sub2_pt_begin(sind, s)
        !$omp end single
        if(sub2_pt_on) then
            if(sub2_acc_mode == sub2_acc_bondi) call sub2_accrete(sind, dt)
            if(sub2_acc_mode == sub2_acc_auto)  call sub2_accrete_auto(sind, dt)
            if(sub2_acc_mode == sub2_acc_kang25) call sub2_accrete_kang25(sind, dt)
            if(sub2_acc_mode == sub2_acc_custom) call sub2_accrete_custom(sind, dt)
            if(sub2_fb_on) call sub2_feedback(sind, dt)
            !$omp single
            call sub2_pt_end(sind, s)
            !$omp end single
        end if
    end do
end subroutine sub2_sat_accrete
!################################################################
!################################################################
!################################################################
!################################################################
!! Swap in satellite s of grid sind (serial): nothing (sub2_pt_on = .false.) if it is
!! outside the box. Lists: interior cells within the accretion radius (as sub2_init:
!! sub2_acc_rcells, at least 4 cells for auto and the custom shell sample) and within
!! sqrt(2) r_fb of the satellite, offsets from it; cells beyond the grid are left out.
subroutine sub2_pt_begin(sind, s)
    use sub2_commons
    implicit none
    integer, intent(in) :: sind, s
    integer :: js, i, j, k, key, na, nf, ilo(3), ihi(3), d
    real(sub2_dp) :: bl, lbox, dx, raccl, rmax, r2
    real(sub2_dp), dimension(1:3) :: dp, x
    integer, external :: sub2_sink_index

    sub2_pt_on = .false.
    js = sub2_sink_index(sub2_satid(s))
    if(js < 1) return
    bl   = sub2_ramparam%boxlen
    lbox = sub2_info%boxlen
    dx   = sub2_info%dx
    dp   = sub2_satx(:,s) - sub2_sinkarray(sub2_array(sind)%sink_ind)%sink_pos
    dp   = dp - bl*nint(dp/bl)
    if(maxval(abs(dp(1:sub2_ndim))) >= 0.5D0*lbox) return

    raccl = 0.0D0
    if(sub2_acc_mode /= sub2_acc_none) then
        raccl = sub2_acc_rcells
        if(sub2_acc_mode == sub2_acc_auto) raccl = max(sub2_acc_rcells, 4.0D0)
        if(sub2_acc_mode == sub2_acc_custom .and. sub2_acc_smp == sub2_as_shell) raccl = max(sub2_acc_rcells, 4.0D0)
        raccl = raccl*dx
    end if
    rmax = 0.0D0
    if(sub2_fb_on) rmax = sqrt(2.0D0)*sub2_fbr
    rmax = max(rmax, raccl)
    do d=1, 3
        ilo(d) = max(1, floor((dp(d) + 0.5D0*lbox - rmax)/dx))
        ihi(d) = min(sub2_nn, ceiling((dp(d) + 0.5D0*lbox + rmax)/dx) + 1)
    end do

    if(allocated(sub2_pt_acckey)) deallocate(sub2_pt_acckey, sub2_pt_accr2, sub2_pt_accoff)
    if(allocated(sub2_pt_fbkey)) deallocate(sub2_pt_fbkey, sub2_pt_fboff)
    na = 0;  nf = 0
    do k=ilo(3), ihi(3)
        do j=ilo(2), ihi(2)
            do i=ilo(1), ihi(1)
                x  = ((/dble(i), dble(j), dble(k)/) - 0.5D0)*dx - 0.5D0*lbox - dp
                r2 = sum(x**2)
                if(sub2_acc_mode /= sub2_acc_none .and. r2 <= raccl**2) na = na + 1
                if(sub2_fb_on .and. r2 <= 2.0D0*sub2_fbr**2) nf = nf + 1
            end do
        end do
    end do
    allocate(sub2_pt_acckey(1:na), sub2_pt_accr2(1:na), sub2_pt_accoff(1:3,1:na))
    allocate(sub2_pt_fbkey(1:nf), sub2_pt_fboff(1:3,1:nf))
    na = 0;  nf = 0
    do k=ilo(3), ihi(3)
        do j=ilo(2), ihi(2)
            do i=ilo(1), ihi(1)
                x   = ((/dble(i), dble(j), dble(k)/) - 0.5D0)*dx - 0.5D0*lbox - dp
                r2  = sum(x**2)
                key = sub2_keynto1(i, j, k)
                if(sub2_acc_mode /= sub2_acc_none .and. r2 <= raccl**2) then
                    na = na + 1
                    sub2_pt_acckey(na) = key;  sub2_pt_accr2(na) = r2;  sub2_pt_accoff(:,na) = x
                end if
                if(sub2_fb_on .and. r2 <= 2.0D0*sub2_fbr**2) then
                    nf = nf + 1
                    sub2_pt_fbkey(nf) = key;  sub2_pt_fboff(:,nf) = x
                end if
            end do
        end do
    end do
    call swap_lists(na, nf)

    sub2_satst(s)%sink_ind = js
    call sub2_pt_swap(sub2_array(sind), sub2_satst(s))
    sub2_pt_off = dp
    sub2_pt_vel = sub2_satv(:,s) - sub2_array(sind)%vframe
    sub2_pt_on  = .true.

contains
    subroutine swap_lists(na, nf)
        integer, intent(in) :: na, nf
        integer, dimension(:), allocatable :: ik
        real(sub2_dp), dimension(:), allocatable :: r1
        real(sub2_dp), dimension(:,:), allocatable :: r3
        integer :: nt
        if(sub2_acc_mode /= sub2_acc_none) then
            call move_alloc(sub2_acckey, ik);  call move_alloc(sub2_pt_acckey, sub2_acckey);  call move_alloc(ik, sub2_pt_acckey)
            call move_alloc(sub2_accr2, r1);   call move_alloc(sub2_pt_accr2, sub2_accr2);    call move_alloc(r1, sub2_pt_accr2)
            call move_alloc(sub2_accoff, r3);  call move_alloc(sub2_pt_accoff, sub2_accoff);  call move_alloc(r3, sub2_pt_accoff)
            nt = sub2_nacc;  sub2_nacc = na;  sub2_pt_nacc = nt
        end if
        if(sub2_fb_on) then
            call move_alloc(sub2_fbkey, ik);   call move_alloc(sub2_pt_fbkey, sub2_fbkey);    call move_alloc(ik, sub2_pt_fbkey)
            call move_alloc(sub2_fboff, r3);   call move_alloc(sub2_pt_fboff, sub2_fboff);    call move_alloc(r3, sub2_pt_fboff)
            nt = sub2_nfb;  sub2_nfb = nf;  sub2_pt_nfb = nt
        end if
    end subroutine swap_lists
end subroutine sub2_pt_begin
!################################################################
!################################################################
!################################################################
!################################################################
!! Undo sub2_pt_begin (serial)
subroutine sub2_pt_end(sind, s)
    use sub2_commons
    implicit none
    integer, intent(in) :: sind, s
    integer, dimension(:), allocatable :: ik
    real(sub2_dp), dimension(:), allocatable :: r1
    real(sub2_dp), dimension(:,:), allocatable :: r3

    call sub2_pt_swap(sub2_array(sind), sub2_satst(s))
    if(sub2_acc_mode /= sub2_acc_none) then
        call move_alloc(sub2_acckey, ik);  call move_alloc(sub2_pt_acckey, sub2_acckey);  call move_alloc(ik, sub2_pt_acckey)
        call move_alloc(sub2_accr2, r1);   call move_alloc(sub2_pt_accr2, sub2_accr2);    call move_alloc(r1, sub2_pt_accr2)
        call move_alloc(sub2_accoff, r3);  call move_alloc(sub2_pt_accoff, sub2_accoff);  call move_alloc(r3, sub2_pt_accoff)
        sub2_nacc = sub2_pt_nacc
    end if
    if(sub2_fb_on) then
        call move_alloc(sub2_fbkey, ik);   call move_alloc(sub2_pt_fbkey, sub2_fbkey);    call move_alloc(ik, sub2_pt_fbkey)
        call move_alloc(sub2_fboff, r3);   call move_alloc(sub2_pt_fboff, sub2_fboff);    call move_alloc(r3, sub2_pt_fboff)
        sub2_nfb = sub2_pt_nfb
    end if
    sub2_pt_off = 0.0D0
    sub2_pt_vel = 0.0D0
    sub2_pt_on  = .false.
end subroutine sub2_pt_end
!################################################################
!################################################################
!################################################################
!################################################################
!! Exchange the accretion and feedback state of grid g with point state p (self inverse)
subroutine sub2_pt_swap(g, p)
    use sub2_commons
    implicit none
    type(sub2_gridtype), intent(inout) :: g
    type(sub2_ptstate), intent(inout) :: p
    type(sub2_ptstate) :: t

    t%sink_ind = g%sink_ind;  t%sink_mass = g%sink_mass
    t%acc_m = g%acc_m;  t%acc_mdot = g%acc_mdot;  t%acc_rho = g%acc_rho;  t%acc_c2 = g%acc_c2
    t%acc_v2 = g%acc_v2;  t%acc_r2k = g%acc_r2k;  t%acc_dmstep = g%acc_dmstep;  t%acc_mdotstep = g%acc_mdotstep
    t%acc_dmbin = g%acc_dmbin;  t%acc_dpbin = g%acc_dpbin;  t%acc_mdotmax = g%acc_mdotmax;  t%acc_p = g%acc_p
    t%acc_jg = g%acc_jg
    t%fb_ewait = g%fb_ewait;  t%fb_esave = g%fb_esave;  t%fb_ejet = g%fb_ejet;  t%fb_mjet = g%fb_mjet
    t%fb_du = g%fb_du;  t%fb_mprev = g%fb_mprev;  t%fb_x = g%fb_x;  t%fb_e = g%fb_e
    t%fb_mdp = g%fb_mdp;  t%fb_mbud = g%fb_mbud;  t%fb_mdef = g%fb_mdef
    t%macc0 = p%macc0

    g%sink_ind = p%sink_ind;  g%sink_mass = p%sink_mass
    g%acc_m = p%acc_m;  g%acc_mdot = p%acc_mdot;  g%acc_rho = p%acc_rho;  g%acc_c2 = p%acc_c2
    g%acc_v2 = p%acc_v2;  g%acc_r2k = p%acc_r2k;  g%acc_dmstep = p%acc_dmstep;  g%acc_mdotstep = p%acc_mdotstep
    g%acc_dmbin = p%acc_dmbin;  g%acc_dpbin = p%acc_dpbin;  g%acc_mdotmax = p%acc_mdotmax;  g%acc_p = p%acc_p
    g%acc_jg = p%acc_jg
    g%fb_ewait = p%fb_ewait;  g%fb_esave = p%fb_esave;  g%fb_ejet = p%fb_ejet;  g%fb_mjet = p%fb_mjet
    g%fb_du = p%fb_du;  g%fb_mprev = p%fb_mprev;  g%fb_x = p%fb_x;  g%fb_e = p%fb_e
    g%fb_mdp = p%fb_mdp;  g%fb_mbud = p%fb_mbud;  g%fb_mdef = p%fb_mdef

    p = t
end subroutine sub2_pt_swap
!################################################################
!################################################################
!################################################################
!################################################################
!! Squared distance of cell key from the accretion point (the grid centre, or the
!! satellite while sub2_pt_on)
real(sub2_dp) function sub2_ptdist2(key)
    use sub2_commons
    implicit none
    integer, intent(in) :: key
    real(sub2_dp), dimension(1:3) :: x
    if(.not. sub2_pt_on) then
        sub2_ptdist2 = sub2_dist2(key)
        return
    end if
    x(1) = (dble(sub2_key1tox(key)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
    x(2) = (dble(sub2_key1toy(key)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
    x(3) = (dble(sub2_key1toz(key)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
    sub2_ptdist2 = sum((x - sub2_pt_off)**2)
end function sub2_ptdist2
!################################################################
!################################################################
!################################################################
!################################################################
!! Satellites of grid sind at the start (lend = .false.) and the end (lend = .true.) of
!! its fine step (serial, owner rank): state of the fine step as sub2_fine_update and
!! sub2_fine_compute set it for the grid (mass, rate limit, feedback mode, no energy
!! budget fb_mdp dt + fb_mdef, as for the host: sub2_dtcap_update counts the satellites), then the
!! mass accreted in the fine step (acc_dmstep, acc_mdotstep).
subroutine sub2_sat_fine(sind, dt, lend)
    use sub2_commons
    implicit none
    integer, intent(in) :: sind
    real(sub2_dp), intent(in) :: dt
    logical, intent(in) :: lend
    integer :: s, js
    integer, external :: sub2_sink_index

    do s=1, sub2_nsat
        if(sub2_sathost(s) /= sub2_array(sind)%sink_id) cycle
        js = sub2_sink_index(sub2_satid(s))
        if(js < 1) cycle
        associate(p => sub2_satst(s))
        if(.not. lend) then
            p%sink_ind    = js
            p%sink_mass   = sub2_sinkarray(js)%sink_mass
            p%acc_mdotmax = sub2_sinkarray(js)%mdot_max
            p%macc0       = p%acc_m
            p%fb_mbud     = huge(1.0D0)
            if(sub2_fb_on .and. sub2_nsub_cap > 0) p%fb_mbud = p%fb_mdp*dt + p%fb_mdef
            if(sub2_fb_on) then
                p%fb_mprev = p%acc_m
                p%fb_x = huge(1.0D0)
                if(sub2_sinkarray(js)%mdot_edd > 0.0D0) p%fb_x = p%acc_mdotstep/sub2_sinkarray(js)%mdot_edd
                if(p%fb_esave > 0.0D0) p%acc_mdotmax = 0.0D0
            end if
        else if(sub2_acc_mode /= sub2_acc_none .and. dt > 0.0D0) then
            p%acc_dmstep   = p%acc_dmstep + (p%acc_m - p%macc0)
            p%acc_mdotstep = (p%acc_m - p%macc0)/dt
        end if
        end associate
    end do
end subroutine sub2_sat_fine
