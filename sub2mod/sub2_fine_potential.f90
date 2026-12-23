!!-----
!! SUB2 gravity: Poisson solvers and gravity kick.
!!
!!   Solves, on the interior cells of one grid,
!!       Lap(phi) = 4 pi G (rho - rho_bar)
!!   with the (2d+1)-point Laplacian (d = sub2_ndim), G = sub2_ramparam%factG.
!!   The ghost cells hold the boundary condition (sub2_debug_bc):
!!     livebc   : Dirichlet, RAMSES phi at the ghost centres (sub2_set_ghost_live)
!!     splitbc  : Dirichlet, E (external part from RAMSES, sub2_set_ghost_live)
!!                + multipole of the grid gas + point-mass sink, at every solve
!!     massbc   : as splitbc (E with the overlapping RAMSES cells replaced, see
!!                sub2_split_prism)
!!     sinkbc   : Dirichlet, E (RAMSES phi minus the sink cloud only; the grid gas
!!                stays in E) + point-mass sink
!!     isolated : Dirichlet, multipole expansion of the grid mass up to l =
!!                sub2_mp_lmax (d = 3); phi_ghost = 0 (grounded) for d < 3
!!     periodic : periodic, rho_bar = mean density (Jeans swindle), mean phi = 0
!!   rho_bar for the Dirichlet cases (livebc, splitbc, sinkbc, massbc, isolated) = RAMSES rho_tot, so
!!   that the interior equation is the one RAMSES solves around the grid
!!   (box mean for a periodic RAMSES box / cosmo run, 0 with boundaries).
!!   The isolated multipoles use the same source (rho - rho_bar).
!!   Host sink (d = 3, all modes but periodic): analytic point mass -G M_sink/r
!!   added to the gas solution (see sub2_poisson); rho holds the gas only.
!!
!!   Solvers (sub2_poisson_type), all on the level arrays sub2_mg (sub2_commons):
!!     sor : red-black SOR, omega = 2/(1+sin(pi/(n+1))), residual checked every 10 sweeps
!!     cg  : conjugate gradient on -Lap (symmetric positive definite)
!!     mg  : V-cycle, red-black Gauss-Seidel (2 pre + 2 post sweeps), full-weighting
!!           restriction (mean of the 2^d children), (bi/tri)linear prolongation,
!!           coarsest level smoothed with SOR. Levels: n, n/2, ... while even and >= 2.
!!   Every solver starts from the current phi (warm start) and stops when
!!     rms(residual) <= sub2_poisson_tol * rms(rhs)   (rms(initial residual) if rhs = 0)
!!   or after sub2_poisson_maxiter sweeps / iterations / cycles.
!!
!!   OpenMP: every routine runs inside the sub-cycle parallel region of
!!   sub2_fine_compute (orphaned !$omp do, shared scalars sub2_red / sub2_redv
!!   in sub2_commons) and also works serially. Loop-control scalars are private
!!   but identical on every thread (they come from the shared reductions).
!!-----
!################################################################
!################################################################
!################################################################
!################################################################
!! Levels and work space of the Poisson solvers (called once by sub2_init)
subroutine sub2_poisson_init()
    use sub2_commons
    implicit none

    integer :: l, n, nlev, i, j, k, ng, key, jtop, ktop

    !! Number of levels: halve while even and the half is >= 2
    n = sub2_nn
    nlev = 1
    do while(mod(n,2) == 0 .and. n/2 >= 2)
        n = n/2
        nlev = nlev + 1
    end do
    sub2_mg_nlev = nlev
    allocate(sub2_mg(0:nlev-1))

    do l=0, nlev-1
        associate(g => sub2_mg(l))
        g%n  = sub2_nn/2**l
        g%dx = sub2_info%dx*2.0D0**l
        g%nx = g%n + 2
        g%ny = 1;  g%jlo = 1;  g%jhi = 1;  g%sy = 0
        g%klo = 1; g%khi = 1;  g%sz = 0
        jtop = 1;  ktop = 1
        if(sub2_ndim >= 2) then
            g%ny = g%n + 2;  g%jlo = 0;  g%jhi = g%n;  g%sy = g%nx;  jtop = g%n + 1
        end if
        if(sub2_ndim >= 3) then
            g%klo = 0;  g%khi = g%n;  g%sz = g%nx*g%ny;  ktop = g%n + 1
        end if
        g%ntot = g%nx*g%ny*(ktop - g%klo + 1)
        g%nghost = g%ntot - g%n**sub2_ndim

        allocate(g%u(1:g%ntot), g%f(1:g%ntot), g%r(1:g%ntot))
        g%u = 0.0D0;  g%f = 0.0D0;  g%r = 0.0D0
        allocate(g%gkey(1:max(g%nghost,1)), g%gwrap(1:max(g%nghost,1)), g%gclamp(1:max(g%nghost,1)))

        !! Ghost lists (inactive dimension: index 1 is kept by both rules)
        ng = 0
        do k=g%klo, ktop
            do j=g%jlo, jtop
                do i=0, g%n+1
                    if(i >= 1 .and. i <= g%n .and. j >= 1 .and. j <= g%jhi .and. k >= 1 .and. k <= g%khi) cycle
                    ng = ng + 1
                    key = 1 + i + g%nx*((j-g%jlo) + g%ny*(k-g%klo))
                    g%gkey(ng)   = key
                    g%gwrap(ng)  = 1 + iwrap(i,g%n) + g%nx*((iwrap(j,g%jhi)-g%jlo) + g%ny*(iwrap(k,g%khi)-g%klo))
                    g%gclamp(ng) = 1 + iclamp(i,g%n) + g%nx*((iclamp(j,g%jhi)-g%jlo) + g%ny*(iclamp(k,g%khi)-g%klo))
                end do
            end do
        end do
        end associate
    end do

    if(sub2_mg(0)%ntot /= sub2_info%ntot) then
        call sub2_log('level 0 layout differs from the sub2 grid', 'sub2_poisson_init')
        call sub2_cleanstop()
    end if

    allocate(sub2_pwork(1:sub2_info%ntot, 1:2))
    sub2_pwork = 0.0D0

contains
    integer function iwrap(ii, nn)
        integer, intent(in) :: ii, nn
        iwrap = ii
        if(nn == 1) return                 !! inactive dimension
        if(ii == 0)    iwrap = nn
        if(ii == nn+1) iwrap = 1
    end function iwrap

    integer function iclamp(ii, nn)
        integer, intent(in) :: ii, nn
        iclamp = min(max(ii, 1), nn)
    end function iclamp
end subroutine sub2_poisson_init
!################################################################
!################################################################
!################################################################
!################################################################
!! Gravitational potential of sub2_array(sind)  (inside the parallel region)
!!   phi = phi_gas + phi_sink
!!     phi_gas  : solved here from the gas density (hydro(:,1))
!!     phi_sink = -G M_sink / r  analytic point mass of the host sink at the grid
!!                centre (sub2_rinv; spline-softened within sub2_sink_soft cells),
!!                d = 3, all modes but periodic
!!                (a point mass is not periodic)
!!   The solver works on phi_gas: u = phi - phi_sink at all keys before the solve
!!   (warm start; livebc ghosts: RAMSES phi minus phi_sink, so that the total
!!   ghost phi stays the RAMSES value), phi = u + phi_sink after it.
!!   isolated: the multipole ghosts are those of the gas only.
!!   External analytic potential (RAMSES gravity_type < 0, sub2_ramparam%ext_type /= 0;
!!   d = 3, not periodic): phi_ext of sub2_extpot at the absolute position of every key
!!   (sub2_phix, filled once per grid and sink position), handled as phi_sink: the
!!   solver works on u = phi - phi_sink - phi_ext in the interior, and phi = u +
!!   phi_sink + phi_ext at all keys after the solve. The ghost u is the RAMSES
!!   self-gravity (live modes: its phi; split modes: E + S), which does not hold
!!   phi_ext (sub2_comm also removes the external acceleration from the RAMSES force
!!   used to extrapolate it), so the ghosts get phi_ext with the interior.
!!   Mass other than the gas (live modes, d = 3; sub2_get_pdens): the density of the
!!   stars, dark matter and other sinks in the RAMSES cell of every interior key
!!   (sub2_rhop, uniform per RAMSES cell, filled once per fine step) is added to the
!!   source of the interior; its potential at the ghosts is in the RAMSES phi (E), while
!!   the self part (multipole, exact) stays that of the gas.
subroutine sub2_poisson(sind)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind

    !! Local variables
    integer :: key, mode0, niter, n, k, b, d, ic, s, js
    real(sub2_dp) :: fact, rhobar, phibar, res, rsum, ncell, gm, pe, hl, bl, gms, eps
    real(sub2_dp), dimension(1:3) :: xs, ge, xk, ds
    logical :: lsat
    integer, external :: sub2_sink_index
    integer, dimension(1:sub2_nn,1:3) :: lb
    logical :: lsink, lext, lpart

    ncell = dble(sub2_nn)**sub2_ndim
    fact  = 4.0D0*acos(-1.0D0)*sub2_ramparam%factG

    !!----- Host sink as an analytic point mass (G M)
    gm    = sub2_ramparam%factG*sub2_array(sind)%sink_mass
    lsink = sub2_ndim == 3 .and. sub2_bc_mode /= sub2_bc_periodic .and. gm /= 0.0D0
    lext  = allocated(sub2_phix)

    !!----- External potential at the keys of this grid (when the grid or its sink moved)
    if(lext) then
        xs = sub2_sinkarray(sub2_array(sind)%sink_ind)%sink_pos
        !$omp single
        sub2_phix_new = sub2_phix_id /= sub2_array(sind)%sink_id .or. any(sub2_phix_x /= xs)
        sub2_phix_id  = sub2_array(sind)%sink_id
        sub2_phix_x   = xs
        !$omp end single
        if(sub2_phix_new) then
            !$omp do schedule(static) private(xk,pe,ge)
            do key=1, sub2_info%ntot
                xk(1) = xs(1) + (dble(sub2_key1tox(key)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
                xk(2) = xs(2) + (dble(sub2_key1toy(key)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
                xk(3) = xs(3) + (dble(sub2_key1toz(key)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
                call sub2_extpot(sub2_ramparam%ext_type, sub2_ramparam%ext_par, sub2_ramparam%boxlen, xk, pe, ge)
                sub2_phix(key) = pe
            end do
            !$omp end do
        end if
    end if

    !!----- Mass other than the gas, per key of this grid (once per fine step)
    lpart = allocated(sub2_rhop) .and. sub2_bc_mode /= sub2_bc_periodic
    if(lpart) then
        k = sub2_array(sind)%sink_ind
        !$omp single
        sub2_rhop_new = sub2_rhop_id /= sub2_array(sind)%sink_id .or. sub2_rhop_n /= sub2_nfine
        sub2_rhop_id  = sub2_array(sind)%sink_id
        sub2_rhop_n   = sub2_nfine
        !$omp end single
        if(sub2_rhop_new) then
            bl = sub2_info%lcell                  !! RAMSES cell (SUB2 level)
            hl = 0.5D0*sub2_info%boxlen           !! half box
            xs = sub2_sinkarray(k)%sink_pos
            do d=1, 3
                do ic=1, sub2_nn
                    lb(ic,d) = min(max(floor((xs(d) + (dble(ic) - 0.5D0)*sub2_info%dx - hl)/bl) &
                        & - floor((xs(d) - hl)/bl), 0), sub2_nl-1)
                end do
            end do
            !$omp do schedule(static) private(b)
            do key=1, sub2_info%ntot
                sub2_rhop(key) = 0.0D0
                if(sub2_key1tox(key) < 1 .or. sub2_key1tox(key) > sub2_nn) cycle
                if(sub2_key1toy(key) < 1 .or. sub2_key1toy(key) > sub2_nn) cycle
                if(sub2_key1toz(key) < 1 .or. sub2_key1toz(key) > sub2_nn) cycle
                b = sub2_bin((/lb(sub2_key1tox(key),1), lb(sub2_key1toy(key),2), lb(sub2_key1toz(key),3)/))
                sub2_rhop(key) = sub2_pden(b,k)
            end do
            !$omp end do
        end if
    end if

    !!----- Mean density: grid mean (periodic), RAMSES rho_tot (livebc, isolated)
    if(sub2_bc_mode == sub2_bc_periodic) then
        call sub2_pg_sum(0, sub2_array(sind)%hydro(:,1), rsum)
        rhobar = rsum/ncell
    else
        rhobar = sub2_ramparam%rho_tot
    end if

    !!----- Right-hand side and initial guess on level 0 (same key layout)
    !$omp do schedule(static)
    do key=1, sub2_info%ntot
        sub2_mg(0)%f(key) = fact*(sub2_array(sind)%hydro(key,1) - rhobar)
        sub2_mg(0)%u(key) = sub2_array(sind)%phi(key)
    end do
    !$omp end do
    if(lpart) then
        !$omp do schedule(static)
        do key=1, sub2_info%ntot
            sub2_mg(0)%f(key) = sub2_mg(0)%f(key) + fact*sub2_rhop(key)
        end do
        !$omp end do
    end if

    !!----- Remove the sink part (u = phi_gas, ghosts included)
    if(lsink) then
        !$omp do schedule(static)
        do key=1, sub2_info%ntot
            sub2_mg(0)%u(key) = sub2_mg(0)%u(key) + gm*sub2_rinv(key)
        end do
        !$omp end do
    end if
    !!----- nbody satellites inside the box: Plummer points (softening sub2_nbody_eps
    !!   cells), removed like the host sink (their RAMSES cloud is not in the source:
    !!   sub2_get_pdens, sub2_split_self). Offset and flag kept for sub2_nbody_step.
    lsat = lsink .and. sub2_nsat > 0
    eps  = sub2_nbody_eps*sub2_info%dx
    if(lsat) then
        do s=1, sub2_nsat
            if(sub2_sathost(s) /= sub2_array(sind)%sink_id) cycle
            call sat_point(s, js, ds, gms)
            !$omp master
            sub2_satinp(s) = sub2_satin(s) .and. js > 0
            sub2_satdp(:,s) = ds
            !$omp end master
            if(.not. sub2_satin(s) .or. js < 1) cycle
            !$omp do schedule(static) private(xk)
            do key=1, sub2_info%ntot
                xk = keypos(key)
                sub2_mg(0)%u(key) = sub2_mg(0)%u(key) + gms/sqrt(sum((xk - ds)**2) + eps**2)
            end do
            !$omp end do
        end do
    end if
    !!----- Remove the external part in the interior (ghosts: RAMSES self-gravity)
    if(lext) then
        !$omp do schedule(static)
        do key=1, sub2_info%ntot
            if(sub2_key1tox(key) < 1 .or. sub2_key1tox(key) > sub2_nn) cycle
            if(sub2_key1toy(key) < 1 .or. sub2_key1toy(key) > sub2_nn) cycle
            if(sub2_key1toz(key) < 1 .or. sub2_key1toz(key) > sub2_nn) cycle
            sub2_mg(0)%u(key) = sub2_mg(0)%u(key) - sub2_phix(key)
        end do
        !$omp end do
    end if

    !!----- Boundary values
    select case(sub2_bc_mode)
    case(sub2_bc_periodic)
        mode0 = 3
    case(sub2_bc_isolated)
        mode0 = 0
        call sub2_pg_multipole(sind, rhobar)
    case(sub2_bc_split2, sub2_bc_split3, sub2_bc_mass2, sub2_bc_mass3)
        !! split boundary: gas multipole (self, current density) + E (external,
        !! fixed per fine step); the sink part is added below with phi_sink
        mode0 = 0
        call sub2_pg_multipole(sind, rhobar)
        !$omp barrier
        if(sub2_bc_tinterp) then
            !! E extrapolated to the time of this density (sub2_tsub since t^n)
            !$omp do schedule(static)
            do n=1, sub2_nghost
                sub2_mg(0)%u(sub2_ghostkey(n)) = sub2_mg(0)%u(sub2_ghostkey(n)) + sub2_array(sind)%phiext(n) &
                    & + sub2_tsub*sub2_array(sind)%phidot(n)
            end do
            !$omp end do
        else
            !$omp do schedule(static)
            do n=1, sub2_nghost
                sub2_mg(0)%u(sub2_ghostkey(n)) = sub2_mg(0)%u(sub2_ghostkey(n)) + sub2_array(sind)%phiext(n)
            end do
            !$omp end do
        end if
    case(sub2_bc_sink2, sub2_bc_sink3)
        !! sink-only split: ghost phi_gas = E (RAMSES gas incl. the grid gas, fixed
        !! per fine step, or extrapolated with sub2_bc_tinterp); the sink part is added
        !! below with phi_sink
        mode0 = 0
        if(sub2_bc_tinterp) then
            !$omp do schedule(static)
            do n=1, sub2_nghost
                sub2_mg(0)%u(sub2_ghostkey(n)) = sub2_array(sind)%phiext(n) + sub2_tsub*sub2_array(sind)%phidot(n)
            end do
            !$omp end do
        else
            !$omp do schedule(static)
            do n=1, sub2_nghost
                sub2_mg(0)%u(sub2_ghostkey(n)) = sub2_array(sind)%phiext(n)
            end do
            !$omp end do
        end if
    case default
        mode0 = 0                           !! livebc: ghosts set by sub2_set_ghost_live
    end select

    !!----- Solve
    select case(sub2_pois_mode)
    case(sub2_pois_sor)
        call sub2_pg_sor(mode0, niter, res)
    case(sub2_pois_cg)
        call sub2_pg_cg(mode0, niter, res)
    case default
        call sub2_pg_mg(mode0, niter, res)
    end select

    !!----- Periodic: mean phi = 0 (phi is defined up to a constant)
    if(sub2_bc_mode == sub2_bc_periodic) then
        call sub2_pg_sum(0, sub2_mg(0)%u, rsum)
        phibar = rsum/ncell
        !$omp do schedule(static)
        do key=1, sub2_info%ntot
            sub2_mg(0)%u(key) = sub2_mg(0)%u(key) - phibar
        end do
        !$omp end do
    end if

    !!----- phi = phi_gas + phi_sink (+ phi_ext below)
    if(lsink) then
        !$omp do schedule(static)
        do key=1, sub2_info%ntot
            sub2_array(sind)%phi(key) = sub2_mg(0)%u(key) - gm*sub2_rinv(key)
        end do
        !$omp end do
    else
        !$omp do schedule(static)
        do key=1, sub2_info%ntot
            sub2_array(sind)%phi(key) = sub2_mg(0)%u(key)
        end do
        !$omp end do
    end if
    !!----- + phi of the satellites inside the box
    if(lsat) then
        do s=1, sub2_nsat
            if(sub2_sathost(s) /= sub2_array(sind)%sink_id .or. .not. sub2_satin(s)) cycle
            call sat_point(s, js, ds, gms)
            if(js < 1) cycle
            !$omp do schedule(static) private(xk)
            do key=1, sub2_info%ntot
                xk = keypos(key)
                sub2_array(sind)%phi(key) = sub2_array(sind)%phi(key) - gms/sqrt(sum((xk - ds)**2) + eps**2)
            end do
            !$omp end do
        end do
    end if
    !!----- + phi_ext (all keys)
    if(lext) then
        !$omp do schedule(static)
        do key=1, sub2_info%ntot
            sub2_array(sind)%phi(key) = sub2_array(sind)%phi(key) + sub2_phix(key)
        end do
        !$omp end do
    end if

    !!----- Iteration log (sub2_commons; niter and res are the same on every
    !!       thread). Read after the next barrier, e.g. by sub2_fine_compute.
    !$omp master
    sub2_pois_niter = niter
    sub2_pois_ncall = sub2_pois_ncall + 1
    sub2_pois_itot  = sub2_pois_itot + niter
    sub2_pois_imax  = max(sub2_pois_imax, niter)
    if(sub2_debug) then
        write(*,'(a,i6,a,a,a,i6,a,es10.3)') ' SUBSUB sub2_poisson: grid =', sind, '   ', &
            & trim(sub2_poisson_type), '   iter =', niter, '   rms residual =', res
    end if
    !$omp end master

contains
    !! Satellite s: sink index (0: gone), offset from the host (nearest image), G m
    subroutine sat_point(ks, jj, dd, gg)
        integer, intent(in) :: ks
        integer, intent(out) :: jj
        real(sub2_dp), dimension(1:3), intent(out) :: dd
        real(sub2_dp), intent(out) :: gg
        jj = sub2_sink_index(sub2_satid(ks))
        dd = 0.0D0
        gg = 0.0D0
        if(jj < 1) return
        dd = sub2_satx(:,ks) - sub2_sinkarray(sub2_array(sind)%sink_ind)%sink_pos
        dd = dd - sub2_ramparam%boxlen*nint(dd/sub2_ramparam%boxlen)
        gg = sub2_ramparam%factG*sub2_sinkarray(jj)%sink_mass
    end subroutine sat_point
    !! Centre of key kk relative to the grid centre
    function keypos(kk) result(xp)
        integer, intent(in) :: kk
        real(sub2_dp), dimension(1:3) :: xp
        xp(1) = (dble(sub2_key1tox(kk)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
        xp(2) = (dble(sub2_key1toy(kk)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
        xp(3) = (dble(sub2_key1toz(kk)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
    end function keypos
end subroutine sub2_poisson
!################################################################
!################################################################
!################################################################
!################################################################
!! Gravity kick of sub2_array(sind) over dt  (inside the parallel region)
!!   g = -grad(phi) (central difference, ghost phi = boundary), per active dimension
!!     rho*v <- rho*v + rho*g*dt,   E <- E + (|rho*v_new|^2 - |rho*v_old|^2)/(2 rho)
!!   The internal energy is unchanged (as RAMSES synchro_hydro_fine).
!!   sub2_grav_econs: the kinetic energy change is also summed in sub2_ekick, which
!!   sub2_grav_ecorr replaces by the work of the mass fluxes at the end of the sub-step.
!!   Depends on the hydro variable layout (see sub2_grid.f90).
subroutine sub2_kick(sind, dt)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind
    real(sub2_dp), intent(in) :: dt

    integer :: i, j, k, key, key0, idim, ie
    integer, dimension(1:3) :: str
    real(sub2_dp) :: rho, g, mold, mnew, fac
    logical :: lecons

    if(dt == 0.0D0) return
    lecons = sub2_grav_econs

    str = (/1, sub2_mg(0)%sy, sub2_mg(0)%sz/)
    ie  = sub2_ndim + 2
    fac = dt/(2.0D0*sub2_info%dx)

    associate(lv => sub2_mg(0), h => sub2_array(sind)%hydro, phi => sub2_array(sind)%phi)
    !$omp do collapse(2) private(i,j,k,key,key0,idim,rho,g,mold,mnew) schedule(static)
    do k=1, lv%khi
        do j=1, lv%jhi
            key0 = 1 + lv%nx*((j-lv%jlo) + lv%ny*(k-lv%klo))
            do i=1, lv%n
                key = key0 + i
                rho = h(key,1)
                do idim=1, sub2_ndim
                    g    = -(phi(key+str(idim)) - phi(key-str(idim)))     !! times dt/(2 dx) below
                    mold = h(key,1+idim)
                    mnew = mold + rho*g*fac
                    h(key,ie)     = h(key,ie) + 0.5D0*(mnew**2 - mold**2)/rho
                    if(lecons) sub2_ekick(key) = sub2_ekick(key) + 0.5D0*(mnew**2 - mold**2)/rho
                    h(key,1+idim) = mnew
                end do
            end do
        end do
    end do
    !$omp end do
    end associate

end subroutine sub2_kick
!################################################################
!################################################################
!################################################################
!################################################################
!! Isolated boundary (d = 3): phi at the ghost cells of level 0 (sub2_mg(0)%u)
!! from the multipole expansion of the grid mass about the grid centre
!!   phi(r) = -G [ M/r + p.r/r^3 + (1/2) Q_ij r_i r_j / r^5 ]
!!   M = sum m,  p_i = sum m x_i,  Q_ij = sum m (3 x_i x_j - |x|^2 delta_ij)
!!   m = (rho - rhobar) dV  (same source as the interior equation)
!!   sub2_mp_lmax >= 3, 4 adds the l = 3, 4 terms sum m r'^l P_l(cos g) / r^(l+1):
!!     l = 3: [5 S3 - 3 r^2 (r . V)] / (2 r^7),               S3 = sum m (r . r')^3,  V = sum m r' r'^2
!!     l = 4: [35 S4 - 30 r^2 S2 + 3 r^4 W] / (8 r^9),         S4 = sum m (r . r')^4,
!!            S2 = sum m (r . r')^2 r'^2,  W = sum m r'^4
!!   (S3, S4, S2 from the multinomial-weighted Cartesian moments). The ghosts near
!!   the face centres (r ~ L/2) lie inside the sphere that holds the grid mass, so
!!   the series is not convergent there for mass in the corners: higher l helps
!!   for mass well inside r < L/2 and little for the rest.
!! d < 3: phi_ghost = 0 (grounded box).
subroutine sub2_pg_multipole(sind, rhobar)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind
    real(sub2_dp), intent(in) :: rhobar

    integer :: i, j, k, key, key0, n, t, nred
    real(sub2_dp) :: m, x, y, z, r2, r, rm, half, vol, G, s3, sv, s4, st
    real(sub2_dp), dimension(1:45) :: mp
    real(sub2_dp), dimension(0:4) :: px, py, pz
    !! Monomials x^a y^b z^c of degree 3, 4, 2 with their multinomial coefficients:
    !! sum_m m (r . r')^l = sum_abc c_abc x^a y^b z^c sum_m m x'^a y'^b z'^c
    integer, dimension(1:3,1:10), parameter :: e3 = reshape((/3,0,0, 0,3,0, 0,0,3, 2,1,0, 2,0,1, 1,2,0, &
        & 0,2,1, 1,0,2, 0,1,2, 1,1,1/), (/3,10/))
    real(sub2_dp), dimension(1:10), parameter :: c3 = (/1.0D0,1.0D0,1.0D0,3.0D0,3.0D0,3.0D0,3.0D0,3.0D0,3.0D0,6.0D0/)
    integer, dimension(1:3,1:15), parameter :: e4 = reshape((/4,0,0, 0,4,0, 0,0,4, 3,1,0, 3,0,1, 1,3,0, &
        & 0,3,1, 1,0,3, 0,1,3, 2,2,0, 2,0,2, 0,2,2, 2,1,1, 1,2,1, 1,1,2/), (/3,15/))
    real(sub2_dp), dimension(1:15), parameter :: c4 = (/1.0D0,1.0D0,1.0D0,4.0D0,4.0D0,4.0D0,4.0D0,4.0D0,4.0D0, &
        & 6.0D0,6.0D0,6.0D0,12.0D0,12.0D0,12.0D0/)
    integer, dimension(1:3,1:6), parameter :: e2 = reshape((/2,0,0, 0,2,0, 0,0,2, 1,1,0, 1,0,1, 0,1,1/), (/3,6/))
    real(sub2_dp), dimension(1:6), parameter :: c2 = (/1.0D0,1.0D0,1.0D0,2.0D0,2.0D0,2.0D0/)

    associate(lv => sub2_mg(0))

    if(sub2_ndim < 3) then
        !$omp do schedule(static)
        do n=1, lv%nghost
            lv%u(lv%gkey(n)) = 0.0D0
        end do
        !$omp end do
        return
    end if

    half = 0.5D0*sub2_info%boxlen
    vol  = sub2_info%dx**3
    G    = sub2_ramparam%factG
    nred = 10                                   !! l <= 2
    if(sub2_mp_lmax >= 3) nred = 23             !! + octupole (11-20), sum m x' r'^2 (21-23)
    if(sub2_mp_lmax >= 4) nred = 45             !! + l = 4 (24-38), sum m x'x' r'^2 (39-44), sum m r'^4 (45)

    !$omp barrier
    !$omp single
    sub2_redv = 0.0D0
    !$omp end single
    !$omp do collapse(2) private(i,j,k,key,key0,m,x,y,z,r2,px,py,pz,t) reduction(+:sub2_redv) schedule(static)
    do k=1, lv%khi
        do j=1, lv%jhi
            key0 = 1 + lv%nx*((j-lv%jlo) + lv%ny*(k-lv%klo))
            do i=1, lv%n
                key = key0 + i
                m  = (sub2_array(sind)%hydro(key,1) - rhobar)*vol
                x  = (dble(i)-0.5D0)*sub2_info%dx - half
                y  = (dble(j)-0.5D0)*sub2_info%dx - half
                z  = (dble(k)-0.5D0)*sub2_info%dx - half
                r2 = x*x + y*y + z*z
                sub2_redv(1)  = sub2_redv(1)  + m
                sub2_redv(2)  = sub2_redv(2)  + m*x
                sub2_redv(3)  = sub2_redv(3)  + m*y
                sub2_redv(4)  = sub2_redv(4)  + m*z
                sub2_redv(5)  = sub2_redv(5)  + m*(3.0D0*x*x - r2)
                sub2_redv(6)  = sub2_redv(6)  + m*(3.0D0*y*y - r2)
                sub2_redv(7)  = sub2_redv(7)  + m*(3.0D0*z*z - r2)
                sub2_redv(8)  = sub2_redv(8)  + m*3.0D0*x*y
                sub2_redv(9)  = sub2_redv(9)  + m*3.0D0*x*z
                sub2_redv(10) = sub2_redv(10) + m*3.0D0*y*z
                if(nred > 10) then
                    px(0) = 1.0D0;  py(0) = 1.0D0;  pz(0) = 1.0D0
                    do t=1, 4
                        px(t) = px(t-1)*x;  py(t) = py(t-1)*y;  pz(t) = pz(t-1)*z
                    end do
                    do t=1, 10
                        sub2_redv(10+t) = sub2_redv(10+t) + m*c3(t)*px(e3(1,t))*py(e3(2,t))*pz(e3(3,t))
                    end do
                    sub2_redv(21) = sub2_redv(21) + m*x*r2
                    sub2_redv(22) = sub2_redv(22) + m*y*r2
                    sub2_redv(23) = sub2_redv(23) + m*z*r2
                    if(nred > 23) then
                        do t=1, 15
                            sub2_redv(23+t) = sub2_redv(23+t) + m*c4(t)*px(e4(1,t))*py(e4(2,t))*pz(e4(3,t))
                        end do
                        do t=1, 6
                            sub2_redv(38+t) = sub2_redv(38+t) + m*c2(t)*px(e2(1,t))*py(e2(2,t))*pz(e2(3,t))*r2
                        end do
                        sub2_redv(45) = sub2_redv(45) + m*r2*r2
                    end if
                end if
            end do
        end do
    end do
    !$omp end do
    mp = sub2_redv

    !$omp do private(n,key,x,y,z,r2,r,rm,px,py,pz,t,s3,sv,s4,st) schedule(static)
    do n=1, lv%nghost
        key = lv%gkey(n)
        x  = (dble(sub2_key1tox(key))-0.5D0)*sub2_info%dx - half
        y  = (dble(sub2_key1toy(key))-0.5D0)*sub2_info%dx - half
        z  = (dble(sub2_key1toz(key))-0.5D0)*sub2_info%dx - half
        r2 = x*x + y*y + z*z
        r  = sqrt(r2)
        rm = mp(1)/r + (mp(2)*x + mp(3)*y + mp(4)*z)/(r2*r) &
           & + 0.5D0*( mp(5)*x*x + mp(6)*y*y + mp(7)*z*z &
           &         + 2.0D0*(mp(8)*x*y + mp(9)*x*z + mp(10)*y*z) )/(r2*r2*r)
        if(nred > 10) then
            !! l = 3: [5 S3 - 3 r^2 (x . V)] / (2 r^7), S3 = sum m (r . r')^3, V = sum m x' r'^2
            px(0) = 1.0D0;  py(0) = 1.0D0;  pz(0) = 1.0D0
            do t=1, 4
                px(t) = px(t-1)*x;  py(t) = py(t-1)*y;  pz(t) = pz(t-1)*z
            end do
            s3 = 0.0D0
            do t=1, 10
                s3 = s3 + mp(10+t)*px(e3(1,t))*py(e3(2,t))*pz(e3(3,t))
            end do
            sv = mp(21)*x + mp(22)*y + mp(23)*z
            rm = rm + 0.5D0*(5.0D0*s3 - 3.0D0*r2*sv)/(r2*r2*r2*r)
            if(nred > 23) then
                !! l = 4: [35 S4 - 30 r^2 S2 + 3 r^4 W] / (8 r^9)
                s4 = 0.0D0
                do t=1, 15
                    s4 = s4 + mp(23+t)*px(e4(1,t))*py(e4(2,t))*pz(e4(3,t))
                end do
                st = 0.0D0
                do t=1, 6
                    st = st + mp(38+t)*px(e2(1,t))*py(e2(2,t))*pz(e2(3,t))
                end do
                rm = rm + (35.0D0*s4 - 30.0D0*r2*st + 3.0D0*r2*r2*mp(45))/(8.0D0*r2*r2*r2*r2*r)
            end if
        end if
        lv%u(key) = -G*rm
    end do
    !$omp end do

    end associate

end subroutine sub2_pg_multipole
!################################################################
!################################################################
!################################################################
!################################################################
!! splitbc / massbc with sub2_mp_exact: exact potential of the grid gas at the ghosts
!! (once per fine step, from sub2_set_ghost_live, outside the parallel region)
!!   S_exact(x_g) = -G sum_c (rho_c - rhobar) P(c, x_g),  P = int_c dV/|x_g - x|
!!   (exact for a piecewise constant density), by FFT convolution with the cube
!!   kernel P(o dx) = dx^2 P1(o) over the period M = next power of 2 >= 2 sub2_nn.
!!   For the ghosts the offsets lie in [-N, N]; the only aliased pair (+-N when
!!   M = 2N) has equal kernel values, so the circular convolution is exact.
!!   The correction S_exact - S_mp (S_mp: sub2_pg_multipole of the same density) is
!!   added to phiext, so that at the later solves of the fine step the ghosts hold
!!   E + S_exact(t^n) + [S_mp(t) - S_mp(t^n)].
!!   Memory: M^3 complex work array and M^3 real kernel (N = 64: 34 + 17 MB).
subroutine sub2_pg_selfexact(sind)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind

    integer :: m, n, i, j, k, key, ia, ja, ka, ig
    real(sub2_dp) :: rhobar, dx, g, scl, fac
    real(sub2_dp), dimension(1:3) :: lo, hi, zero
    real(sub2_dp), external :: sub2_prismint

    n      = sub2_nn
    rhobar = sub2_ramparam%rho_tot
    dx     = sub2_info%dx
    g      = sub2_ramparam%factG
    m = 2
    do while(m < 2*n)
        m = 2*m
    end do

    !!----- Kernel transform (once per period)
    if(sub2_fftm /= m) then
        if(allocated(sub2_fftk)) deallocate(sub2_fftk)
        if(allocated(sub2_fftw)) deallocate(sub2_fftw)
        allocate(sub2_fftk(0:m-1,0:m-1,0:m-1), sub2_fftw(0:m-1,0:m-1,0:m-1))
        zero = 0.0D0
        !$omp parallel do collapse(2) private(i,j,k,ia,ja,ka,lo,hi) schedule(static)
        do k=0, m-1
            do j=0, m-1
                do i=0, m-1
                    ia = i;  if(i > m/2) ia = i - m
                    ja = j;  if(j > m/2) ja = j - m
                    ka = k;  if(k > m/2) ka = k - m
                    lo = dble((/ia, ja, ka/)) - 0.5D0
                    hi = lo + 1.0D0
                    sub2_fftw(i,j,k) = cmplx(sub2_prismint(lo, hi, zero), 0.0D0, kind=sub2_dp)
                end do
            end do
        end do
        !$omp end parallel do
        call sub2_fft_axis(sub2_fftw, m, 1, 1, 0, m-1, 0, m-1)
        call sub2_fft_axis(sub2_fftw, m, 2, 1, 0, m-1, 0, m-1)
        call sub2_fft_axis(sub2_fftw, m, 3, 1, 0, m-1, 0, m-1)
        sub2_fftk = real(sub2_fftw, kind=sub2_dp)          !! real and even kernel: real transform
        sub2_fftm = m
    end if

    !!----- Source (rho - rhobar) on the interior cells 1..N
    !$omp parallel do collapse(2) private(i,j,k,key) schedule(static)
    do k=0, m-1
        do j=0, m-1
            do i=0, m-1
                sub2_fftw(i,j,k) = (0.0D0, 0.0D0)
                if(i >= 1 .and. i <= n .and. j >= 1 .and. j <= n .and. k >= 1 .and. k <= n) then
                    key = sub2_keynto1(i,j,k)
                    sub2_fftw(i,j,k) = cmplx(sub2_array(sind)%hydro(key,1) - rhobar, 0.0D0, kind=sub2_dp)
                end if
            end do
        end do
    end do
    !$omp end parallel do

    !! forward: the source is zero outside 1..N, so the x pass needs only the lines
    !! with j, k in 1..N and the y pass those with k in 1..N
    call sub2_fft_axis(sub2_fftw, m, 1, 1, 1, n, 1, n)
    call sub2_fft_axis(sub2_fftw, m, 2, 1, 0, m-1, 1, n)
    call sub2_fft_axis(sub2_fftw, m, 3, 1, 0, m-1, 0, m-1)
    !$omp parallel do collapse(2) private(i,j,k) schedule(static)
    do k=0, m-1
        do j=0, m-1
            do i=0, m-1
                sub2_fftw(i,j,k) = sub2_fftw(i,j,k)*sub2_fftk(i,j,k)
            end do
        end do
    end do
    !$omp end parallel do
    !! inverse: only 0..N+1 is needed in every direction. The z pass is full; the y
    !! pass needs k in 0..N+1 (all i, which the x pass transforms next); the x pass
    !! needs j, k in 0..N+1
    call sub2_fft_axis(sub2_fftw, m, 3, -1, 0, m-1, 0, m-1)
    call sub2_fft_axis(sub2_fftw, m, 2, -1, 0, m-1, 0, n+1)
    call sub2_fft_axis(sub2_fftw, m, 1, -1, 0, n+1, 0, n+1)

    !!----- Multipole of the same density (level-0 ghosts of sub2_mg(0)%u; the solver
    !!       overwrites u from phi at its start). Orphaned work-sharing inside.
    !$omp parallel default(shared)
    call sub2_pg_multipole(sind, rhobar)
    !$omp end parallel

    !!----- phiext += S_exact - S_mp
    scl = 1.0D0/dble(m)**3
    fac = -g*dx*dx*scl
    !$omp parallel do private(ig,key,i,j,k) schedule(static)
    do ig=1, sub2_nghost
        key = sub2_ghostkey(ig)
        i = sub2_key1tox(key);  j = sub2_key1toy(key);  k = sub2_key1toz(key)
        sub2_array(sind)%phiext(ig) = sub2_array(sind)%phiext(ig) &
            & + fac*real(sub2_fftw(i,j,k), kind=sub2_dp) - sub2_mg(0)%u(key)
    end do
    !$omp end parallel do

end subroutine sub2_pg_selfexact
!################################################################
!################################################################
!################################################################
!################################################################
!! In-place complex FFT of w(0:m-1)^3 along one axis (1, 2, 3), m a power of 2,
!! for the lines whose two other indices lie in [lo1, hi1] x [lo2, hi2] (in the
!! order of the remaining axes); isign = 1: exp(-i k.x), -1: exp(+i k.x),
!! unnormalised. Radix-2, OpenMP over the lines.
subroutine sub2_fft_axis(w, m, axis, isign, lo1, hi1, lo2, hi2)
    use sub2_commons
    implicit none

    integer, intent(in) :: m, axis, isign, lo1, hi1, lo2, hi2
    complex(sub2_dp), dimension(0:m-1,0:m-1,0:m-1), intent(inout) :: w

    integer :: a, b
    complex(sub2_dp), dimension(0:m/2-1) :: wt
    complex(sub2_dp), dimension(0:m-1) :: line
    real(sub2_dp) :: ang

    do a=0, m/2-1
        ang   = -2.0D0*acos(-1.0D0)*dble(a)/dble(m)*dble(isign)
        wt(a) = cmplx(cos(ang), sin(ang), kind=sub2_dp)
    end do

    select case(axis)
    case(1)
        !$omp parallel do collapse(2) private(a,b) schedule(static)
        do b=lo2, hi2
            do a=lo1, hi1
                call fft1(w(:,a,b))
            end do
        end do
        !$omp end parallel do
    case(2)
        !$omp parallel do collapse(2) private(a,b,line) schedule(static)
        do b=lo2, hi2
            do a=lo1, hi1
                line = w(a,:,b)
                call fft1(line)
                w(a,:,b) = line
            end do
        end do
        !$omp end parallel do
    case default
        !$omp parallel do collapse(2) private(a,b,line) schedule(static)
        do b=lo2, hi2
            do a=lo1, hi1
                line = w(a,b,:)
                call fft1(line)
                w(a,b,:) = line
            end do
        end do
        !$omp end parallel do
    end select

contains
    !! Iterative radix-2 FFT of one line (bit reversal, then butterflies)
    subroutine fft1(x)
        complex(sub2_dp), dimension(0:m-1), intent(inout) :: x
        complex(sub2_dp) :: u, v, tmp
        integer :: ii, jj, kk, len, half, st, s0
        jj = 0
        do ii=0, m-2
            if(ii < jj) then
                tmp = x(ii);  x(ii) = x(jj);  x(jj) = tmp
            end if
            kk = m/2
            do while(kk <= jj)
                jj = jj - kk
                kk = kk/2
            end do
            jj = jj + kk
        end do
        len = 2
        do while(len <= m)
            half = len/2
            st   = m/len
            do s0=0, m-1, len
                do kk=0, half-1
                    u = x(s0+kk)
                    v = x(s0+kk+half)*wt(kk*st)
                    x(s0+kk)      = u + v
                    x(s0+kk+half) = u - v
                end do
            end do
            len = 2*len
        end do
    end subroutine fft1
end subroutine sub2_fft_axis
!################################################################
!################################################################
!################################################################
!################################################################
!! Red-black SOR on level 0
subroutine sub2_pg_sor(mode0, niter, res)
    use sub2_commons
    implicit none

    integer, intent(in) :: mode0
    integer, intent(out) :: niter
    real(sub2_dp), intent(out) :: res

    integer, parameter :: ncheck = 10
    real(sub2_dp) :: omega, target

    omega = 2.0D0/(1.0D0 + sin(acos(-1.0D0)/dble(sub2_nn+1)))

    call sub2_pg_setghost(0, sub2_mg(0)%u, mode0)
    call sub2_pg_target(target, res, mode0)
    niter = 0
    do while(res > target .and. niter < sub2_poisson_maxiter)
        call sub2_pg_smooth(0, sub2_mg(0)%u, sub2_mg(0)%f, ncheck, omega, mode0)
        niter = niter + ncheck
        call sub2_pg_resid(0, sub2_mg(0)%u, sub2_mg(0)%f, sub2_mg(0)%r, res)
    end do

end subroutine sub2_pg_sor
!################################################################
!################################################################
!################################################################
!################################################################
!! Conjugate gradient on level 0 for A u = b, A = -Lap, b = -f
!!   Search directions have homogeneous ghosts (0 for Dirichlet, wrapped for
!!   periodic); the Dirichlet values enter through the initial residual.
subroutine sub2_pg_cg(mode0, niter, res)
    use sub2_commons
    implicit none

    integer, intent(in) :: mode0
    integer, intent(out) :: niter
    real(sub2_dp), intent(out) :: res

    integer :: i, j, k, key, key0, pmode
    real(sub2_dp) :: target, rr, rrnew, pq, alpha, beta, ncell

    !! Arrays: u = sub2_mg(0)%u, r = sub2_mg(0)%r, p = sub2_pwork(:,1), q = sub2_pwork(:,2)
    !! (passed explicitly, never through associate names: no copy-in/out in the parallel region)
    ncell = dble(sub2_nn)**sub2_ndim
    pmode = 1                                   !! p ghosts = 0
    if(mode0 == 3) pmode = 3                    !! periodic

    call sub2_pg_setghost(0, sub2_mg(0)%u, mode0)
    call sub2_pg_target(target, res, mode0)             !! r = f - Lap u
    niter = 0
    if(res <= target) return

    !! CG residual b - A u = -(f - Lap u)
    !$omp do collapse(2) private(i,j,k,key,key0) schedule(static)
    do k=1, sub2_mg(0)%khi
        do j=1, sub2_mg(0)%jhi
            key0 = 1 + sub2_mg(0)%nx*((j-sub2_mg(0)%jlo) + sub2_mg(0)%ny*(k-sub2_mg(0)%klo))
            do i=1, sub2_mg(0)%n
                key = key0 + i
                sub2_mg(0)%r(key) = -sub2_mg(0)%r(key)
                sub2_pwork(key,1) = sub2_mg(0)%r(key)
            end do
        end do
    end do
    !$omp end do
    call sub2_pg_setghost(0, sub2_pwork(:,1), pmode)
    call sub2_pg_dot(0, sub2_mg(0)%r, sub2_mg(0)%r, rr)

    do while(niter < sub2_poisson_maxiter)
        niter = niter + 1
        call sub2_pg_lapneg(0, sub2_pwork(:,1), sub2_pwork(:,2))     !! q = A p
        call sub2_pg_dot(0, sub2_pwork(:,1), sub2_pwork(:,2), pq)
        alpha = rr/pq

        !$omp do collapse(2) private(i,j,k,key,key0) schedule(static)
        do k=1, sub2_mg(0)%khi
            do j=1, sub2_mg(0)%jhi
                key0 = 1 + sub2_mg(0)%nx*((j-sub2_mg(0)%jlo) + sub2_mg(0)%ny*(k-sub2_mg(0)%klo))
                do i=1, sub2_mg(0)%n
                    key = key0 + i
                    sub2_mg(0)%u(key) = sub2_mg(0)%u(key) + alpha*sub2_pwork(key,1)
                    sub2_mg(0)%r(key) = sub2_mg(0)%r(key) - alpha*sub2_pwork(key,2)
                end do
            end do
        end do
        !$omp end do

        call sub2_pg_dot(0, sub2_mg(0)%r, sub2_mg(0)%r, rrnew)
        res = sqrt(rrnew/ncell)
        if(res <= target) exit

        beta = rrnew/rr
        rr   = rrnew
        !$omp do collapse(2) private(i,j,k,key,key0) schedule(static)
        do k=1, sub2_mg(0)%khi
            do j=1, sub2_mg(0)%jhi
                key0 = 1 + sub2_mg(0)%nx*((j-sub2_mg(0)%jlo) + sub2_mg(0)%ny*(k-sub2_mg(0)%klo))
                do i=1, sub2_mg(0)%n
                    key = key0 + i
                    sub2_pwork(key,1) = sub2_mg(0)%r(key) + beta*sub2_pwork(key,1)
                end do
            end do
        end do
        !$omp end do
        call sub2_pg_setghost(0, sub2_pwork(:,1), pmode)
    end do

    call sub2_pg_setghost(0, sub2_mg(0)%u, mode0)

end subroutine sub2_pg_cg
!################################################################
!################################################################
!################################################################
!################################################################
!! Multigrid V-cycles
!!   Level 0 keeps its boundary (mode0: fixed or periodic); the coarse levels
!!   solve the error equation with homogeneous boundaries (mirror: zero at the
!!   face, or periodic).
subroutine sub2_pg_mg(mode0, niter, res)
    use sub2_commons
    implicit none

    integer, intent(in) :: mode0
    integer, intent(out) :: niter
    real(sub2_dp), intent(out) :: res

    integer, parameter :: npre = 2, npost = 2
    integer :: l, lc, modec, ncoarse, key
    real(sub2_dp) :: target, omegac

    modec = 2                                   !! mirror
    if(mode0 == 3) modec = 3                    !! periodic
    lc = sub2_mg_nlev - 1
    ncoarse = max(20, 4*sub2_mg(lc)%n)
    omegac  = 2.0D0/(1.0D0 + sin(acos(-1.0D0)/dble(sub2_mg(lc)%n+1)))

    call sub2_pg_setghost(0, sub2_mg(0)%u, mode0)
    call sub2_pg_target(target, res, mode0)
    niter = 0

    do while(res > target .and. niter < sub2_poisson_maxiter)
        niter = niter + 1

        !! Down: smooth, residual, restrict
        do l=0, lc-1
            call sub2_pg_smooth(l, sub2_mg(l)%u, sub2_mg(l)%f, npre, 1.0D0, lmode(l))
            call sub2_pg_resid(l, sub2_mg(l)%u, sub2_mg(l)%f, sub2_mg(l)%r, res)
            call sub2_pg_restrict(l, sub2_mg(l)%r, sub2_mg(l+1)%f)
            !$omp do schedule(static)
            do key=1, sub2_mg(l+1)%ntot
                sub2_mg(l+1)%u(key) = 0.0D0
            end do
            !$omp end do
        end do

        !! Coarsest level
        call sub2_pg_smooth(lc, sub2_mg(lc)%u, sub2_mg(lc)%f, ncoarse, omegac, lmode(lc))

        !! Up: prolongate the correction, smooth
        do l=lc-1, 0, -1
            call sub2_pg_setghost(l+1, sub2_mg(l+1)%u, lmode(l+1))
            call sub2_pg_prolong(l, sub2_mg(l+1)%u, sub2_mg(l)%u)
            call sub2_pg_setghost(l, sub2_mg(l)%u, lmode(l))
            call sub2_pg_smooth(l, sub2_mg(l)%u, sub2_mg(l)%f, npost, 1.0D0, lmode(l))
        end do

        call sub2_pg_resid(0, sub2_mg(0)%u, sub2_mg(0)%f, sub2_mg(0)%r, res)
    end do

contains
    integer function lmode(ll)
        integer, intent(in) :: ll
        lmode = modec
        if(ll == 0) lmode = mode0
    end function lmode
end subroutine sub2_pg_mg
!################################################################
!################################################################
!################################################################
!################################################################
!! Stopping criterion: target = tol * rms(b), res = rms of the initial residual
!! (sub2_mg(0)%r is filled). b is the right-hand side of the linear system of the
!! interior cells:
!!   Dirichlet ghosts (mode0 = 0): b = f - (sum of the ghost neighbours)/dx^2, i.e.
!!     the source and the boundary values together. With f alone the target would
!!     be unreachable when the source is negligible but the boundary is not (gas
!!     at the density floor inside a live boundary): the residual cannot fall
!!     below the round-off of the boundary terms.
!!   periodic (mode0 = 3): b = f.
!! If b = 0: tol * rms(initial residual).
subroutine sub2_pg_target(target, res, mode0)
    use sub2_commons
    implicit none

    real(sub2_dp), intent(out) :: target, res
    integer, intent(in) :: mode0

    integer :: i, j, k, key, key0, sy, sz, n
    real(sub2_dp) :: bb, ncell, idx2, gs

    ncell = dble(sub2_nn)**sub2_ndim
    if(mode0 == 0) then
        associate(lv => sub2_mg(0), u => sub2_mg(0)%u, f => sub2_mg(0)%f)
        sy   = lv%sy
        sz   = lv%sz
        n    = lv%n
        idx2 = 1.0D0/lv%dx**2
        !$omp barrier
        !$omp single
        sub2_red = 0.0D0
        !$omp end single
        !$omp do collapse(2) private(i,j,k,key,key0,gs) reduction(+:sub2_red) schedule(static)
        do k=1, lv%khi
            do j=1, lv%jhi
                key0 = 1 + lv%nx*((j-lv%jlo) + lv%ny*(k-lv%klo))
                do i=1, lv%n
                    key = key0 + i
                    gs = gv(key+1) + gv(key-1) + gv(key+sy) + gv(key-sy) + gv(key+sz) + gv(key-sz)
                    sub2_red = sub2_red + (f(key) - gs*idx2)**2
                end do
            end do
        end do
        !$omp end do
        bb = sub2_red
        end associate
    else
        call sub2_pg_dot(0, sub2_mg(0)%f, sub2_mg(0)%f, bb)
    end if
    call sub2_pg_resid(0, sub2_mg(0)%u, sub2_mg(0)%f, sub2_mg(0)%r, res)
    if(bb > 0.0D0) then
        target = sub2_poisson_tol*sqrt(bb/ncell)
    else
        target = sub2_poisson_tol*res
    end if

contains
    !! level-0 value at kk if kk is a ghost cell (index 0 or N+1 in some direction),
    !! else 0 (inactive directions keep index 1, and their stencil points to the cell itself)
    real(sub2_dp) function gv(kk)
        integer, intent(in) :: kk
        integer :: ix, iy, iz
        ix = sub2_key1tox(kk);  iy = sub2_key1toy(kk);  iz = sub2_key1toz(kk)
        gv = 0.0D0
        if(ix == 0 .or. ix == n+1 .or. iy == 0 .or. iy == n+1 .or. iz == 0 .or. iz == n+1) gv = sub2_mg(0)%u(kk)
    end function gv
end subroutine sub2_pg_target
!################################################################
!################################################################
!################################################################
!################################################################
!! Ghost cells of a level array x
!!   mode 0: fixed (nothing), 1: zero, 2: mirror (zero at the face), 3: periodic
subroutine sub2_pg_setghost(l, x, mode)
    use sub2_commons
    implicit none

    integer, intent(in) :: l, mode
    real(sub2_dp), dimension(1:sub2_mg(l)%ntot), intent(inout) :: x

    integer :: n

    select case(mode)
    case(1)
        !$omp do schedule(static)
        do n=1, sub2_mg(l)%nghost
            x(sub2_mg(l)%gkey(n)) = 0.0D0
        end do
        !$omp end do
    case(2)
        !$omp do schedule(static)
        do n=1, sub2_mg(l)%nghost
            x(sub2_mg(l)%gkey(n)) = -x(sub2_mg(l)%gclamp(n))
        end do
        !$omp end do
    case(3)
        !$omp do schedule(static)
        do n=1, sub2_mg(l)%nghost
            x(sub2_mg(l)%gkey(n)) = x(sub2_mg(l)%gwrap(n))
        end do
        !$omp end do
    case default
    end select

end subroutine sub2_pg_setghost
!################################################################
!################################################################
!################################################################
!################################################################
!! Red-black (SOR) sweeps on level l: niter x (red, ghosts, black, ghosts)
!!   u <- u + omega*(u_GS - u),  u_GS = (sum of active neighbours - dx^2 f)/(2d)
!!   Inactive strides are 0, so the 6-point sum contains 2(3-d) copies of u.
subroutine sub2_pg_smooth(l, u, f, niter, omega, mode)
    use sub2_commons
    implicit none

    integer, intent(in) :: l, niter, mode
    real(sub2_dp), intent(in) :: omega
    real(sub2_dp), dimension(1:sub2_mg(l)%ntot), intent(inout) :: u
    real(sub2_dp), dimension(1:sub2_mg(l)%ntot), intent(in) :: f

    integer :: it, color, i, j, k, i0, key, key0, sy, sz
    real(sub2_dp) :: dx2, c2, s6, ugs

    sy  = sub2_mg(l)%sy
    sz  = sub2_mg(l)%sz
    dx2 = sub2_mg(l)%dx**2
    c2  = dble(2*(3-sub2_ndim))

    associate(lv => sub2_mg(l))
    do it=1, niter
        do color=0, 1
            !$omp do collapse(2) private(i,j,k,i0,key,key0,s6,ugs) schedule(static)
            do k=1, lv%khi
                do j=1, lv%jhi
                    key0 = 1 + lv%nx*((j-lv%jlo) + lv%ny*(k-lv%klo))
                    i0 = 1 + mod(1+j+k+color, 2)            !! (i+j+k) mod 2 == color
                    do i=i0, lv%n, 2
                        key = key0 + i
                        s6  = u(key+1) + u(key-1) + u(key+sy) + u(key-sy) + u(key+sz) + u(key-sz)
                        ugs = (s6 - c2*u(key) - dx2*f(key))/dble(2*sub2_ndim)
                        u(key) = u(key) + omega*(ugs - u(key))
                    end do
                end do
            end do
            !$omp end do
            call sub2_pg_setghost(l, u, mode)
        end do
    end do
    end associate

end subroutine sub2_pg_smooth
!################################################################
!################################################################
!################################################################
!################################################################
!! Residual r = f - Lap(u) on the interior of level l, and its rms
subroutine sub2_pg_resid(l, u, f, r, rms)
    use sub2_commons
    implicit none

    integer, intent(in) :: l
    real(sub2_dp), dimension(1:sub2_mg(l)%ntot), intent(in) :: u, f
    real(sub2_dp), dimension(1:sub2_mg(l)%ntot), intent(inout) :: r
    real(sub2_dp), intent(out) :: rms

    integer :: i, j, k, key, key0, sy, sz
    real(sub2_dp) :: idx2, lap

    sy   = sub2_mg(l)%sy
    sz   = sub2_mg(l)%sz
    idx2 = 1.0D0/sub2_mg(l)%dx**2

    associate(lv => sub2_mg(l))
    !$omp barrier
    !$omp single
    sub2_red = 0.0D0
    !$omp end single
    !$omp do collapse(2) private(i,j,k,key,key0,lap) reduction(+:sub2_red) schedule(static)
    do k=1, lv%khi
        do j=1, lv%jhi
            key0 = 1 + lv%nx*((j-lv%jlo) + lv%ny*(k-lv%klo))
            do i=1, lv%n
                key = key0 + i
                lap = (u(key+1) + u(key-1) + u(key+sy) + u(key-sy) + u(key+sz) + u(key-sz) - 6.0D0*u(key))*idx2
                r(key) = f(key) - lap
                sub2_red = sub2_red + r(key)**2
            end do
        end do
    end do
    !$omp end do
    rms = sqrt(sub2_red/dble(lv%n)**sub2_ndim)
    end associate

end subroutine sub2_pg_resid
!################################################################
!################################################################
!################################################################
!################################################################
!! y = -Lap(x) on the interior of level l (x ghosts must be set)
subroutine sub2_pg_lapneg(l, x, y)
    use sub2_commons
    implicit none

    integer, intent(in) :: l
    real(sub2_dp), dimension(1:sub2_mg(l)%ntot), intent(in) :: x
    real(sub2_dp), dimension(1:sub2_mg(l)%ntot), intent(inout) :: y

    integer :: i, j, k, key, key0, sy, sz
    real(sub2_dp) :: idx2

    sy   = sub2_mg(l)%sy
    sz   = sub2_mg(l)%sz
    idx2 = 1.0D0/sub2_mg(l)%dx**2

    associate(lv => sub2_mg(l))
    !$omp do collapse(2) private(i,j,k,key,key0) schedule(static)
    do k=1, lv%khi
        do j=1, lv%jhi
            key0 = 1 + lv%nx*((j-lv%jlo) + lv%ny*(k-lv%klo))
            do i=1, lv%n
                key = key0 + i
                y(key) = -(x(key+1) + x(key-1) + x(key+sy) + x(key-sy) + x(key+sz) + x(key-sz) - 6.0D0*x(key))*idx2
            end do
        end do
    end do
    !$omp end do
    end associate

end subroutine sub2_pg_lapneg
!################################################################
!################################################################
!################################################################
!################################################################
!! Interior dot product of two level arrays (shared reduction, same value on every thread)
subroutine sub2_pg_dot(l, a, b, res)
    use sub2_commons
    implicit none

    integer, intent(in) :: l
    real(sub2_dp), dimension(1:sub2_mg(l)%ntot), intent(in) :: a, b
    real(sub2_dp), intent(out) :: res

    integer :: i, j, k, key, key0

    associate(lv => sub2_mg(l))
    !$omp barrier
    !$omp single
    sub2_red = 0.0D0
    !$omp end single
    !$omp do collapse(2) private(i,j,k,key,key0) reduction(+:sub2_red) schedule(static)
    do k=1, lv%khi
        do j=1, lv%jhi
            key0 = 1 + lv%nx*((j-lv%jlo) + lv%ny*(k-lv%klo))
            do i=1, lv%n
                key = key0 + i
                sub2_red = sub2_red + a(key)*b(key)
            end do
        end do
    end do
    !$omp end do
    res = sub2_red
    end associate

end subroutine sub2_pg_dot
!################################################################
!################################################################
!################################################################
!################################################################
!! Interior sum of a level array
subroutine sub2_pg_sum(l, a, res)
    use sub2_commons
    implicit none

    integer, intent(in) :: l
    real(sub2_dp), dimension(1:sub2_mg(l)%ntot), intent(in) :: a
    real(sub2_dp), intent(out) :: res

    integer :: i, j, k, key, key0

    associate(lv => sub2_mg(l))
    !$omp barrier
    !$omp single
    sub2_red = 0.0D0
    !$omp end single
    !$omp do collapse(2) private(i,j,k,key,key0) reduction(+:sub2_red) schedule(static)
    do k=1, lv%khi
        do j=1, lv%jhi
            key0 = 1 + lv%nx*((j-lv%jlo) + lv%ny*(k-lv%klo))
            do i=1, lv%n
                key = key0 + i
                sub2_red = sub2_red + a(key)
            end do
        end do
    end do
    !$omp end do
    res = sub2_red
    end associate

end subroutine sub2_pg_sum
!################################################################
!################################################################
!################################################################
!################################################################
!! Restriction l -> l+1: coarse value = mean of the 2^d fine children
subroutine sub2_pg_restrict(l, rf, fc)
    use sub2_commons
    implicit none

    integer, intent(in) :: l
    real(sub2_dp), dimension(1:sub2_mg(l)%ntot), intent(in) :: rf
    real(sub2_dp), dimension(1:sub2_mg(l+1)%ntot), intent(inout) :: fc

    integer :: ic, jc, kc, ii, jj, kk, i, j, k, dj, dk, keyc
    real(sub2_dp) :: s, wch

    dj = 0; dk = 0
    if(sub2_ndim >= 2) dj = 1
    if(sub2_ndim >= 3) dk = 1
    wch = 1.0D0/dble(2**sub2_ndim)

    associate(lf => sub2_mg(l), lc => sub2_mg(l+1))
    !$omp do collapse(2) private(ic,jc,kc,ii,jj,kk,i,j,k,keyc,s) schedule(static)
    do kc=1, lc%khi
        do jc=1, lc%jhi
            do ic=1, lc%n
                s = 0.0D0
                do kk=0, dk
                    k = (kc-1)*(1+dk) + 1 + kk          !! 2kc-1+kk (active) or 1
                    do jj=0, dj
                        j = (jc-1)*(1+dj) + 1 + jj
                        do ii=0, 1
                            i = 2*ic - 1 + ii
                            s = s + rf(1 + i + lf%nx*((j-lf%jlo) + lf%ny*(k-lf%klo)))
                        end do
                    end do
                end do
                keyc = 1 + ic + lc%nx*((jc-lc%jlo) + lc%ny*(kc-lc%klo))
                fc(keyc) = s*wch
            end do
        end do
    end do
    !$omp end do
    end associate

end subroutine sub2_pg_restrict
!################################################################
!################################################################
!################################################################
!################################################################
!! Prolongation l+1 -> l, added to uf: (bi/tri)linear in cell-centred
!! coordinates, weights 3/4 (parent) and 1/4 (neighbour on the side of the
!! fine cell) per active dimension. Coarse ghosts must be set.
subroutine sub2_pg_prolong(l, uc, uf)
    use sub2_commons
    implicit none

    integer, intent(in) :: l
    real(sub2_dp), dimension(1:sub2_mg(l+1)%ntot), intent(in) :: uc
    real(sub2_dp), dimension(1:sub2_mg(l)%ntot), intent(inout) :: uf

    integer :: i, j, k, key, key0, a, b, c, na, nb
    integer, dimension(0:1) :: ix, iy, iz
    real(sub2_dp), dimension(0:1) :: wx, wy, wz
    real(sub2_dp) :: s

    na = 0; nb = 0
    if(sub2_ndim >= 2) na = 1
    if(sub2_ndim >= 3) nb = 1

    associate(lf => sub2_mg(l), lc => sub2_mg(l+1))
    !$omp do collapse(2) private(i,j,k,key,key0,a,b,c,ix,iy,iz,wx,wy,wz,s) schedule(static)
    do k=1, lf%khi
        do j=1, lf%jhi
            key0 = 1 + lf%nx*((j-lf%jlo) + lf%ny*(k-lf%klo))
            call cweights(j, na, iy, wy)
            call cweights(k, nb, iz, wz)
            do i=1, lf%n
                key = key0 + i
                call cweights(i, 1, ix, wx)
                s = 0.0D0
                do c=0, nb
                    do b=0, na
                        do a=0, 1
                            s = s + wx(a)*wy(b)*wz(c)*uc(1 + ix(a) + lc%nx*((iy(b)-lc%jlo) + lc%ny*(iz(c)-lc%klo)))
                        end do
                    end do
                end do
                uf(key) = uf(key) + s
            end do
        end do
    end do
    !$omp end do
    end associate

contains
    !! Coarse indices and weights of fine index ii along one dimension
    !!   active (act = 1): parent (ii+1)/2 (3/4) and its neighbour on the side of ii (1/4)
    !!   inactive (act = 0): index 1, weight 1
    subroutine cweights(ii, act, ic, w)
        integer, intent(in) :: ii, act
        integer, dimension(0:1), intent(out) :: ic
        real(sub2_dp), dimension(0:1), intent(out) :: w
        if(act == 0) then
            ic = 1;  w = (/1.0D0, 0.0D0/)
            return
        end if
        ic(0) = (ii+1)/2
        ic(1) = ic(0) + merge(-1, 1, mod(ii,2) == 1)
        w = (/0.75D0, 0.25D0/)
    end subroutine cweights
end subroutine sub2_pg_prolong
!################################################################
!################################################################
!################################################################
!################################################################
!! Lattice Green function of the (2d+1)-point Laplacian, d = 3 (splitbc2/3)
!!   g on the unit lattice:  sum_nb g(n+e) - 6 g(n) = delta(n,0),
!!   g(n) -> -1/(4 pi |n|) for |n| -> infinity  (g(0) = -0.25273..., g(1,0,0) = g(0) + 1/6).
!!   A point mass m in one finest RAMSES cell (size Dx) gives the RAMSES
!!   potential phi(n) = 4 pi G m/Dx * g(n) at the cell centres (free space).
!!   Computed once by CG on the cube |n_d| <= nb with Dirichlet -1/(4 pi |n|)
!!   on its faces (boundary error O(nb^-3), smooth, absorbed by E), stored for
!!   0 <= n_d <= sub2_lgf_n (symmetric in sign and permutation).
subroutine sub2_lgf_init()
    use sub2_commons
    implicit none

    integer, parameter :: nb = 24, ng = 12, itmax = 5000
    integer :: i, j, k, it
    real(sub2_dp) :: pi4, rr, alpha, beta, rz, rzold, pap, r0
    real(sub2_dp), dimension(:,:,:), allocatable :: x, r, p, ap

    pi4 = 4.0D0*acos(-1.0D0)
    allocate(x(-nb:nb,-nb:nb,-nb:nb), r(-nb:nb,-nb:nb,-nb:nb), p(-nb:nb,-nb:nb,-nb:nb), ap(-nb:nb,-nb:nb,-nb:nb))
    x = 0.0D0;  r = 0.0D0;  p = 0.0D0;  ap = 0.0D0

    !! Dirichlet faces
    do k=-nb, nb
        do j=-nb, nb
            do i=-nb, nb
                if(max(abs(i), abs(j), abs(k)) == nb) then
                    rr = sqrt(dble(i*i + j*j + k*k))
                    x(i,j,k) = -1.0D0/(pi4*rr)
                end if
            end do
        end do
    end do

    !! CG on A = -Lap (interior): A x = -delta  ->  r = b - A x
    do k=-nb+1, nb-1
        do j=-nb+1, nb-1
            do i=-nb+1, nb-1
                r(i,j,k) = -(6.0D0*x(i,j,k) - x(i-1,j,k) - x(i+1,j,k) - x(i,j-1,k) - x(i,j+1,k) &
                         & - x(i,j,k-1) - x(i,j,k+1))
            end do
        end do
    end do
    r(0,0,0) = r(0,0,0) - 1.0D0
    p  = r
    rz = sum(r*r)
    r0 = sqrt(rz)
    do it=1, itmax
        do k=-nb+1, nb-1
            do j=-nb+1, nb-1
                do i=-nb+1, nb-1
                    ap(i,j,k) = 6.0D0*p(i,j,k) - p(i-1,j,k) - p(i+1,j,k) - p(i,j-1,k) - p(i,j+1,k) &
                              & - p(i,j,k-1) - p(i,j,k+1)
                end do
            end do
        end do
        pap   = sum(p*ap)
        alpha = rz/pap
        x     = x + alpha*p
        r     = r - alpha*ap
        rzold = rz
        rz    = sum(r*r)
        if(sqrt(rz) <= 1.0D-13*r0) exit
        beta  = rz/rzold
        p     = r + beta*p
    end do

    sub2_lgf_n = ng
    if(allocated(sub2_lgf)) deallocate(sub2_lgf)
    allocate(sub2_lgf(0:ng, 0:ng, 0:ng))
    sub2_lgf = x(0:ng, 0:ng, 0:ng)
    deallocate(x, r, p, ap)

    if(sub2_debug .and. sub2_ramparam%myid == 1) then
        write(*,'(a,i5,a,es13.5,a,2f12.7)') ' SUBSUB sub2_lgf_init: CG iterations =', it, &
            & '   residual =', sqrt(rz)/r0, '   g(0), g(1,0,0) =', sub2_lgf(0,0,0), sub2_lgf(1,0,0)
    end if

end subroutine sub2_lgf_init
!################################################################
!################################################################
!################################################################
!################################################################
!! Energy-conserving gravity source (sub2_grav_econs, kdk; inside the parallel region)
!!   At the end of a sub-step dt (after the second half kick):
!!     E_i <- E_i - dt/(2 dx) sum_d [ F_d(i+1/2) (pb_(i+1) - pb_i) + F_d(i-1/2) (pb_i - pb_(i-1)) ]
!!                - ekick_i,                   pb = (phi_old + phi)/2
!!   F_d = face mass flux of the hydro step (sub2_hfm), phi_old = phi before the Poisson
!!   solve of the sub-step (sub2_phiold), ekick = kinetic energy added by the two half
!!   kicks (sub2_ekick, reset here). The work of each face is split half and half
!!   between its two cells, so the sum over the cells is -sum_faces F dphi: with
!!   pb time-centred this is minus the change of W = 1/2 sum rho phi (self-gravity,
!!   exact for a symmetric Green function) and of sum rho phi_sink (static sink), so
!!   K + U + W is conserved up to the Poisson tolerance and the boundary faces.
!!   The momentum kicks are unchanged; the difference between the flux work and the
!!   kick energy goes into the internal energy, floored as in sub2_godunov.
subroutine sub2_grav_ecorr(sind, dt)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind
    real(sub2_dp), intent(in) :: dt

    integer :: i, j, k, key, key0, d, s, ie, nd
    integer, dimension(1:3) :: str
    real(sub2_dp) :: c, w, pb0, pbp, pbm, ekin, eint, efloor

    nd  = sub2_ndim
    ie  = nd + 2
    str = (/1, sub2_mg(0)%sy, sub2_mg(0)%sz/)
    c   = dt/(2.0D0*sub2_info%dx)
    efloor = sub2_ramparam%efloor

    associate(lv => sub2_mg(0), h => sub2_array(sind)%hydro, phi => sub2_array(sind)%phi, &
        & po => sub2_phiold, fm => sub2_hfm)
    !$omp do collapse(2) private(i,j,k,key,key0,d,s,w,pb0,pbp,pbm,ekin,eint) schedule(static)
    do k=1, lv%khi
        do j=1, lv%jhi
            key0 = 1 + lv%nx*((j-lv%jlo) + lv%ny*(k-lv%klo))
            do i=1, lv%n
                key = key0 + i
                pb0 = 0.5D0*(po(key) + phi(key))
                w = 0.0D0
                do d=1, nd
                    s   = str(d)
                    pbp = 0.5D0*(po(key+s) + phi(key+s))
                    pbm = 0.5D0*(po(key-s) + phi(key-s))
                    w   = w + fm(key+s,d)*(pbp - pb0) + fm(key,d)*(pb0 - pbm)
                end do
                h(key,ie) = h(key,ie) - c*w - sub2_ekick(key)
                sub2_ekick(key) = 0.0D0
                ekin = 0.0D0
                do d=1, nd
                    ekin = ekin + h(key,1+d)**2
                end do
                ekin = 0.5D0*ekin/h(key,1)
                eint = h(key,ie) - ekin
                if(eint < h(key,1)*efloor) h(key,ie) = ekin + h(key,1)*efloor
            end do
        end do
    end do
    !$omp end do
    end associate

end subroutine sub2_grav_ecorr
!################################################################
!################################################################
!################################################################
!################################################################
!! sub2_grav_econs: keep phi before the Poisson solve of the sub-step (all keys,
!! ghosts included) for sub2_grav_ecorr  (inside the parallel region)
subroutine sub2_grav_keepphi(sind)
    use sub2_commons
    implicit none
    integer, intent(in) :: sind
    integer :: key
    !$omp do schedule(static)
    do key=1, sub2_info%ntot
        sub2_phiold(key) = sub2_array(sind)%phi(key)
    end do
    !$omp end do
end subroutine sub2_grav_keepphi
