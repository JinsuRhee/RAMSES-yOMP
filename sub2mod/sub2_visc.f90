!################################################################
!################################################################
!################################################################
!################################################################
!! Viscosity of one grid over dt (sub2_visc /= 'none'), once per sub-step after the
!! hydro step (called inside the sub-cycle parallel region; orphaned !$omp do as
!! sub2_godunov, also works serially).
!!
!!   Navier-Stokes shear stress (no bulk viscosity), d = sub2_ndim:
!!     tau_ij = mu (d_i v_j + d_j v_i - 2/3 delta_ij div v),   mu = rho nu
!!     d(rho v_j)/dt = d_i tau_ij,   dE/dt = d_i (tau_ij v_j)   (viscous heating included)
!!   nu: 'const' sub2_visc_nu; 'alpha' sub2_visc_alpha c_s H, H = min(c_s/Omega, r)
!!   (the scale height does not exceed r: no blow-up where the gravity is weak), with
!!   Omega^2 = max(-g.r_hat, 0)/r, g = -grad phi (central difference of the grid
!!   potential, as sub2_kick), r from the grid centre (the sink); nu = 0 where the
!!   gravity points outward. sub2_visc_vsup > 0: nu = 0 where |v_t| <= sub2_visc_vsup
!!   v_circ (v_t perpendicular to r, v_circ^2 = r max(-g.r_hat, 0)) and, for 'alpha',
!!   where c_s >= v_circ (pressure-supported gas, e.g. a hot atmosphere, is no disk).
!!
!!   Discretisation (conservative, second order): fluxes on the faces of the interior
!!   cells, F_j = -tau_dj (momentum), F_E = -tau_dj v_j (energy), with
!!     d_d v_j (normal)       = (v_j(b) - v_j(a))/dx
!!     d_t v_j (t /= d)       = mean of the central differences in a and b
!!     v_j (energy flux)      = (v_j(a) + v_j(b))/2
!!     mu at the face         = harmonic mean 2 mu_a mu_b/(mu_a + mu_b)
!!   for the face between a and b along d. The velocities are those at the start of the
!!   viscous step (unsplit); the directions are added one after the other.
!!   Ghosts: periodic, the wrapped interior cell (the fluxes through the boundary are
!!   computed); otherwise mu = 0 there, hence no viscous flux through the grid boundary
!!   (the grid conserves mass, momentum and energy; the exchange with RAMSES through
!!   bflux is unchanged), and the velocity of the nearest interior cell for the
!!   transverse differences. The harmonic mean also gives no flux next to a cell with
!!   nu = 0 (vsup, outward gravity).
!!   Floor afterwards: internal energy >= rho smallp/(gamma - 1) (as sub2_godunov).
!!
!!   Time step: explicit diffusion, n = ceil(dt/dt_visc) steps of dt/n with
!!   dt_visc = 0.15 dx^2/(d nu_max) (FTCS limit dx^2/(2 d nu), times 3/4 for the
!!   grad-div part, times 1/2 for the harmonic mean, times 0.8). If n > sub2_visc_nmax,
!!   n = sub2_visc_nmax and nu is capped at 0.15 dx^2 n/(d dt) (cells counted in
!!   sub2_visc_ncap). Statistics of the last call: sub2_visc_nstep, sub2_visc_ncap,
!!   sub2_visc_numax (largest nu before the cap).
!!
!!   Cost: one pass for nu, then per viscous step one pass for the velocities and, per
!!   direction, one flux pass and one update pass over the interior keys.
!!-----
subroutine sub2_viscosity(sind, dt)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind
    real(sub2_dp), intent(in) :: dt

    integer :: i, j, k, key, key0, n, d, t, m, ie, nd, istep, nstep, ka, kb, src
    integer, dimension(1:3) :: str, ihi
    real(sub2_dp) :: dx, gam, smallr, smallp, rho, ek, p, cs2, r, gr, nu, vt2, vc2, nucap
    real(sub2_dp) :: dtdx, ma, mb, muf, div, tau, fe, eflo, half
    real(sub2_dp), dimension(1:3) :: x, g, v
    real(sub2_dp), dimension(1:3,1:3) :: gm
    logical :: lper, lgrav

    if(sind < 1 .or. dt <= 0.0D0) return
    nd     = sub2_ndim
    ie     = nd + 2
    dx     = sub2_info%dx
    half   = 0.5D0*sub2_info%boxlen
    gam    = sub2_ramparam%gamma
    smallr = sub2_ramparam%smallr
    smallp = sub2_ramparam%smallc**2/gam
    str    = (/1, sub2_mg(0)%sy, sub2_mg(0)%sz/)
    lper   = sub2_bc_mode == sub2_bc_periodic
    lgrav  = sub2_visc_mode == sub2_visc_alpham .or. sub2_visc_vsup > 0.0D0

    associate(lv => sub2_mg(0), h => sub2_array(sind)%hydro, phi => sub2_array(sind)%phi, &
        & vel => sub2_vvel, mu => sub2_vmu, fl => sub2_vfl)

    !!----- 1. nu of the interior cells (in mu) and its maximum
    !$omp single
    sub2_visc_numax = 0.0D0
    sub2_visc_ncap  = 0
    !$omp end single
    !$omp do collapse(2) private(i,j,k,key,key0,d,rho,ek,p,cs2,r,gr,nu,vt2,vc2,x,g,v) &
    !$omp& reduction(max:sub2_visc_numax) schedule(static)
    do k=1, lv%khi
        do j=1, lv%jhi
            key0 = 1 + lv%nx*((j-lv%jlo) + lv%ny*(k-lv%klo))
            do i=1, lv%n
                key = key0 + i
                nu  = sub2_visc_nu
                if(lgrav) then
                    rho = max(h(key,1), smallr)
                    x = 0.0D0;  g = 0.0D0;  v = 0.0D0
                    x(1) = (dble(i) - 0.5D0)*dx - half
                    if(nd >= 2) x(2) = (dble(j) - 0.5D0)*dx - half
                    if(nd >= 3) x(3) = (dble(k) - 0.5D0)*dx - half
                    do d=1, nd
                        g(d) = -(phi(key+str(d)) - phi(key-str(d)))/(2.0D0*dx)
                        v(d) = h(key,1+d)/rho
                    end do
                    r  = sqrt(sum(x**2))
                    gr = max(-sum(g*x)/r, 0.0D0)                 !! inward radial gravity
                    if(sub2_visc_mode == sub2_visc_alpham) then
                        ek  = 0.5D0*rho*sum(v**2)
                        p   = max((gam - 1.0D0)*(h(key,ie) - ek), rho*smallp)
                        cs2 = gam*p/rho
                        nu  = 0.0D0
                        if(gr > 0.0D0) nu = sub2_visc_alpha*sqrt(cs2)*min(sqrt(cs2*r/gr), r)
                    end if
                    if(sub2_visc_vsup > 0.0D0) then
                        vt2 = sum(v**2) - (sum(v*x)/r)**2
                        vc2 = r*gr
                        if(vt2 <= sub2_visc_vsup**2*vc2) nu = 0.0D0
                        if(sub2_visc_mode == sub2_visc_alpham) then
                            if(cs2 >= vc2) nu = 0.0D0                    !! pressure supported
                        end if
                    end if
                end if
                mu(key) = nu
                sub2_visc_numax = max(sub2_visc_numax, nu)
            end do
        end do
    end do
    !$omp end do

    !!----- 2. number of viscous steps (the same in every thread), cap
    nstep = 0
    nucap = huge(1.0D0)
    if(sub2_visc_numax > 0.0D0) then
        nstep = max(1, ceiling(dt*dble(nd)*sub2_visc_numax/(0.15D0*dx*dx)))
        if(nstep > sub2_visc_nmax) then
            nstep = sub2_visc_nmax
            nucap = 0.15D0*dx*dx*dble(nstep)/(dble(nd)*dt)
        end if
    end if
    !$omp single
    sub2_visc_nstep = nstep
    !$omp end single

    if(nstep > 0) then
        dtdx = dt/dble(nstep)/dx

        !! mu = rho min(nu, nu_cap) in the interior (rho does not change here), ghosts
        !$omp do collapse(2) private(i,j,k,key,key0) reduction(+:sub2_visc_ncap) schedule(static)
        do k=1, lv%khi
            do j=1, lv%jhi
                key0 = 1 + lv%nx*((j-lv%jlo) + lv%ny*(k-lv%klo))
                do i=1, lv%n
                    key = key0 + i
                    if(mu(key) > nucap) then
                        mu(key) = nucap
                        sub2_visc_ncap = sub2_visc_ncap + 1
                    end if
                    mu(key) = max(h(key,1), smallr)*mu(key)
                end do
            end do
        end do
        !$omp end do
        !$omp do schedule(static)
        do n=1, lv%nghost
            if(lper) then
                mu(lv%gkey(n)) = mu(lv%gwrap(n))
            else
                mu(lv%gkey(n)) = 0.0D0
            end if
        end do
        !$omp end do

        do istep=1, nstep
            !!----- 3. velocities (interior, then ghosts)
            !$omp do collapse(2) private(i,j,k,key,key0,d,rho) schedule(static)
            do k=1, lv%khi
                do j=1, lv%jhi
                    key0 = 1 + lv%nx*((j-lv%jlo) + lv%ny*(k-lv%klo))
                    do i=1, lv%n
                        key = key0 + i
                        rho = max(h(key,1), smallr)
                        do d=1, nd
                            vel(key,d) = h(key,1+d)/rho
                        end do
                    end do
                end do
            end do
            !$omp end do
            !$omp do private(src) schedule(static)
            do n=1, lv%nghost
                if(lper) then
                    src = lv%gwrap(n)
                else
                    src = lv%gclamp(n)
                end if
                vel(lv%gkey(n),1:nd) = vel(src,1:nd)
            end do
            !$omp end do

            do d=1, nd
                !!----- 4. fluxes on the lower face (along d) of the cells with index 1..n+1
                !!       along d and interior transverse indices
                ihi    = (/lv%n, lv%jhi, lv%khi/)
                ihi(d) = ihi(d) + 1
                !$omp do collapse(2) private(i,j,k,key,ka,kb,ma,mb,muf,gm,t,m,div,tau,fe) schedule(static)
                do k=1, ihi(3)
                    do j=1, ihi(2)
                        do i=1, ihi(1)
                            key = 1 + i + lv%nx*((j-lv%jlo) + lv%ny*(k-lv%klo))
                            kb  = key
                            ka  = key - str(d)
                            ma  = mu(ka)
                            mb  = mu(kb)
                            if(ma <= 0.0D0 .or. mb <= 0.0D0) then
                                fl(key,1:4) = 0.0D0
                                cycle
                            end if
                            muf = 2.0D0*ma*mb/(ma + mb)
                            gm  = 0.0D0
                            do m=1, nd
                                gm(d,m) = (vel(kb,m) - vel(ka,m))/dx
                            end do
                            do t=1, nd
                                if(t == d) cycle
                                do m=1, nd
                                    gm(t,m) = 0.25D0*(vel(ka+str(t),m) - vel(ka-str(t),m) &
                                        &           + vel(kb+str(t),m) - vel(kb-str(t),m))/dx
                                end do
                            end do
                            div = 0.0D0
                            do t=1, nd
                                div = div + gm(t,t)
                            end do
                            fe = 0.0D0
                            do m=1, nd
                                tau = muf*(gm(d,m) + gm(m,d))
                                if(m == d) tau = tau - (2.0D0/3.0D0)*muf*div
                                fl(key,m) = -tau
                                fe = fe - tau*0.5D0*(vel(ka,m) + vel(kb,m))
                            end do
                            fl(key,4) = fe
                        end do
                    end do
                end do
                !$omp end do

                !!----- 5. update of the interior cells
                !$omp do collapse(2) private(i,j,k,key,key0,m) schedule(static)
                do k=1, lv%khi
                    do j=1, lv%jhi
                        key0 = 1 + lv%nx*((j-lv%jlo) + lv%ny*(k-lv%klo))
                        do i=1, lv%n
                            key = key0 + i
                            do m=1, nd
                                h(key,1+m) = h(key,1+m) - dtdx*(fl(key+str(d),m) - fl(key,m))
                            end do
                            h(key,ie) = h(key,ie) - dtdx*(fl(key+str(d),4) - fl(key,4))
                        end do
                    end do
                end do
                !$omp end do
            end do

            !!----- 6. internal energy floor
            !$omp do collapse(2) private(i,j,k,key,key0,rho,ek,eflo) schedule(static)
            do k=1, lv%khi
                do j=1, lv%jhi
                    key0 = 1 + lv%nx*((j-lv%jlo) + lv%ny*(k-lv%klo))
                    do i=1, lv%n
                        key  = key0 + i
                        rho  = max(h(key,1), smallr)
                        ek   = 0.5D0*sum(h(key,2:1+nd)**2)/rho
                        eflo = rho*smallp/(gam - 1.0D0)
                        if(h(key,ie) - ek < eflo) h(key,ie) = ek + eflo
                    end do
                end do
            end do
            !$omp end do
        end do
    end if

    end associate

end subroutine sub2_viscosity
