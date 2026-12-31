!################################################################
!################################################################
!################################################################
!################################################################
!! C. Active mode: feedback of the sub2 grids to RAMSES (collective)
!!   Called by sub2_fine after B on every rank (even with no grid).
!!   Accretion (sub2_accretion /= 'none'): hand the mass removed in this fine step
!!   over to RAMSES (sub2_acc_handover), split by the RAMSES cell it was in;
!!   accrete_sub2 of sub2_sink.f90 takes it from those cells and
!!   gives it to the sinks.
!!   Active mode (sub2_active): fractions of the covered RAMSES cells and the
!!   transport through the grid boundary of this fine step (sub2_sync_collect); the
!!   RAMSES cells are corrected by sub2_sync_cells of sub2_sink.f90
!!   after godunov_fine. Restriction (sub2_restrict): the grid gas per covered cell, sub2_synst.
subroutine sub2_fine_active()
    use sub2_commons
    implicit none

    if(sub2_acc_mode /= sub2_acc_none) call sub2_acc_handover()
    if(sub2_active) call sub2_sync_collect()

end subroutine sub2_fine_active
!################################################################
!################################################################
!################################################################
!################################################################
!! Accretion hand-over list (collective): entry i = sub2_sinkarray(i), replicated on
!! every rank, with the mass each grid removed and RAMSES has not taken yet
!! (acc_dmstep) and the mean rate of the last fine step (acc_mdotstep), and the
!! angular momentum of the gas accreted since the start of the coarse step (acc_jg; sub2_accjg).
!!   Called by sub2_fine_active (every fine step) and sub2_coarse (after the grids
!!   are created or removed, so that new grids count before their first fine step;
!!   after a restart the pending mass of the restart file is handed over here).
subroutine sub2_acc_handover()
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none

    !! has, dm, mdot, dmbin(1:nb), fb_du(1:5,1:nb), dpbin(1:3,1:nb), jg(1:3)   (nb = sub2_nbin)
    integer, parameter :: nb = sub2_nbin
    integer, parameter :: nv = 6 + 9*nb
    integer, parameter :: jf = 3 + nb, jp = 3 + 6*nb, jj = 3 + 9*nb   !! offsets of fb_du, dpbin, jg
    integer :: i, k, n, b, s
    real(sub2_dp), dimension(1:3) :: vf
    real(sub2_dp), dimension(1:5) :: du
    integer, external :: sub2_sink_entry, sub2_sink_index
    real(sub2_dp), dimension(:), allocatable :: buf
#ifndef WITHOUTMPI
    integer :: info
    real(sub2_dp), dimension(:), allocatable :: buf_all
#endif

    n = sub2_ramparam%nsink
    sub2_accn = n
    if(n == 0) return

    allocate(buf(1:nv*n))
    buf = 0.0D0
    do i=1, sub2_info%indend
        k = sub2_sink_entry(i)
        if(k == 0) cycle
        buf(nv*(k-1)+1)  = 1.0D0
        buf(nv*(k-1)+2)  = sub2_array(i)%acc_dmstep
        buf(nv*(k-1)+3)  = sub2_array(i)%acc_mdotstep
        buf(nv*(k-1)+4:nv*(k-1)+3+nb) = sub2_array(i)%acc_dmbin
        !! AGN feedback per RAMSES cell, grid frame -> lab (Galilean transform)
        vf = sub2_array(i)%vframe
        do b=1, nb
            du      = sub2_array(i)%fb_du(:,b)
            du(5)   = du(5) + sum(du(2:4)*vf) + 0.5D0*du(1)*sum(vf**2)
            du(2:4) = du(2:4) + du(1)*vf
            buf(nv*(k-1)+jf+1+5*(b-1):nv*(k-1)+jf+5*b) = du
            !! momentum of the removed mass, grid frame -> lab
            buf(nv*(k-1)+jp+1+3*(b-1):nv*(k-1)+jp+3*b) = sub2_array(i)%acc_dpbin(:,b) + sub2_array(i)%acc_dmbin(b)*vf
        end do
        !! angular momentum of the accreted gas (jsink)
        buf(nv*(k-1)+jj+1:nv*k) = sub2_array(i)%acc_jg
        !! nbody satellites of this grid (state on this rank, sub2_satst; same frame)
        do s=1, sub2_nsat
            if(sub2_sathost(s) /= sub2_array(i)%sink_id) cycle
            k = sub2_sink_index(sub2_satid(s))
            if(k < 1 .or. k > n) cycle
            associate(p => sub2_satst(s))
            buf(nv*(k-1)+1)  = 1.0D0
            buf(nv*(k-1)+2)  = p%acc_dmstep
            buf(nv*(k-1)+3)  = p%acc_mdotstep
            buf(nv*(k-1)+4:nv*(k-1)+3+nb) = p%acc_dmbin
            do b=1, nb
                du      = p%fb_du(:,b)
                du(5)   = du(5) + sum(du(2:4)*vf) + 0.5D0*du(1)*sum(vf**2)
                du(2:4) = du(2:4) + du(1)*vf
                buf(nv*(k-1)+jf+1+5*(b-1):nv*(k-1)+jf+5*b) = du
                buf(nv*(k-1)+jp+1+3*(b-1):nv*(k-1)+jp+3*b) = p%acc_dpbin(:,b) + p%acc_dmbin(b)*vf
            end do
            buf(nv*(k-1)+jj+1:nv*k) = p%acc_jg
            end associate
        end do
    end do

#ifndef WITHOUTMPI
    allocate(buf_all(1:nv*n))
    call MPI_ALLREDUCE(buf, buf_all, nv*n, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
    buf = buf_all
    deallocate(buf_all)
#endif

    do k=1, n
        sub2_accid(k)    = sub2_sinkarray(k)%sink_id
        sub2_acchas(k)   = buf(nv*(k-1)+1) > 0.5D0
        sub2_accdm(k)    = buf(nv*(k-1)+2)
        sub2_accmdot(k)  = buf(nv*(k-1)+3)
        sub2_accdmb(:,k) = buf(nv*(k-1)+4:nv*(k-1)+3+nb)
        sub2_accfb(:,:,k) = reshape(buf(nv*(k-1)+jf+1:nv*(k-1)+jp), (/5, nb/))
        sub2_accdpb(:,:,k) = reshape(buf(nv*(k-1)+jp+1:nv*(k-1)+jj), (/3, nb/))
        sub2_accjg(:,k)  = buf(nv*(k-1)+jj+1:nv*k)
        call sub2_acc_points(sub2_sinkarray(k)%sink_pos, sub2_accxb(:,:,k))
    end do
    deallocate(buf)

end subroutine sub2_acc_handover
!################################################################
!################################################################
!################################################################
!################################################################
!! RAMSES has taken the pending mass (and added the AGN feedback) of entry k
!! (accrete_sub2, every rank): clear it in the list and in the grid that holds it.
subroutine sub2_acc_take(k)
    use sub2_commons
    implicit none

    integer, intent(in) :: k
    integer :: i

    if(k < 1 .or. k > sub2_accn) return
    sub2_accdm(k) = 0.0D0
    sub2_accdmb(:,k) = 0.0D0
    sub2_accdpb(:,:,k) = 0.0D0
    sub2_accfb(:,:,k) = 0.0D0
    do i=1, sub2_info%indend
        if(sub2_array(i)%sink_id == sub2_accid(k)) then
            sub2_array(i)%acc_dmstep = 0.0D0
            sub2_array(i)%acc_dmbin  = 0.0D0
            sub2_array(i)%acc_dpbin  = 0.0D0
            sub2_array(i)%fb_du      = 0.0D0
        end if
    end do
    do i=1, sub2_nsat
        if(sub2_satid(i) == sub2_accid(k)) then
            sub2_satst(i)%acc_dmstep = 0.0D0
            sub2_satst(i)%acc_dmbin  = 0.0D0
            sub2_satst(i)%acc_dpbin  = 0.0D0
            sub2_satst(i)%fb_du      = 0.0D0
        end if
    end do

end subroutine sub2_acc_take
!################################################################
!################################################################
!################################################################
!################################################################
!! Point inside each RAMSES cell b (bins sub2_bin of the box lattice, sub2_box_lattice)
!! that the grid box of a sink at xs overlaps: the middle of the part of the box in that
!! cell, in code units (the cell centre for a bin outside the box).
subroutine sub2_acc_points(xs, pts)
    use sub2_commons
    implicit none

    real(sub2_dp), dimension(1:3), intent(in)  :: xs
    real(sub2_dp), dimension(1:3,1:sub2_nbin), intent(out) :: pts
    integer :: b, d, r
    integer, dimension(1:3) :: o
    real(sub2_dp) :: hl, l, lo, hi
    real(sub2_dp), dimension(1:sub2_npl,1:3) :: pf

    hl = 0.5D0*sub2_info%boxlen
    l  = sub2_info%lcell
    call sub2_box_lattice(xs, o, pf)
    do b=1, sub2_nbin
        do d=1, 3
            r  = sub2_binr(b, d)
            lo = -hl
            if(r >= 1) lo = pf(r,d)
            hi = hl
            if(r < sub2_npl) hi = min(pf(r+1,d), hl)
            if(lo < hi) then
                pts(d,b) = xs(d) + 0.5D0*(lo + hi)
            else
                pts(d,b) = (dble(o(d) + r) + 0.5D0)*l
            end if
        end do
    end do

end subroutine sub2_acc_points
!################################################################
!################################################################
!################################################################
!################################################################
!! RAMSES cells (sub2_lev) that interior cell key of grid sind overlaps: bins bw(1:nw)
!! of the box lattice (sub2_bin) and the overlap fractions ww(1:nw) (sum 1, nw <= 8), the
!! split of sub2_sync_collect and sub2_restrict (sub2_lsplit per axis), so that what the
!! accretion and the feedback take from or add to the cell goes to the RAMSES cells in
!! the shares the restriction counts it in. Faces of the host box lattice set by
!! sub2_sync_setup at the start of the fine step (pface; the host, also while a satellite
!! is swapped in). Indices outside 1..N are clamped.
subroutine sub2_keysplit(sind, key, bw, ww, nw)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind, key
    integer, dimension(1:8), intent(out) :: bw
    real(sub2_dp), dimension(1:8), intent(out) :: ww
    integer, intent(out) :: nw
    integer :: d, c1, c2, c3
    integer, dimension(1:3) :: ii, r0
    real(sub2_dp), dimension(1:3) :: w0
    real(sub2_dp) :: hl, dx, wa, wb, wc

    hl = 0.5D0*sub2_info%boxlen
    dx = sub2_info%dx
    ii = (/sub2_key1tox(key), sub2_key1toy(key), sub2_key1toz(key)/)
    do d=1, 3
        call sub2_lsplit((dble(min(max(ii(d), 1), sub2_nn)) - 0.5D0)*dx - hl, sub2_array(sind)%pface(:,d), &
            & r0(d), w0(d))
    end do
    nw = 0
    if(all(w0 >= 1.0D0)) then
        nw = 1
        bw(1) = sub2_bin(r0)
        ww(1) = 1.0D0
        return
    end if
    do c3=0, 1
        wc = merge(w0(3), 1.0D0 - w0(3), c3 == 0)
        if(wc <= 0.0D0) cycle
        do c2=0, 1
            wb = merge(w0(2), 1.0D0 - w0(2), c2 == 0)
            if(wb <= 0.0D0) cycle
            do c1=0, 1
                wa = merge(w0(1), 1.0D0 - w0(1), c1 == 0)
                if(wa <= 0.0D0) cycle
                nw = nw + 1
                bw(nw) = sub2_bin((/r0(1)+c1, r0(2)+c2, r0(3)+c3/))
                ww(nw) = wa*wb*wc
            end do
        end do
    end do
end subroutine sub2_keysplit
!################################################################
!################################################################
!################################################################
!################################################################
!! Entry of grid i in sub2_sinkarray (by sink_ind if it matches, else by id); 0: none
integer function sub2_sink_entry(i)
    use sub2_commons
    implicit none

    integer, intent(in) :: i
    integer, external :: sub2_sink_index

    sub2_sink_entry = sub2_array(i)%sink_ind
    if(sub2_sink_entry >= 1 .and. sub2_sink_entry <= sub2_ramparam%nsink) then
        if(sub2_sinkarray(sub2_sink_entry)%sink_id == sub2_array(i)%sink_id) return
    end if
    sub2_sink_entry = sub2_sink_index(sub2_array(i)%sink_id)

end function sub2_sink_entry
!################################################################
!################################################################
!################################################################
!################################################################
!! Active mode, start of a fine step (sub2_fine_update): the RAMSES cell faces (SUB2
!! level) inside the box of grid i per dimension (pface, pidx) and zero accumulators.
subroutine sub2_sync_setup(i)
    use sub2_commons
    implicit none

    integer, intent(in) :: i
    integer :: k, d, ii, m
    integer, dimension(1:3) :: o
    integer, external :: sub2_sink_entry
    real(sub2_dp) :: hl

    associate(g => sub2_array(i))
    g%pflux  = 0.0D0
    g%pstate = 0.0D0
    g%pidx   = -1
    g%pface  = huge(1.0D0)
    k = sub2_sink_entry(i)
    if(k == 0) return
    call sub2_box_lattice(sub2_sinkarray(k)%sink_pos, o, g%pface)
    hl = 0.5D0*sub2_info%boxlen
    !! every face inside the box (-B/2 < pface < B/2) is counted with the cut-cell
    !! weights, also in the first and last interior cell (pidx 0 and N)
    do d=1, 3
        do m=1, sub2_npl
            if(g%pface(m,d) >= hl) cycle
            g%pidx(m,d) = 0
            do ii=1, sub2_nn
                if((dble(ii) - 0.5D0)*sub2_info%dx - hl < g%pface(m,d)) g%pidx(m,d) = ii
            end do
        end do
    end do
    end associate

end subroutine sub2_sync_setup
!################################################################
!################################################################
!################################################################
!################################################################
!! Transport exchange list (sub2_active; collective, every fine step after B).
!! The faces of SUB2 whose two cells lie in different RAMSES finest cells (cell of the
!! centre) carry transport between these cells: the faces of the plane of a RAMSES face
!! inside the box (pflux, pstate; cut-cell weights, the box face flux being one of the
!! two grid faces when the face cuts the first or last interior cell), and the box
!! faces with a RAMSES face outside the box between the ghost centre and the box face,
!! or on the box face (bflux, bstate). Faces whose two sides lie in the same RAMSES cell
!! move gas inside that cell: nothing for RAMSES. Per pair p (lower
!! cell, d; see sub2_synfs), the transport in +d through the fixed (lab) face:
!!   F_lab = G(F) + U_lab v_frame,d,  G: Galilean transform of the frame fluxes
!!   (rho; rho v + rho v_f; E + rho v.v_f + rho v_f^2/2), U_lab the same transform of
!!   the summed face state (the SUB2 faces move with the frame, the RAMSES faces not),
!! and the part of the face, (SUB2 face area in the pair) / L^2; a SUB2 cell across a
!! RAMSES boundary is split by its overlap (sub2_lsplit), so no part exceeds 1.
!! sub2_restrict: the grid gas per RAMSES cell (mass, momentum, energy, lab frame) and
!! the covered fraction of the cell (sub2_synst).
subroutine sub2_sync_collect()
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none

    integer, parameter :: nl = sub2_nl, nb = sub2_nbin
    integer, parameter :: nv = 1 + 6*sub2_npair + 6*nb   !! has, fs(1:5,p), count(p), st(1:6,b)
    integer, parameter :: ns = 1 + 6*sub2_npair          !! offset of st
    integer :: i, k, n, d, e1, e2, l, m, p, ng, key, ic, b, r1, r2, c1, c2, c3, ix, iy, iz
    integer, dimension(1:sub2_nn,1:3) :: lb
    real(sub2_dp), dimension(1:sub2_nn,1:3) :: lw0
    real(sub2_dp) :: wa, wb, wc
    real(sub2_dp), dimension(1:5,1:nb) :: sb
    real(sub2_dp), dimension(1:5) :: h
    integer, dimension(1:3) :: o, gi, ii, li, lg, lw
    real(sub2_dp), dimension(0:nl-1,1:3) :: nside
    integer, external :: sub2_sink_entry
    real(sub2_dp) :: hl, dx, lc, sgn
    real(sub2_dp), dimension(1:3) :: vf, xs, xg, xi
    real(sub2_dp), dimension(1:5) :: fl, st
    real(sub2_dp), dimension(:), allocatable :: buf
#ifndef WITHOUTMPI
    integer :: info
    real(sub2_dp), dimension(:), allocatable :: buf_all
#endif

    n = sub2_ramparam%nsink
    sub2_synn = n
    if(n == 0) return
    hl = 0.5D0*sub2_info%boxlen
    lc = sub2_info%lcell
    dx = sub2_info%dx

    allocate(buf(1:nv*n))
    buf = 0.0D0
    do i=1, sub2_info%indend
        k = sub2_sink_entry(i)
        if(k == 0) cycle
        if(.not. allocated(sub2_array(i)%bstate)) cycle
        associate(g => sub2_array(i))
        xs = sub2_sinkarray(k)%sink_pos
        vf = g%vframe
        do d=1, 3
            o(d) = floor((xs(d) - hl)/lc)
        end do
        buf(nv*(k-1)+1) = 1.0D0
        !! lattice index of the lower edge of every interior index per dimension and the
        !! part of the cell in it (sub2_lsplit; the rest lies in index + 1); nside: the
        !! covered length of each lattice cell in dx, never more than lc/dx
        nside = 0.0D0
        do d=1, 3
            do ic=1, sub2_nn
                call sub2_lsplit((dble(ic) - 0.5D0)*dx - hl, g%pface(:,d), lb(ic,d), lw0(ic,d))
                nside(lb(ic,d),d) = nside(lb(ic,d),d) + lw0(ic,d)
                if(lw0(ic,d) < 1.0D0) nside(lb(ic,d)+1,d) = nside(lb(ic,d)+1,d) + 1.0D0 - lw0(ic,d)
            end do
        end do

        !! box faces: ghost and interior cell in different RAMSES cells
        do ng=1, sub2_nghost
            key = sub2_ghostkey(ng)
            gi = (/sub2_key1tox(key), sub2_key1toy(key), sub2_key1toz(key)/)
            ic = 0
            do d=1, 3
                if(gi(d) < 1 .or. gi(d) > sub2_nn) then
                    ic = ic + 1
                    e1 = d
                end if
            end do
            if(ic /= 1) cycle                            !! edge and corner ghosts: no flux
            d  = e1
            ii = gi
            ii(d) = min(max(gi(d), 1), sub2_nn)
            do l=1, 3
                xg(l) = xs(l) + (dble(gi(l)) - 0.5D0)*dx - hl
                xi(l) = xs(l) + (dble(ii(l)) - 0.5D0)*dx - hl
                lg(l) = floor(xg(l)/lc) - o(l)
                li(l) = floor(xi(l)/lc) - o(l)
            end do
            if(lg(d) == li(d)) cycle
            !! a RAMSES face inside the box (a listed plane, pidx >= 0) is counted by the
            !! plane pass with the cut-cell weights, the box face flux being one of its two
            !! grid faces; the box face itself carries only a face outside the box, between
            !! the ghost centre and the box face or on the box face (plane m: lattice m-1 | m)
            m = max(lg(d), li(d))
            if(m >= 1 .and. m <= sub2_npl) then
                if(g%pidx(m,d) >= 0) cycle
            end if
            if(gi(d) > sub2_nn) then
                lw = li;  sgn = 1.0D0                    !! ghost above: outflow is +d
            else
                lw = lg;  sgn = -1.0D0                   !! ghost below: outflow is -d
            end if
            !! lateral split of the face over the RAMSES cells (same as the interior cell)
            e1 = 1 + mod(d, 3)
            e2 = 1 + mod(d+1, 3)
            do c2=0, 1
                wb = merge(lw0(ii(e2),e2), 1.0D0 - lw0(ii(e2),e2), c2 == 0)
                if(wb <= 0.0D0) cycle
                do c1=0, 1
                    wa = merge(lw0(ii(e1),e1), 1.0D0 - lw0(ii(e1),e1), c1 == 0)
                    if(wa <= 0.0D0) cycle
                    lw(e1) = lb(ii(e1),e1) + c1
                    lw(e2) = lb(ii(e2),e2) + c2
                    fl = sgn*wa*wb*g%bflux(ng,1:5)
                    st = wa*wb*g%bstate(ng,1:5)
                    call add_pair(lw, d, fl, st, wa*wb)
                end do
            end do
        end do

        !! planes of the RAMSES faces inside the box (lattice m-1 | m along d), per lateral
        !! RAMSES cell (r1, r2) along (e1, e2)
        do d=1, 3
            e1 = 1 + mod(d, 3)
            e2 = 1 + mod(d+1, 3)
            do m=1, sub2_npl
                if(g%pidx(m,d) < 0) cycle
                do l=1, nl*nl
                    r1 = mod(l-1, nl)
                    r2 = (l-1)/nl
                    if(nside(r1,e1)*nside(r2,e2) <= 0.0D0) cycle
                    lw(d)  = m - 1
                    lw(e1) = r1
                    lw(e2) = r2
                    fl = g%pflux(1:5,l,m,d)
                    st = g%pstate(1:5,l,m,d)
                    call add_pair(lw, d, fl, st, nside(r1,e1)*nside(r2,e2))
                end do
            end do
        end do

        !! restriction: grid gas per RAMSES cell b (bins of the box lattice), lab frame
        if(sub2_restrict) then
            sb = 0.0D0
            !! each grid cell split over up to 8 RAMSES cells by its overlap per axis
            !$omp parallel do private(key,b,h,ix,iy,iz,c1,c2,c3,wa,wb,wc) reduction(+:sb) schedule(static)
            do key=1, sub2_info%ntot
                ix = sub2_key1tox(key);  iy = sub2_key1toy(key);  iz = sub2_key1toz(key)
                if(ix < 1 .or. ix > sub2_nn) cycle
                if(iy < 1 .or. iy > sub2_nn) cycle
                if(iz < 1 .or. iz > sub2_nn) cycle
                h = sub2_array(i)%hydro(key,1:5)
                if(lw0(ix,1) >= 1.0D0 .and. lw0(iy,2) >= 1.0D0 .and. lw0(iz,3) >= 1.0D0) then
                    b = sub2_bin((/lb(ix,1), lb(iy,2), lb(iz,3)/))
                    sb(:,b) = sb(:,b) + h
                    cycle
                end if
                do c3=0, 1
                    wc = merge(lw0(iz,3), 1.0D0 - lw0(iz,3), c3 == 0)
                    if(wc <= 0.0D0) cycle
                    do c2=0, 1
                        wb = merge(lw0(iy,2), 1.0D0 - lw0(iy,2), c2 == 0)
                        if(wb <= 0.0D0) cycle
                        do c1=0, 1
                            wa = merge(lw0(ix,1), 1.0D0 - lw0(ix,1), c1 == 0)
                            if(wa <= 0.0D0) cycle
                            b = sub2_bin((/lb(ix,1)+c1, lb(iy,2)+c2, lb(iz,3)+c3/))
                            sb(:,b) = sb(:,b) + wa*wb*wc*h
                        end do
                    end do
                end do
            end do
            !$omp end parallel do
            do b=1, nb
                h = sb(:,b)*dx**3
                !! Galilean transform to the lab
                h(5)   = h(5) + sum(h(2:4)*vf) + 0.5D0*h(1)*sum(vf**2)
                h(2:4) = h(2:4) + h(1)*vf
                buf(nv*(k-1)+ns+6*(b-1)+1:nv*(k-1)+ns+6*(b-1)+5) = h
                buf(nv*(k-1)+ns+6*b) = nside(sub2_binr(b,1),1)*nside(sub2_binr(b,2),2)*nside(sub2_binr(b,3),3) &
                    & *(dx/lc)**3
            end do
        end if
        end associate
    end do
#ifndef WITHOUTMPI
    allocate(buf_all(1:nv*n))
    call MPI_ALLREDUCE(buf, buf_all, nv*n, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
    buf = buf_all
    deallocate(buf_all)
#endif
    do k=1, n
        sub2_synid(k)  = sub2_sinkarray(k)%sink_id
        sub2_synhas(k) = buf(nv*(k-1)+1) > 0.5D0
        do d=1, 3
            sub2_syno(d,k) = floor((sub2_sinkarray(k)%sink_pos(d) - hl)/lc)
        end do
        do p=1, sub2_npair
            sub2_synfs(1:5,p,k) = buf(nv*(k-1)+1+5*(p-1)+1:nv*(k-1)+1+5*p)
            sub2_syna(p,k)      = buf(nv*(k-1)+1+5*sub2_npair+p)*(dx/lc)**2
        end do
        if(sub2_restrict) sub2_synst(:,:,k) = reshape(buf(nv*(k-1)+ns+1:nv*k), (/6, nb/))
    end do
    deallocate(buf)

contains
    !! add the +d transport fl (frame, through faces moving with the frame) and the
    !! face state st (frame) of nf SUB2 faces to the pair (lower cell lw, d) of entry k
    subroutine add_pair(lw, dd, fl, st, nf)
        integer, dimension(1:3), intent(in) :: lw
        integer, intent(in) :: dd
        real(sub2_dp), intent(in) :: nf
        real(sub2_dp), dimension(1:5), intent(in) :: fl, st
        real(sub2_dp), dimension(1:5) :: fo, so
        integer :: pp, i0
        if(any(lw < -1) .or. any(lw > nl)) return
        pp = sub2_slot(lw) + sub2_nslot*(dd-1)
        !! Galilean transform to the lab, faces moving with v_frame
        fo(1)   = fl(1)
        fo(2:4) = fl(2:4) + fl(1)*vf
        fo(5)   = fl(5) + sum(fl(2:4)*vf) + 0.5D0*fl(1)*sum(vf**2)
        so(1)   = st(1)
        so(2:4) = st(2:4) + st(1)*vf
        so(5)   = st(5) + sum(st(2:4)*vf) + 0.5D0*st(1)*sum(vf**2)
        !! through the fixed face: + U v_frame,d
        fo = fo + so*vf(dd)
        i0 = nv*(k-1) + 1 + 5*(pp-1)
        buf(i0+1:i0+5) = buf(i0+1:i0+5) + fo
        i0 = nv*(k-1) + 1 + 5*sub2_npair + pp
        buf(i0) = buf(i0) + nf
    end subroutine add_pair
end subroutine sub2_sync_collect
!################################################################
!################################################################
!################################################################
!################################################################
!! Sources of RAMSES in the covered cells (sub2_active, sub2_restrict; sub2_fine_update,
!! after the frame update): RAMSES cell b of the grid of entry k (sub2_synid) got
!! sub2_srcdu(:,b,k) from other modules since the last restriction (other sinks,
!! stars, winds; sub2_sink.f90 sub2_src). The grid gas in b takes the share w of it
!! that the restriction gives the covered part (sub2_restrict_wt), in the frame of the grid:
!!   dM = w dM_lab,  dP = w (dP_lab - dM_lab v_f),
!!   dE = w (dE_lab - dP_lab.v_f + dM_lab v_f^2/2)
!!   'mass'  : w = phi_b = min(M_S,b, M_b0)/M_b0, M_b0 = M_b - dM_lab the cell mass
!!             before the sources (sub2_srcdu(6) - sub2_srcdu(1)); the grid keeps its
!!             share of the cell mass, and the next restriction, which gives the rest
!!             of the cell 1 - phi_b, counts the source once
!!   'volume': w = f_b (the cell holds it uniformly)
!! The mass with the specific values of the grid gas in b (every cell of b scaled by
!! s = 1 + dM/M_b; s >= 1/2, message otherwise, the source scaled down), the rest of
!! the momentum dP - (s-1) P_b as one velocity change of b, the rest of the energy
!! dE - (s-1) E_b less the kinetic energy that velocity change gives, as heat per
!! mass (internal energy floor smallc^2/gamma). RAMSES keeps the source in the cell,
!! so the restriction and the grid stay consistent.
subroutine sub2_src_apply(i)
    use sub2_commons
    implicit none

    integer, intent(in) :: i
    integer, parameter :: nb = sub2_nbin
    integer :: k, b, d, ic, key, nw, j
    integer, dimension(1:sub2_nn,1:3) :: lb
    real(sub2_dp), dimension(1:sub2_nn,1:3) :: lw0
    integer, dimension(1:8) :: bw
    real(sub2_dp), dimension(1:8) :: ww
    real(sub2_dp) :: hl, lc, dx, vol, f, rho, ek, gam, smallp, se, qe, mb0
    logical :: wmass
    real(sub2_dp), dimension(1:3) :: vf, pe
    real(sub2_dp), dimension(1:5) :: du
    real(sub2_dp), dimension(1:5,1:nb) :: gb, tb
    real(sub2_dp), dimension(1:3,1:nb) :: dv
    real(sub2_dp), dimension(1:nb) :: s, kb, qb

    associate(g => sub2_array(i))
    do k=1, sub2_synn
        if(sub2_synhas(k) .and. sub2_synid(k) == g%sink_id) exit
    end do
    if(k > sub2_synn) return
    if(all(sub2_srcdu(1:5,:,k) == 0.0D0)) return
    wmass = (trim(sub2_restrict_wt) == 'mass')

    hl  = 0.5D0*sub2_info%boxlen
    lc  = sub2_info%lcell
    dx  = sub2_info%dx
    vol = dx**3
    gam = sub2_ramparam%gamma
    smallp = sub2_ramparam%smallp
    vf = g%vframe
    !! the same split of the grid cells over the RAMSES cells as sub2_sync_collect
    do d=1, 3
        do ic=1, sub2_nn
            call sub2_lsplit((dble(ic) - 0.5D0)*dx - hl, g%pface(:,d), lb(ic,d), lw0(ic,d))
        end do
    end do

    !! grid gas per cell b (frame)
    gb = 0.0D0
    !$omp parallel do private(key,bw,ww,nw,j) reduction(+:gb) schedule(static)
    do key=1, sub2_info%ntot
        call weights(key, bw, ww, nw)
        do j=1, nw
            gb(:,bw(j)) = gb(:,bw(j)) + ww(j)*g%hydro(key,1:5)
        end do
    end do
    !$omp end parallel do
    gb = gb*vol

    !! source of b in the frame; mass scale and velocity change
    tb = 0.0D0
    s  = 1.0D0
    dv = 0.0D0
    do b=1, nb
        f  = sub2_synst(6,b,k)
        du = sub2_srcdu(1:5,b,k)
        if(f <= 0.0D0 .or. gb(1,b) <= 0.0D0 .or. all(du == 0.0D0)) cycle
        if(wmass) then
            mb0 = sub2_srcdu(6,b,k) - du(1)
            if(mb0 > 0.0D0) f = min(gb(1,b), mb0)/mb0
        end if
        tb(1,b)   = f*du(1)
        tb(2:4,b) = f*(du(2:4) - du(1)*vf)
        tb(5,b)   = f*(du(5) - sum(du(2:4)*vf) + 0.5D0*du(1)*sum(vf**2))
        if(tb(1,b) < -0.5D0*gb(1,b)) then
            write(*,'(a,i8,a,es12.4,a,es12.4)') ' SUBSUB sub2_src_apply: sink', g%sink_id, &
                & ' cell source', tb(1,b), ' of grid mass', gb(1,b)
            tb(:,b) = tb(:,b)*(0.5D0*gb(1,b)/(-tb(1,b)))
        end if
        sub2_srcsum = sub2_srcsum + tb(:,b)
        s(b)    = 1.0D0 + tb(1,b)/gb(1,b)
        dv(:,b) = (tb(2:4,b) - (s(b) - 1.0D0)*gb(2:4,b))/(s(b)*gb(1,b))
    end do
    if(all(tb == 0.0D0)) then
        return
    end if

    !! pass 1: mass scale and velocity change (a cell across a boundary takes the
    !! weighted sum of its cells' changes); the kinetic energy they add goes to E and,
    !! shared out by weight, to K_b, which pass 2 takes from the heat
    kb = 0.0D0
    !$omp parallel do private(key,bw,ww,nw,j,rho,ek,se,pe) reduction(+:kb) schedule(static)
    do key=1, sub2_info%ntot
        call weights(key, bw, ww, nw)
        if(nw == 0) cycle
        se = 0.0D0
        pe = 0.0D0
        do j=1, nw
            se = se + ww(j)*s(bw(j))
            pe = pe + ww(j)*s(bw(j))*dv(:,bw(j))
        end do
        if(se == 1.0D0 .and. all(pe == 0.0D0)) cycle
        rho = g%hydro(key,1)
        ek  = 0.5D0*sum(g%hydro(key,2:4)**2)/rho
        g%hydro(key,2:4) = g%hydro(key,2:4)*se + rho*pe
        g%hydro(key,1)   = rho*se
        ek  = 0.5D0*sum(g%hydro(key,2:4)**2)/g%hydro(key,1) - se*ek
        g%hydro(key,5)   = g%hydro(key,5)*se + ek
        do j=1, nw
            kb(bw(j)) = kb(bw(j)) + ww(j)*ek
        end do
    end do
    !$omp end parallel do

    !! pass 2: the rest of the energy as heat per mass
    do b=1, nb
        qb(b) = 0.0D0
        if(all(tb(:,b) == 0.0D0)) cycle
        qb(b) = (tb(5,b) - (s(b) - 1.0D0)*gb(5,b) - kb(b)*vol)/(s(b)*gb(1,b))
    end do
    !$omp parallel do private(key,bw,ww,nw,j,rho,ek,qe) schedule(static)
    do key=1, sub2_info%ntot
        call weights(key, bw, ww, nw)
        if(nw == 0) cycle
        qe = 0.0D0
        do j=1, nw
            qe = qe + ww(j)*s(bw(j))*qb(bw(j))
        end do
        if(qe == 0.0D0) cycle
        !! rho now holds s_e rho_old: heat per old mass s_b q_b, weighted
        rho = g%hydro(key,1)
        g%hydro(key,5) = g%hydro(key,5) + rho*qe/sum(ww(1:nw)*s(bw(1:nw)))
        ek  = 0.5D0*sum(g%hydro(key,2:4)**2)/rho
        g%hydro(key,5) = max(g%hydro(key,5), ek + rho*smallp/(gam - 1.0D0))
    end do
    !$omp end parallel do
    end associate

contains
    !! RAMSES cells (bins) of grid cell key and the part of the cell in each
    subroutine weights(key, bw, ww, nw)
        integer, intent(in) :: key
        integer, dimension(1:8), intent(out) :: bw
        real(sub2_dp), dimension(1:8), intent(out) :: ww
        integer, intent(out) :: nw
        integer :: ix, iy, iz, c1, c2, c3
        real(sub2_dp) :: wa, wb, wc
        nw = 0
        ix = sub2_key1tox(key);  iy = sub2_key1toy(key);  iz = sub2_key1toz(key)
        if(ix < 1 .or. ix > sub2_nn .or. iy < 1 .or. iy > sub2_nn .or. iz < 1 .or. iz > sub2_nn) return
        do c3=0, 1
            wc = merge(lw0(iz,3), 1.0D0 - lw0(iz,3), c3 == 0)
            if(wc <= 0.0D0) cycle
            do c2=0, 1
                wb = merge(lw0(iy,2), 1.0D0 - lw0(iy,2), c2 == 0)
                if(wb <= 0.0D0) cycle
                do c1=0, 1
                    wa = merge(lw0(ix,1), 1.0D0 - lw0(ix,1), c1 == 0)
                    if(wa <= 0.0D0) cycle
                    nw = nw + 1
                    bw(nw) = sub2_bin((/lb(ix,1)+c1, lb(iy,2)+c2, lb(iz,3)+c3/))
                    ww(nw) = wa*wb*wc
                end do
            end do
        end do
    end subroutine weights
end subroutine sub2_src_apply
