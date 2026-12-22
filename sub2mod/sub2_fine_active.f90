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
!! angular momentum of the grid gas within r_fb (sub2_grid_jgas; sub2_accjg).
!!   Called by sub2_fine_active (every fine step) and sub2_coarse (after the grids
!!   are created or removed, so that new grids count before their first fine step;
!!   after a restart the pending mass of the restart file is handed over here).
subroutine sub2_acc_handover()
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none

    integer, parameter :: nv = 78                   !! has, dm, mdot, dmbin(1:8), fb_du(1:5,1:8), dpbin(1:3,1:8), jg(1:3)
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
        k = sub2_array(i)%sink_ind
        if(k >= 1 .and. k <= n) then
            if(sub2_sinkarray(k)%sink_id /= sub2_array(i)%sink_id) k = 0
        else
            k = 0
        end if
        if(k == 0) k = sub2_sink_entry(i)
        if(k == 0) cycle
        buf(nv*(k-1)+1)  = 1.0D0
        buf(nv*(k-1)+2)  = sub2_array(i)%acc_dmstep
        buf(nv*(k-1)+3)  = sub2_array(i)%acc_mdotstep
        buf(nv*(k-1)+4:nv*(k-1)+11) = sub2_array(i)%acc_dmbin
        !! AGN feedback per RAMSES cell, grid frame -> lab (Galilean transform)
        vf = sub2_array(i)%vframe
        do b=1, 8
            du      = sub2_array(i)%fb_du(:,b)
            du(5)   = du(5) + sum(du(2:4)*vf) + 0.5D0*du(1)*sum(vf**2)
            du(2:4) = du(2:4) + du(1)*vf
            buf(nv*(k-1)+12+5*(b-1):nv*(k-1)+16+5*(b-1)) = du
            !! momentum of the removed mass, grid frame -> lab
            buf(nv*(k-1)+52+3*(b-1):nv*(k-1)+54+3*(b-1)) = sub2_array(i)%acc_dpbin(:,b) + sub2_array(i)%acc_dmbin(b)*vf
        end do
        !! gas angular momentum within r_fb (sink frame; the satellites get none)
        call sub2_grid_jgas(i, buf(nv*(k-1)+76:nv*k))
        !! nbody satellites of this grid (state on this rank, sub2_satst; same frame)
        do s=1, sub2_nsat
            if(sub2_sathost(s) /= sub2_array(i)%sink_id) cycle
            k = sub2_sink_index(sub2_satid(s))
            if(k < 1 .or. k > n) cycle
            associate(p => sub2_satst(s))
            buf(nv*(k-1)+1)  = 1.0D0
            buf(nv*(k-1)+2)  = p%acc_dmstep
            buf(nv*(k-1)+3)  = p%acc_mdotstep
            buf(nv*(k-1)+4:nv*(k-1)+11) = p%acc_dmbin
            do b=1, 8
                du      = p%fb_du(:,b)
                du(5)   = du(5) + sum(du(2:4)*vf) + 0.5D0*du(1)*sum(vf**2)
                du(2:4) = du(2:4) + du(1)*vf
                buf(nv*(k-1)+12+5*(b-1):nv*(k-1)+16+5*(b-1)) = du
                buf(nv*(k-1)+52+3*(b-1):nv*(k-1)+54+3*(b-1)) = p%acc_dpbin(:,b) + p%acc_dmbin(b)*vf
            end do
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
        sub2_accdmb(:,k) = buf(nv*(k-1)+4:nv*(k-1)+11)
        sub2_accfb(:,:,k) = reshape(buf(nv*(k-1)+12:nv*(k-1)+51), (/5, 8/))
        sub2_accdpb(:,:,k) = reshape(buf(nv*(k-1)+52:nv*(k-1)+75), (/3, 8/))
        sub2_accjg(:,k)  = buf(nv*(k-1)+76:nv*k)
        call sub2_acc_points(sub2_sinkarray(k)%sink_pos, sub2_accxb(:,:,k))
    end do
    deallocate(buf)

end subroutine sub2_acc_handover
!################################################################
!################################################################
!################################################################
!################################################################
!! Angular momentum of the gas of grid sind within r_fb of the grid centre,
!! jg = sum rho dV r x v (r from the centre, v in the sink frame: the grid velocities),
!! as RAMSES jsink (jet_AGN) over the cloud. Used for the jet axis and the spin
!! alignment of the SMBH sinks of SUB2 (sub2_set_jsink of sub2_sink.f90).
subroutine sub2_grid_jgas(sind, jg)
    use sub2_commons
    implicit none
    integer, intent(in) :: sind
    real(sub2_dp), dimension(1:3), intent(out) :: jg
    integer :: key
    real(sub2_dp) :: r2max, vol, h, rho
    real(sub2_dp), dimension(1:3) :: r, v

    jg = 0.0D0
    if(sub2_ndim /= 3) return
    r2max = sub2_fbr**2
    vol = sub2_info%dx**3
    h = 0.5D0*sub2_info%boxlen
    do key=1, sub2_info%ntot
        if(sub2_ghostidx(key) /= 0 .or. sub2_dist2(key) > r2max) cycle
        rho = sub2_array(sind)%hydro(key,1)
        if(rho <= 0.0D0) cycle
        r(1) = (dble(sub2_key1tox(key)) - 0.5D0)*sub2_info%dx - h
        r(2) = (dble(sub2_key1toy(key)) - 0.5D0)*sub2_info%dx - h
        r(3) = (dble(sub2_key1toz(key)) - 0.5D0)*sub2_info%dx - h
        v = sub2_array(sind)%hydro(key,2:4)                    !! rho v
        jg(1) = jg(1) + (r(2)*v(3) - r(3)*v(2))*vol
        jg(2) = jg(2) + (r(3)*v(1) - r(1)*v(3))*vol
        jg(3) = jg(3) + (r(1)*v(2) - r(2)*v(1))*vol
    end do

end subroutine sub2_grid_jgas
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
!! Offset (from the sink, per dimension) of the RAMSES finest-cell face that lies
!! inside the grid box [x_s - L/2, x_s + L/2) (L = finest cell size): the face below
!! or above the sink, in (-L/2, L/2]. RAMSES cell faces are at multiples of L
!! (positions from 0, icoarse_min = 0).
subroutine sub2_acc_face(xs, face)
    use sub2_commons
    implicit none

    real(sub2_dp), dimension(1:3), intent(in)  :: xs
    real(sub2_dp), dimension(1:3), intent(out) :: face
    integer :: d
    real(sub2_dp) :: l, fl

    l = sub2_info%boxlen
    do d=1, 3
        fl = floor(xs(d)/l)*l - xs(d)            !! lower face of the host cell, in (-L, 0]
        if(fl > -0.5D0*l) then
            face(d) = fl
        else
            face(d) = fl + l
        end if
    end do

end subroutine sub2_acc_face
!################################################################
!################################################################
!################################################################
!################################################################
!! Point inside each RAMSES finest cell b (b = 1 + s1 + 2 s2 + 4 s3, see acc_dmbin)
!! overlapped by the grid box of a sink at xs: the middle of the part of the box on
!! that side of the face (sub2_acc_face), in code units.
subroutine sub2_acc_points(xs, pts)
    use sub2_commons
    implicit none

    real(sub2_dp), dimension(1:3), intent(in)  :: xs
    real(sub2_dp), dimension(1:3,1:8), intent(out) :: pts
    integer :: b, d
    real(sub2_dp) :: hl
    real(sub2_dp), dimension(1:3) :: face

    hl = 0.5D0*sub2_info%boxlen
    call sub2_acc_face(xs, face)
    do b=1, 8
        do d=1, 3
            if(btest(b-1, d-1)) then
                pts(d,b) = xs(d) + 0.5D0*(face(d) + hl)
            else
                pts(d,b) = xs(d) + 0.5D0*(face(d) - hl)
            end if
        end do
    end do

end subroutine sub2_acc_points
!################################################################
!################################################################
!################################################################
!################################################################
!! Entry of grid i in sub2_sinkarray (by sink_ind if it matches, else by id); 0: none
integer function sub2_sink_entry(i)
    use sub2_commons
    implicit none

    integer, intent(in) :: i
    integer :: k, n

    n = sub2_ramparam%nsink
    k = sub2_array(i)%sink_ind
    if(k >= 1 .and. k <= n) then
        if(sub2_sinkarray(k)%sink_id == sub2_array(i)%sink_id) then
            sub2_sink_entry = k
            return
        end if
    end if
    do k=n, 1, -1
        if(sub2_sinkarray(k)%sink_id == sub2_array(i)%sink_id) exit
    end do
    sub2_sink_entry = k

end function sub2_sink_entry
!################################################################
!################################################################
!################################################################
!################################################################
!! Active mode, start of a fine step (sub2_fine_update): the RAMSES finest-cell face
!! inside the box of grid i per dimension (pface, pidx) and zero accumulators.
subroutine sub2_sync_setup(i)
    use sub2_commons
    implicit none

    integer, intent(in) :: i
    integer :: k, d, ii
    integer, external :: sub2_sink_entry
    real(sub2_dp) :: hl

    associate(g => sub2_array(i))
    g%pflux  = 0.0D0
    g%pstate = 0.0D0
    g%pidx   = 0
    k = sub2_sink_entry(i)
    if(k == 0) return
    call sub2_acc_face(sub2_sinkarray(k)%sink_pos, g%pface)
    hl = 0.5D0*sub2_info%boxlen
    do d=1, 3
        do ii=1, sub2_nn
            if((dble(ii) - 0.5D0)*sub2_info%dx - hl < g%pface(d)) g%pidx(d) = ii
        end do
        if(g%pidx(d) >= sub2_nn) g%pidx(d) = 0
    end do
    end associate

end subroutine sub2_sync_setup
!################################################################
!################################################################
!################################################################
!################################################################
!! Transport exchange list (sub2_active; collective, every fine step after B).
!! The faces of SUB2 whose two cells lie in different RAMSES finest cells (cell of the
!! centre) carry transport between these cells: the box faces whose ghost lies in
!! another cell than the interior cell (bflux, bstate), and the faces of the plane
!! of a RAMSES face inside the box (pflux, pstate). Faces whose two sides lie in the
!! same RAMSES cell move gas inside that cell: nothing for RAMSES. Per pair p (lower
!! cell, d; see sub2_synfs), the transport in +d through the fixed (lab) face:
!!   F_lab = G(F) + U_lab v_frame,d,  G: Galilean transform of the frame fluxes
!!   (rho; rho v + rho v_f; E + rho v.v_f + rho v_f^2/2), U_lab the same transform of
!!   the summed face state (the SUB2 faces move with the frame, the RAMSES faces not),
!! and the part of the face, (number of SUB2 faces) dx^2/L^2.
!! sub2_restrict: the grid gas per RAMSES cell (mass, momentum, energy, lab frame) and
!! the covered fraction of the cell (sub2_synst).
subroutine sub2_sync_collect()
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none

    integer, parameter :: nv = 1 + 6*sub2_npair + 48   !! has, fs(1:5,p), count(p), st(1:6,b)
    integer, parameter :: ns = 1 + 6*sub2_npair        !! offset of st
    integer :: i, k, n, d, e1, e2, l, p, ng, key, b1, b2, ic, cnt1, cnt2, b
    integer, dimension(1:sub2_nn,1:3) :: lb
    real(sub2_dp), dimension(1:5,1:8) :: sb
    real(sub2_dp), dimension(1:5) :: h
    integer, dimension(1:3) :: o, gi, ii, li, lg, lw
    integer, external :: sub2_sink_entry
    real(sub2_dp) :: hl, dx, bl, sgn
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
    bl = sub2_info%boxlen
    hl = 0.5D0*bl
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
            o(d) = floor((xs(d) - hl)/bl)
        end do
        buf(nv*(k-1)+1) = 1.0D0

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
                lg(l) = floor(xg(l)/bl) - o(l)
                li(l) = floor(xi(l)/bl) - o(l)
            end do
            if(lg(d) == li(d)) cycle
            if(gi(d) > sub2_nn) then
                lw = li;  sgn = 1.0D0                    !! ghost above: outflow is +d
            else
                lw = lg;  sgn = -1.0D0                   !! ghost below: outflow is -d
            end if
            fl = sgn*g%bflux(ng,1:5)
            st = g%bstate(ng,1:5)
            call add_pair(lw, d, fl, st, 1)
        end do

        !! plane of a RAMSES face inside the box, per lateral RAMSES cell
        do d=1, 3
            if(g%pidx(d) < 1) cycle
            e1 = 1 + mod(d, 3)
            e2 = 1 + mod(d+1, 3)
            do l=1, 4
                b1 = mod(l-1, 2)
                b2 = (l-1)/2
                cnt1 = count_side(e1, b1)
                cnt2 = count_side(e2, b2)
                if(cnt1*cnt2 == 0) cycle
                xi(d)  = xs(d) + (dble(g%pidx(d)) - 0.5D0)*dx - hl
                xi(e1) = xs(e1) + 0.5D0*(g%pface(e1) + merge(hl, -hl, b1 == 1))
                xi(e2) = xs(e2) + 0.5D0*(g%pface(e2) + merge(hl, -hl, b2 == 1))
                do ic=1, 3
                    lw(ic) = floor(xi(ic)/bl) - o(ic)
                end do
                fl = g%pflux(1:5,l,d)
                st = g%pstate(1:5,l,d)
                call add_pair(lw, d, fl, st, cnt1*cnt2)
            end do
        end do

        !! restriction: grid gas per RAMSES cell b (lattice 0/1 per dimension), lab frame
        if(sub2_restrict) then
            do d=1, 3
                do ic=1, sub2_nn
                    lb(ic,d) = min(max(floor((xs(d) + (dble(ic) - 0.5D0)*dx - hl)/bl) - o(d), 0), 1)
                end do
            end do
            sb = 0.0D0
            !$omp parallel do private(key,b,h) reduction(+:sb) schedule(static)
            do key=1, sub2_info%ntot
                if(sub2_key1tox(key) < 1 .or. sub2_key1tox(key) > sub2_nn) cycle
                if(sub2_key1toy(key) < 1 .or. sub2_key1toy(key) > sub2_nn) cycle
                if(sub2_key1toz(key) < 1 .or. sub2_key1toz(key) > sub2_nn) cycle
                b = 1 + lb(sub2_key1tox(key),1) + 2*lb(sub2_key1toy(key),2) + 4*lb(sub2_key1toz(key),3)
                h = sub2_array(i)%hydro(key,1:5)
                sb(:,b) = sb(:,b) + h
            end do
            !$omp end parallel do
            do b=1, 8
                h = sb(:,b)*dx**3
                !! Galilean transform to the lab
                h(5)   = h(5) + sum(h(2:4)*vf) + 0.5D0*h(1)*sum(vf**2)
                h(2:4) = h(2:4) + h(1)*vf
                buf(nv*(k-1)+ns+6*(b-1)+1:nv*(k-1)+ns+6*(b-1)+5) = h
                b1 = 1
                do d=1, 3
                    b1 = b1*count(lb(:,d) == ibits(b-1, d-1, 1))
                end do
                buf(nv*(k-1)+ns+6*b) = dble(b1)*(dx/bl)**3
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
            sub2_syno(d,k) = floor((sub2_sinkarray(k)%sink_pos(d) - hl)/bl)
        end do
        do p=1, sub2_npair
            sub2_synfs(1:5,p,k) = buf(nv*(k-1)+1+5*(p-1)+1:nv*(k-1)+1+5*p)
            sub2_syna(p,k)      = buf(nv*(k-1)+1+5*sub2_npair+p)*(dx/bl)**2
        end do
        if(sub2_restrict) sub2_synst(:,:,k) = reshape(buf(nv*(k-1)+ns+1:nv*k), (/6, 8/))
    end do
    deallocate(buf)

contains
    !! number of interior indices on side b (0: below the RAMSES face, 1: above) along e
    integer function count_side(e, b)
        integer, intent(in) :: e, b
        integer :: jj
        count_side = 0
        do jj=1, sub2_nn
            if((((dble(jj) - 0.5D0)*dx - hl) >= sub2_array(i)%pface(e)) .eqv. (b == 1)) count_side = count_side + 1
        end do
    end function count_side

    !! add the +d transport fl (frame, through faces moving with the frame) and the
    !! face state st (frame) of nf SUB2 faces to the pair (lower cell lw, d) of entry k
    subroutine add_pair(lw, dd, fl, st, nf)
        integer, dimension(1:3), intent(in) :: lw
        integer, intent(in) :: dd, nf
        real(sub2_dp), dimension(1:5), intent(in) :: fl, st
        real(sub2_dp), dimension(1:5) :: fo, so
        integer :: pp, i0
        if(any(lw < -1) .or. any(lw > 2)) return
        pp = 1 + (lw(1)+1) + 4*(lw(2)+1) + 16*(lw(3)+1) + 64*(dd-1)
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
        buf(i0) = buf(i0) + dble(nf)
    end subroutine add_pair
end subroutine sub2_sync_collect
!################################################################
!################################################################
!################################################################
!################################################################
!! Sources of RAMSES in the covered cells (sub2_active, sub2_restrict; sub2_fine_update,
!! after the frame update): RAMSES cell b of the grid of entry k (sub2_synid) got
!! sub2_srcdu(:,b,k) from other modules since the last restriction (other sinks,
!! stars, winds; sub2_sink.f90 sub2_src). The grid gas in b takes the covered part
!! f_b of it (the cell holds it uniformly), in the frame of the grid:
!!   dM = f_b dM_lab,  dP = f_b (dP_lab - dM_lab v_f),
!!   dE = f_b (dE_lab - dP_lab.v_f + dM_lab v_f^2/2)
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
    integer :: k, b, d, ic, key
    integer, dimension(1:sub2_nn,1:3) :: lb
    integer, dimension(1:3) :: o
    real(sub2_dp) :: hl, bl, dx, vol, f, rho, ek, gam, smallp
    real(sub2_dp), dimension(1:3) :: xs, vf
    real(sub2_dp), dimension(1:5) :: du
    real(sub2_dp), dimension(1:5,1:8) :: gb, tb
    real(sub2_dp), dimension(1:3,1:8) :: dv
    real(sub2_dp), dimension(1:8) :: s, kb, qb

    associate(g => sub2_array(i))
    do k=1, sub2_synn
        if(sub2_synhas(k) .and. sub2_synid(k) == g%sink_id) exit
    end do
    if(k > sub2_synn) return
    if(all(sub2_srcdu(:,:,k) == 0.0D0)) return

    bl  = sub2_info%boxlen
    hl  = 0.5D0*bl
    dx  = sub2_info%dx
    vol = dx**3
    gam = sub2_ramparam%gamma
    smallp = sub2_ramparam%smallc**2/gam
    xs = sub2_sinkarray(g%sink_ind)%sink_pos
    vf = g%vframe
    o  = sub2_syno(:,k)
    do d=1, 3
        do ic=1, sub2_nn
            lb(ic,d) = min(max(floor((xs(d) + (dble(ic) - 0.5D0)*dx - hl)/bl) - o(d), 0), 1)
        end do
    end do

    !! grid gas per cell b (frame)
    gb = 0.0D0
    !$omp parallel do private(key,b) reduction(+:gb) schedule(static)
    do key=1, sub2_info%ntot
        if(sub2_key1tox(key) < 1 .or. sub2_key1tox(key) > sub2_nn) cycle
        if(sub2_key1toy(key) < 1 .or. sub2_key1toy(key) > sub2_nn) cycle
        if(sub2_key1toz(key) < 1 .or. sub2_key1toz(key) > sub2_nn) cycle
        b = 1 + lb(sub2_key1tox(key),1) + 2*lb(sub2_key1toy(key),2) + 4*lb(sub2_key1toz(key),3)
        gb(:,b) = gb(:,b) + g%hydro(key,1:5)
    end do
    !$omp end parallel do
    gb = gb*vol

    !! source of b in the frame; mass scale and velocity change
    tb = 0.0D0
    s  = 1.0D0
    dv = 0.0D0
    do b=1, 8
        f  = sub2_synst(6,b,k)
        du = sub2_srcdu(:,b,k)
        if(f <= 0.0D0 .or. gb(1,b) <= 0.0D0 .or. all(du == 0.0D0)) cycle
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

    !! pass 1: mass scale and velocity change; kinetic energy they add per b
    kb = 0.0D0
    !$omp parallel do private(key,b,rho,ek) reduction(+:kb) schedule(static)
    do key=1, sub2_info%ntot
        if(sub2_key1tox(key) < 1 .or. sub2_key1tox(key) > sub2_nn) cycle
        if(sub2_key1toy(key) < 1 .or. sub2_key1toy(key) > sub2_nn) cycle
        if(sub2_key1toz(key) < 1 .or. sub2_key1toz(key) > sub2_nn) cycle
        b = 1 + lb(sub2_key1tox(key),1) + 2*lb(sub2_key1toy(key),2) + 4*lb(sub2_key1toz(key),3)
        if(s(b) == 1.0D0 .and. all(tb(:,b) == 0.0D0)) cycle
        g%hydro(key,1:5) = g%hydro(key,1:5)*s(b)
        rho = g%hydro(key,1)
        ek  = 0.5D0*sum(g%hydro(key,2:4)**2)/rho
        g%hydro(key,2:4) = g%hydro(key,2:4) + rho*dv(:,b)
        kb(b) = kb(b) + 0.5D0*sum(g%hydro(key,2:4)**2)/rho - ek
    end do
    !$omp end parallel do

    !! pass 2: the rest of the energy as heat per mass
    do b=1, 8
        qb(b) = 0.0D0
        if(all(tb(:,b) == 0.0D0)) cycle
        qb(b) = (tb(5,b) - (s(b) - 1.0D0)*gb(5,b) - kb(b)*vol)/(s(b)*gb(1,b))
    end do
    !$omp parallel do private(key,b,rho,ek) schedule(static)
    do key=1, sub2_info%ntot
        if(sub2_key1tox(key) < 1 .or. sub2_key1tox(key) > sub2_nn) cycle
        if(sub2_key1toy(key) < 1 .or. sub2_key1toy(key) > sub2_nn) cycle
        if(sub2_key1toz(key) < 1 .or. sub2_key1toz(key) > sub2_nn) cycle
        b = 1 + lb(sub2_key1tox(key),1) + 2*lb(sub2_key1toy(key),2) + 4*lb(sub2_key1toz(key),3)
        if(all(tb(:,b) == 0.0D0)) cycle
        rho = g%hydro(key,1)
        g%hydro(key,5) = g%hydro(key,5) + rho*qb(b)
        ek  = 0.5D0*sum(g%hydro(key,2:4)**2)/rho
        g%hydro(key,5) = max(g%hydro(key,5), ek + rho*smallp/(gam - 1.0D0))
    end do
    !$omp end parallel do
    end associate

end subroutine sub2_src_apply
