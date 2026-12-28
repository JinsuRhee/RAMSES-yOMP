!################################################################
!################################################################
!################################################################
!################################################################
!! Sink mergers, sub2_merge = 'inherit' or 'nbody' (collective; called by sub2_fine_update
!! after the sink update and the satellite orbits, before the grids are used in this
!! fine step).
!!   RAMSES moves the sinks at every fine step, so the pairs are checked here and not
!!   only at the coarse step. The sink list is replicated on every rank, so every rank
!!   takes the same decisions without MPI.
!!   A pair (i, j) of sinks with grids (not absorbed, not satellites) is caught when
!!     forced: max_d |x_j - x_i|_d < L (L: box length of a grid): the boxes would
!!             overlap and hold the same gas twice (also an unbound pair), or
!!     bound : |x_j - x_i| <= rmerge dx_min (RAMSES rmerge, dx_min as merge_sink) and,
!!             with vrel_merge, 1/2 mu |v_j - v_i|^2 < G m_i m_j/|x_j - x_i|.
!!   The lighter sink (companion; equal masses: the larger id) is
!!   absorbed by the heavier (main; the root of its group when the main is absorbed later):
!!     - the stored AGN energy of the companion grid (fb_ewait, fb_esave, fb_ejet,
!!       fb_mjet, fb_mdef) is added to the grid of the root (one MPI_ALLREDUCE),
!!     - the companion grid is removed (its gas is in the RAMSES cells since the last
!!       restriction; from this fine step on RAMSES computes those cells),
!!     - (sub2_mrgid, sub2_mrgroot) records it: RAMSES skips its accretion and AGN
!!       feedback (sub2_has_grid), and merge_sink merges the pair at the next coarse
!!       step, the main sink keeping its position (sub2_sink.f90 sub2_merge_root).
!!   nbody: a companion with q <= sub2_nbody_qmax that has no satellites itself becomes
!!   a satellite of the main sink instead: its grid is removed, its stored AGN energy is
!!   kept in sub2_satfb, it stays a RAMSES sink and SUB2 integrates its orbit
!!   (sub2_nbody_step). A satellite within sub2_nbody_rbin SUB2 cells of its host is
!!   absorbed by the host as above, its stored energy going to the host grid.
subroutine sub2_merge_check()
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none

    integer, parameter :: nv = 6          !! number of grids, fb_ewait, fb_esave, fb_ejet, fb_mjet, fb_mdef
    integer :: n, i, j, k, m, s, im, ic, ih, nnew, it, ns
    logical :: forced, bound, lnb
    logical, dimension(:), allocatable :: gone
    integer, dimension(:), allocatable :: kind, itgt, isat
    integer, dimension(:), allocatable :: oldh            !! satellite moved to a new host: its old host id (0: not moved)
    integer :: t, jt, nmv
    real(sub2_dp) :: ms, mt
    real(sub2_dp) :: lbox, dxmin, rmrg, r, rinf, mi, mj, mu, ekin, egrav, bl, q
    real(sub2_dp), dimension(1:3) :: d, dv
    real(sub2_dp), dimension(:), allocatable :: buf, rbuf
    integer, external :: sub2_sink_index
#ifndef WITHOUTMPI
    integer :: info
    real(sub2_dp), dimension(:), allocatable :: buf_all
#endif

    n = sub2_ramparam%nsink
    if(sub2_mrg_mode /= sub2_mrg_inherit .and. sub2_mrg_mode /= sub2_mrg_nbody) return
    if(n < 2) return
    lnb = sub2_mrg_mode == sub2_mrg_nbody

    lbox  = sub2_info%boxlen
    dxmin = sub2_ramparam%scale*0.5D0**(sub2_ramparam%lmax - sub2_ramparam%nlevelsheld)/sub2_ramparam%aexp
    rmrg  = sub2_ramparam%rmerge*dxmin
    bl    = sub2_ramparam%boxlen

    !! kind(j): 0 nothing, 1 absorbed now (had a grid), 2 new satellite, 3 satellite absorbed now
    allocate(gone(1:n), kind(1:n), itgt(1:n), isat(1:n), oldh(1:max(sub2_ramparam%nsinkmax,1)))
    oldh = 0
    kind = 0
    itgt = 0
    isat = 0
    do j=1, n
        gone(j) = any(sub2_mrgid(1:sub2_nmrg) == sub2_sinkarray(j)%sink_id)
    end do
    do s=1, sub2_nsat
        j = sub2_sink_index(sub2_satid(s))
        if(j > 0) then
            gone(j) = .true.
            isat(j) = s
        end if
    end do

    !!----- nbody: satellites that reached their host
    nnew = 0
    do s=1, sub2_nsat
        j  = sub2_sink_index(sub2_satid(s))
        ih = sub2_sink_index(sub2_sathost(s))
        if(j < 1 .or. ih < 1) cycle
        d = sub2_sinkarray(j)%sink_pos - sub2_sinkarray(ih)%sink_pos
        d = d - bl*nint(d/bl)
        r = sqrt(sum(d**2))
        if(r >= sub2_nbody_rbin*sub2_info%dx) cycle
        kind(j) = 3
        nnew = nnew + 1
        call add_mrg(j, ih)
        if(sub2_ramparam%myid == 1) then
            write(*,'(a,i8,a,i8,1P,2(a,E10.3))') ' SUBSUB merge: satellite', sub2_satid(s), ' absorbed by sink', &
                & sub2_sathost(s), '  r/dx =', r/sub2_info%dx, '  q =', sub2_sinkarray(j)%sink_mass &
                & /max(sub2_sinkarray(ih)%sink_mass, tiny(1.0D0))
        end if
    end do

    !!----- nbody: two satellites of the same host closer than sub2_merge_rbin cells: the
    !!   lighter is absorbed by the heavier (RAMSES merges them at the next coarse step,
    !!   at the heavier's position); the heavier gets the momentum and the stored AGN
    !!   energy at once (its SUB2 velocity is the one written back to RAMSES)
    do s=1, sub2_nsat
        j = sub2_sink_index(sub2_satid(s))
        if(j < 1) cycle
        if(kind(j) /= 0) cycle
        do t=s+1, sub2_nsat
            if(sub2_sathost(t) /= sub2_sathost(s)) cycle
            jt = sub2_sink_index(sub2_satid(t))
            if(jt < 1) cycle
            if(kind(jt) /= 0) cycle
            d = sub2_satx(:,t) - sub2_satx(:,s)
            d = d - bl*nint(d/bl)
            r = sqrt(sum(d**2))
            if(r >= sub2_nbody_rbin*sub2_info%dx) cycle
            ms = sub2_sinkarray(j)%sink_mass
            mt = sub2_sinkarray(jt)%sink_mass
            !! sat_absorb(lighter, its index, heavier, its index)
            if(mt > ms .or. (mt == ms .and. sub2_satid(t) < sub2_satid(s))) then
                call sat_absorb(s, j, t, jt)
            else
                call sat_absorb(t, jt, s, j)
            end if
            nnew = nnew + 1
            if(kind(j) /= 0) exit
        end do
    end do

    !!----- Pairs of sinks with grids (the same order on every rank)
    do i=1, n-1
        if(gone(i)) cycle
        do j=i+1, n
            if(gone(j)) cycle
            d = sub2_sinkarray(j)%sink_pos - sub2_sinkarray(i)%sink_pos
            d = d - bl*nint(d/bl)
            rinf = maxval(abs(d))
            if(rinf >= max(lbox, rmrg)) cycle
            r = sqrt(sum(d**2))
            mi = sub2_sinkarray(i)%sink_mass
            mj = sub2_sinkarray(j)%sink_mass
            forced = rinf < lbox
            bound  = .false.
            if(r <= rmrg) then
                if(sub2_ramparam%vrel_merge) then
                    dv    = sub2_sinkarray(j)%sink_vel - sub2_sinkarray(i)%sink_vel
                    mu    = mi*mj/max(mi + mj, tiny(1.0D0))
                    ekin  = 0.5D0*mu*sum(dv**2)
                    egrav = sub2_ramparam%factG*mi*mj/max(r, tiny(1.0D0))
                    bound = ekin < egrav
                else
                    bound = .true.
                end if
            end if
            if(.not.(forced .or. bound)) cycle

            !! main and companion
            if(mj > mi .or. (mj == mi .and. sub2_sinkarray(j)%sink_id < sub2_sinkarray(i)%sink_id)) then
                im = j;  ic = i
            else
                im = i;  ic = j
            end if
            q = min(mi, mj)/max(mi, mj, tiny(1.0D0))
            !! nbody: a companion to hand off keeps its grid (and its accretion and AGN
            !! feedback) until the two grids overlap; then it becomes a satellite (between
            !! L/2 and L it is outside the host box and its AGN feedback is missing)
            if(lnb .and. q <= sub2_nbody_qmax .and. .not. forced) cycle
            gone(ic) = .true.
            nnew = nnew + 1
            if(lnb .and. q <= sub2_nbody_qmax) then
                !! nbody: the companion becomes a satellite of the main sink, and so do its
                !! own satellites (flat hierarchy: all orbit the main sink, with their mutual
                !! gravity, sub2_nbody_step)
                kind(ic) = 2
                call move_sats(ic, im)
                sub2_nsat = sub2_nsat + 1
                ns = sub2_nsat
                sub2_satid(ns)   = sub2_sinkarray(ic)%sink_id
                sub2_sathost(ns) = sub2_sinkarray(im)%sink_id
                sub2_satx(:,ns)  = sub2_sinkarray(ic)%sink_pos
                sub2_satv(:,ns)  = sub2_sinkarray(ic)%sink_vel
                sub2_satfb(:,ns) = 0.0D0
                sub2_satst(ns)   = sub2_ptstate()
                sub2_satin(ns)   = rinf < 0.5D0*lbox
                sub2_satinp(ns)  = .false.
                sub2_satdp(:,ns) = 0.0D0
                isat(ic) = ns
                if(sub2_ramparam%myid == 1) then
                    write(*,'(a,i8,a,i8,a,1P,3(a,E10.3))') ' SUBSUB merge: sink', sub2_sinkarray(ic)%sink_id, &
                        & ' handed to SUB2 around sink', sub2_sinkarray(im)%sink_id, &
                        & merge(' (forced)', ' (bound) ', forced .and. .not. bound), &
                        & '  r/dx_min =', r/dxmin, '  max|dx_d|/L =', rinf/lbox, '  q =', q
                end if
            else
                kind(ic) = 1
                call add_mrg(ic, im)
                !! the satellites of the companion now orbit the main sink
                call move_sats(ic, im)
                if(sub2_ramparam%myid == 1) then
                    write(*,'(a,i8,a,i8,a,1P,3(a,E10.3))') ' SUBSUB merge: sink', sub2_sinkarray(ic)%sink_id, &
                        & ' absorbed by sink', sub2_sinkarray(im)%sink_id, merge(' (forced)', ' (bound) ', forced .and. .not. bound), &
                        & '  r/dx_min =', r/dxmin, '  max|dx_d|/L =', rinf/lbox, '  q =', q
                end if
            end if
            if(ic == i) exit
        end do
    end do
    !!----- Satellites that changed host: their state (sub2_satst) from the owner rank of
    !!   the old host grid to every rank (the grids still exist here)
    nmv = count(oldh(1:sub2_nsat) /= 0)
    if(nmv > 0) call sat_transfer()

    if(nnew == 0) then
        deallocate(gone, kind, itgt, isat, oldh)
        return
    end if

    !!----- Root (sink index) of every newly absorbed sink
    do j=1, n
        if(kind(j) /= 1 .and. kind(j) /= 3) cycle
        do k=1, sub2_nmrg
            if(sub2_mrgid(k) /= sub2_sinkarray(j)%sink_id) cycle
            itgt(j) = sub2_sink_index(sub2_mrgroot(k))
            exit
        end do
    end do

    !!----- Stored AGN energy of the grids that go (per companion), one MPI_ALLREDUCE
    allocate(buf(1:nv*n), rbuf(1:nv*n))
    buf = 0.0D0
    do i=1, sub2_info%indend
        j = sub2_array(i)%sink_ind
        if(j < 1 .or. j > n) cycle
        if(kind(j) /= 1 .and. kind(j) /= 2) cycle
        buf(nv*(j-1)+1) = 1.0D0
        buf(nv*(j-1)+2) = sub2_array(i)%fb_ewait
        buf(nv*(j-1)+3) = sub2_array(i)%fb_esave
        buf(nv*(j-1)+4) = sub2_array(i)%fb_ejet
        buf(nv*(j-1)+5) = sub2_array(i)%fb_mjet
        buf(nv*(j-1)+6) = sub2_array(i)%fb_mdef
        if(sub2_array(i)%acc_dmstep /= 0.0D0) then
            write(*,'(a,i8,a,1P,E10.3)') ' SUBSUB merge: sink', sub2_sinkarray(j)%sink_id, &
                & ' loses its grid and drops the accreted mass not taken by RAMSES', sub2_array(i)%acc_dmstep
        end if
    end do
#ifndef WITHOUTMPI
    allocate(buf_all(1:nv*n))
    call MPI_ALLREDUCE(buf, buf_all, nv*n, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
    buf = buf_all
    deallocate(buf_all)
#endif
    !! per root: absorbed grids and absorbed satellites; new satellites keep theirs
    rbuf = 0.0D0
    do j=1, n
        select case(kind(j))
        case(1)
            it = itgt(j)
            if(it < 1) cycle
            rbuf(nv*(it-1)+1:nv*it) = rbuf(nv*(it-1)+1:nv*it) + buf(nv*(j-1)+1:nv*j)
        case(2)
            !! the stored energy of its grid goes with the satellite (released by its own
            !! feedback inside the host grid, or by the host at absorption)
            s = isat(j)
            sub2_satst(s)%fb_ewait = buf(nv*(j-1)+2)
            sub2_satst(s)%fb_esave = buf(nv*(j-1)+3)
            sub2_satst(s)%fb_ejet  = buf(nv*(j-1)+4)
            sub2_satst(s)%fb_mjet  = buf(nv*(j-1)+5)
            sub2_satst(s)%fb_mdef  = buf(nv*(j-1)+6)
        case(3)
            it = itgt(j)
            if(it < 1) cycle
            rbuf(nv*(it-1)+1) = rbuf(nv*(it-1)+1) + 1.0D0
            !! (sub2_satst is current on the owner rank of the host grid, the only rank
            !!  that applies rbuf to that grid below)
            s = isat(j)
            rbuf(nv*(it-1)+2) = rbuf(nv*(it-1)+2) + sub2_satst(s)%fb_ewait
            rbuf(nv*(it-1)+3) = rbuf(nv*(it-1)+3) + sub2_satst(s)%fb_esave
            rbuf(nv*(it-1)+4) = rbuf(nv*(it-1)+4) + sub2_satst(s)%fb_ejet
            rbuf(nv*(it-1)+5) = rbuf(nv*(it-1)+5) + sub2_satst(s)%fb_mjet
            rbuf(nv*(it-1)+6) = rbuf(nv*(it-1)+6) + sub2_satst(s)%fb_mdef
        end select
    end do
    do i=1, sub2_info%indend
        j = sub2_array(i)%sink_ind
        if(j < 1 .or. j > n) cycle
        if(rbuf(nv*(j-1)+1) <= 0.5D0) cycle
        sub2_array(i)%fb_ewait = sub2_array(i)%fb_ewait + rbuf(nv*(j-1)+2)
        sub2_array(i)%fb_esave = sub2_array(i)%fb_esave + rbuf(nv*(j-1)+3)
        sub2_array(i)%fb_ejet  = sub2_array(i)%fb_ejet  + rbuf(nv*(j-1)+4)
        sub2_array(i)%fb_mjet  = sub2_array(i)%fb_mjet  + rbuf(nv*(j-1)+5)
        sub2_array(i)%fb_mdef  = sub2_array(i)%fb_mdef  + rbuf(nv*(j-1)+6)
        write(*,'(a,i8,a,i3,a,1P,5E11.3)') ' SUBSUB merge: sink', sub2_sinkarray(j)%sink_id, ' takes from', &
            & nint(rbuf(nv*(j-1)+1)), ' sink(s) fb_ewait, fb_esave, fb_ejet, fb_mjet, fb_mdef =', rbuf(nv*(j-1)+2:nv*j)
    end do
    deallocate(buf, rbuf)

    !!----- Remove the grids that go (as sub2_coarse: the last entry fills the hole) and
    !!   their owner in the task controller
    i = 1
    do while(i <= sub2_info%indend)
        j = sub2_array(i)%sink_ind
        if(j >= 1 .and. j <= n) then
            if(kind(j) == 1 .or. kind(j) == 2) then
                call sub2_deallocate_array(i)
                if(i < sub2_info%indend) call sub2_move_array(sub2_info%indend, i)
                sub2_info%indend = sub2_info%indend - 1
                cycle
            end if
        end if
        i = i + 1
    end do
    !! (task index = sink index within the coarse step; owner 0: no grid. sub2_get_bccells
    !!  sends it no cells; at the next sub2_coarse the sink is gone, gets a new grid, or
    !!  stays a satellite without one)
    do k=1, min(sub2_ntask, n)
        if((kind(k) == 1 .or. kind(k) == 2) .and. sub2_task_id(k) == sub2_sinkarray(k)%sink_id) sub2_task_rank(k) = 0
    end do

    !!----- Absorbed satellites leave the list
    do j=1, n
        if(kind(j) == 3 .or. kind(j) == 4) sub2_satid(isat(j)) = 0
    end do
    call sub2_sat_compact()

    deallocate(gone, kind, itgt, isat, oldh)

contains
    !! satellites of sink index jc now orbit sink index jm (flat hierarchy)
    subroutine move_sats(jc, jm)
        integer, intent(in) :: jc, jm
        integer :: ss, nm
        nm = 0
        do ss=1, sub2_nsat
            if(sub2_sathost(ss) /= sub2_sinkarray(jc)%sink_id) cycle
            if(oldh(ss) == 0) oldh(ss) = sub2_sathost(ss)
            sub2_sathost(ss) = sub2_sinkarray(jm)%sink_id
            nm = nm + 1
        end do
        if(nm > 0 .and. sub2_ramparam%myid == 1) write(*,'(a,i4,a,i8,a,i8)') ' SUBSUB merge:', nm, &
            & ' satellite(s) of sink', sub2_sinkarray(jc)%sink_id, ' now orbit sink', sub2_sinkarray(jm)%sink_id
    end subroutine move_sats

    !! satellite sl (sink index jl) absorbed by satellite sh (sink index jh)
    subroutine sat_absorb(sl, jl, sh, jh)
        integer, intent(in) :: sl, jl, sh, jh
        real(sub2_dp) :: ml, mh
        kind(jl) = 4
        call add_mrg(jl, jh)
        ml = sub2_sinkarray(jl)%sink_mass
        mh = sub2_sinkarray(jh)%sink_mass
        sub2_satv(:,sh) = (mh*sub2_satv(:,sh) + ml*sub2_satv(:,sl))/max(mh + ml, tiny(1.0D0))
        !! (sub2_satst is current on the owner rank of the host grid, the same for both)
        sub2_satst(sh)%fb_ewait = sub2_satst(sh)%fb_ewait + sub2_satst(sl)%fb_ewait
        sub2_satst(sh)%fb_esave = sub2_satst(sh)%fb_esave + sub2_satst(sl)%fb_esave
        sub2_satst(sh)%fb_ejet  = sub2_satst(sh)%fb_ejet  + sub2_satst(sl)%fb_ejet
        sub2_satst(sh)%fb_mjet  = sub2_satst(sh)%fb_mjet  + sub2_satst(sl)%fb_mjet
        sub2_satst(sh)%fb_mdef  = sub2_satst(sh)%fb_mdef  + sub2_satst(sl)%fb_mdef
        if(sub2_ramparam%myid == 1) write(*,'(a,i8,a,i8,a,i8,1P,2(a,E10.3))') ' SUBSUB merge: satellite', &
            & sub2_satid(sl), ' absorbed by satellite', sub2_satid(sh), ' (host', sub2_sathost(sh), ')  r/dx =', &
            & r/sub2_info%dx, '  q =', ml/max(mh, tiny(1.0D0))
    end subroutine sat_absorb

    !! sub2_satst of the moved satellites: packed by the rank that holds the old host
    !! grid, summed over the ranks
    subroutine sat_transfer()
        integer, parameter :: np = sub2_nptv
        integer :: ss, ig, m0
        logical :: own
        real(sub2_dp), dimension(:), allocatable :: pb
#ifndef WITHOUTMPI
        real(sub2_dp), dimension(:), allocatable :: pb_all
#endif
        allocate(pb(1:np*sub2_nsat))
        pb = 0.0D0
        do ss=1, sub2_nsat
            if(oldh(ss) == 0) cycle
            own = .false.
            do ig=1, sub2_info%indend
                if(sub2_array(ig)%sink_id == oldh(ss)) own = .true.
            end do
            m0 = np*(ss-1)
            if(own) call sub2_pt_pack(sub2_satst(ss), pb(m0+1:m0+np))
        end do
#ifndef WITHOUTMPI
        allocate(pb_all(1:np*sub2_nsat))
        call MPI_ALLREDUCE(pb, pb_all, np*sub2_nsat, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
        pb = pb_all
        deallocate(pb_all)
#endif
        do ss=1, sub2_nsat
            if(oldh(ss) == 0) cycle
            m0 = np*(ss-1)
            call sub2_pt_unpack(pb(m0+1:m0+np), sub2_satst(ss))
        end do
        deallocate(pb)
    end subroutine sat_transfer
    !! record: sink index jc absorbed by sink index jm (root: the root of jm), and the
    !! sinks absorbed by jc before now belong to that root
    subroutine add_mrg(jc, jm)
        integer, intent(in) :: jc, jm
        integer :: kk, iroot
        iroot = sub2_sinkarray(jm)%sink_id
        do kk=1, sub2_nmrg
            if(sub2_mrgid(kk) == iroot) then
                iroot = sub2_mrgroot(kk)
                exit
            end if
        end do
        do kk=1, sub2_nmrg
            if(sub2_mrgroot(kk) == sub2_sinkarray(jc)%sink_id) sub2_mrgroot(kk) = iroot
        end do
        sub2_nmrg = sub2_nmrg + 1
        sub2_mrgid(sub2_nmrg)   = sub2_sinkarray(jc)%sink_id
        sub2_mrgroot(sub2_nmrg) = iroot
    end subroutine add_mrg
end subroutine sub2_merge_check
!################################################################
!################################################################
!################################################################
!################################################################
!! nbody satellites: orbit over the last fine step (collective; sub2_fine_update, after
!! the sink update, before sub2_merge_check). dt = sub2_dtlast, the length of the fine
!! step RAMSES has just made. Symplectic Euler:  v <- v + a dt,  x <- x + v dt, then the
!! position and velocity are written back to RAMSES (sub2_setsink).
!!   Inside the host grid box at the last Poisson solve (sub2_satinp, owner rank):
!!     a = -grad(phi - phi_host - phi_sat)(x) - G m_host d/(d^2 + eps^2)^(3/2)
!!     phi: the host grid potential (gas, other mass, boundary, external field) with the
!!     host point (sub2_rinv) and the satellite Plummer point removed; centred
!!     differences at the cell centres, trilinear interpolation. One MPI_ALLREDUCE.
!!     The other satellites of the host are in phi (inside the box as Plummer points,
!!     sub2_poisson; outside through the boundary and the particle density), so their
!!     pull is not added again.
!!   Outside:
!!     a = f_R(x) + g_ext(x) - a_RAMSES(host on sat) - G m_host d/(d^2 + eps^2)^(3/2)
!!     f_R: the RAMSES acceleration field at the satellite without the external analytic
!!     part (CIC on the finest cells, as for the central cloud particle, which sets vsink;
!!     sub2_get_fsat, collective); g_ext: the external analytic part at x;
!!     a_RAMSES: the softened host force in it (sub2_pm_mutual). The rest of f_R is the
!!     force of everything else (gas, stars, dark matter, external field).
!!     The other satellites of the host: their softened RAMSES force in f_R is replaced
!!     by the Plummer point force, as for the host.
!!   d = x_sat - x_host (nearest image), eps = sub2_nbody_eps SUB2 cells.
!!   The host keeps the RAMSES orbit (its reaction to the unsoftened force, of order q,
!!   is not added). sub2_satin: inside the host box at the new position.
subroutine sub2_nbody_step()
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none

    integer :: s, j, ih, i, ns
    real(sub2_dp) :: dt, bl, lbox, eps, gmh, r2, rr
    real(sub2_dp), dimension(1:3) :: d, a, apm, gx
    real(sub2_dp) :: pe
    real(sub2_dp), dimension(:), allocatable :: buf
    real(sub2_dp), dimension(:,:), allocatable :: fsat, xsat, asat, gsat
    integer :: t, jt
    real(sub2_dp) :: gmt
    real(sub2_dp), dimension(1:3) :: dst
    integer, external :: sub2_sink_index
#ifndef WITHOUTMPI
    integer :: info
    real(sub2_dp), dimension(:), allocatable :: buf_all
#endif

    if(sub2_mrg_mode /= sub2_mrg_nbody) return
    call sub2_sat_prune()
    ns = sub2_nsat
    if(ns == 0) return

    dt   = sub2_dtlast
    bl   = sub2_ramparam%boxlen
    lbox = sub2_info%boxlen
    eps  = sub2_nbody_eps*sub2_info%dx

    !!----- Inside the host box: acceleration from the host grid (owner rank)
    allocate(buf(1:4*ns), fsat(1:3,1:ns), xsat(1:3,1:ns))
    buf = 0.0D0
    do i=1, sub2_info%indend
        do s=1, ns
            if(sub2_sathost(s) /= sub2_array(i)%sink_id .or. .not. sub2_satinp(s)) cycle
            call grid_accel(i, s, a)
            buf(4*s-3:4*s-1) = a
            buf(4*s) = 1.0D0
        end do
    end do
#ifndef WITHOUTMPI
    allocate(buf_all(1:4*ns))
    call MPI_ALLREDUCE(buf, buf_all, 4*ns, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
    buf = buf_all
    deallocate(buf_all)
#endif

    !!----- RAMSES acceleration field at the satellites (collective)
    xsat = sub2_satx(:,1:ns)
    call sub2_get_fsat(ns, xsat, fsat)
    !!----- RAMSES gas at the satellites (gas friction outside the box; collective)
    allocate(gsat(1:5,1:ns))
    gsat = 0.0D0
    if(sub2_df_gas) call sub2_get_gsat(ns, xsat, gsat)

    !!----- Accelerations (every rank, the same numbers), all at the positions of the
    !!   start of the step. Satellites of the same host attract each other with the
    !!   softened point force. Inside the box it is already in the grid potential
    !!   (sub2_poisson: the satellites inside as Plummer points, the others through the
    !!   boundary and the particle density); outside it replaces their softened RAMSES
    !!   (PM) force in fsat (sub2_pm_mutual)
    allocate(asat(1:3,1:ns))
    asat = 0.0D0
    do s=1, ns
        ih = sub2_sink_index(sub2_sathost(s))
        gmh = sub2_ramparam%factG*sub2_sinkarray(ih)%sink_mass
        if(buf(4*s) > 0.5D0) then
            a = buf(4*s-3:4*s-1)
        else
            d  = sub2_satx(:,s) - sub2_sinkarray(ih)%sink_pos
            d  = d - bl*nint(d/bl)
            r2 = sum(d**2)
            call sub2_pm_mutual(sub2_sinkarray(ih)%sink_mass, sub2_sinkarray(ih)%sink_pos, d, apm)
            gx = 0.0D0
            if(sub2_ramparam%ext_type /= 0) call sub2_extpot(sub2_ramparam%ext_type, sub2_ramparam%ext_par, &
                & sub2_ramparam%boxlen, sub2_satx(:,s), pe, gx)
            a = fsat(:,s) + gx - apm - gmh*d/(r2 + eps**2)**1.5D0
            !! gas dynamical friction (Ostriker 1999, sub2_df_gas)
            j = sub2_sink_index(sub2_satid(s))
            if(sub2_df_gas .and. j > 0 .and. dt > 0.0D0 .and. gsat(1,s) > 0.0D0) then
                call gas_df(sub2_sinkarray(j)%sink_mass, sub2_satv(:,s), gsat(:,s), gx)
                a = a + gx
            end if
        end if
        if(buf(4*s) <= 0.5D0) then
            do t=1, ns
                if(t == s .or. sub2_sathost(t) /= sub2_sathost(s)) cycle
                jt  = sub2_sink_index(sub2_satid(t))
                if(jt < 1) cycle
                gmt = sub2_ramparam%factG*sub2_sinkarray(jt)%sink_mass
                dst = sub2_satx(:,s) - sub2_satx(:,t)
                dst = dst - bl*nint(dst/bl)
                call sub2_pm_mutual(sub2_sinkarray(jt)%sink_mass, sub2_satx(:,t), dst, apm)
                a = a - gmt*dst/(sum(dst**2) + eps**2)**1.5D0 - apm
            end do
        end if
        !! dynamical friction from collisionless matter (sub2_df)
        j = sub2_sink_index(sub2_satid(s))
        if(sub2_df_mode /= 0 .and. j > 0 .and. dt > 0.0D0) then
            call sub2_df_accel(sub2_sinkarray(j)%sink_mass, sub2_satx(:,s), sub2_satv(:,s), ih, .true., dt, gx)
            a = a + gx
        end if
        asat(:,s) = a
    end do

    deallocate(gsat)

    !!----- Integrate
    do s=1, ns
        j  = sub2_sink_index(sub2_satid(s))
        ih = sub2_sink_index(sub2_sathost(s))
        a  = asat(:,s)
        if(dt > 0.0D0) then
            sub2_satv(:,s) = sub2_satv(:,s) + a*dt
            sub2_satx(:,s) = modulo(sub2_satx(:,s) + sub2_satv(:,s)*dt, bl)
        end if
        sub2_sinkarray(j)%sink_pos = sub2_satx(:,s)
        sub2_sinkarray(j)%sink_vel = sub2_satv(:,s)
        call sub2_setsink(j, sub2_satx(:,s), sub2_satv(:,s))
        d = sub2_satx(:,s) - sub2_sinkarray(ih)%sink_pos
        d = d - bl*nint(d/bl)
        sub2_satin(s) = maxval(abs(d(1:sub2_ndim))) < 0.5D0*lbox
        if(sub2_ramparam%myid == 1 .and. sub2_log_fine > 0) then
            if(mod(sub2_nfine, sub2_log_fine) == 0) then
                rr = sqrt(sum(d**2))
                !! (acc_m, fb_e: state on the owner rank of the host grid, here rank 1)
                write(*,'(a,i8,a,i8,1P,3(a,E11.4),a,L2,5(a,E11.4))') ' SUBSUB nbody: sat', sub2_satid(s), ' host', sub2_sathost(s), &
                    & '  r/dx =', rr/sub2_info%dx, '  |v_rel| =', sqrt(sum((sub2_satv(:,s) - sub2_sinkarray(ih)%sink_vel)**2)), &
                    & '  |a| =', sqrt(sum(a**2)), '  in', sub2_satin(s), '  acc_m =', sub2_satst(s)%acc_m, &
                    & '  fb_e =', sub2_satst(s)%fb_e, '  v2 =', sub2_satst(s)%acc_v2, '  c2 =', sub2_satst(s)%acc_c2, &
                    & '  mdot =', sub2_satst(s)%acc_mdot
            end if
        end if
    end do
    deallocate(buf, fsat, xsat, asat)

contains
    !! Ostriker (1999) gas friction, implicit like sub2_df_accel: a = -k v_rel/(1 + k dt)
    subroutine gas_df(m, v, g, ag)
        real(sub2_dp), intent(in) :: m
        real(sub2_dp), dimension(1:3), intent(in) :: v
        real(sub2_dp), dimension(1:5), intent(in) :: g
        real(sub2_dp), dimension(1:3), intent(out) :: ag
        real(sub2_dp) :: gc, vr, c2, mach, lnl, ci, k
        real(sub2_dp), dimension(1:3) :: dv
        ag = 0.0D0
        gc = sub2_ramparam%factG
        dv = v - g(2:4)
        vr = sqrt(sum(dv**2))
        if(vr <= 0.0D0) return
        c2   = max(g(5), tiny(1.0D0))
        mach = vr/sqrt(c2)
        lnl  = max(log(lbox*(vr**2 + c2)/(gc*m)), 0.0D0)       !! ln(b_max/b_min)
        if(mach < 1.0D0) then
            mach = min(mach, 0.99D0)
            ci = 0.5D0*log((1.0D0 + mach)/(1.0D0 - mach)) - mach
        else
            mach = max(mach, 1.01D0)
            ci = 0.5D0*log(1.0D0 - 1.0D0/mach**2) + lnl
        end if
        ci = min(max(ci, 0.0D0), lnl)
        k  = 4.0D0*acos(-1.0D0)*gc**2*m*g(1)*ci/vr**3
        ag = -k*dv/(1.0D0 + k*dt)
    end subroutine gas_df
    !! Acceleration of satellite ks from grid ig (see above)
    subroutine grid_accel(ig, ks, acc)
        integer, intent(in) :: ig, ks
        real(sub2_dp), dimension(1:3), intent(out) :: acc
        integer :: a1, b1, c1, dd, nn, key, kp, km
        integer, dimension(1:3) :: i0, ic, e
        real(sub2_dp) :: dx, gm, gms, w, pr
        real(sub2_dp), dimension(1:3) :: u, fr, ds, g
        integer, external :: sub2_sink_index
        real(sub2_dp), external :: sub2_sat_prest
        dx  = sub2_info%dx
        nn  = sub2_nn
        gm  = sub2_ramparam%factG*sub2_array(ig)%sink_mass
        gms = sub2_ramparam%factG*sub2_sinkarray(sub2_sink_index(sub2_satid(ks)))%sink_mass
        ds  = sub2_satdp(:,ks)
        do dd=1, 3
            u(dd)  = ds(dd)/dx + 0.5D0*dble(nn) + 0.5D0
            i0(dd) = min(max(floor(u(dd)), 1), nn-1)
            fr(dd) = min(max(u(dd) - dble(i0(dd)), 0.0D0), 1.0D0)
        end do
        acc = 0.0D0
        do c1=0, 1
            do b1=0, 1
                do a1=0, 1
                    ic = i0 + (/a1, b1, c1/)
                    w  = merge(fr(1), 1.0D0 - fr(1), a1 == 1)*merge(fr(2), 1.0D0 - fr(2), b1 == 1) &
                       & *merge(fr(3), 1.0D0 - fr(3), c1 == 1)
                    do dd=1, 3
                        e = 0
                        e(dd) = 1
                        kp = sub2_keynto1(ic(1)+e(1), ic(2)+e(2), ic(3)+e(3))
                        km = sub2_keynto1(ic(1)-e(1), ic(2)-e(2), ic(3)-e(3))
                        g(dd) = -(sub2_sat_prest(ig, kp, gm, gms, ds, eps) &
                              & - sub2_sat_prest(ig, km, gm, gms, ds, eps))/(2.0D0*dx)
                    end do
                    acc = acc + w*g
                end do
            end do
        end do
        acc = acc - gm*ds/(sum(ds**2) + eps**2)**1.5D0
    end subroutine grid_accel
end subroutine sub2_nbody_step
!################################################################
!################################################################
!################################################################
!################################################################
!! Potential of grid ig at key kk without the host point (G M sub2_rinv) and without a
!! satellite Plummer point (G m_s, offset ds, softening eps) (sub2_nbody_step)
real(kind=8) function sub2_sat_prest(ig, kk, gm, gms, ds, eps)
    use sub2_commons
    implicit none
    integer, intent(in) :: ig, kk
    real(sub2_dp), intent(in) :: gm, gms, eps
    real(sub2_dp), dimension(1:3), intent(in) :: ds
    real(sub2_dp), dimension(1:3) :: xk
    xk(1) = (dble(sub2_key1tox(kk)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
    xk(2) = (dble(sub2_key1toy(kk)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
    xk(3) = (dble(sub2_key1toz(kk)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
    sub2_sat_prest = sub2_array(ig)%phi(kk) + gm*sub2_rinv(kk) + gms/sqrt(sum((xk - ds)**2) + eps**2)
end function sub2_sat_prest
!################################################################
!################################################################
!################################################################
!################################################################
!! Force per unit mass that RAMSES puts on a satellite at d from a host of mass mh at
!! xh (box position): the host as one CIC particle on the finest cells (as
!! point_mass_sink; without it the host cloud is also taken as a point), potential from
!! the lattice Green function (sub2_lgf, phi = 4 pi G m/Dx g), force by the 4th-order
!! difference of force_fine, CIC to the central cloud particle of the satellite (RAMSES
!! sets vsink from that particle: move_fine, synchro_fine). Assumes finest cells all
!! around (refined region of the sinks).
subroutine sub2_pm_mutual(mh, xh, d, apm)
    use sub2_commons
    implicit none
    real(sub2_dp), intent(in) :: mh
    real(sub2_dp), dimension(1:3), intent(in) :: xh, d
    real(sub2_dp), dimension(1:3), intent(out) :: apm

    integer :: ii, jj, kk, a1, b1, c1, dd
    integer, dimension(1:3) :: lo, hi, k0, n
    real(sub2_dp) :: dxb, pi4, fac, ca, cb, w, ww
    real(sub2_dp), dimension(1:3) :: fm, ur, fr
    real(sub2_dp), dimension(:,:,:), allocatable :: ph
    real(sub2_dp), dimension(:,:,:,:), allocatable :: fc

    apm = 0.0D0
    if(mh == 0.0D0) return
    dxb = sub2_info%lcell                     !! RAMSES cell at the SUB2 level
    pi4 = 4.0D0*acos(-1.0D0)
    fac = pi4*sub2_ramparam%factG*mh/dxb
    ca  = 2.0D0/(3.0D0*dxb)
    cb  = 1.0D0/(12.0D0*dxb)

    !! host CIC: cells 0, 1 per dimension (origin: the lower one), fraction fm
    do dd=1, 3
        ur(dd) = xh(dd)/dxb - 0.5D0
        fm(dd) = ur(dd) - dble(floor(ur(dd)))
    end do
    !! cells around the satellite (CIC) and their force stencil
    do dd=1, 3
        lo(dd) = floor(fm(dd) + d(dd)/dxb) - 2
        hi(dd) = floor(fm(dd) + d(dd)/dxb) + 3
    end do
    allocate(ph(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)))
    allocate(fc(1:3, lo(1)+2:hi(1)-2, lo(2)+2:hi(2)-2, lo(3)+2:hi(3)-2))
    do kk=lo(3), hi(3)
        do jj=lo(2), hi(2)
            do ii=lo(1), hi(1)
                w = 0.0D0
                do c1=0, 1
                    do b1=0, 1
                        do a1=0, 1
                            ww = merge(fm(1), 1.0D0 - fm(1), a1 == 1)*merge(fm(2), 1.0D0 - fm(2), b1 == 1) &
                               & *merge(fm(3), 1.0D0 - fm(3), c1 == 1)
                            w = w + ww*lgf((/ii - a1, jj - b1, kk - c1/))
                        end do
                    end do
                end do
                ph(ii,jj,kk) = fac*w
            end do
        end do
    end do
    do kk=lo(3)+2, hi(3)-2
        do jj=lo(2)+2, hi(2)-2
            do ii=lo(1)+2, hi(1)-2
                fc(1,ii,jj,kk) = -(ca*(ph(ii+1,jj,kk) - ph(ii-1,jj,kk)) - cb*(ph(ii+2,jj,kk) - ph(ii-2,jj,kk)))
                fc(2,ii,jj,kk) = -(ca*(ph(ii,jj+1,kk) - ph(ii,jj-1,kk)) - cb*(ph(ii,jj+2,kk) - ph(ii,jj-2,kk)))
                fc(3,ii,jj,kk) = -(ca*(ph(ii,jj,kk+1) - ph(ii,jj,kk-1)) - cb*(ph(ii,jj,kk+2) - ph(ii,jj,kk-2)))
            end do
        end do
    end do

    !! CIC to the satellite
    ur = fm + d/dxb
    k0 = floor(ur)
    fr = ur - dble(k0)
    do c1=0, 1
        do b1=0, 1
            do a1=0, 1
                n  = k0 + (/a1, b1, c1/)
                ww = merge(fr(1), 1.0D0 - fr(1), a1 == 1)*merge(fr(2), 1.0D0 - fr(2), b1 == 1) &
                   & *merge(fr(3), 1.0D0 - fr(3), c1 == 1)
                apm = apm + ww*fc(:,n(1),n(2),n(3))
            end do
        end do
    end do
    deallocate(ph, fc)

contains
    !! Lattice Green function g(n) (table, -1/(4 pi |n|) beyond)
    real(sub2_dp) function lgf(nv)
        integer, dimension(1:3), intent(in) :: nv
        integer, dimension(1:3) :: an
        an = abs(nv)
        if(maxval(an) <= sub2_lgf_n) then
            lgf = sub2_lgf(an(1), an(2), an(3))
        else
            lgf = -1.0D0/(pi4*sqrt(dble(sum(an*an))))
        end if
    end function lgf
end subroutine sub2_pm_mutual
!################################################################
!################################################################
!################################################################
!################################################################
!! Index of sink id0 in sub2_sinkarray (1..nsink), 0 if not found
integer function sub2_sink_index(id0)
    use sub2_commons
    implicit none
    integer, intent(in) :: id0
    integer :: j
    sub2_sink_index = 0
    do j=1, sub2_ramparam%nsink
        if(sub2_sinkarray(j)%sink_id == id0) then
            sub2_sink_index = j
            return
        end if
    end do
end function sub2_sink_index
!################################################################
!################################################################
!################################################################
!################################################################
!! nbody satellites: drop the entries whose sink or host is gone (the sink becomes an
!! ordinary sink again and gets a grid at the next sub2_coarse), then compact the list
subroutine sub2_sat_prune()
    use sub2_commons
    implicit none
    integer :: s
    integer, external :: sub2_sink_index
    do s=1, sub2_nsat
        if(sub2_sink_index(sub2_satid(s)) < 1 .or. sub2_sink_index(sub2_sathost(s)) < 1) then
            if(sub2_ramparam%myid == 1 .and. sub2_satid(s) /= 0) write(*,'(a,i8,a,i8)') ' SUBSUB nbody: satellite', &
                & sub2_satid(s), ' leaves the list, host', sub2_sathost(s)
            sub2_satid(s) = 0
        end if
    end do
    call sub2_sat_compact()
end subroutine sub2_sat_prune
!################################################################
!################################################################
!################################################################
!################################################################
!! nbody satellites: remove the entries with sub2_satid = 0 (order kept)
subroutine sub2_sat_compact()
    use sub2_commons
    implicit none
    integer :: s, k
    k = 0
    do s=1, sub2_nsat
        if(sub2_satid(s) == 0) cycle
        k = k + 1
        if(k == s) cycle
        sub2_satid(k)   = sub2_satid(s)
        sub2_sathost(k) = sub2_sathost(s)
        sub2_satx(:,k)  = sub2_satx(:,s)
        sub2_satv(:,k)  = sub2_satv(:,s)
        sub2_satfb(:,k) = sub2_satfb(:,s)
        sub2_satst(k)   = sub2_satst(s)
        sub2_satdp(:,k) = sub2_satdp(:,s)
        sub2_satin(k)   = sub2_satin(s)
        sub2_satinp(k)  = sub2_satinp(s)
    end do
    sub2_nsat = k
end subroutine sub2_sat_compact
!################################################################
!################################################################
!################################################################
!################################################################
!! nbody satellites: RAMSES changed the velocity of sink index isink by dv when it took
!! the mass the satellite accreted in the host grid (sub2_sink_update, every rank): the
!! SUB2 orbit follows (sub2_satv is written back to vsink at the next sub2_nbody_step)
subroutine sub2_sat_dv(isink, dv)
    use sub2_commons
    implicit none
    integer, intent(in) :: isink
    real(sub2_dp), dimension(1:sub2_ndim), intent(in) :: dv
    integer :: s
    if(sub2_nsat == 0) return
    do s=1, sub2_nsat
        if(sub2_satid(s) /= sub2_sinkarray(isink)%sink_id) cycle
        sub2_satv(1:sub2_ndim,s) = sub2_satv(1:sub2_ndim,s) + dv
        sub2_sinkarray(isink)%sink_vel(1:sub2_ndim) = sub2_satv(1:sub2_ndim,s)
    end do
end subroutine sub2_sat_dv
!################################################################
!################################################################
!################################################################
!################################################################
!! sub2_ptstate <-> sub2_nptv numbers (sub2_merge_check, satellites that change host;
!! fb_mbud is set again at the start of every fine step and travels as 0)
subroutine sub2_pt_pack(p, a)
    use sub2_commons
    implicit none
    type(sub2_ptstate), intent(in) :: p
    real(sub2_dp), dimension(1:sub2_nptv), intent(out) :: a
    integer, parameter :: nb = sub2_nbin
    a(1) = dble(p%sink_ind);  a(2) = p%sink_mass
    a(3:10) = (/p%acc_m, p%acc_mdot, p%acc_rho, p%acc_c2, p%acc_v2, p%acc_r2k, p%acc_dmstep, p%acc_mdotstep/)
    a(11:10+nb) = p%acc_dmbin
    a(11+nb:10+4*nb) = reshape(p%acc_dpbin, (/3*nb/))
    a(11+4*nb) = p%acc_mdotmax;  a(12+4*nb:14+4*nb) = p%acc_p
    a(15+4*nb:18+4*nb) = (/p%fb_ewait, p%fb_esave, p%fb_ejet, p%fb_mjet/)
    a(19+4*nb:18+9*nb) = reshape(p%fb_du, (/5*nb/))
    a(19+9*nb:25+9*nb) = (/p%fb_mprev, p%fb_x, p%fb_e, p%fb_mdp, 0.0D0, p%fb_mdef, p%macc0/)
end subroutine sub2_pt_pack
!################################################################
subroutine sub2_pt_unpack(a, p)
    use sub2_commons
    implicit none
    real(sub2_dp), dimension(1:sub2_nptv), intent(in) :: a
    type(sub2_ptstate), intent(inout) :: p
    integer, parameter :: nb = sub2_nbin
    p%sink_ind = nint(a(1));  p%sink_mass = a(2)
    p%acc_m = a(3);  p%acc_mdot = a(4);  p%acc_rho = a(5);  p%acc_c2 = a(6)
    p%acc_v2 = a(7);  p%acc_r2k = a(8);  p%acc_dmstep = a(9);  p%acc_mdotstep = a(10)
    p%acc_dmbin = a(11:10+nb)
    p%acc_dpbin = reshape(a(11+nb:10+4*nb), (/3, nb/))
    p%acc_mdotmax = a(11+4*nb);  p%acc_p = a(12+4*nb:14+4*nb)
    p%fb_ewait = a(15+4*nb);  p%fb_esave = a(16+4*nb);  p%fb_ejet = a(17+4*nb);  p%fb_mjet = a(18+4*nb)
    p%fb_du = reshape(a(19+4*nb:18+9*nb), (/5, nb/))
    p%fb_mprev = a(19+9*nb);  p%fb_x = a(20+9*nb);  p%fb_e = a(21+9*nb);  p%fb_mdp = a(22+9*nb)
    p%fb_mbud = huge(1.0D0);  p%fb_mdef = a(24+9*nb);  p%macc0 = a(25+9*nb)
end subroutine sub2_pt_unpack
!################################################################
!################################################################
!################################################################
!################################################################
!! nbody satellites: make sub2_satst the same on every rank, from the rank that holds
!! the host grid (collective). sub2_coarse calls it before the grids move between ranks
!! (so the new owner has the state), and sub2_restart_write before writing it.
subroutine sub2_sat_sync()
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none
    integer, parameter :: np = sub2_nptv + 4            !! state (sub2_nptv), satinp, satdp(3)
    integer :: s, i, m0
    logical :: own
    real(sub2_dp), dimension(:), allocatable :: pb
#ifndef WITHOUTMPI
    integer :: info
    real(sub2_dp), dimension(:), allocatable :: pb_all
#endif
    if(sub2_nsat == 0) return
    allocate(pb(1:np*sub2_nsat))
    pb = 0.0D0
    do s=1, sub2_nsat
        own = .false.
        do i=1, sub2_info%indend
            if(sub2_array(i)%sink_id == sub2_sathost(s)) own = .true.
        end do
        m0 = np*(s-1)
        if(own) then
            call sub2_pt_pack(sub2_satst(s), pb(m0+1:m0+sub2_nptv))
            pb(m0+sub2_nptv+1) = merge(1.0D0, 0.0D0, sub2_satinp(s))
            pb(m0+sub2_nptv+2:m0+sub2_nptv+4) = sub2_satdp(:,s)
        end if
        pb(m0+1) = merge(1.0D0, 0.0D0, own)                 !! (sink_ind: owner count here)
    end do
#ifndef WITHOUTMPI
    allocate(pb_all(1:np*sub2_nsat))
    call MPI_ALLREDUCE(pb, pb_all, np*sub2_nsat, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
    pb = pb_all
    deallocate(pb_all)
#endif
    do s=1, sub2_nsat
        m0 = np*(s-1)
        if(pb(m0+1) < 0.5D0) cycle                          !! no rank holds the host grid: keep
        call sub2_pt_unpack(pb(m0+1:m0+sub2_nptv), sub2_satst(s))
        sub2_satinp(s)  = pb(m0+sub2_nptv+1) > 0.5D0
        sub2_satdp(:,s) = pb(m0+sub2_nptv+2:m0+sub2_nptv+4)
        sub2_satst(s)%sink_ind = 0                          !! set again at the next fine step
    end do
    deallocate(pb)
end subroutine sub2_sat_sync
