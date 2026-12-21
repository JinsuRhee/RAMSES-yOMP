!################################################################
!################################################################
!################################################################
!################################################################
!! Sink mergers, sub2_merge = 'inherit' (collective; called by sub2_fine_update after
!! the sink update, before the grids are used in this fine step).
!!   RAMSES moves the sinks at every fine step, so the pairs are checked here and not
!!   only at the coarse step. The sink list is replicated on every rank, so every rank
!!   takes the same decisions without MPI.
!!   A pair (i, j) of sinks not absorbed yet merges when
!!     forced: max_d |x_j - x_i|_d < L (L: box length of a grid): the boxes would
!!             overlap and hold the same gas twice (also an unbound pair), or
!!     bound : |x_j - x_i| <= rmerge dx_min (RAMSES rmerge, dx_min as merge_sink) and,
!!             with vrel_merge, 1/2 mu |v_j - v_i|^2 < G m_i m_j/|x_j - x_i|.
!!   The lighter sink (companion; equal masses: the larger id) is absorbed by the
!!   heavier (main; the root of its group when the main is absorbed later):
!!     - the stored AGN energy of the companion grid (fb_ewait, fb_esave, fb_ejet,
!!       fb_mjet, fb_mdef) is added to the grid of the root (one MPI_ALLREDUCE),
!!     - the companion grid is removed (its gas is in the RAMSES cells since the last
!!       restriction; from this fine step on RAMSES computes those cells),
!!     - (sub2_mrgid, sub2_mrgroot) records it: RAMSES skips its accretion and AGN
!!       feedback (sub2_has_grid), and merge_sink merges the pair at the next coarse
!!       step, the main sink keeping its position (sub2_sink.f90 sub2_merge_root).
subroutine sub2_merge_check()
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none

    integer, parameter :: nv = 6          !! number of grids, fb_ewait, fb_esave, fb_ejet, fb_mjet, fb_mdef
    integer :: n, i, j, k, m, im, ic, nnew, it
    logical :: forced, bound
    logical, dimension(:), allocatable :: gone, isnew
    integer, dimension(:), allocatable :: itgt
    real(sub2_dp) :: lbox, dxmin, rmrg, r, rinf, mi, mj, mu, ekin, egrav, bl
    real(sub2_dp), dimension(1:3) :: d, dv
    real(sub2_dp), dimension(:), allocatable :: buf
#ifndef WITHOUTMPI
    integer :: info
    real(sub2_dp), dimension(:), allocatable :: buf_all
#endif

    n = sub2_ramparam%nsink
    if(sub2_mrg_mode /= sub2_mrg_inherit .or. n < 2) return

    lbox  = sub2_info%boxlen
    dxmin = sub2_ramparam%scale*0.5D0**(sub2_ramparam%lmax - sub2_ramparam%nlevelsheld)/sub2_ramparam%aexp
    rmrg  = sub2_ramparam%rmerge*dxmin
    bl    = sub2_ramparam%boxlen

    allocate(gone(1:n), isnew(1:n), itgt(1:n))
    isnew = .false.
    itgt  = 0
    do j=1, n
        gone(j) = any(sub2_mrgid(1:sub2_nmrg) == sub2_sinkarray(j)%sink_id)
    end do

    !!----- Pairs (the same order on every rank)
    nnew = 0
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
            gone(ic)  = .true.
            isnew(ic) = .true.
            nnew = nnew + 1
            !! the sinks absorbed by the companion now belong to the main sink
            do k=1, sub2_nmrg
                if(sub2_mrgroot(k) == sub2_sinkarray(ic)%sink_id) sub2_mrgroot(k) = sub2_sinkarray(im)%sink_id
            end do
            sub2_nmrg = sub2_nmrg + 1
            sub2_mrgid(sub2_nmrg)   = sub2_sinkarray(ic)%sink_id
            sub2_mrgroot(sub2_nmrg) = sub2_sinkarray(im)%sink_id
            if(sub2_ramparam%myid == 1) then
                write(*,'(a,i8,a,i8,a,1P,3(a,E10.3))') ' SUBSUB merge: sink', sub2_sinkarray(ic)%sink_id, &
                    & ' absorbed by sink', sub2_sinkarray(im)%sink_id, merge(' (forced)', ' (bound) ', forced .and. .not. bound), &
                    & '  r/dx_min =', r/dxmin, '  max|dx_d|/L =', rinf/lbox, '  q =', min(mi, mj)/max(mi, mj, tiny(1.0D0))
            end if
            if(ic == i) exit
        end do
    end do
    if(nnew == 0) then
        deallocate(gone, isnew, itgt)
        return
    end if

    !!----- Root (sink index) of every newly absorbed sink
    do j=1, n
        if(.not. isnew(j)) cycle
        do k=1, sub2_nmrg
            if(sub2_mrgid(k) /= sub2_sinkarray(j)%sink_id) cycle
            do m=1, n
                if(sub2_sinkarray(m)%sink_id == sub2_mrgroot(k)) then
                    itgt(j) = m
                    exit
                end if
            end do
            exit
        end do
    end do

    !!----- Stored AGN energy of the companion grids -> root grids
    allocate(buf(1:nv*n))
    buf = 0.0D0
    do i=1, sub2_info%indend
        j = sub2_array(i)%sink_ind
        if(j < 1 .or. j > n) cycle
        if(.not. isnew(j)) cycle
        it = itgt(j)
        if(it < 1) cycle
        buf(nv*(it-1)+1) = buf(nv*(it-1)+1) + 1.0D0
        buf(nv*(it-1)+2) = buf(nv*(it-1)+2) + sub2_array(i)%fb_ewait
        buf(nv*(it-1)+3) = buf(nv*(it-1)+3) + sub2_array(i)%fb_esave
        buf(nv*(it-1)+4) = buf(nv*(it-1)+4) + sub2_array(i)%fb_ejet
        buf(nv*(it-1)+5) = buf(nv*(it-1)+5) + sub2_array(i)%fb_mjet
        buf(nv*(it-1)+6) = buf(nv*(it-1)+6) + sub2_array(i)%fb_mdef
        if(sub2_array(i)%acc_dmstep /= 0.0D0) then
            write(*,'(a,i8,a,1P,E10.3)') ' SUBSUB merge: absorbed sink', sub2_sinkarray(j)%sink_id, &
                & ' drops the accreted mass not taken by RAMSES', sub2_array(i)%acc_dmstep
        end if
    end do
#ifndef WITHOUTMPI
    allocate(buf_all(1:nv*n))
    call MPI_ALLREDUCE(buf, buf_all, nv*n, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
    buf = buf_all
    deallocate(buf_all)
#endif
    do i=1, sub2_info%indend
        j = sub2_array(i)%sink_ind
        if(j < 1 .or. j > n) cycle
        if(buf(nv*(j-1)+1) <= 0.5D0) cycle
        sub2_array(i)%fb_ewait = sub2_array(i)%fb_ewait + buf(nv*(j-1)+2)
        sub2_array(i)%fb_esave = sub2_array(i)%fb_esave + buf(nv*(j-1)+3)
        sub2_array(i)%fb_ejet  = sub2_array(i)%fb_ejet  + buf(nv*(j-1)+4)
        sub2_array(i)%fb_mjet  = sub2_array(i)%fb_mjet  + buf(nv*(j-1)+5)
        sub2_array(i)%fb_mdef  = sub2_array(i)%fb_mdef  + buf(nv*(j-1)+6)
        write(*,'(a,i8,a,i3,a,1P,5E11.3)') ' SUBSUB merge: sink', sub2_sinkarray(j)%sink_id, ' takes from', &
            & nint(buf(nv*(j-1)+1)), ' grid(s) fb_ewait, fb_esave, fb_ejet, fb_mjet, fb_mdef =', buf(nv*(j-1)+2:nv*j)
    end do
    deallocate(buf)

    !!----- Remove the companion grids of this rank (as sub2_coarse: the last entry fills
    !!   the hole) and their owner in the task controller
    i = 1
    do while(i <= sub2_info%indend)
        j = sub2_array(i)%sink_ind
        if(j >= 1 .and. j <= n) then
            if(isnew(j)) then
                call sub2_deallocate_array(i)
                if(i < sub2_info%indend) call sub2_move_array(sub2_info%indend, i)
                sub2_info%indend = sub2_info%indend - 1
                cycle
            end if
        end if
        i = i + 1
    end do
    !! (task index = sink index within the coarse step; owner 0: no grid. sub2_get_bccells
    !!  sends it no cells; at the next sub2_coarse the sink is gone, or gets a new grid)
    do k=1, min(sub2_ntask, n)
        if(isnew(k) .and. sub2_task_id(k) == sub2_sinkarray(k)%sink_id) sub2_task_rank(k) = 0
    end do

    deallocate(gone, isnew, itgt)

end subroutine sub2_merge_check
