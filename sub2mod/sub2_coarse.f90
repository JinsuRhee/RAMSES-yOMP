subroutine sub2_coarse()
    use sub2_commons
    implicit none

    !! Local variables
    integer :: i, j, k, ind, nsink, irank
    integer, dimension(:), allocatable :: hash_head, hash_next
    integer, dimension(:), allocatable :: imatch    !! (1:indend) index in sub2_sinkarray, -1 : remove
    integer, dimension(:), allocatable :: owner     !! (1:nsink)  owner rank of each sink, 0 : new sink
    logical, dimension(:), allocatable :: issat     !! (1:nsink)  no grid: nbody satellite or role none
    integer, external :: sub2_sink_role

    !!----- Run log: summary of the fine steps since the last coarse step (collective;
    !!   sub2_nfine is the same on every rank)
    if(sub2_lgcoarse(sub2_lg_nfine) > 0.0D0) then
        call sub2_log_write('coarse', sub2_lgcoarse, sub2_dtlast)
        call sub2_lg_reset(sub2_lgcoarse)
    end if

    if(sub2_debug) then
        write(*,'(a,i6,a,i6)') ' SUBSUB sub2_coarse: myid =', sub2_ramparam%myid, '   grids =', sub2_info%indend
    end if

    !!----- New jsink window: the angular momentum of the accreted gas of the last coarse
    !!   step was put into jsink by create_sink (sub2_set_jsink, before this call)
    do i=1, sub2_info%indend
        sub2_array(i)%acc_jg = 0.0D0
    end do
    do i=1, sub2_nsat
        sub2_satst(i)%acc_jg = 0.0D0
    end do

    !!----- Synchronize sink array
    call sub2_updatesink()

    !!----- Cosmological runs: box B of fixed physical size (sub2_box_remap), then the SUB2
    !!   level (deepest RAMSES level) and its cell L (sub2_level_update).
    !!   aexp comes from sub2_fine_update at every SUB2 fine step; while the grids wait
    !!   (sub2_hlev < 0 since the last coarse step) no SUB2 fine step runs, so it is
    !!   refreshed here: B keeps shrinking in code units and a wait for B < 2 L can end
    if(sub2_hlev < 0) call sub2_updateaexp()
    call sub2_box_remap()
    call sub2_level_update()

    !!----- Sink mergers of the last coarse step: done by RAMSES merge_sink (create_sink,
    !!   before this call); a sink still in the list gets a grid again below and is
    !!   checked again at the next fine step (sub2_merge_check)
    sub2_nmrg = 0
    !! nbody satellites whose sink or host is gone leave the list (they get a grid below)
    call sub2_sat_prune()
    !! their state on every rank (collective; the owner of a host grid only changes at a
    !! restart with another ncpu or when the host is absorbed, see sub2_sat_transfer)
    call sub2_sat_sync()

    !!----- Match the updated sink list with
    !!   imatch(i) : sub2_array(i) on this rank       -> index in sub2_sinkarray, -1 : sink gone, remove
    !!   owner(j)  : task controller (all ranks)      -> owner rank of sink j,     0 : new sink
    nsink = sub2_ramparam%nsink
    allocate(imatch(1:max(sub2_info%indend,1)))
    allocate(owner(1:max(nsink,1)))
    imatch = -1
    owner  = 0

    if(nsink > 0) then
        !! Hash table of the updated sink list (key: mod(|id|, nsink)+1)
        allocate(hash_head(1:nsink), hash_next(1:nsink))
        hash_head = -1
        do j=nsink, 1, -1
            ind = mod(abs(sub2_sinkarray(j)%sink_id), nsink) + 1
            hash_next(j)   = hash_head(ind)
            hash_head(ind) = j
        end do

        !! sub2_array entries of this rank
        do i=1, sub2_info%indend
            imatch(i) = find_sink(sub2_array(i)%sink_id)
        end do

        !! Surviving sinks keep their owner
        do k=1, sub2_ntask
            j = find_sink(sub2_task_id(k))
            if(j > 0) owner(j) = sub2_task_rank(k)
        end do

        deallocate(hash_head, hash_next)
    end if

    !!----- delete sub2_array
    !!   Remove entries whose sink is gone (imatch < 0).
    !!   The hole is filled with the last entry (move_alloc: no data copy),
    !!   so the order is not kept (entries are matched by sink_id anyway).
    !!   imatch is moved together, so imatch(1:indend) stays valid afterwards.
    i = 1
    do while(i <= sub2_info%indend)
        if(imatch(i) > 0) then
            i = i + 1
            cycle
        end if

        call sub2_deallocate_array(i)
        if(i < sub2_info%indend) then
            call sub2_move_array(sub2_info%indend, i)
            imatch(i) = imatch(sub2_info%indend)
        end if
        sub2_info%indend = sub2_info%indend - 1
        !! i is not advanced: the entry moved into i is checked next
    end do

    !! Surviving entries: sink index in the updated sink list
    do i=1, sub2_info%indend
        sub2_array(i)%sink_ind = imatch(i)
    end do

    !!----- create sub2_array for new sinks (load balanced)
    !!   Load of each rank = number of surviving sinks it owns.
    !!   New sinks are given, in sink index order, to the least loaded rank
    !!   (lowest rank on ties). Every rank runs the same loop on the same
    !!   data, so every rank reaches the same assignment without MPI.
    sub2_task_load = 0
    do j=1, nsink
        if(owner(j) > 0) sub2_task_load(owner(j)) = sub2_task_load(owner(j)) + 1
    end do

    !! No grid (owner stays 0): nbody satellites, and sinks SUB2 does not take
    !! (sub2_sink_role = none, e.g. SMBH sinks with sub2_smbh = .false.)
    allocate(issat(1:max(nsink,1)))
    issat = .false.
    do j=1, nsink
        issat(j) = any(sub2_satid(1:sub2_nsat) == sub2_sinkarray(j)%sink_id) .or. &
            & sub2_sink_role(j) == sub2_role_none
    end do

    !! Host cell values of the new sinks (collective, all ranks)
    call sub2_get_hostcell(owner(1:nsink) == 0 .and. .not. issat(1:nsink), nsink)

    do j=1, nsink
        if(owner(j) > 0 .or. issat(j)) cycle
        irank = minloc(sub2_task_load, dim=1)
        owner(j) = irank
        sub2_task_load(irank) = sub2_task_load(irank) + 1
        if(irank == sub2_ramparam%myid) call sub2_create(j)
    end do

    !!----- Update the task controller with the current sink list
    sub2_ntask = nsink
    do j=1, nsink
        sub2_task_id(j)   = sub2_sinkarray(j)%sink_id
        sub2_task_rank(j) = owner(j)
    end do

    !!----- Dynamical friction: particle profiles around the hosts (sub2_df; collective)
    if(sub2_df_mode /= 0) call sub2_df_measure()

    !!----- Accretion: hand-over list for the new sink order and grids
    if(sub2_acc_mode /= sub2_acc_none) call sub2_acc_handover()

    !!----- Time step limit for the next RAMSES fine step (new grids; collective)
    if(sub2_nsub_cap > 0) call sub2_dtcap_update()

    !!----- Snapshot of the grids every sub2_foutput coarse steps (collective)
    if(sub2_foutput > 0) then
        call sub2_updatetime()
        if(mod(sub2_ramparam%nstep_coarse, sub2_foutput) == 0) call sub2_snapshot()
    end if

    !!----- Consistency check: this rank must hold exactly the sinks it owns
    if(sub2_debug) then
        if(sub2_info%indend /= sub2_task_load(sub2_ramparam%myid)) then
            call sub2_log('sub2_array does not match the task controller', 'sub2_coarse')
            call sub2_cleanstop()
        end if
    end if

contains
    !! Index of sink id0 in sub2_sinkarray, -1 if not found
    integer function find_sink(id0)
        integer, intent(in) :: id0
        find_sink = hash_head(mod(abs(id0), nsink) + 1)
        do while(find_sink > 0)
            if(sub2_sinkarray(find_sink)%sink_id == id0) return
            find_sink = hash_next(find_sink)
        end do
        find_sink = -1
    end function find_sink
end subroutine sub2_coarse
!################################################################
!################################################################
!################################################################
!################################################################
subroutine sub2_create(sinkind)
    use sub2_commons
    implicit none
    integer::sinkind

    sub2_info%indend = sub2_info%indend + 1

    if(sub2_info%indend .gt. sub2_ramparam%nsinkmax) then
        write(*,*) '!!----- SUBSUB sub2_create: sink array is full'
        write(*,*) '   myid = ', sub2_ramparam%myid
        write(*,*) '   indend = ', sub2_info%indend
        write(*,*) '   nsinkmax = ', sub2_ramparam%nsinkmax
        write(*,*) '!!-----'
        call sub2_cleanstop()
    end if

    !!----- deallocate and allocate sub2_array(sinkind)
    call sub2_deallocate_array(sub2_info%indend)
    call sub2_allocate_array(sub2_info%indend)

    sub2_array(sub2_info%indend)%sink_ind = sinkind
    sub2_array(sub2_info%indend)%sink_id = sub2_sinkarray(sinkind)%sink_id
    sub2_array(sub2_info%indend)%sink_mass = sub2_sinkarray(sinkind)%sink_mass

    !!----- Initial gas distribution from the host cell
    !!   (sub2_sinkarray(sinkind)%cell_u, set by sub2_get_hostcell in sub2_coarse)
    call sub2_set_ic(sub2_info%indend, sinkind)

end subroutine sub2_create
