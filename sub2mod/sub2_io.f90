!! Restore SUB2 state from the restart output nrestart.
!!   Called by sub2_init (all ranks) when nrestart > 0, after the main and
!!   task controller arrays are allocated. COLLECTIVE.
!!
!!   Rank 1 reads everything and distributes:
!!     1. task file (sub2_task_<nchar>.out) -> broadcast of the task controller
!!     2. owner of each grid
!!          same ncpu as the run that wrote it : same owner rank
!!          different ncpu                     : reassigned with the rule of
!!                                               sub2_coarse (least loaded rank,
!!                                               in task order)
!!     3. every per-rank file of the old run (sub2_<nchar>.out<rank>), one grid
!!        at a time: kept by rank 1 or sent (MPI_Send) to its owner, which
!!        receives exactly task_load(myid) grids. Only one grid is in memory.
!!   Files: <sub2_restart_dir>output_<nchar>/[group_<g>/]   (RAMSES layout,
!!          group g = (rank-1)/IOGROUPSIZEREP + 1 when IOGROUPSIZEREP > 0)
!!   sink_ind is set by the next sub2_coarse (first call of the restarted
!!   run, before any sub2_fine), which also matches the grids to the sinks.
!!   Output without SUB2 files (written by a run without SUB2: no task file): the run
!!   starts with no grid (message); the first sub2_coarse creates the grids of the
!!   sinks there are, from the RAMSES cells, as for new sinks (accretion and feedback
!!   state from zero).
subroutine sub2_restart_read()
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none

    !! Local variables
    character(len=5)   :: nchar, crank, cgroup
    character(len=256) :: filedir, filename
    integer :: myid, ncpu, ilun, ierr, irank, j, k, nbuf, nmine, ngot
    integer :: ncpu_old, ntask, ngrid_old, igrid, iowner
    integer :: ncpu_f, myid_f, nn_f, ndim_f, nhydro_f, ntot_f
    integer :: ilua, ngrid_a, nghost_a, id_a, nmain, nhyd_a, nacc_a
    real(sub2_dp) :: boxlen_f, dx_f, dtlast_a
    character(len=256) :: fileaux
    logical :: aux
    real(sub2_dp), dimension(:), allocatable :: buf
    integer, external :: sub2_array_buflen
    integer, dimension(1:2) :: ibuf2
    real(sub2_dp), dimension(:,:), allocatable :: sbuf
    logical, dimension(:), allocatable :: lbuf
#ifndef WITHOUTMPI
    integer :: info
    integer, dimension(MPI_STATUS_SIZE) :: istatus
    integer, dimension(1:2) :: ibuf
#endif

    myid = sub2_ramparam%myid
    ncpu = sub2_ramparam%ncpu
    write(nchar, '(I5.5)') sub2_ramparam%nrestart
    filedir = TRIM(sub2_restart_dir)//'output_'//nchar//'/'

    !!----- 1. Task controller: rank 1 reads, broadcast
    ncpu_old = 0
    ntask    = 0
    if(myid == 1) then
        filename = TRIM(filedir)//'sub2_task_'//nchar//'.out'
        open(newunit=ilun, file=TRIM(filename), form='unformatted', status='old', action='read', iostat=ierr)
        if(ierr /= 0) then
            ncpu_old = -1                                !! no SUB2 files: start without grids
        else
            read(ilun) ncpu_old
            read(ilun) ntask
            if(ntask > sub2_ramparam%nsinkmax) then
                call sub2_log('ntask in the restart file > nsinkmax', 'sub2_restart_read')
                call sub2_cleanstop()
            end if
            read(ilun) sub2_task_id(1:ntask)
            read(ilun) sub2_task_rank(1:ntask)
            close(ilun)                                      !! task_load is recomputed below
        end if
    end if

#ifndef WITHOUTMPI
    ibuf = (/ncpu_old, ntask/)
    call MPI_BCAST(ibuf, 2, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
    ncpu_old = ibuf(1)
    ntask    = ibuf(2)
    if(ntask > 0) then
        call MPI_BCAST(sub2_task_id,   ntask, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
        call MPI_BCAST(sub2_task_rank, ntask, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
    end if
#endif

    !!----- No SUB2 files in this output (run without SUB2): no grid
    if(ncpu_old < 0) then
        sub2_ntask = 0
        sub2_task_load = 0
        sub2_info%indend = 0
        sub2_dtlast = 0.0D0
        sub2_npend = 0
        if(myid == 1) write(*,'(a,a,a)') ' SUBSUB restart: no SUB2 files in ', TRIM(filedir), &
            & ' (output of a run without SUB2): start without grids, the sinks get new grids'
        return
    end if

    !!----- 2. Owner of each grid (same on every rank)
    sub2_ntask = ntask
    sub2_task_load = 0
    if(ncpu_old == ncpu) then
        do j=1, ntask
            !! owner 0: a sink absorbed before the output (sub2_merge_check) or an nbody
            !! satellite, no grid
            if(sub2_task_rank(j) < 1) cycle
            sub2_task_load(sub2_task_rank(j)) = sub2_task_load(sub2_task_rank(j)) + 1
        end do
    else
        do j=1, ntask
            if(sub2_task_rank(j) < 1) cycle
            irank = minloc(sub2_task_load, dim=1)
            sub2_task_rank(j) = irank
            sub2_task_load(irank) = sub2_task_load(irank) + 1
        end do
    end if
    nmine = sub2_task_load(myid)

    !!----- 3. Grids: rank 1 reads every old file and sends each grid to its owner
    nbuf = sub2_array_buflen()
    nmain = 3 + sub2_info%ntot*(sub2_nhydro + 1)        !! part from sub2_read_array
    allocate(buf(1:nbuf))
    sub2_info%indend = 0
    sub2_dtlast = 0.0D0

    if(myid == 1) then
        ngot = 0
        do irank=1, ncpu_old
            write(crank, '(I5.5)') irank
            if(sub2_ramparam%iogroupsizerep > 0) then
                write(cgroup, '(I5.5)') (irank-1)/sub2_ramparam%iogroupsizerep + 1
                filename = TRIM(filedir)//'group_'//cgroup//'/sub2_'//nchar//'.out'//crank
                fileaux  = TRIM(filedir)//'group_'//cgroup//'/sub2_aux_'//nchar//'.out'//crank
            else
                filename = TRIM(filedir)//'sub2_'//nchar//'.out'//crank
                fileaux  = TRIM(filedir)//'sub2_aux_'//nchar//'.out'//crank
            end if
            open(newunit=ilun, file=TRIM(filename), form='unformatted', status='old', action='read', iostat=ierr)
            if(ierr /= 0) then
                call sub2_log('Cannot open '//TRIM(filename), 'sub2_restart_read')
                call sub2_cleanstop()
            end if

            !! Header: the grid layout must be the one of this run
            read(ilun) ncpu_f, myid_f
            read(ilun) nn_f, ndim_f, nhydro_f, ntot_f
            read(ilun) boxlen_f, dx_f
            read(ilun) ngrid_old
            if(nn_f /= sub2_nn .or. ndim_f /= sub2_ndim .or. nhydro_f /= sub2_nhydro .or. &
             & ntot_f /= sub2_info%ntot) then
                call sub2_log('sub2_nn / sub2_ndim differ from the restart file '//TRIM(filename), 'sub2_restart_read')
                call sub2_cleanstop()
            end if
            if(abs(boxlen_f - sub2_info%boxlen) > 1.0D-10*sub2_info%boxlen) then
                call sub2_log('grid box length differs from the restart file (lmax / boxlen changed?)', &
                    & 'sub2_restart_read')
                call sub2_cleanstop()
            end if

            !! Auxiliary file (frame, time extrapolation of E): optional; outputs
            !! without it restart with the frame and E history unknown
            open(newunit=ilua, file=TRIM(fileaux), form='unformatted', status='old', action='read', iostat=ierr)
            aux = (ierr == 0)
            if(aux) then
                !! header: ngrid, nghost, dtlast, nhydro of the ghost state, size of
                !! the accretion state (older files: without nacc and its records, or
                !! also without nhydro and the ghost state records)
                read(ilua, iostat=ierr) ngrid_a, nghost_a, dtlast_a, nhyd_a, nacc_a
                if(ierr /= 0) then
                    backspace(ilua)
                    nacc_a = 0
                    read(ilua, iostat=ierr) ngrid_a, nghost_a, dtlast_a, nhyd_a
                    if(ierr /= 0) then
                        backspace(ilua)
                        read(ilua) ngrid_a, nghost_a, dtlast_a
                        nhyd_a = 0
                    end if
                end if
                aux = (ngrid_a == ngrid_old .and. nghost_a == sub2_nghost)
                if(nhyd_a /= 0 .and. nhyd_a /= sub2_nhydro) aux = .false.
                if(nacc_a > sub2_naccv) aux = .false.       !! older files: fewer values, the rest 0
                if(aux) sub2_dtlast = dtlast_a
                if(.not. aux) close(ilua)
            end if

            do igrid=1, ngrid_old
                call sub2_read_array(ilun, buf, nmain)
                buf(nmain+1:nbuf) = 0.0D0
                if(aux) then
                    read(ilua) id_a
                    read(ilua) buf(nmain+1:nmain+5)
                    read(ilua) buf(nmain+6:nmain+5+sub2_nghost)
                    if(nhyd_a > 0) then
                        read(ilua) buf(nmain+6+sub2_nghost)
                        read(ilua) buf(nmain+7+sub2_nghost:nbuf-sub2_naccv)
                    end if
                    if(nacc_a > 0) read(ilua) buf(nbuf-sub2_naccv+1:nbuf-sub2_naccv+nacc_a)
                    if(id_a /= nint(buf(1))) then
                        call sub2_log('auxiliary restart file does not match the grid file '//TRIM(fileaux), &
                            & 'sub2_restart_read')
                        call sub2_cleanstop()
                    end if
                end if

                !! Owner from the task controller
                k = 0
                do j=1, ntask
                    if(sub2_task_id(j) == nint(buf(1))) then
                        k = j
                        exit
                    end if
                end do
                if(k == 0) then
                    call sub2_log('grid of a sink not in the task file', 'sub2_restart_read')
                    call sub2_cleanstop()
                end if
                iowner = sub2_task_rank(k)

                if(iowner == 1) then
                    call store_grid()
#ifndef WITHOUTMPI
                else
                    call MPI_SEND(buf, nbuf, MPI_DOUBLE_PRECISION, iowner-1, 100, MPI_COMM_WORLD, info)
#endif
                end if
                ngot = ngot + 1
            end do
            close(ilun)
            if(aux) close(ilua)
        end do

        !! owner 0 (absorbed sink, nbody satellite): no grid in the files
        if(ngot /= count(sub2_task_rank(1:ntask) > 0)) then
            call sub2_log('number of grids in the files /= ntask with an owner', 'sub2_restart_read')
            call sub2_cleanstop()
        end if
#ifndef WITHOUTMPI
    else
        do igrid=1, nmine
            call MPI_RECV(buf, nbuf, MPI_DOUBLE_PRECISION, 0, 100, MPI_COMM_WORLD, istatus, info)
            call store_grid()
        end do
#endif
    end if

    deallocate(buf)
#ifndef WITHOUTMPI
    call MPI_BCAST(sub2_dtlast, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, info)
#endif

    !!----- Pending transfers of sub2_sync_cells (optional file, rank 1 reads, broadcast)
    ibuf2 = 0
    if(myid == 1) then
        filename = TRIM(filedir)//'sub2_pend_'//nchar//'.out'
        open(newunit=ilun, file=TRIM(filename), form='unformatted', status='old', action='read', iostat=ierr)
        if(ierr == 0) then
            read(ilun) ibuf2(1), ibuf2(2)                  !! npend, nvar
            if(allocated(sub2_pendi)) deallocate(sub2_pendi, sub2_pendu)
            allocate(sub2_pendi(1:4, max(ibuf2(1),1)), sub2_pendu(1:max(ibuf2(2),1), max(ibuf2(1),1)))
            if(ibuf2(1) > 0) read(ilun) sub2_pendi(1:4, 1:ibuf2(1)), sub2_pendu(1:ibuf2(2), 1:ibuf2(1))
            close(ilun)
        end if
    end if
#ifndef WITHOUTMPI
    call MPI_BCAST(ibuf2, 2, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
    if(myid /= 1 .and. ibuf2(1) > 0) then
        if(allocated(sub2_pendi)) deallocate(sub2_pendi, sub2_pendu)
        allocate(sub2_pendi(1:4, ibuf2(1)), sub2_pendu(1:ibuf2(2), ibuf2(1)))
    end if
    if(ibuf2(1) > 0) then
        call MPI_BCAST(sub2_pendi, 4*ibuf2(1), MPI_INTEGER, 0, MPI_COMM_WORLD, info)
        call MPI_BCAST(sub2_pendu, ibuf2(2)*ibuf2(1), MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, info)
    end if
#endif
    sub2_npend = ibuf2(1)

    !!----- nbody satellites (optional file sub2_sat_<nchar>.out; rank 1 reads, broadcast)
    sub2_nsat = 0
    if(sub2_mrg_mode == sub2_mrg_nbody) then
        ibuf2 = 0
        if(myid == 1) then
            filename = TRIM(filedir)//'sub2_sat_'//nchar//'.out'
            open(newunit=ilun, file=TRIM(filename), form='unformatted', status='old', action='read', iostat=ierr)
            if(ierr == 0) then
                read(ilun) ibuf2(1), ibuf2(2)
                if(ibuf2(1) > sub2_ramparam%nsinkmax .or. (ibuf2(1) > 0 .and. ibuf2(2) /= 98)) then
                    call sub2_log('bad satellite restart file', 'sub2_restart_read')
                    call sub2_cleanstop()
                end if
                if(ibuf2(1) > 0) then
                    allocate(sbuf(1:97, 1:ibuf2(1)), lbuf(1:2*ibuf2(1)))
                    read(ilun) sub2_satid(1:ibuf2(1)), sub2_sathost(1:ibuf2(1))
                    read(ilun) sub2_satx(:,1:ibuf2(1)), sub2_satv(:,1:ibuf2(1)), sub2_satfb(:,1:ibuf2(1))
                    read(ilun) lbuf
                    read(ilun) sub2_satdp(:,1:ibuf2(1))
                    read(ilun) sbuf
                    sub2_satin(1:ibuf2(1))  = lbuf(1:ibuf2(1))
                    sub2_satinp(1:ibuf2(1)) = lbuf(ibuf2(1)+1:2*ibuf2(1))
                    deallocate(lbuf)
                end if
                close(ilun)
            end if
        end if
#ifndef WITHOUTMPI
        call MPI_BCAST(ibuf2, 2, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
#endif
        sub2_nsat = ibuf2(1)
        if(sub2_nsat > 0) then
            if(.not. allocated(sbuf)) allocate(sbuf(1:97, 1:sub2_nsat))
#ifndef WITHOUTMPI
            call MPI_BCAST(sub2_satid, sub2_nsat, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
            call MPI_BCAST(sub2_sathost, sub2_nsat, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
            call MPI_BCAST(sub2_satx, 3*sub2_nsat, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, info)
            call MPI_BCAST(sub2_satv, 3*sub2_nsat, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, info)
            call MPI_BCAST(sub2_satfb, 5*sub2_nsat, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, info)
            call MPI_BCAST(sub2_satin, sub2_nsat, MPI_LOGICAL, 0, MPI_COMM_WORLD, info)
            call MPI_BCAST(sub2_satinp, sub2_nsat, MPI_LOGICAL, 0, MPI_COMM_WORLD, info)
            call MPI_BCAST(sub2_satdp, 3*sub2_nsat, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, info)
            call MPI_BCAST(sbuf, 97*sub2_nsat, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, info)
#endif
            do j=1, sub2_nsat
                call sub2_pt_unpack(sbuf(:,j), sub2_satst(j))
                sub2_satst(j)%sink_ind = 0
            end do
            deallocate(sbuf)
            if(myid == 1) write(*,'(a,i5,a)') ' SUBSUB restart:', sub2_nsat, ' nbody satellite(s)'
        end if
    end if

    !!----- Check: this rank holds exactly the grids it owns
    if(sub2_info%indend /= nmine) then
        call sub2_log('restored grids do not match the task controller', 'sub2_restart_read')
        call sub2_cleanstop()
    end if

    !!----- Hand-over list now (collective): RAMSES calls AGN_feedback at the first coarse
    !!       step before sub2_coarse, and skips the sinks with a grid only if the list
    !!       knows them (sub2_has_grid); without it RAMSES fed back once more for them
    if(sub2_acc_mode /= sub2_acc_none) call sub2_acc_handover()

    if(myid == 1) then
        write(*,'(a,a,a,i6,a,i5,a,i5)') ' SUBSUB restart: ', TRIM(filedir), '   ngrid =', ntask, &
            & '   ncpu ', ncpu_old, ' ->', ncpu
    end if

contains
    !! New local entry from buf
    subroutine store_grid()
        sub2_info%indend = sub2_info%indend + 1
        if(sub2_info%indend > sub2_ramparam%nsinkmax) then
            call sub2_log('sub2_array is full', 'sub2_restart_read')
            call sub2_cleanstop()
        end if
        call sub2_deallocate_array(sub2_info%indend)
        call sub2_allocate_array(sub2_info%indend)
        call sub2_unpack_array(sub2_info%indend, buf, nbuf)
    end subroutine store_grid
end subroutine sub2_restart_read
!################################################################
!################################################################
!################################################################
!################################################################
!! Save SUB2 state for restart.
!!   Called by RAMSES dump_all (next to the other backups), i.e. before
!!   create_sink of the coarse step, so sub2_array, the task controller and
!!   the RAMSES sink output all describe the same sink list.
!!
!!   filedir : output directory, created by the caller (e.g. 'output_00001/')
!!   nchar   : output number as 5 characters (e.g. '00001')
!!
!!   Files
!!     <filedir>sub2_<nchar>.out<myid>  : every rank, its own sub2_array
!!                                        (no gather: grids are large)
!!     <filedir>sub2_task_<nchar>.out   : rank 1 only, task controller
!!                                        (replicated -> written once)
!!     <filedir>sub2_aux_<nchar>.out<myid> : every rank: sub2_dtlast, and per grid
!!                                        the frame velocity, the E and live
!!                                        ghost state of the previous fine step
!!                                        and the accretion state (sub2_write_aux)
!!
!!   Format: unformatted sequential (same as RAMSES outputs). Grid records
!!   are written by sub2_write_array (sub2_grid.f90).
subroutine sub2_restart_write(filedir, nchar)
    use sub2_commons
    implicit none

    character(len=*), intent(in) :: filedir, nchar

    !! Local variables
    character(len=5)   :: crank
    character(len=256) :: filename
    integer :: ilun, ierr, i
    real(sub2_dp), dimension(:,:), allocatable :: sbuf

    if(.not. sub2_on) return

    !!----- Task controller (rank 1 only)
    if(sub2_ramparam%myid == 1) then
        filename = TRIM(filedir)//'sub2_task_'//TRIM(nchar)//'.out'
        open(newunit=ilun, file=TRIM(filename), form='unformatted', &
             status='replace', action='write', iostat=ierr)
        if(ierr /= 0) then
            call sub2_log('Cannot open '//TRIM(filename), 'sub2_restart_write')
            call sub2_cleanstop()
        end if

        write(ilun) sub2_ramparam%ncpu
        write(ilun) sub2_ntask
        write(ilun) sub2_task_id(1:sub2_ntask)
        write(ilun) sub2_task_rank(1:sub2_ntask)
        write(ilun) sub2_task_load(1:sub2_ramparam%ncpu)
        close(ilun)

        !! Pending transfers of sub2_sync_cells (the same list on every rank)
        filename = TRIM(filedir)//'sub2_pend_'//TRIM(nchar)//'.out'
        open(newunit=ilun, file=TRIM(filename), form='unformatted', &
             status='replace', action='write', iostat=ierr)
        if(ierr /= 0) then
            call sub2_log('Cannot open '//TRIM(filename), 'sub2_restart_write')
            call sub2_cleanstop()
        end if
        if(sub2_npend > 0) then
            write(ilun) sub2_npend, size(sub2_pendu, 1)
            write(ilun) sub2_pendi(1:4, 1:sub2_npend), sub2_pendu(:, 1:sub2_npend)
        else
            write(ilun) 0, 0
        end if
        close(ilun)
    end if

    !!----- nbody satellites (collective sync, then rank 1 writes the replicated list)
    if(sub2_mrg_mode == sub2_mrg_nbody) then
        call sub2_sat_sync()
        if(sub2_ramparam%myid == 1) then
            filename = TRIM(filedir)//'sub2_sat_'//TRIM(nchar)//'.out'
            open(newunit=ilun, file=TRIM(filename), form='unformatted', &
                 status='replace', action='write', iostat=ierr)
            if(ierr /= 0) then
                call sub2_log('Cannot open '//TRIM(filename), 'sub2_restart_write')
                call sub2_cleanstop()
            end if
            write(ilun) sub2_nsat, 98       !! 98: format with satinp, satdp (state of 97 numbers)
            if(sub2_nsat > 0) then
                allocate(sbuf(1:97, 1:sub2_nsat))
                do i=1, sub2_nsat
                    call sub2_pt_pack(sub2_satst(i), sbuf(:,i))
                end do
                write(ilun) sub2_satid(1:sub2_nsat), sub2_sathost(1:sub2_nsat)
                write(ilun) sub2_satx(:,1:sub2_nsat), sub2_satv(:,1:sub2_nsat), sub2_satfb(:,1:sub2_nsat)
                write(ilun) sub2_satin(1:sub2_nsat), sub2_satinp(1:sub2_nsat)
                write(ilun) sub2_satdp(:,1:sub2_nsat)
                write(ilun) sbuf
                deallocate(sbuf)
            end if
            close(ilun)
        end if
    end if

    !!----- sub2_array of this rank
    write(crank, '(I5.5)') sub2_ramparam%myid
    filename = TRIM(filedir)//'sub2_'//TRIM(nchar)//'.out'//crank
    open(newunit=ilun, file=TRIM(filename), form='unformatted', &
         status='replace', action='write', iostat=ierr)
    if(ierr /= 0) then
        call sub2_log('Cannot open '//TRIM(filename), 'sub2_restart_write')
        call sub2_cleanstop()
    end if

    !! Header: checked against the namelist at restart
    write(ilun) sub2_ramparam%ncpu, sub2_ramparam%myid
    write(ilun) sub2_nn, sub2_ndim, sub2_nhydro, sub2_info%ntot
    write(ilun) sub2_info%boxlen, sub2_info%dx
    write(ilun) sub2_info%indend

    !! Grids
    do i=1, sub2_info%indend
        call sub2_write_array(ilun, i)
    end do
    close(ilun)

    !!----- Auxiliary file: frame velocity and E of the previous fine step (not
    !!       read by the output readers; optional at restart)
    filename = TRIM(filedir)//'sub2_aux_'//TRIM(nchar)//'.out'//crank
    open(newunit=ilun, file=TRIM(filename), form='unformatted', &
         status='replace', action='write', iostat=ierr)
    if(ierr /= 0) then
        call sub2_log('Cannot open '//TRIM(filename), 'sub2_restart_write')
        call sub2_cleanstop()
    end if
    write(ilun) sub2_info%indend, sub2_nghost, sub2_dtlast, sub2_nhydro, sub2_naccv
    do i=1, sub2_info%indend
        call sub2_write_aux(ilun, i)
    end do
    close(ilun)

end subroutine sub2_restart_write
!################################################################
!################################################################
!################################################################
!################################################################
!! Snapshot of the grids of this rank (sub2_coarse, every sub2_foutput coarse steps;
!! COLLECTIVE: every rank writes its file, rank 1 the index). Lighter than the
!! restart output (no ghosts, no time-extrapolation state), and not a restart point.
!!   sub2_snap/snap_<nstep_coarse, 7 digits>.out<rank, 5 digits>, stream (no records):
!!     int32  version (1), ngrid, N, ndim, nstep_coarse, rank
!!     real64 t, aexp, L (box), dx                         (code units, RAMSES clock)
!!     per grid:
!!       int32  sink id
!!       real64 x_sink(3), v_sink(3), M_sink, v_frame(3), acc_m, acc_mdotstep, fb_x,
!!              fb_e, fb_ewait, fb_esave, fb_ejet, fb_mjet, cool_e        (19 values)
!!       real32 rho, vx, vy, vz (lab frame), P, phi: N^ndim values each, x fastest
!!   sub2_snap/index.txt (rank 1, appended): nstep_coarse, t, aexp, number of grids
!!   Reader: sub2mod/utils/sub2_snap.py
subroutine sub2_snapshot()
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none

    integer :: ilun, ig, i, j, k, key, nj, nk, ngtot, iv, n3, l
    character(len=7) :: cstep
    character(len=5) :: crank
    character(len=128) :: filename
    logical, save :: mkdir_done = .false.
    real(sub2_dp) :: rho, gam
    real(sub2_dp), dimension(1:3) :: vf, v
    real(4), dimension(:,:), allocatable :: w
#ifndef WITHOUTMPI
    integer :: info
#endif

    if(.not. mkdir_done) then
        if(sub2_ramparam%myid == 1) call execute_command_line('mkdir -p sub2_snap')
        mkdir_done = .true.
    end if
#ifndef WITHOUTMPI
    call MPI_BARRIER(MPI_COMM_WORLD, info)
#endif
    write(cstep, '(I7.7)') sub2_ramparam%nstep_coarse
    write(crank, '(I5.5)') sub2_ramparam%myid
    filename = 'sub2_snap/snap_'//cstep//'.out'//crank
    gam = sub2_ramparam%gamma
    nj = merge(sub2_nn, 1, sub2_ndim >= 2)
    nk = merge(sub2_nn, 1, sub2_ndim >= 3)
    n3 = sub2_nn*nj*nk
    allocate(w(1:n3, 1:6))

    open(newunit=ilun, file=trim(filename), access='stream', form='unformatted', status='replace', action='write')
    write(ilun) 1_4, int(sub2_info%indend, 4), int(sub2_nn, 4), int(sub2_ndim, 4), &
        & int(sub2_ramparam%nstep_coarse, 4), int(sub2_ramparam%myid, 4)
    write(ilun) sub2_ramparam%t, sub2_ramparam%aexp, sub2_info%boxlen, sub2_info%dx
    do ig=1, sub2_info%indend
        associate(g => sub2_array(ig), s => sub2_sinkarray(sub2_array(ig)%sink_ind))
        vf = g%vframe
        l = 0
        do k=1, nk
            do j=1, nj
                do i=1, sub2_nn
                    l = l + 1
                    key = sub2_keynto1(i, j, k)
                    rho = g%hydro(key,1)
                    v = 0.0D0
                    v(1:sub2_ndim) = g%hydro(key,2:1+sub2_ndim)/rho
                    w(l,1) = real(rho, 4)
                    w(l,2:4) = real(v + vf, 4)
                    w(l,5) = real((gam - 1.0D0)*(g%hydro(key,sub2_ndim+2) - 0.5D0*rho*sum(v**2)), 4)
                    w(l,6) = real(g%phi(key), 4)
                end do
            end do
        end do
        write(ilun) int(g%sink_id, 4)
        write(ilun) s%sink_pos, s%sink_vel, s%sink_mass, vf, g%acc_m, g%acc_mdotstep, min(g%fb_x, 1.0D30), &
            & g%fb_e, g%fb_ewait, g%fb_esave, g%fb_ejet, g%fb_mjet, g%cool_e
        do iv=1, 6
            write(ilun) w(:,iv)
        end do
        end associate
    end do
    close(ilun)
    deallocate(w)

    !! index (rank 1)
    ngtot = sub2_info%indend
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(sub2_info%indend, ngtot, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, info)
#endif
    if(sub2_ramparam%myid == 1) then
        open(newunit=ilun, file='sub2_snap/index.txt', status='unknown', position='append', action='write')
        write(ilun, '(i8,2es22.14,i8)') sub2_ramparam%nstep_coarse, sub2_ramparam%t, sub2_ramparam%aexp, ngtot
        close(ilun)
    end if

end subroutine sub2_snapshot
