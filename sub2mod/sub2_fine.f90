!################################################################
!################################################################
!################################################################
!################################################################
!! SUB2 fine step: advance every sub2_array grid of this rank by dt.
!!   RAMSES: called at each fine (level) step with its time step,
!!           e.g. call sub2_fine(dtnew(ilevel))
!!   Test  : called test_nsubcycle times per coarse step by sub2test/sub2_test.f90
!!
!!   A. sub2_fine_update  : sink update, values from RAMSES      (all ranks, collective)
!!   B. sub2_fine_compute : per grid, internal sub-cycling of
!!                          boundary -> Poisson -> hydro           (this rank's grids)
!!   C. sub2_fine_active  : feedback to RAMSES (active mode)      (all ranks, collective;
!!                          not implemented yet)
!!
!!   Every rank must call sub2_fine, even with no grid (A is collective).
!!   Run log: every sub2_log_fine fine steps, sub2_log_write (collective) writes the
!!   summary of those steps; the coarse summary is written by sub2_coarse.
!!
!!   dt : time step (code unit)
subroutine sub2_fine(dt)
    use sub2_commons
    implicit none

    real(sub2_dp), intent(in) :: dt

    !! Local variables
    integer :: i
    real(sub2_dp) :: t0, t1
    real(sub2_dp), external :: sub2_wtime

    if(.not. sub2_on) return

    !! Run log of this fine step
    t0 = sub2_wtime()
    if(sub2_nfine == 0) then
        call sub2_lg_reset(sub2_lgfine)
        call sub2_lg_reset(sub2_lgcoarse)
    end if
    call sub2_lg_reset(sub2_lgstep)

    if(sub2_debug .and. sub2_ramparam%myid == 1) then
        write(*,'(a,es12.4,a,i6)') ' SUBSUB sub2_fine: dt =', dt, '   indend =', sub2_info%indend
    end if

    !!----- A. Sink update / values from RAMSES
    call sub2_fine_update()
    sub2_lgstep(sub2_lg_upd) = sub2_wtime() - t0

    !!----- B. Advance each grid by dt
    do i=1, sub2_info%indend
        call sub2_fine_compute(i, dt)
    end do

    !!----- C. Feedback to RAMSES (active mode)
    call sub2_fine_active()

    !! Length of this fine step: separation of the E of this and of the next fine
    !! step (time extrapolation of the live boundary)
    sub2_dtlast = dt

    !! Time step limit for the next RAMSES fine step (collective)
    if(sub2_nsub_cap > 0) call sub2_dtcap_update()

    !!----- Run log
    t1 = sub2_wtime()
    sub2_nfine = sub2_nfine + 1
    sub2_lgstep(sub2_lg_tot)   = t1 - t0
    sub2_lgstep(sub2_lg_nfine) = 1.0D0
    sub2_lgstep(sub2_lg_ngrid) = dble(sub2_info%indend)
    call sub2_lg_merge(sub2_lgfine, sub2_lgstep)
    call sub2_lg_merge(sub2_lgcoarse, sub2_lgstep)
    if(sub2_log_fine > 0) then
        if(mod(sub2_nfine, sub2_log_fine) == 0) then
            call sub2_log_write('fine', sub2_lgfine, dt)
            call sub2_lg_reset(sub2_lgfine)
        end if
    end if

end subroutine sub2_fine
!################################################################
!################################################################
!################################################################
!################################################################
!! A. Sink update and values from RAMSES (collective)
!!   0. Expansion factor aexp, factG, rho_tot (sub2_updateaexp)
!!   1. Sink update: xsink, vsink, msink changed by the RAMSES fine step
!!      (synchro_fine, get_drag_part, grow_bondi/grow_jeans, move_fine).
!!      Sink arrays are replicated on every rank -> local copy, no MPI.
!!      Position / velocity are read from sub2_sinkarray(sink_ind) when needed;
!!      the mass is also kept in sub2_array(i)%sink_mass.
!!   1a. nbody satellites (sub2_nbody_step): SUB2 moves them and writes them back to
!!      RAMSES. Sink mergers (sub2_merge_check, sub2_merge.f90): a pair whose grids would
!!      overlap, or that is close and bound, merges (nbody, q <= q_max: the companion
!!      becomes a satellite); the companion grid is removed
!!   2. Boundary condition (sub2_debug_bc = 'livebc1', 'livebc2', 'livebc3', 'splitbc2', 'splitbc3', 'sinkbc2', 'sinkbc3'):
!!      RAMSES cells around every sink -> sub2_array owner (sub2_get_bccells,
!!      collective), then the ghost cells of each grid are filled once per
!!      fine step (sub2_set_ghost_live). isolated / periodic ghost cells depend
!!      on the interior and are set at every sub-step (sub2_boundary).
!!      With gravity, d = 3: the mass other than the gas in the RAMSES cells the box
!!      overlaps (sub2_get_pdens), a source of sub2_poisson.
!!   1b. Frame: grid velocities follow the change of the sink velocity
!!      (sub2_frame_update, live modes)
!!   1c. Active mode with restriction: the grids take the sources RAMSES added to
!!      their covered cells (sub2_src_apply, sub2_srcdu)
!!   Time extrapolation of E: sub2_set_ghost_live (dE/dt), sub2_poisson (E + tsub dE/dt)
subroutine sub2_fine_update()
    use sub2_commons
    implicit none

    !! Local variables
    integer :: i, j

    !!----- 0. Expansion factor, factG, rho_tot
    call sub2_updateaexp()

    !!----- 1. Sink update
    call sub2_updatesink()

    !!----- 1a. nbody satellites: orbit over the last fine step (sub2_merge = 'nbody'),
    !!          then sink mergers (absorbed sinks and new satellites lose their grid here)
    if(sub2_mrg_mode == sub2_mrg_nbody) call sub2_nbody_step()
    if(sub2_mrg_mode == sub2_mrg_inherit .or. sub2_mrg_mode == sub2_mrg_nbody) call sub2_merge_check()
    !!----- 1b. dynamical friction on the hosts over the last fine step (sub2_df; applied to
    !!          RAMSES by sub2_sink_update)
    if(sub2_df_mode /= 0) call sub2_df_hosts()

    do i=1, sub2_info%indend
        j = sub2_array(i)%sink_ind

        !! sink_ind must point to the same sink (set at the last sub2_coarse)
        if(sub2_debug) then
            if(j < 1 .or. j > sub2_ramparam%nsink) then
                call sub2_log('sink_ind out of range', 'sub2_fine_update')
                call sub2_cleanstop()
            end if
            if(sub2_sinkarray(j)%sink_id /= sub2_array(i)%sink_id) then
                call sub2_log('sink_ind does not match sink_id', 'sub2_fine_update')
                call sub2_cleanstop()
            end if
        end if

        sub2_array(i)%sink_mass   = sub2_sinkarray(j)%sink_mass
        sub2_array(i)%acc_mdotmax = sub2_sinkarray(j)%mdot_max
        !! AGN feedback: mode of this fine step from the rate of the last one (RAMSES: the
        !! coarse step), accreted mass counted from here; the accretion stops while energy
        !! is held back by the temperature cap (as RAMSES while Esave /= 0)
        if(sub2_fb_on) then
            sub2_array(i)%fb_mprev = sub2_array(i)%acc_m
            sub2_array(i)%fb_x = huge(1.0D0)
            if(sub2_sinkarray(j)%mdot_edd > 0.0D0) sub2_array(i)%fb_x = sub2_array(i)%acc_mdotstep/sub2_sinkarray(j)%mdot_edd
            if(sub2_array(i)%fb_esave > 0.0D0) sub2_array(i)%acc_mdotmax = 0.0D0
        end if

        !! Sink frame: shift the grid velocities by the change of the sink velocity
        !! (live modes, where the external field comes in through the boundary)
        if(sub2_bc_islive) call sub2_frame_update(i)

        !! Active mode: the sources of RAMSES in the covered cells since the last
        !! restriction (sub2_sink.f90 sub2_src)
        if(sub2_active .and. sub2_restrict) call sub2_src_apply(i)
    end do
    if(sub2_active .and. sub2_restrict) sub2_srcdu = 0.0D0

    !!----- 2. Boundary condition (livebc1, 2, 3, splitbc2, 3, sinkbc2, 3)
    if(sub2_bc_islive) then
        call sub2_get_bccells()
        !! mass other than the gas in the boxes (stars, dark matter, other sinks)
        if(allocated(sub2_rhop)) call sub2_get_pdens()
        do i=1, sub2_info%indend
            call sub2_set_ghost_live(i)
        end do
    end if

    !!----- 3. RAMSES cell faces inside the box (the bins of the accretion and feedback,
    !!          every mode) and, active mode, the accumulators of the transport through
    !!          them (bstate is reset with bflux above)
    do i=1, sub2_info%indend
        call sub2_sync_setup(i)
    end do

end subroutine sub2_fine_update
