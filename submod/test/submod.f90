!!-----
!! TEST ONLY: wrapper program for the SUB2 core (never ported to RAMSES).
!!   Calls the core in the same order as RAMSES:
!!     init : sub2_modinit (read_params/init_sink) -> sub2_init
!!     each coarse step (amr_step, ilevel==levelmin):
!!            test_dump (dump_all) -> test_update_sinks (create_sink) -> sub2_coarse
!!
!!   Time: t = 0 -> test_t1 in test_nstep uniform steps (dt = test_t1/test_nstep).
!!         Step istep advances t from istep*dt to (istep+1)*dt.
!!         Output istep = state at t = istep*dt (start of step istep).
!!         Each coarse step is sub-cycled into test_nsubcycle fine steps
!!         (dt_fine = dt/test_nsubcycle), each calling sub2_fine(dt_fine),
!!         as RAMSES does for the finer levels.
!!
!!   Usage: ./submod [namelist] [nrestart]   (default namelist: test/submod_t1.nml)
!!-----
program submod
  use sub2_commons
  use sub2_modcommons
  use amr_commons, only: nrestart, dp
#ifndef WITHOUTMPI
  use amr_commons, only: myid, ncpu
  use mpi_mod
#endif
  implicit none

  integer :: istep, isub
  real(dp) :: dt_fine
  logical :: dodump
#ifndef WITHOUTMPI
  integer :: ierr
#endif

#ifndef WITHOUTMPI
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, myid, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, ncpu, ierr)
  myid = myid + 1     ! RAMSES convention: myid starts from 1
#endif

  !! RAMSES read_params / init_sink (+ &TEST_PARAMS)
  call sub2_modinit()

  !! must be after init_sink (reads the restart file if nrestart > 0)
  call sub2_init()

  !! Coarse steps (a restart resumes at step nrestart)
  do istep = nrestart, test_nstep
     test_t = dble(istep)*test_dt

     !! dump_all: every test_nsave steps and at t1
     !!   (not at t=0, and not at the restart step itself, as RAMSES)
     dodump = istep > 0 .and. istep /= nrestart .and. test_nsave > 0
     if(dodump) dodump = mod(istep, test_nsave) == 0 .or. istep == test_nstep
     if(dodump) call test_dump(istep)

     if(istep == test_nstep) exit      !! reached t1

     !! create_sink
     call test_update_sinks()

     !! Coarse step (creation and remove) // after create_sink
     call sub2_coarse()

     !! Fine steps (sub-cycling): t -> t + test_dt in test_nsubcycle uniform steps
     dt_fine = test_dt/dble(test_nsubcycle)
     do isub = 1, test_nsubcycle
        call sub2_fine(dt_fine)
        test_t = dble(istep)*test_dt + dble(isub)*dt_fine
     end do

  end do

#ifndef WITHOUTMPI
  call MPI_Finalize(ierr)
#endif

end program submod
