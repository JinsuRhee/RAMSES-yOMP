!!-----
!! TEST ONLY: test-case setup for the SUB2 wrapper (never ported to RAMSES).
!!   Plays the role of the RAMSES side around the SUB2 calls:
!!     sub2_modinit      : read_params / init_sink (fills the stubs in test/ramses_stub.f90)
!!     test_dump         : dump_all   (output directory + sub2_restart_write)
!!     test_update_sinks : create_sink (dev mode: sinks are fixed, nothing to do)
!!
!!   Coarse step order in the wrapper = RAMSES amr_step:
!!     test_dump -> test_update_sinks -> sub2_coarse
!!
!!   Test parameters: &TEST_PARAMS in the same namelist file as &SUB2_PARAMS
!!   (default: test/submod_t1.nml).
!!   When a test parameter is added, update together:
!!     1. sub2_modcommons  : variable + default value
!!     2. namelist/test_params/ below
!!     3. test_readparam   : validation
!!     4. test/submod_t1.nml
!!
!!   Usage: ./submod [namelist] [nrestart]
!!-----
module sub2_modcommons
    implicit none

    integer, parameter :: test_dp = kind(1.0D0)

    !! &TEST_PARAMS
    integer           :: test_nsink  = 1              !! number of (artificial) sinks
    real(test_dp)     :: test_msink  = 1.0D0          !! mass of each sink (code unit); SUB2 adds its point-mass potential -G msink/r
    real(test_dp)     :: test_t1     = 1.0D0          !! end time (code unit), run from t=0 to t=test_t1
    integer           :: test_nstep  = 4              !! number of steps (uniform dt = test_t1/test_nstep)
    integer           :: test_nsave  = 2              !! dump every test_nsave steps (<=0: no dump)
    real(test_dp)     :: test_cell_rho  = 1.0D0                     !! host cell density (code unit)
    real(test_dp), dimension(1:3) :: test_cell_mom = (/0.0D0, 0.0D0, 0.0D0/)  !! host cell momentum density rho*v
    real(test_dp)     :: test_cell_etot = 1.0D0                     !! host cell total energy density E
    integer           :: test_nsubcycle = 1                         !! fine sub-steps per coarse step (dt_fine = dt/test_nsubcycle)
    integer           :: test_lmax      = 4                         !! AMR tree: uniform down to this level (= nlevelmax)
    logical           :: test_cpusplit  = .false.                   !! domains: x slabs over the ranks (MPI test of the
                                                                    !! boundary exchange), else rank 1 owns every cell

    namelist/test_params/test_nsink, test_msink, test_t1, test_nstep, test_nsave, &
        & test_cell_rho, test_cell_mom, test_cell_etot, test_nsubcycle, test_lmax, test_cpusplit

    !! Derived (not in the namelist)
    real(test_dp) :: test_dt = 0.0D0                  !! uniform time step
    real(test_dp) :: test_t  = 0.0D0                  !! current time

end module sub2_modcommons
!################################################################
!################################################################
!################################################################
!################################################################
subroutine sub2_modinit()
  use amr_commons
  use pm_commons
  use hydro_commons
  use poisson_commons
  use sub2_modcommons
  implicit none

  integer :: narg, i, l, ind, ii, jj, kk, igrid, ng, icell
  integer, dimension(:), allocatable :: glev
  character(len=16) :: carg

  !! Command line, as RAMSES does: namelist (default: test/submod_t1.nml), then nrestart
  narg = command_argument_count()
  if(narg >= 1) then
     call get_command_argument(1, namelist_file)
  else
     namelist_file = 'test/submod_t1.nml'
  end if

  nrestart = 0
  if(narg >= 2) then
     call get_command_argument(2, carg)
     read(carg, *) nrestart
  end if

  !! &TEST_PARAMS
  call test_readparam()

  !! RAMSES-side values for the test run
  nlevelmax = test_lmax
  boxlen    = 1.0D0
  sink      = .true.
  nsinkmax  = max(2000, test_nsink)

  !! Sinks as init_sink provides them (dev mode: fixed, ids 1..test_nsink, at the box centre)
  allocate(msink(1:nsinkmax))
  allocate(idsink(1:nsinkmax))
  allocate(xsink(1:nsinkmax, 1:ndim))
  allocate(vsink(1:nsinkmax, 1:ndim))
  vsink = 0.0D0                        !! dev mode: sinks at rest
  nsink = test_nsink
  do i=1, nsink
     idsink(i)  = i
     msink(i)   = test_msink
     xsink(i,:) = 0.5D0*boxlen
  end do

  !! AMR tree + hydro + gravity as RAMSES init provides them:
  !!   1 coarse cell (level 0), uniformly refined down to level test_lmax
  !!   (leaf cell size = dx_min = boxlen/2**nlevelmax). Grids are numbered level
  !!   by level, so a parent grid is always processed before its children.
  !!   Every cell holds the host cell values of &TEST_PARAMS, f = phi = 0,
  !!   and rank 1 owns every cell (as cmp_cpumap).
  nx = 1; ny = 1; nz = 1
  icoarse_min = 0; icoarse_max = 0; jcoarse_min = 0; kcoarse_min = 0
  ncoarse  = nx*ny*nz
  ngridmax = 0
  do l=0, test_lmax-1
     ngridmax = ngridmax + 8**l
  end do
  allocate(son(1:ncoarse+2**ndim*ngridmax))
  allocate(cpu_map(1:ncoarse+2**ndim*ngridmax))
  allocate(xg(1:ngridmax, 1:ndim))
  allocate(glev(1:ngridmax))
  son     = 0
  cpu_map = 1
  son(1)  = 1                  ! coarse cell -> grid 1
  xg(1,:) = 0.5D0              ! grid 1 centre (coarse-grid units)
  glev(1) = 0                  ! grid level (its cells are at level glev+1)
  ng      = 1
  igrid   = 0
  do while(igrid < ng)
     igrid = igrid + 1
     if(glev(igrid)+1 >= test_lmax) cycle          ! cells of this grid are leaves
     do ind=1, 2**ndim
        ii = mod(ind-1, 2); jj = mod((ind-1)/2, 2); kk = (ind-1)/4
        icell       = ncoarse + (ind-1)*ngridmax + igrid
        ng          = ng + 1
        son(icell)  = ng
        xg(ng,:)    = xg(igrid,:) + dble((/2*ii-1, 2*jj-1, 2*kk-1/))*0.5D0**(glev(igrid)+2)
        glev(ng)    = glev(igrid) + 1
     end do
  end do
  !! test_cpusplit: every cell belongs to the x slab of its centre (as cmp_cpumap)
  stub_cpusplit = test_cpusplit
  if(test_cpusplit) then
     do igrid=1, ng
        do ind=1, 2**ndim
           ii = mod(ind-1, 2)
           icell = ncoarse + (ind-1)*ngridmax + igrid
           cpu_map(icell) = min(ncpu, 1 + int((xg(igrid,1) + dble(2*ii-1)*0.5D0**(glev(igrid)+2))*dble(ncpu)))
        end do
     end do
  end if
  deallocate(glev)

  allocate(uold(1:ncoarse+2**ndim*ngridmax, 1:5))
  do i=1, size(uold,1)
     uold(i,1)   = test_cell_rho
     uold(i,2:4) = test_cell_mom(1:3)
     uold(i,5)   = test_cell_etot
  end do
  allocate(phi(1:ncoarse+2**ndim*ngridmax))
  allocate(f(1:ncoarse+2**ndim*ngridmax, 1:ndim))
  phi = 0.0D0
  f   = 0.0D0

  !! Time: t = istep*dt (a restart resumes at step nrestart)
  test_dt = test_t1/dble(test_nstep)
  test_t  = dble(nrestart)*test_dt

end subroutine sub2_modinit
!################################################################
!################################################################
!################################################################
!################################################################
!! Read &TEST_PARAMS from namelist_file (same rules as sub2_init_readparam)
subroutine test_readparam()
  use amr_commons, only: namelist_file, myid
  use sub2_modcommons
  implicit none

  integer :: ilun, ierr
  logical :: nml_ok

  inquire(file=TRIM(namelist_file), exist=nml_ok)
  if(.not. nml_ok) then
     if(myid == 1) write(*,*) 'TEST: namelist file not found: ', TRIM(namelist_file)
     call sub2_cleanstop()
  end if

  !! ierr < 0 : &TEST_PARAMS not found -> defaults, ierr > 0 : read error -> stop
  open(newunit=ilun, file=TRIM(namelist_file), status='old', action='read')
  rewind(ilun)
  read(ilun, nml=test_params, iostat=ierr)
  close(ilun)

  if(ierr > 0) then
     if(myid == 1) write(*,*) 'TEST: error reading &TEST_PARAMS in ', TRIM(namelist_file)
     call sub2_cleanstop()
  else if(ierr < 0) then
     if(myid == 1) write(*,*) 'TEST: &TEST_PARAMS not found: using default values'
  end if

  !! Validation
  if(test_nsink < 0) then
     if(myid == 1) write(*,*) 'TEST: test_nsink must be >= 0'
     call sub2_cleanstop()
  end if
  if(test_t1 <= 0.0D0) then
     if(myid == 1) write(*,*) 'TEST: test_t1 must be > 0'
     call sub2_cleanstop()
  end if
  if(test_nstep < 1) then
     if(myid == 1) write(*,*) 'TEST: test_nstep must be >= 1'
     call sub2_cleanstop()
  end if
  if(test_cell_rho <= 0.0D0) then
     if(myid == 1) write(*,*) 'TEST: test_cell_rho must be > 0'
     call sub2_cleanstop()
  end if
  if(test_cell_etot <= 0.0D0) then
     if(myid == 1) write(*,*) 'TEST: test_cell_etot must be > 0'
     call sub2_cleanstop()
  end if
  if(test_nsubcycle < 1) then
     if(myid == 1) write(*,*) 'TEST: test_nsubcycle must be >= 1'
     call sub2_cleanstop()
  end if
  if(test_lmax < 1 .or. test_lmax > 7) then
     if(myid == 1) write(*,*) 'TEST: test_lmax must be between 1 and 7'
     call sub2_cleanstop()
  end if

  if(myid == 1) then
     write(*,'(a,i6,a,es11.4)') ' TEST: nsink =', test_nsink, '   msink =', test_msink
     write(*,'(a,es11.4,a,i6,a,es11.4)') ' TEST: t1 =', test_t1, '   nstep =', test_nstep, '   dt =', test_t1/dble(test_nstep)
     write(*,'(a,i6,a,es11.4)') ' TEST: nsubcycle =', test_nsubcycle, '   dt_fine =', test_t1/dble(test_nstep*test_nsubcycle)
     write(*,'(a,l2)') ' TEST: cpusplit =', test_cpusplit
     write(*,'(a,i6)') ' TEST: nsave =', test_nsave
     write(*,'(a,i6)') ' TEST: lmax (uniform AMR tree) =', test_lmax
     write(*,'(a,es11.4,a,3es11.3,a,es11.4)') ' TEST: cell rho =', test_cell_rho, '   mom =', test_cell_mom, &
          & '   etot =', test_cell_etot
  end if

end subroutine test_readparam
!################################################################
!################################################################
!################################################################
!################################################################
!! Plays create_sink (dev mode: sinks are fixed, nothing to do)
subroutine test_update_sinks()
  implicit none

end subroutine test_update_sinks
!################################################################
!################################################################
!################################################################
!################################################################
!! Plays dump_all: output number = istep, directory <sub2_restart_dir>output_XXXXX/
!!   (same root as the restart reader; &SUB2_PARAMS sub2_restart_dir)
subroutine test_dump(istep)
  use amr_commons, only: myid
  use sub2_parameters, only: sub2_restart_dir
  use sub2_modcommons
#ifndef WITHOUTMPI
  use mpi_mod
#endif
  implicit none
  integer :: istep

  character(len=5)   :: nchar
  character(len=256) :: filedir
#ifndef WITHOUTMPI
  integer :: info
#endif

  write(nchar, '(I5.5)') istep
  filedir = TRIM(sub2_restart_dir)//'output_'//nchar//'/'

  !! RAMSES create_output_dirs: rank 1 creates, others wait
  if(myid == 1) call execute_command_line('mkdir -p '//TRIM(filedir))
#ifndef WITHOUTMPI
  call MPI_BARRIER(MPI_COMM_WORLD, info)
#endif

  call sub2_restart_write(TRIM(filedir), nchar)

end subroutine test_dump
