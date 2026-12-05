!!-----
!! TEST ONLY (test1_gravity): Poisson solve of the Plummer IC vs the analytic
!! potential (never ported).
!!
!!   t1g_init(.true.) -> sub2_init (reads the IC: sub2_restart_read)
!!                     -> sub2_coarse (matches the grid to its sink, as after a restart)
!!   ghost phi:
!!     t1_ghost = 'exact' : analytic phi at the ghost centres (sub2_debug_bc='livebc':
!!                          the solver keeps the ghosts) -> interior error only
!!     t1_ghost = 'bc'    : sub2 boundary of sub2_debug_bc ('isolated': multipoles)
!!   interior phi = 0 (no warm start), sub2_poisson(1) inside one parallel
!!   region (as sub2_fine_compute)
!!
!!   Errors over the interior cells (phi_a = analytic):
!!     L2   = sqrt( sum (phi - phi_a)^2 / sum phi_a^2 )
!!     Linf = max |phi - phi_a| / max |phi_a|
!!     mean = mean(phi - phi_a) / max |phi_a|   (constant offset, e.g. mass outside the grid)
!!     L2c, Linfc : same as L2, Linf with the mean removed
!!
!!   Results in t1_outdir:
!!     <solver>_<ghost>_N<nnnn>_a<a/L>/output_<t1_iout>/
!!         SUB2 output of the solved state (sub2_restart_write, same format as
!!         the IC and the RAMSES-run outputs): hydro(:,1) = Plummer density,
!!         phi = solved potential, ghosts included
!!     summary.txt   one line of error measures and solve wall time per run
!!                   (appended; includes the number of OpenMP threads)
!!
!!   Usage: ./t1g_solve[_omp...] [namelist]   (e.g. mg.nml)
!!-----
program t1g_solve
  use sub2_commons
  use t1g_commons
  use amr_commons, only: myid, aexp
#ifndef WITHOUTMPI
  use amr_commons, only: ncpu
  use mpi_mod
#endif
!$ use omp_lib, only: omp_get_max_threads
  implicit none

  integer :: ilun, key, n, nthr, ipass, npass
  integer(kind=8) :: c0, c1, crate
  real(sub2_dp) :: a, G, d, dmean, ncell, mgrid, twall
  real(sub2_dp) :: s_d2, s_a2, s_d, max_d, max_a, s_dc2, max_dc
  real(sub2_dp), dimension(:), allocatable :: phia
  character(len=256) :: fname, filedir
  character(len=16)  :: cn, ca
  character(len=5)   :: nchar
  logical :: exists
  real(sub2_dp), external :: t1g_r2
  logical, external :: t1g_interior
#ifndef WITHOUTMPI
  integer :: ierr
#endif

#ifndef WITHOUTMPI
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, myid, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, ncpu, ierr)
  myid = myid + 1
#endif

  call t1g_init(.true.)
  call sub2_init()
  call sub2_coarse()

  if(trim(t1_ghost) == 'exact' .and. .not. sub2_bc_islive) then
     if(myid == 1) write(*,*) "TEST1: t1_ghost='exact' needs sub2_debug_bc='livebc'"
     call sub2_cleanstop()
  end if
  if(sub2_bc_mode == sub2_bc_periodic) then
     if(myid == 1) write(*,*) 'TEST1: periodic boundary is not an isolated Plummer sphere'
     call sub2_cleanstop()
  end if

  if(myid == 1) then
  if(sub2_info%indend /= 1) then
     write(*,*) 'TEST1: expected one grid on rank 1, indend =', sub2_info%indend
     call sub2_cleanstop()
  end if

  npass = 1
  if(t1_cosmo .and. t1_aexp2 > 0.0D0) npass = 2
  do ipass=1, npass
  if(ipass == 2) then
     !! as sub2_fine_update every fine step: the expansion factor has changed
     aexp = t1_aexp2
     call sub2_updateaexp()
  end if
  a = t1_a*sub2_info%boxlen
  G = sub2_ramparam%factG

  if(.not. allocated(phia)) allocate(phia(1:sub2_info%ntot))
  !! analytic: Plummer and, with rho_tot /= 0, the background term (Lap phi = 4 pi G (rho - rho_tot))
  do key=1, sub2_info%ntot
     phia(key) = -G*t1_m/sqrt(t1g_r2(key) + a**2) - 2.0D0*acos(-1.0D0)/3.0D0*G*sub2_ramparam%rho_tot*t1g_r2(key)
  end do

  !!----- Ghost / initial phi (the second pass starts from the first solution)
  if(ipass == 1) sub2_array(1)%phi = 0.0D0
  if(trim(t1_ghost) == 'exact') then
     do n=1, sub2_nghost
        sub2_array(1)%phi(sub2_ghostkey(n)) = phia(sub2_ghostkey(n))
     end do
  end if

  !!----- Solve
  nthr = 1
!$ nthr = omp_get_max_threads()
  call system_clock(c0, crate)
  !$omp parallel default(shared)
  call sub2_poisson(1)
  !$omp end parallel
  call system_clock(c1)
  twall = dble(c1 - c0)/dble(crate)

  !!----- Errors over the interior
  s_d2 = 0.0D0; s_a2 = 0.0D0; s_d = 0.0D0; max_d = 0.0D0; max_a = 0.0D0
  ncell = 0.0D0; mgrid = 0.0D0
  do key=1, sub2_info%ntot
     if(.not. t1g_interior(key)) cycle
     d     = sub2_array(1)%phi(key) - phia(key)
     s_d2  = s_d2 + d*d
     s_a2  = s_a2 + phia(key)**2
     s_d   = s_d + d
     max_d = max(max_d, abs(d))
     max_a = max(max_a, abs(phia(key)))
     ncell = ncell + 1.0D0
     mgrid = mgrid + sub2_array(1)%hydro(key,1)*sub2_info%dx**sub2_ndim
  end do
  dmean = s_d/ncell
  s_dc2 = 0.0D0; max_dc = 0.0D0
  do key=1, sub2_info%ntot
     if(.not. t1g_interior(key)) cycle
     d      = sub2_array(1)%phi(key) - phia(key) - dmean
     s_dc2  = s_dc2 + d*d
     max_dc = max(max_dc, abs(d))
  end do

  write(*,'(a,a,a,a,a,a,a,i5,a,f6.3,a,f7.2)') ' TEST1: solver=', trim(sub2_poisson_type), &
       & '  ghost=', trim(t1_ghost), '  bc=', trim(sub2_debug_bc), '  N=', sub2_nn, &
       & '  a/L=', t1_a, '  a/dx=', a/sub2_info%dx
  write(*,'(a,2es12.4,a,es12.4)') ' TEST1: L2, Linf           =', sqrt(s_d2/s_a2), max_d/max_a, &
       & '   mean =', dmean/max_a
  write(*,'(a,2es12.4,a,f8.4,a,f9.3,a)') ' TEST1: L2, Linf (no mean) =', sqrt(s_dc2/s_a2), max_dc/max_a, &
       & '   M_grid/M =', mgrid/t1_m, '   wall =', twall, ' s'
  write(*,'(a,i4)') ' TEST1: OpenMP threads =', nthr
  if(t1_cosmo) write(*,'(a,i2,a,f7.4,a,es12.4,a,es12.4,a,2es12.4)') ' TEST1: cosmo pass', ipass, '  aexp =', &
       & sub2_ramparam%aexp, '  factG =', G, '  rho_tot =', sub2_ramparam%rho_tot, '  L2c, Linfc =', &
       & sqrt(s_dc2/s_a2), max_dc/max_a
  end do

  !!----- Results
  call execute_command_line('mkdir -p '//trim(t1_outdir))

  fname = trim(t1_outdir)//'summary.txt'
  if(t1_cosmo) fname = trim(t1_outdir)//'summary_cosmo.txt'
  inquire(file=trim(fname), exist=exists)
  if(exists) then
     open(newunit=ilun, file=trim(fname), status='old', position='append', action='write')
  else
     open(newunit=ilun, file=trim(fname), status='new', action='write')
     write(ilun,'(a)') '# solver ghost bc N nthreads a/L a/dx M_grid/M L2 Linf mean L2c Linfc tol wall[s]'
  end if
  write(ilun,'(a5,1x,a6,1x,a9,i6,i4,f7.3,f8.2,f9.5,6es12.4,f10.3)') trim(sub2_poisson_type), trim(t1_ghost), &
       & trim(sub2_debug_bc), sub2_nn, nthr, t1_a, a/sub2_info%dx, mgrid/t1_m, sqrt(s_d2/s_a2), max_d/max_a, &
       & dmean/max_a, sqrt(s_dc2/s_a2), max_dc/max_a, sub2_poisson_tol, twall
  close(ilun)

  deallocate(phia)
  end if

  !!----- Solved state as a SUB2 output (every rank writes its own file, as dump_all)
  write(cn, '(i4.4)') sub2_nn
  write(ca, '(f5.3)') t1_a
  write(nchar, '(I5.5)') t1_iout
  filedir = trim(t1_outdir)//trim(sub2_poisson_type)//'_'//trim(t1_ghost)// &
          & '_N'//trim(cn)//'_a'//trim(ca)//'/output_'//nchar//'/'
  if(myid == 1) call execute_command_line('mkdir -p '//trim(filedir))
#ifndef WITHOUTMPI
  call MPI_BARRIER(MPI_COMM_WORLD, ierr)
#endif
  call sub2_restart_write(trim(filedir), nchar)
  if(myid == 1) write(*,*) 'TEST1: results in ', trim(filedir)

  call sub2_deinit()
#ifndef WITHOUTMPI
  call MPI_Finalize(ierr)
#endif

end program t1g_solve
