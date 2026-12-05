!!-----
!! TEST ONLY (test1_gravity): initial condition = Plummer density, written as
!! a SUB2 restart output (never ported).
!!
!!   t1g_init(.false.) -> sub2_init -> sub2_coarse     (one sink -> one grid, as RAMSES)
!!   hydro(:,1) = Plummer density at every cell centre (ghosts included)
!!   hydro(:,2:ndim+1) = 0, hydro(:,ndim+2) = E = rho (any positive value:
!!   only the density enters the Poisson solve), phi = 0
!!   -> sub2_restart_write into <sub2_restart_dir>output_<t1_iout>/
!!
!!   Usage: ./t1g_ic[_omp...] [namelist]   (default ic.nml)
!!-----
program t1g_ic
  use sub2_commons
  use t1g_commons
  use amr_commons, only: myid
#ifndef WITHOUTMPI
  use amr_commons, only: ncpu
  use mpi_mod
#endif
  implicit none

  integer :: key
  real(sub2_dp) :: a, rho0, mgrid
  character(len=5)   :: nchar
  character(len=256) :: filedir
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

  call t1g_init(.false.)
  call sub2_init()
  call sub2_coarse()

  write(nchar, '(I5.5)') t1_iout
  filedir = trim(sub2_restart_dir)//'output_'//nchar//'/'

  if(myid == 1) then
     if(sub2_info%indend /= 1) then
        write(*,*) 'TEST1: expected one grid on rank 1, indend =', sub2_info%indend
        call sub2_cleanstop()
     end if

     a    = t1_a*sub2_info%boxlen
     rho0 = 3.0D0*t1_m/(4.0D0*acos(-1.0D0)*a**3)
     mgrid = 0.0D0
     do key=1, sub2_info%ntot
        sub2_array(1)%hydro(key,1) = rho0*(1.0D0 + t1g_r2(key)/a**2)**(-2.5D0)
        sub2_array(1)%hydro(key,2:sub2_nhydro-1) = 0.0D0
        sub2_array(1)%hydro(key,sub2_nhydro) = sub2_array(1)%hydro(key,1)
        if(t1g_interior(key)) mgrid = mgrid + sub2_array(1)%hydro(key,1)*sub2_info%dx**sub2_ndim
     end do
     sub2_array(1)%phi      = 0.0D0
     sub2_array(1)%mass_tot = mgrid

     call execute_command_line('mkdir -p '//trim(filedir))
     write(*,'(a,i5,a,es12.4,a,es12.4,a,f8.3,a,f8.4)') ' TEST1 IC: N =', sub2_nn, '   L =', sub2_info%boxlen, &
          & '   a =', a, '   a/dx =', a/sub2_info%dx, '   M_grid/M =', mgrid/t1_m
  end if
#ifndef WITHOUTMPI
  call MPI_BARRIER(MPI_COMM_WORLD, ierr)
#endif

  call sub2_restart_write(trim(filedir), nchar)
  if(myid == 1) write(*,*) 'TEST1 IC: written to ', trim(filedir)

  call sub2_deinit()
#ifndef WITHOUTMPI
  call MPI_Finalize(ierr)
#endif

end program t1g_ic
