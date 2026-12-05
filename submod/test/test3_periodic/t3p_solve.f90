!!-----
!! TEST ONLY (test3_periodic): Poisson solve with the periodic boundary
!! (sub2_debug_bc = 'periodic') against exact references (never ported).
!!
!!   t3p_init -> sub2_init -> sub2_coarse (one sink -> one grid, as RAMSES)
!!   hydro(:,1) = test density at every cell centre (t3p_rho), phi = 0 (no warm
!!   start), sub2_poisson(1) inside one parallel region (as sub2_fine_compute).
!!
!!   Measures over the interior cells (relative to max|phi_ref|, rms(phi_ref) or rms(f)):
!!     modes only (t3p_ref):
!!       L2,  Linf  : phi vs the continuous solution phi_a (discretisation error, ~N^-2)
!!       L2d, Linfd : phi vs the exact discrete solution phi_d (solver error, ~tol)
!!       gL2        : g = -grad phi (central difference, wrapped) vs -grad phi_a
!!     every case:
!!       mean   = mean(phi)/max|phi|                  (Jeans swindle: mean phi = 0)
!!       ghost  = max|phi_ghost - phi_wrapped|/max|phi| (ghost layer = periodic image)
!!       res    = rms(Lap_d phi - 4 pi G (rho - rho_mean))/rms(4 pi G (rho - rho_mean)),
!!                recomputed here with wrapped neighbours (independent of the solver)
!!   'plummer' has no analytic solution: L2 ... gL2 = -1; the notebook compares
!!   the output with an FFT solution of the same discrete equation.
!!
!!   Results in t3_outdir:
!!     <solver>_d<d>_N<nnnn>_<case>_rho<rho0>/output_00001/  (if t3_write)
!!         SUB2 output: hydro(:,1) = density, phi = solved potential
!!     summary.txt   one line per run (appended)
!!
!!   Usage: ./t3p_solve[_omp...] [namelist]   (e.g. mg.nml)
!!-----
program t3p_solve
  use sub2_commons
  use t3p_commons
  use amr_commons, only: myid
#ifndef WITHOUTMPI
  use amr_commons, only: ncpu
  use mpi_mod
#endif
!$ use omp_lib, only: omp_get_max_threads
  implicit none

  integer :: ilun, key, m, nthr, kp, km
  integer(kind=8) :: c0, c1, crate
  real(sub2_dp) :: fpg, twall, ncell, rhom, phia, phid, dx
  real(sub2_dp) :: s_a2, s_d2, s_dd2, max_a, max_da, max_d, max_dd, s_g2, s_ga2
  real(sub2_dp) :: s_phi, max_phi, ghost, s_r2, s_f2, lap, fk
  real(sub2_dp) :: L2, Linf, L2d, Linfd, gL2, pmean, res
  real(sub2_dp), dimension(1:3) :: ga, g
  character(len=256) :: fname, filedir
  character(len=16)  :: cn, cr
  character(len=5)   :: nchar
  logical :: exists, modes
  real(sub2_dp), external :: t3p_rho
  logical, external :: t3p_interior
  integer, external :: t3p_nb, t3p_wrap
#ifndef WITHOUTMPI
  integer :: ierr
#endif

#ifndef WITHOUTMPI
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, myid, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, ncpu, ierr)
  myid = myid + 1
#endif

  call t3p_init()
  call sub2_init()
  call sub2_coarse()

  if(sub2_bc_mode /= sub2_bc_periodic) then
     if(myid == 1) write(*,*) "TEST3: needs sub2_debug_bc='periodic'"
     call sub2_cleanstop()
  end if
#ifndef WITHOUTMPI
  if(ncpu > 1) then
     if(myid == 1) write(*,*) 'TEST3: run with one MPI rank'
     call sub2_cleanstop()
  end if
#endif
  if(sub2_info%indend /= 1) then
     write(*,*) 'TEST3: expected one grid on rank 1, indend =', sub2_info%indend
     call sub2_cleanstop()
  end if

  modes = (trim(t3_case) == 'modes')
  fpg   = 4.0D0*acos(-1.0D0)*sub2_ramparam%factG
  dx    = sub2_info%dx

  !!----- Density (ghosts included), other hydro variables, phi = 0
  do key=1, sub2_info%ntot
     sub2_array(1)%hydro(key,1) = t3p_rho(key)
     sub2_array(1)%hydro(key,2:sub2_nhydro-1) = 0.0D0
     sub2_array(1)%hydro(key,sub2_nhydro) = sub2_array(1)%hydro(key,1)
  end do
  sub2_array(1)%phi = 0.0D0

  !!----- Solve
  nthr = 1
!$ nthr = omp_get_max_threads()
  call system_clock(c0, crate)
  !$omp parallel default(shared)
  call sub2_poisson(1)
  !$omp end parallel
  call system_clock(c1)
  twall = dble(c1 - c0)/dble(crate)

  !!----- Interior mean density (the solver subtracts the same mean)
  ncell = 0.0D0;  rhom = 0.0D0
  do key=1, sub2_info%ntot
     if(.not. t3p_interior(key)) cycle
     ncell = ncell + 1.0D0
     rhom  = rhom + sub2_array(1)%hydro(key,1)
  end do
  rhom = rhom/ncell

  !!----- Measures over the interior
  s_a2 = 0.0D0; s_d2 = 0.0D0; s_dd2 = 0.0D0; max_a = 0.0D0; max_da = 0.0D0
  max_d = 0.0D0; max_dd = 0.0D0; s_g2 = 0.0D0; s_ga2 = 0.0D0
  s_phi = 0.0D0; max_phi = 0.0D0; s_r2 = 0.0D0; s_f2 = 0.0D0
  associate(p => sub2_array(1)%phi)
  do key=1, sub2_info%ntot
     if(.not. t3p_interior(key)) cycle
     s_phi   = s_phi + p(key)
     max_phi = max(max_phi, abs(p(key)))

     !! Residual of the discrete equation with wrapped neighbours, and the force
     lap = 0.0D0;  g = 0.0D0
     do m=1, sub2_ndim
        kp  = t3p_nb(key, m, 1);  km = t3p_nb(key, m, -1)
        lap = lap + (p(kp) + p(km) - 2.0D0*p(key))/dx**2
        g(m) = -(p(kp) - p(km))/(2.0D0*dx)
     end do
     fk   = fpg*(sub2_array(1)%hydro(key,1) - rhom)
     s_r2 = s_r2 + (lap - fk)**2
     s_f2 = s_f2 + fk**2

     if(modes) then
        call t3p_ref(key, phia, phid, ga)
        s_a2   = s_a2  + phia**2
        s_d2   = s_d2  + (p(key) - phia)**2
        s_dd2  = s_dd2 + (p(key) - phid)**2
        max_a  = max(max_a, abs(phia))
        max_da = max(max_da, abs(p(key) - phia))
        max_d  = max(max_d, abs(phid))
        max_dd = max(max_dd, abs(p(key) - phid))
        s_g2   = s_g2  + sum((g - ga)**2)
        s_ga2  = s_ga2 + sum(ga**2)
     end if
  end do

  !! Ghost layer = periodic image of the interior
  ghost = 0.0D0
  do key=1, sub2_info%ntot
     if(t3p_interior(key)) cycle
     ghost = max(ghost, abs(p(key) - p(t3p_wrap(key))))
  end do
  end associate

  pmean = s_phi/ncell/max(max_phi, tiny(1.0D0))
  ghost = ghost/max(max_phi, tiny(1.0D0))
  res   = sqrt(s_r2/max(s_f2, tiny(1.0D0)))
  if(modes) then
     L2    = sqrt(s_d2/s_a2);   Linf  = max_da/max_a
     L2d   = sqrt(s_dd2/s_a2);  Linfd = max_dd/max_d
     gL2   = sqrt(s_g2/s_ga2)
  else
     L2 = -1.0D0; Linf = -1.0D0; L2d = -1.0D0; Linfd = -1.0D0; gL2 = -1.0D0
  end if

  write(*,'(a,a,a,a,a,i2,a,i5,a,es10.3)') ' TEST3: solver=', trim(sub2_poisson_type), &
       & '  case=', trim(t3_case), '  d=', sub2_ndim, '  N=', sub2_nn, '  rho0=', t3_rho0
  if(modes) then
     write(*,'(a,2es12.4,a,2es12.4,a,es12.4)') ' TEST3: L2, Linf (continuous) =', L2, Linf, &
          & '   L2d, Linfd (discrete) =', L2d, Linfd, '   gL2 =', gL2
  end if
  write(*,'(a,es12.4,a,es12.4,a,es12.4,a,f9.3,a,i4)') ' TEST3: mean phi =', pmean, '   ghost =', ghost, &
       & '   res =', res, '   wall =', twall, ' s   threads =', nthr

  !!----- Results
  call execute_command_line('mkdir -p '//trim(t3_outdir))
  fname = trim(t3_outdir)//'summary.txt'
  inquire(file=trim(fname), exist=exists)
  if(exists) then
     open(newunit=ilun, file=trim(fname), status='old', position='append', action='write')
  else
     open(newunit=ilun, file=trim(fname), status='new', action='write')
     write(ilun,'(a)') '# solver case d N nthreads rho0 L2 Linf L2d Linfd gL2 mean ghost res tol wall[s]'
  end if
  write(ilun,'(a5,1x,a8,i3,i6,i4,es11.3,10es12.4,f10.3)') trim(sub2_poisson_type), trim(t3_case), &
       & sub2_ndim, sub2_nn, nthr, t3_rho0, L2, Linf, L2d, Linfd, gL2, pmean, ghost, res, &
       & sub2_poisson_tol, twall
  close(ilun)

  !!----- Solved state as a SUB2 output
  if(t3_write) then
     write(cn, '(i4.4)') sub2_nn
     write(cr, '(es7.1)') t3_rho0
     nchar = '00001'
     write(filedir, '(a,a,a,i1,a,a,a,a,a)') trim(t3_outdir), trim(sub2_poisson_type), '_d', sub2_ndim, &
          & '_N'//trim(cn), '_', trim(t3_case), '_rho', trim(adjustl(cr))
     filedir = trim(filedir)//'/output_'//nchar//'/'
     call execute_command_line('mkdir -p '//trim(filedir))
     call sub2_restart_write(trim(filedir), nchar)
     write(*,*) 'TEST3: results in ', trim(filedir)
  end if

  call sub2_deinit()
#ifndef WITHOUTMPI
  call MPI_Finalize(ierr)
#endif

end program t3p_solve
