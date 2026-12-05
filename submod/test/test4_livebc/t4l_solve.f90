!!-----
!! TEST ONLY (test4_livebc): ghost potential of the live boundary (livebc1, 2,
!! 3, splitbc2, 3) against the analytic field, and the solved potential (never ported).
!!
!!   t4l_init (tree, sink, analytic RAMSES phi and f) -> sub2_init -> sub2_coarse
!!   hydro(:,1) = analytic density at the cell centres (ghosts included);
!!                  'sinks' with t4_sub2avg: averaged over the SUB2 cell
!!   ghost phi:
!!     t4_ghost = 'exact' : analytic phi at the ghost centres (any livebc mode)
!!     t4_ghost = 'bc'    : livebc1/2/3, splitbc2/3: sub2_get_bccells +
!!                          sub2_set_ghost_live, as in sub2_fine; isolated and
!!                          splitbc (self part): set by the solver
!!   then one sub2_poisson(1) from phi = 0 (inside one parallel region).
!!
!!   Measures (summary.txt, one line per run):
!!     gL2, gLinf : ghost phi (after the solve) vs analytic phi at the ghost
!!                  centres (t4_ghost='bc'; -1 otherwise), relative to rms / max of
!!                  the analytic ghost phi; gTid: the same L2 error relative to
!!                  the rms of the companion's potential minus its mean over the
!!                  ghosts (the part of phi that carries the companion's force)
!!     L2, Linf   : interior phi vs analytic phi (continuous; includes the
!!                  discretisation error, the same in every run of a series)
!!     ephi       : interior phi - analytic phi, its mean removed (a constant
!!                  makes no force), rms in units of G M/L
!!     egrad, edip: g - g_analytic (central differences of phi - phi_analytic),
!!                  rms of |dg| and |mean dg| (uniform spurious acceleration),
!!                  in units of G M/L^2;  M = max(m1, m2, mg)
!!     tget, tset : wall time of sub2_get_bccells, sub2_set_ghost_live (once per fine
!!                  step; wall[s] is one sub2_poisson); tset2: a second call of
!!                  sub2_set_ghost_live (steady state, printed only)
!!     ncell_rec  : RAMSES records received (virtual cells included), nvirt:
!!                  records from cells coarser than L
!!   The comparison with the reference run (same cells, both spheres inside a
!!   larger grid) is done in the notebook from the SUB2 outputs.
!!
!!   Results in t4_outdir:
!!     <role>_<ghost>_l<lmax>_N<nnnn>_<case>_s<soff>_r<rfine>/output_00001/
!!       (+ phi.bin with t4_dump: phi and analytic phi of all (N+2)^3 cells, key
!!        order = x fastest, float64; e.g. for maps, profiles and phi - phi_exact)
!!     summary.txt
!!
!!   Usage: ./t4l_solve[_omp...] [namelist]   (e.g. test.nml)
!!-----
program t4l_solve
  use sub2_commons
  use t4l_commons
  use amr_commons, only: myid
#ifndef WITHOUTMPI
  use amr_commons, only: ncpu
  use mpi_mod
#endif
!$ use omp_lib, only: omp_get_max_threads
  implicit none

  integer :: ilun, key, n, nthr, kb, nrec, nvirt, lmaxr
  integer(kind=8) :: c0, c1, crate
  real(sub2_dp) :: tget, tset, tset2
  real(sub2_dp) :: ph, rho, twall, gL2, gLinf, gTid, L2, Linf, ncell
  real(sub2_dp) :: mn, dmean, sg2, ephi, egrad, edip
  real(sub2_dp), dimension(1:3) :: dg, gm3
  integer :: ix, iy, iz
  real(sub2_dp) :: s_g2, s_a2, max_g, max_a, s_d2, s_p2, max_d, max_p, s_c, s_c2, phc, rhoc
  real(sub2_dp), dimension(1:3) :: r, g
  real(sub2_dp), dimension(:), allocatable :: phia
  character(len=256) :: fname, filedir, gl
  character(len=16)  :: cn, cs, cr
  character(len=5)   :: nchar
  logical :: exists, live_bc
#ifndef WITHOUTMPI
  integer :: ierr
#endif

#ifndef WITHOUTMPI
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, myid, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, ncpu, ierr)
  myid = myid + 1
#endif

  call t4l_init()
  call sub2_init()
  call sub2_coarse()

  if(trim(t4_ghost) == 'exact' .and. (.not. sub2_bc_islive .or. sub2_bc_issplit)) then
     if(myid == 1) write(*,*) "TEST4: t4_ghost='exact' needs sub2_debug_bc='livebc1', 'livebc2' or 'livebc3'"
     call sub2_cleanstop()
  end if
  if(sub2_bc_mode == sub2_bc_periodic .or. sub2_ndim /= 3) then
     if(myid == 1) write(*,*) 'TEST4: needs a 3D grid with a livebc mode or isolated'
     call sub2_cleanstop()
  end if
#ifndef WITHOUTMPI
  if(ncpu > 1) then
     if(myid == 1) write(*,*) 'TEST4: run with one MPI rank'
     call sub2_cleanstop()
  end if
#endif
  if(sub2_info%indend /= 1) then
     write(*,*) 'TEST4: expected one grid on rank 1, indend =', sub2_info%indend
     call sub2_cleanstop()
  end if
  live_bc = (trim(t4_ghost) == 'bc' .and. sub2_bc_islive)

  !!----- Analytic phi and density at every cell (ghosts included)
  allocate(phia(1:sub2_info%ntot))
  do key=1, sub2_info%ntot
     call cell_r(key, r)
     call t4l_field(r, ph, g, rho)
     phia(key) = ph
     sub2_array(1)%hydro(key,1) = rho
     !! 'sinks' with t4_sub2avg: SUB2 cell average (consistent with the RAMSES cell average)
     if(trim(t4_case) == 'sinks' .and. t4_sub2avg) sub2_array(1)%hydro(key,1) = t4l_gas_avg(r, sub2_info%dx)
     sub2_array(1)%hydro(key,2:sub2_nhydro-1) = 0.0D0
     sub2_array(1)%hydro(key,sub2_nhydro) = 1.0D0
  end do
  sub2_array(1)%phi = 0.0D0

  !!----- Ghost phi
  nrec = 0;  nvirt = 0;  tget = 0.0D0;  tset = 0.0D0;  tset2 = 0.0D0
  if(trim(t4_ghost) == 'exact') then
     do n=1, sub2_nghost
        sub2_array(1)%phi(sub2_ghostkey(n)) = phia(sub2_ghostkey(n))
     end do
  else if(live_bc) then
     call system_clock(c0, crate)
     call sub2_get_bccells()
     call system_clock(c1)
     tget = dble(c1 - c0)/dble(crate)
     call sub2_set_ghost_live(1)
     call system_clock(c0)
     tset = dble(c0 - c1)/dble(crate)
     !! second call: steady-state cost (kernel transforms etc. are built at the first call)
     call sub2_set_ghost_live(1)
     call system_clock(c1)
     tset2 = dble(c1 - c0)/dble(crate)
     write(*,'(a,2f9.4,a)') ' TEST4: set_ghost_live first, second call =', tset, tset2, ' s'
     nrec  = sub2_bc_off(2) - sub2_bc_off(1)
     lmaxr = nint(maxval(sub2_bc(sub2_bc_lev, sub2_bc_off(1)+1:sub2_bc_off(2))))
     do kb=sub2_bc_off(1)+1, sub2_bc_off(2)
        if(nint(sub2_bc(sub2_bc_lev, kb)) < t4_lmax) nvirt = nvirt + 1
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

  !!----- Ghost error against the analytic phi (after the solve: final ghost
  !!       phi incl. the self part of splitbc / isolated); companion part
  gL2 = -1.0D0;  gLinf = -1.0D0;  gTid = -1.0D0
  if(trim(t4_ghost) == 'bc') then
     s_g2 = 0.0D0; s_a2 = 0.0D0; max_g = 0.0D0; max_a = 0.0D0; s_c = 0.0D0; s_c2 = 0.0D0
     do n=1, sub2_nghost
        key   = sub2_ghostkey(n)
        s_g2  = s_g2 + (sub2_array(1)%phi(key) - phia(key))**2
        s_a2  = s_a2 + phia(key)**2
        max_g = max(max_g, abs(sub2_array(1)%phi(key) - phia(key)))
        max_a = max(max_a, abs(phia(key)))
        call cell_r(key, r)
        call companion(r, phc)
        s_c   = s_c + phc
        s_c2  = s_c2 + phc*phc
     end do
     gL2   = sqrt(s_g2/s_a2)
     gLinf = max_g/max_a
     s_c2  = s_c2/dble(sub2_nghost) - (s_c/dble(sub2_nghost))**2
     if(s_c2 > 0.0D0) gTid = sqrt(s_g2/dble(sub2_nghost)/s_c2)
  end if

  !!----- Interior phi against the analytic phi
  s_d2 = 0.0D0; s_p2 = 0.0D0; max_d = 0.0D0; max_p = 0.0D0; ncell = 0.0D0
  do key=1, sub2_info%ntot
     if(.not. interior(key)) cycle
     s_d2  = s_d2 + (sub2_array(1)%phi(key) - phia(key))**2
     s_p2  = s_p2 + phia(key)**2
     max_d = max(max_d, abs(sub2_array(1)%phi(key) - phia(key)))
     max_p = max(max_p, abs(phia(key)))
     ncell = ncell + 1.0D0
  end do
  L2   = sqrt(s_d2/s_p2)
  Linf = max_d/max_p

  !!----- Offset-free potential error and acceleration error (units G M/L, G M/L^2)
  mn = max(t4_m1, t4_m2, t4_mg)
  dmean = 0.0D0
  do key=1, sub2_info%ntot
     if(interior(key)) dmean = dmean + (sub2_array(1)%phi(key) - phia(key))
  end do
  dmean = dmean/ncell
  s_d2 = 0.0D0;  sg2 = 0.0D0;  gm3 = 0.0D0
  do key=1, sub2_info%ntot
     if(.not. interior(key)) cycle
     s_d2 = s_d2 + (sub2_array(1)%phi(key) - phia(key) - dmean)**2
     ix = sub2_key1tox(key);  iy = sub2_key1toy(key);  iz = sub2_key1toz(key)
     dg(1) = -(dl(sub2_keynto1(ix+1,iy,iz)) - dl(sub2_keynto1(ix-1,iy,iz)))/(2.0D0*sub2_info%dx)
     dg(2) = -(dl(sub2_keynto1(ix,iy+1,iz)) - dl(sub2_keynto1(ix,iy-1,iz)))/(2.0D0*sub2_info%dx)
     dg(3) = -(dl(sub2_keynto1(ix,iy,iz+1)) - dl(sub2_keynto1(ix,iy,iz-1)))/(2.0D0*sub2_info%dx)
     sg2 = sg2 + sum(dg*dg)
     gm3 = gm3 + dg
  end do
  ephi  = sqrt(s_d2/ncell)/(mn/t4_L)
  egrad = sqrt(sg2/ncell)/(mn/t4_L**2)
  edip  = sqrt(sum((gm3/ncell)**2))/(mn/t4_L**2)

  gl = trim(t4_ghost)
  if(trim(t4_ghost) == 'bc') gl = trim(sub2_debug_bc)
  write(*,'(a,a,a,a,a,a,a,i3,a,i5,a,3f6.3,a,f6.2)') ' TEST4: role=', trim(t4_role), '  ghost=', trim(gl), &
       & '  case=', trim(t4_case), '  lmax=', t4_lmax, '  N=', sub2_nn, '  soff=', t4_soff, '  rfine=', t4_rfine
  write(*,'(a,3es12.4,a,i6,a,i6)') ' TEST4: ghost gL2, gLinf, gTid =', gL2, gLinf, gTid, &
       & '   records =', nrec, '   virtual =', nvirt
  write(*,'(a,2es12.4,a,i5,a,f9.3,a)') ' TEST4: interior L2, Linf     =', L2, Linf, &
       & '   iter =', sub2_pois_niter, '   wall =', twall, ' s'
  write(*,'(a,3es12.4)') ' TEST4: interior ephi, egrad, edip =', ephi, egrad, edip
  write(*,'(a,2f9.4,a)') ' TEST4: boundary wall get_bccells, set_ghost_live =', tget, tset, ' s'

  !!----- Results
  call execute_command_line('mkdir -p '//trim(t4_outdir))
  fname = trim(t4_outdir)//'summary.txt'
  inquire(file=trim(fname), exist=exists)
  if(exists) then
     open(newunit=ilun, file=trim(fname), status='old', position='append', action='write')
  else
     open(newunit=ilun, file=trim(fname), status='new', action='write')
     write(ilun,'(a)') '# role ghost case lmax N L dx d/L soffx soffy soffz rfine m1 m2 a '// &
          & 'gL2 gLinf gTid L2 Linf nrec nvirt niter tol wall[s] ephi egrad edip tget[s] tset[s]'
  end if
  write(ilun,'(a5,1x,a8,1x,a8,i3,i6,2es12.4,f8.3,3f6.3,f7.2,3es11.3,5es12.4,3i7,es11.3,f9.3,3es12.4,2f9.4)') &
       & trim(t4_role), trim(gl), trim(t4_case), t4_lmax, sub2_nn, t4_L, sub2_info%dx, t4_d/t4_L, &
       & t4_soff, t4_rfine, t4_m1, t4_m2, t4_a, gL2, gLinf, gTid, L2, Linf, nrec, nvirt, &
       & sub2_pois_niter, sub2_poisson_tol, twall, ephi, egrad, edip, tget, tset
  close(ilun)

  !!----- Solved state as a SUB2 output
  write(cn, '(i4.4)') sub2_nn
  write(cs, '(3f5.2)') t4_soff
  cs = adjustl(cs)
  do n=1, len_trim(cs)
     if(cs(n:n) == ' ') cs(n:n) = '_'
  end do
  nchar = '00001'
  write(cr, '(f6.2)') t4_rfine
  write(filedir, '(a,a,a,a,a,i0,a,a,a,a,a,a,a,a)') trim(t4_outdir), trim(t4_role), '_', trim(gl), '_l', &
       & t4_lmax, '_N', trim(cn), '_', trim(t4_case), '_s', trim(cs), '_r', trim(adjustl(cr))
  filedir = trim(filedir)//'/output_'//nchar//'/'
  call execute_command_line('mkdir -p '//trim(filedir))
  call sub2_restart_write(trim(filedir), nchar)
  if(t4_dump) then
     open(newunit=ilun, file=trim(filedir)//'phi.bin', access='stream', form='unformatted', &
          & status='replace', action='write')
     write(ilun) sub2_array(1)%phi(1:sub2_info%ntot), phia(1:sub2_info%ntot)
     close(ilun)
  end if
  write(*,*) 'TEST4: results in ', trim(filedir)

  !!----- Frame update check (sub2_frame_update): the sink velocity changes by dv;
  !!       the grid momenta must change by -rho dv and E by the kinetic energy change,
  !!       a second call with the same sink velocity must change nothing
  call frame_check()

  deallocate(phia)
  call sub2_deinit()
#ifndef WITHOUTMPI
  call MPI_Finalize(ierr)
#endif

contains
  subroutine frame_check()
    real(sub2_dp), dimension(:,:), allocatable :: h0
    real(sub2_dp), dimension(1:3) :: vsave, dvt
    real(sub2_dp) :: emom, een, e2
    integer :: is, kk, dd
    is = sub2_array(1)%sink_ind
    allocate(h0, source=sub2_array(1)%hydro)
    vsave = sub2_sinkarray(is)%sink_vel
    dvt   = (/1.0D-3, -2.0D-3, 5.0D-4/)
    sub2_sinkarray(is)%sink_vel = vsave + dvt
    call sub2_frame_update(1)
    emom = 0.0D0;  een = 0.0D0
    do kk=1, sub2_info%ntot
       do dd=1, 3
          emom = max(emom, abs(sub2_array(1)%hydro(kk,1+dd) - (h0(kk,1+dd) - h0(kk,1)*dvt(dd))))
       end do
       een = max(een, abs((sub2_array(1)%hydro(kk,5) - h0(kk,5)) - &
           & 0.5D0*(sum(sub2_array(1)%hydro(kk,2:4)**2) - sum(h0(kk,2:4)**2))/h0(kk,1)))
    end do
    h0 = sub2_array(1)%hydro
    call sub2_frame_update(1)
    e2 = maxval(abs(sub2_array(1)%hydro - h0))
    write(*,'(a,3es11.3,a,l2)') ' TEST4: frame check max |d(rho v) + rho dv|, |dE - dEkin|, 2nd call:', emom, een, e2, &
         & '   vframe_ok', sub2_array(1)%vframe_ok
    sub2_sinkarray(is)%sink_vel = vsave
    call sub2_frame_update(1)
    deallocate(h0)
  end subroutine frame_check

  !! Cell centre of key relative to the sink
  subroutine cell_r(kk, rr)
    integer, intent(in) :: kk
    real(sub2_dp), dimension(1:3), intent(out) :: rr
    rr(1) = (dble(sub2_key1tox(kk)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
    rr(2) = (dble(sub2_key1toy(kk)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
    rr(3) = (dble(sub2_key1toz(kk)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
  end subroutine cell_r

  logical function interior(kk)
    integer, intent(in) :: kk
    interior = sub2_key1tox(kk) >= 1 .and. sub2_key1tox(kk) <= sub2_nn .and. &
             & sub2_key1toy(kk) >= 1 .and. sub2_key1toy(kk) <= sub2_nn .and. &
             & sub2_key1toz(kk) >= 1 .and. sub2_key1toz(kk) <= sub2_nn
  end function interior

  !! Potential of sphere 2 (the companion) at r; 0 for the polynomial cases
  subroutine companion(rr, p)
    real(sub2_dp), dimension(1:3), intent(in) :: rr
    real(sub2_dp), intent(out) :: p
    p = 0.0D0
    if(trim(t4_case) == 'plummer') p = -t4_m2/sqrt(sum((rr - t4_x2)**2) + t4_a**2)
    if(trim(t4_case) == 'sinks')   p = -t4_m2/sqrt(sum((rr - t4_x2)**2))
  end subroutine companion

  !! phi - analytic phi at key (ghosts included)
  real(sub2_dp) function dl(kk)
    integer, intent(in) :: kk
    dl = sub2_array(1)%phi(kk) - phia(kk)
  end function dl
end program t4l_solve
