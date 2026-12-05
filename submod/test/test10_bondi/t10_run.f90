!!-----
!! TEST ONLY (test10_bondi): Bondi accretion onto the host sink of a SUB2 grid.
!!
!!   RAMSES side (stub, static): uniform gas at rest (rho_inf, c_inf) and the potential
!!   of the sink as a point mass, -G M/r, at the RAMSES cell centres. The SUB2 grid
!!   (one finest RAMSES cell, centred on the sink) runs through the RAMSES path:
!!   sub2_init, sub2_coarse, then sub2_fine(dt) per RAMSES fine step, with a live
!!   boundary (sub2_debug_bc = 'livebc2' or 'livebc3'): the ghosts are the ambient
!!   gas and the RAMSES potential, so the grid is fed at r = L/2 as from infinity.
!!   The sink accretes with sub2_accretion = 'bondi' (sub2_accrete).
!!
!!   Units: G = 1, c_inf, r_B = G M/c_inf^2 = t10_rbondi L, t_B = r_B/c_inf.
!!   Reference rate (gamma -> 1): Mdot_B = lambda 4 pi (G M)^2 rho_inf/c_inf^3,
!!   lambda = exp(3/2)/4 = 1.120 (isothermal Bondi).
!!
!!   Outputs in t10_outdir:
!!     <tag>.hist  one line per output: t/t_B, M_grid, M_acc, Mdot_meas/Mdot_B (between
!!                 outputs), Mdot_formula/Mdot_B (last sub-step), rho_k/rho_inf,
!!                 c_k/c_inf, v_k/c_inf (kernel averages), r_k/dx, sub-steps
!!     <tag>.prof  final spherical profile: r/r_B, rho/rho_inf, v_r/c_inf, c_s/c_inf
!!
!!   Usage: ./t10_run_omp [namelist]   (bondi.nml)
!!-----
program t10_run
  use sub2_commons
  use t10_commons
#ifndef WITHOUTMPI
  use amr_commons, only: myid, ncpu
  use mpi_mod
#endif
!$ use omp_lib, only: omp_get_max_threads
  implicit none

  integer :: iout, ifine, nthr, ilh, ilp, nn, nb, ib, key
  integer(kind=8) :: c0, c1, crate
  real(sub2_dp) :: L, dx, GM, rB, tB, dtf, t, mdotB, lam, macc0, mgrid, r, vr, cs, rho, p, ek
  real(sub2_dp), dimension(1:3) :: x, v
  real(sub2_dp), dimension(:,:), allocatable :: prof
  character(len=8) :: cn
  character(len=256) :: tag
#ifndef WITHOUTMPI
  integer :: ierr
#endif

#ifndef WITHOUTMPI
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, myid, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, ncpu, ierr)
  myid = myid + 1
#endif

  call t10_init()
  call sub2_init()
  call sub2_coarse()

  if(sub2_info%indend /= 1) then
     write(*,*) 'TEST10: expected one grid on rank 1, indend =', sub2_info%indend
     call sub2_cleanstop()
  end if
  if(.not. sub2_bc_islive .or. sub2_bc_issplit .or. sub2_ndim /= 3) then
     write(*,*) "TEST10: needs sub2_debug_bc = 'livebc1', 'livebc2' or 'livebc3' and sub2_ndim = 3"
     call sub2_cleanstop()
  end if

  nn    = sub2_nn
  L     = sub2_info%boxlen
  dx    = sub2_info%dx
  GM    = sub2_ramparam%factG*sub2_array(1)%sink_mass
  rB    = GM/t10_cinf**2
  tB    = rB/t10_cinf
  lam   = exp(1.5D0)/4.0D0
  mdotB = lam*4.0D0*acos(-1.0D0)*GM**2*t10_rhoinf/t10_cinf**3
  dtf   = t10_tend*tB/dble(t10_nout*t10_nfine)

  nthr = 1
!$ nthr = omp_get_max_threads()

  write(cn, '(i0)') nn
  write(tag, '(a,a,a)') trim(t10_tag), '_N', trim(cn)
  call execute_command_line('mkdir -p '//trim(t10_outdir))
  open(newunit=ilh, file=trim(t10_outdir)//trim(tag)//'.hist', status='replace', action='write')
  write(ilh,'(a)') '# t/tB M_grid M_acc mdot_meas/mdotB mdot_formula/mdotB rho_k/rho_inf c_k/c_inf v_k/c_inf r_k/dx nsub'
  write(ilh,'(a,6es16.8)') '# units: GM rB tB L dx mdotB =', GM, rB, tB, L, dx, mdotB

  t = 0.0D0
  macc0 = 0.0D0
  call system_clock(c0, crate)
  do iout=1, t10_nout
     call sub2_lg_reset(sub2_lgcoarse)
     do ifine=1, t10_nfine
        call sub2_fine(dtf)
        t = t + dtf
     end do
     mgrid = sub2_array(1)%mass_tot
     associate(a => sub2_array(1))
     write(ilh,'(f12.6,8es16.8,i10)') t/tB, mgrid, a%acc_m, (a%acc_m - macc0)/(dble(t10_nfine)*dtf)/mdotB, &
         & a%acc_mdot/mdotB, a%acc_rho/t10_rhoinf, sqrt(a%acc_c2)/t10_cinf, sqrt(a%acc_v2)/t10_cinf, &
         & sqrt(a%acc_r2k)/dx, nint(sub2_lgcoarse(sub2_lg_nsub))
     if(mod(iout, max(t10_nout/10, 1)) == 0) write(*,'(a,f8.3,a,es11.3,a,f8.4,a,f8.4)') ' TEST10: t/tB =', t/tB, &
         & '   M_acc =', a%acc_m, '   mdot/mdotB =', (a%acc_m - macc0)/(dble(t10_nfine)*dtf)/mdotB, &
         & '   formula/mdotB =', a%acc_mdot/mdotB
     macc0 = a%acc_m
     end associate
  end do
  close(ilh)
  call system_clock(c1)

  !!----- Final spherical profile (bins of width dx/2 up to L/2)
  nb = nn
  allocate(prof(1:5, 1:nb))
  prof = 0.0D0
  associate(h => sub2_array(1)%hydro)
  do key=1, sub2_info%ntot
     if(sub2_ghostidx(key) /= 0) cycle
     x = (dble((/sub2_key1tox(key), sub2_key1toy(key), sub2_key1toz(key)/)) - 0.5D0)*dx - 0.5D0*L
     r = sqrt(sum(x**2))
     ib = int(r/(0.5D0*dx)) + 1
     if(ib > nb) cycle
     rho = h(key,1)
     v   = h(key,2:4)/rho
     vr  = sum(v*x)/max(r, 1.0D-30)
     ek  = 0.5D0*rho*sum(v**2)
     p   = (sub2_ramparam%gamma - 1.0D0)*(h(key,5) - ek)
     cs  = sqrt(sub2_ramparam%gamma*p/rho)
     prof(1,ib) = prof(1,ib) + 1.0D0
     prof(2,ib) = prof(2,ib) + r
     prof(3,ib) = prof(3,ib) + rho
     prof(4,ib) = prof(4,ib) + vr
     prof(5,ib) = prof(5,ib) + cs
  end do
  end associate
  open(newunit=ilp, file=trim(t10_outdir)//trim(tag)//'.prof', status='replace', action='write')
  write(ilp,'(a)') '# r/rB rho/rho_inf v_r/c_inf c_s/c_inf ncell'
  do ib=1, nb
     if(prof(1,ib) == 0.0D0) cycle
     write(ilp,'(4es16.8,i8)') prof(2,ib)/prof(1,ib)/rB, prof(3,ib)/prof(1,ib)/t10_rhoinf, &
         & prof(4,ib)/prof(1,ib)/t10_cinf, prof(5,ib)/prof(1,ib)/t10_cinf, nint(prof(1,ib))
  end do
  close(ilp)

  write(*,'(a,a,a,i3,a,i5,a,f8.2,a,f10.2,a)') ' TEST10: ', trim(tag), '  threads=', nthr, '  N=', nn, &
      & '  r_B/dx=', rB/dx, '  wall=', dble(c1 - c0)/dble(crate), ' s'
  write(*,*) 'TEST10: results in ', trim(t10_outdir)//trim(tag)

  call sub2_deinit()
#ifndef WITHOUTMPI
  call MPI_Finalize(ierr)
#endif

end program t10_run
