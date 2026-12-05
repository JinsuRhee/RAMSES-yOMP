!!-----
!! TEST ONLY (test4_livebc): kinematic test of the live boundary with a moving
!! companion (never ported).
!!
!!   Same stub and setup as t4l_solve ('sinks': host gas Plummer at the sink, a
!!   companion gas Plummer sphere), but the companion moves on a straight line
!!     x2(s) = [x0 + (x1 - x0) s/nstep] L,   s = fine step + sub-step fraction.
!!   Per fine step (as sub2_fine):
!!     RAMSES phi, uold, f and the RAMSES sink acceleration a_R for x2(n)
!!     (t4l_setfield, discrete solve), sub2_get_bccells, sub2_set_ghost_live (E at t^n).
!!   Per sub-step (t4m_nsub per fine step): the SUB2 density is the gas at x2(s)
!!   (prescribed: the gas is not evolved), one sub2_poisson from the previous phi
!!   (warm start). With t4m_eupdate the RAMSES field and E are rebuilt at every
!!   sub-step (ideal time interpolation of the boundary), to separate the lag of E.
!!   With sub2_bc_tinterp (default) E is extrapolated from the previous fine step
!!   at the sub-step time (sub2_tsub, sub2_dtlast set as by sub2_fine_compute and
!!   sub2_fine); eupdate needs sub2_bc_tinterp = .false.
!!   The sink is at rest: the frame update is not exercised here (unit check in
!!   t4l_solve), but a_R gives the frame acceleration RAMSES would apply.
!!
!!   Output (t4m_out), one line per solve:
!!     s, x2/L (3), V-cycles, egrad (rms |g - g_ana| over the box), e_box =
!!     |<g> - <g_ana>| (gas-mass weighted), e_rel = |(<g> - a_R) - (<g_ana> - a_true)|,
!!     |a_true|, |a_R|; accelerations in G M/L^2 (M = 1), a_true: pull of the
!!     companion gas on the sink (the host gas is centred on it).
!!
!!   Usage: ./t4l_move[_omp] namelist   (&SUB2_PARAMS, &TEST4_PARAMS, &TEST4M_PARAMS)
!!-----
program t4l_move
  use sub2_commons
  use t4l_commons
  use amr_commons, only: myid
  implicit none

  integer :: nstep = 60, nsub = 1
  real(sub2_dp), dimension(1:3) :: x0 = (/3.0D0, 0.2D0, 0.1D0/), x1 = (/-3.0D0, 0.2D0, 0.1D0/)
  logical :: eupdate = .false.
  character(len=256) :: outfile = 't4l_move.txt'
  namelist/test4m_params/nstep, nsub, x0, x1, eupdate, outfile

  integer :: ilun, ierr, is, isub, key, ix, iy, iz
  real(sub2_dp) :: s, u, rho, ph, w, wsum, egrad2, ncell, gxp, gxm, np_, nm_
  real(sub2_dp), dimension(1:3) :: r, g, ga, gm, gam, aR, atrue, dg
  character(len=256) :: nml

  call t4l_init()
  t4_verbose = .false.
  call get_command_argument(1, nml)
  open(newunit=ilun, file=trim(nml), status='old', action='read')
  read(ilun, nml=test4m_params, iostat=ierr)
  close(ilun)
  if(ierr /= 0 .or. nstep < 1 .or. nsub < 1 .or. trim(t4_case) /= 'sinks') then
     write(*,*) "TEST4M: need &TEST4M_PARAMS (nstep, nsub >= 1) and t4_case = 'sinks'"
     stop 1
  end if
  call sub2_init()
  call sub2_coarse()
  if(eupdate .and. sub2_bc_tinterp) then             !! known after sub2_init (namelist)
     write(*,*) 'TEST4M: eupdate needs sub2_bc_tinterp = .false.'
     stop 1
  end if
  u = 1.0D0/t4_L**2                                   !! G M / L^2, M = 1

  open(newunit=ilun, file=trim(outfile), status='replace', action='write')
  write(ilun,'(a)') '# s  x2/L(3)  vcycles  egrad  e_box  e_rel  |a_true|  |a_R|  <g>(3)  <g_x>(x>0)-<g_x>(x<0)   [G M/L^2]'

  do is=0, nstep-1
     do isub=0, nsub-1
        s = dble(is) + dble(isub)/dble(nsub)
        !! SUB2 density: the gas at x2(s) (interior cells); it is the grid state at
        !! the time of the boundary call, as in sub2_fine
        t4_x2 = (x0 + (x1 - x0)*s/dble(nstep))*t4_L
        do key=1, sub2_info%ntot
           if(.not. interior(key)) cycle
           call cell_r(key, r)
           sub2_array(1)%hydro(key,1) = t4l_gas_avg(r, sub2_info%dx)
        end do
        !! RAMSES side and E: at the fine step start, or at every sub-step (eupdate)
        if(isub == 0 .or. eupdate) then
           call t4l_setfield()
           aR = t4_asink
           call sub2_get_bccells()
           call sub2_set_ghost_live(1)
        end if
        sub2_tsub = dble(isub)/dble(nsub)            !! time since the fine step start (fine step = 1)
        !$omp parallel
        call sub2_poisson(1)
        !$omp end parallel

        !! Diagnostics against the analytic field at x2(s)
        gm = 0.0D0;  gam = 0.0D0;  wsum = 0.0D0;  egrad2 = 0.0D0;  ncell = 0.0D0
        gxp = 0.0D0;  gxm = 0.0D0;  np_ = 0.0D0;  nm_ = 0.0D0
        do key=1, sub2_info%ntot
           if(.not. interior(key)) cycle
           call cell_r(key, r)
           call t4l_field(r, ph, ga, rho)
           ix = sub2_key1tox(key);  iy = sub2_key1toy(key);  iz = sub2_key1toz(key)
           g(1) = -(sub2_array(1)%phi(sub2_keynto1(ix+1,iy,iz)) - sub2_array(1)%phi(sub2_keynto1(ix-1,iy,iz)))/(2.0D0*sub2_info%dx)
           g(2) = -(sub2_array(1)%phi(sub2_keynto1(ix,iy+1,iz)) - sub2_array(1)%phi(sub2_keynto1(ix,iy-1,iz)))/(2.0D0*sub2_info%dx)
           g(3) = -(sub2_array(1)%phi(sub2_keynto1(ix,iy,iz+1)) - sub2_array(1)%phi(sub2_keynto1(ix,iy,iz-1)))/(2.0D0*sub2_info%dx)
           !! analytic gradient by the same central difference (no discretisation bias)
           ga = -(/fd(r, 1), fd(r, 2), fd(r, 3)/)
           dg = g - ga
           egrad2 = egrad2 + sum(dg*dg);  ncell = ncell + 1.0D0
           w = sub2_array(1)%hydro(key,1)
           gm = gm + w*g;  gam = gam + w*ga;  wsum = wsum + w
           if(r(1) > 0.0D0) then
              gxp = gxp + g(1);  np_ = np_ + 1.0D0
           else
              gxm = gxm + g(1);  nm_ = nm_ + 1.0D0
           end if
        end do
        gm = gm/wsum;  gam = gam/wsum
        atrue = -t4_mg2*(0.0D0 - t4_x2)/(sum(t4_x2**2) + t4_ag2**2)**1.5D0
        write(ilun,'(f10.4,3f9.4,i5,10es14.6)') s, t4_x2/t4_L, sub2_pois_niter, sqrt(egrad2/ncell)/u, &
             & sqrt(sum((gm - gam)**2))/u, sqrt(sum(((gm - aR) - (gam - atrue))**2))/u, &
             & sqrt(sum(atrue**2))/u, sqrt(sum(aR**2))/u, gm/u, (gxp/np_ - gxm/nm_)/u
     end do
     sub2_dtlast = 1.0D0                             !! as sub2_fine: length of this fine step
  end do
  close(ilun)
  write(*,*) 'TEST4M: done, ', trim(outfile)
  call sub2_deinit()

contains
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

  !! central difference of the analytic potential along d at r (step dx)
  real(sub2_dp) function fd(rr, d)
    real(sub2_dp), dimension(1:3), intent(in) :: rr
    integer, intent(in) :: d
    real(sub2_dp), dimension(1:3) :: rp, rm, gg
    real(sub2_dp) :: pp, pm, rh
    rp = rr;  rm = rr
    rp(d) = rp(d) + sub2_info%dx;  rm(d) = rm(d) - sub2_info%dx
    call t4l_field(rp, pp, gg, rh)
    call t4l_field(rm, pm, gg, rh)
    fd = (pp - pm)/(2.0D0*sub2_info%dx)
  end function fd
end program t4l_move
