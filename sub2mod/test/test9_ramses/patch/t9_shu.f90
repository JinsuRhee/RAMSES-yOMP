!! TEST ONLY (test9_ramses): truncated collapsing singular isothermal sphere (Shu 1977;
!! Kang et al. 2025 App. A.1) around one SUB2 sink, RAMSES + SUB2 counterpart of test10
!! (t10_ambient = 'shu', t10_shu_rs > 0, sub2_debug_bc = 'isolated').
!!   &T9_SHU_PARAMS (namelist file): t9s_on, t9s_a (A > 2), t9s_ct0 (c t0 in units of the
!!   SUB2 grid length L = boxlen 2^-levelmax), t9s_rs (sphere radius in units of L/2),
!!   t9s_tamb (ambient / edge temperature), t9s_cs (c), t9s_x (sink position, a finest cell
!!   centre), t9s_nn (sampling of the host cell = sub2_nn).
!!   r <= R_s: Shu state at t0 (x = r/(c t0)); r > R_s: uniform ambient at rest with the
!!   pressure of the edge and t9s_tamb times its temperature.
!!   RAMSES (condinit): ambient everywhere; a cell that contains the host cube also holds
!!   the excess (Shu - ambient) of the sphere, summed over the t9s_nn^3 sub-cell centres of
!!   the host cube (the SUB2 cell centres), so the host cell mass = grid mass exactly.
!!   SUB2 (t9_shu_grid, once after the first sub2_coarse): grid cells and ghosts = the
!!   same analytic state at their centres (sink frame, sink at rest).
!!   The sink holds M0 = m0 c^3 t0/G (ic_sink written by reg/run_shu.sh).
!!   G = 1 (code units without cosmology).
module t9_shu
  use amr_parameters, only: dp
  implicit none
  logical  :: t9s_on = .false.
  real(dp) :: t9s_a = 2.2d0, t9s_ct0 = 0.015625d0, t9s_rs = 1.0d0, t9s_tamb = 100.0d0, t9s_cs = 1.0d0
  real(dp), dimension(1:3) :: t9s_x = 0.5d0
  integer  :: t9s_nn = 64
  namelist/t9_shu_params/t9s_on, t9s_a, t9s_ct0, t9s_rs, t9s_tamb, t9s_cs, t9s_x, t9s_nn

  logical  :: t9s_ready = .false., t9s_griddone = .false.
  integer, parameter :: shu_n = 60000
  real(dp), parameter :: shu_lxmax = log(1.0d3), shu_lxmin = log(1.0d-4)
  real(dp) :: shu_h, shu_m0 = 0.0d0, shu_t0 = 0.0d0, shu_mass0 = 0.0d0, shu_l = 0.0d0, shu_rs = 0.0d0
  real(dp), dimension(0:shu_n) :: shu_v, shu_a, shu_m
  real(dp), dimension(1:5) :: shu_uamb = 0.0d0, shu_uex = 0.0d0   !! ambient state, excess of the sphere (mass, momentum, energy)

contains

  subroutine shu_rhs(lx, y, dy)
    real(dp), intent(in) :: lx, y(2)
    real(dp), intent(out) :: dy(2)
    real(dp) :: x, w, d
    x = exp(lx); w = x - y(1); d = w*w - 1.0d0
    dy(1) = x*(y(2)*w - 2.0d0/x)*w/d
    dy(2) = x*(y(2) - 2.0d0*w/x)*w*y(2)/d
  end subroutine shu_rhs

  subroutine shu_eval(x, v, a)
    real(dp), intent(in) :: x
    real(dp), intent(out) :: v, a
    real(dp) :: s, w
    integer :: i
    s = (log(x) - shu_lxmax)/shu_h
    s = min(max(s, 0.0d0), dble(shu_n) - 1.0d-9)
    i = int(s); w = s - dble(i)
    v = (1.0d0 - w)*shu_v(i) + w*shu_v(i+1)
    a = (1.0d0 - w)*shu_a(i) + w*shu_a(i+1)
  end subroutine shu_eval

  !! conservative state at xv (relative to the sink) at t0; ambient beyond R_s
  subroutine shu_state(xv, gam, u)
    real(dp), intent(in) :: xv(3), gam
    real(dp), intent(out) :: u(5)
    real(dp) :: r, v, a, rho, ur, c
    c = t9s_cs
    r = sqrt(sum(xv**2))
    if(r > shu_rs) then
       u = shu_uamb
       return
    end if
    r = max(r, 1.0d-6*shu_rs)
    call shu_eval(r/(c*shu_t0), v, a)
    rho = a/(4.0d0*acos(-1.0d0)*shu_t0*shu_t0)
    ur  = c*v
    u(1)   = rho
    u(2:4) = rho*ur*xv/r
    u(5)   = rho*c*c/(gam*(gam - 1.0d0)) + 0.5d0*rho*ur*ur
  end subroutine shu_state

  !! read &T9_SHU_PARAMS, build the table, ambient and excess (once)
  subroutine t9_shu_init()
    use amr_commons, only: namelist_file, myid
    use amr_parameters, only: boxlen, nlevelmax
    use hydro_parameters, only: gamma
    integer :: ilun, ierr, i, j, k
    real(dp) :: y(2), k1(2), k2(2), k3(2), k4(2), lx, x, xv(3), dxs, u(5), ue(5)
    if(t9s_ready) return
    t9s_ready = .true.
    open(newunit=ilun, file=trim(namelist_file), status='old', action='read', iostat=ierr)
    if(ierr == 0) then
       read(ilun, nml=t9_shu_params, iostat=ierr)
       close(ilun)
    end if
    if(.not. t9s_on) return
    if(t9s_a <= 2.0d0 .or. t9s_ct0 <= 0.0d0 .or. t9s_rs <= 0.0d0 .or. t9s_tamb <= 0.0d0) then
       if(myid == 1) write(*,*) 'T9_SHU: needs t9s_a > 2, t9s_ct0 > 0, t9s_rs > 0, t9s_tamb > 0'
       stop
    end if
    !! similarity solution, RK4 in ln x from x = 1e3 inwards
    shu_h = (shu_lxmin - shu_lxmax)/dble(shu_n)
    x = exp(shu_lxmax)
    y = (/-(t9s_a - 2.0d0)/x, t9s_a/x**2/)
    shu_v(0) = y(1); shu_a(0) = y(2); shu_m(0) = x*x*y(2)*(x - y(1))
    lx = shu_lxmax
    do i=1, shu_n
       call shu_rhs(lx, y, k1)
       call shu_rhs(lx + 0.5d0*shu_h, y + 0.5d0*shu_h*k1, k2)
       call shu_rhs(lx + 0.5d0*shu_h, y + 0.5d0*shu_h*k2, k3)
       call shu_rhs(lx + shu_h, y + shu_h*k3, k4)
       y  = y + shu_h/6.0d0*(k1 + 2.0d0*k2 + 2.0d0*k3 + k4)
       lx = lx + shu_h
       x  = exp(lx)
       shu_v(i) = y(1); shu_a(i) = y(2); shu_m(i) = x*x*y(2)*(x - y(1))
    end do
    shu_m0    = shu_m(shu_n)
    shu_l     = boxlen*0.5d0**nlevelmax
    shu_t0    = t9s_ct0*shu_l/t9s_cs
    shu_mass0 = shu_m0*t9s_cs**3*shu_t0
    shu_rs    = t9s_rs*0.5d0*shu_l
    !! ambient: pressure of the edge, t9s_tamb times its temperature
    shu_uamb = 0.0d0
    call shu_state((/shu_rs, 0.0d0, 0.0d0/), gamma, u)
    shu_uamb(1) = u(1)/t9s_tamb
    shu_uamb(5) = u(1)*t9s_cs**2/(gamma*(gamma - 1.0d0))
    !! excess of the sphere over the host cube, at the SUB2 cell centres
    dxs = shu_l/dble(t9s_nn)
    shu_uex = 0.0d0
    do k=1, t9s_nn
       do j=1, t9s_nn
          do i=1, t9s_nn
             xv = (dble((/i, j, k/)) - 0.5d0)*dxs - 0.5d0*shu_l
             call shu_state(xv, gamma, ue)
             shu_uex = shu_uex + (ue - shu_uamb)*dxs**3
          end do
       end do
    end do
    if(myid == 1) then
       write(*,'(a,f8.3,a,f10.5,a,es12.4,a,es12.4,a,es12.4)') ' T9_SHU: A =', t9s_a, '  m0 =', shu_m0, &
           & '  t0 =', shu_t0, '  M0 =', shu_mass0, '  L =', shu_l
       write(*,'(a,es12.4,a,es12.4,a,es12.4)') ' T9_SHU: R_s =', shu_rs, '  M_excess(sphere) =', shu_uex(1), &
           & '  rho_amb =', shu_uamb(1)
    end if
  end subroutine t9_shu_init

  !! RAMSES cell (centre xc, size dx): ambient, plus the sphere excess if it contains the host cube
  subroutine t9_shu_cell(xc, dx, u)
    real(dp), intent(in) :: xc(3), dx
    real(dp), intent(out) :: u(5)
    u = shu_uamb
    if(all(abs(xc - t9s_x) < 0.5d0*dx)) u = u + shu_uex/dx**3
  end subroutine t9_shu_cell

  !! once, after the first sub2_coarse: grid cells and ghosts = analytic state
  subroutine t9_shu_grid()
    use sub2_commons
    use hydro_parameters, only: gamma
    integer :: sind, key
    real(dp) :: xv(3), u(5), L, dx
    if(.not. t9s_on .or. t9s_griddone) return
    if(.not. allocated(sub2_array)) return
    if(sub2_info%indend < 1) return
    t9s_griddone = .true.
    L  = sub2_info%boxlen
    dx = sub2_info%dx
    do sind=1, sub2_info%indend
       associate(h => sub2_array(sind)%hydro)
       do key=1, sub2_info%ntot
          xv = (dble((/sub2_key1tox(key), sub2_key1toy(key), sub2_key1toz(key)/)) - 0.5d0)*dx - 0.5d0*L
          call shu_state(xv, gamma, u)
          h(key,1:5) = u
       end do
       end associate
       sub2_array(sind)%mass_tot = shu_uex(1) + shu_uamb(1)*L**3
    end do
    write(*,'(a,i4)') ' T9_SHU: grid set to the analytic state, grids =', sub2_info%indend
  end subroutine t9_shu_grid

end module t9_shu
