!!-----
!! TEST ONLY (test3_periodic): helpers on the SUB2 grid layout (compiled after
!! the SUB2 core, used by t3p_solve).
!!
!!   Cell centres relative to the grid centre: x_i = (i - 1/2) dx - L/2 (active
!!   dimensions; inactive ones: 0). The ghost cells (i = 0, N+1) get the same
!!   formula, i.e. the periodic continuation for the plane waves.
!!-----
!################################################################
!################################################################
!################################################################
!################################################################
!! Cell centre of key (relative to the grid centre; inactive components 0)
subroutine t3p_x(key, x)
  use sub2_commons
  implicit none
  integer, intent(in) :: key
  real(sub2_dp), dimension(1:3), intent(out) :: x
  integer :: m
  integer, dimension(1:3) :: idx

  idx = (/sub2_key1tox(key), sub2_key1toy(key), sub2_key1toz(key)/)
  x = 0.0D0
  do m=1, sub2_ndim
     x(m) = (dble(idx(m)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
  end do
end subroutine t3p_x
!################################################################
!################################################################
!################################################################
!################################################################
logical function t3p_interior(key)
  use sub2_commons
  implicit none
  integer, intent(in) :: key
  integer :: m
  integer, dimension(1:3) :: idx

  idx = (/sub2_key1tox(key), sub2_key1toy(key), sub2_key1toz(key)/)
  t3p_interior = .true.
  do m=1, sub2_ndim
     if(idx(m) < 1 .or. idx(m) > sub2_nn) t3p_interior = .false.
  end do
end function t3p_interior
!################################################################
!################################################################
!################################################################
!################################################################
!! Key of the neighbour of key in dimension m (1..sub2_ndim), direction s (+-1),
!! wrapped into the interior (periodic)
integer function t3p_nb(key, m, s)
  use sub2_commons
  implicit none
  integer, intent(in) :: key, m, s
  integer, dimension(1:3) :: idx

  idx = (/sub2_key1tox(key), sub2_key1toy(key), sub2_key1toz(key)/)
  idx(m) = modulo(idx(m) + s - 1, sub2_nn) + 1
  t3p_nb = sub2_keynto1(idx(1), idx(2), idx(3))
end function t3p_nb
!################################################################
!################################################################
!################################################################
!################################################################
!! Key of the interior cell that the ghost key stands for (periodic wrap)
integer function t3p_wrap(key)
  use sub2_commons
  implicit none
  integer, intent(in) :: key
  integer :: m
  integer, dimension(1:3) :: idx

  idx = (/sub2_key1tox(key), sub2_key1toy(key), sub2_key1toz(key)/)
  do m=1, sub2_ndim
     idx(m) = modulo(idx(m) - 1, sub2_nn) + 1
  end do
  t3p_wrap = sub2_keynto1(idx(1), idx(2), idx(3))
end function t3p_wrap
!################################################################
!################################################################
!################################################################
!################################################################
!! Density of the test at the cell centre of key
!!   modes  : rho0 + sum_j a_j cos(k_j.x + psi_j)
!!   plummer: rho0 + 3M/(4 pi a^3) (1 + r^2/a^2)^(-5/2), r to the nearest periodic
!!            image of the centre (in 3D; the d < 3 grids use the same profile
!!            along their active dimensions)
real(kind(1.0D0)) function t3p_rho(key)
  use sub2_commons
  use t3p_commons
  implicit none
  integer, intent(in) :: key
  integer :: j, m
  real(sub2_dp) :: L, a, r2, d
  real(sub2_dp), dimension(1:3) :: x, k

  call t3p_x(key, x)
  L = sub2_info%boxlen
  t3p_rho = t3_rho0
  if(trim(t3_case) == 'modes') then
     do j=1, t3_nmode
        call t3p_kvec(j, k)
        t3p_rho = t3p_rho + t3_amp(j)*cos(sum(k*x) + t3_psi(j))
     end do
  else
     a  = t3_pa*L
     r2 = 0.0D0
     do m=1, sub2_ndim
        d  = x(m) - t3_pxc(m)*L
        d  = d - L*anint(d/L)
        r2 = r2 + d*d
     end do
     t3p_rho = t3p_rho + 3.0D0*t3_pm/(4.0D0*acos(-1.0D0)*a**3)*(1.0D0 + r2/a**2)**(-2.5D0)
  end if
end function t3p_rho
!################################################################
!################################################################
!################################################################
!################################################################
!! Wave vector k_j = 2 pi n_j / L (active components only)
subroutine t3p_kvec(j, k)
  use sub2_commons
  use t3p_commons
  implicit none
  integer, intent(in) :: j
  real(sub2_dp), dimension(1:3), intent(out) :: k
  k = 0.0D0
  k(1:sub2_ndim) = 2.0D0*acos(-1.0D0)*dble(t3_n(1:sub2_ndim,j))/sub2_info%boxlen
end subroutine t3p_kvec
!################################################################
!################################################################
!################################################################
!################################################################
!! Reference solutions of the 'modes' case at the cell centre of key (G = factG)
!!   continuous : phi_a = sum_j c_j cos(th_j),  c_j = -4 pi G a_j / |k_j|^2
!!                g_a   = -grad phi_a = sum_j c_j k_j sin(th_j)
!!   discrete   : phi_d = sum_j d_j cos(th_j),  d_j = -4 pi G a_j / lam_j,
!!                lam_j = sum_m (4/dx^2) sin^2(k_jm dx/2)   (eigenvalue of the
!!                (2d+1)-point Laplacian; the exact solution of the discrete equation)
!!   th_j = k_j.x + psi_j. Modes with k_j = 0 only shift the mean and are skipped.
subroutine t3p_ref(key, phia, phid, ga)
  use sub2_commons
  use t3p_commons
  implicit none
  integer, intent(in) :: key
  real(sub2_dp), intent(out) :: phia, phid
  real(sub2_dp), dimension(1:3), intent(out) :: ga
  integer :: j, m
  real(sub2_dp) :: fpg, k2, lam, th, dx
  real(sub2_dp), dimension(1:3) :: x, k

  call t3p_x(key, x)
  fpg  = 4.0D0*acos(-1.0D0)*sub2_ramparam%factG
  dx   = sub2_info%dx
  phia = 0.0D0;  phid = 0.0D0;  ga = 0.0D0
  do j=1, t3_nmode
     call t3p_kvec(j, k)
     k2 = sum(k*k)
     if(k2 == 0.0D0) cycle
     lam = 0.0D0
     do m=1, sub2_ndim
        lam = lam + 4.0D0/dx**2*sin(0.5D0*k(m)*dx)**2
     end do
     th   = sum(k*x) + t3_psi(j)
     phia = phia - fpg*t3_amp(j)/k2*cos(th)
     phid = phid - fpg*t3_amp(j)/lam*cos(th)
     ga   = ga - fpg*t3_amp(j)/k2*k*sin(th)
  end do
end subroutine t3p_ref
