!!-----
!! TEST ONLY (test1_gravity): helpers on the SUB2 grid layout (compiled after
!! the SUB2 core, used by t1g_ic and t1g_solve).
!!-----
!################################################################
!################################################################
!################################################################
!################################################################
!! Plummer model (G = factG)
!!   rho(r) = 3 M / (4 pi a^3) (1 + r^2/a^2)^(-5/2),   phi(r) = -G M / sqrt(r^2 + a^2)
!! r2 of a cell centre from the grid centre (active dimensions only)
real(kind(1.0D0)) function t1g_r2(key)
  use sub2_commons
  implicit none
  integer, intent(in) :: key
  integer :: m
  integer, dimension(1:3) :: idx
  real(sub2_dp) :: x

  idx = (/sub2_key1tox(key), sub2_key1toy(key), sub2_key1toz(key)/)
  t1g_r2 = 0.0D0
  do m=1, sub2_ndim
     x = (dble(idx(m)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
     t1g_r2 = t1g_r2 + x*x
  end do
end function t1g_r2

logical function t1g_interior(key)
  use sub2_commons
  implicit none
  integer, intent(in) :: key
  integer :: m
  integer, dimension(1:3) :: idx

  idx = (/sub2_key1tox(key), sub2_key1toy(key), sub2_key1toz(key)/)
  t1g_interior = .true.
  do m=1, sub2_ndim
     if(idx(m) < 1 .or. idx(m) > sub2_nn) t1g_interior = .false.
  end do
end function t1g_interior
