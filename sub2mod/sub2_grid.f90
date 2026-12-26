!!-----
!! SUB2 grid routines: everything that depends on the data type of
!! sub2_array (sub2_gridtype, defined in sub2_commons.f90).
!!
!! When a component is added to / removed from sub2_gridtype, update
!! every routine in this file:
!!   sub2_allocate_array   : allocatable components
!!   sub2_deallocate_array : allocatable components
!!   sub2_move_array       : allocatable AND scalar components
!!   sub2_write_array      : allocatable AND scalar components (restart file)
!!   sub2_array_buflen     : size of one entry as a flat buffer (restart read)
!!   sub2_read_array       : same record order as sub2_write_array
!!   sub2_unpack_array     : flat buffer -> sub2_array(sind)
!!   sub2_write_aux, sub2_acc_pack/unpack : state records of the restart grid file
!!   sub2_set_ic           : hydro variable layout (initial distribution)
!!   sub2_ramses_to_hydro  : hydro variable layout (RAMSES cell -> sub2 cell)
!!   sub2_set_ghost_live   : hydro variable layout (live ghost cells)
!!   sub2_boundary, sub2_courant : hydro variable layout (sub2_fine_compute.f90)
!!   sub2_kick, sub2_poisson : hydro variable layout (sub2_fine_potential.f90)
!!
!! Never copy an entry with sub2_array(dst) = sub2_array(src):
!! intrinsic assignment deep-copies the allocatable components.
!!-----
!################################################################
!################################################################
!################################################################
!################################################################
!! Allocate the grid data of sub2_array(sind)
subroutine sub2_allocate_array(sind)
    use sub2_commons
    implicit none

    integer :: sind
    real(sub2_dp), dimension(1:sub2_naccv) :: a0

    allocate(sub2_array(sind)%hydro(1:sub2_info%ntot, 1:sub2_nhydro))
    allocate(sub2_array(sind)%phi(1:sub2_info%ntot))
    if(sub2_bc_issplit) then
        allocate(sub2_array(sind)%phiext(1:sub2_nghost))
        allocate(sub2_array(sind)%phiprev(1:sub2_nghost), sub2_array(sind)%phidot(1:sub2_nghost))
        sub2_array(sind)%phiext  = 0.0D0
        sub2_array(sind)%phiprev = 0.0D0
        sub2_array(sind)%phidot  = 0.0D0
    end if
    sub2_array(sind)%eprev_ok = .false.
    if(sub2_bc_islive) then
        allocate(sub2_array(sind)%gslope(1:sub2_nghost, 1:sub2_nhydro, 1:sub2_ndim))
        allocate(sub2_array(sind)%bflux(1:sub2_nghost, 1:sub2_nhydro))
        sub2_array(sind)%gslope = 0.0D0
        sub2_array(sind)%bflux  = 0.0D0
        if(sub2_active) then
            allocate(sub2_array(sind)%bstate(1:sub2_nghost, 1:sub2_nhydro))
            sub2_array(sind)%bstate = 0.0D0
        end if
        allocate(sub2_array(sind)%gq(1:sub2_nghost, 1:sub2_nhydro))
        allocate(sub2_array(sind)%gqdot(1:sub2_nghost, 1:sub2_nhydro))
        sub2_array(sind)%gq    = 0.0D0
        sub2_array(sind)%gqdot = 0.0D0
        if(sub2_active .and. sub2_bc_deplete > 0.0D0 .and. sub2_bc_mode /= sub2_bc_live1) then
            allocate(sub2_array(sind)%gdon(1:sub2_nghost), sub2_array(sind)%gvn(1:sub2_nghost))
            allocate(sub2_array(sind)%gscl(1:sub2_nghost), sub2_array(sind)%ghyd0(1:sub2_nghost, 1:sub2_nhydro))
            sub2_array(sind)%gdon  = 0
            sub2_array(sind)%gvn   = 0.0D0
            sub2_array(sind)%gscl  = 1.0D0
            sub2_array(sind)%ghyd0 = 0.0D0
            sub2_array(sind)%dep_m = 0.0D0
        end if
    end if
    sub2_array(sind)%gprev_ok  = .false.
    sub2_array(sind)%gdot_on   = .false.
    sub2_array(sind)%vframe    = 0.0D0
    sub2_array(sind)%vframe_ok = .false.          !! set by sub2_set_ic or the first sub2_frame_update
    a0 = 0.0D0                                    !! accretion: nothing accreted, kernel width unknown
    call sub2_acc_unpack(sind, a0)

end subroutine sub2_allocate_array
!################################################################
!################################################################
!################################################################
!################################################################
!! Deallocate the grid data of sub2_array(sind)
subroutine sub2_deallocate_array(sind)
    use sub2_commons
    implicit none

    integer :: sind

    if(allocated(sub2_array(sind)%hydro)) deallocate(sub2_array(sind)%hydro)
    if(allocated(sub2_array(sind)%phi)) deallocate(sub2_array(sind)%phi)
    if(allocated(sub2_array(sind)%phiext)) deallocate(sub2_array(sind)%phiext)
    if(allocated(sub2_array(sind)%phiprev)) deallocate(sub2_array(sind)%phiprev)
    if(allocated(sub2_array(sind)%phidot)) deallocate(sub2_array(sind)%phidot)
    if(allocated(sub2_array(sind)%gslope)) deallocate(sub2_array(sind)%gslope)
    if(allocated(sub2_array(sind)%bflux)) deallocate(sub2_array(sind)%bflux)
    if(allocated(sub2_array(sind)%bstate)) deallocate(sub2_array(sind)%bstate)
    if(allocated(sub2_array(sind)%gq)) deallocate(sub2_array(sind)%gq)
    if(allocated(sub2_array(sind)%gqdot)) deallocate(sub2_array(sind)%gqdot)
    if(allocated(sub2_array(sind)%gdon)) deallocate(sub2_array(sind)%gdon)
    if(allocated(sub2_array(sind)%gvn)) deallocate(sub2_array(sind)%gvn)
    if(allocated(sub2_array(sind)%gscl)) deallocate(sub2_array(sind)%gscl)
    if(allocated(sub2_array(sind)%ghyd0)) deallocate(sub2_array(sind)%ghyd0)

end subroutine sub2_deallocate_array
!################################################################
!################################################################
!################################################################
!################################################################
!! Move sub2_array(src) into sub2_array(dst) without copying the grid data.
!!   Allocatable components are moved with move_alloc (dst is deallocated first),
!!   scalar components are assigned. src is left with unallocated components.
subroutine sub2_move_array(src, dst)
    use sub2_commons
    implicit none

    integer :: src, dst
    real(sub2_dp), dimension(1:sub2_naccv) :: a

    !! allocatable components
    call move_alloc(sub2_array(src)%hydro, sub2_array(dst)%hydro)
    call move_alloc(sub2_array(src)%phi,   sub2_array(dst)%phi)
    if(allocated(sub2_array(src)%phiext)) then
        call move_alloc(sub2_array(src)%phiext, sub2_array(dst)%phiext)
        call move_alloc(sub2_array(src)%phiprev, sub2_array(dst)%phiprev)
        call move_alloc(sub2_array(src)%phidot, sub2_array(dst)%phidot)
    else
        if(allocated(sub2_array(dst)%phiext)) deallocate(sub2_array(dst)%phiext)
        if(allocated(sub2_array(dst)%phiprev)) deallocate(sub2_array(dst)%phiprev)
        if(allocated(sub2_array(dst)%phidot)) deallocate(sub2_array(dst)%phidot)
    end if

    if(allocated(sub2_array(src)%gslope)) then
        call move_alloc(sub2_array(src)%gslope, sub2_array(dst)%gslope)
        call move_alloc(sub2_array(src)%bflux, sub2_array(dst)%bflux)
        if(allocated(sub2_array(src)%bstate)) then
            call move_alloc(sub2_array(src)%bstate, sub2_array(dst)%bstate)
        else if(allocated(sub2_array(dst)%bstate)) then
            deallocate(sub2_array(dst)%bstate)
        end if
        call move_alloc(sub2_array(src)%gq, sub2_array(dst)%gq)
        call move_alloc(sub2_array(src)%gqdot, sub2_array(dst)%gqdot)
    else
        if(allocated(sub2_array(dst)%gslope)) deallocate(sub2_array(dst)%gslope)
        if(allocated(sub2_array(dst)%bflux)) deallocate(sub2_array(dst)%bflux)
        if(allocated(sub2_array(dst)%bstate)) deallocate(sub2_array(dst)%bstate)
        if(allocated(sub2_array(dst)%gq)) deallocate(sub2_array(dst)%gq)
        if(allocated(sub2_array(dst)%gqdot)) deallocate(sub2_array(dst)%gqdot)
    end if
    if(allocated(sub2_array(src)%gdon)) then
        call move_alloc(sub2_array(src)%gdon, sub2_array(dst)%gdon)
        call move_alloc(sub2_array(src)%gvn, sub2_array(dst)%gvn)
        call move_alloc(sub2_array(src)%gscl, sub2_array(dst)%gscl)
        call move_alloc(sub2_array(src)%ghyd0, sub2_array(dst)%ghyd0)
    else
        if(allocated(sub2_array(dst)%gdon)) deallocate(sub2_array(dst)%gdon)
        if(allocated(sub2_array(dst)%gvn)) deallocate(sub2_array(dst)%gvn)
        if(allocated(sub2_array(dst)%gscl)) deallocate(sub2_array(dst)%gscl)
        if(allocated(sub2_array(dst)%ghyd0)) deallocate(sub2_array(dst)%ghyd0)
    end if
    sub2_array(dst)%dep_m = sub2_array(src)%dep_m

    !! scalar components
    sub2_array(dst)%sink_ind  = sub2_array(src)%sink_ind
    sub2_array(dst)%sink_id   = sub2_array(src)%sink_id
    sub2_array(dst)%sink_mass = sub2_array(src)%sink_mass
    sub2_array(dst)%mass_tot  = sub2_array(src)%mass_tot
    sub2_array(dst)%vframe    = sub2_array(src)%vframe
    sub2_array(dst)%vframe_ok = sub2_array(src)%vframe_ok
    sub2_array(dst)%eprev_ok  = sub2_array(src)%eprev_ok
    sub2_array(dst)%gprev_ok  = sub2_array(src)%gprev_ok
    sub2_array(dst)%gdot_on   = sub2_array(src)%gdot_on
    call sub2_acc_pack(src, a)
    call sub2_acc_unpack(dst, a)

end subroutine sub2_move_array
!################################################################
!################################################################
!################################################################
!################################################################
!! Write sub2_array(sind) to an opened unformatted (sequential) unit.
!!   One record per scalar and per variable of the grid arrays, so that a
!!   single variable can be read without reading the whole grid.
!!   The reader (sub2_restart_read) must follow exactly the same order.
subroutine sub2_write_array(ilun, sind)
    use sub2_commons
    implicit none

    integer :: ilun, sind
    integer :: ivar

    !! scalar components (sink_ind is not written: rebuilt by sub2_coarse)
    write(ilun) sub2_array(sind)%sink_id
    write(ilun) sub2_array(sind)%sink_mass
    write(ilun) sub2_array(sind)%mass_tot

    !! allocatable components
    do ivar=1, sub2_nhydro
        write(ilun) sub2_array(sind)%hydro(:,ivar)
    end do
    write(ilun) sub2_array(sind)%phi

end subroutine sub2_write_array
!################################################################
!################################################################
!################################################################
!################################################################
!! Size of one sub2_array entry as a flat real buffer (restart distribution):
!!   [sink_id, sink_mass, mass_tot, hydro(:,1), ..., hydro(:,sub2_nhydro), phi(:),
!!    vframe(1:3), vframe_ok, eprev_ok, phiprev(1:sub2_nghost),
!!    gprev_ok, gq(1:sub2_nghost, 1:sub2_nhydro), accretion state(1:sub2_naccv)]
!!   The last part (state of the frame, of the time extrapolation of E and of
!!   the live ghosts, and of the accretion) comes from the sub2_write_aux records
!!   (sub2_write_aux); flags and accretion state 0 if it is missing.
integer function sub2_array_buflen()
    use sub2_commons
    implicit none

    sub2_array_buflen = 3 + sub2_info%ntot*(sub2_nhydro + 1) + 5 + sub2_nghost + 1 + sub2_nghost*sub2_nhydro + sub2_naccv

end function sub2_array_buflen
!################################################################
!################################################################
!################################################################
!################################################################
!! Read one entry written by sub2_write_array into a flat buffer
!! (layout of sub2_array_buflen). Same record order as sub2_write_array.
subroutine sub2_read_array(ilun, buf, nbuf)
    use sub2_commons
    implicit none

    integer, intent(in) :: ilun, nbuf
    real(sub2_dp), dimension(1:nbuf), intent(out) :: buf

    integer :: ivar, ip, id

    !! scalar components
    read(ilun) id
    buf(1) = dble(id)
    read(ilun) buf(2)
    read(ilun) buf(3)

    !! allocatable components
    ip = 3
    do ivar=1, sub2_nhydro
        read(ilun) buf(ip+1:ip+sub2_info%ntot)
        ip = ip + sub2_info%ntot
    end do
    read(ilun) buf(ip+1:ip+sub2_info%ntot)

end subroutine sub2_read_array
!################################################################
!################################################################
!################################################################
!################################################################
!! Flat buffer (layout of sub2_array_buflen) -> sub2_array(sind)
!!   The entry must be allocated (sub2_allocate_array).
!!   sink_ind is not stored: set by the next sub2_coarse.
subroutine sub2_unpack_array(sind, buf, nbuf)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind, nbuf
    real(sub2_dp), dimension(1:nbuf), intent(in) :: buf

    integer :: ivar, ip

    sub2_array(sind)%sink_ind  = 0
    sub2_array(sind)%sink_id   = nint(buf(1))
    sub2_array(sind)%sink_mass = buf(2)
    sub2_array(sind)%mass_tot  = buf(3)

    ip = 3
    do ivar=1, sub2_nhydro
        sub2_array(sind)%hydro(:,ivar) = buf(ip+1:ip+sub2_info%ntot)
        ip = ip + sub2_info%ntot
    end do
    sub2_array(sind)%phi(:) = buf(ip+1:ip+sub2_info%ntot)
    ip = ip + sub2_info%ntot

    !! frame and time extrapolation of E (sub2_write_aux records)
    sub2_array(sind)%vframe    = buf(ip+1:ip+3)
    sub2_array(sind)%vframe_ok = buf(ip+4) > 0.5D0
    sub2_array(sind)%eprev_ok  = buf(ip+5) > 0.5D0 .and. allocated(sub2_array(sind)%phiprev)
    if(allocated(sub2_array(sind)%phiprev)) sub2_array(sind)%phiprev = buf(ip+6:ip+5+sub2_nghost)
    ip = ip + 5 + sub2_nghost

    !! time extrapolation of the live ghosts (sub2_write_aux records)
    sub2_array(sind)%gdot_on  = .false.
    sub2_array(sind)%gprev_ok = buf(ip+1) > 0.5D0 .and. allocated(sub2_array(sind)%gq)
    if(allocated(sub2_array(sind)%gq)) then
        sub2_array(sind)%gq    = reshape(buf(ip+2:ip+1+sub2_nghost*sub2_nhydro), (/sub2_nghost, sub2_nhydro/))
        sub2_array(sind)%gqdot = 0.0D0
    end if
    ip = ip + 1 + sub2_nghost*sub2_nhydro

    !! accretion state (sub2_write_aux records)
    call sub2_acc_unpack(sind, buf(ip+1:ip+sub2_naccv))

end subroutine sub2_unpack_array
!################################################################
!################################################################
!################################################################
!################################################################
!! Write the state of sub2_array(sind) that is not in sub2_write_array to the
!! restart grid file, after the grid records (frame velocity, E and live ghost state of the previous
!! fine step):
!!   sink_id | vframe(1:3), vframe_ok, eprev_ok | phiprev(1:sub2_nghost)
!!           | gprev_ok | gq(1:sub2_nghost, 1:sub2_nhydro) | accretion state(1:sub2_naccv)
subroutine sub2_write_aux(ilun, sind)
    use sub2_commons
    implicit none

    integer :: ilun, sind
    real(sub2_dp), dimension(1:sub2_naccv) :: a
    real(sub2_dp), dimension(1:5) :: v
    real(sub2_dp), dimension(1:max(sub2_nghost,1)) :: pp
    real(sub2_dp), dimension(1:max(sub2_nghost,1), 1:sub2_nhydro) :: gg

    v(1:3) = sub2_array(sind)%vframe
    v(4) = merge(1.0D0, 0.0D0, sub2_array(sind)%vframe_ok)
    v(5) = merge(1.0D0, 0.0D0, sub2_array(sind)%eprev_ok)
    pp = 0.0D0
    if(allocated(sub2_array(sind)%phiprev)) pp(1:sub2_nghost) = sub2_array(sind)%phiprev
    gg = 0.0D0
    if(allocated(sub2_array(sind)%gq)) gg(1:sub2_nghost,:) = sub2_array(sind)%gq
    write(ilun) sub2_array(sind)%sink_id
    write(ilun) v
    write(ilun) pp
    write(ilun) merge(1.0D0, 0.0D0, sub2_array(sind)%gprev_ok)
    write(ilun) gg(1:sub2_nghost,:)
    call sub2_acc_pack(sind, a)
    write(ilun) a

end subroutine sub2_write_aux
!################################################################
!################################################################
!################################################################
!################################################################
!! Accretion state of sub2_array(sind) <-> flat array (restart, move):
!!   acc_m, acc_p(1:3), acc_mdot, acc_rho, acc_c2, acc_v2, acc_r2k, acc_dmstep, acc_mdotstep,
!!   acc_dmbin(1:nb), ic_fix + 2 ic_fill, fb_ewait, fb_esave, fb_ejet, fb_mjet, fb_du(1:5 nb), fb_mdef,
!!   acc_dpbin(1:3 nb)   (nb = sub2_nbin; sub2_naccv = 17 + 9 nb)
subroutine sub2_acc_pack(sind, a)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind
    real(sub2_dp), dimension(1:sub2_naccv), intent(out) :: a

    associate(g => sub2_array(sind))
    a = (/g%acc_m, g%acc_p(1), g%acc_p(2), g%acc_p(3), g%acc_mdot, g%acc_rho, g%acc_c2, g%acc_v2, g%acc_r2k, &
        & g%acc_dmstep, g%acc_mdotstep, g%acc_dmbin, merge(1.0D0, 0.0D0, g%ic_fix) + merge(2.0D0, 0.0D0, g%ic_fill), &
        & g%fb_ewait, g%fb_esave, g%fb_ejet, g%fb_mjet, reshape(g%fb_du, (/5*sub2_nbin/)), g%fb_mdef, &
        & reshape(g%acc_dpbin, (/3*sub2_nbin/))/)
    end associate

end subroutine sub2_acc_pack
subroutine sub2_acc_unpack(sind, a)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind
    real(sub2_dp), dimension(1:sub2_naccv), intent(in) :: a

    integer :: i0

    associate(g => sub2_array(sind))
    g%acc_m    = a(1)
    g%acc_p    = a(2:4)
    g%acc_mdot = a(5)
    g%acc_rho  = a(6)
    g%acc_c2   = a(7)
    g%acc_v2   = a(8)
    g%acc_r2k  = a(9)
    g%acc_dmstep = a(10)
    g%acc_mdotstep = a(11)
    g%acc_dmbin    = a(12:11+sub2_nbin)
    i0 = 11 + sub2_nbin
    g%ic_fix       = mod(nint(a(i0+1)), 2) == 1
    g%ic_fill      = nint(a(i0+1)) >= 2
    g%fb_ewait     = a(i0+2)
    g%fb_esave     = a(i0+3)
    g%fb_ejet      = a(i0+4)
    g%fb_mjet      = a(i0+5)
    g%fb_du        = reshape(a(i0+6:i0+5+5*sub2_nbin), (/5, sub2_nbin/))
    i0 = i0 + 5 + 5*sub2_nbin
    g%fb_mdef      = a(i0+1)
    g%acc_dpbin    = reshape(a(i0+2:i0+1+3*sub2_nbin), (/3, sub2_nbin/))
    end associate

end subroutine sub2_acc_unpack
!################################################################
!################################################################
!################################################################
!################################################################
!! Initial gas distribution of sub2_array(sind) from the host cell of sink sinkind.
!!   hydro = conservative variables per volume:
!!     hydro(:,1)                 rho
!!     hydro(:,2:sub2_ndim+1)     rho*v (sub2_ndim components)
!!     hydro(:,sub2_ndim+2)       E = rho*e + rho*v^2/2
!!
!!   Sink rest frame: v = v_host - v_sink (sub2_sinkarray%sink_vel).
!!   Mass is distributed with a weight w (sub2_ic_type), velocity v and specific
!!   internal energy e are the host cell values:
!!     rho_i = rho_host * w_i/<w>    (<w>: mean over interior cells)
!!     rho*v = rho_i * v,   E = rho_i * (e + v^2/2)
!!   -> mean rho, rho*v, E over the interior = host cell values in the sink
!!      frame (exact), and the pressure is never negative.
!!   sub2_ndim < 3: velocity components beyond sub2_ndim are dropped and E is
!!   rebuilt from e (their kinetic energy is not turned into heat).
!!   Ghost cells get the same formula (placeholder until the boundary routine
!!   fills them). phi = 0 (set by the Poisson solver). mass_tot = interior mass.
!!   sub2_ic_fill = 'recon' (live boundary): this fill is a placeholder too; the
!!   interior is filled again from the RAMSES cells of the box lattice once they are
!!   all at the SUB2 level (ic_fill, sub2_set_ghost_live).
subroutine sub2_set_ic(sind, sinkind)
    use sub2_commons
    implicit none

    integer :: sind, sinkind

    !! Local variables
    integer :: key, idim
    real(sub2_dp) :: rho_host, eint, wnorm, vol, mass, rho, ekin_sp
    real(sub2_dp), dimension(1:3) :: vel
    real(sub2_dp), external :: sub2_ic_weight, sub2_ic_wnorm
    logical, external :: sub2_is_interior

    !! Host cell primitive quantities
    rho_host = sub2_sinkarray(sinkind)%cell_u(1)
    vel(1:3) = sub2_sinkarray(sinkind)%cell_u(2:4)/rho_host
    eint     = (sub2_sinkarray(sinkind)%cell_u(5) - 0.5D0*rho_host*sum(vel(1:3)**2))/rho_host
    eint     = max(eint, 0.0D0)                         !! round-off guard (frame independent)

    !! Sink rest frame: velocity relative to the sink
    vel(1:3) = vel(1:3) - sub2_sinkarray(sinkind)%sink_vel(1:3)
    sub2_array(sind)%vframe    = sub2_sinkarray(sinkind)%sink_vel(1:3)
    sub2_array(sind)%vframe_ok = .true.
    sub2_array(sind)%ic_fix    = sub2_active          !! matched to the RAMSES cells later
    sub2_array(sind)%ic_fill   = sub2_bc_islive .and. trim(sub2_ic_fill) == 'recon'
    ekin_sp  = 0.5D0*sum(vel(1:sub2_ndim)**2)           !! specific kinetic energy of the kept components

    !! Normalization: <w> over the interior cells = 1
    wnorm = sub2_ic_wnorm()

    !! Fill (interior + ghost)
    vol  = sub2_info%dx**sub2_ndim
    mass = 0.0D0
    !$omp parallel do private(key,idim,rho) reduction(+:mass) schedule(static)
    do key=1, sub2_info%ntot
        rho = rho_host*sub2_ic_weight(key)*wnorm
        sub2_array(sind)%hydro(key,1) = rho
        do idim=1, sub2_ndim
            sub2_array(sind)%hydro(key,1+idim) = rho*vel(idim)
        end do
        sub2_array(sind)%hydro(key,sub2_ndim+2) = rho*(eint + ekin_sp)
        if(sub2_is_interior(key)) mass = mass + rho*vol
    end do
    !$omp end parallel do

    sub2_array(sind)%phi      = 0.0D0
    sub2_array(sind)%mass_tot = mass

end subroutine sub2_set_ic
!! Mass weight of cell key in a new grid (sub2_ic_type): 1, or (1 + r^2/rc^2)^(-alpha)
real(kind(1.0D0)) function sub2_ic_weight(key)
    use sub2_commons
    implicit none
    integer, intent(in) :: key
    select case(sub2_ic_type)
    case(1)
        sub2_ic_weight = (1.0D0 + sub2_dist2(key)/(sub2_ic_rc*sub2_info%boxlen)**2)**(-sub2_ic_alpha)
    case default
        sub2_ic_weight = 1.0D0
    end select
end function sub2_ic_weight
!! 1/<w> over the interior cells (sub2_ic_weight)
real(kind(1.0D0)) function sub2_ic_wnorm()
    use sub2_commons
    implicit none
    integer :: key
    real(sub2_dp) :: wsum
    real(sub2_dp), external :: sub2_ic_weight
    logical, external :: sub2_is_interior
    sub2_ic_wnorm = 1.0D0
    if(sub2_ic_type == 0) return
    wsum = 0.0D0
    !$omp parallel do private(key) reduction(+:wsum) schedule(static)
    do key=1, sub2_info%ntot
        if(sub2_is_interior(key)) wsum = wsum + sub2_ic_weight(key)
    end do
    !$omp end parallel do
    sub2_ic_wnorm = dble(sub2_nn)**sub2_ndim/wsum
end function sub2_ic_wnorm
!! .true. if cell key is an interior cell (not a ghost cell)
logical function sub2_is_interior(key)
    use sub2_commons
    implicit none
    integer, intent(in) :: key
    sub2_is_interior = sub2_key1tox(key) >= 1 .and. sub2_key1tox(key) <= sub2_nn .and. &
                     & sub2_key1toy(key) >= 1 .and. sub2_key1toy(key) <= sub2_nn .and. &
                     & sub2_key1toz(key) >= 1 .and. sub2_key1toz(key) <= sub2_nn
end function sub2_is_interior
!! .true. when the RAMSES records kb0:kb1 that overlap the box are all at the SUB2 level
!! (sub2_ic_match, the 'recon' fill of sub2_set_ghost_live)
logical function sub2_ic_ready(kb0, kb1)
    use sub2_commons
    implicit none
    integer, intent(in) :: kb0, kb1
    integer :: kb, d
    real(sub2_dp) :: hl, vol, ov
    hl = 0.5D0*sub2_info%boxlen
    sub2_ic_ready = .true.
    do kb=kb0, kb1
        vol = 1.0D0
        do d=1, 3
            ov  = min(sub2_bc(sub2_bc_x+d-1, kb) + 0.5D0*sub2_bc(sub2_bc_dx, kb), hl) &
                & - max(sub2_bc(sub2_bc_x+d-1, kb) - 0.5D0*sub2_bc(sub2_bc_dx, kb), -hl)
            vol = vol*max(ov, 0.0D0)
        end do
        if(vol <= 1.0D-12*sub2_info%boxlen**3) cycle
        if(nint(sub2_bc(sub2_bc_lev, kb)) < sub2_lev) then
            sub2_ic_ready = .false.
            return
        end if
    end do
end function sub2_ic_ready
!################################################################
!################################################################
!################################################################
!################################################################
!! Active mode (sub2_active): match the mass of a new grid to the RAMSES cells it
!! covers, once, at the start of a fine step (sub2_set_ghost_live, before the
!! potential boundary uses the grid mass).
!!   sub2_set_ic fills the grid from the host cell when the grid is created; RAMSES
!!   may refine that cell afterwards (sink_refine, AMR), and the refined cells hold
!!   another split of the parent mass. The transport exchange keeps the difference
!!   of every RAMSES cell constant, so it is removed here, per RAMSES cell b of the
!!   box lattice: M_R(b) = sum over the overlapping records in b of the mass of the
!!   covered part, V(cell ^ box) rho(centroid of cell ^ box) with the linear density
!!   rho_c + g_c . (x - x_c)/L of the record (g = rsl: the limited slopes of the
!!   'recon' fill, 0 = uniform, the only split RAMSES itself knows; rho kept in
!!   [0.1 rho_c, rho_c L^3/V] as the positivity of the ghost reconstruction), M_S(b) the grid mass in
!!   b with the split of sub2_sync_collect (sub2_lsplit). Every interior cell is
!!   scaled by s_c = sum_b w_b(c) s_b (velocity and specific energy unchanged), the
!!   s_b found by a fixed-point iteration (cells across a RAMSES face couple
!!   neighbouring b) until M_S(b) = M_R(b) to 1e-12. A b the box covers by less than one
!!   grid cell in some dimension (a sliver: a sink just off a cell centre) holds only
!!   parts of grid cells and cannot be matched on its own: it keeps s_b = 1 (its
!!   difference, at most the sliver mass, stays constant). s_b is kept in [1/2, 2].
!!   Waits (ic_fix kept) while an overlapping cell is coarser than the SUB2 level.
subroutine sub2_ic_match(sind, kb0, kb1, rsl)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind, kb0, kb1
    real(sub2_dp), dimension(1:3, kb0:kb1), intent(in) :: rsl     !! density slopes of the records (per cell width)
    integer, parameter :: nb = sub2_nbin
    integer :: kb, d, key, it, ic, k, j, nw, b
    integer, dimension(1:3) :: o, rl
    integer, dimension(1:sub2_nn,1:3) :: lb
    real(sub2_dp), dimension(1:sub2_nn,1:3) :: lw0
    real(sub2_dp), dimension(1:sub2_npl,1:3) :: pf
    integer, dimension(1:8) :: bw
    real(sub2_dp), dimension(1:8) :: ww
    real(sub2_dp) :: lf, hl, ov, vol, err, sc, mrt, mst, lo, hi, rc, rcov
    real(sub2_dp), parameter :: posfrac = 0.1D0         !! as reconstruct (sub2_set_ghost_live)
    real(sub2_dp), dimension(1:3) :: xk
    real(sub2_dp), dimension(1:nb) :: mr, ms, sb
    real(sub2_dp), dimension(0:sub2_nl-1,1:3) :: nside
    logical, dimension(1:nb) :: ctl
    integer, external :: sub2_sink_entry
    logical, external :: sub2_ic_ready
    character(len=160) :: msg

    if(.not. sub2_ic_ready(kb0, kb1)) return                       !! not refined yet: later
    lf = sub2_info%boxlen
    hl = 0.5D0*lf
    k  = sub2_sink_entry(sind)
    if(k == 0) return
    call sub2_box_lattice(sub2_sinkarray(k)%sink_pos, o, pf)
    nside = 0.0D0
    do d=1, 3
        do ic=1, sub2_nn
            call sub2_lsplit((dble(ic) - 0.5D0)*sub2_info%dx - hl, pf(:,d), lb(ic,d), lw0(ic,d))
            nside(lb(ic,d),d) = nside(lb(ic,d),d) + lw0(ic,d)
            if(lw0(ic,d) < 1.0D0) nside(lb(ic,d)+1,d) = nside(lb(ic,d)+1,d) + 1.0D0 - lw0(ic,d)
        end do
    end do
    !! a lattice cell the box covers by less than one grid cell in some dimension holds
    !! only parts of grid cells: its own s_b hardly changes its mass (the iteration
    !! diverges), so it is not matched and keeps s_b = 1
    do b=1, nb
        ctl(b) = all((/nside(sub2_binr(b,1),1), nside(sub2_binr(b,2),2), nside(sub2_binr(b,3),3)/) >= 1.0D0)
    end do

    !! RAMSES mass of the covered part per lattice cell
    mr = 0.0D0
    do kb=kb0, kb1
        xk = sub2_bc(sub2_bc_x:sub2_bc_x+2, kb)
        rc = sub2_bc(sub2_bc_u, kb)
        vol  = 1.0D0
        rcov = rc
        do d=1, 3
            lo   = max(xk(d) - 0.5D0*sub2_bc(sub2_bc_dx, kb), -hl)
            hi   = min(xk(d) + 0.5D0*sub2_bc(sub2_bc_dx, kb), hl)
            ov   = hi - lo
            vol  = vol*max(ov, 0.0D0)
            rcov = rcov + rsl(d,kb)*(0.5D0*(lo + hi) - xk(d))/sub2_bc(sub2_bc_dx, kb)
        end do
        if(vol <= 1.0D-12*lf**3) cycle
        rcov = min(max(rcov, posfrac*rc), rc*sub2_bc(sub2_bc_dx, kb)**3/vol)
        do d=1, 3
            rl(d) = min(max(sub2_rof(xk(d), pf(:,d)), 0), sub2_nl-1)
        end do
        b = sub2_bin(rl)
        mr(b) = mr(b) + rcov*vol
    end do
    sub2_array(sind)%ic_fix = .false.

    !! fixed point: s_b <- s_b M_R(b)/M_S(b; s), s_b kept in [1/2, 2]
    sb = 1.0D0
    do it=1, 500
        call binmass(ms)
        err = 0.0D0
        do b=1, nb
            if(.not. ctl(b) .or. ms(b) <= 0.0D0 .or. mr(b) <= 0.0D0) cycle
            err   = max(err, abs(mr(b)/ms(b) - 1.0D0))
            sb(b) = min(max(sb(b)*mr(b)/ms(b), 0.5D0), 2.0D0)
        end do
        if(err < 1.0D-12) exit
    end do
    mst = sum(ms, mask=mr > 0.0D0)
    mrt = sum(mr, mask=ms > 0.0D0)

    !$omp parallel do private(key,bw,ww,nw,j,sc) schedule(static)
    do key=1, sub2_info%ntot
        call weights(key, bw, ww, nw)
        if(nw == 0) cycle
        sc = 0.0D0
        do j=1, nw
            sc = sc + ww(j)*sb(bw(j))
        end do
        sub2_array(sind)%hydro(key,1:sub2_nhydro) = sc*sub2_array(sind)%hydro(key,1:sub2_nhydro)
    end do
    !$omp end parallel do
    if(sub2_debug .or. maxval(abs(sb - 1.0D0)) > 1.0D-10 .or. err >= 1.0D-12) then
        write(msg,'(a,i8,a,2es11.3,a,i4,a,es9.2)') 'sink', sub2_array(sind)%sink_id, &
            & ': grid mass matched per RAMSES cell, s_b - 1 in', minval(sb) - 1.0D0, maxval(sb) - 1.0D0, &
            & ', iterations', it, ', residual', err
        call sub2_log(trim(msg), 'sub2_ic_match')
    end if

contains
    !! grid mass per lattice cell with the scale sb applied
    subroutine binmass(mb)
        real(sub2_dp), dimension(1:nb), intent(out) :: mb
        integer :: kk, jj, n8
        integer, dimension(1:8) :: b8
        real(sub2_dp), dimension(1:8) :: w8
        real(sub2_dp) :: s8
        mb = 0.0D0
        !$omp parallel do private(kk,b8,w8,n8,jj,s8) reduction(+:mb) schedule(static)
        do kk=1, sub2_info%ntot
            call weights(kk, b8, w8, n8)
            if(n8 == 0) cycle
            s8 = 0.0D0
            do jj=1, n8
                s8 = s8 + w8(jj)*sb(b8(jj))
            end do
            do jj=1, n8
                mb(b8(jj)) = mb(b8(jj)) + w8(jj)*s8*sub2_array(sind)%hydro(kk,1)
            end do
        end do
        !$omp end parallel do
        mb = mb*sub2_info%dx**3
    end subroutine binmass

    !! lattice cells (bins) of grid cell kk and the part of the cell in each
    subroutine weights(kk, bw8, ww8, n8)
        integer, intent(in) :: kk
        integer, dimension(1:8), intent(out) :: bw8
        real(sub2_dp), dimension(1:8), intent(out) :: ww8
        integer, intent(out) :: n8
        integer :: ix, iy, iz, c1, c2, c3
        real(sub2_dp) :: wa, wb, wc
        n8 = 0
        ix = sub2_key1tox(kk);  iy = sub2_key1toy(kk);  iz = sub2_key1toz(kk)
        if(ix < 1 .or. ix > sub2_nn .or. iy < 1 .or. iy > sub2_nn .or. iz < 1 .or. iz > sub2_nn) return
        do c3=0, 1
            wc = merge(lw0(iz,3), 1.0D0 - lw0(iz,3), c3 == 0)
            if(wc <= 0.0D0) cycle
            do c2=0, 1
                wb = merge(lw0(iy,2), 1.0D0 - lw0(iy,2), c2 == 0)
                if(wb <= 0.0D0) cycle
                do c1=0, 1
                    wa = merge(lw0(ix,1), 1.0D0 - lw0(ix,1), c1 == 0)
                    if(wa <= 0.0D0) cycle
                    n8 = n8 + 1
                    bw8(n8) = sub2_bin((/lb(ix,1)+c1, lb(iy,2)+c2, lb(iz,3)+c3/))
                    ww8(n8) = wa*wb*wc
                end do
            end do
        end do
    end subroutine weights
end subroutine sub2_ic_match
!################################################################
!################################################################
!################################################################
!################################################################
!! RAMSES cell (lab frame) -> sub2 conservative variables (sink rest frame)
!!   u(1:5)  : rho, rho*vx, rho*vy, rho*vz, E    (RAMSES uold, lab frame)
!!   vs(1:3) : sink velocity
!!   h       : rho, rho*v'(1:sub2_ndim), E' with v' = v - vs
!!   Specific internal energy e is frame independent and kept; velocity
!!   components beyond sub2_ndim are dropped and E' is rebuilt from e
!!   (same convention as sub2_set_ic).
subroutine sub2_ramses_to_hydro(u, vs, h)
    use sub2_commons
    implicit none

    real(sub2_dp), dimension(1:sub2_ncellvar), intent(in) :: u
    real(sub2_dp), dimension(1:3), intent(in) :: vs
    real(sub2_dp), dimension(1:sub2_nhydro), intent(out) :: h

    integer :: idim
    real(sub2_dp) :: rho, eint
    real(sub2_dp), dimension(1:3) :: vel

    rho  = u(1)
    vel  = u(2:4)/rho
    eint = max((u(5) - 0.5D0*rho*sum(vel**2))/rho, 0.0D0)
    vel  = vel - vs

    h(1) = rho
    do idim=1, sub2_ndim
        h(1+idim) = rho*vel(idim)
    end do
    h(sub2_ndim+2) = rho*(eint + 0.5D0*sum(vel(1:sub2_ndim)**2))

end subroutine sub2_ramses_to_hydro
!################################################################
!################################################################
!################################################################
!################################################################
!! Follow the sink frame (live boundary modes, once per fine step)
!!   The grid velocities are relative to the sink, v' = v - v_frame. RAMSES changes
!!   the sink velocity during its fine step (gravity of the cloud, drag, accretion,
!!   the coarse-step reset, mergers); the grid gas keeps its velocity in the
!!   simulation frame, so v' changes by -(v_sink - v_frame):
!!     (rho v')  <-  (rho v') - rho dv,   E <- E + [ |rho v'_new|^2 - |rho v'_old|^2 ] / (2 rho)
!!   (internal energy unchanged). This is the fictitious force -a_sink, with a_sink
!!   the acceleration RAMSES gives the sink (option (a)); the gravity kick uses the
!!   full -grad phi, whose external part comes from the live boundary.
!!   isolated / periodic grids (no external field) are not shifted.
!!   A grid without a known frame (restart) takes the current sink velocity.
subroutine sub2_frame_update(sind)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind

    integer :: key, idim, ie
    real(sub2_dp) :: rho, mold, mnew
    real(sub2_dp), dimension(1:3) :: vs, dv

    vs = sub2_sinkarray(sub2_array(sind)%sink_ind)%sink_vel
    if(.not. sub2_array(sind)%vframe_ok) then
        sub2_array(sind)%vframe    = vs
        sub2_array(sind)%vframe_ok = .true.
        return
    end if
    dv = vs - sub2_array(sind)%vframe
    sub2_array(sind)%vframe = vs
    if(all(dv(1:sub2_ndim) == 0.0D0)) return

    ie = sub2_ndim + 2
    !$omp parallel do private(key,idim,rho,mold,mnew) schedule(static)
    do key=1, sub2_info%ntot
        rho = sub2_array(sind)%hydro(key,1)
        do idim=1, sub2_ndim
            mold = sub2_array(sind)%hydro(key,1+idim)
            mnew = mold - rho*dv(idim)
            sub2_array(sind)%hydro(key,ie)     = sub2_array(sind)%hydro(key,ie) + 0.5D0*(mnew**2 - mold**2)/rho
            sub2_array(sind)%hydro(key,1+idim) = mnew
        end do
    end do
    !$omp end parallel do

end subroutine sub2_frame_update
!################################################################
!################################################################
!################################################################
!################################################################
!! Live ghost cells of sub2_array(sind) from the RAMSES cells around its sink
!! (sub2_bc records of this grid, set by sub2_get_bccells).
!!
!!   Hydro: the RAMSES leaf cell that contains the ghost centre (cell rule
!!   (xlo, xhi]), velocities converted to the sink rest frame (sub2_ramses_to_hydro).
!!     livebc1          : injection (the cell value; first order, gslope = 0)
!!     lattice modes    : with sub2_slope_type > 0, limited linear reconstruction
!!                        in primitive variables (reconstruct): slopes from
!!                        the two lattice neighbours per dimension (the limiter of
!!                        sub2_godunov), ghost = value at its centre, gslope = slope
!!                        per SUB2 cell width (used by the MUSCL step at the boundary)
!!   bflux and gslope are reset here (bflux: fluxes through the boundary faces
!!   accumulated by sub2_godunov during the fine step).
!!   New grid (ic_fill, sub2_ic_fill = 'recon'): once the RAMSES cells overlapping the
!!   box are all at the SUB2 level, the interior cells are filled from the record that
!!   holds their centre, linear in (rho, v', P) with limited slopes and the cell averages
!!   of mass, momentum and energy kept (fill_slopes; the cell value with livebc1), times
!!   the sub2_ic_type weight; then (active mode, ic_fix) sub2_ic_match with the density
!!   slopes of the fill.
!!
!!   Potential (Dirichlet boundary of the Poisson solver), sub2_bc_mode:
!!     livebc1 : phi_c - f_c . (r - r_c) of the cell that contains r
!!               (exact for a linear phi; error (r-r_c).T.(r-r_c)/2, T = Hessian)
!!     livebc2 : triquadratic Lagrange interpolation of the 3^3 finest-cell
!!               centres around the nearest one (exact for a quadratic phi,
!!               e.g. a tidal field; error O(L^3))
!!     livebc3 : tricubic Lagrange interpolation of the 4^3 finest-cell centres
!!               that bracket r (exact for a cubic phi; error O(L^4))
!!     splitbc2: E = triquadratic interpolation of (RAMSES phi - S_R), stored in
!!     splitbc3:     phiext (tricubic for splitbc3); S_R = RAMSES's own potential
!!               of the grid mass (sub2_split_self). The ghost phi is set by
!!               sub2_poisson at every solve: E + gas multipole + point-mass sink.
!!     sinkbc2/3: as splitbc2/3 with S_R = sink cloud only (the grid gas stays
!!               in E); ghost phi = E + point-mass sink.
!!     massbc2/3: as splitbc2/3 with the overlapping cells removed whole from E
!!               and their part outside the box added back (sub2_split_prism).
!!   livebc2/3, splitbc2/3, sinkbc2/3: the records form a lattice of finest cells of size L = sub2 box
!!   (coarser RAMSES cells split into virtual cells by sub2_get_bccells), which
!!   is indexed here by m = nint((x - x_ref)/L) and used for both the hydro
!!   injection and the interpolation.
!!   Called once per fine step. During the sub-steps the potential (split modes,
!!   E) and the hydro state (all live modes) are extrapolated in time from the
!!   previous fine step when sub2_bc_tinterp (sub2_poisson, sub2_ghost_state):
!!     gq    = ghost state in primitive variables with lab-frame velocities
!!             (rho, v + v_sink, P), independent of the change of the sink frame
!!     gqdot = (gq - gq of the previous fine step)/sub2_dtlast
!!   gslope is not extrapolated.
subroutine sub2_set_ghost_live(sind)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind

    !! Local variables
    integer :: n, key, kb, kb0, kb1, nmiss, ifound, d, ns, a, b, c, kr, nbe, nmiss_v, nvirt_p
    logical :: ldot
    real(sub2_dp), dimension(1:5) :: qg
    character(len=128) :: msg
    integer, dimension(1:3) :: m, mlo, mhi, m0, nsd
    integer, dimension(:,:,:), allocatable :: lat
    real(sub2_dp) :: half, lf, t, ph
    real(sub2_dp), dimension(1:3) :: r, vs, xref
    real(sub2_dp), dimension(1:4,1:3) :: w
    real(sub2_dp), dimension(1:sub2_nhydro) :: h
    real(sub2_dp), dimension(:), allocatable :: pv          !! phi at the records (minus S_R for splitbc, sinkbc)
    real(sub2_dp), dimension(1:5,1:3) :: slo
    real(sub2_dp), dimension(:,:), allocatable :: rsl       !! density slopes of the records (sub2_ic_match)
    real(sub2_dp), dimension(:,:,:), allocatable :: csl     !! primitive slopes of the records (new grid)
    real(sub2_dp), dimension(:,:), allocatable :: qcs       !! primitive centre states of the records (new grid)
    logical :: lsl                                          !! new grid: fill with slopes
    logical :: lready
    logical, external :: sub2_ic_ready

    kb0 = sub2_bc_off(sind) + 1
    kb1 = sub2_bc_off(sind+1)
    vs  = sub2_sinkarray(sub2_array(sind)%sink_ind)%sink_vel
    nmiss = 0;  nmiss_v = 0
    !! boundary fluxes of the fine step start from 0; ghost slopes 0 unless set below
    if(allocated(sub2_array(sind)%bflux)) sub2_array(sind)%bflux = 0.0D0
    if(allocated(sub2_array(sind)%bstate)) sub2_array(sind)%bstate = 0.0D0
    if(allocated(sub2_array(sind)%gslope)) sub2_array(sind)%gslope = 0.0D0
    if(kb1 < kb0) then
        call sub2_log('no RAMSES cells received for this grid', 'sub2_set_ghost_live')
        call sub2_cleanstop()
    end if
    lready = .false.
    if(sub2_array(sind)%ic_fill .or. sub2_array(sind)%ic_fix) lready = sub2_ic_ready(kb0, kb1)

    !! cooling: metallicity of the grid, averaged over the RAMSES cells overlapping the box
    !! with the mass of grid gas each holds: the covered volume times the cell density, or
    !! with sub2_restrict_wt = 'mass' the grid mass M_S,b of the cell from the last sync
    !! (cells matched by their absolute lattice index; volume if none matches)
    if(sub2_ramparam%cooling) then
        call cool_metal()
    end if

    if(sub2_bc_mode == sub2_bc_live1) then
        !! new grid: interior from the RAMSES cells (cell values), then its mass to theirs
        call new_grid()

        !$omp parallel do private(n,key,r,kb,ifound,half,h) reduction(+:nmiss) schedule(static)
        do n=1, sub2_nghost
            key = sub2_ghostkey(n)
            call ghost_r(key, r)

            !! Injection: RAMSES cell containing r
            ifound = 0
            do kb=kb0, kb1
                half = 0.5D0*sub2_bc(sub2_bc_dx, kb)
                if(all(r >  sub2_bc(sub2_bc_x:sub2_bc_x+2, kb) - half .and. &
                     & r <= sub2_bc(sub2_bc_x:sub2_bc_x+2, kb) + half)) then
                    ifound = kb
                    exit
                end if
            end do
            if(ifound == 0) then
                nmiss = nmiss + 1
                cycle
            end if

            call sub2_ramses_to_hydro(sub2_bc(sub2_bc_u:sub2_bc_u+sub2_ncellvar-1, ifound), vs, h)
            sub2_array(sind)%hydro(key, 1:sub2_nhydro) = h

            !! Potential, second order from the RAMSES force: phi_c - f_c . (r - r_c)
            sub2_array(sind)%phi(key) = sub2_bc(sub2_bc_phi, ifound) &
                & - sum(sub2_bc(sub2_bc_f:sub2_bc_f+2, ifound)*(r - sub2_bc(sub2_bc_x:sub2_bc_x+2, ifound)))
        end do
        !$omp end parallel do

    else
        !!----- livebc2/3, splitbc2/3, sinkbc2/3: lattice of the cells of the SUB2 level,
        !!      lat(m) = record index
        lf   = sub2_info%lcell
        xref = sub2_bc(sub2_bc_x:sub2_bc_x+2, kb0)
        mlo = huge(1);  mhi = -huge(1)
        do kb=kb0, kb1
            m   = nint((sub2_bc(sub2_bc_x:sub2_bc_x+2, kb) - xref)/lf)
            mlo = min(mlo, m);  mhi = max(mhi, m)
        end do
        allocate(lat(mlo(1):mhi(1), mlo(2):mhi(2), mlo(3):mhi(3)))
        lat = 0
        do kb=kb0, kb1
            m = nint((sub2_bc(sub2_bc_x:sub2_bc_x+2, kb) - xref)/lf)
            if(lat(m(1),m(2),m(3)) /= 0 .or. abs(sub2_bc(sub2_bc_dx, kb) - lf) > 1.0D-6*lf) nmiss = nmiss + 1
            lat(m(1),m(2),m(3)) = kb
        end do
        if(nmiss > 0) then
            call sub2_log('RAMSES cells do not form a lattice of the SUB2 level', 'sub2_set_ghost_live')
            call sub2_cleanstop()
        end if

        !! new grid: interior from the reconstruction of the RAMSES cells (cell averages
        !! of mass, momentum and energy kept); active mode: its mass to that of the covered RAMSES cells with the same linear
        !! density (before the potential boundary uses the grid mass)
        call new_grid()

        !! Stencil size per dimension (1 in the inactive dimensions)
        ns  = 3
        if(sub2_bc_mode == sub2_bc_live3 .or. sub2_bc_mode == sub2_bc_split3 .or. &
           & sub2_bc_mode == sub2_bc_sink3 .or. sub2_bc_mode == sub2_bc_mass3) ns = 4
        nsd = 1
        nsd(1:sub2_ndim) = ns

        !! Values to interpolate: RAMSES phi (livebc2/3), RAMSES phi - S_R (splitbc2/3, sinkbc2/3)
        !! massbc: warn when prism cells are virtual (coarser than the finest level).
        !! Such a cell carries the mean density of its coarse cell and a potential from
        !! the coarse solve; it is kept as a prism (its mass is what RAMSES knows). The
        !! potential near the box is then limited by the coarse RAMSES level, which
        !! no boundary treatment recovers (test 4): the run should keep the cells within
        !! ~2 L of the sink at the finest level. Logged once (every time in debug mode)
        !! when a cell of A or of the first layer around it is virtual.
        nbe = 0
        if(sub2_bc_cellmass) then
            nbe = sub2_bc_massnb
            nvirt_p = 0
            do kb=kb0, kb1
                if(nint(sub2_bc(sub2_bc_lev, kb)) >= sub2_lev) cycle
                t = maxval(abs(sub2_bc(sub2_bc_x:sub2_bc_x+2, kb))) &
                    & - (0.5D0*sub2_info%boxlen + 0.5D0*lf)                       !! gap to the box (max norm)
                if(t < (1.0D0 - 1.0D-9)*lf) nvirt_p = nvirt_p + 1           !! A or the first layer of B
                if(t < 0.0D0) nmiss_v = nmiss_v + 1                          !! overlapping cell is virtual
            end do
            if(nvirt_p > 0) then
                sub2_nwarn_bc = sub2_nwarn_bc + 1
                if(sub2_debug .or. sub2_nwarn_bc == 1) then
                    write(msg,'(a,i4,a,i4,a)') 'coarse RAMSES cells next to the grid:', nvirt_p, &
                        & ' virtual cells within one cell width (', nmiss_v, ' overlapping the grid)'
                    call sub2_log(trim(msg), 'sub2_set_ghost_live')
                end if
            end if
        end if

        allocate(pv(kb0:kb1))
        pv = sub2_bc(sub2_bc_phi, kb0:kb1)
        if(sub2_bc_issplit) call sub2_split_self(sind, kb0, kb1, xref, pv, nbe)

        !$omp parallel do private(n,key,r,m,m0,d,t,w,ph,a,b,c,kr,h,slo) reduction(+:nmiss) schedule(static)
        do n=1, sub2_nghost
            key = sub2_ghostkey(n)
            call ghost_r(key, r)

            !! Hydro injection: the cell (c - L/2, c + L/2] that contains r
            m = ceiling((r - xref)/lf - 0.5D0)
            if(any(m < mlo) .or. any(m > mhi)) then
                nmiss = nmiss + 1
                cycle
            end if
            kr = lat(m(1),m(2),m(3))
            if(kr == 0) then
                nmiss = nmiss + 1
                cycle
            end if
            call sub2_ramses_to_hydro(sub2_bc(sub2_bc_u:sub2_bc_u+sub2_ncellvar-1, kr), vs, h)
            !! MUSCL: limited slopes of the primitive variables from the neighbouring
            !! RAMSES cells; the ghost value is the linear reconstruction at its centre
            !! and gslope the slope per SUB2 cell width (sub2_godunov)
            if(sub2_slope_type > 0) then
                call reconstruct(kr, m, r, h, slo)
                sub2_array(sind)%gslope(n, 1:sub2_nhydro, 1:sub2_ndim) = slo(1:sub2_nhydro, 1:sub2_ndim)*sub2_info%dx/lf
            end if
            if(sub2_bc_atm) call ghost_atm(n, r, h)
            sub2_array(sind)%hydro(key, 1:sub2_nhydro) = h

            !! Stencil start m0 and Lagrange weights w(1:ns, d) at t = (r - x_m0)/L - offset
            w = 0.0D0
            do d=1, 3
                if(d > sub2_ndim) then
                    m0(d)  = m(d)                      !! inactive: the cell holding the sink
                    w(1,d) = 1.0D0
                else if(ns == 3) then
                    m0(d) = nint((r(d) - xref(d))/lf) - 1
                    t     = (r(d) - xref(d))/lf - dble(m0(d) + 1)          !! nodes -1, 0, 1
                    w(1,d) = 0.5D0*t*(t - 1.0D0)
                    w(2,d) = 1.0D0 - t*t
                    w(3,d) = 0.5D0*t*(t + 1.0D0)
                else
                    m0(d) = floor((r(d) - xref(d))/lf) - 1
                    t     = (r(d) - xref(d))/lf - dble(m0(d) + 1)          !! nodes -1, 0, 1, 2
                    w(1,d) = -t*(t - 1.0D0)*(t - 2.0D0)/6.0D0
                    w(2,d) =  (t + 1.0D0)*(t - 1.0D0)*(t - 2.0D0)/2.0D0
                    w(3,d) = -(t + 1.0D0)*t*(t - 2.0D0)/2.0D0
                    w(4,d) =  (t + 1.0D0)*t*(t - 1.0D0)/6.0D0
                end if
            end do
            if(any(m0 < mlo) .or. any(m0 + nsd - 1 > mhi)) then
                nmiss = nmiss + 1
                cycle
            end if

            ph = 0.0D0
            do c=1, nsd(3)
                do b=1, nsd(2)
                    do a=1, nsd(1)
                        kr = lat(m0(1)+a-1, m0(2)+b-1, m0(3)+c-1)
                        if(kr == 0) then
                            nmiss = nmiss + 1
                            ph = 0.0D0
                            exit
                        end if
                        ph = ph + w(a,1)*w(b,2)*w(c,3)*pv(kr)
                    end do
                end do
            end do
            if(sub2_bc_issplit) then
                sub2_array(sind)%phiext(n) = ph         !! E; phi_self is added by sub2_poisson
            else
                sub2_array(sind)%phi(key) = ph
            end if
        end do
        !$omp end parallel do
        if(sub2_bc_cellmass) call sub2_split_prism(sind, kb0, kb1, nbe)
        if(sub2_bc_splitgas .and. sub2_mp_exact .and. sub2_ndim == 3) call sub2_pg_selfexact(sind)

        !! Time extrapolation of E during the fine step: dE/dt from the previous fine
        !! step (0 for a new grid, after a restart, or without a previous step length)
        if(sub2_bc_issplit .and. sub2_bc_tinterp) then
            if(sub2_array(sind)%eprev_ok .and. sub2_dtlast > 0.0D0) then
                sub2_array(sind)%phidot = (sub2_array(sind)%phiext - sub2_array(sind)%phiprev)/sub2_dtlast
            else
                sub2_array(sind)%phidot = 0.0D0
            end if
            sub2_array(sind)%phiprev  = sub2_array(sind)%phiext
            sub2_array(sind)%eprev_ok = .true.
        end if
        !! Active mode, ghost depletion: donor cells of the face ghosts and their masses
        if(allocated(sub2_array(sind)%gdon)) call deplete_setup()
        deallocate(lat, pv)
    end if

    if(nmiss > 0) then
        call sub2_log('ghost cell or stencil outside the received RAMSES cells', 'sub2_set_ghost_live')
        call sub2_cleanstop()
    end if

    !! Time extrapolation of the ghost hydro state during the fine step
    sub2_array(sind)%gdot_on = .false.
    if(sub2_bc_tinterp) then
        ldot = sub2_array(sind)%gprev_ok .and. sub2_dtlast > 0.0D0
        !$omp parallel do private(n,qg) schedule(static)
        do n=1, sub2_nghost
            call labprim(sub2_array(sind)%hydro(sub2_ghostkey(n), 1:sub2_nhydro), qg)
            if(ldot) then
                sub2_array(sind)%gqdot(n,:) = (qg(1:sub2_nhydro) - sub2_array(sind)%gq(n,:))/sub2_dtlast
            else
                sub2_array(sind)%gqdot(n,:) = 0.0D0
            end if
            sub2_array(sind)%gq(n,:) = qg(1:sub2_nhydro)
        end do
        !$omp end parallel do
        sub2_array(sind)%gdot_on  = ldot
        sub2_array(sind)%gprev_ok = .true.
    end if

contains
    !! Conservative (sink frame) -> primitive with lab-frame velocity (rho, v + vs, P),
    !! floors of sub2_godunov
    subroutine labprim(hh, qq)
        real(sub2_dp), dimension(1:sub2_nhydro), intent(in) :: hh
        real(sub2_dp), dimension(1:5), intent(out) :: qq
        integer :: dd, ie
        real(sub2_dp) :: ek
        ie = sub2_ndim + 2
        qq = 0.0D0
        qq(1) = max(hh(1), sub2_ramparam%smallr)
        ek = 0.0D0
        do dd=1, sub2_ndim
            ek = ek + hh(1+dd)**2
            qq(1+dd) = hh(1+dd)/qq(1) + vs(dd)
        end do
        qq(ie) = max((sub2_ramparam%gamma - 1.0D0)*(hh(ie) - 0.5D0*ek/qq(1)), &
            & qq(1)*sub2_ramparam%smallp)
    end subroutine labprim

    !! Linear reconstruction of the RAMSES cells at rr (centre of a ghost or of an
    !! interior cell relative to the sink) in record kr0 (lattice index mm): hh in (the
    !! cell value, sink frame), reconstructed out; slo = limited slopes of the primitive
    !! variables per RAMSES cell width (0 where a neighbour is missing, scaled by the
    !! positivity limit)
    subroutine reconstruct(kr0, mm, rr, hh, slo)
        integer, intent(in) :: kr0
        integer, dimension(1:3), intent(in) :: mm
        real(sub2_dp), dimension(1:3), intent(in) :: rr
        real(sub2_dp), dimension(1:sub2_nhydro), intent(inout) :: hh
        real(sub2_dp), dimension(1:5,1:3), intent(out) :: slo
        real(sub2_dp), dimension(1:5) :: q0, qm, qp, sl, hx, q0w
        integer, dimension(1:3) :: mn
        integer :: dd, iv, km, kp, nv, ie
        real(sub2_dp) :: off, a, b, gm1, ek, th
        real(sub2_dp), parameter :: posfrac = 0.1D0     !! positivity: rho, P >= posfrac of the cell value
        nv = sub2_nhydro;  ie = sub2_ndim + 2;  gm1 = sub2_ramparam%gamma - 1.0D0
        slo = 0.0D0
        call prim(hh, q0)
        q0w = q0
        do dd=1, sub2_ndim
            mn = mm;  mn(dd) = mm(dd) - 1
            km = 0;  if(all(mn >= mlo) .and. all(mn <= mhi)) km = lat(mn(1),mn(2),mn(3))
            mn = mm;  mn(dd) = mm(dd) + 1
            kp = 0;  if(all(mn >= mlo) .and. all(mn <= mhi)) kp = lat(mn(1),mn(2),mn(3))
            if(km == 0 .or. kp == 0) cycle
            call sub2_ramses_to_hydro(sub2_bc(sub2_bc_u:sub2_bc_u+sub2_ncellvar-1, km), vs, hx(1:nv))
            call prim(hx(1:nv), qm)
            call sub2_ramses_to_hydro(sub2_bc(sub2_bc_u:sub2_bc_u+sub2_ncellvar-1, kp), vs, hx(1:nv))
            call prim(hx(1:nv), qp)
            do iv=1, nv
                a = q0(iv) - qm(iv);  b = qp(iv) - q0(iv)
                if(a*b <= 0.0D0) then
                    sl(iv) = 0.0D0
                else if(sub2_slope_type == 1) then
                    sl(iv) = sign(min(abs(a), abs(b)), a)
                else
                    sl(iv) = sign(min(2.0D0*abs(a), 2.0D0*abs(b), 0.5D0*abs(a + b)), a)
                end if
            end do
            off = (rr(dd) - sub2_bc(sub2_bc_x+dd-1, kr0))/lf          !! in RAMSES cell widths
            q0w(1:nv) = q0w(1:nv) + sl(1:nv)*off
            slo(1:nv, dd) = sl(1:nv)
        end do
        !! Positivity of rho and P: the slopes are limited per dimension, so off a corner of
        !! the cell (|off| ~ 1/2 in every dimension) their sum can exceed q0 (rho < 0 ->
        !! smallr with a finite P: huge c_s and dt_ghost). Scale the increment and the
        !! slopes of that variable by th so that q >= posfrac q0 (th = 1 otherwise).
        do iv=1, ie, ie - 1
            if(q0w(iv) < posfrac*q0(iv)) then
                th = (1.0D0 - posfrac)*q0(iv)/(q0(iv) - q0w(iv))
                q0w(iv) = q0(iv) + th*(q0w(iv) - q0(iv))
                slo(iv, 1:sub2_ndim) = th*slo(iv, 1:sub2_ndim)
            end if
        end do
        !! back to conservative variables (floors as in sub2_godunov)
        q0w(1) = max(q0w(1), sub2_ramparam%smallr)
        q0w(ie) = max(q0w(ie), q0w(1)*sub2_ramparam%smallp)
        hh(1) = q0w(1);  ek = 0.0D0
        do dd=1, sub2_ndim
            hh(1+dd) = q0w(1)*q0w(1+dd);  ek = ek + q0w(1+dd)**2
        end do
        hh(ie) = q0w(ie)/gm1 + 0.5D0*q0w(1)*ek
    end subroutine reconstruct

    !! New grid (ic_fill) and mass matching (ic_fix), once the RAMSES cells overlapping the
    !! box are all at the SUB2 level (lready); the density slopes of the fill are those of
    !! the covered masses (0 = uniform: 'host', livebc1, sub2_slope_type = 0)
    subroutine new_grid()
        if(.not. lready) return
        if(.not. (sub2_array(sind)%ic_fill .or. sub2_array(sind)%ic_fix)) return
        allocate(csl(1:5, 1:3, kb0:kb1), qcs(1:5, kb0:kb1))
        csl = 0.0D0
        qcs = 0.0D0
        lsl = sub2_bc_mode /= sub2_bc_live1 .and. trim(sub2_ic_fill) == 'recon' .and. sub2_slope_type > 0
        if(lsl) call fill_slopes()
        if(sub2_array(sind)%ic_fill) call ic_fill()
        if(sub2_array(sind)%ic_fix) then
            allocate(rsl(1:3, kb0:kb1))
            rsl = csl(1, 1:3, kb0:kb1)
            call sub2_ic_match(sind, kb0, kb1, rsl)
            deallocate(rsl)
        end if
        deallocate(csl, qcs)
    end subroutine new_grid

    !! sub2_ic_fill = 'recon': interior of a new grid from the RAMSES cells: the record c that
    !! holds the cell centre (cell rule (xlo, xhi]); with slopes (lsl) the primitive state
    !! q = qcs_c + sum_d csl_d,c (x_d - x_c,d)/L at the centre (fill_slopes), else the cell
    !! value; sink frame; all conservative variables times the sub2_ic_type weight
    !! (velocity and specific energy kept)
    subroutine ic_fill()
        integer :: kk, krr, kbb, nm, dd, ie
        integer, dimension(1:3) :: mm
        real(sub2_dp) :: wn, ms, hf, ek
        real(sub2_dp), dimension(1:3) :: rr
        real(sub2_dp), dimension(1:5) :: qq
        real(sub2_dp), dimension(1:sub2_nhydro) :: hh
        real(sub2_dp), external :: sub2_ic_weight, sub2_ic_wnorm
        logical, external :: sub2_is_interior
        ie = sub2_ndim + 2
        wn = sub2_ic_wnorm()
        nm = 0;  ms = 0.0D0
        !$omp parallel do private(kk,krr,kbb,mm,hf,rr,hh,qq,dd,ek) reduction(+:nm,ms) schedule(static)
        do kk=1, sub2_info%ntot
            if(.not. sub2_is_interior(kk)) cycle
            call ghost_r(kk, rr)
            krr = 0
            if(sub2_bc_mode == sub2_bc_live1) then
                do kbb=kb0, kb1
                    hf = 0.5D0*sub2_bc(sub2_bc_dx, kbb)
                    if(all(rr >  sub2_bc(sub2_bc_x:sub2_bc_x+2, kbb) - hf .and. &
                         & rr <= sub2_bc(sub2_bc_x:sub2_bc_x+2, kbb) + hf)) then
                        krr = kbb
                        exit
                    end if
                end do
            else
                mm = ceiling((rr - xref)/lf - 0.5D0)
                if(all(mm >= mlo) .and. all(mm <= mhi)) krr = lat(mm(1), mm(2), mm(3))
            end if
            if(krr == 0) then
                nm = nm + 1
                cycle
            end if
            if(lsl) then
                qq = qcs(:, krr)
                do dd=1, sub2_ndim
                    qq = qq + csl(:, dd, krr)*(rr(dd) - sub2_bc(sub2_bc_x+dd-1, krr))/lf
                end do
                hh(1) = qq(1);  ek = 0.0D0
                do dd=1, sub2_ndim
                    hh(1+dd) = qq(1)*qq(1+dd);  ek = ek + qq(1+dd)**2
                end do
                hh(ie) = qq(ie)/(sub2_ramparam%gamma - 1.0D0) + 0.5D0*qq(1)*ek
            else
                call sub2_ramses_to_hydro(sub2_bc(sub2_bc_u:sub2_bc_u+sub2_ncellvar-1, krr), vs, hh)
            end if
            hh = hh*sub2_ic_weight(kk)*wn
            sub2_array(sind)%hydro(kk, 1:sub2_nhydro) = hh
            ms = ms + hh(1)
        end do
        !$omp end parallel do
        if(nm > 0) then
            call sub2_log('grid cell outside the received RAMSES cells', 'sub2_set_ghost_live')
            call sub2_cleanstop()
        end if
        sub2_array(sind)%mass_tot = ms*sub2_info%dx**sub2_ndim
        sub2_array(sind)%ic_fill  = .false.
    end subroutine ic_fill

    !! 'recon' fill: linear reconstruction of the records overlapping the box in primitive
    !! variables (sink frame), q(xi) = qcs + sum_d csl_d xi_d, xi = (x - x_c)/L, that keeps
    !! the cell averages of mass, momentum and energy (cell c the box covers whole: the
    !! grid copies its mass, momentum and energy):
    !!   S_d   = limited slopes of (rho, v', P) from the two lattice neighbours (limiter of
    !!           sub2_godunov), rho and P slopes scaled so that rho, P >= 0.1 of the cell
    !!           value at the corners of (cell ^ box) (linear: then on the whole part)
    !!   B_d = lam S_v,d, a_d = S_rho,d; over the cell <xi_d xi_e> = delta_de/12, so
    !!     <rho v>   = rho_c v0 + dm,                 dm = sum_d a_d B_d/12 (= lam dm(1))
    !!     <rho v^2>/2 = rho_c|v0|^2/2 + rho_c sum_d|B_d|^2/24 + v0.dm
    !!   v0 = v_c - dm/rho_c keeps the momentum; P0 = P_c + dP with
    !!     dP = (gamma-1) (|dm|^2/(2 rho_c) - rho_c sum_d |B_d|^2/24) = lam^2 dP(1)
    !!   keeps the energy: the kinetic energy of the velocity slopes comes from the
    !!   internal energy (a fill with the slopes alone would add it, and the first
    !!   restriction would give it to RAMSES as heat). lam in [0, 1] is the largest with
    !!   P >= 0.1 P_c at the corners (cold gas in fast rotation: smaller velocity slopes).
    subroutine fill_slopes()
        integer :: kk, dd, iv, km, kp, nv, ie, ic
        integer, dimension(1:3) :: mm, mn
        real(sub2_dp) :: hb, a, b, gm1, dmin, lam, dp1, pcm, rc, s2
        real(sub2_dp), dimension(1:3) :: xk, lo, hi, xl, xh, dm
        real(sub2_dp), dimension(1:sub2_nhydro) :: h0, hx
        real(sub2_dp), dimension(1:5) :: q0, qm, qp
        real(sub2_dp), dimension(1:5,1:3) :: sl
        real(sub2_dp), parameter :: posfrac = 0.1D0     !! as reconstruct
        nv = sub2_nhydro;  ie = sub2_ndim + 2;  gm1 = sub2_ramparam%gamma - 1.0D0
        hb = 0.5D0*sub2_info%boxlen
        do kk=kb0, kb1
            xk = sub2_bc(sub2_bc_x:sub2_bc_x+2, kk)
            lo = max(xk - 0.5D0*lf, -hb)
            hi = min(xk + 0.5D0*lf, hb)
            if(any(hi(1:sub2_ndim) <= lo(1:sub2_ndim))) cycle          !! not in the box
            xl = (lo - xk)/lf
            xh = (hi - xk)/lf
            mm = nint((xk - xref)/lf)
            call sub2_ramses_to_hydro(sub2_bc(sub2_bc_u:sub2_bc_u+sub2_ncellvar-1, kk), vs, h0)
            call prim(h0, q0)
            sl = 0.0D0
            do dd=1, sub2_ndim
                mn = mm;  mn(dd) = mm(dd) - 1
                km = 0;  if(all(mn >= mlo) .and. all(mn <= mhi)) km = lat(mn(1),mn(2),mn(3))
                mn = mm;  mn(dd) = mm(dd) + 1
                kp = 0;  if(all(mn >= mlo) .and. all(mn <= mhi)) kp = lat(mn(1),mn(2),mn(3))
                if(km == 0 .or. kp == 0) cycle
                call sub2_ramses_to_hydro(sub2_bc(sub2_bc_u:sub2_bc_u+sub2_ncellvar-1, km), vs, hx)
                call prim(hx, qm)
                call sub2_ramses_to_hydro(sub2_bc(sub2_bc_u:sub2_bc_u+sub2_ncellvar-1, kp), vs, hx)
                call prim(hx, qp)
                do iv=1, nv
                    a = q0(iv) - qm(iv);  b = qp(iv) - q0(iv)
                    if(a*b <= 0.0D0) then
                        sl(iv,dd) = 0.0D0
                    else if(sub2_slope_type == 1) then
                        sl(iv,dd) = sign(min(abs(a), abs(b)), a)
                    else
                        sl(iv,dd) = sign(min(2.0D0*abs(a), 2.0D0*abs(b), 0.5D0*abs(a + b)), a)
                    end if
                end do
            end do
            !! rho and P >= posfrac of the cell value at the corners (minimum of a linear function)
            do iv=1, ie, ie - 1
                dmin = 0.0D0
                do dd=1, sub2_ndim
                    dmin = dmin + min(sl(iv,dd)*xl(dd), sl(iv,dd)*xh(dd))
                end do
                if(q0(iv) + dmin < posfrac*q0(iv)) sl(iv,1:sub2_ndim) = sl(iv,1:sub2_ndim)*(1.0D0 - posfrac)*q0(iv)/(-dmin)
            end do
            !! momentum and energy of the cell average (lam = 1), then lam for P >= posfrac P_c
            rc = q0(1)
            dm = 0.0D0;  s2 = 0.0D0
            do dd=1, sub2_ndim
                dm(1:sub2_ndim) = dm(1:sub2_ndim) + sl(1,dd)*sl(2:1+sub2_ndim,dd)/12.0D0
                s2 = s2 + sum(sl(2:1+sub2_ndim,dd)**2)
            end do
            dp1 = gm1*(0.5D0*sum(dm**2)/rc - rc*s2/24.0D0)
            pcm = q0(ie)
            do dd=1, sub2_ndim
                pcm = pcm + min(sl(ie,dd)*xl(dd), sl(ie,dd)*xh(dd))
            end do
            lam = 1.0D0
            if(dp1 < 0.0D0 .and. pcm + dp1 < posfrac*q0(ie)) &
                & lam = sqrt(max(pcm - posfrac*q0(ie), 0.0D0)/(-dp1))
            qcs(1, kk) = rc
            do ic=1, sub2_ndim
                qcs(1+ic, kk) = q0(1+ic) - lam*dm(ic)/rc
            end do
            qcs(ie, kk) = q0(ie) + lam*lam*dp1
            csl(1, 1:sub2_ndim, kk) = sl(1, 1:sub2_ndim)
            csl(2:1+sub2_ndim, 1:sub2_ndim, kk) = lam*sl(2:1+sub2_ndim, 1:sub2_ndim)
            csl(ie, 1:sub2_ndim, kk) = sl(ie, 1:sub2_ndim)
        end do
    end subroutine fill_slopes

    !! sub2_bc_atm: hydrostatic atmosphere of the sink that RAMSES misses (its cloud is a
    !! uniform sphere of radius rcl = ir_cloud dx_min), dPhi = Phi_point - Phi_cloud at
    !! max(r, r_s); ghost (rho, P) and the slopes of rho and P (see sub2_parameters)
    subroutine ghost_atm(nn, rr, hh)
        integer, intent(in) :: nn
        real(sub2_dp), dimension(1:3), intent(in) :: rr
        real(sub2_dp), dimension(1:sub2_nhydro), intent(inout) :: hh
        real(sub2_dp), dimension(1:5) :: q
        real(sub2_dp) :: gmm, rcl, rad, re, rs, c2, gam, gm1, dphi, ddphi, tt, fr, fp, glr, ek
        integer :: dd, ie
        gmm = sub2_ramparam%factG*sub2_array(sind)%sink_mass
        if(gmm <= 0.0D0) return
        !! point_mass_sink: RAMSES already has the point mass (one cell from the sink): no atmosphere to add
        if(sub2_ramparam%point_mass_sink) return
        gam = sub2_ramparam%gamma;  gm1 = gam - 1.0D0;  ie = sub2_ndim + 2
        rcl = dble(sub2_ramparam%ir_cloud)*sub2_ramparam%scale &
            & *0.5D0**(sub2_ramparam%lmax - sub2_ramparam%nlevelsheld)/sub2_ramparam%aexp
        call prim(hh, q)
        c2  = gam*q(ie)/q(1)
        rs  = 0.25D0*(5.0D0 - 3.0D0*gam)*gmm/c2
        rad = sqrt(sum(rr**2))
        re  = max(rad, rs)
        if(re >= rcl) return                                    !! cloud = point mass there
        dphi = -gmm/re + gmm*(3.0D0*rcl**2 - re**2)/(2.0D0*rcl**3)
        ddphi = 0.0D0
        if(rad > rs) ddphi = gmm/re**2 - gmm*re/rcl**3
        tt = 1.0D0 - gm1*dphi/c2
        if(gm1 > 1.0D-12) then
            fr = tt**(1.0D0/gm1)
        else
            fr = exp(-dphi/c2)
        end if
        fp  = fr*tt
        glr = -ddphi/(tt*c2)                                    !! d ln(fr)/dr; d ln(fp)/dr = gam glr
        q(1)  = q(1)*fr
        q(ie) = q(ie)*fp
        if(allocated(sub2_array(sind)%gslope) .and. rad > 0.0D0) then
            do dd=1, sub2_ndim
                sub2_array(sind)%gslope(nn, 1, dd)  = fr*sub2_array(sind)%gslope(nn, 1, dd) &
                    & + q(1)*glr*rr(dd)/rad*sub2_info%dx
                sub2_array(sind)%gslope(nn, ie, dd) = fp*sub2_array(sind)%gslope(nn, ie, dd) &
                    & + q(ie)*gam*glr*rr(dd)/rad*sub2_info%dx
            end do
        end if
        hh(1) = q(1);  ek = 0.0D0
        do dd=1, sub2_ndim
            hh(1+dd) = q(1)*q(1+dd);  ek = ek + q(1+dd)**2
        end do
        hh(ie) = q(ie)/gm1 + 0.5D0*q(1)*ek
    end subroutine ghost_atm

    !! Primitive variables (rho, v, P) of the conservative state hc (floors as sub2_godunov)
    subroutine prim(hc, qq)
        real(sub2_dp), dimension(1:sub2_nhydro), intent(in) :: hc
        real(sub2_dp), dimension(1:5), intent(out) :: qq
        real(sub2_dp) :: e2
        integer :: d2
        qq = 0.0D0
        qq(1) = max(hc(1), sub2_ramparam%smallr);  e2 = 0.0D0
        do d2=1, sub2_ndim
            qq(1+d2) = hc(1+d2)/qq(1);  e2 = e2 + qq(1+d2)**2
        end do
        qq(sub2_ndim+2) = max((sub2_ramparam%gamma - 1.0D0)*(hc(sub2_ndim+2) - 0.5D0*qq(1)*e2), &
            & qq(1)*sub2_ramparam%smallp)
    end subroutine prim

    !! Ghost depletion (sub2_bc_deplete): for every face ghost whose face separates two
    !! RAMSES cells (the box faces of sub2_sync_collect), the donor slot of its RAMSES
    !! cell (lattice cell relative to the box, as sub2_sync_collect), the outward frame
    !! velocity of its face, and the donor mass (cell value of its record x L^3);
    !! the undepleted ghost state ghyd0 of every ghost; s = 1.
    subroutine deplete_setup()
        integer :: n2, kk, ic, dd, e1, l, slot, krd
        integer, dimension(1:3) :: gi, ii, lg, li, o, mm
        real(sub2_dp) :: bl, hl
        real(sub2_dp), dimension(1:3) :: xs, xg, xi, rr
        real(sub2_dp), dimension(1:sub2_nhydro) :: hh
        bl = sub2_info%lcell                                    !! RAMSES cell (SUB2 level)
        hl = 0.5D0*sub2_info%boxlen
        xs = sub2_sinkarray(sub2_array(sind)%sink_ind)%sink_pos
        do dd=1, 3
            o(dd) = floor((xs(dd) - hl)/bl)
        end do
        associate(g => sub2_array(sind))
        g%gdon  = 0
        g%gvn   = 0.0D0
        g%gscl  = 1.0D0
        g%dep_m = 0.0D0
        do n2=1, sub2_nghost
            kk = sub2_ghostkey(n2)
            g%ghyd0(n2, :) = g%hydro(kk, 1:sub2_nhydro)
            gi = (/sub2_key1tox(kk), sub2_key1toy(kk), sub2_key1toz(kk)/)
            ic = 0
            e1 = 1
            do dd=1, 3
                if(gi(dd) < 1 .or. gi(dd) > sub2_nn) then
                    ic = ic + 1
                    e1 = dd
                end if
            end do
            if(ic /= 1) cycle                                   !! edge and corner ghosts
            ii = gi
            ii(e1) = min(max(gi(e1), 1), sub2_nn)
            do l=1, 3
                xg(l) = xs(l) + (dble(gi(l)) - 0.5D0)*sub2_info%dx - hl
                xi(l) = xs(l) + (dble(ii(l)) - 0.5D0)*sub2_info%dx - hl
                lg(l) = floor(xg(l)/bl) - o(l)
                li(l) = floor(xi(l)/bl) - o(l)
            end do
            if(lg(e1) == li(e1)) cycle                          !! inside one RAMSES cell
            if(any(lg < -1) .or. any(lg > sub2_nl)) cycle
            slot = sub2_slot(lg)
            g%gdon(n2) = slot
            g%gvn(n2)  = merge(1.0D0, -1.0D0, gi(e1) > sub2_nn)*g%vframe(e1)
            if(g%dep_m(slot) <= 0.0D0) then
                call ghost_r(kk, rr)
                mm  = ceiling((rr - xref)/lf - 0.5D0)
                krd = 0
                if(all(mm >= mlo) .and. all(mm <= mhi)) krd = lat(mm(1), mm(2), mm(3))
                if(krd > 0) then
                    call sub2_ramses_to_hydro(sub2_bc(sub2_bc_u:sub2_bc_u+sub2_ncellvar-1, krd), vs, hh)
                    g%dep_m(slot) = max(hh(1), 0.0D0)*lf**sub2_ndim
                end if
            end if
        end do
        !! a donor without mass gives nothing (s = 0 from the start)
        end associate
    end subroutine deplete_setup

    !! Metallicity of the grid (cool_z): mean of the RAMSES cells overlapping the box,
    !! weighted by the grid gas in each, as the restriction weights the covered part
    !! ('volume': covered volume times the cell density; 'mass': M_S,b of the last
    !! sync, by the absolute lattice index of the cell; volume if no cell matches)
    subroutine cool_metal()
        integer :: kk, ks, dd, bb
        integer, dimension(1:3) :: ra
        real(sub2_dp) :: hb, dxr, fr, ov, tv, pv, tm, pm, lc
        real(sub2_dp), dimension(1:3) :: xr, xsk
        hb = 0.5D0*sub2_info%boxlen
        lc = sub2_info%lcell
        xsk = sub2_sinkarray(sub2_array(sind)%sink_ind)%sink_pos
        ks = 0
        if(trim(sub2_restrict_wt) == 'mass' .and. sub2_active .and. sub2_restrict .and. &
            & allocated(sub2_synst)) then
            do kk=1, sub2_synn
                if(sub2_synhas(kk) .and. sub2_synid(kk) == sub2_array(sind)%sink_id) then
                    ks = kk
                    exit
                end if
            end do
        end if
        tv = 0.0D0;  pv = 0.0D0;  tm = 0.0D0;  pm = 0.0D0
        do kk=kb0, kb1
            dxr = sub2_bc(sub2_bc_dx, kk)
            xr  = 0.0D0
            xr(1:sub2_ndim) = sub2_bc(sub2_bc_x:sub2_bc_x+sub2_ndim-1, kk)
            fr = 1.0D0
            do dd=1, sub2_ndim
                ov = min(xr(dd) + 0.5D0*dxr, hb) - max(xr(dd) - 0.5D0*dxr, -hb)
                fr = fr*max(ov, 0.0D0)/dxr
            end do
            if(fr <= 0.0D0) cycle
            tv = tv + fr*sub2_bc(sub2_bc_u, kk)*dxr**sub2_ndim
            pv = pv + sub2_bc(sub2_bc_z, kk)*fr*sub2_bc(sub2_bc_u, kk)*dxr**sub2_ndim
            if(ks == 0 .or. abs(dxr - lc) > 1.0D-6*lc) cycle
            !! absolute lattice index of the cell (x is relative to the sink, unwrapped)
            ra = floor((xsk + xr)/lc)
            do bb=1, sub2_nbin
                if(all(sub2_syno(:,ks) + (/sub2_binr(bb,1), sub2_binr(bb,2), sub2_binr(bb,3)/) == ra)) then
                    tm = tm + sub2_synst(1,bb,ks)
                    pm = pm + sub2_bc(sub2_bc_z, kk)*sub2_synst(1,bb,ks)
                    exit
                end if
            end do
        end do
        if(tm > 0.0D0) then
            sub2_array(sind)%cool_z = pm/tm
        else if(tv > 0.0D0) then
            sub2_array(sind)%cool_z = pv/tv
        end if
    end subroutine cool_metal

    !! Ghost cell centre relative to the sink (0 in inactive dimensions)
    subroutine ghost_r(kk, rr)
        integer, intent(in) :: kk
        real(sub2_dp), dimension(1:3), intent(out) :: rr
        rr = 0.0D0
        rr(1) = (dble(sub2_key1tox(kk))-0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
        if(sub2_ndim >= 2) rr(2) = (dble(sub2_key1toy(kk))-0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
        if(sub2_ndim >= 3) rr(3) = (dble(sub2_key1toz(kk))-0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
    end subroutine ghost_r
end subroutine sub2_set_ghost_live
!################################################################
!################################################################
!################################################################
!################################################################
!! splitbc2/3, sinkbc2/3: subtract S_R, RAMSES's own representation of the potential of the
!! grid mass, from the RAMSES phi of the records:  pv(kb) <- pv(kb) - S_R(x_kb)
!!
!!   The grid mass as RAMSES deposits it on the finest cells (size L = sub2 box):
!!     sink : cloud particles (pm/sink_particle.f90, create_cloud_from_sink) on
!!            the lattice (i,j,k)*dx_min/2, |x| <= ir_cloud*dx_min, mass
!!            M_sink/ncloud each, dx_min = scale*0.5**(lmax - nlevelsheld)/aexp,
!!            CIC on the finest cells (point_mass_sink: M_sink on the central one)
!!     gas  : (rho_c - rho_tot) * V(cell c overlap grid box), at the centre of c
!!            (splitbc; massbc: the whole cell, (rho_c - rho_tot) L^3, for the
!!            overlapping cells and the sub2_bc_massnb layers around them
!!            (prism cells, sub2_split_prism); sinkbc: none)
!!   S_R(x_k) = 4 pi G/L * sum_j m_j g(n_k - n_j),  g = lattice Green function
!!   (sub2_lgf; the discrete Laplacian RAMSES solves, exact at 1-2 cells).
!!   The sink position / mass must be those of the RAMSES Poisson solve that
!!   gave the records' phi (cloud of the same step).
!!   Lattice: cell centres x_ref + m*L relative to the sink (x_ref: one record).
subroutine sub2_split_self(sind, kb0, kb1, xref, pv, nbe)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind, kb0, kb1, nbe       !! nbe: prism layers (massbc)
    real(sub2_dp), dimension(1:3), intent(in) :: xref
    real(sub2_dp), dimension(kb0:kb1), intent(inout) :: pv

    integer :: ii, jj, kk, ncl, ir, kb, js, nsrc, a, b, c, d
    integer, dimension(1:3) :: lo, hi, i0, mk
    integer, dimension(:,:), allocatable :: isrc
    real(sub2_dp) :: lf, hb, dxc, rcl, mcl, pi4, fac, sr, vol, ov, rho
    real(sub2_dp), dimension(1:3) :: p, u, fr, xk
    real(sub2_dp), dimension(1:2,1:3) :: wc
    real(sub2_dp), dimension(:,:,:), allocatable :: cm
    real(sub2_dp), dimension(:), allocatable :: msrc
    integer :: s, jsat
    real(sub2_dp), dimension(1:3) :: dsat
    integer, external :: sub2_sink_index

    lf  = sub2_info%lcell                     !! RAMSES cell (SUB2 level)
    hb  = 0.5D0*sub2_info%boxlen              !! half box
    pi4 = 4.0D0*acos(-1.0D0)
    ir  = sub2_ramparam%ir_cloud
    dxc = sub2_ramparam%scale*0.5D0**(sub2_ramparam%lmax - sub2_ramparam%nlevelsheld)/sub2_ramparam%aexp
    rcl = dble(ir)*dxc

    !! Lattice range: records and cloud
    lo = huge(1);  hi = -huge(1)
    do kb=kb0, kb1
        mk = nint((sub2_bc(sub2_bc_x:sub2_bc_x+2, kb) - xref)/lf)
        lo = min(lo, mk);  hi = max(hi, mk)
    end do
    do d=1, 3
        lo(d) = min(lo(d), floor((-rcl - xref(d))/lf) - 1)
        hi(d) = max(hi(d), floor(( rcl - xref(d))/lf) + 2)
        if(sub2_nsat > 0) then                       !! satellite clouds (inside the box)
            lo(d) = min(lo(d), floor((-rcl - hb - xref(d))/lf) - 1)
            hi(d) = max(hi(d), floor(( rcl + hb - xref(d))/lf) + 2)
        end if
    end do
    allocate(cm(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)))
    cm = 0.0D0

    !! Sink cloud (same loop and test as RAMSES), CIC on the finest cells.
    !! point_mass_sink: the central particle (p = 0) carries the whole sink mass.
    if(sub2_ramparam%point_mass_sink) then
        mcl = sub2_array(sind)%sink_mass
        if(mcl /= 0.0D0) then
            u  = -xref/lf
            i0 = floor(u)
            fr = u - dble(i0)
            wc(1,:) = 1.0D0 - fr
            wc(2,:) = fr
            do c=1, 2
                do b=1, 2
                    do a=1, 2
                        cm(i0(1)+a-1, i0(2)+b-1, i0(3)+c-1) = cm(i0(1)+a-1, i0(2)+b-1, i0(3)+c-1) &
                            & + mcl*wc(a,1)*wc(b,2)*wc(c,3)
                    end do
                end do
            end do
        end if
        mcl = 0.0D0                                         !! skip the cloud loop below
    else
        ncl = 0
        do kk=-2*ir, 2*ir
            do jj=-2*ir, 2*ir
                do ii=-2*ir, 2*ir
                    p = (/dble(ii), dble(jj), dble(kk)/)*dxc/2.0D0
                    if(sqrt(sum(p**2)) <= rcl) ncl = ncl + 1
                end do
            end do
        end do
        mcl = sub2_array(sind)%sink_mass/dble(max(ncl, 1))
    end if
    if(mcl /= 0.0D0) then
        do kk=-2*ir, 2*ir
            do jj=-2*ir, 2*ir
                do ii=-2*ir, 2*ir
                    p = (/dble(ii), dble(jj), dble(kk)/)*dxc/2.0D0
                    if(sqrt(sum(p**2)) > rcl) cycle
                    u  = (p - xref)/lf
                    i0 = floor(u)
                    fr = u - dble(i0)
                    wc(1,:) = 1.0D0 - fr
                    wc(2,:) = fr
                    do c=1, 2
                        do b=1, 2
                            do a=1, 2
                                cm(i0(1)+a-1, i0(2)+b-1, i0(3)+c-1) = cm(i0(1)+a-1, i0(2)+b-1, i0(3)+c-1) &
                                    & + mcl*wc(a,1)*wc(b,2)*wc(c,3)
                            end do
                        end do
                    end do
                end do
            end do
        end do
    end if

    !! nbody satellites inside this box: their RAMSES cloud too (the grid has them as
    !! Plummer points, sub2_poisson)
    do s=1, sub2_nsat
        if(sub2_sathost(s) /= sub2_array(sind)%sink_id .or. .not. sub2_satin(s)) cycle
        jsat = sub2_sink_index(sub2_satid(s))
        if(jsat < 1) cycle
        dsat = sub2_satx(:,s) - sub2_sinkarray(sub2_array(sind)%sink_ind)%sink_pos
        dsat = dsat - sub2_ramparam%boxlen*nint(dsat/sub2_ramparam%boxlen)
        call add_cloud(sub2_sinkarray(jsat)%sink_mass, dsat)
    end do

    !! Gas of the records overlapping the grid box [-B/2, B/2]^3 (splitbc only;
    !! sinkbc: the grid gas stays in E)
    do kb=kb0, kb1
        if(.not. sub2_bc_splitgas) exit
        xk  = sub2_bc(sub2_bc_x:sub2_bc_x+2, kb)
        vol = 1.0D0
        do d=1, 3
            ov  = min(xk(d) + 0.5D0*lf, hb) - max(xk(d) - 0.5D0*lf, -hb)
            vol = vol*max(ov, 0.0D0)
        end do
        if(sub2_bc_cellmass) then
            if(.not. prism_cell(xk, lf)) cycle
            vol = lf**3                                   !! massbc: the whole cell (sub2_split_prism)
        else if(vol <= 0.0D0) then
            cycle
        end if
        rho = sub2_bc(sub2_bc_u, kb) - sub2_ramparam%rho_tot
        mk  = nint((xk - xref)/lf)
        cm(mk(1),mk(2),mk(3)) = cm(mk(1),mk(2),mk(3)) + rho*vol
    end do

    !! Source list
    nsrc = count(cm /= 0.0D0)
    allocate(isrc(1:3, 1:max(nsrc,1)), msrc(1:max(nsrc,1)))
    js = 0
    do kk=lo(3), hi(3)
        do jj=lo(2), hi(2)
            do ii=lo(1), hi(1)
                if(cm(ii,jj,kk) == 0.0D0) cycle
                js = js + 1
                isrc(:,js) = (/ii, jj, kk/)
                msrc(js)   = cm(ii,jj,kk)
            end do
        end do
    end do

    !! pv <- pv - S_R at every record
    fac = pi4*sub2_ramparam%factG/lf
    !$omp parallel do private(kb,mk,sr,js) schedule(static)
    do kb=kb0, kb1
        mk = nint((sub2_bc(sub2_bc_x:sub2_bc_x+2, kb) - xref)/lf)
        sr = 0.0D0
        do js=1, nsrc
            sr = sr + msrc(js)*lgf(mk - isrc(:,js))
        end do
        pv(kb) = pv(kb) - fac*sr
    end do
    !$omp end parallel do

    deallocate(cm, isrc, msrc)

contains
    !! massbc prism cell: the RAMSES cell centred at xk (relative to the sink) overlaps
    !! the grid box or lies within nbe cell widths of it (max norm)
    logical function prism_cell(xk, lf)
        real(sub2_dp), dimension(1:3), intent(in) :: xk
        real(sub2_dp), intent(in) :: lf
        prism_cell = maxval(abs(xk)) - (hb + 0.5D0*lf) < (dble(nbe) - 1.0D-9)*lf
    end function prism_cell

    !! RAMSES cloud of a sink of mass msk at off (relative to the grid sink), CIC on the
    !! finest cells as above (point_mass_sink: the central particle only)
    subroutine add_cloud(msk, off)
        real(sub2_dp), intent(in) :: msk
        real(sub2_dp), dimension(1:3), intent(in) :: off
        integer :: i2, j2, k2, nc
        real(sub2_dp) :: mc
        real(sub2_dp), dimension(1:3) :: pp
        if(msk == 0.0D0) return
        if(sub2_ramparam%point_mass_sink) then
            call cic(msk, off)
            return
        end if
        nc = 0
        do k2=-2*ir, 2*ir
            do j2=-2*ir, 2*ir
                do i2=-2*ir, 2*ir
                    pp = (/dble(i2), dble(j2), dble(k2)/)*dxc/2.0D0
                    if(sqrt(sum(pp**2)) <= rcl) nc = nc + 1
                end do
            end do
        end do
        mc = msk/dble(max(nc, 1))
        do k2=-2*ir, 2*ir
            do j2=-2*ir, 2*ir
                do i2=-2*ir, 2*ir
                    pp = (/dble(i2), dble(j2), dble(k2)/)*dxc/2.0D0
                    if(sqrt(sum(pp**2)) > rcl) cycle
                    call cic(mc, off + pp)
                end do
            end do
        end do
    end subroutine add_cloud

    !! mass mp at xp (relative to the grid sink) -> cm, CIC on the lattice xref + m L
    subroutine cic(mp, xp)
        real(sub2_dp), intent(in) :: mp
        real(sub2_dp), dimension(1:3), intent(in) :: xp
        integer :: a2, b2, c2
        integer, dimension(1:3) :: ib
        real(sub2_dp), dimension(1:3) :: uu, ff
        real(sub2_dp), dimension(1:2,1:3) :: ww
        uu = (xp - xref)/lf
        ib = floor(uu)
        ff = uu - dble(ib)
        ww(1,:) = 1.0D0 - ff
        ww(2,:) = ff
        do c2=1, 2
            do b2=1, 2
                do a2=1, 2
                    cm(ib(1)+a2-1, ib(2)+b2-1, ib(3)+c2-1) = cm(ib(1)+a2-1, ib(2)+b2-1, ib(3)+c2-1) &
                        & + mp*ww(a2,1)*ww(b2,2)*ww(c2,3)
                end do
            end do
        end do
    end subroutine cic

    !! Lattice Green function g(n) (table, -1/(4 pi |n|) beyond)
    real(sub2_dp) function lgf(nn)
        integer, dimension(1:3), intent(in) :: nn
        integer, dimension(1:3) :: an
        an = abs(nn)
        if(maxval(an) <= sub2_lgf_n) then
            lgf = sub2_lgf(an(1), an(2), an(3))
        else
            lgf = -1.0D0/(pi4*sqrt(dble(sum(an*an))))
        end if
    end function lgf
end subroutine sub2_split_self
!################################################################
!################################################################
!################################################################
!################################################################
!! massbc2/3: put back the part outside the grid box of the prism cells, the
!! RAMSES cells that overlap the box and the sub2_bc_massnb layers around them
!! (sub2_split_self removed these cells whole from E)
!!
!!   RAMSES holds only the cell average: where the gas of a cell c sits inside c
!!   is unknown, and splitting its mass by volume puts a spurious mass next to
!!   the box when the gas is concentrated around the sink. Instead:
!!     M_out(c) = (rho_c - rho_tot) L^3 - M_SUB2(box ^ c)
!!   (M_SUB2: interior cells of the grid, (rho - rho_tot) dx^3 times their volume
!!    fraction inside c),
!!   spread uniformly over c \ box. Its potential at the ghost centres is
!!     -G rho_out [P(c) - P(box ^ c)],   rho_out = M_out / (L^3 - V(box ^ c)),
!!   with P the exact potential integral of a uniform rectangular prism
!!   (int dV/|r - x|, closed form). Added to phiext once per fine step.
!!   Relies on the RAMSES cell mass and the SUB2 mass being consistent
!!   (SUB2 -> RAMSES feedback); M_out may be negative if they are not.
!!   Cells that do not overlap the box (sub2_bc_massnb > 0): M_out = (rho_c - rho_tot) L^3
!!   over the whole cell, potential -G rho_out P(c).
subroutine sub2_split_prism(sind, kb0, kb1, nbe)
    use sub2_commons
    implicit none

    integer, intent(in) :: sind, kb0, kb1, nbe       !! nbe: prism layers actually used

    integer :: nc, ncmax, kb, d, j, key, n
    real(sub2_dp) :: lf, hb, dv, vol, ov, s, hx, fv, r2, rr
    real(sub2_dp), dimension(1:3) :: xk, x, y
    real(sub2_dp), dimension(:,:), allocatable :: clo, chi, blo, bhi
    real(sub2_dp), dimension(:), allocatable :: mram, msub, vin, rout

    lf = sub2_info%lcell                      !! RAMSES cell (SUB2 level)
    hb = 0.5D0*sub2_info%boxlen               !! half box
    dv = sub2_info%dx**3

    !! Prism cells: overlapping the box [-B/2, B/2]^3, or within sub2_bc_massnb cells of it
    ncmax = (2*nbe + sub2_nl)**3
    allocate(clo(1:3,ncmax), chi(1:3,ncmax), blo(1:3,ncmax), bhi(1:3,ncmax))
    allocate(mram(ncmax), msub(ncmax), vin(ncmax), rout(ncmax))
    nc = 0
    do kb=kb0, kb1
        xk  = sub2_bc(sub2_bc_x:sub2_bc_x+2, kb)
        if(.not. prism_cell(xk, lf)) cycle
        vol = 1.0D0
        do d=1, 3
            ov  = min(xk(d) + 0.5D0*lf, hb) - max(xk(d) - 0.5D0*lf, -hb)
            vol = vol*max(ov, 0.0D0)
        end do
        nc = nc + 1
        if(nc > ncmax) then
            call sub2_log('more prism cells than expected', 'sub2_split_prism')
            call sub2_cleanstop()
        end if
        clo(:,nc) = xk - 0.5D0*lf
        chi(:,nc) = xk + 0.5D0*lf
        blo(:,nc) = max(clo(:,nc), -hb)
        bhi(:,nc) = min(chi(:,nc),  hb)
        mram(nc)  = (sub2_bc(sub2_bc_u, kb) - sub2_ramparam%rho_tot)*lf**3
        vin(nc)   = vol
    end do

    !! SUB2 mass in box ^ c (interior cells, split by their overlap with c)
    msub = 0.0D0
    hx   = 0.5D0*sub2_info%dx
    !$omp parallel do private(key,x,j,fv) reduction(+:msub) schedule(static)
    do key=1, sub2_info%ntot
        if(sub2_key1tox(key) < 1 .or. sub2_key1tox(key) > sub2_nn .or. &
         & sub2_key1toy(key) < 1 .or. sub2_key1toy(key) > sub2_nn .or. &
         & sub2_key1toz(key) < 1 .or. sub2_key1toz(key) > sub2_nn) cycle
        x(1) = (dble(sub2_key1tox(key)) - 0.5D0)*sub2_info%dx - hb
        x(2) = (dble(sub2_key1toy(key)) - 0.5D0)*sub2_info%dx - hb
        x(3) = (dble(sub2_key1toz(key)) - 0.5D0)*sub2_info%dx - hb
        do j=1, nc
            if(vin(j) <= 0.0D0) cycle
            fv = product(max(min(x + hx, chi(:,j)) - max(x - hx, clo(:,j)), 0.0D0))/dv
            if(fv > 0.0D0) msub(j) = msub(j) + fv*(sub2_array(sind)%hydro(key,1) - sub2_ramparam%rho_tot)*dv
        end do
    end do
    !$omp end parallel do

    !! Uniform density of the outside part (none if c lies inside the box)
    do j=1, nc
        rout(j) = 0.0D0
        if(lf**3 - vin(j) > 1.0D-9*lf**3) rout(j) = (mram(j) - msub(j))/(lf**3 - vin(j))
    end do

    !$omp parallel do private(n,key,x,j,s,y,r2,rr) schedule(dynamic,64)
    do n=1, sub2_nghost
        key  = sub2_ghostkey(n)
        x(1) = (dble(sub2_key1tox(key)) - 0.5D0)*sub2_info%dx - hb
        x(2) = (dble(sub2_key1toy(key)) - 0.5D0)*sub2_info%dx - hb
        x(3) = (dble(sub2_key1toz(key)) - 0.5D0)*sub2_info%dx - hb
        s = 0.0D0
        do j=1, nc
            if(rout(j) == 0.0D0) cycle
            if(vin(j) > 0.0D0) then
                s = s + rout(j)*(prism(clo(:,j), chi(:,j), x) - prism(blo(:,j), bhi(:,j), x))
            else
                !! whole cube: exact prism near the ghost, monopole + cube l = 4 term beyond
                !! 1.5 L (relative error < 3e-4): P = L^3/r [1 - 7/960 (5 sum n_i^4 - 3)(L/r)^4]
                y  = x - 0.5D0*(clo(:,j) + chi(:,j))
                r2 = sum(y*y)
                if(r2 > 2.25D0*lf*lf) then
                    rr = sqrt(r2)
                    s  = s + rout(j)*lf**3/rr*(1.0D0 - 7.0D0/960.0D0*(5.0D0*sum(y**4)/(r2*r2) - 3.0D0)*(lf*lf/r2)**2)
                else
                    s = s + rout(j)*prism(clo(:,j), chi(:,j), x)
                end if
            end if
        end do
        sub2_array(sind)%phiext(n) = sub2_array(sind)%phiext(n) - sub2_ramparam%factG*s
    end do
    !$omp end parallel do
    deallocate(clo, chi, blo, bhi, mram, msub, vin, rout)

contains
    !! massbc prism cell: the RAMSES cell centred at xk (relative to the sink) overlaps
    !! the grid box or lies within nbe cell widths of it (max norm)
    logical function prism_cell(xk, lf)
        real(sub2_dp), dimension(1:3), intent(in) :: xk
        real(sub2_dp), intent(in) :: lf
        prism_cell = maxval(abs(xk)) - (hb + 0.5D0*lf) < (dble(nbe) - 1.0D-9)*lf
    end function prism_cell

    !! int_prism dV/|r - x| for the prism [lo, hi] (sub2_util.f90)
    real(sub2_dp) function prism(lo, hi, r)
        real(sub2_dp), dimension(1:3), intent(in) :: lo, hi, r
        real(sub2_dp), external :: sub2_prismint
        prism = sub2_prismint(lo, hi, r)
    end function prism
end subroutine sub2_split_prism
!################################################################
!################################################################
!################################################################
!################################################################
!! Mass of the cloud of a sink of mass msk (RAMSES create_cloud_from_sink: particles of
!! mass msk/ncloud on the lattice (i,j,k) dx_min/2 within ir_cloud dx_min of the sink),
!! deposited by CIC on the RAMSES cell of the SUB2 level (size L) whose centre is xrel from the sink,
!! as rho_fine does (the same lattice as sub2_split_self). point_mass_sink: the whole
!! mass on the central particle, CIC at the sink.
real(kind=8) function sub2_cloud_mass(msk, xrel)
    use sub2_commons
    implicit none
    real(kind=8), intent(in) :: msk
    real(kind=8), dimension(1:3), intent(in) :: xrel
    integer :: ii, jj, kk, ir, ncl
    real(kind=8) :: dxc, rcl, w, lc
    real(kind=8), dimension(1:3) :: p
    ir  = sub2_ramparam%ir_cloud
    dxc = sub2_ramparam%scale*0.5D0**(sub2_ramparam%lmax - sub2_ramparam%nlevelsheld)/sub2_ramparam%aexp
    rcl = dble(ir)*dxc
    lc  = sub2_info%lcell                     !! CIC width: the RAMSES cell of the SUB2 level
    sub2_cloud_mass = 0.0D0
    !! point_mass_sink: the whole mass on the central particle (at the sink)
    if(sub2_ramparam%point_mass_sink) then
        sub2_cloud_mass = msk*product(max(1.0D0 - abs(xrel)/lc, 0.0D0))
        return
    end if
    ncl = 0
    w = 0.0D0
    do kk=-2*ir, 2*ir
        do jj=-2*ir, 2*ir
            do ii=-2*ir, 2*ir
                p = (/dble(ii), dble(jj), dble(kk)/)*dxc/2.0D0
                if(sqrt(sum(p**2)) > rcl) cycle
                ncl = ncl + 1
                w = w + product(max(1.0D0 - abs(p - xrel)/lc, 0.0D0))
            end do
        end do
    end do
    if(ncl > 0) sub2_cloud_mass = msk*w/dble(ncl)
end function sub2_cloud_mass
!!
!!=================================================================================
!! Cosmological runs (sub2_coarse, every coarse step): the grid box B is dx_min of
!! RAMSES, a fixed physical length, so in code (comoving) units it shrinks as 1/aexp.
!! Once aexp has grown by sub2_box_remap_tol since the last box size (sub2_box_aexp),
!! every grid is remapped to the new box B' = B s, s = aexp_old/aexp (< 1), with the
!! same centre (the sink) and the same number of cells:
!!   - conservative overlap average of the hydro variables and phi (per volume;
!!     tensor product of 1D overlaps; the new box lies inside the old one, the gas of
!!     the outer shell (s - 1)/2 B thick is left to RAMSES, which holds it already);
!!   - the tables that depend on dx (distance, sink potential, accretion and feedback
!!     offsets and radii, Poisson level spacing) scale by s; the key lists do not change.
!! The ghost states are refilled from RAMSES at the next fine step. Non-cosmological
!! runs: aexp = 1, nothing to do. sub2_ndim = 3 only.
!!=================================================================================
subroutine sub2_box_remap()
    use sub2_commons
    implicit none
    integer :: ind, i, j, k, io, jo, ko, n, key, ivar, nv
    real(sub2_dp) :: s, aex, dxo, dxn, off, lo, hi, acc
    integer, dimension(1:2, 1:sub2_nn) :: oi            !! old cells overlapping new cell i
    real(sub2_dp), dimension(1:2, 1:sub2_nn) :: ow      !! their overlap / dx_new
    real(sub2_dp), dimension(:,:,:,:), allocatable :: uo

    aex = sub2_ramparam%aexp
    if(aex <= sub2_box_aexp*(1.0D0 + sub2_box_remap_tol)) return
    if(sub2_ndim /= 3) return
    s   = sub2_box_aexp/aex
    n   = sub2_nn
    dxo = sub2_info%dx
    dxn = dxo*s
    off = 0.5D0*dble(n)*(dxo - dxn)                     !! new low edge in the old box
    !! 1D overlaps: new cell i = [off + (i-1) dxn, off + i dxn] in old-box coordinates
    oi = 1
    ow = 0.0D0
    do i=1, n
        lo = off + dble(i-1)*dxn
        hi = lo + dxn
        io = min(max(int(lo/dxo) + 1, 1), n)
        oi(1,i) = io
        ow(1,i) = (min(hi, dble(io)*dxo) - lo)/dxn
        if(ow(1,i) < 1.0D0 - 1.0D-12 .and. io < n) then
            oi(2,i) = io + 1
            ow(2,i) = 1.0D0 - ow(1,i)
        else
            oi(2,i) = io
            ow(1,i) = 1.0D0
            ow(2,i) = 0.0D0
        end if
    end do

    nv = sub2_nhydro + 1
    allocate(uo(1:n, 1:n, 1:n, 1:nv))
    do ind=1, sub2_info%indend
        if(.not. allocated(sub2_array(ind)%hydro)) cycle
        !$omp parallel do collapse(2) private(i,j,k,key) schedule(static)
        do k=1, n
            do j=1, n
                do i=1, n
                    key = sub2_keynto1(i,j,k)
                    uo(i,j,k,1:sub2_nhydro) = sub2_array(ind)%hydro(key,1:sub2_nhydro)
                    uo(i,j,k,nv) = sub2_array(ind)%phi(key)
                end do
            end do
        end do
        !$omp end parallel do
        !$omp parallel do collapse(2) private(i,j,k,key,io,jo,ko,ivar,acc) schedule(static)
        do k=1, n
            do j=1, n
                do i=1, n
                    key = sub2_keynto1(i,j,k)
                    do ivar=1, nv
                        acc = 0.0D0
                        do ko=1, 2
                            do jo=1, 2
                                do io=1, 2
                                    acc = acc + ow(io,i)*ow(jo,j)*ow(ko,k)*uo(oi(io,i),oi(jo,j),oi(ko,k),ivar)
                                end do
                            end do
                        end do
                        if(ivar <= sub2_nhydro) then
                            sub2_array(ind)%hydro(key,ivar) = acc
                        else
                            sub2_array(ind)%phi(key) = acc
                        end if
                    end do
                end do
            end do
        end do
        !$omp end parallel do
    end do
    deallocate(uo)

    call sub2_box_scale(s)
    if(sub2_ramparam%myid == 1) write(*,'(a,f9.5,a,es12.4,a,f8.5)') ' SUBSUB sub2_box_remap: aexp', aex, &
        & '  box', sub2_info%boxlen, '  factor', s
    sub2_box_aexp = aex
end subroutine sub2_box_remap
!!
!! The box and the tables that depend on dx scale by s (sub2_box_remap; sub2_restart_read
!! for a grid file written with another box).
subroutine sub2_box_scale(s)
    use sub2_commons
    implicit none
    real(sub2_dp), intent(in) :: s
    integer :: l, key
    real(sub2_dp), external :: sub2_sinkrinv
    sub2_info%boxlen = sub2_info%boxlen*s
    sub2_info%dx     = sub2_info%dx*s
    sub2_dist2 = sub2_dist2*s*s
    do key=1, sub2_info%ntot
        sub2_rinv(key) = sub2_sinkrinv(sqrt(sub2_dist2(key)))
    end do
    if(sub2_nacc > 0) then
        sub2_accr2  = sub2_accr2*s*s
        sub2_accoff = sub2_accoff*s
    end if
    if(sub2_nfb > 0) sub2_fboff = sub2_fboff*s
    sub2_fbr  = sub2_fbr*s
    sub2_jetr = sub2_jetr*s
    if(allocated(sub2_mg)) then
        do l=lbound(sub2_mg,1), ubound(sub2_mg,1)
            sub2_mg(l)%dx = sub2_mg(l)%dx*s
        end do
    end if
    sub2_rhop_id = -huge(1)
    sub2_phix_id = -huge(1)
end subroutine sub2_box_scale
