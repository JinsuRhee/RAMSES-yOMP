!################################################################
!################################################################
!################################################################
!################################################################
!! Inherit parameters from RAMSES
subroutine sub2_init_inherit()
    use amr_commons, only: bondi, boxlen, cooling, cosmo, drag_part, t2_star, &
         & eagn_k, eagn_t, f_ekagn, force_accretion, icoarse_max, icoarse_min, &
         & iogroupsizerep, isothermal, jetfrac, levelmin, m_refine, mad_jet, maximum_accretion, mloadagn, &
         & myid, namelist_file, ncpu, nlevelmax, nlevelsheld, no_accretion, nrestart, nvector, &
         & point_mass_sink, random_jet, rmerge, sink, sink_agn, sink_refine, spin_bh, tagn, vrel_merge, &
         & x_floor
    use pm_commons, only: ir_cloud, nsinkmax
    use hydro_commons, only: gamma, smallr, smallc
    use poisson_commons, only: gravity_type, gravity_params
#ifdef RT
    use rt_parameters, only: rt_AGN
#endif
    use sub2_commons
    implicit none

    !! External analytic potential (gravity_type < 0: self-gravity plus type -gravity_type)
    sub2_ramparam%ext_type = 0
    if(gravity_type < 0) sub2_ramparam%ext_type = -gravity_type
    sub2_ramparam%ext_par = 0.0D0
    sub2_ramparam%ext_par(1:min(10, size(gravity_params))) = gravity_params(1:min(10, size(gravity_params)))

    !! From amr_commons
    sub2_ramparam%lmax = nlevelmax
    sub2_ramparam%levelmin = levelmin
    sub2_ramparam%cosmo = cosmo
    sub2_ramparam%sink_refine = sink_refine
    sub2_ramparam%mrefine_on = all(m_refine(levelmin:nlevelmax-1) > -1.0D0)
    !! Accretion switches of RAMSES (sub2_accretion /= 'none' replaces the accretion of
    !! grow_bondi for the sinks with a grid, which needs the grow_bondi path)
    sub2_ramparam%bondi             = bondi
    sub2_ramparam%no_accretion      = no_accretion
    sub2_ramparam%maximum_accretion = maximum_accretion
    sub2_ramparam%force_accretion   = force_accretion
    !! AGN feedback of RAMSES (sub2_feedback replaces AGN_blast for the sinks with a grid)
    sub2_ramparam%sink_agn = sink_AGN
    sub2_ramparam%mad_jet  = mad_jet
    sub2_ramparam%eagn_t   = eAGN_T
    sub2_ramparam%eagn_k   = eAGN_K
    sub2_ramparam%x_floor  = X_floor
    sub2_ramparam%tagn     = TAGN
    sub2_ramparam%f_ek     = f_ekAGN
    sub2_ramparam%mload    = mloadAGN
    sub2_ramparam%jetfrac  = jetfrac
    call sub2_updateaexp()                                               !! aexp, factG, rho_tot
    sub2_ramparam%boxlen = boxlen
    sub2_ramparam%scale = boxlen/dble(icoarse_max - icoarse_min + 1)     !! as RAMSES: scale = boxlen/nx_loc
    sub2_ramparam%nlevelsheld = nlevelsheld
    sub2_ramparam%myid = myid
    sub2_ramparam%namelist_file = namelist_file
    sub2_ramparam%sink = sink
    sub2_ramparam%nrestart = nrestart
    sub2_ramparam%ncpu = ncpu
    sub2_ramparam%iogroupsizerep = IOGROUPSIZEREP

    !! From pm_commons
    sub2_ramparam%nsinkmax = nsinkmax
    sub2_ramparam%ir_cloud = ir_cloud
    sub2_ramparam%point_mass_sink = point_mass_sink     !! amr_parameters (&SMBH_PARAMS)
    sub2_ramparam%rmerge     = rmerge                   !! amr_parameters (sink mergers)
    sub2_ramparam%vrel_merge = vrel_merge
    sub2_ramparam%drag_part  = drag_part                !! amr_parameters (not used with sub2_on)
    sub2_ramparam%random_jet = random_jet               !! amr_parameters (not with sub2_smbh)
#ifdef RT
    sub2_ramparam%rt_agn     = rt_AGN                   !! rt_parameters (not with sub2_smbh)
#endif

    !! From hydro_commons (hydro_parameters): EOS, floors
    sub2_ramparam%gamma = gamma
    sub2_ramparam%smallr = smallr
    sub2_ramparam%smallc = smallc
    sub2_ramparam%smallp = smallc**2/gamma
    sub2_ramparam%efloor = sub2_ramparam%smallp/(gamma - 1.0D0)

    !! Radiative cooling: the grids cool with the RAMSES routine (sub2_cool_cells),
    !! standard path only; isothermal as coolfine1 (RAMSES applies it when cooling or
    !! T2_star > 0). The options the grids do not have: sub2_check_ramses.
    sub2_ramparam%cooling = cooling .or. (isothermal .and. t2_star > 0.0D0)
    sub2_ramparam%nvector = nvector

    !!----- Retrieve sink array
    allocate(sub2_sinkarray(1:sub2_ramparam%nsinkmax))

    call sub2_updatesink()

end subroutine sub2_init_inherit
!################################################################
!################################################################
!################################################################
!################################################################
!! RAMSES options SUB2 cannot run with, checked by sub2_init once sub2_on is known (a run
!! without SUB2 is not stopped): stop or message.
!!   NDIM /= 3                       : stop (the RAMSES side of SUB2 is three dimensional)
!!   neq_chem, RT or grackle cooling : stop (no chemistry or radiation in the grids)
!!   dust, delayed_cooling           : message; the boxes (one RAMSES cell per sink; the
!!       restriction gives the covered cells the grid energy) cool on the standard path
!!       without dust cooling, dust evolution or the delayed cooling switch; the dust and
!!       delay scalars stay with RAMSES (transport, the restriction keeps them)
!!   isothermal                      : message; the grids follow the polytrope
subroutine sub2_check_ramses()
    use amr_commons, only: ndim, myid, delayed_cooling, isothermal, neq_chem, dust, dust_chem, &
         & dust_cooling, dust_dest_within_cool
    use sub2_commons
    implicit none

    if(ndim /= 3) then
        if(myid == 1) call sub2_log('RAMSES NDIM must be 3 for SUB2', 'sub2_check_ramses')
        call sub2_cleanstop()
    end if
    if(neq_chem) then
        if(myid == 1) call sub2_log('cooling: neq_chem is not supported in the grids', 'sub2_check_ramses')
        call sub2_cleanstop()
    end if
    if(sub2_ramparam%cooling) then
#if defined(RT) || defined(grackle)
        if(myid == 1) call sub2_log('cooling: RT and grackle are not supported in the grids', 'sub2_check_ramses')
        call sub2_cleanstop()
#endif
        if(dust .or. dust_chem .or. dust_cooling .or. dust_dest_within_cool .or. &
            & (delayed_cooling .and. .not. isothermal)) then
            if(myid == 1) call sub2_log('cooling: dust and delayed_cooling are not in the grids; the boxes '// &
                & 'cool on the standard path (no dust cooling or dust evolution, no delayed cooling switch)', &
                & 'sub2_check_ramses')
        end if
        if(isothermal .and. myid == 1) call sub2_log('cooling: isothermal, the grids follow the polytrope', &
            & 'sub2_check_ramses')
    end if
end subroutine sub2_check_ramses
!################################################################
!################################################################
!################################################################
!################################################################
!! Current expansion factor (RAMSES aexp, changes every fine step in cosmo runs;
!! 1 for non-cosmological runs and in the test stub) and the gravitational
!! constant in code units, computed as RAMSES does (factG is a local variable
!! of the RAMSES sink routines; force_fine uses 4 pi factG):
!!   factG = 1                          non-cosmological (code units with G = 1)
!!   factG = 3/(8 pi) omega_m aexp      cosmological
!! and the mean density subtracted by the RAMSES Poisson solver (rho_tot,
!! set in pm/rho_fine.f90 at levelmin): box mean if nboundary = 0, else 0.
!! Called by sub2_init_inherit and sub2_fine_update.
subroutine sub2_updateaexp()
    use amr_commons, only: aexp, cosmo, omega_m, rho_tot
    use sub2_commons
    implicit none

    sub2_ramparam%aexp  = aexp
    call sub2_updateunits()
    sub2_ramparam%factG = 1.0D0
    if(cosmo) sub2_ramparam%factG = 3.0D0/(8.0D0*acos(-1.0D0))*omega_m*aexp
    sub2_ramparam%rho_tot = rho_tot

end subroutine sub2_updateaexp
!################################################################
!################################################################
!################################################################
!################################################################
!! Temperature scale, speed of light (code unit) and the temperature cap of the AGN
!! feedback, as AGN_blast computes them (units, T2maxAGN aexp); with aexp.
subroutine sub2_updateunits()
    use amr_commons, only: aexp, T2maxAGN
    use sub2_commons
    implicit none
    real(sub2_dp) :: scale_nH, scale_T2, scale_l, scale_d, scale_t, scale_v

    call units(scale_l, scale_t, scale_d, scale_v, scale_nH, scale_T2)
    sub2_ramparam%scale_t2 = scale_T2
    sub2_ramparam%clight   = 3.0D10/scale_v
    sub2_ramparam%eddpref  = 4.0D0*acos(-1.0D0)*6.67D-8*1.66D-24/(6.652D-25*3.0D10)*scale_t
    sub2_ramparam%t2max    = T2maxAGN*aexp
    sub2_agn%t2max         = sub2_agn%t2max_k*aexp           !! 0 until sub2_init_readparam sets t2max_k

end subroutine sub2_updateunits
!################################################################
!################################################################
!################################################################
!################################################################
!! Copy the RAMSES sink list (replicated on every rank, no MPI) into sub2_sinkarray.
!!   Called at the coarse step (sub2_coarse) and at every fine step (sub2_fine_update).
!!   Sink indices change only in create_sink (coarse), so within a coarse step
!!   index i of sub2_sinkarray is the same sink at every fine step.
subroutine sub2_updatesink
    use amr_commons, only: ndim, eddington_limit, spin_bh
    use pm_commons, only: bhspin, dmbhoverdt, dmedoverdt, eps_sink, esave, idsink, jsink, msink, nsink, &
         & spinmag, vsink, xsink
    use sub2_commons
    implicit none
    
    !! Local variables
    integer :: i

    sub2_ramparam%nsink = nsink

    if(sub2_ramparam%nsink > 0) then
        do i=1, sub2_ramparam%nsink
            sub2_sinkarray(i)%sink_id = idsink(i)
            sub2_sinkarray(i)%sink_mass = msink(i)
            sub2_sinkarray(i)%sink_pos(1:3)    = 0.0D0
            sub2_sinkarray(i)%sink_pos(1:ndim) = xsink(i,1:ndim)
            sub2_sinkarray(i)%sink_vel(1:3)    = 0.0D0
            sub2_sinkarray(i)%sink_vel(1:ndim) = vsink(i,1:ndim)
            !! Accretion limit as in grow_bondi: none, or the Eddington rate of the
            !! last grow_bondi (eddington_limit), or 0 while RAMSES holds back accretion
            !! until the saved AGN energy is released (Esave /= 0)
            sub2_sinkarray(i)%mdot_max = -1.0D0
            if(eddington_limit .and. allocated(dMEdoverdt)) sub2_sinkarray(i)%mdot_max = dMEdoverdt(i)
            !! AGN feedback: Eddington rate, radiative efficiency, spin, jet axis (as AGN_blast)
            sub2_sinkarray(i)%mdot_edd = 0.0D0
            if(allocated(dMEdoverdt)) sub2_sinkarray(i)%mdot_edd = dMEdoverdt(i)
            sub2_sinkarray(i)%mdot_bh = 0.0D0
            if(allocated(dMBHoverdt)) sub2_sinkarray(i)%mdot_bh = dMBHoverdt(i)
            sub2_sinkarray(i)%eps_r = 0.1D0
            if(spin_bh .and. allocated(eps_sink)) sub2_sinkarray(i)%eps_r = eps_sink(i)
            !! sub2_agn_eps: own radiative efficiency, and the Eddington rate with it
            if(sub2_agn%eps > 0.0D0) then
                sub2_sinkarray(i)%eps_r    = sub2_agn%eps
                sub2_sinkarray(i)%mdot_edd = sub2_ramparam%eddpref*msink(i)/sub2_agn%eps
            end if
            sub2_sinkarray(i)%spinmag = 0.0D0
            if(allocated(spinmag)) sub2_sinkarray(i)%spinmag = spinmag(i)
            !! jet axis (sub2_agn_jaxis): as RAMSES AGN_blast (bhspin with spin_bh, else
            !! jsink), bhspin, jsink or a fixed vector
            sub2_sinkarray(i)%jaxis = 0.0D0
            select case(sub2_agn%jaxis)
            case(1)
                if(allocated(bhspin)) sub2_sinkarray(i)%jaxis(1:ndim) = bhspin(i,1:ndim)
            case(2)
                if(allocated(jsink)) sub2_sinkarray(i)%jaxis(1:ndim) = jsink(i,1:ndim)
            case(3)
                sub2_sinkarray(i)%jaxis = sub2_agn%jvec
            case default
                if(spin_bh) then
                    if(allocated(bhspin)) sub2_sinkarray(i)%jaxis(1:ndim) = bhspin(i,1:ndim)
                else
                    if(allocated(jsink)) sub2_sinkarray(i)%jaxis(1:ndim) = jsink(i,1:ndim)
                end if
            end select
            if(allocated(Esave)) then
                if(Esave(i) /= 0.0D0) sub2_sinkarray(i)%mdot_max = 0.0D0
            end if
        end do
    end if
end subroutine
!################################################################
!################################################################
!################################################################
!################################################################
!! Position and velocity of sink isink set by SUB2 (nbody satellites, sub2_nbody_step).
!! The sink arrays are replicated: every rank writes the same values.
subroutine sub2_setsink(isink, x, v)
    use amr_commons, only: ndim
    use pm_commons, only: xsink, vsink
    implicit none
    integer, intent(in) :: isink
    real(kind=8), dimension(1:3), intent(in) :: x, v
    xsink(isink,1:ndim) = x(1:ndim)
    vsink(isink,1:ndim) = v(1:ndim)
end subroutine sub2_setsink
!################################################################
!################################################################
!################################################################
!################################################################
!! Host cell (leaf cell containing the sink) of the flagged sinks.
!!   Fills sub2_sinkarray(j)%cell_u for every j with
!!   isflag(j) = .true.  (RAMSES uold: rho, rho*vx, rho*vy, rho*vz, E)
!!
!!   The host cell lives on the rank whose domain contains the sink, which is
!!   generally not the rank owning the sub2_array. So:
!!     1. every rank finds the domain owner with cmp_cpumap (Hilbert/bisection,
!!        same answer on every rank), the domain owner walks its tree down to
!!        the leaf cell and fills a buffer,
!!     2. one MPI_ALLREDUCE (sum) of the buffer over all flagged sinks.
!!   COLLECTIVE: every rank must call it with the same isflag.
!!   Called only for new sinks at a coarse step -> a few values, once.
subroutine sub2_get_hostcell(isflag, n)
    use amr_commons, only: boxlen, dp, icoarse_max, icoarse_min, jcoarse_min, kcoarse_min, myid, ncoarse, &
         & ndim, ngridmax, nvector, nx, ny, nz, son, xg
    use pm_commons, only: xsink
    use hydro_commons, only: uold
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none

    integer :: n
    logical, dimension(1:n) :: isflag

    !! Local variables
    integer, parameter :: nbuf = sub2_ncellvar + 1   !! cell_u, found
    integer :: j, k, nflg, idim, ilevel, igrid, ind_cell, ind, nx_loc
    integer, dimension(1:3) :: icoarse, ichild, nxyz
    integer, dimension(1:nvector) :: cpu
    real(dp) :: scale
    real(dp), dimension(1:3) :: xx, skip_loc
    real(dp), dimension(1:nvector,1:ndim) :: xcpu
    real(dp), dimension(:,:), allocatable :: buf, buf_all
#ifndef WITHOUTMPI
    integer :: info
#endif

    nflg = count(isflag)
    if(nflg == 0) return

    nx_loc = icoarse_max - icoarse_min + 1
    scale  = boxlen/dble(nx_loc)
    skip_loc = (/dble(icoarse_min), dble(jcoarse_min), dble(kcoarse_min)/)
    nxyz = (/nx, ny, nz/)

    allocate(buf(1:nbuf, 1:nflg), buf_all(1:nbuf, 1:nflg))
    buf = 0.0D0

    k = 0
    do j=1, n
        if(.not. isflag(j)) cycle
        k = k + 1

        !! Position in coarse-grid units (same units as xg), periodic wrap
        do idim=1, 3
            xx(idim) = xsink(j,idim)/scale + skip_loc(idim)
            if(xx(idim) <  0.0D0)           xx(idim) = xx(idim) + dble(nxyz(idim))
            if(xx(idim) >= dble(nxyz(idim))) xx(idim) = xx(idim) - dble(nxyz(idim))
        end do

        !! Domain owner of the position
        xcpu(1,1:ndim) = xx(1:ndim)
        call cmp_cpumap(xcpu, cpu, 1)
        if(cpu(1) /= myid) cycle

        !! Coarse cell (level 0) containing xx
        do idim=1, 3
            icoarse(idim) = min(max(int(xx(idim)), 0), nxyz(idim)-1)
        end do
        ind_cell = 1 + icoarse(1) + icoarse(2)*nx + icoarse(3)*nx*ny
        ilevel   = 0

        !! Walk down to the leaf cell
        do
            igrid = son(ind_cell)
            if(igrid == 0) exit
            do idim=1, 3
                ichild(idim) = 0
                if(xx(idim) >= xg(igrid,idim)) ichild(idim) = 1
            end do
            ind      = 1 + ichild(1) + 2*ichild(2) + 4*ichild(3)
            ind_cell = ncoarse + (ind-1)*ngridmax + igrid
            ilevel   = ilevel + 1
        end do

        buf(1:sub2_ncellvar, k) = uold(ind_cell, 1:sub2_ncellvar)
        buf(sub2_ncellvar+1, k) = 1.0D0
    end do

#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(buf, buf_all, nbuf*nflg, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
#else
    buf_all = buf
#endif

    k = 0
    do j=1, n
        if(.not. isflag(j)) cycle
        k = k + 1

        !! Exactly one rank must have found the cell
        if(nint(buf_all(sub2_ncellvar+1, k)) /= 1) then
            if(myid == 1) call sub2_log('host cell not found by exactly one rank', 'sub2_get_hostcell')
            call sub2_cleanstop()
        end if

        sub2_sinkarray(j)%cell_u(1:sub2_ncellvar) = buf_all(1:sub2_ncellvar, k)
    end do

    deallocate(buf, buf_all)

end subroutine sub2_get_hostcell
!################################################################
!################################################################
!################################################################
!################################################################
!! Live boundary condition: RAMSES leaf cells around every sink, delivered to
!! the rank that owns the sink's sub2_array.  COLLECTIVE (every rank calls it).
!!
!!   1. Extraction (local, no MPI): each rank walks its AMR tree (depth first)
!!      from the coarse cells overlapping the box around each sink and records
!!      every LEAF cell with cpu_map == myid that overlaps
!!        [xsink - hb, xsink + hb]
!!      in the active dimensions (hb = 0, i.e. the cell holding the sink, in the
!!      inactive ones), with (L = sub2 box = finest RAMSES cell size)
!!        livebc1 : hb = L/2 + dx_sub          (grid + ghost layer; 8 cells, 27 at most)
!!        livebc2, splitbc2, sinkbc2, massbc2 : hb = 2 L + dx_sub     (+ the 3^3 stencils of the ghost cells)
!!        livebc3, splitbc3, sinkbc3, massbc3 : hb = 5 L/2 + dx_sub   (+ the 4^3 stencils)
!!      livebc2/3: a leaf coarser than L is split into virtual cells of size L
!!      (only those overlapping the box are recorded), with
!!        uold, f : copied,   phi = phi_c - f_c.(x_child - x_c)
!!      and the level of the original cell, so the received cells form a
!!      complete lattice of finest cells (sub2_set_ghost_live).
!!      A leaf belongs to one rank only -> no duplicates.
!!      Every rank checks every sink; ranks without the region stop at the first
!!      non-refined (non local) cell.
!!      Cell rule of RAMSES find_grid_containing: a cell is (xlo, xhi].
!!   2. Exchange: records are sent to the owner rank of their sink
!!      (task controller, sub2_task_rank(isink)) with one MPI_ALLTOALL (counts)
!!      and one MPI_ALLTOALLV (records).
!!   3. Received records are grouped by local grid:
!!        sub2_bc(:, sub2_bc_off(i)+1 : sub2_bc_off(i+1))  belong to sub2_array(i)
!!   Values are raw RAMSES values (lab frame) at the time of the call.
!!   Two extraction passes (count, fill), each OpenMP-parallel over sinks.
!!   ndim = 3 only (RAMSES side).
subroutine sub2_get_bccells()
    use amr_commons, only: boxlen, cpu_map, dp, icoarse_max, icoarse_min, jcoarse_min, kcoarse_min, metal, &
         & myid, ncoarse, ncpu, ndim, ngridmax, nlevelmax, nx, ny, nz, son, xg, z_ave
    use pm_commons, only: nsink, xsink
    use hydro_commons, only: imetal, smallr, uold
    use poisson_commons, only: phi, f
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none

    !! Local variables
    integer :: isink, i, k, kk, nsend, nrecv, nx_loc, nstack, irank, idim
    logical :: lsplit
    real(dp) :: lfine
    integer, dimension(1:3) :: nxyz
    integer, dimension(:), allocatable :: ncount, ioff, iown, loc, ngrid
    integer, dimension(:), allocatable :: scnt, sdsp, rcnt, rdsp, rpos
    real(dp) :: scale
    real(dp), dimension(1:3) :: skip_loc, hb
    real(dp), dimension(:,:), allocatable :: sbuf, rbuf
    logical, dimension(1:3) :: period
    logical :: lgrav
#ifndef WITHOUTMPI
    integer :: info
#endif

    sub2_nbc = 0
    lgrav = allocated(phi) .and. allocated(f)      !! RAMSES poisson = .false.: no potential
    if(.not. allocated(sub2_bc_off)) allocate(sub2_bc_off(1:sub2_ramparam%nsinkmax+1))
    sub2_bc_off = 0
    if(nsink == 0) return

    nx_loc   = icoarse_max - icoarse_min + 1
    scale    = boxlen/dble(nx_loc)
    skip_loc = (/dble(icoarse_min), dble(jcoarse_min), dble(kcoarse_min)/)
    nxyz     = (/nx, ny, nz/)
    period   = (/nx == 1, ny == 1, nz == 1/)
    nstack   = 8*(nlevelmax + 2)

    !! Half width of the region: half box + one ghost layer (+ interpolation stencils of
    !! RAMSES cells of the SUB2 level) in the active dims, 0 in the inactive dims
    lfine  = sub2_info%lcell
    lsplit = (sub2_bc_mode == sub2_bc_live2 .or. sub2_bc_mode == sub2_bc_live3 .or. sub2_bc_issplit)
    hb = 0.0D0
    select case(sub2_bc_mode)
    case(sub2_bc_live2, sub2_bc_split2, sub2_bc_sink2, sub2_bc_mass2)
        hb(1:sub2_ndim) = 0.5D0*sub2_info%boxlen + 1.5D0*lfine + sub2_info%dx
    case(sub2_bc_live3, sub2_bc_split3, sub2_bc_sink3, sub2_bc_mass3)
        hb(1:sub2_ndim) = 0.5D0*sub2_info%boxlen + 2.0D0*lfine + sub2_info%dx
    case default
        hb(1:sub2_ndim) = 0.5D0*sub2_info%boxlen + sub2_info%dx
    end select

    !! Periodic images of the box must not overlap (else a cell is found twice)
    do idim=1, 3
        if(period(idim) .and. 2.0D0*hb(idim) > boxlen) then
            if(myid == 1) call sub2_log('sub2 box larger than the periodic box', 'sub2_get_bccells')
            call sub2_cleanstop()
        end if
    end do

    if(sub2_debug .and. sub2_ntask /= nsink) then
        if(myid == 1) call sub2_log('task controller out of date (ntask /= nsink)', 'sub2_get_bccells')
        call sub2_cleanstop()
    end if

    allocate(ncount(1:nsink), ioff(1:nsink), iown(1:nsink))
    allocate(scnt(1:ncpu), sdsp(1:ncpu), rcnt(1:ncpu), rdsp(1:ncpu))

    !!----- 1. Extraction, pass 1: count per sink
    !$omp parallel do private(isink) schedule(dynamic)
    do isink=1, nsink
        call walk_sink(isink, .false., 0, ncount(isink))
    end do
    !$omp end parallel do

    !! Send buffer ordered by destination rank, then by sink
    do isink=1, nsink
        iown(isink) = sub2_task_rank(isink)        !! sink index = task index (sub2_coarse)
        !! no grid (absorbed in this coarse step, sub2_merge_check): no cells
        if(iown(isink) < 1) then
            iown(isink) = 1
            ncount(isink) = 0
        end if
    end do
    scnt = 0
    do isink=1, nsink
        scnt(iown(isink)) = scnt(iown(isink)) + ncount(isink)
    end do
    sdsp(1) = 0
    do irank=2, ncpu
        sdsp(irank) = sdsp(irank-1) + scnt(irank-1)
    end do
    nsend = sdsp(ncpu) + scnt(ncpu)
    rcnt  = sdsp                                    !! running position per rank
    do isink=1, nsink
        ioff(isink) = rcnt(iown(isink))
        rcnt(iown(isink)) = rcnt(iown(isink)) + ncount(isink)
    end do

    !!----- 1. Extraction, pass 2: fill
    allocate(sbuf(1:sub2_bc_nvar, 1:max(nsend,1)))
    !$omp parallel do private(isink) schedule(dynamic)
    do isink=1, nsink
        if(ncount(isink) > 0) call walk_sink(isink, .true., ioff(isink), ncount(isink))
    end do
    !$omp end parallel do

    !!----- 2. Exchange (counts and displacements in number of reals)
#ifndef WITHOUTMPI
    call MPI_ALLTOALL(scnt, 1, MPI_INTEGER, rcnt, 1, MPI_INTEGER, MPI_COMM_WORLD, info)
#else
    rcnt = scnt
#endif
    rdsp(1) = 0
    do irank=2, ncpu
        rdsp(irank) = rdsp(irank-1) + rcnt(irank-1)
    end do
    nrecv = rdsp(ncpu) + rcnt(ncpu)
    allocate(rbuf(1:sub2_bc_nvar, 1:max(nrecv,1)))
#ifndef WITHOUTMPI
    call MPI_ALLTOALLV(sbuf, scnt*sub2_bc_nvar, sdsp*sub2_bc_nvar, MPI_DOUBLE_PRECISION, &
                     & rbuf, rcnt*sub2_bc_nvar, rdsp*sub2_bc_nvar, MPI_DOUBLE_PRECISION, MPI_COMM_WORLD, info)
#else
    if(nrecv > 0) rbuf(:, 1:nrecv) = sbuf(:, 1:nrecv)
#endif

    !!----- 3. Group by local grid
    allocate(loc(1:nsink), ngrid(1:max(sub2_info%indend,1)), rpos(1:max(sub2_info%indend,1)))
    loc = 0
    do i=1, sub2_info%indend
        loc(sub2_array(i)%sink_ind) = i
    end do
    ngrid = 0
    do k=1, nrecv
        i = loc(nint(rbuf(sub2_bc_sink, k)))
        if(i == 0) then
            call sub2_log('received a cell of a sink not owned here', 'sub2_get_bccells')
            call sub2_cleanstop()
        end if
        ngrid(i) = ngrid(i) + 1
    end do
    sub2_bc_off(1) = 0
    do i=1, sub2_info%indend
        sub2_bc_off(i+1) = sub2_bc_off(i) + ngrid(i)
        rpos(i) = sub2_bc_off(i)
    end do

    !! Buffer: grow only (kept between fine steps)
    kk = 0
    if(allocated(sub2_bc)) kk = size(sub2_bc, 2)
    if(nrecv > kk) then
        if(allocated(sub2_bc)) deallocate(sub2_bc)
        allocate(sub2_bc(1:sub2_bc_nvar, 1:max(nrecv, kk + kk/2)))
    end if
    do k=1, nrecv
        i = loc(nint(rbuf(sub2_bc_sink, k)))
        rpos(i) = rpos(i) + 1
        sub2_bc(:, rpos(i)) = rbuf(:, k)
    end do
    sub2_nbc = nrecv

    if(sub2_debug) then
        write(*,'(a,i6,a,i8,a,i8)') ' SUBSUB sub2_get_bccells: myid =', myid, '   sent =', nsend, '   received =', nrecv
    end if

    deallocate(ncount, ioff, iown, scnt, sdsp, rcnt, rdsp, sbuf, rbuf, loc, ngrid, rpos)

contains
    !! Walk the tree for every periodic image of the box around isink.
    !!   fill = .false. : count only (nrec out)
    !!   fill = .true.  : write sbuf(:, off+1 .. off+nrec)
    subroutine walk_sink(isink, fill, off, nrec)
        integer, intent(in) :: isink, off
        logical, intent(in) :: fill
        integer, intent(inout) :: nrec

        integer :: idim, i1, i2, i3
        integer, dimension(1:3) :: nimg
        real(dp), dimension(1:3,1:3) :: shift
        real(dp), dimension(1:3) :: xs, xsi

        nrec = 0
        xs(1:3) = 0.0D0
        xs(1:ndim) = xsink(isink, 1:ndim)

        do idim=1, 3
            nimg(idim) = 1
            shift(1, idim) = 0.0D0
            if(period(idim)) then
                if(xs(idim) - hb(idim) < 0.0D0) then
                    nimg(idim) = nimg(idim) + 1
                    shift(nimg(idim), idim) = boxlen
                end if
                if(xs(idim) + hb(idim) > boxlen) then
                    nimg(idim) = nimg(idim) + 1
                    shift(nimg(idim), idim) = -boxlen
                end if
            end if
        end do

        do i3=1, nimg(3)
            do i2=1, nimg(2)
                do i1=1, nimg(1)
                    xsi = xs + (/shift(i1,1), shift(i2,2), shift(i3,3)/)
                    call walk_image(isink, xsi, fill, off, nrec)
                end do
            end do
        end do
    end subroutine walk_sink

    !! Depth-first walk from every coarse cell that overlaps the box around xsi
    subroutine walk_image(isink, xsi, fill, off, nrec)
        integer, intent(in) :: isink, off
        real(dp), dimension(1:3), intent(in) :: xsi
        logical, intent(in) :: fill
        integer, intent(inout) :: nrec

        integer :: idim, ic, jc, kc, ind, ii, jj, kk, igrid, ind_cell, lev, nst, nsub
        integer :: m1, m2, m3
        integer, dimension(1:3) :: clo, chi, mlo, mhi
        integer, dimension(1:nstack) :: cst, lst
        real(dp), dimension(1:3,1:nstack) :: xst
        real(dp), dimension(1:3) :: xc, xcp, xlo, xch
        real(dp) :: dxc, dxl

        do idim=1, 3
            clo(idim) = max(floor((xsi(idim) - hb(idim))/scale + skip_loc(idim)), 0)
            chi(idim) = min(floor((xsi(idim) + hb(idim))/scale + skip_loc(idim)), nxyz(idim)-1)
        end do

        do kc=clo(3), chi(3)
        do jc=clo(2), chi(2)
        do ic=clo(1), chi(1)
            nst = 1
            cst(1)   = 1 + ic + jc*nx + kc*nx*ny
            lst(1)   = 0
            xst(:,1) = (/dble(ic), dble(jc), dble(kc)/) + 0.5D0

            do while(nst > 0)
                ind_cell = cst(nst)
                lev      = lst(nst)
                xc       = xst(:,nst)
                nst      = nst - 1

                if(.not. overlaps(xc, lev, xsi)) cycle

                igrid = son(ind_cell)
                if(igrid > 0) then
                    dxc = 0.5D0**(lev+2)
                    do ind=1, 8
                        ii = mod(ind-1, 2)
                        jj = mod((ind-1)/2, 2)
                        kk = (ind-1)/4
                        nst = nst + 1
                        cst(nst)   = ncoarse + (ind-1)*ngridmax + igrid
                        lst(nst)   = lev + 1
                        xst(:,nst) = xg(igrid,1:3) + dble((/2*ii-1, 2*jj-1, 2*kk-1/))*dxc
                    end do
                else if(cpu_map(ind_cell) == myid) then
                    dxl = scale*0.5D0**lev
                    xcp = (xc - skip_loc)*scale                  !! cell centre (code unit)
                    if(lsplit .and. dxl > 1.5D0*lfine) then
                        !! Virtual cells of size lfine that overlap the box (same (xlo, xhi] rule)
                        nsub = nint(dxl/lfine)
                        do idim=1, 3
                            xlo(idim) = xcp(idim) - 0.5D0*dxl
                            mlo(idim) = max(0, ceiling((xsi(idim) - hb(idim) - xlo(idim))/lfine - 1.0D0))
                            mhi(idim) = min(nsub-1, ceiling((xsi(idim) + hb(idim) - xlo(idim))/lfine) - 1)
                        end do
                        do m3=mlo(3), mhi(3)
                        do m2=mlo(2), mhi(2)
                        do m1=mlo(1), mhi(1)
                            nrec = nrec + 1
                            if(fill) then
                                xch = xlo + (dble((/m1, m2, m3/)) + 0.5D0)*lfine
                                call put(off + nrec, xch - xsi, lfine, lev, ind_cell, &
                                       & phiat(ind_cell, xcp, xch - xcp), isink, xcp)
                            end if
                        end do
                        end do
                        end do
                    else
                        nrec = nrec + 1
                        if(fill) call put(off + nrec, xcp - xsi, dxl, lev, ind_cell, phiat(ind_cell, xcp, xcp - xcp), &
                            & isink, xcp)
                    end if
                end if
            end do
        end do
        end do
        end do
    end subroutine walk_image

    !! RAMSES potential of ind_cell (centre xcc) extrapolated by dxr with its force,
    !! phi - f.dxr; 0 without gravity (RAMSES poisson = .false.: phi, f not allocated)
    real(dp) function phiat(ic, xcc, dxr)
        integer, intent(in) :: ic
        real(dp), dimension(1:3), intent(in) :: xcc, dxr
        real(dp), dimension(1:3) :: fs
        phiat = 0.0D0
        if(.not. lgrav) return
        call fself(ic, xcc, fs)
        phiat = phi(ic) - sum(fs(1:ndim)*dxr(1:ndim))
    end function phiat

    !! RAMSES force of ind_cell (centre xcc) without the external analytic part
    !! (gravity_type < 0): phi holds the self-gravity only, f also the external
    !! acceleration; the grids add the external potential themselves (sub2_poisson)
    subroutine fself(ic, xcc, fs)
        integer, intent(in) :: ic
        real(dp), dimension(1:3), intent(in) :: xcc
        real(dp), dimension(1:3), intent(out) :: fs
        real(dp) :: pe
        real(dp), dimension(1:3) :: ge
        fs = 0.0D0
        fs(1:ndim) = f(ic, 1:ndim)
        if(sub2_ramparam%ext_type /= 0) then
            call sub2_extpot(sub2_ramparam%ext_type, sub2_ramparam%ext_par, sub2_ramparam%boxlen, xcc, pe, ge)
            fs = fs - ge
        end if
    end subroutine fself

    !! One record: cell centre relative to the sink image, size, level, RAMSES
    !! values of ind_cell (lab frame), its force without the external part and the
    !! potential phiv (xcc: cell centre in the box)
    subroutine put(k, xrel, dxr, lev, ind_cell, phiv, isink, xcc)
        integer, intent(in) :: k, lev, ind_cell, isink
        real(dp), dimension(1:3), intent(in) :: xrel, xcc
        real(dp), intent(in) :: dxr, phiv
        real(dp), dimension(1:3) :: fs

        sbuf(sub2_bc_x:sub2_bc_x+2, k) = xrel
        sbuf(sub2_bc_dx, k)   = dxr
        sbuf(sub2_bc_lev, k)  = dble(lev)
        sbuf(sub2_bc_u:sub2_bc_u+sub2_ncellvar-1, k) = uold(ind_cell, 1:sub2_ncellvar)
        sbuf(sub2_bc_f:sub2_bc_f+2, k) = 0.0D0
        if(lgrav) then
            call fself(ind_cell, xcc, fs)
            sbuf(sub2_bc_f:sub2_bc_f+ndim-1, k) = fs(1:ndim)
        end if
        sbuf(sub2_bc_phi, k)  = phiv
        sbuf(sub2_bc_sink, k) = dble(isink)
        if(metal) then
            sbuf(sub2_bc_z, k) = uold(ind_cell, imetal)/max(uold(ind_cell, 1), smallr)/0.02D0
        else
            sbuf(sub2_bc_z, k) = z_ave
        end if
    end subroutine put

    !! .true. if the cell (xlo, xhi] (centre xc in coarse-grid units, level lev)
    !! overlaps the box [xsi - hb, xsi + hb] in every dimension
    logical function overlaps(xc, lev, xsi)
        real(dp), dimension(1:3), intent(in) :: xc, xsi
        integer, intent(in) :: lev

        integer :: idim
        real(dp) :: half, xlo, xhi

        overlaps = .false.
        half = 0.5D0**(lev+1)
        do idim=1, 3
            xlo = (xc(idim) - half - skip_loc(idim))*scale
            xhi = (xc(idim) + half - skip_loc(idim))*scale
            if(xhi < xsi(idim) - hb(idim) .or. xlo >= xsi(idim) + hb(idim)) return
        end do
        overlaps = .true.
    end function overlaps
end subroutine sub2_get_bccells
!################################################################
!################################################################
!################################################################
!################################################################
!! Run log (collective): the counters a(1:sub2_nlg) of every rank (sub2_commons,
!! summed over the fine steps since the last log) are gathered on rank 1, which writes
!!   SUBSUB <label> fine steps <first> - <last>  dt  grids (total, per rank min/max)
!!     subcycle : sub-steps, total and per grid and fine step (avg, min, max)
!!     poisson  : solves, iterations per solve (avg, max)
!!     time [s] : per routine, of the slowest rank (largest total), and the
!!                imbalance = max/mean of the total over the ranks
!!   label: 'fine' (sub2_fine, every sub2_log_fine steps) or 'coarse' (sub2_coarse)
!!   dt   : last fine step
subroutine sub2_log_write(label, a, dt)
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none

    character(len=*), intent(in) :: label
    real(sub2_dp), dimension(1:sub2_nlg), intent(in) :: a
    real(sub2_dp), intent(in) :: dt

    !! Local variables
    integer :: ncpu, islow, nfine
    real(sub2_dp), dimension(:,:), allocatable :: all
    real(sub2_dp) :: ngrid, nsub, nsmin, nsmax, nsol, nit, nitmax, tmean, gmin, gmax
    character(len=6) :: lab
#ifndef WITHOUTMPI
    integer :: info
#endif

    ncpu = max(sub2_ramparam%ncpu, 1)
    allocate(all(1:sub2_nlg, 1:ncpu))
#ifndef WITHOUTMPI
    call MPI_GATHER(a, sub2_nlg, MPI_DOUBLE_PRECISION, all, sub2_nlg, MPI_DOUBLE_PRECISION, &
        & 0, MPI_COMM_WORLD, info)
#else
    all(:,1) = a
#endif

    if(sub2_ramparam%myid == 1) then
        nfine = nint(all(sub2_lg_nfine, 1))
        ngrid  = sum(all(sub2_lg_ngrid, :))
        gmin   = minval(all(sub2_lg_ngrid, :))/dble(max(nfine,1))
        gmax   = maxval(all(sub2_lg_ngrid, :))/dble(max(nfine,1))
        nsub   = sum(all(sub2_lg_nsub, :))
        nsmin  = minval(all(sub2_lg_nsubmin, :))
        nsmax  = maxval(all(sub2_lg_nsubmax, :))
        nsol   = sum(all(sub2_lg_psolve, :))
        nit    = sum(all(sub2_lg_piter, :))
        nitmax = maxval(all(sub2_lg_pimax, :))
        islow  = maxloc(all(sub2_lg_tot, :), dim=1)
        tmean  = sum(all(sub2_lg_tot, :))/dble(ncpu)
        if(ngrid == 0.0D0) nsmin = 0.0D0

        lab = label
        write(*,'(a,a6,a,i8,a,i8,a,es11.4,a,i6,a,i5,a,i5,a)') ' SUBSUB ', lab, ': fine steps', &
            & sub2_nfine - nfine + 1, ' -', sub2_nfine, '   dt =', dt, '   grids', nint(ngrid/dble(max(nfine,1))), &
            & '  (per rank: min', nint(gmin), '  max', nint(gmax), ')'
        write(*,'(a,i10,a,f8.1,a,i7,a,i7)') '   subcycle : total', nint(nsub), &
            & '   per grid and fine step: avg', nsub/max(ngrid, 1.0D0), '  min', nint(nsmin), '  max', nint(nsmax)
        write(*,'(a,i10,a,f8.1,a,i7)') '   poisson  : solves', nint(nsol), &
            & '   iter/solve: avg', nit/max(nsol, 1.0D0), '  max', nint(nitmax)
        write(*,'(a,8(a,es9.2),a,i6,a,f6.2,a)') '   time [s] :', &
            & ' boundary', all(sub2_lg_bnd, islow), '  poisson', all(sub2_lg_pois, islow), &
            & '  kick', all(sub2_lg_kick, islow), '  hydro', all(sub2_lg_hydro, islow), &
            & '  visc', all(sub2_lg_visc, islow), &
            & '  courant', all(sub2_lg_cfl, islow), '  update', all(sub2_lg_upd, islow), &
            & '  total', all(sub2_lg_tot, islow), &
            & '   (slowest rank', islow, ', imbalance', all(sub2_lg_tot, islow)/max(tmean, tiny(1.0D0)), ')'
    end if

    deallocate(all)

end subroutine sub2_log_write
!################################################################
!################################################################
!################################################################
!################################################################
!! Radiative cooling of nc cells of a grid over dt (code units) with the RAMSES
!! routine, as coolfine1 (hydro/cooling_fine.f90) does it for its leaf cells on the
!! standard path (no RT, grackle, dust, delayed cooling): T2 = T/mu, minus the
!! polytropic floor (jeans_ncells or T2_star, g_star), self-shielding boost,
!! solve_cooling at constant nH over dt, the floor added back.
!!   rho(1:nc)  : density (code units)
!!   eint(1:nc) : internal energy per volume (code units), in and out
!!   zsol       : metallicity (solar units)
!! nc <= nvector. Thread safe (called in an OpenMP loop, as coolfine1).
subroutine sub2_cool_cells(nc, rho, eint, zsol, dt)
    use amr_commons, only: aexp, boxlen, cosmo, del_star, dp, g_star, h0, jeans_ncells, n_star, nchem, ndust, &
         & nlevelmax, nlevelsheld, nvector, omega_b, self_shielding, t2_star, t2max, isothermal
    use hydro_commons, only: gamma, smallr
    use cooling_module, only: solve_cooling, X, mH, rhoc, T2_min_fix
    implicit none
    integer, intent(in) :: nc
    real(dp), dimension(1:nc), intent(in) :: rho
    real(dp), dimension(1:nc), intent(inout) :: eint
    real(dp), intent(in) :: zsol, dt

    integer :: i
    real(dp) :: scale_nH, scale_T2, scale_l, scale_d, scale_t, scale_v
    real(dp) :: nISM, nCOM, polytropic_constant
    real(kind=8) :: dtcool
    real(kind=8), dimension(1:nvector) :: nH, T2, T2min, delta_T2, zs, boost, sigma
    real(kind=8), dimension(1:nvector,1:max(ndust,1)) :: fdust
#if NCHEM>0
    real(kind=8), dimension(1:nvector,1:nchem) :: zchem
    real(dp), dimension(1:max(ndust,1),1:4) :: dM_dust_add
#endif

    if(nc <= 0) return
    call units(scale_l, scale_t, scale_d, scale_v, scale_nH, scale_T2)

    !! ISM density and polytropic constant (as coolfine1)
    nISM = n_star;  nCOM = 0.0D0
    if(cosmo) nCOM = del_star*omega_b*rhoc*(h0/100.0D0)**2/aexp**3*X/mH
    nISM = max(nCOM, nISM)
    if(jeans_ncells > 0) then
        polytropic_constant = 2.0D0*(boxlen*jeans_ncells*0.5D0**dble(nlevelmax-nlevelsheld)*scale_l/aexp)**2/ &
            & (2.0D0*acos(-1.0D0))*6.67D-8*scale_d*(scale_t/scale_l)**2
    else
        polytropic_constant = 1.0D0
    end if

    nH = 0.0D0;  T2 = 0.0D0;  delta_T2 = 0.0D0;  boost = 1.0D0
    zs = zsol;  sigma = 0.0D0;  fdust = 0.0D0
    do i=1, nc
        nH(i) = max(rho(i), smallr)
        T2(i) = (gamma - 1.0D0)*eint(i)/nH(i)*scale_T2
        nH(i) = nH(i)*scale_nH
    end do
    if(self_shielding) then
        do i=1, nc
            boost(i) = max(exp(-nH(i)/0.01D0), 1.0D-20)
        end do
    end if
    do i=1, nc
        if(jeans_ncells > 0) then
            T2min(i) = nH(i)*polytropic_constant*scale_T2
        else
            T2min(i) = T2_star*(nH(i)/nISM)**(g_star - 1.0D0)
        end if
        T2(i) = min(max(T2(i) - T2min(i), T2_min_fix), T2max)
    end do

    !! isothermal (as coolfine1): no cooling, the internal energy is the polytrope
    if(isothermal) then
        do i=1, nc
            eint(i) = T2min(i)*(nH(i)/scale_nH)/scale_T2/(gamma - 1.0D0)
        end do
        return
    end if

    dtcool = dt*scale_t
#if NCHEM>0
    zchem = 0.0D0;  dM_dust_add = 0.0D0
    call solve_cooling(nH, T2, zs, zchem, fdust, sigma, boost, dtcool, delta_T2, nc, nlevelmax, dM_dust_add)
#else
    call solve_cooling(nH, T2, zs, fdust, sigma, boost, dtcool, delta_T2, nc, nlevelmax)
#endif

    !! back to internal energy per volume, polytropic floor added back
    do i=1, nc
        eint(i) = (T2(i) + delta_T2(i) + T2min(i))*(nH(i)/scale_nH)/scale_T2/(gamma - 1.0D0)
    end do

end subroutine sub2_cool_cells
!################################################################
!################################################################
!################################################################
!################################################################
!! Mass other than the gas in the RAMSES finest cells b that the box of every sink
!! overlaps (collective, sub2_fine_update): RAMSES Poisson source rho (gas from the
!! cell multipoles, which for a leaf cell is its density, plus every particle by CIC),
!! minus the gas density, minus the CIC density of the cloud of that sink (which the
!! grid has as phi_sink, sub2_cloud_mass), >= 0 -> sub2_pden(b,k), per volume; the
!! cloud part -> sub2_pcld(b,k). Cells as sub2_synst: lattice 0, 1 per dimension
!! relative to the cell of x_s - L/2 (L = box = one finest cell). rho is that of the
!! last rho_fine of nlevelmax (start of the step), the gas of now: a mass change of
!! the cell in between (sources, sub2_src) appears for that step. Without RAMSES
!! Poisson (rho not allocated) or a cell not at nlevelmax: 0.
subroutine sub2_get_pdens()
    use amr_commons, only: boxlen, cpu_map, dp, myid, nlevelmax, nvector
    use hydro_commons, only: uold
    use pm_commons, only: nsink, xsink
    use poisson_commons, only: rho
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none

    integer, parameter :: nb = sub2_nbin
    integer :: k, b, d, s, js
    integer, dimension(1:nvector) :: ci, cl
    integer, dimension(1:3) :: o
    real(dp), dimension(1:nvector,1:3) :: xpos
    real(dp), dimension(1:3) :: xs, xr, ds
    real(dp) :: bl, hl, vol, dcl, dsat
    real(dp), dimension(:), allocatable :: buf
    real(kind=8), external :: sub2_cloud_mass
    integer, external :: sub2_sink_index
#ifndef WITHOUTMPI
    integer :: info
    real(dp), dimension(:), allocatable :: buf_all
#endif

    sub2_pden = 0.0D0
    sub2_pcld = 0.0D0
    if(nsink == 0) return
    if(.not. allocated(rho)) return
    bl  = sub2_info%lcell                     !! RAMSES cell (SUB2 level)
    hl  = 0.5D0*sub2_info%boxlen              !! half box
    vol = bl**3
    allocate(buf(1:2*nb*nsink))
    buf = 0.0D0
    do k=1, nsink
        xs = xsink(k,1:3)
        do d=1, 3
            o(d) = floor((xs(d) - hl)/bl)
        end do
        do b=1, nb
            do d=1, 3
                xpos(1,d) = (dble(o(d) + sub2_binr(b, d)) + 0.5D0)*bl
            end do
            !! a cell of the lattice the box does not reach: none
            if(any(xpos(1,1:3) - 0.5D0*bl >= xs + hl)) cycle
            xr = xpos(1,1:3) - xs
            xpos(1,1:3) = modulo(xpos(1,1:3), boxlen)
            call get_cell_index(ci, cl, xpos, nlevelmax, 1)
            if(cpu_map(ci(1)) /= myid .or. cl(1) /= sub2_lev) cycle
            dcl = sub2_cloud_mass(sub2_sinkarray(k)%sink_mass, xr)/vol
            !! nbody satellites inside this box: the grid has them as points (sub2_poisson)
            dsat = 0.0D0
            do s=1, sub2_nsat
                if(sub2_sathost(s) /= sub2_sinkarray(k)%sink_id .or. .not. sub2_satin(s)) cycle
                js = sub2_sink_index(sub2_satid(s))
                if(js < 1) cycle
                ds = sub2_satx(:,s) - xs
                ds = ds - boxlen*nint(ds/boxlen)
                dsat = dsat + sub2_cloud_mass(sub2_sinkarray(js)%sink_mass, xr - ds)/vol
            end do
            buf(2*nb*(k-1)+b)    = max(rho(ci(1)) - uold(ci(1),1) - dcl - dsat, 0.0D0)
            buf(2*nb*(k-1)+nb+b) = dcl
        end do
    end do
#ifndef WITHOUTMPI
    allocate(buf_all(1:2*nb*nsink))
    call MPI_ALLREDUCE(buf, buf_all, 2*nb*nsink, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
    buf = buf_all
    deallocate(buf_all)
#endif
    do k=1, nsink
        sub2_pden(:,k) = buf(2*nb*(k-1)+1:2*nb*(k-1)+nb)
        sub2_pcld(:,k) = buf(2*nb*(k-1)+nb+1:2*nb*k)
    end do
    deallocate(buf)

end subroutine sub2_get_pdens
!################################################################
!################################################################
!################################################################
!################################################################
!! RAMSES acceleration field f without the external analytic part (force_fine adds it
!! for gravity_type < 0; removed per cell as in sub2_get_bccells) at the positions
!! x(:,1:n), CIC on the cells of the SUB2 level (as move_fine / synchro_fine for the central cloud
!! particle); a leaf cell coarser than the finest level gives its own f. The caller adds
!! the external part at x itself (CIC of a cusp at a cell centre would halve it).
!! The cells live on the rank of their domain: each rank adds its own, one
!! MPI_ALLREDUCE. COLLECTIVE (sub2_nbody_step). 0 without gravity.
subroutine sub2_get_fsat(n, x, fs)
    use amr_commons, only: boxlen, cpu_map, dp, myid, ndim, nlevelmax, nvector
    use poisson_commons, only: f
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none
    integer, intent(in) :: n
    real(dp), dimension(1:3,1:n), intent(in) :: x
    real(dp), dimension(1:3,1:n), intent(out) :: fs
    integer :: k, b, d
    integer, dimension(1:nvector) :: ci, cl
    real(dp), dimension(1:nvector,1:3) :: xpos
    real(dp) :: bl, hl, w, pe
    real(dp), dimension(1:3) :: ge
#ifndef WITHOUTMPI
    integer :: info
    real(dp), dimension(1:3,1:n) :: fall
#endif
    fs = 0.0D0
    if(n < 1 .or. .not. allocated(f)) return
    bl = sub2_info%lcell                      !! CIC on the RAMSES cells of the SUB2 level
    hl = 0.5D0*bl
    do k=1, n
        do b=1, 8
            w = 1.0D0
            do d=1, 3
                xpos(1,d) = (dble(floor((x(d,k) - hl)/bl) + ibits(b-1, d-1, 1)) + 0.5D0)*bl
                w = w*max(1.0D0 - abs(xpos(1,d) - x(d,k))/bl, 0.0D0)
            end do
            xpos(1,1:3) = modulo(xpos(1,1:3), boxlen)
            call get_cell_index(ci, cl, xpos, nlevelmax, 1)
            if(cpu_map(ci(1)) /= myid) cycle
            ge = 0.0D0
            if(sub2_ramparam%ext_type /= 0) call sub2_extpot(sub2_ramparam%ext_type, sub2_ramparam%ext_par, &
                & sub2_ramparam%boxlen, xpos(1,1:3), pe, ge)
            fs(1:ndim,k) = fs(1:ndim,k) + w*(f(ci(1),1:ndim) - ge(1:ndim))
        end do
    end do
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(fs, fall, 3*n, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
    fs = fall
#endif
end subroutine sub2_get_fsat
!################################################################
!################################################################
!################################################################
!################################################################
!! RAMSES gas at the positions x(:,1:n): g(1) density, g(2:4) velocity, g(5) sound speed
!! squared (gamma (gamma - 1) e/rho) of the leaf cell that contains x (gas dynamical
!! friction of the satellites outside the host box, sub2_df_gas). The cell lives on the
!! rank of its domain: that rank fills, one MPI_ALLREDUCE. COLLECTIVE (sub2_nbody_step).
subroutine sub2_get_gsat(n, x, g)
    use amr_commons, only: boxlen, cpu_map, dp, myid, ndim, nlevelmax, nvector
    use hydro_commons, only: uold
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none
    integer, intent(in) :: n
    real(dp), dimension(1:3,1:n), intent(in) :: x
    real(dp), dimension(1:5,1:n), intent(out) :: g
    integer :: k
    integer, dimension(1:nvector) :: ci, cl
    real(dp), dimension(1:nvector,1:3) :: xpos
    real(dp) :: rho, gam
#ifndef WITHOUTMPI
    integer :: info
    real(dp), dimension(1:5,1:n) :: gall
#endif
    g = 0.0D0
    if(n < 1 .or. .not. allocated(uold)) return
    gam = sub2_ramparam%gamma
    do k=1, n
        xpos(1,1:3) = modulo(x(1:3,k), boxlen)
        call get_cell_index(ci, cl, xpos, nlevelmax, 1)
        if(cpu_map(ci(1)) /= myid) cycle
        rho = max(uold(ci(1),1), sub2_ramparam%smallr)
        g(1,k) = rho
        g(2:1+ndim,k) = uold(ci(1),2:1+ndim)/rho
        g(5,k) = gam*(gam - 1.0D0)*max(uold(ci(1),ndim+2)/rho - 0.5D0*sum(g(2:1+ndim,k)**2), 0.0D0)
    end do
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(g, gall, 5*n, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
    g = gall
#endif
end subroutine sub2_get_gsat
!################################################################
!################################################################
!################################################################
!################################################################
!! RAMSES clock: time t (code unit) and coarse step counter nstep_coarse
!! -> sub2_ramparam%t, %nstep_coarse (sub2_coarse, for sub2_snapshot)
subroutine sub2_updatetime()
    use amr_commons, only: t, nstep_coarse
    use sub2_commons
    implicit none
    sub2_ramparam%t = t
    sub2_ramparam%nstep_coarse = nstep_coarse
end subroutine sub2_updatetime
!################################################################
!################################################################
!################################################################
!################################################################
!! Dynamical friction (sub2_df, particle background): radial profiles of the RAMSES
!! star and dark-matter particles around every sink that is not an nbody satellite
!! (collective, sub2_coarse). Log bins between 0.05 dx_min and sub2_df_rmax dx_min
!! (edges sub2_dfr); sub2_dfp(j,:,i): cumulative within edge j of sink index i: number,
!! mass, mass*v (3), mass*v^2. Particles inside the first edge go to bin 1.
!!   Only the octs near a sink are visited: an oct whose box, widened by one oct size
!!   (particles linked to it may lie just outside it), is farther than rmax from every
!!   sink along some axis holds no particle of any profile.
subroutine sub2_df_measure()
    use amr_commons, only: active, boxlen, dp, icoarse_max, icoarse_min, jcoarse_min, kcoarse_min, &
         & levelmin, myid, nlevelmax, numbl, xg
    use pm_commons, only: headp, idsink, is_dm, is_star, mp, nextp, nsink, nsinkmax, numbp, typep, vp, xp, &
         & xsink
    use sub2_commons
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none

    integer, parameter :: nq = 6
    integer :: i, j, ilevel, igrid, jgrid, ipart, npart1, nc, ib, nn, k
    integer, dimension(:), allocatable :: ic, inear
    real(dp) :: dxmin, r0, rmax, dl, r, scale, reach
    real(dp), dimension(1:3) :: d, skip_loc
    real(dp), dimension(:,:), allocatable :: xc
    real(dp), dimension(:), allocatable :: buf
#ifndef WITHOUTMPI
    integer :: info
    real(dp), dimension(:), allocatable :: buf_all
#endif

    if(sub2_df_mode == 0 .or. .not. sub2_df_par) return
    if(.not. allocated(sub2_dfp)) allocate(sub2_dfp(0:sub2_dfnb, 1:nq, 1:nsinkmax), sub2_dfpid(1:nsinkmax))
    sub2_dfp = 0.0D0
    sub2_dfpid = 0
    if(nsink == 0) return
    if(.not. allocated(numbl) .or. .not. allocated(active)) return
    !! bins in comoving code length (xp), from the finest cell = SUB2 box (sub2_df_accel)
    dxmin = sub2_info%lcell
    r0    = 0.05D0*dxmin
    rmax  = sub2_df_rmax*dxmin
    dl    = log(rmax/r0)/dble(sub2_dfnb - 1)
    sub2_dfr(0) = 0.0D0
    do j=1, sub2_dfnb
        sub2_dfr(j) = r0*exp(dl*dble(j-1))
    end do

    !! profile centres
    allocate(ic(1:nsink), inear(1:nsink), xc(1:3,1:nsink))
    nc = 0
    do i=1, nsink
        if(any(sub2_satid(1:sub2_nsat) == idsink(i))) cycle
        nc = nc + 1
        ic(nc) = i
        xc(1:3,nc) = xsink(i,1:3)
        sub2_dfpid(i) = idsink(i)
    end do

    !! oct centre xg (coarse-cell units) -> code length: (xg - skip_loc)*scale
    scale    = boxlen/dble(icoarse_max - icoarse_min + 1)
    skip_loc = (/dble(icoarse_min), dble(jcoarse_min), dble(kcoarse_min)/)

    allocate(buf(1:(sub2_dfnb+1)*nq*nsink))
    buf = 0.0D0
    do ilevel=levelmin, nlevelmax
        !! oct half width (0.5**ilevel coarse cells) plus one oct size (2 x that)
        reach = rmax + 3.0D0*0.5D0**ilevel*scale
        do jgrid=1, numbl(myid, ilevel)
            igrid  = active(ilevel)%igrid(jgrid)
            npart1 = numbp(igrid)
            if(npart1 == 0) cycle
            !! sinks within reach of this oct
            nn = 0
            do i=1, nc
                d = (xg(igrid,1:3) - skip_loc)*scale - xc(1:3,i)
                d = d - boxlen*nint(d/boxlen)
                if(any(abs(d) > reach)) cycle
                nn = nn + 1
                inear(nn) = i
            end do
            if(nn == 0) cycle
            ipart  = headp(igrid)
            do j=1, npart1
                if(is_star(typep(ipart)) .or. is_dm(typep(ipart))) then
                    do k=1, nn
                        i = inear(k)
                        d = xp(ipart,1:3) - xsink(ic(i),1:3)
                        d = d - boxlen*nint(d/boxlen)
                        r = sqrt(sum(d**2))
                        if(r >= rmax) cycle
                        ib = 1
                        if(r > r0) ib = min(sub2_dfnb, 2 + int(log(r/r0)/dl))
                        call add(ic(i), ib, ipart)
                    end do
                end if
                ipart = nextp(ipart)
            end do
        end do
    end do
#ifndef WITHOUTMPI
    allocate(buf_all(1:size(buf)))
    call MPI_ALLREDUCE(buf, buf_all, size(buf), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
    buf = buf_all
    deallocate(buf_all)
#endif
    !! per bin -> cumulative within edge j
    do i=1, nsink
        do j=1, sub2_dfnb
            sub2_dfp(j,:,i) = sub2_dfp(j-1,:,i) + buf(idx(i,j,1):idx(i,j,nq))
        end do
    end do
    deallocate(buf, ic, inear, xc)

contains
    integer function idx(is, jb, q)
        integer, intent(in) :: is, jb, q
        idx = q + nq*(jb + (sub2_dfnb+1)*(is-1))
    end function idx
    subroutine add(is, jb, ip)
        integer, intent(in) :: is, jb, ip
        buf(idx(is,jb,1)) = buf(idx(is,jb,1)) + 1.0D0
        buf(idx(is,jb,2)) = buf(idx(is,jb,2)) + mp(ip)
        buf(idx(is,jb,3):idx(is,jb,5)) = buf(idx(is,jb,3):idx(is,jb,5)) + mp(ip)*vp(ip,1:3)
        buf(idx(is,jb,6)) = buf(idx(is,jb,6)) + mp(ip)*sum(vp(ip,1:3)**2)
    end subroutine add
end subroutine sub2_df_measure
!################################################################
!################################################################
!################################################################
!################################################################
!! Role of RAMSES sink isink for SUB2 (the same on every rank; also called by RAMSES,
!! pm/sink_particle.f90):
!!   sub2_role_none : RAMSES does everything (as without SUB2)
!!   sub2_role_smbh : SMBH sink taken by SUB2 (sub2_smbh): grid; accretion, AGN feedback,
!!                    dynamical friction and mergers by SUB2; RAMSES moves it
!!   sub2_role_star : star-formation sink taken by SUB2 (sub2_star)
!! The kind of a sink is told apart here: every RAMSES-yOMP sink is an SMBH sink
!! (sink_AGN); a star-formation kind is to be added when RAMSES has one.
integer function sub2_sink_role(isink)
    use sub2_commons, only: sub2_on, sub2_smbh, sub2_role_none, sub2_role_smbh
    implicit none
    integer, intent(in) :: isink
    sub2_sink_role = sub2_role_none
    if(.not. sub2_on .or. isink < 1) return
    if(sub2_smbh) sub2_sink_role = sub2_role_smbh     !! kind: SMBH (the only one for now)
end function sub2_sink_role
!!
!!=================================================================================
!! SUB2 level (sub2_coarse, every coarse step): sub2_lev = the deepest RAMSES level
!! that has grids (sink_refine keeps the sinks there), L = sub2_info%lcell its cell.
!! In cosmological runs the levels open as aexp grows (and nlevelsheld holds them),
!! so sub2_lev may be below nlevelmax. On a change:
!!   - the pending transfers (lattice index of the old level) move to the new one:
!!     one level finer, a face splits into 4 child faces (D/4 each); one level coarser,
!!     a face between two children of one parent is dropped (inside the parent cell),
!!     the others go to the parent face;
!!   - the source marks (sub2_src, per bin) are reset.
!! Hook level sub2_hlev: sub2_lev while sub2_box_minl <= B/L < sub2_nl - 1 = 2, else -1
!! (the grids wait: no fine step, no exchange):
!!   - B < sub2_box_minl L: the deep levels do not exist yet (start of a run);
!!   - B >= 2 L: no grid fits (a box would overlap more than 3 cells per axis).
!!     Only cosmological runs reach it (sub2_box_factor = 1 there; without cosmology
!!     B/L <= sub2_box_factor < 2): at high redshift, where deep comoving levels are
!!     open while aexp is small (B is a fixed physical length). The grids wait only
!!     while no sink SUB2 takes exists (no grid exists or would be made); with one the
!!     run stops. The sink list is the same on every rank, so every rank decides alike.
!!=================================================================================
subroutine sub2_level_update()
    use amr_commons, only: levelmin, nlevelmax, numbtot
    use sub2_commons
    implicit none
    integer :: lnew, lold, n, m, i, j, d, d1, d2, np, ntake
    real(sub2_dp) :: bl
    logical :: big
    logical, save :: bigold = .false.
    integer, external :: sub2_sink_role
    integer, dimension(:,:), allocatable :: pi
    real(sub2_dp), dimension(:,:), allocatable :: pu

    lnew = nlevelmax
    if(allocated(numbtot)) then
        lnew = levelmin
        do n=levelmin+1, nlevelmax
            if(numbtot(1,n) > 0) lnew = n
        end do
    end if
    lold = sub2_lev
    if(lnew /= lold .and. lold > 0) then
        if(sub2_ramparam%myid == 1) write(*,'(a,i3,a,i3)') ' SUBSUB sub2_level_update: SUB2 level', lold, ' ->', lnew
        do while(lold /= lnew)
            if(sub2_npend > 0) then
                np = sub2_npend
                if(lnew > lold) then
                    allocate(pi(1:4,1:4*np), pu(1:size(sub2_pendu,1),1:4*np))
                    m = 0
                    do n=1, np
                        d = sub2_pendi(4,n)
                        d1 = 1 + mod(d,3)
                        d2 = 1 + mod(d+1,3)
                        do j=0, 1
                            do i=0, 1
                                m = m + 1
                                pi(1:3,m) = 2*sub2_pendi(1:3,n)
                                pi(d,m)  = pi(d,m) + 1             !! lower child at the face
                                pi(d1,m) = pi(d1,m) + i
                                pi(d2,m) = pi(d2,m) + j
                                pi(4,m)  = d
                                pu(:,m)  = 0.25D0*sub2_pendu(:,n)
                            end do
                        end do
                    end do
                    lold = lold + 1
                else
                    allocate(pi(1:4,1:np), pu(1:size(sub2_pendu,1),1:np))
                    m = 0
                    do n=1, np
                        d = sub2_pendi(4,n)
                        if(mod(sub2_pendi(d,n),2) == 0) cycle        !! inside the parent
                        m = m + 1
                        pi(1:3,m) = sub2_pendi(1:3,n)/2
                        pi(4,m)   = d
                        pu(:,m)   = sub2_pendu(:,n)
                    end do
                    lold = lold - 1
                end if
                deallocate(sub2_pendi, sub2_pendu)
                allocate(sub2_pendi(1:4,1:max(m,1)), sub2_pendu(1:size(pu,1),1:max(m,1)))
                sub2_pendi(:,1:m) = pi(:,1:m)
                sub2_pendu(:,1:m) = pu(:,1:m)
                sub2_npend = m
                deallocate(pi, pu)
            else
                lold = lnew
            end if
        end do
        sub2_srcon = .false.
        if(allocated(sub2_srcmk)) sub2_srcmk = 0.0D0
        !! RAMSES split the parent mass over the new cells its own way (or merged the
        !! children): match the grid mass per cell again (sub2_ic_match, next fine step)
        if(sub2_active) then
            do i=1, sub2_info%indend
                if(allocated(sub2_array(i)%hydro)) sub2_array(i)%ic_fix = .true.
            end do
        end if
    end if
    sub2_lev = lnew
    sub2_info%lcell = sub2_ramparam%scale*0.5D0**sub2_lev
    lold = sub2_hlev
    sub2_hlev = sub2_lev
    bl = sub2_info%boxlen/sub2_info%lcell
    big = sub2_info%boxlen >= dble(sub2_nl - 1)*sub2_info%lcell*(1.0D0 - 1.0D-12)
    if(big) then
        !! B >= 2 L: wait while no sink SUB2 takes exists, else stop
        ntake = 0
        do j=1, sub2_ramparam%nsink
            if(sub2_sink_role(j) /= sub2_role_none) ntake = ntake + 1
        end do
        if(ntake > 0) then
            if(sub2_ramparam%myid == 1) then
                write(*,'(a,i3,a,f7.4,a,i6)') ' SUBSUB sub2_level_update: level', sub2_lev, '  B/L =', bl, &
                    & '  SUB2 sinks', ntake
                call sub2_log('grid box >= 2 RAMSES cells of the SUB2 level while SUB2 sinks exist '// &
                    & '(a deep level open at small aexp: cosmological run at high redshift)', 'sub2_level_update')
            end if
            call sub2_cleanstop()
        end if
        sub2_hlev = -1
    else if(sub2_info%boxlen < sub2_box_minl*sub2_info%lcell) then
        sub2_hlev = -1
    end if
    if((sub2_hlev /= lold .or. (sub2_hlev < 0 .and. (big .neqv. bigold))) .and. sub2_ramparam%myid == 1) then
        if(sub2_hlev >= 0) then
            write(*,'(a,i3,a,f7.4)') ' SUBSUB sub2_level_update: grids run at level', sub2_hlev, '  B/L =', bl
        else if(big) then
            write(*,'(a,i3,a,f7.4,a)') ' SUBSUB sub2_level_update: level', sub2_lev, '  B/L =', bl, &
                & ' >= 2, no SUB2 sink yet: the grids wait'
        else
            write(*,'(a,i3,a,f7.4,a)') ' SUBSUB sub2_level_update: level', sub2_lev, '  B/L =', bl, &
                & ' < sub2_box_minl: the grids wait'
        end if
    end if
    bigold = big
end subroutine sub2_level_update
