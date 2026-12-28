!################################################################
!################################################################
!################################################################
!################################################################
subroutine sub2_init
    use sub2_commons

    implicit none

    !! Local variables
    integer :: i, j, k, key, n
    integer :: ilo, ihi, jlo, jhi, klo, khi, nxg, nyg

    real(sub2_dp) :: rx, ry, rz, raccl
    real(sub2_dp), external :: sub2_sinkrinv

    !!-----
    call sub2_deinit()

    !! Simulation-specific parameter settings
    !! Following parameters should be set according to the simulation requirements
    !!      sub2_info%boxlen
    call sub2_init_inherit()

    !!-----
    !! Read Namelist
    call sub2_init_readparam()

    !!-----
    !! Check
    if(.not. sub2_on) then
        return
    end if
    call sub2_check_ramses()

    if(.not. sub2_ramparam%sink) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sink should be .true.', 'sub2_init')
        endif
        call sub2_cleanstop
    endif

    !! The grid couples to the RAMSES cells of the SUB2 level (sub2_lev, the deepest
    !! level that exists) around the sink: RAMSES must keep the sink and its neighbours
    !! there. sink_refine does this (the cloud particles count as m_refine in rho_fine,
    !! so m_refine must be set on levelmin..nlevelmax-1). Without it the exchange, the
    !! restriction and the mass matching would skip the cells: the run stops.
    !! Unigrid runs (levelmin = nlevelmax) need neither.
    if(sub2_ramparam%lmax > sub2_ramparam%levelmin) then
        if(.not. sub2_ramparam%sink_refine) then
            if(sub2_ramparam%myid .eq. 1) then
                call sub2_log('sink_refine = .false.: SUB2 needs sink_refine = .true. (AMR run)', 'sub2_init')
            endif
            call sub2_cleanstop
        endif
        if(.not. sub2_ramparam%mrefine_on) then
            if(sub2_ramparam%myid .eq. 1) then
                call sub2_log('m_refine not set (> -1) on levelmin..levelmax-1: sink_refine has no effect '// &
                    & '(SUB2 needs it, AMR run)', 'sub2_init')
            endif
            call sub2_cleanstop
        endif
    endif

    !!-----
    !! Basic Info properties
    sub2_info%ntot = (sub2_nn+2)**sub2_ndim
    !! Grid box B = dx_min of RAMSES, scale 0.5^(lmax-nlevelsheld)/aexp (code unit), the
    !! cell size the sink clouds use (create_cloud_from_sink): a fixed physical length,
    !! the finest cell at aexp = 1. Times sub2_box_factor (1 in cosmological runs; tests of
    !! B != L without cosmology).
    !! In cosmological runs B shrinks in code units as aexp grows; sub2_box_remap follows it.
    !! L (sub2_info%lcell): the RAMSES cell of the SUB2 level sub2_lev, the deepest level that
    !! exists (sub2_level_update; here lmax - nlevelsheld until the first coarse step).
    !! B/L must stay below sub2_nl - 1 = 2 (at most 3 RAMSES cells per axis in the box).
    sub2_lev = sub2_ramparam%lmax - sub2_ramparam%nlevelsheld
    sub2_info%lcell = sub2_ramparam%scale*0.5D0**sub2_lev
    sub2_info%boxlen = sub2_box_factor*sub2_ramparam%scale*0.5D0**(sub2_ramparam%lmax - sub2_ramparam%nlevelsheld) &
        & /sub2_ramparam%aexp
    sub2_box_aexp = sub2_ramparam%aexp
    sub2_info%dx = sub2_info%boxlen/dble(sub2_nn)

    sub2_nhydro = sub2_ndim + 2

    !!-----
    !! Index mapper (ghost cells included)
    !!   active dim   : index 0..sub2_nn+1  (0 and sub2_nn+1 are ghost cells, 1..sub2_nn interior)
    !!   inactive dim : index 1..1          (sub2_ndim < 3)
    !!   key = 1 + (i-ilo) + nxg*( (j-jlo) + nyg*(k-klo) )
    !!     -> x runs fastest (Fortran column-major), key = 1..sub2_info%ntot
    !!     -> neighbours: x +-1, y +-nxg, z +-nxg*nyg
    ilo = 0; ihi = sub2_nn+1
    jlo = 1; jhi = 1
    klo = 1; khi = 1
    if(sub2_ndim >= 2) then
        jlo = 0; jhi = sub2_nn+1
    end if
    if(sub2_ndim >= 3) then
        klo = 0; khi = sub2_nn+1
    end if
    nxg = ihi - ilo + 1
    nyg = jhi - jlo + 1

    allocate(sub2_key1tox(1:sub2_info%ntot))
    allocate(sub2_key1toy(1:sub2_info%ntot))
    allocate(sub2_key1toz(1:sub2_info%ntot))
    allocate(sub2_keynto1(ilo:ihi, jlo:jhi, klo:khi))

    !$omp parallel do collapse(3) private(i,j,k,key) schedule(static)
    do k=klo, khi
        do j=jlo, jhi
            do i=ilo, ihi
                key = 1 + (i-ilo) + nxg*((j-jlo) + nyg*(k-klo))
                sub2_key1tox(key) = i
                sub2_key1toy(key) = j
                sub2_key1toz(key) = k
                sub2_keynto1(i,j,k) = key
            end do
        end do
    end do
    !$omp end parallel do

    !!-----
    !! Distance of cells from the center (in code units)
    allocate(sub2_dist2(1:sub2_info%ntot))
    sub2_dist2 = 0.0_sub2_dp

    !$omp parallel do collapse(3) private(i,j,k,key,rx,ry,rz) schedule(static)
    do k=klo, khi
        do j=jlo, jhi
            do i=ilo, ihi
                key = 1 + (i-ilo) + nxg*((j-jlo) + nyg*(k-klo))
                rx = (dble(i)-0.5D0)*sub2_info%dx
                ry = (dble(j)-0.5D0)*sub2_info%dx
                rz = (dble(k)-0.5D0)*sub2_info%dx

                if(sub2_ndim == 1) then
                    ry = sub2_info%boxlen/2.0D0
                    rz = sub2_info%boxlen/2.0D0
                else if(sub2_ndim == 2) then
                    rz = sub2_info%boxlen/2.0D0
                end if

                sub2_dist2(key) = (rx-sub2_info%boxlen/2.0D0)**2 + (ry-sub2_info%boxlen/2.0D0)**2 + (rz-sub2_info%boxlen/2.0D0)**2
            end do
        end do
    end do
    !$omp end parallel do

    !! Inverse distance (potential of the host sink, sub2_poisson), softened with
    !! sub2_sink_soft (sub2_sinkrinv)
    allocate(sub2_rinv(1:sub2_info%ntot))
    do key=1, sub2_info%ntot
        sub2_rinv(key) = sub2_sinkrinv(sqrt(sub2_dist2(key)))
    end do

    !! Mass other than the gas in the boxes (sub2_get_pdens, sub2_poisson): live modes,
    !! d = 3, gravity
    allocate(sub2_pden(1:sub2_nbin, 1:sub2_ramparam%nsinkmax), sub2_pcld(1:sub2_nbin, 1:sub2_ramparam%nsinkmax))
    sub2_pden = 0.0D0
    sub2_pcld = 0.0D0
    if(sub2_bc_islive .and. sub2_ndim == 3 .and. sub2_gravity) then
        allocate(sub2_rhop(1:sub2_info%ntot))
        sub2_rhop = 0.0D0
        sub2_rhop_id = -huge(1)
        sub2_rhop_n = -1
    end if

    !! External analytic potential (RAMSES gravity_type < 0; sub2_poisson): d = 3, a
    !! non-periodic boundary mode, type 3 (Hernquist) only
    if(sub2_ramparam%ext_type /= 0 .and. sub2_gravity) then
        if(sub2_ramparam%ext_type /= 3) then
            if(sub2_ramparam%myid == 1) call sub2_log('RAMSES gravity_type < 0: only -3 (self-gravity + '// &
                & 'Hernquist) is supported in the grids', 'sub2_init')
            call sub2_cleanstop()
        end if
        if(sub2_ndim /= 3 .or. sub2_bc_mode == sub2_bc_periodic) then
            if(sub2_ramparam%myid == 1) call sub2_log('external potential (gravity_type < 0) needs sub2_ndim = 3 '// &
                & 'and a non-periodic sub2_debug_bc', 'sub2_init')
            call sub2_cleanstop()
        end if
        allocate(sub2_phix(1:sub2_info%ntot))
        sub2_phix    = 0.0D0
        sub2_phix_id = -huge(1)
    end if

    !!----- Ghost cells and their interior source cell
    !!   periodic : index wrapped        (0 -> sub2_nn, sub2_nn+1 -> 1)
    !!   isolated : nearest interior cell (index clamped to 1..sub2_nn)
    !!   Applied per active dimension at once, so edges and corners are included.
    !!   (inactive dimension: index 1 is left unchanged by both rules)
    sub2_nghost = sub2_info%ntot - sub2_nn**sub2_ndim
    allocate(sub2_ghostkey(1:max(sub2_nghost,1)))
    allocate(sub2_ghostsrc(1:max(sub2_nghost,1)))
    n = 0
    do key=1, sub2_info%ntot
        i = sub2_key1tox(key)
        j = sub2_key1toy(key)
        k = sub2_key1toz(key)
        if(i >= 1 .and. i <= sub2_nn .and. j >= 1 .and. j <= sub2_nn .and. k >= 1 .and. k <= sub2_nn) cycle
        n = n + 1
        sub2_ghostkey(n) = key
        select case(sub2_bc_mode)
        case(sub2_bc_periodic)
            sub2_ghostsrc(n) = sub2_keynto1(iwrap(i), iwrap(j), iwrap(k))
        case(sub2_bc_isolated)
            sub2_ghostsrc(n) = sub2_keynto1(iclamp(i), iclamp(j), iclamp(k))
        case default
            sub2_ghostsrc(n) = key
        end select
    end do

    !!----- Ghost index of every key (0: interior)
    allocate(sub2_ghostidx(1:sub2_info%ntot))
    sub2_ghostidx = 0
    do n=1, sub2_nghost
        sub2_ghostidx(sub2_ghostkey(n)) = n
    end do

    !!----- Accretion region: interior keys within sub2_acc_rcells cells of the centre
    !!       (auto: within max(sub2_acc_rcells, 4) cells, the ambient shell included)
    sub2_nacc = 0
    raccl = sub2_acc_rcells
    if(sub2_acc_mode == sub2_acc_auto) raccl = max(sub2_acc_rcells, 4.0D0)
    if(sub2_acc_mode == sub2_acc_custom .and. sub2_acc_smp == sub2_as_shell) raccl = max(sub2_acc_rcells, 4.0D0)
    if(sub2_acc_mode /= sub2_acc_none) then
        do key=1, sub2_info%ntot
            if(sub2_ghostidx(key) == 0 .and. sub2_dist2(key) <= (raccl*sub2_info%dx)**2) sub2_nacc = sub2_nacc + 1
        end do
        allocate(sub2_acckey(1:sub2_nacc), sub2_accr2(1:sub2_nacc), sub2_accoff(1:3, 1:sub2_nacc))
        n = 0
        do key=1, sub2_info%ntot
            if(sub2_ghostidx(key) == 0 .and. sub2_dist2(key) <= (raccl*sub2_info%dx)**2) then
                n = n + 1
                sub2_acckey(n) = key
                sub2_accr2(n)  = sub2_dist2(key)
                sub2_accoff(1, n) = (dble(sub2_key1tox(key)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
                sub2_accoff(2, n) = (dble(sub2_key1toy(key)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
                sub2_accoff(3, n) = (dble(sub2_key1toz(key)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
            end if
        end do
    end if

    !!----- AGN feedback region: interior keys within sqrt(2) r_fb of the centre
    !!       (thermal sphere r <= r_fb and jet cylinder |z|, R <= r_fb, any axis)
    sub2_nfb = 0
    sub2_fbr = sub2_fb_rcells*sub2_info%dx
    sub2_jetr = sub2_fbr
    if(sub2_jet_rcells > 0.0D0) sub2_jetr = sub2_jet_rcells*sub2_info%dx
    if(sub2_fb_on) then
        do key=1, sub2_info%ntot
            if(sub2_ghostidx(key) == 0 .and. sub2_dist2(key) <= 2.0D0*sub2_fbr**2) sub2_nfb = sub2_nfb + 1
        end do
        allocate(sub2_fbkey(1:sub2_nfb), sub2_fboff(1:3, 1:sub2_nfb))
        n = 0
        do key=1, sub2_info%ntot
            if(sub2_ghostidx(key) == 0 .and. sub2_dist2(key) <= 2.0D0*sub2_fbr**2) then
                n = n + 1
                sub2_fbkey(n) = key
                sub2_fboff(1, n) = (dble(sub2_key1tox(key)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
                sub2_fboff(2, n) = (dble(sub2_key1toy(key)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
                sub2_fboff(3, n) = (dble(sub2_key1toz(key)) - 0.5D0)*sub2_info%dx - 0.5D0*sub2_info%boxlen
            end if
        end do
    end if

    !!----- Hydro work space
    allocate(sub2_hq(1:sub2_info%ntot, 1:sub2_nhydro), sub2_hqh(1:sub2_info%ntot, 1:sub2_nhydro))
    allocate(sub2_hf(1:sub2_info%ntot, 1:sub2_nhydro), sub2_hdq(1:sub2_info%ntot, 1:sub2_nhydro, 1:sub2_ndim))
    if(sub2_pfix_eta > 0.0D0) then
        allocate(sub2_hfe(1:sub2_info%ntot), sub2_hfu(1:sub2_info%ntot), sub2_hei(1:sub2_info%ntot))
    end if
    if(sub2_visc_mode /= sub2_visc_none) then
        allocate(sub2_vvel(1:sub2_info%ntot, 1:3), sub2_vmu(1:sub2_info%ntot), sub2_vfl(1:sub2_info%ntot, 1:4))
        sub2_vvel = 0.0D0;  sub2_vmu = 0.0D0;  sub2_vfl = 0.0D0
    end if
    if(sub2_grav_econs) then
        allocate(sub2_hfm(1:sub2_info%ntot, 1:sub2_ndim), sub2_phiold(1:sub2_info%ntot), sub2_ekick(1:sub2_info%ntot))
        sub2_hfm = 0.0D0;  sub2_phiold = 0.0D0;  sub2_ekick = 0.0D0
    end if

    !!----- Poisson solver levels and work space
    call sub2_poisson_init()
    if(sub2_bc_issplit .or. sub2_mrg_mode == sub2_mrg_nbody) call sub2_lgf_init()

    !!----- Allocate main array
    allocate(sub2_array(1:sub2_ramparam%nsinkmax))

    sub2_info%indend = 0

    !!----- Sink mergers of the coarse step (sub2_merge_check)
    allocate(sub2_mrgid(1:sub2_ramparam%nsinkmax), sub2_mrgroot(1:sub2_ramparam%nsinkmax))
    sub2_nmrg = 0
    !! nbody satellites
    allocate(sub2_satid(1:sub2_ramparam%nsinkmax), sub2_sathost(1:sub2_ramparam%nsinkmax))
    allocate(sub2_satx(1:3,1:sub2_ramparam%nsinkmax), sub2_satv(1:3,1:sub2_ramparam%nsinkmax))
    allocate(sub2_satfb(1:5,1:sub2_ramparam%nsinkmax))
    allocate(sub2_satdp(1:3,1:sub2_ramparam%nsinkmax))
    allocate(sub2_satin(1:sub2_ramparam%nsinkmax), sub2_satinp(1:sub2_ramparam%nsinkmax))
    allocate(sub2_satst(1:sub2_ramparam%nsinkmax))
    allocate(sub2_dfdv(1:3,1:sub2_ramparam%nsinkmax))
    sub2_dfdv = 0.0D0
    sub2_nsat = 0
    sub2_satin = .false.;  sub2_satinp = .false.;  sub2_satdp = 0.0D0

    !!----- Accretion hand-over list (sub2_acc_handover)
    allocate(sub2_accid(1:sub2_ramparam%nsinkmax))
    allocate(sub2_acchas(1:sub2_ramparam%nsinkmax))
    allocate(sub2_accdm(1:sub2_ramparam%nsinkmax), sub2_accmdot(1:sub2_ramparam%nsinkmax))
    allocate(sub2_accdmb(1:sub2_nbin, 1:sub2_ramparam%nsinkmax), sub2_accxb(1:3, 1:sub2_nbin, 1:sub2_ramparam%nsinkmax))
    allocate(sub2_accfb(1:5, 1:sub2_nbin, 1:sub2_ramparam%nsinkmax))
    sub2_accfb = 0.0D0
    allocate(sub2_accdpb(1:3, 1:sub2_nbin, 1:sub2_ramparam%nsinkmax))
    sub2_accdpb = 0.0D0
    allocate(sub2_accjg(1:3, 1:sub2_ramparam%nsinkmax))
    sub2_accjg = 0.0D0
    allocate(sub2_spinid(1:sub2_ramparam%nsinkmax), sub2_spindm(1:sub2_ramparam%nsinkmax))
    sub2_nspin = 0
    sub2_accn = 0

    !!----- Transport exchange list (sub2_sync_collect)
    if(sub2_active) then
        allocate(sub2_synid(1:sub2_ramparam%nsinkmax), sub2_synhas(1:sub2_ramparam%nsinkmax))
        allocate(sub2_syno(1:3, 1:sub2_ramparam%nsinkmax))
        allocate(sub2_synfs(1:5, 1:sub2_npair, 1:sub2_ramparam%nsinkmax))
        allocate(sub2_syna(1:sub2_npair, 1:sub2_ramparam%nsinkmax))
        allocate(sub2_synst(1:6, 1:sub2_nbin, 1:sub2_ramparam%nsinkmax))
        sub2_synst = 0.0D0
        allocate(sub2_srcmk(1:5, 1:sub2_nbin, 1:sub2_ramparam%nsinkmax), sub2_srcdu(1:6, 1:sub2_nbin, 1:sub2_ramparam%nsinkmax))
        sub2_srcmk = 0.0D0
        sub2_srcdu = 0.0D0
    end if
    sub2_synn = 0
    sub2_nrslot = 0
    sub2_nrgrid = 0

    !!----- Task controller (filled at the first sub2_coarse)
    allocate(sub2_task_id(1:sub2_ramparam%nsinkmax))
    allocate(sub2_task_rank(1:sub2_ramparam%nsinkmax))
    allocate(sub2_task_load(1:sub2_ramparam%ncpu))
    sub2_ntask = 0
    sub2_task_load = 0

    !!----- If restarted, retrieve from the restart file
    if(sub2_ramparam%nrestart .gt. 0) then
        call sub2_restart_read()
    endif

contains
    !! Periodic wrap of a ghost index
    integer function iwrap(ii)
        integer, intent(in) :: ii
        iwrap = ii
        if(ii == 0)         iwrap = sub2_nn
        if(ii == sub2_nn+1) iwrap = 1
    end function iwrap

    !! Nearest interior index
    integer function iclamp(ii)
        integer, intent(in) :: ii
        iclamp = min(max(ii, 1), sub2_nn)
    end function iclamp
end subroutine sub2_init
!################################################################
!################################################################
!################################################################
!################################################################
subroutine sub2_deinit()

    use sub2_commons
    implicit none

    !! Deallocate arrays
    if(allocated(sub2_array)) deallocate(sub2_array)
    if(allocated(sub2_fftk)) deallocate(sub2_fftk)
    if(allocated(sub2_fftw)) deallocate(sub2_fftw)
    sub2_fftm = 0
    if(allocated(sub2_key1tox)) deallocate(sub2_key1tox)
    if(allocated(sub2_key1toy)) deallocate(sub2_key1toy)
    if(allocated(sub2_key1toz)) deallocate(sub2_key1toz)
    if(allocated(sub2_keynto1)) deallocate(sub2_keynto1)
    if(allocated(sub2_dist2)) deallocate(sub2_dist2)
    if(allocated(sub2_rinv)) deallocate(sub2_rinv)
    if(allocated(sub2_phix)) deallocate(sub2_phix)
    if(allocated(sub2_pden)) deallocate(sub2_pden, sub2_pcld)
    if(allocated(sub2_rhop)) deallocate(sub2_rhop)
    if(allocated(sub2_lgf)) deallocate(sub2_lgf)
    if(allocated(sub2_sinkarray)) deallocate(sub2_sinkarray)
    if(allocated(sub2_accid)) deallocate(sub2_accid)
    if(allocated(sub2_mrgid)) deallocate(sub2_mrgid, sub2_mrgroot)
    if(allocated(sub2_satid)) deallocate(sub2_satid, sub2_sathost, sub2_satx, sub2_satv, sub2_satfb, &
        & sub2_satdp, sub2_satin, sub2_satinp)
    if(allocated(sub2_satst)) deallocate(sub2_satst)
    if(allocated(sub2_dfdv)) deallocate(sub2_dfdv)
    if(allocated(sub2_dfp)) deallocate(sub2_dfp, sub2_dfpid)
    sub2_nsat = 0
    if(allocated(sub2_acchas)) deallocate(sub2_acchas)
    if(allocated(sub2_accdm)) deallocate(sub2_accdm)
    if(allocated(sub2_accmdot)) deallocate(sub2_accmdot)
    if(allocated(sub2_accdmb)) deallocate(sub2_accdmb)
    if(allocated(sub2_accxb)) deallocate(sub2_accxb)
    if(allocated(sub2_accfb)) deallocate(sub2_accfb)
    if(allocated(sub2_accdpb)) deallocate(sub2_accdpb)
    if(allocated(sub2_accjg)) deallocate(sub2_accjg)
    if(allocated(sub2_spinid)) deallocate(sub2_spinid, sub2_spindm)
    sub2_nspin = 0
    if(allocated(sub2_fbkey)) deallocate(sub2_fbkey, sub2_fboff)
    sub2_nfb = 0
    if(allocated(sub2_synid)) deallocate(sub2_synid, sub2_synhas, sub2_syno, sub2_synfs, sub2_syna, sub2_synst)
    if(allocated(sub2_srcmk)) deallocate(sub2_srcmk, sub2_srcdu)
    sub2_srcon = .false.
    if(allocated(sub2_rcell)) deallocate(sub2_rcell)
    if(allocated(sub2_rgrid)) deallocate(sub2_rgrid)
    if(allocated(sub2_rflux)) deallocate(sub2_rflux)
    sub2_synn = 0
    sub2_nrslot = 0
    sub2_nrgrid = 0
    sub2_accn = 0
    if(allocated(sub2_task_id)) deallocate(sub2_task_id)
    if(allocated(sub2_task_rank)) deallocate(sub2_task_rank)
    if(allocated(sub2_task_load)) deallocate(sub2_task_load)
    if(allocated(sub2_bc)) deallocate(sub2_bc)
    if(allocated(sub2_bc_off)) deallocate(sub2_bc_off)
    if(allocated(sub2_ghostkey)) deallocate(sub2_ghostkey)
    if(allocated(sub2_ghostsrc)) deallocate(sub2_ghostsrc)
    if(allocated(sub2_ghostidx)) deallocate(sub2_ghostidx)
    if(allocated(sub2_acckey)) deallocate(sub2_acckey, sub2_accr2)
    if(allocated(sub2_accoff)) deallocate(sub2_accoff)
    sub2_nacc = 0
    if(allocated(sub2_hq)) deallocate(sub2_hq, sub2_hqh, sub2_hf, sub2_hdq)
    if(allocated(sub2_hfe)) deallocate(sub2_hfe, sub2_hfu, sub2_hei)
    if(allocated(sub2_hfm)) deallocate(sub2_hfm, sub2_phiold, sub2_ekick)
    if(allocated(sub2_mg)) deallocate(sub2_mg)
    if(allocated(sub2_pwork)) deallocate(sub2_pwork)
    sub2_nbc = 0
    sub2_nghost = 0
    sub2_mg_nlev = 0
end subroutine sub2_deinit
!################################################################
!################################################################
!################################################################
!################################################################
subroutine sub2_init_readparam()
    use sub2_commons
    implicit none

    !! Local Variables
    character(len=80) :: namelist_file
    logical :: nml_ok
    integer :: ilun, ierr
    !! Read parameters from the namelist file

    namelist_file = TRIM(sub2_ramparam%namelist_file)
    inquire(file=namelist_file, exist=nml_ok)

    if(.not. nml_ok) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('Namelist file not found: '//trim(namelist_file), 'sub2_init_readparam')
        end if

        call sub2_cleanstop()
    end if

    !! ierr < 0 : &SUB2_PARAMS block not found (EOF) -> keep default values
    !! ierr > 0 : read error (typo, unknown variable, wrong type) -> stop
    open(newunit=ilun, file=namelist_file, status='old', action='read')
    rewind(ilun)
    read(ilun, nml=sub2_params, iostat=ierr)
    close(ilun)

    if(ierr > 0) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('Error reading &SUB2_PARAMS in '//trim(namelist_file), 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    else if(ierr < 0) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('&SUB2_PARAMS not found: using default values', 'sub2_init_readparam')
        end if
    end if

    !! Check if the parameters are set correctly
    if(sub2_nn <= 0) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_nn must be greater than 0', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if

    if(sub2_ndim < 1 .or. sub2_ndim > 3) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_ndim must be between 1 and 3', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if

    if(sub2_ic_type < 0 .or. sub2_ic_type > 1) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_ic_type must be 0 (uniform) or 1 (central)', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if

    if(sub2_ic_type == 1 .and. (sub2_ic_rc <= 0.0D0 .or. sub2_ic_alpha < 0.0D0)) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_ic_type=1 needs sub2_ic_rc > 0 and sub2_ic_alpha >= 0', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if

    !! fill of a new grid
    select case(trim(adjustl(sub2_ic_fill)))
    case('recon', 'host')
        sub2_ic_fill = trim(adjustl(sub2_ic_fill))
    case default
        if(sub2_ramparam%myid .eq. 1) call sub2_log('sub2_ic_fill must be recon or host', 'sub2_init_readparam')
        call sub2_cleanstop()
    end select

    select case(trim(adjustl(sub2_debug_bc)))
    case('livebc', 'livebc1')
        sub2_bc_mode = sub2_bc_live1
    case('livebc2')
        sub2_bc_mode = sub2_bc_live2
    case('livebc3')
        sub2_bc_mode = sub2_bc_live3
    case('splitbc2')
        sub2_bc_mode = sub2_bc_split2
    case('splitbc3')
        sub2_bc_mode = sub2_bc_split3
    case('sinkbc2')
        sub2_bc_mode = sub2_bc_sink2
    case('sinkbc3')
        sub2_bc_mode = sub2_bc_sink3
    case('massbc2')
        sub2_bc_mode = sub2_bc_mass2
    case('massbc3')
        sub2_bc_mode = sub2_bc_mass3
    case('isolated')
        sub2_bc_mode = sub2_bc_isolated
    case('periodic')
        sub2_bc_mode = sub2_bc_periodic
    case default
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_debug_bc must be livebc1-3, splitbc2-3, sinkbc2-3, massbc2-3, isolated or periodic: '// &
                & trim(sub2_debug_bc), 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end select
    sub2_bc_issplit = (sub2_bc_mode == sub2_bc_split2 .or. sub2_bc_mode == sub2_bc_split3 .or. &
                     & sub2_bc_mode == sub2_bc_sink2 .or. sub2_bc_mode == sub2_bc_sink3 .or. &
                     & sub2_bc_mode == sub2_bc_mass2 .or. sub2_bc_mode == sub2_bc_mass3)
    sub2_bc_cellmass = (sub2_bc_mode == sub2_bc_mass2 .or. sub2_bc_mode == sub2_bc_mass3)
    sub2_bc_splitgas = (sub2_bc_mode == sub2_bc_split2 .or. sub2_bc_mode == sub2_bc_split3 .or. sub2_bc_cellmass)
    sub2_bc_islive  = (sub2_bc_mode == sub2_bc_live1 .or. sub2_bc_mode == sub2_bc_live2 .or. &
                     & sub2_bc_mode == sub2_bc_live3 .or. sub2_bc_issplit)
    if(sub2_bc_massnb < 0 .or. sub2_bc_massnb > 2) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_bc_massnb must be 0, 1 or 2 (cells within the received halo)', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if
    if(sub2_mp_lmax < 2 .or. sub2_mp_lmax > 4) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_mp_lmax must be 2, 3 or 4', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if
    if(sub2_bc_atm .and. (.not. sub2_bc_islive .or. sub2_bc_mode == sub2_bc_live1 .or. .not. sub2_gravity)) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_bc_atm needs a live lattice mode (livebc2/3, splitbc, sinkbc, massbc) and sub2_gravity', &
                & 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if
    if(sub2_bc_deplete < 0.0D0 .or. sub2_bc_deplete > 1.0D0) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_bc_deplete must be in [0, 1] (0: off)', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if
    if(sub2_bc_issplit .and. sub2_ndim /= 3) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('splitbc2-3 / sinkbc2-3 / massbc2-3 need sub2_ndim = 3', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if

    select case(trim(adjustl(sub2_riemann)))
    case('llf')
        sub2_riem_mode = sub2_riem_llf
    case('hll')
        sub2_riem_mode = sub2_riem_hll
    case('hllc')
        sub2_riem_mode = sub2_riem_hllc
    case default
        if(sub2_ramparam%myid .eq. 1) call sub2_log('sub2_riemann must be llf, hll or hllc: '//trim(sub2_riemann), &
            & 'sub2_init_readparam')
        call sub2_cleanstop()
    end select
    if(sub2_slope_type < 0 .or. sub2_slope_type > 2) then
        if(sub2_ramparam%myid .eq. 1) call sub2_log('sub2_slope_type must be 0, 1 or 2', 'sub2_init_readparam')
        call sub2_cleanstop()
    end if

    select case(trim(adjustl(sub2_poisson_type)))
    case('sor')
        sub2_pois_mode = sub2_pois_sor
    case('cg')
        sub2_pois_mode = sub2_pois_cg
    case('mg')
        sub2_pois_mode = sub2_pois_mg
    case default
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_poisson_type must be sor, cg or mg: '//trim(sub2_poisson_type), 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end select

    if(sub2_poisson_tol <= 0.0D0 .or. sub2_poisson_maxiter < 1) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_poisson_tol must be > 0 and sub2_poisson_maxiter >= 1', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if

    if(sub2_courant_factor <= 0.0D0 .or. sub2_courant_factor > 1.0D0) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_courant_factor must be in (0, 1]', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if

    if(sub2_log_fine < 0) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_log_fine must be >= 0', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if

    if(sub2_foutput < 0) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_foutput must be >= 0', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if

    if(sub2_poisson_every < 1) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_poisson_every must be >= 1', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if

    !! Box B = sub2_box_factor x the finest RAMSES cell at aexp = 1. Cosmological runs: 1
    !! (B/L at the deepest level already varies with aexp, about 0.65-1.7; another factor
    !! makes the grids wait, with no SUB2 accretion or feedback, or stops the run with
    !! B >= 2 L). Without cosmology B/L = the factor at the deepest level: below
    !! sub2_box_minl = 0.5 the grids would wait for the whole run, at 2 no grid fits.
    if(sub2_ramparam%cosmo) then
        if(abs(sub2_box_factor - 1.0D0) > 1.0D-12) then
            if(sub2_ramparam%myid .eq. 1) then
                call sub2_log('sub2_box_factor must be 1 in cosmological runs '// &
                    & '(box = the finest RAMSES cell at aexp = 1)', 'sub2_init_readparam')
            end if
            call sub2_cleanstop()
        end if
    else if(sub2_box_factor < sub2_box_minl .or. sub2_box_factor >= dble(sub2_nl - 1)) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_box_factor must be in [0.5, 2) without cosmology '// &
                & '(below 0.5 the grids never run, at 2 no grid fits)', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if

    if(sub2_box_remap_tol <= 0.0D0) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_box_remap_tol must be > 0', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if

    if(sub2_nsub_cap < 0) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_nsub_cap must be >= 0', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if

    if(sub2_nsub_max < 1) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_nsub_max must be >= 1', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if

    if(sub2_pfix_eta < 0.0D0 .or. sub2_pfix_eta >= 1.0D0) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_pfix_eta must be in [0, 1)', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if

    if(sub2_sink_soft < 0.0D0 .or. sub2_sink_soft >= 0.5D0*dble(sub2_nn)) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_sink_soft must be in [0, sub2_nn/2) (cells)', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if

    select case(trim(adjustl(sub2_time_integ)))
    case('euler')
        sub2_integ_mode = sub2_integ_euler
    case('kdk')
        sub2_integ_mode = sub2_integ_kdk
    case default
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_time_integ must be euler or kdk: '//trim(sub2_time_integ), 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end select

    if(sub2_grav_econs .and. .not. sub2_gravity) sub2_grav_econs = .false.
    if(sub2_grav_econs .and. sub2_integ_mode /= sub2_integ_kdk) then
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_grav_econs needs sub2_time_integ = kdk', 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end if

    !! Active mode: needs the boundary fluxes of a live grid (bflux) and d = 3;
    !! otherwise passive. Passive is for dedicated tests only. The standalone builds
    !! (sub2test, -DSUB2_STANDALONE) have no RAMSES cells to exchange with: passive.
#ifdef SUB2_STANDALONE
    sub2_active = .false.
#endif
    if(sub2_active .and. (.not. sub2_bc_islive .or. sub2_ndim /= 3)) then
        sub2_active = .false.
        if(sub2_ramparam%myid .eq. 1) write(*,'(A)') &
            & ' SUB2: passive mode (boundary not live or sub2_ndim /= 3): dedicated tests only'
#ifndef SUB2_STANDALONE
    else if(.not. sub2_active) then
        if(sub2_ramparam%myid .eq. 1) write(*,'(A)') &
            & ' SUB2 WARNING: sub2_active = .false. (passive mode) is for dedicated tests only, '// &
            & 'not for science runs'
#endif
    end if
    !! weight of the covered part in the restriction
    select case(trim(adjustl(sub2_restrict_wt)))
    case('volume', 'mass')
        sub2_restrict_wt = trim(adjustl(sub2_restrict_wt))
    case default
        if(sub2_ramparam%myid .eq. 1) call sub2_log('sub2_restrict_wt must be volume or mass', 'sub2_init_readparam')
        call sub2_cleanstop()
    end select
    if(sub2_active .and. sub2_restrict .and. sub2_ramparam%myid .eq. 1) &
        & write(*,'(2A)') ' SUB2: restriction weight ', trim(sub2_restrict_wt)

    select case(trim(adjustl(sub2_accretion)))
    case('none')
        sub2_acc_mode = sub2_acc_none
    case('bondi')
        sub2_acc_mode = sub2_acc_bondi
    case('auto')
        sub2_acc_mode = sub2_acc_auto
    case('kang25')
        sub2_acc_mode = sub2_acc_kang25
    case('custom')
        sub2_acc_mode = sub2_acc_custom
    case default
        if(sub2_ramparam%myid .eq. 1) then
            call sub2_log('sub2_accretion must be none, bondi, auto, kang25 or custom: '//trim(sub2_accretion), &
                & 'sub2_init_readparam')
        end if
        call sub2_cleanstop()
    end select
    !! viscosity
    !! Sink mergers
    select case(trim(adjustl(sub2_merge)))
    case('inherit')
        sub2_mrg_mode = sub2_mrg_inherit
    case('ramses')
        sub2_mrg_mode = sub2_mrg_ramses
    case('nbody')
        sub2_mrg_mode = sub2_mrg_nbody
    case default
        if(sub2_ramparam%myid .eq. 1) call sub2_log('sub2_merge must be inherit, nbody or ramses: '//trim(sub2_merge), &
            & 'sub2_init_readparam')
        call sub2_cleanstop()
    end select
    if(sub2_merge_qmax < 0.0D0 .or. sub2_merge_qmax > 1.0D0 .or. sub2_merge_rbin < 0.0D0 .or. sub2_merge_eps <= 0.0D0) then
        if(sub2_ramparam%myid .eq. 1) call sub2_log('need 0 <= sub2_merge_qmax <= 1, sub2_merge_rbin >= 0, sub2_merge_eps > 0', &
            & 'sub2_init_readparam')
        call sub2_cleanstop()
    end if
    sub2_nbody_qmax = sub2_merge_qmax
    sub2_nbody_rbin = sub2_merge_rbin
    sub2_nbody_eps  = sub2_merge_eps
    if(sub2_ramparam%myid .eq. 1) write(*,'(3A,1P,E10.3,A,L2)') ' SUB2 merge: ', trim(adjustl(sub2_merge)), &
        & '   rmerge =', sub2_ramparam%rmerge, '   vrel_merge =', sub2_ramparam%vrel_merge
    if(sub2_mrg_mode == sub2_mrg_nbody .and. sub2_ramparam%myid .eq. 1) write(*,'(A,1P,3(A,E10.3))') ' SUB2 merge nbody:', &
        & '   q_max =', sub2_nbody_qmax, '   r_bin/dx =', sub2_nbody_rbin, '   eps/dx =', sub2_nbody_eps

    !! Dynamical friction
    select case(trim(adjustl(sub2_df)))
    case('none')
        sub2_df_mode = 0
    case('chandra')
        sub2_df_mode = 1
    case('petts')
        sub2_df_mode = 2
    case default
        if(sub2_ramparam%myid .eq. 1) call sub2_log('sub2_df must be none, chandra or petts: '//trim(sub2_df), 'sub2_init_readparam')
        call sub2_cleanstop()
    end select
    select case(trim(adjustl(sub2_df_bg)))
    case('auto')
        sub2_df_ana = .true.;  sub2_df_par = .true.
    case('analytic')
        sub2_df_ana = .true.;  sub2_df_par = .false.
    case('particles')
        sub2_df_ana = .false.;  sub2_df_par = .true.
    case default
        if(sub2_ramparam%myid .eq. 1) call sub2_log('sub2_df_bg must be auto, analytic or particles: '//trim(sub2_df_bg), &
            & 'sub2_init_readparam')
        call sub2_cleanstop()
    end select
    if(sub2_df_ana .and. sub2_ramparam%ext_type /= 3) sub2_df_ana = .false.   !! Hernquist only
    if(sub2_df_rmax <= 0.0D0 .or. sub2_df_nmin < 1 .or. sub2_df_lnlam < 0.0D0) then
        if(sub2_ramparam%myid .eq. 1) call sub2_log('need sub2_df_rmax > 0, sub2_df_nmin >= 1, sub2_df_lnlam >= 0', &
            & 'sub2_init_readparam')
        call sub2_cleanstop()
    end if
    if(sub2_ramparam%myid .eq. 1) then
        write(*,'(3A,2(A,L2),1P,A,E10.3,A,I5,A,E10.3)') ' SUB2 DF: ', trim(adjustl(sub2_df)), '', '   analytic', sub2_df_ana, &
            & '   particles', sub2_df_par, '   rmax/dx_min =', sub2_df_rmax, '   nmin =', sub2_df_nmin, '   lnL =', sub2_df_lnlam
        if(sub2_mrg_mode == sub2_mrg_nbody) write(*,'(A,L2)') ' SUB2 DF: gas friction of satellites outside the box', sub2_df_gas
        if(sub2_ramparam%drag_part .and. sub2_smbh) write(*,'(A)') &
            & ' SUB2 DF: RAMSES drag_part is not used with sub2_smbh (SUB2 computes the friction)'
    end if

    select case(trim(adjustl(sub2_visc)))
    case('none')
        sub2_visc_mode = sub2_visc_none
    case('alpha')
        sub2_visc_mode = sub2_visc_alpham
    case('const')
        sub2_visc_mode = sub2_visc_const
    case default
        if(sub2_ramparam%myid .eq. 1) call sub2_log('sub2_visc must be none, alpha or const: '//trim(sub2_visc), &
            & 'sub2_init_readparam')
        call sub2_cleanstop()
    end select
    if(sub2_visc_mode /= sub2_visc_none) then
        if(sub2_visc_alpha <= 0.0D0 .or. sub2_visc_nu < 0.0D0 .or. sub2_visc_vsup < 0.0D0 .or. sub2_visc_nmax < 1) then
            if(sub2_ramparam%myid .eq. 1) call sub2_log('sub2_visc: needs sub2_visc_alpha > 0, sub2_visc_nu >= 0, '// &
                & 'sub2_visc_vsup >= 0, sub2_visc_nmax >= 1', 'sub2_init_readparam')
            call sub2_cleanstop()
        end if
        if((sub2_visc_mode == sub2_visc_alpham .or. sub2_visc_vsup > 0.0D0) .and. .not. sub2_gravity) then
            if(sub2_ramparam%myid .eq. 1) call sub2_log('sub2_visc = alpha and sub2_visc_vsup > 0 need sub2_gravity', &
                & 'sub2_init_readparam')
            call sub2_cleanstop()
        end if
    end if
    !! custom: the four choices (all required)
    if(sub2_acc_mode == sub2_acc_custom) then
        sub2_acc_rad = acc_opt(sub2_acc_radius, 'fixed', 'bondi', '', 'sub2_acc_radius')
        sub2_acc_smp = acc_opt(sub2_acc_sample, 'kernel', 'zone', 'shell', 'sub2_acc_sample')
        sub2_acc_rt  = acc_opt(sub2_acc_rate, 'bhl', 'flux', 'sonic', 'sub2_acc_rate')
        sub2_acc_rmode = acc_opt(sub2_acc_removal, 'kernel', 'uniform', 'mass', 'sub2_acc_removal')
        if(sub2_acc_smp == sub2_as_shell .and. sub2_nn < 8) then
            if(sub2_ramparam%myid .eq. 1) call sub2_log('sub2_acc_sample = shell needs sub2_nn >= 8', 'sub2_init_readparam')
            call sub2_cleanstop()
        end if
    end if
    if(sub2_acc_mode /= sub2_acc_none) then
        if(sub2_ndim /= 3 .or. .not. sub2_gravity) then
            if(sub2_ramparam%myid .eq. 1) then
                call sub2_log('sub2_accretion needs sub2_ndim = 3 and sub2_gravity', 'sub2_init_readparam')
            end if
            call sub2_cleanstop()
        end if
        if(sub2_acc_rcells < 1.0D0 .or. sub2_acc_rcells > 0.5D0*dble(sub2_nn) .or. sub2_acc_alpha <= 0.0D0) then
            if(sub2_ramparam%myid .eq. 1) then
                call sub2_log('sub2_acc_rcells must be in [1, sub2_nn/2] and sub2_acc_alpha > 0', 'sub2_init_readparam')
            end if
            call sub2_cleanstop()
        end if
        !! auto: the ambient shell (2 - 4 cells) must lie inside the grid
        if(sub2_acc_mode == sub2_acc_auto .and. sub2_nn < 8) then
            if(sub2_ramparam%myid .eq. 1) then
                call sub2_log('sub2_accretion = auto needs sub2_nn >= 8', 'sub2_init_readparam')
            end if
            call sub2_cleanstop()
        end if
    end if

    !! Sinks SUB2 takes (sub2_smbh, sub2_star)
    if(.not. sub2_smbh .and. .not. sub2_star) then
        if(sub2_ramparam%myid .eq. 1) call sub2_log('sub2_on needs sub2_smbh or sub2_star', 'sub2_init_readparam')
        call sub2_cleanstop()
    end if
    if(sub2_smbh) then
        !! RAMSES accretion (grow_bondi or grow_jeans, any bondi) skips these sinks;
        !! sub2_grow sets their rates and spin
        !! jsink: the grid gas angular momentum (sub2_accjg, sub2_set_jsink), so no random_jet
        if(sub2_ramparam%random_jet) then
            if(sub2_ramparam%myid .eq. 1) call sub2_log('sub2_smbh does not support RAMSES random_jet '// &
                & '(jsink of the SUB2 sinks is the grid gas angular momentum): set random_jet=.false.', &
                & 'sub2_init_readparam')
            call sub2_cleanstop()
        end if
        !! AGN_feedback skips them too, with its rt_AGN photons; SUB2 has no AGN radiation yet
        if(sub2_ramparam%rt_agn) then
            if(sub2_ramparam%myid .eq. 1) call sub2_log('sub2_smbh does not support RAMSES rt_AGN '// &
                & '(no AGN radiation from the SUB2 sinks): set rt_AGN=.false.', 'sub2_init_readparam')
            call sub2_cleanstop()
        end if
    else
        !! SMBH sinks left to RAMSES: no grid, RAMSES mergers and drag
        sub2_mrg_mode = sub2_mrg_ramses
        sub2_df_mode  = 0
    end if
    if(sub2_ramparam%myid .eq. 1) then
        write(*,'(A,2(A,L2))') ' SUB2 sinks:', '   sub2_smbh', sub2_smbh, '   sub2_star', sub2_star
        if(sub2_smbh) write(*,'(A)') ' SUB2 sinks: SMBH accretion and AGN feedback by SUB2 only'
        if(sub2_smbh .and. sub2_acc_mode == sub2_acc_none) write(*,'(A)') &
            & ' SUB2 sinks: sub2_accretion = none: the SMBH sinks do not accrete'
        if(.not. sub2_smbh) write(*,'(A)') ' SUB2 sinks: SMBH sinks left to RAMSES (sub2_merge = ramses, sub2_df = none)'
        if(sub2_star) write(*,'(A)') ' SUB2 sinks: RAMSES-yOMP has no star-formation sinks: sub2_star gives no grid'
    end if

    !! AGN feedback inside the grid: SMBH sinks of SUB2, with the accretion of SUB2 and
    !! RAMSES sink_AGN
    sub2_fb_on = sub2_smbh .and. sub2_acc_mode /= sub2_acc_none .and. sub2_ramparam%sink_agn
    !! AGN parameters of the grids: sub2_agn_* when set, else the RAMSES value
    sub2_agn%x_floor = own(sub2_agn_xfloor,  sub2_ramparam%x_floor)
    sub2_agn%eagn_t  = own(sub2_agn_eff_t,   sub2_ramparam%eagn_t)
    sub2_agn%eagn_k  = own(sub2_agn_eff_k,   sub2_ramparam%eagn_k)
    sub2_agn%tagn    = own(sub2_agn_tagn,    sub2_ramparam%tagn)
    sub2_agn%t2max_k = own(sub2_agn_t2max,   sub2_ramparam%t2max/sub2_ramparam%aexp)
    sub2_agn%t2max   = sub2_agn%t2max_k*sub2_ramparam%aexp
    sub2_agn%f_ek    = own(sub2_agn_fek,     sub2_ramparam%f_ek)
    sub2_agn%mload   = own(sub2_agn_mload,   sub2_ramparam%mload)
    sub2_agn%jetfrac = own(sub2_agn_jetfrac, sub2_ramparam%jetfrac)
    sub2_agn%eps     = sub2_agn_eps
    select case(trim(adjustl(sub2_agn_mad)))
    case('inherit');  sub2_agn%mad_jet = sub2_ramparam%mad_jet
    case('on');       sub2_agn%mad_jet = .true.
    case('off');      sub2_agn%mad_jet = .false.
    case default
        call agn_stop('sub2_agn_mad must be inherit, on or off')
    end select
    select case(trim(adjustl(sub2_agn_jaxis)))
    case('inherit');  sub2_agn%jaxis = 0
    case('spin');     sub2_agn%jaxis = 1
    case('gas');      sub2_agn%jaxis = 2
    case('fixed');    sub2_agn%jaxis = 3
    case default
        call agn_stop('sub2_agn_jaxis must be inherit, spin, gas or fixed')
    end select
    select case(trim(adjustl(sub2_agn_msrc)))
    case('sphere');   sub2_agn%msrc = 0
    case('jet');      sub2_agn%msrc = 1
    case default
        call agn_stop('sub2_agn_msrc must be sphere or jet')
    end select
    if(sub2_agn%jaxis == 3) then
        if(sum(sub2_agn_jvec**2) <= 0.0D0) call agn_stop('sub2_agn_jvec must be non-zero')
        sub2_agn%jvec = sub2_agn_jvec/sqrt(sum(sub2_agn_jvec**2))
    end if
    if(sub2_agn%f_ek > 1.0D0) call agn_stop('sub2_agn_fek must be in [0, 1]')
    if(sub2_agn_eps >= 1.0D0) call agn_stop('sub2_agn_eps must be in (0, 1), or < 0 for RAMSES')
    if(sub2_fb_on .and. sub2_ramparam%myid == 1) then
        write(*,'(A,1P,4(A,E10.3))') ' SUB2 AGN:', ' X_floor =', sub2_agn%x_floor, '  eAGN_T =', sub2_agn%eagn_t, &
            & '  eAGN_K =', sub2_agn%eagn_k, '  TAGN =', sub2_agn%tagn
        write(*,'(A,1P,4(A,E10.3),A,L2,2A)') ' SUB2 AGN:', ' T2maxAGN =', sub2_agn%t2max_k, '  f_ek =', sub2_agn%f_ek, &
            & '  mload =', sub2_agn%mload, '  jetfrac =', sub2_agn%jetfrac, '  mad =', sub2_agn%mad_jet, &
            & '  jaxis = ', trim(adjustl(sub2_agn_jaxis))
        write(*,'(2A)') ' SUB2 AGN: jet mass loading from ', trim(adjustl(sub2_agn_msrc))
        if(sub2_agn%eps > 0.0D0) write(*,'(A,1P,E10.3)') ' SUB2 AGN: eps_r (fixed) =', sub2_agn%eps
    end if
    !! default: N/8, but at least 2 cells beyond the accretion region (heating inside it
    !! leaves a hot, nearly empty core that does not cool), at most the largest radius
    if(sub2_fb_rcells <= 0.0D0) sub2_fb_rcells = min(max(0.125D0*dble(sub2_nn), sub2_acc_rcells + 2.0D0), &
        & 0.5D0*dble(sub2_nn)/sqrt(2.0D0))
    if(sub2_fb_on) then
        if(sub2_fb_rcells < 1.0D0 .or. sub2_fb_rcells > 0.5D0*dble(sub2_nn)/sqrt(2.0D0)) then
            if(sub2_ramparam%myid .eq. 1) then
                call sub2_log('sub2_fb_rcells must be in [1, sub2_nn/(2 sqrt 2)]', 'sub2_init_readparam')
            end if
            call sub2_cleanstop()
        end if
        if(sub2_jet_rcells /= 0.0D0 .and. (sub2_jet_rcells < 1.0D0 .or. sub2_jet_rcells > sub2_fb_rcells)) then
            if(sub2_ramparam%myid .eq. 1) then
                call sub2_log('sub2_jet_rcells must be 0 (= sub2_fb_rcells) or in [1, sub2_fb_rcells]', 'sub2_init_readparam')
            end if
            call sub2_cleanstop()
        end if
    end if

contains
    !! v when set (>= 0), else the RAMSES value r
    real(sub2_dp) function own(v, r)
        real(sub2_dp), intent(in) :: v, r
        own = r
        if(v >= 0.0D0) own = v
    end function own

    subroutine agn_stop(msg)
        character(len=*), intent(in) :: msg
        if(sub2_ramparam%myid .eq. 1) call sub2_log(msg, 'sub2_init_readparam')
        call sub2_cleanstop()
    end subroutine agn_stop

    !! index (1, 2, 3) of the value v among the options o1, o2, o3 ('' = unused); stops
    !! for any other value
    integer function acc_opt(v, o1, o2, o3, nm)
        character(len=*), intent(in) :: v, o1, o2, o3, nm
        character(len=16) :: t
        character(len=64) :: opts
        t = trim(adjustl(v))
        opts = o1//', '//o2
        if(len_trim(o3) > 0) opts = trim(opts)//', '//o3
        acc_opt = 0
        if(t == o1) acc_opt = 1
        if(t == o2) acc_opt = 2
        if(len_trim(o3) > 0 .and. t == o3) acc_opt = 3
        if(acc_opt == 0) then
            if(sub2_ramparam%myid .eq. 1) then
                call sub2_log(nm//' must be '//trim(opts)//' with sub2_accretion = custom: '//trim(v), &
                    & 'sub2_init_readparam')
            end if
            call sub2_cleanstop()
        end if
    end function acc_opt

end subroutine sub2_init_readparam