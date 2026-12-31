module sub2_commons
    use sub2_parameters
    implicit none

    !!----- RAMSES cells a grid box overlaps. The box (side B = sub2_info%boxlen, centred on
    !!       the sink) and the RAMSES cells of the SUB2 level (side L = sub2_info%lcell) obey
    !!       B < (sub2_nl - 1) L (sub2_box_check), so the box overlaps at most sub2_nl cells
    !!       per dimension. Lattice r = 0..sub2_nl-1 per dimension from the cell that holds the
    !!       box corner x_s - B/2 (sub2_syno); bin b = 1 + r1 + nl r2 + nl^2 r3 (sub2_bin,
    !!       sub2_nbin bins). With the ring of neighbours, r = -1..nl: slot
    !!       1 + (r1+1) + nlr (r2+1) + nlr^2 (r3+1) (sub2_nslot slots); a pair (lower cell r,
    !!       direction d) is slot + sub2_nslot (d-1) (sub2_npair).
    integer, parameter :: sub2_nl = 3
    integer, parameter :: sub2_nbin = sub2_nl**3
    integer, parameter :: sub2_nlr = sub2_nl + 2
    integer, parameter :: sub2_nslot = sub2_nlr**3
    integer, parameter :: sub2_npair = 3*sub2_nslot
    integer, parameter :: sub2_npl = sub2_nl - 1           !! RAMSES face planes inside the box per dimension

    !!---- Grid variable
    type sub2_gridtype
        !! host sink properties
        integer :: sink_ind                     !! index of the host sink in sub2_sinkarray (= RAMSES sink index)
                                                !!   valid within one coarse step, reset by sub2_coarse
        integer :: sink_id                      !! id of the host sink particle
        real(sub2_dp) :: sink_mass              !! mass of the host sink particle

        !! global grid properties
        real(sub2_dp) :: mass_tot               !! total mass of the grid

        !! grid array
        real(sub2_dp), dimension(:,:), allocatable :: hydro  !! (sub2_nn+2)^sub2_ndim X sub2_nhydro

        !! potential
        real(sub2_dp), dimension(:), allocatable :: phi  !! (sub2_nn+2)^sub2_ndim 

        !! splitbc2/3, sinkbc2/3: external part E of the ghost phi (1:sub2_nghost, order of
        !! sub2_ghostkey), set once per fine step by sub2_set_ghost_live
        real(sub2_dp), dimension(:), allocatable :: phiext

        !! sub2_bc_tinterp: E of the previous fine step and dE/dt (1:sub2_nghost);
        !! eprev_ok = .false. until a previous E exists (new grid, restart)
        real(sub2_dp), dimension(:), allocatable :: phiprev, phidot
        logical :: eprev_ok = .false.

        !! Live modes (sub2_set_ghost_live, once per fine step):
        !!   gslope(n,ivar,idim) : limited slope of the primitive variables (rho, v, P)
        !!                         in the ghost cell n, per SUB2 cell width (from the
        !!                         RAMSES cells; used by the MUSCL reconstruction)
        !!   bflux(n,ivar)       : mass, momentum, energy that left the grid through the
        !!                         face of ghost n during the fine step (outflow > 0;
        !!                         for the feedback to RAMSES)
        real(sub2_dp), dimension(:,:,:), allocatable :: gslope
        real(sub2_dp), dimension(:,:), allocatable :: bflux

        !! Active mode (sub2_active), per fine step, for the transport exchange with
        !! RAMSES (sub2_sync_collect):
        !!   bstate(n,ivar)   : sum over the sub-steps of the face state (mean of the
        !!                      interior and the ghost cell) x dt x area at ghost n
        !!   pface(m,d)       : offset (from the box centre) of the m-th RAMSES cell face
        !!                      inside the box along d (sub2_box_faces), lattice m-1 | m
        !!   pidx(m,d)        : that face lies between interior indices pidx and pidx+1
        !!                      along d (0 or N: in the first or last interior cell, on
        !!                      the box face side of its centre; -1: no such face inside
        !!                      the box)
        !!   pflux(:,l,m,d), pstate(:,l,m,d) : flux x dt x area and face state x dt x area
        !!                      summed over the SUB2 faces on that plane, per lateral
        !!                      RAMSES cell l = 1 + r_e1 + nl r_e2 (the other two dims)
        real(sub2_dp), dimension(:,:), allocatable :: bstate
        real(sub2_dp), dimension(1:sub2_npl,1:3) :: pface = 0.0D0
        integer, dimension(1:sub2_npl,1:3) :: pidx = -1
        real(sub2_dp), dimension(1:5,1:sub2_nl**2,1:sub2_npl,1:3) :: pflux = 0.0D0, pstate = 0.0D0

        !! Live modes, sub2_bc_tinterp (sub2_set_ghost_live, sub2_ghost_state):
        !!   gq(n,ivar)    : ghost n at t^n in primitive variables, lab frame (rho, v, P)
        !!   gqdot(n,ivar) : (gq^n - gq^(n-1))/dt^(n-1), 0 without a previous fine step
        !!   gprev_ok      : gq holds a previous fine step (.false.: new grid, restart
        !!                   without it); gdot_on: gqdot /= 0 in this fine step
        real(sub2_dp), dimension(:,:), allocatable :: gq, gqdot
        logical :: gprev_ok = .false.
        logical :: gdot_on  = .false.

        !! Active mode, ghost depletion (sub2_bc_deplete > 0, live lattice modes;
        !! sub2_set_ghost_live once per fine step, sub2_boundary every sub-step):
        !!   gdon(n)    : donor slot of ghost n (sub2_slot of the RAMSES lattice cell of the
        !!                ghost relative to the box, -1..nl);
        !!                0: no transfer face (edge or corner ghost, or ghost and interior
        !!                cell in the same RAMSES cell)
        !!   gvn(n)     : frame velocity along the outward normal of the face of ghost n
        !!                (outflow through the fixed face = bflux + gvn bstate, mass)
        !!   gscl(n)    : depletion factor s of ghost n in the current sub-step
        !!   ghyd0(n,:) : ghost state set by sub2_set_ghost_live (undepleted, tau = 0)
        !!   dep_m(b)   : mass of donor cell b at the start of the fine step (0: none)
        integer, dimension(:), allocatable :: gdon
        real(sub2_dp), dimension(:), allocatable :: gvn, gscl
        real(sub2_dp), dimension(:,:), allocatable :: ghyd0
        real(sub2_dp), dimension(1:sub2_nslot) :: dep_m = 0.0D0

        !! Velocity of the sink frame in which the grid velocities are expressed
        !! (sub2_frame_update); vframe_ok = .false. until it is known (new restart)
        real(sub2_dp), dimension(1:3) :: vframe = 0.0D0
        logical :: vframe_ok = .false.

        !! Active mode: a new grid whose mass is not yet matched to the RAMSES cells it
        !! covers (sub2_ic_match, first fine step with all of them at nlevelmax).
        !! Kept with the accretion state (sub2_acc_pack, value 20).
        logical :: ic_fix = .false.
        !! sub2_ic_fill = 'recon': a new grid still holding the host-cell fill, filled again
        !! from the RAMSES cells of the box lattice (sub2_set_ghost_live, first fine step
        !! with all of them at the SUB2 level). Packed with ic_fix (value 20: 1 ic_fix + 2 ic_fill).
        logical :: ic_fill = .false.

        !! Accretion (sub2_accrete, sub2_accretion = 'bondi'):
        !!   acc_m, acc_p : mass and momentum (sink frame) removed from the grid since its
        !!                  creation (to be given to the RAMSES sink by the feedback)
        !!   acc_mdot     : Bondi rate of the last sub-step
        !!   acc_rho, acc_c2, acc_v2 : kernel averages of the last sub-step
        !!   acc_r2k      : kernel width^2 for the next sub-step (0: not yet known)
        !!   acc_dmstep   : mass removed and not yet taken by RAMSES (added every fine step,
        !!                  handed over by sub2_acc_handover, set to 0 by sub2_acc_take)
        !!   acc_mdotstep : mean rate of the last fine step (removed mass / dt)
        !!   acc_dmbin(b) : acc_dmstep split over the RAMSES cells (of the SUB2 level) the
        !!                  removed gas lies in, by the overlap of each grid cell
        !!                  (sub2_keysplit), bin b of the box lattice (sub2_bin)
        !!   acc_mdotmax  : upper limit of the rate from RAMSES (Eddington; 0 while RAMSES
        !!                  holds back accretion, Esave /= 0); < 0 = none. Set every fine step.
        real(sub2_dp) :: acc_m = 0.0D0, acc_mdot = 0.0D0, acc_rho = 0.0D0, acc_c2 = 0.0D0, acc_v2 = 0.0D0
        real(sub2_dp) :: acc_r2k = 0.0D0
        real(sub2_dp) :: acc_dmstep = 0.0D0, acc_mdotstep = 0.0D0
        real(sub2_dp), dimension(1:sub2_nbin) :: acc_dmbin = 0.0D0
        !!   acc_dpbin(:,b): momentum (grid frame) of the mass in acc_dmbin(b), given to the
        !!                  RAMSES sink with it (accrete_sub2)
        real(sub2_dp), dimension(1:3,1:sub2_nbin) :: acc_dpbin = 0.0D0
        real(sub2_dp) :: acc_mdotmax = -1.0D0
        real(sub2_dp), dimension(1:3) :: acc_p = 0.0D0
        !!   acc_jg: angular momentum the accreted gas took from the grid since the start of
        !!           the coarse step, sum dm r x (v - v_sink) (r, v about the accreting sink);
        !!           the jsink of the sink (sub2_accjg, sub2_set_jsink). Reset in sub2_coarse.
        real(sub2_dp), dimension(1:3) :: acc_jg = 0.0D0

        !! AGN feedback (sub2_feedback; kept in the restart with the accretion state):
        !!   fb_ewait : thermal energy not released yet (blast below TAGN)
        !!   fb_esave : energy held back by the temperature cap T2maxAGN (as RAMSES Esave;
        !!              the accretion stops while it is > 0)
        !!   fb_ejet, fb_mjet : jet energy and black-hole mass gained since the last jet
        !!   fb_du(1:5,b) : mass, momentum (grid frame), energy added to the grid in this
        !!              fine step per RAMSES cell b (as acc_dmbin), handed to RAMSES
        !!   fb_mprev : acc_m at the last call (mass accreted in the sub-step), fb_x:
        !!              Eddington ratio of the fine step (mode), fb_e: energy released
        !!   fb_mdp   : accretion rate the time step limit assumed for the next fine step
        !!              (sub2_dtcap_update), fb_mbud: accreted mass whose energy may still
        !!              be released in this fine step (fb_mdp dt + fb_mdef at its start),
        !!              fb_mdef: accreted mass beyond it, whose energy waits for the next
        !!              fine step (restart), so that the step limit holds when the
        !!              accretion jumps (sub2_nsub_cap > 0)
        real(sub2_dp) :: fb_ewait = 0.0D0, fb_esave = 0.0D0, fb_ejet = 0.0D0, fb_mjet = 0.0D0
        real(sub2_dp), dimension(1:5,1:sub2_nbin) :: fb_du = 0.0D0
        real(sub2_dp) :: fb_mprev = 0.0D0, fb_x = 0.0D0, fb_e = 0.0D0
        real(sub2_dp) :: fb_mdp = 0.0D0, fb_mbud = huge(1.0D0), fb_mdef = 0.0D0
        !!   cool_z  : metallicity of the grid gas (solar units) for the cooling: mass-weighted
        !!             mean of the RAMSES cells overlapping the box, every fine step
        !!   cool_e  : internal energy removed by the cooling since the start (code units)
        real(sub2_dp) :: cool_z = 0.0D0, cool_e = 0.0D0
    end type sub2_gridtype

    !!----- Exact self potential at the ghosts (sub2_pg_selfexact): FFT of the cube
    !!       kernel for the period sub2_fftm (allocated at the first use)
    integer :: sub2_fftm = 0
    real(sub2_dp), dimension(:,:,:), allocatable :: sub2_fftk
    complex(sub2_dp), dimension(:,:,:), allocatable :: sub2_fftw   !! work array (period sub2_fftm)

    type(sub2_gridtype), dimension(:), allocatable :: sub2_array

    !!----- Grid info
    type sub2_infotype
        real(sub2_dp) :: boxlen                 !! box length of the grid B (code unit; sub2_box_size)
        real(sub2_dp) :: lcell                  !! RAMSES cell size L of the SUB2 level sub2_lev (code unit)
        integer :: ntot                         !! total number of cells in the grid
        real(sub2_dp) :: dx                     !! cell size of the grid (code unit)

        integer :: indend                       !! number of grids (sub2_array entries) of this rank
    end type sub2_infotype

    type(sub2_infotype) :: sub2_info

    !!----- Ramses parameter
    type sub2_ramsestype
        integer :: lmax
        integer :: levelmin                     !! RAMSES levelmin
        logical :: sink_refine                  !! RAMSES sink_refine (sink clouds refined to lmax)
        logical :: mrefine_on                   !! RAMSES m_refine > -1 on levelmin..lmax-1 (sink_refine acts through it)
        logical :: bondi, no_accretion, maximum_accretion, force_accretion   !! RAMSES accretion switches
        integer :: nlevelsheld                  !! RAMSES nlevelsheld (finest level held at lmax-nlevelsheld)
        real(sub2_dp) :: boxlen
        real(sub2_dp) :: scale                  !! coarse cell size = boxlen/nx_loc (code unit)
        real(sub2_dp) :: aexp
        logical :: cosmo = .false.              !! RAMSES cosmo: aexp grows, B keeps its physical length
        real(sub2_dp) :: factG                  !! gravitational constant (code unit), as RAMSES factG
        real(sub2_dp) :: rho_tot                !! RAMSES rho_tot: mean density subtracted in Poisson
        real(sub2_dp) :: gamma                  !! RAMSES gamma (adiabatic index)
        real(sub2_dp) :: smallr                 !! RAMSES smallr (density floor)
        real(sub2_dp) :: smallc                 !! RAMSES smallc (sound speed floor)
        real(sub2_dp) :: smallp                 !! pressure floor per density, smallc^2/gamma (p >= rho smallp)
        real(sub2_dp) :: efloor                 !! internal energy floor per density, smallp/(gamma-1)
        logical :: sink
        integer :: myid
        character(len=80) :: namelist_file
        integer :: nsinkmax
        integer :: nsink
        integer :: nrestart
        integer :: ncpu
        integer :: iogroupsizerep               !! RAMSES IOGROUPSIZEREP (group_ folders of the outputs)
        integer :: ir_cloud                     !! RAMSES ir_cloud: sink cloud radius in units of dx_min
        real(sub2_dp) :: rmerge = 1.0D0         !! RAMSES rmerge: merger distance in units of dx_min
        logical :: vrel_merge = .true.          !! RAMSES vrel_merge: mergers need a bound pair
        logical :: drag_part = .false.          !! RAMSES drag_part (not used with sub2_on: sub2_df)
        logical :: random_jet = .false.         !! RAMSES random_jet: random jsink; not with sub2_smbh
        logical :: rt_agn = .false.             !! RAMSES rt_AGN (RT builds): AGN photons from the sinks;
                                                !! not with sub2_smbh (no SUB2 AGN radiation yet)
        logical :: point_mass_sink = .false.    !! RAMSES point_mass_sink (&SMBH_PARAMS): the central cloud
                                                !! particle deposits the whole sink mass (CIC at the sink),
                                                !! the others none (pm/rho_fine.f90)
        !! AGN feedback (RAMSES AGN_feedback parameters, sub2_feedback)
        logical :: sink_agn, mad_jet
        real(sub2_dp) :: eagn_t, eagn_k, x_floor, tagn, t2max, f_ek, mload, jetfrac
        real(sub2_dp) :: scale_t2               !! (gamma-1) e scale_t2 = T/mu [K]
        real(sub2_dp) :: clight                 !! speed of light (code unit)
        real(sub2_dp) :: eddpref                !! Mdot_Edd = eddpref M / eps_r (code unit; RAMSES prefact)
        !! Radiative cooling (RAMSES cooling: the grids cool with the RAMSES routine,
        !! sub2_cool / sub2_cool_cells; standard path only, see sub2_init_inherit)
        logical :: cooling
        integer :: nvector                      !! RAMSES nvector (length of the cell vectors)
        !! External analytic potential (RAMSES gravity_type < 0: self-gravity plus the
        !! analytic potential of type -gravity_type, gravity_params; sub2_extpot):
        !! ext_type = 0 none, 3 Hernquist; ext_par = gravity_params
        integer :: ext_type = 0
        !! RAMSES clock (sub2_updatetime): time (code unit) and coarse step counter
        real(sub2_dp) :: t = 0.0D0
        integer :: nstep_coarse = 0
        real(sub2_dp), dimension(1:10) :: ext_par = 0.0D0
    end type sub2_ramsestype

    type(sub2_ramsestype) :: sub2_ramparam

    !!----- AGN feedback parameters the grids use (sub2_agn_* of the namelist, or the
    !!      RAMSES value when left at the default; set in sub2_init_readparam, t2max with aexp
    !!      in sub2_updateunits)
    type sub2_agntype
        real(sub2_dp) :: x_floor = 0.0D0, eagn_t = 0.0D0, eagn_k = 0.0D0, tagn = 0.0D0
        real(sub2_dp) :: t2max_k = 0.0D0                !! temperature cap [K] (without aexp)
        real(sub2_dp) :: t2max = 0.0D0                  !! t2max_k aexp
        real(sub2_dp) :: f_ek = 0.0D0, mload = 0.0D0, jetfrac = 0.0D0
        real(sub2_dp) :: eps = -1.0D0                   !! radiative efficiency; <= 0: RAMSES (eps_sink or 0.1)
        logical :: mad_jet = .false.
        integer :: jaxis = 0                            !! 0 as RAMSES, 1 bhspin, 2 jsink, 3 jvec
        integer :: msrc = 0                             !! jet mass loading: 0 r_fb sphere, 1 near the jet
        real(sub2_dp), dimension(1:3) :: jvec = (/0.0D0, 0.0D0, 1.0D0/)
    end type sub2_agntype
    type(sub2_agntype) :: sub2_agn

    !!----- Sink mergers (sub2_merge, sub2_merge.f90)
    !!   sub2_mrgid(i), sub2_mrgroot(i), i <= sub2_nmrg: sink sub2_mrgid(i) was absorbed
    !!   in this coarse step by sink sub2_mrgroot(i) (the main sink of its group);
    !!   RAMSES merge_sink merges them at the next coarse step, sub2_coarse clears the list
    integer, parameter :: sub2_mrg_ramses = 0, sub2_mrg_inherit = 1, sub2_mrg_nbody = 2
    integer :: sub2_mrg_mode = sub2_mrg_inherit
    integer :: sub2_nmrg = 0
    integer, dimension(:), allocatable :: sub2_mrgid, sub2_mrgroot

    !!----- nbody satellites (sub2_merge = 'nbody', sub2_merge.f90): companion sinks
    !!   without a grid whose orbit around their host (main sink with a grid) SUB2
    !!   integrates. Replicated on every rank (same decisions everywhere), except
    !!   sub2_satdp / sub2_satinp (owner rank of the host grid, set by sub2_poisson).
    !!   s <= sub2_nsat:
    !!     sub2_satid(s), sub2_sathost(s) : sink id of the satellite and of its host
    !!     sub2_satx(:,s), sub2_satv(:,s) : position, velocity (SUB2 orbit, at the last
    !!                                      sub2_fine_update)
    !!     sub2_satfb(:,s)  : stored AGN energy of its former grid (fb_ewait, fb_esave,
    !!                        fb_ejet, fb_mjet, fb_mdef), released by the host at absorption
    !!     sub2_satin(s)    : inside the host grid box (point mass of the grid gravity)
    !!     sub2_satdp(:,s), sub2_satinp(s) : offset from the host and inside flag used by
    !!                        the last Poisson solve of the host grid
    integer :: sub2_nsat = 0
    integer, dimension(:), allocatable :: sub2_satid, sub2_sathost
    real(sub2_dp), dimension(:,:), allocatable :: sub2_satx, sub2_satv, sub2_satfb, sub2_satdp
    logical, dimension(:), allocatable :: sub2_satin, sub2_satinp
    real(sub2_dp) :: sub2_nbody_qmax = 0.1D0, sub2_nbody_rbin = 2.0D0, sub2_nbody_eps = 1.0D0
    !!   Accretion and AGN feedback of a satellite inside its host grid (stage 3): the
    !!   models of the host run with the grid fields below swapped for the satellite's
    !!   (sub2_pt_begin / sub2_pt_end, sub2_fine_compute.f90) and the cell lists built
    !!   around it. sub2_satst(s): its state, meaningful on the owner rank of the host
    !!   grid (fields as the grid type; sink_ind: its index in sub2_sinkarray; macc0:
    !!   acc_m at the start of the fine step). The fields of sub2_ptstate are those of
    !!   the grid type that the accretion and feedback routines use.
    type sub2_ptstate
        integer :: sink_ind = 0
        real(sub2_dp) :: sink_mass = 0.0D0
        real(sub2_dp) :: acc_m = 0.0D0, acc_mdot = 0.0D0, acc_rho = 0.0D0, acc_c2 = 0.0D0, acc_v2 = 0.0D0
        real(sub2_dp) :: acc_r2k = 0.0D0
        real(sub2_dp) :: acc_dmstep = 0.0D0, acc_mdotstep = 0.0D0
        real(sub2_dp), dimension(1:sub2_nbin) :: acc_dmbin = 0.0D0
        real(sub2_dp), dimension(1:3,1:sub2_nbin) :: acc_dpbin = 0.0D0
        real(sub2_dp) :: acc_mdotmax = -1.0D0
        real(sub2_dp), dimension(1:3) :: acc_p = 0.0D0
        !!   acc_jg: angular momentum the accreted gas took from the grid since the start of
        !!           the coarse step, sum dm r x (v - v_sink) (r, v about the accreting sink);
        !!           the jsink of the sink (sub2_accjg, sub2_set_jsink). Reset in sub2_coarse.
        real(sub2_dp), dimension(1:3) :: acc_jg = 0.0D0
        real(sub2_dp) :: fb_ewait = 0.0D0, fb_esave = 0.0D0, fb_ejet = 0.0D0, fb_mjet = 0.0D0
        real(sub2_dp), dimension(1:5,1:sub2_nbin) :: fb_du = 0.0D0
        real(sub2_dp) :: fb_mprev = 0.0D0, fb_x = 0.0D0, fb_e = 0.0D0
        real(sub2_dp) :: fb_mdp = 0.0D0, fb_mbud = huge(1.0D0), fb_mdef = 0.0D0
        real(sub2_dp) :: macc0 = 0.0D0
    end type sub2_ptstate
    type(sub2_ptstate), dimension(:), allocatable :: sub2_satst
    !!----- Dynamical friction (sub2_df, sub2_df.f90)
    !!   sub2_df_mode: 0 none, 1 chandra, 2 petts; sub2_df_ana / sub2_df_par: backgrounds
    !!   sub2_dfnb: profile bins; sub2_dfr(0:nb): bin edges (code unit); sub2_dfp(0:nb,1:6,i):
    !!   cumulative within edge j around sink index i (number, mass, mass*v(3), mass*v^2),
    !!   sub2_dfpid(i): sink id it belongs to (0: none); sub2_dfdv(:,i): velocity change of
    !!   host i from the friction of the last fine step, applied by sub2_sink_update
    integer :: sub2_df_mode = 0
    logical :: sub2_df_ana = .false., sub2_df_par = .false.
    integer, parameter :: sub2_dfnb = 24
    real(sub2_dp), dimension(0:sub2_dfnb) :: sub2_dfr = 0.0D0
    real(sub2_dp), dimension(:,:,:), allocatable :: sub2_dfp
    integer, dimension(:), allocatable :: sub2_dfpid
    real(sub2_dp), dimension(:,:), allocatable :: sub2_dfdv
    !!   sub2_pt_on: the swap is active; sub2_pt_off: offset of the accretion point from the
    !!   grid centre; sub2_pt_vel: its velocity in the grid frame (0 for the host)
    logical :: sub2_pt_on = .false.
    real(sub2_dp), dimension(1:3) :: sub2_pt_off = 0.0D0, sub2_pt_vel = 0.0D0
    !!   cell lists of the host while swapped out (and of the satellite before the swap)
    integer :: sub2_pt_nacc = 0, sub2_pt_nfb = 0
    integer, dimension(:), allocatable :: sub2_pt_acckey, sub2_pt_fbkey
    real(sub2_dp), dimension(:), allocatable :: sub2_pt_accr2
    real(sub2_dp), dimension(:,:), allocatable :: sub2_pt_accoff, sub2_pt_fboff

    !!----- Sink arrays
    integer, parameter :: sub2_ncellvar = 5      !! host cell variables (RAMSES 3D: rho, rho*vx, rho*vy, rho*vz, E)

    type sub2_sinktype
        integer :: sink_id
        real(sub2_dp) :: sink_mass
        real(sub2_dp), dimension(1:3) :: sink_pos             !! sink position (code unit)
        real(sub2_dp), dimension(1:3) :: sink_vel             !! sink velocity (code unit), frame of the sub2 grid
        real(sub2_dp) :: mdot_max                             !! accretion limit from RAMSES (< 0: none), see acc_mdotmax
        real(sub2_dp) :: mdot_edd                             !! Eddington rate (RAMSES dMEdoverdt, 0: unknown)
        real(sub2_dp) :: mdot_bh                              !! rate of the last sub2_grow (RAMSES dMBHoverdt; MAD floor)
        real(sub2_dp) :: eps_r                                !! radiative efficiency (eps_sink with spin_bh, else 0.1)
        real(sub2_dp) :: spinmag                              !! spin parameter (mad_jet)
        real(sub2_dp), dimension(1:3) :: jaxis                !! jet axis: bhspin (spin_bh) or jsink

        !! Host cell of the sink (filled by sub2_get_hostcell, for new sinks only)
        real(sub2_dp), dimension(1:sub2_ncellvar) :: cell_u   !! conservative variables per volume (code unit)
    end type sub2_sinktype

    type(sub2_sinktype), dimension(:), allocatable :: sub2_sinkarray

    !!----- Live boundary condition (sub2_debug_bc = 'livebc1', 'livebc2', 'livebc3', 'splitbc2', 'splitbc3',
    !!                                         'sinkbc2', 'sinkbc3')
    !!   RAMSES leaf cells overlapping the sub2 grid + ghost layer of each sink,
    !!   extracted on the domain owner and sent to the sub2_array owner
    !!   (sub2_get_bccells, every fine step). Records grouped by local grid:
    !!     sub2_bc(:, sub2_bc_off(i)+1 : sub2_bc_off(i+1))  ->  sub2_array(i)
    integer, parameter :: sub2_bc_x    = 1    !! 1:3   cell centre - sink position (code unit, periodic image)
    integer, parameter :: sub2_bc_dx   = 4    !!       cell size (code unit)
    integer, parameter :: sub2_bc_lev  = 5    !!       cell level (stored as real)
    integer, parameter :: sub2_bc_u    = 6    !! 6:10  uold: rho, rho*vx, rho*vy, rho*vz, E (lab frame)
    integer, parameter :: sub2_bc_f    = 11   !! 11:13 gravitational acceleration f
    integer, parameter :: sub2_bc_phi  = 14   !!       potential phi
    integer, parameter :: sub2_bc_sink = 15   !!       sink index (sub2_sinkarray), stored as real
    integer, parameter :: sub2_bc_z    = 16   !!       metallicity (solar units; RAMSES z_ave without metal)
    integer, parameter :: sub2_bc_nvar = 16
    integer :: sub2_nbc = 0                                   !! number of received records
    real(sub2_dp), dimension(:,:), allocatable :: sub2_bc     !! (1:sub2_bc_nvar, 1:capacity)
    integer, dimension(:), allocatable :: sub2_bc_off         !! (1:nsinkmax+1) offsets per local grid

    !!----- Ghost cells (set in sub2_init)
    integer :: sub2_nghost = 0                                !! number of ghost cells per grid
    integer, dimension(:), allocatable :: sub2_ghostkey       !! (1:sub2_nghost) key of each ghost cell
    integer, dimension(:), allocatable :: sub2_ghostsrc       !! (1:sub2_nghost) interior source key
                                                              !!   periodic: wrapped, isolated: nearest, livebc: unused

    !!----- Poisson solver levels (sub2_poisson_init, sub2_fine_potential.f90)
    !!   Level 0 = the sub2 grid (same key layout), level l has sub2_nn/2**l cells
    !!   per active dimension (multigrid; SOR and CG use level 0 only).
    !!   key = 1 + i + nx*((j-jlo) + ny*(k-klo)),  i = 0..n+1 (0, n+1: ghosts)
    type sub2_mgtype
        integer :: n                          !! interior cells per active dimension
        integer :: ntot                       !! cells incl. ghosts
        integer :: nx, ny                     !! index ranges in x, y incl. ghosts (1 if inactive)
        integer :: jlo, klo                   !! 0 if active, 1 if inactive
        integer :: jhi, khi                   !! last interior index in y, z (1 if inactive)
        integer :: sy, sz                     !! key strides in y, z (0 if inactive)
        integer :: nghost
        real(sub2_dp) :: dx
        integer, dimension(:), allocatable :: gkey     !! ghost keys
        integer, dimension(:), allocatable :: gwrap    !! periodic source (wrapped interior key)
        integer, dimension(:), allocatable :: gclamp   !! nearest interior key
        real(sub2_dp), dimension(:), allocatable :: u, f, r   !! solution, right-hand side, residual
    end type sub2_mgtype

    type(sub2_mgtype), dimension(:), allocatable :: sub2_mg   !! (0:sub2_mg_nlev-1)
    integer :: sub2_mg_nlev = 0
    real(sub2_dp), dimension(:,:), allocatable :: sub2_pwork  !! (1:ntot, 1:2) CG work arrays (p, A p)

    !! Shared scalars for OpenMP reductions inside the sub-cycle parallel region
    real(sub2_dp) :: sub2_red
    real(sub2_dp), dimension(1:45) :: sub2_redv

    !! Poisson iteration log (written by sub2_poisson on the master thread)
    !!   last solve : iterations (SOR sweeps / CG iterations / V-cycles)
    !!   counters   : solves, total and max iterations since the last reset
    !!                (reset per grid and fine step by sub2_fine_compute)
    integer       :: sub2_pois_niter = 0
    integer       :: sub2_pois_ncall = 0
    integer       :: sub2_nwarn_bc = 0            !! number of coarse-cell warnings of sub2_set_ghost_live
    !! Time of the density of the next Poisson solve since the start of the fine step
    !! (set by sub2_fine_compute), and the length of the previous fine step (sub2_fine)
    real(sub2_dp) :: sub2_tsub = 0.0D0
    !! Time of the start of the current sub-step since the start of the fine step
    !! (set by sub2_fine_compute; time of the live ghost state, sub2_boundary)
    real(sub2_dp) :: sub2_tbnd = 0.0D0
    real(sub2_dp) :: sub2_dtlast = 0.0D0
    !! Upper limit of the next RAMSES fine step (sub2_nsub_cap > 0; sub2_dtcap_update,
    !! the same on every rank; huge = none)
    real(sub2_dp) :: sub2_dtcap = huge(1.0D0)

    !!----- Hydro work space (sub2_godunov; one grid at a time, shared by the threads):
    !!       primitive variables, their predicted values at t + dt/2, slopes, face fluxes
    real(sub2_dp), dimension(:,:), allocatable :: sub2_hq, sub2_hqh, sub2_hf
    real(sub2_dp), dimension(:,:,:), allocatable :: sub2_hdq
    !!       pressure fix (sub2_pfix_eta > 0): internal energy flux and normal velocity
    !!       at the faces, non-conservative internal energy of the cells
    real(sub2_dp), dimension(:), allocatable :: sub2_hfe, sub2_hfu, sub2_hei
    !!       energy-conserving gravity (sub2_grav_econs): face mass flux per direction
    !!       (key = cell on the right of the face), phi before the Poisson solve of the
    !!       sub-step, kinetic energy given by the kicks of the sub-step
    real(sub2_dp), dimension(:,:), allocatable :: sub2_hfm
    real(sub2_dp), dimension(:), allocatable :: sub2_phiold, sub2_ekick
    !!       ghost index of a key (0 for interior cells)
    integer, dimension(:), allocatable :: sub2_ghostidx
    integer       :: sub2_pois_itot  = 0
    integer       :: sub2_pois_imax  = 0

    !!----- Run log (sub2_fine, sub2_coarse; written by sub2_log_write), per rank
    !!   times [s]  : boundary, poisson, kick, hydro (+ accretion, feedback), viscosity, courant (+ courant_ghost),
    !!                update (stage A of sub2_fine), total (sub2_fine)
    !!   counters   : fine steps, grids (summed over fine steps), sub-steps (sum, min,
    !!                max per grid and fine step), Poisson solves, iterations (sum, max)
    !!   sub2_lgstep  : current fine step (reset at the start of sub2_fine)
    !!   sub2_lgfine  : since the last fine log,  sub2_lgcoarse : since the last coarse log
    integer, parameter :: sub2_lg_bnd = 1, sub2_lg_pois = 2, sub2_lg_kick = 3, sub2_lg_hydro = 4, &
        & sub2_lg_cfl = 5, sub2_lg_upd = 6, sub2_lg_tot = 7, sub2_lg_nfine = 8, sub2_lg_ngrid = 9, &
        & sub2_lg_nsub = 10, sub2_lg_nsubmin = 11, sub2_lg_nsubmax = 12, sub2_lg_psolve = 13, &
        & sub2_lg_piter = 14, sub2_lg_pimax = 15, sub2_lg_visc = 16, sub2_nlg = 16
    real(sub2_dp), dimension(1:sub2_nlg) :: sub2_lgstep = 0.0D0, sub2_lgfine = 0.0D0, sub2_lgcoarse = 0.0D0
    integer :: sub2_nfine = 0                   !! fine steps since the start of the run

    !!----- Task controller: owner rank of each sink's sub2_array
    !!   Replicated on every rank and updated identically on every rank
    !!   (same sink list + same deterministic rule) -> no MPI communication.
    integer :: sub2_ntask                                 !! number of entries (nsink at the last coarse step)
    integer, dimension(:), allocatable :: sub2_task_id    !! (1:nsinkmax) sink id
    integer, dimension(:), allocatable :: sub2_task_rank  !! (1:nsinkmax) owner rank (1..ncpu)
    integer, dimension(:), allocatable :: sub2_task_load  !! (1:ncpu)     number of sub2_array owned by each rank
    !! Format number of the restart file sub2_task_<nchar>.out (task controller, pending
    !! transfers, nbody satellites in one file; sub2_restart_write)
    integer, parameter :: sub2_restart_fmt = 2

    !!----- Key parameter
    integer :: sub2_nhydro 

    !!----- Key mapper
    integer, dimension(:), allocatable :: sub2_key1tox
    integer, dimension(:), allocatable :: sub2_key1toy
    integer, dimension(:), allocatable :: sub2_key1toz

    integer, dimension(:,:,:), allocatable :: sub2_keynto1

    !!----- Distance mapper
    real(sub2_dp), dimension(:), allocatable :: sub2_dist2

    !!----- Lattice Green function of the RAMSES (2d+1)-point Laplacian (splitbc2/3, sinkbc2/3)
    !!   Unit spacing: sum_nb g(n+e) - 6 g(n) = delta(n),  g -> -1/(4 pi |n|).
    !!   sub2_lgf(i,j,k) = g(|n|) for 0 <= i,j,k <= sub2_lgf_n (symmetric), beyond:
    !!   -1/(4 pi |n|). Set by sub2_lgf_init (sub2_fine_potential.f90).
    integer :: sub2_lgf_n = 0
    real(sub2_dp), dimension(:,:,:), allocatable :: sub2_lgf

    !!----- Accretion region (sub2_init, sub2_accretion /= 'none'): interior keys within
    !!       sub2_acc_rcells cells of the grid centre and their squared distance
    integer, parameter :: sub2_acc_none = 0, sub2_acc_bondi = 1, sub2_acc_auto = 2, sub2_acc_kang25 = 3, &
        & sub2_acc_custom = 4
    integer :: sub2_acc_mode = sub2_acc_none
    !! custom accretion: zone (sub2_acc_radius), sample, rate and removal
    integer, parameter :: sub2_ar_fixed = 1, sub2_ar_bondi = 2
    integer, parameter :: sub2_as_kernel = 1, sub2_as_zone = 2, sub2_as_shell = 3
    integer, parameter :: sub2_at_bhl = 1, sub2_at_flux = 2, sub2_at_sonic = 3
    integer, parameter :: sub2_rm_kernel = 1, sub2_rm_uniform = 2, sub2_rm_mass = 3
    integer :: sub2_acc_rad = 0, sub2_acc_smp = 0, sub2_acc_rt = 0, sub2_acc_rmode = 0

    !!----- Viscosity (sub2_visc.f90): mode, work space (1:ntot) and the statistics of
    !!       the last call (viscous steps, capped cells, largest nu before the cap)
    integer, parameter :: sub2_visc_none = 0, sub2_visc_alpham = 1, sub2_visc_const = 2
    integer :: sub2_visc_mode = sub2_visc_none
    real(sub2_dp), dimension(:,:), allocatable :: sub2_vvel     !! (1:ntot, 1:3) velocity
    real(sub2_dp), dimension(:), allocatable :: sub2_vmu        !! (1:ntot) rho nu
    real(sub2_dp), dimension(:,:), allocatable :: sub2_vfl      !! (1:ntot, 1:4) face flux (momentum, energy)
    real(sub2_dp) :: sub2_visc_numax = 0.0D0
    integer :: sub2_visc_ncap = 0, sub2_visc_nstep = 0
    integer :: sub2_nacc = 0
    integer, dimension(:), allocatable :: sub2_acckey
    real(sub2_dp), dimension(:), allocatable :: sub2_accr2
    real(sub2_dp), dimension(:,:), allocatable :: sub2_accoff   !! (1:3, n) cell centre - grid centre
    !! accretion state per grid in the auxiliary restart file (sub2_acc_pack)
    integer, parameter :: sub2_naccv = 17 + 9*sub2_nbin
    !! state of an nbody satellite as a flat array (sub2_pt_pack)
    integer, parameter :: sub2_nptv = 25 + 9*sub2_nbin

    !!----- Accretion handed to RAMSES (sub2_acc_handover, every fine step and coarse step;
    !!       read by grow_bondi/accrete_bondi of pm/sink_particle.f90).
    !!       Entry i = sub2_sinkarray(i) at the hand-over, the same on every rank:
    !!   sub2_accid   : sink id
    !!   sub2_acchas  : the sink has a grid (RAMSES does not accrete for it itself)
    !!   sub2_accdm   : mass removed from the grid in the last fine step, not yet taken by RAMSES
    !!   sub2_accmdot : its mean rate of the last fine step
    !!   sub2_accdmb(b,i), sub2_accxb(1:3,b,i) : pending mass per RAMSES cell b (acc_dmbin)
    !!                  and a point inside that cell (code units), where RAMSES takes it
    integer :: sub2_accn = 0
    integer, dimension(:), allocatable :: sub2_accid
    logical, dimension(:), allocatable :: sub2_acchas
    real(sub2_dp), dimension(:), allocatable :: sub2_accdm, sub2_accmdot
    real(sub2_dp), dimension(:,:), allocatable :: sub2_accdmb
    real(sub2_dp), dimension(:,:,:), allocatable :: sub2_accxb
    !!   sub2_accdpb(1:3,b,i) : momentum of that mass (acc_dpbin, lab frame), given to the sink
    real(sub2_dp), dimension(:,:,:), allocatable :: sub2_accdpb
    !!   sub2_accjg(1:3,i) : angular momentum of the gas the sink accreted since the start
    !!                  of the coarse step (acc_jg; code units, as RAMSES jsink, which is that
    !!                  of the gas of the accretion cloud); 0: no accretion yet. It replaces
    !!                  jsink of the SMBH sinks of SUB2 (sub2_set_jsink): jet axis, spin
    !!                  alignment (growspin), outputs; RAMSES bondi_hoyle is not needed for them.
    real(sub2_dp), dimension(:,:), allocatable :: sub2_accjg
    !!   sub2_accfb(1:5,b,i) : AGN feedback of the fine step per RAMSES cell b (fb_du, lab
    !!                  frame: mass, momentum, energy), added to that cell by RAMSES
    real(sub2_dp), dimension(:,:,:), allocatable :: sub2_accfb
    !!   sub2_spinid(i), sub2_spindm(i) : black-hole mass gained through the grids since
    !!                  the last grow_bondi, by sink id (sub2_sink.f90 sub2_spin_mass: added to
    !!                  the mass growspin uses); sub2_nspin entries
    integer :: sub2_nspin = 0
    integer, dimension(:), allocatable :: sub2_spinid
    real(sub2_dp), dimension(:), allocatable :: sub2_spindm

    !!----- AGN feedback (sub2_feedback): on (RAMSES sink_AGN and sub2_accretion /= 'none'),
    !!       radius r_fb (code unit) and the interior cells within sqrt(2) r_fb of the
    !!       grid centre (the jet cylinder |z|, R <= r_fb fits in that sphere)
    logical :: sub2_fb_on = .false.
    !! Role of a RAMSES sink for SUB2 (sub2_sink_role): none (RAMSES does everything),
    !! SMBH sink of SUB2 (sub2_smbh), star-formation sink of SUB2 (sub2_star)
    integer, parameter :: sub2_role_none = 0, sub2_role_smbh = 1, sub2_role_star = 2
    real(sub2_dp) :: sub2_fbr = 0.0D0
    real(sub2_dp) :: sub2_jetr = 0.0D0      !! jet cylinder radius (code unit), <= sub2_fbr
    integer :: sub2_nfb = 0
    integer, dimension(:), allocatable :: sub2_fbkey
    real(sub2_dp), dimension(:,:), allocatable :: sub2_fboff

    !!----- Transport exchange (sub2_active; sub2_sync_collect, every fine step).
    !!       Active is the mode of RAMSES runs; passive (sub2_active = .false.) is for
    !!       dedicated tests only (standalone tests, comparison runs): see sub2_parameters.
    !!       Entry i = sub2_sinkarray(i), the same on every rank. The RAMSES cells of the
    !!       SUB2 level are labelled by their lattice index relative to sub2_syno(:,i), the
    !!       cell of the lower corner of the grid box: r = -1..nl per dimension. A pair p
    !!       is the face between the cell r (lower) and r + e_d (upper),
    !!       p = sub2_slot(r) + sub2_nslot (d-1) (sub2_npair):
    !!   sub2_synid, sub2_synhas : sink id, the sink has a grid
    !!   sub2_syno(:,i)   : lattice index of the cell of the box corner (x_s - B/2)
    !!   sub2_synfs(:,p,i): transport of the fine step through the part of face p
    !!                      crossed by SUB2 faces, in +d, lab frame, fixed face
    !!                      (rho, rho v, E; mass units)
    !!   sub2_syna(p,i)   : that part of the face, as a fraction of the face area
    !!   RAMSES work arrays (sub2_sink.f90 sub2_sync_flag, godfine1, sub2_sync_cells):
    !!   sub2_nrslot, sub2_rcell(s) : owned cells of the pairs, cell index
    !!   sub2_nrgrid, sub2_rgrid(:) : their grids, sorted
    !!   sub2_rflux(ivar,f,s)       : RAMSES flux x volume of face f (2 d - 1: lower,
    !!                                2 d: upper, in +d) of slot s in godunov_fine
    integer :: sub2_synn = 0
    integer, dimension(:), allocatable :: sub2_synid
    logical, dimension(:), allocatable :: sub2_synhas
    integer, dimension(:,:), allocatable :: sub2_syno
    real(sub2_dp), dimension(:,:,:), allocatable :: sub2_synfs
    real(sub2_dp), dimension(:,:), allocatable :: sub2_syna
    !!   sub2_synst(1:6,b,i): the grid gas in RAMSES cell b (sub2_bin, lattice r = 0..nl-1
    !!                      relative to sub2_syno) at the end of the fine step:
    !!                      mass, momentum, total energy (lab frame; mass units) and the
    !!                      covered fraction f_b of the cell (sub2_restrict)
    !!   sub2_rsdu(1:4)     : momentum and energy added by sub2_restrict on this rank since
    !!                      the start (mass units; diagnostic)
    real(sub2_dp), dimension(:,:,:), allocatable :: sub2_synst
    real(sub2_dp), dimension(1:4) :: sub2_rsdu = 0.0D0
    !!   Sources of RAMSES in the covered cells (sub2_restrict on): what RAMSES adds to
    !!   covered cell b outside the coupling (other sinks, stars, winds, ...) between the
    !!   restriction and the next sub2_fine, measured around the gravity kicks (sub2_sink.f90
    !!   sub2_src); the grid takes its share of it at the start of the next fine step
    !!   (sub2_src_apply; the weight of the restriction, sub2_restrict_wt), lab frame,
    !!   entries as sub2_synst:
    !!   sub2_srcmk(1:5,b,i) : cell state (per volume) at the last mark, on its owner
    !!   sub2_srcon          : the marks are set
    !!   sub2_srcdu(1:5,b,i) : sum of the changes (mass units), the same on every rank
    !!                         after the last sub2_src before sub2_fine; zeroed there
    !!   sub2_srcdu(6,b,i)   : mass of the cell after the changes (the last sub2_src,
    !!                         from its owner), for the mass share
    !!   sub2_srcsum(1:5)    : what the grids of this rank took since the start (diagnostic)
    real(sub2_dp), dimension(:,:,:), allocatable :: sub2_srcmk, sub2_srcdu
    logical :: sub2_srcon = .false.
    real(sub2_dp), dimension(1:5) :: sub2_srcsum = 0.0D0
    !!   Pending transfers (sub2_sync_cells): the part of a transfer D between the cells
    !!   l and l + e_d that the mass limit of the donor held back, applied with the
    !!   transfers of the next fine step (the same list on every rank; restart file
    !!   sub2_task_*.out):
    !!   sub2_npend          : number of pending transfers
    !!   sub2_pendi(1:4,n)   : lattice index of l on the SUB2 level (0 .. nx 2^sub2_lev - 1,
    !!                         periodic) and d
    !!   sub2_pendu(1:nvar,n): D (extensive, RAMSES variables, l -> l + e_d)
    integer :: sub2_npend = 0
    integer, dimension(:,:), allocatable :: sub2_pendi
    real(sub2_dp), dimension(:,:), allocatable :: sub2_pendu
    integer :: sub2_nrslot = 0, sub2_nrgrid = 0
    integer, dimension(:), allocatable :: sub2_rcell, sub2_rgrid
    real(sub2_dp), dimension(:,:,:), allocatable :: sub2_rflux

    !!----- Inverse distance from the grid centre (= host sink), all keys incl. ghosts
    !!   Potential of the host sink: phi_sink(key) = -G M_sink * sub2_rinv(key),
    !!   sub2_rinv = sub2_sinkrinv(r) (1/r, softened with sub2_sink_soft)
    !!   (sub2_poisson, d = 3). The centre is a cell corner for even sub2_nn; for odd
    !!   sub2_nn the centre cell uses r = dx/2.
    real(sub2_dp), dimension(:), allocatable :: sub2_rinv

    !!----- External analytic potential (sub2_ramparam%ext_type /= 0) at all keys of the
    !!   grid sub2_phix_id (sink id) with its sink at sub2_phix_x (sub2_poisson fills it
    !!   when they change: once per fine step and grid)
    real(sub2_dp), dimension(:), allocatable :: sub2_phix

    !!----- Mass other than the gas in the grid boxes (live modes with gravity; sub2_comm
    !!   sub2_get_pdens, every fine step): stars, dark matter, other sinks, in the RAMSES
    !!   cells b of the box of entry k (bins as sub2_synst), RAMSES Poisson source minus the gas minus the cloud of the host sink
    !!   (whose mass the grid has as phi_sink), per volume, >= 0, the same on every rank:
    !!   sub2_pden(b,k); sub2_pcld(b,k): the host cloud mass removed (diagnostic).
    !!   sub2_rhop(key): sub2_pden of the cell of every interior key of the grid
    !!   sub2_rhop_id at fine step sub2_rhop_n (sub2_poisson fills it once per fine step)
    real(sub2_dp), dimension(:,:), allocatable :: sub2_pden, sub2_pcld
    real(sub2_dp), dimension(:), allocatable :: sub2_rhop
    integer :: sub2_rhop_id = -huge(1), sub2_rhop_n = -1
    logical :: sub2_rhop_new = .false.
    integer :: sub2_phix_id = -huge(1)
    real(sub2_dp), dimension(1:3) :: sub2_phix_x = 0.0D0
    logical :: sub2_phix_new = .false.

    !!----- SUB2 level (sub2_level_update, sub2_coarse): the RAMSES level whose cells the
    !!       boxes exchange with, the deepest level that exists (nlevelmax once it is
    !!       refined to); its cell size is sub2_info%lcell. The SUB2 hooks of amr_step and
    !!       godfine1 run at this level. 0: not set yet.
    integer :: sub2_lev = 0
    !!       sub2_hlev: the level of the hooks, sub2_lev while sub2_box_minl L <= B < 2 L,
    !!       else -1: the grids wait (no fine step, no exchange). B < sub2_box_minl L: until
    !!       the deep levels exist (start of a run: the box is then much smaller than the
    !!       cells it lies in). B >= 2 L: only while no sink SUB2 takes exists, else the run
    !!       stops (sub2_level_update; cosmological runs at high redshift).
    integer :: sub2_hlev = -1
    real(sub2_dp), parameter :: sub2_box_minl = 0.5D0
    real(sub2_dp) :: sub2_box_aexp = 1.0D0          !! aexp of the last box size (sub2_box_remap)

contains

    !! bin of the box lattice cell r (0..nl-1 per dimension)
    pure integer function sub2_bin(r)
        integer, dimension(1:3), intent(in) :: r
        sub2_bin = 1 + r(1) + sub2_nl*(r(2) + sub2_nl*r(3))
    end function sub2_bin

    !! lattice index along d of bin b
    pure integer function sub2_binr(b, d)
        integer, intent(in) :: b, d
        sub2_binr = mod((b-1)/sub2_nl**(d-1), sub2_nl)
    end function sub2_binr

    !! slot of the lattice cell r of the box and its ring (-1..nl per dimension)
    pure integer function sub2_slot(r)
        integer, dimension(1:3), intent(in) :: r
        sub2_slot = 1 + (r(1)+1) + sub2_nlr*((r(2)+1) + sub2_nlr*(r(3)+1))
    end function sub2_slot

    !! lattice index of an offset x from the sink along one dimension, from the faces pf
    !! of sub2_box_lattice (the number of faces at or below x)
    pure integer function sub2_rof(x, pf)
        real(sub2_dp), intent(in) :: x
        real(sub2_dp), dimension(1:sub2_npl), intent(in) :: pf
        sub2_rof = count(x >= pf)
    end function sub2_rof

    !! Lattice of the box of a sink at xs (code units, positions from 0, icoarse_min = 0):
    !! o(d) the RAMSES cell (side L, SUB2 level) holding the box corner xs - B/2;
    !! pface(m,d) the offset from xs of the face between the lattice cells m-1 and m,

    !! split of the interior grid cell centred at x (offset from the box centre, width
    !! sub2_info%dx) between the box lattice cells along one axis (faces pf): lower cell
    !! r0 (0..nl-1) holds the fraction w0, cell r0+1 the rest (a grid cell is narrower
    !! than a RAMSES cell: at most one face crosses it)
    pure subroutine sub2_lsplit(x, pf, r0, w0)
        real(sub2_dp), intent(in) :: x
        real(sub2_dp), dimension(1:sub2_npl), intent(in) :: pf
        integer, intent(out) :: r0
        real(sub2_dp), intent(out) :: w0
        real(sub2_dp) :: xl, xr
        xl = x - 0.5D0*sub2_info%dx
        xr = x + 0.5D0*sub2_info%dx
        r0 = min(max(sub2_rof(xl, pf), 0), sub2_nl - 1)
        w0 = 1.0D0
        if(r0 < sub2_npl) then
            if(pf(r0+1) < xr) w0 = max(pf(r0+1) - xl, 0.0D0)/sub2_info%dx
        end if
        if(r0 == sub2_nl - 1) w0 = 1.0D0
    end subroutine sub2_lsplit

    !! huge when it is not inside the box (>= B/2).
    pure subroutine sub2_box_lattice(xs, o, pface)
        real(sub2_dp), dimension(1:3), intent(in) :: xs
        integer, dimension(1:3), intent(out) :: o
        real(sub2_dp), dimension(1:sub2_npl,1:3), intent(out) :: pface
        integer :: d, m
        real(sub2_dp) :: hl, l, f
        hl = 0.5D0*sub2_info%boxlen
        l  = sub2_info%lcell
        do d=1, 3
            o(d) = floor((xs(d) - hl)/l)
            do m=1, sub2_npl
                f = dble(o(d) + m)*l - xs(d)
                if(f >= hl) f = huge(1.0D0)
                pface(m,d) = f
            end do
        end do
    end subroutine sub2_box_lattice

end module sub2_commons