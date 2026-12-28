module sub2_parameters
    implicit none

    !! Debug output and consistency checks (every rank, every step)
    logical ::sub2_debug = .false.

    !! Configuration related
    logical ::sub2_on = .false.                  ! Flag for SUB2
    integer ::sub2_nn = 4                        ! # of cells in one direction
    integer ::sub2_ndim = 3                      ! # of dimensions

    !! Which RAMSES sinks SUB2 takes (sub2_sink_role, sub2_comm.f90)
    !!   sub2_smbh : SMBH sinks. SUB2 then does all their accretion and AGN feedback
    !!               (RAMSES none of it; with sub2_accretion = 'none' they do not
    !!               accrete at all), their dynamical friction (sub2_df) and their
    !!               mergers (sub2_merge); RAMSES still moves them.
    !!               .false.: RAMSES does the SMBH sinks as without SUB2 (no grid;
    !!               sub2_merge = 'ramses' and sub2_df = 'none' are set).
    !!   sub2_star : star-formation sinks. RAMSES-yOMP has no such sinks yet: no grid
    !!               comes from it (placeholder for the planned use).
    !!   At least one of them must be .true.
    logical ::sub2_smbh = .true.
    logical ::sub2_star = .false.

    !! Initial distribution of the host cell gas over the grid (sub2_set_ic)
    !!   0 : uniform (host cell values in every cell)
    !!   1 : centrally concentrated, mass weight w = (1 + r^2/rc^2)^(-alpha)
    !!       velocity and specific internal energy = host cell values
    integer ::sub2_ic_type = 0
    real(kind(1.0D0)) ::sub2_ic_rc = 0.1D0          ! core radius rc in units of the grid box length (type 1)
    real(kind(1.0D0)) ::sub2_ic_alpha = 2.0D0       ! slope alpha (type 1)

    !! Fill of a new grid (sub2_set_ic, sub2_set_ghost_live); needs live RAMSES cells
    !! (sub2_bc_islive), the host-cell fill above otherwise
    !!   'recon' : once the RAMSES cells overlapping the box are all at the SUB2 level
    !!             (first fine step, usually), every interior cell is filled again from
    !!             the RAMSES cell of the box lattice that holds its centre: linear in
    !!             (rho, v', P) with the limited slopes of sub2_slope_type > 0 (the limiter
    !!             of sub2_godunov), the mean velocity and pressure of the cell shifted so
    !!             that its averages of mass, momentum and energy are the cell values (the
    !!             kinetic energy of the velocity slopes comes from the internal energy);
    !!             rho, P >= 0.1 of the cell values (smaller velocity slopes where the
    !!             internal energy is short); the cell value with sub2_slope_type = 0 or
    !!             livebc1. Sink frame. sub2_ic_type still weights the density (velocity
    !!             and specific energy kept). Until then the host-cell fill above. Active mode:
    !!             sub2_ic_match takes the covered mass of every RAMSES cell from the same
    !!             linear density (also after a level change).
    !!   'host'  : the host-cell fill above only; sub2_ic_match takes the cell density
    !!             uniform
    character(len=8) ::sub2_ic_fill = 'recon'

    !! Boundary condition of the sub2 grid (debug switch)
    !!   'livebc1'  : from the surrounding RAMSES cells; ghost phi from the RAMSES
    !!                cell that contains it, phi_c - f_c.(x - x_c)
    !!                ('livebc' is accepted as livebc1)
    !!   'livebc2'  : as livebc1, ghost phi by triquadratic (3^3) Lagrange
    !!                interpolation of the finest-level RAMSES cells
    !!   'livebc3'  : as livebc1, ghost phi by tricubic (4^3) Lagrange interpolation
    !!                (livebc2/3: coarser RAMSES cells are split into virtual
    !!                 finest cells in sub2_get_bccells; hydro ghosts as livebc1)
    !!   'splitbc2' : split boundary (d = 3): ghost phi = E + phi_self, with
    !!                E = triquadratic interpolation of (RAMSES phi - S_R), fixed per
    !!                fine step; S_R = RAMSES's own representation of the grid mass
    !!                (sink cloud CIC + overlapping gas, lattice Green function);
    !!                phi_self = gas multipole + point-mass sink, at every solve
    !!   'splitbc3' : as splitbc2 with tricubic interpolation
    !!   'sinkbc2'  : as splitbc2 with the sink only split off: S_R = sink cloud,
    !!                phi_self = point-mass sink; the gas of the grid stays in E
    !!                (RAMSES representation, no gas multipole)
    !!   'sinkbc3'  : as sinkbc2 with tricubic interpolation
    !!   'massbc2'  : as splitbc2, the RAMSES cells overlapping the grid removed whole
    !!                from E (lattice Green function) and their part outside the box
    !!                put back as a uniform prism of mass rho_c L^3 - M_SUB2(box ^ c)
    !!                (analytic prism potential at the ghosts)
    !!   'massbc3'  : as massbc2 with tricubic interpolation  [default; d = 3 only,
    !!                set sub2_debug_bc explicitly for d < 3]
    !!   'isolated' : isolated grid
    !!   'periodic' : periodic grid
    character(len=16) ::sub2_debug_bc = 'massbc3'

    !! sub2_debug_bc as an integer code (set in sub2_init_readparam, used in the loops)
    integer, parameter ::sub2_bc_live1    = 0
    integer, parameter ::sub2_bc_isolated = 1
    integer, parameter ::sub2_bc_periodic = 2
    integer, parameter ::sub2_bc_live2    = 3
    integer, parameter ::sub2_bc_live3    = 4
    integer, parameter ::sub2_bc_split2   = 5
    integer, parameter ::sub2_bc_split3   = 6
    integer, parameter ::sub2_bc_sink2    = 7
    integer, parameter ::sub2_bc_sink3    = 8
    integer, parameter ::sub2_bc_mass2    = 9
    integer, parameter ::sub2_bc_mass3    = 10
    integer ::sub2_bc_mode = sub2_bc_mass3
    logical ::sub2_bc_islive = .true.                ! livebc1-3, splitbc2-3, sinkbc2-3, massbc2-3 (RAMSES cells)
    logical ::sub2_bc_issplit = .true.               ! splitbc2-3, sinkbc2-3, massbc2-3 (E = I[phi_R - S_R])
    logical ::sub2_bc_splitgas = .true.              ! splitbc2, 3, massbc2, 3: grid gas in S_R and phi_self
    logical ::sub2_bc_cellmass = .true.              ! massbc2, 3: whole overlapping cells in S_R + prism
    !! massbc2/3: layers of RAMSES finest cells around the overlapping ones that are
    !! also removed whole from E and put back as uniform prisms (0: overlapping cells
    !! only; 1, 2: cells within 1, 2 cell widths of the grid box). Their sub-L mass
    !! then no longer enters through the interpolation.  [default 2]
    integer ::sub2_bc_massnb = 2
    !! Highest order l of the multipole expansion of the grid mass at the ghosts
    !! (isolated; phi_self of splitbc/massbc): 2 (quadrupole) .. 4  [default 4]
    integer ::sub2_mp_lmax = 4
    !! splitbc/massbc: once per fine step, replace the multipole of the grid gas at the
    !! ghosts by its exact potential (FFT convolution with the cube kernel); during the
    !! sub-steps only the change of the multipole is added.  [default .true.]
    logical ::sub2_mp_exact = .true.
    !! Live modes: during the sub-steps of a fine step, extrapolate the ghost values
    !! linearly from the previous fine step, X(t^n + tau) = X^n + tau (X^n - X^(n-1))/dt^(n-1):
    !!   split modes: the external part E of the ghost potential
    !!   all live modes: the ghost hydro state (rho, lab-frame v, P; rho and P kept
    !!                   within [1/2, 2] of their value at t^n)   [default .true.]
    logical ::sub2_bc_tinterp = .true.
    !! Live lattice modes: hydrostatic atmosphere of the sink in the ghosts. RAMSES feels
    !! the sink through its cloud (uniform sphere of radius ir_cloud dx_min), so near the
    !! sink its gas misses the atmosphere of the point mass that SUB2 resolves. Each ghost
    !! (rho, P) is corrected for the missing potential dPhi = Phi_point - Phi_cloud
    !! (polytropic gamma, sound speed of the ghost): T = 1 - (gamma-1) dPhi/c^2,
    !! rho x T^(1/(gamma-1)), P x T^(gamma/(gamma-1)) (rho exp(-dPhi/c^2) for gamma -> 1),
    !! velocity kept; dPhi at max(r, r_s), r_s = (5-3 gamma)/4 GM/c^2 the Bondi sonic
    !! radius (inflow, not hydrostatic, inside). The ghost slopes get the gradient of
    !! the correction.  [default .false.]
    logical ::sub2_bc_atm = .false.
    !! Active mode, live lattice modes: ghost depletion. The ghosts hold the RAMSES cells
    !! next to the grid fixed for the whole fine step, so the grid could draw more gas
    !! from a cell than it holds (sub2_sync_cells then keeps the excess pending and the
    !! cell is emptied over the next fine steps). Per RAMSES cell b next to the box (the
    !! donor of the box faces whose ghost lies in b and the interior cell in another
    !! RAMSES cell), at every sub-step: m_in = mass that entered the grid through these
    !! faces since the start of the fine step (lab frame), M_b = its mass at the start;
    !! its ghosts get rho and P (and their slopes) x s = max(0, 1 - m_in/(f M_b)),
    !! v and T kept (s <= 1: no change for an outflow). f = sub2_bc_deplete; 0.5 = the
    !! mass limit of sub2_sync_cells (a donor gives at most half its mass per fine
    !! step). 0: off.  [default 0]
    !! Off by default (Galilean test, 2026-12-22): b ignores the RAMSES inflow that refills
    !! it during the fine step, so a steady flow across the RAMSES mesh loses ~(v dt/dx_R)/f
    !! of its ghost density (-21% inflow, -20% accretion at Mach 2), and only box faces lying
    !! on a RAMSES cell face count, so it switches with the position of the sink in its cell.
    !! The donor limit of sub2_sync_cells (pending transfers) keeps the cells positive.
    real(kind(1.0D0)) ::sub2_bc_deplete = 0.0D0

    !! Poisson solver (sub2_fine_potential.f90)
    !!   'sor' : red-black successive over-relaxation
    !!   'cg'  : conjugate gradient
    !!   'mg'  : geometric multigrid V-cycle (red-black Gauss-Seidel smoother)  [default]
    character(len=16) ::sub2_poisson_type = 'mg'
    real(kind(1.0D0)) ::sub2_poisson_tol = 1.0D-5   ! rms residual / rms right-hand side (1e-5: far below the
                                                     ! boundary and discretisation errors, test 4)
    integer ::sub2_poisson_maxiter = 2000            ! max SOR sweeps / CG iterations / MG V-cycles
    !! Poisson solve every sub2_poisson_every sub-steps (and in the last sub-step of a
    !! fine step); the other sub-steps keep the potential of the last solve (gas
    !! self-gravity; the host sink is in it as a point mass). kdk also solves once at
    !! the start of every fine step (new boundary). 1 = every sub-step.
    integer ::sub2_poisson_every = 1                 ! >= 1
    integer, parameter ::sub2_pois_sor = 0
    integer, parameter ::sub2_pois_cg  = 1
    integer, parameter ::sub2_pois_mg  = 2
    integer ::sub2_pois_mode = sub2_pois_mg          ! set from sub2_poisson_type in sub2_init_readparam

    !! Time integration of the sub-steps (sub2_fine_compute)
    !!   'euler' : forward Euler (first order):  boundary, Poisson, kick(dt), hydro(dt)
    !!   'kdk'   : kick-drift-kick (second order): kick(dt/2), boundary, hydro(dt), Poisson, kick(dt/2)  [default]
    character(len=16) ::sub2_time_integ = 'kdk'
    integer, parameter ::sub2_integ_euler = 0
    integer, parameter ::sub2_integ_kdk   = 1
    integer ::sub2_integ_mode = sub2_integ_kdk       ! set from sub2_time_integ in sub2_init_readparam

    !! Hydrodynamics (sub2_godunov.f90): unsplit MUSCL-Hancock
    !!   sub2_riemann    : 'hllc' [default] | 'hll' | 'llf'  (Riemann solver at the faces)
    !!   sub2_slope_type : 0 first order | 1 minmod [default] | 2 monotonized central
    character(len=16) ::sub2_riemann = 'hllc'
    integer, parameter ::sub2_riem_llf  = 0
    integer, parameter ::sub2_riem_hll  = 1
    integer, parameter ::sub2_riem_hllc = 2
    integer ::sub2_riem_mode = sub2_riem_hllc       ! set from sub2_riemann in sub2_init_readparam
    integer ::sub2_slope_type = 1

    !! CFL factor of the sub-steps (sub2_courant), independent of RAMSES courant_factor
    real(kind(1.0D0)) ::sub2_courant_factor = 0.5D0  ! 0 < sub2_courant_factor <= 1

    !! Run log of sub2_fine (rank 1): every sub2_log_fine fine steps, the summary of
    !! those steps (sub-cycles, Poisson iterations, time per routine); 0 = off.
    !! sub2_coarse always writes the summary of the fine steps of the last coarse step.
    integer ::sub2_log_fine = 0                      ! >= 0

    !! Snapshots of the grids (sub2_snapshot), independent of the RAMSES outputs: every
    !! sub2_foutput coarse steps (RAMSES nstep_coarse, at the start of the coarse step,
    !! after sub2_coarse has created / removed the grids) each rank writes
    !! sub2_snap/snap_<nstep_coarse>.out<rank>; 0 = off
    integer ::sub2_foutput = 0                       ! >= 0

    !! Sub-cycle guard: a grid that needs more than sub2_nsub_max sub-steps in one
    !! fine step stops the run (dt collapse)
    integer ::sub2_nsub_max = 100000                 ! >= 1

    !! Time step limit for RAMSES: the next fine step is at most the one that the grids
    !! cover in sub2_nsub_cap sub-steps, with the gas heated by the predicted AGN
    !! feedback (sub2_dtcap_update; applied after newdt_fine at nlevelmax). Without it
    !! the fine step in which the feedback starts keeps the length RAMSES chose for the
    !! cold gas (O(10^4) sub-steps). 0 = off.
    integer ::sub2_nsub_cap = 0                      ! >= 0

    !! Grid box: B = sub2_box_factor * dx_min of RAMSES (scale 0.5^(lmax-nlevelsheld)/aexp,
    !! a fixed physical length). Cosmological runs: 1 only. Without cosmology [0.5, 2);
    !! values other than 1 test boxes larger or smaller than the RAMSES cell L (checked).
    real(kind=8) ::sub2_box_factor = 1.0D0           ! 1 (cosmo), [0.5, 2) (non-cosmo)
    !! Cosmological runs: the grids are remapped to the new B (code unit, it shrinks as
    !! 1/aexp) once aexp has grown by this fraction since the last remap (sub2_box_remap).
    real(kind=8) ::sub2_box_remap_tol = 0.02D0       ! > 0

    !! Pressure fix (sub2_godunov, as RAMSES pressure_fix): the internal energy is also
    !! advanced non-conservatively (advection + P div v); in cells where the
    !! conservative one, E - rho v^2/2, is below sub2_pfix_eta * E it is replaced by
    !! that value (E is changed). 0 = off. Typical value 1e-3.
    real(kind(1.0D0)) ::sub2_pfix_eta = 0.0D0        ! 0 <= sub2_pfix_eta < 1

    !! Softening of the host sink (point mass at the grid centre, sub2_poisson):
    !! length h in SUB2 cells; cubic spline kernel (Monaghan 1992), exactly -G M/r for
    !! r >= h and -2.8 G M/h at r = 0. 0 = unsoftened point mass (r floored at dx/2).
    !! Test 7: gas within a few cells of an unsoftened sink is not held in equilibrium.
    real(kind(1.0D0)) ::sub2_sink_soft = 0.0D0       ! 0 <= sub2_sink_soft < sub2_nn/2

    !! Energy-conserving gravity source (kdk only; sub2_grav_ecorr): the kicks change the
    !! momentum as before, but the energy receives the work of the face mass fluxes of
    !! the hydro step in the time-centred potential, -sum_faces F_rho (phi_j - phi_i)/2,
    !! instead of the kinetic energy change of the kicks, so that K + U + W is conserved
    !! up to the Poisson tolerance and the boundary fluxes (test 6).
    logical ::sub2_grav_econs = .false.

    !! Self-gravity and sink gravity of the grid gas (Poisson solves and kicks).
    !! .false.: hydro only (e.g. a turbulent box without gravity).
    logical ::sub2_gravity = .true.

    !! Accretion onto the host sink (sub2_accrete, every sub-step; d = 3, gravity on)
    !!   'none'  : no accretion  [default]
    !!   'bondi' : Bondi-Hoyle rate of RAMSES grow_bondi with the gas of the SUB2 cells,
    !!             Mdot = alpha 4 pi rho (G M)^2/(c^2 + v^2)^(3/2), where rho is the
    !!             kernel-weighted density and v (relative to the sink) and c^2 the
    !!             kernel- and mass-weighted velocity and sound speed^2 of the cells
    !!             within sub2_acc_rcells of the sink; kernel exp(-r^2/r_k^2) with
    !!             r_k = G M/(c^2 + v^2) (of the previous sub-step) limited to
    !!             [dx/4, sub2_acc_rcells dx/2], as RAMSES with ir_cloud. Mdot dt is
    !!             removed from these cells with the kernel weight (velocity and specific
    !!             energy kept, at most a quarter of a cell's mass per sub-step) and
    !!             summed in acc_m and handed to the RAMSES sink (sub2_fine_active).
    !!   'auto'  : regime by q = r_B/dx (sub2_accrete_auto): q < 1.5 sub-grid Bondi rate
    !!             with the ambient state of the shell 2-4 dx (corrected to infinity),
    !!             taken from the cells within dx; q >= 1.5 flow-limited sink inside
    !!             r_acc = min(max(r_B/2, 2 dx), sub2_acc_rcells dx): infalling, bound gas
    !!             with low angular momentum, a fraction min(1/4, dt/t_ff) per sub-step.
    !!             Needs sub2_nn >= 8.
    !!   'kang25': Kang et al. (2025, A&A 693, A149; Sect. 2.2.2, App. A.1) on the SUB2 cells
    !!             (sub2_accrete_kang25), accretion zone r <= r_acc = sub2_acc_rcells dx (the
    !!             paper: 2 dx): flux scheme (net inflow through the zone boundary, Eq. 11)
    !!             if r_sonic = G M_sink/(2 c_s^2) > r_acc, else Bondi-Hoyle (Eq. 10, no
    !!             lambda) with the Krumholz kernel-weighted density and M_sink + M_gas(zone).
    !!   'custom': built from four choices (sub2_accrete_custom; all four must be given):
    !!             the zone (sub2_acc_radius), where the gas state is measured
    !!             (sub2_acc_sample), the rate (sub2_acc_rate) and the removal
    !!             (sub2_acc_removal). bondi = fixed + kernel + bhl + kernel;
    !!             kang25 = fixed + zone + sonic + mass with sub2_acc_mgas.
    !!   bondi, auto and kang25 are the legacy models: the four choices are ignored.
    character(len=16) ::sub2_accretion = 'none'
    !! custom, zone of the sink: the cells r <= r_acc
    !!   'fixed': r_acc = sub2_acc_rcells dx
    !!   'bondi': r_acc = min(max(r_B/2, 2 dx), sub2_acc_rcells dx), r_B = G M_sink/(c^2 + v^2)
    !!            from the state measured in the largest zone (as auto)
    character(len=16) ::sub2_acc_radius = ''
    !! custom, gas state rho, c^2, v (v relative to the sink) for the rate:
    !!   'kernel': rho, v, c^2 averaged with the kernel w = exp(-r^2/r_k^2) over the zone
    !!             (rho with w, v and c^2 with w rho), r_k = G M/(c^2 + v^2) of the
    !!             previous sub-step in [dx/4, r_acc/2] (as bondi, RAMSES grow_bondi)
    !!   'zone'  : v and c^2 mass weighted over the zone, rho with the kernel of
    !!             r_k = G M/(c^2 + v^2) of this sub-step in [dx/4, r_acc/2] (as kang25,
    !!             Krumholz et al. 2004)
    !!   'shell' : the shell 2 dx < r <= 4 dx (rho volume mean, v and c^2 mass weighted),
    !!             for r_B < 2 dx converted to the ambient state with the hydrostatic
    !!             Bondi profile (as auto); needs sub2_nn >= 8
    !!   M = M_sink, or M_sink + M_gas(zone) with sub2_acc_mgas
    character(len=16) ::sub2_acc_sample = ''
    !! custom, rate:
    !!   'bhl'  : Mdot = sub2_acc_alpha 4 pi lambda rho (G M)^2/(c^2 + v^2)^(3/2), lambda = 1,
    !!            or lambda(gamma) with sub2_acc_lambda; rho/alpha(r_acc/r_BH) with
    !!            sub2_acc_rhoinf
    !!   'flux' : the net mass inflow through the faces of the zone boundary (>= 0)
    !!   'sonic': flux if r_sonic = G M_sink/(2 c^2) > r_acc, else bhl (Kang et al. 2025)
    character(len=16) ::sub2_acc_rate = ''
    !! custom, removal of Mdot dt from the zone cells, at most a quarter of a cell per
    !! sub-step (velocity and specific energy kept):
    !!   'kernel' : dm_n = Mdot dt w_n/sum w (kernel of the sample; r_acc/2 for the flux
    !!              rate and the shell); a capped cell's excess is lost
    !!   'uniform': dm_n = Mdot dt/N_zone (the same amount per cell); excess lost
    !!   'mass'   : dm_n = f m_n, f = min(Mdot dt/M_zone, 1/4) (the same fraction)
    character(len=16) ::sub2_acc_removal = ''
    logical ::sub2_acc_lambda = .false.   ! custom bhl: times lambda(gamma) (e^1.5/4 isothermal, 1/4 for 5/3)
    logical ::sub2_acc_mgas   = .false.   ! custom: M = M_sink + M_gas(zone) in r_BH and bhl
    real(kind(1.0D0)) ::sub2_acc_rcells = 4.0D0     ! radius of the accretion region (SUB2 cells), 1 .. sub2_nn/2
                                                     ! (auto: largest r_acc, e.g. sub2_nn/4)
    real(kind(1.0D0)) ::sub2_acc_alpha  = 1.0D0     ! constant boost factor alpha (> 0)
    !! kang25 and custom bhl: .true. divides the kernel density by alpha(r_acc/r_BH),
    !! the isothermal Bondi density rho/rho_inf at r_acc (Krumholz et al. 2004; RAMSES
    !! compute_accretion_rate, bondi_alpha), to estimate rho_inf. .false.: as Kang et al.
    !! (2025), the kernel density itself.
    logical ::sub2_acc_rhoinf = .false.

    !! Active mode, transport exchange with RAMSES (sub2_sync_collect, sub2_sink.f90
    !! sub2_sync_flag/sub2_sync_cells; live modes, d = 3): every fine step the transport
    !! of RAMSES into the part of its cells covered by a grid (change across
    !! godunov_fine x covered fraction) is replaced by the transport of SUB2 through
    !! the grid boundary (bflux); the difference is added to the covered cells and
    !! taken from the RAMSES cells around them, so mass, momentum and energy are
    !! conserved and the grid mass in RAMSES follows SUB2. .false.: passive mode.
    !! [default .true.; passive with a boundary that is not live or sub2_ndim /= 3]
    !! Passive mode is for dedicated tests only: the standalone tests (periodic or
    !! isolated boundary, d < 3; sub2test) and comparison runs that switch the exchange
    !! off. In passive mode RAMSES and SUB2 evolve the gas of the box separately: RAMSES
    !! keeps its own fluxes and gravity in the covered cells, the grid mass drifts from
    !! the mass of those cells, the grid reaches RAMSES only through accretion
    !! (accrete_sub2) and feedback (feedback_sub2), which both modes apply, and star and
    !! sink formation are not blocked in the box (sub2_covered). Not for science runs.
    logical ::sub2_active = .true.

    !! Active mode, restriction (sub2_sink.f90 sub2_restrict, every fine step after the
    !! second gravity half kick): the covered part f_b of every RAMSES cell b takes the
    !! mean velocity and specific total energy of the grid gas in it (the mass of the
    !! cell is kept; it already follows SUB2 through the transport exchange), as
    !! upload_fine does for a refined cell. It replaces the energy and momentum RAMSES
    !! computes with its own gravity there by those of SUB2 (accretion, deep potential,
    !! feedback); the change is not conservative and is summed in sub2_rsdu.
    !! Used only with sub2_active.
    logical ::sub2_restrict = .true.
    !! Weight of the covered part of a cell in the restriction:
    !!   'mass'  : phi_b = min(M_S,b, M_b)/M_b, the mass of the grid gas in the cell; the
    !!             covered part gets the momentum and energy of the grid gas, the rest of the
    !!             cell keeps its own specific values (default)
    !!   'volume': f_b, the covered volume fraction (the cell is taken as uniform); the
    !!             covered part gets f_b M_b times the specific values of the grid gas,
    !!             which differs from the grid totals when f_b M_b /= M_S,b (cells the box
    !!             covers in part: infall piles mass in the covered part, a blow-out empties
    !!             it; test9: energy 0.86 and 1.17 times the grid, median per step)
    !! Equal for cells covered whole. The same weight sets the share of other-module
    !! sources the grid takes (sub2_src_apply) and the metallicity of the grid (cool_z);
    !! the donor state of the exchange (sub2_sync_cells) always uses f_b.
    character(len=8) ::sub2_restrict_wt = 'mass'

    !! AGN feedback of the host sink inside the grid (sub2_feedback, every sub-step after
    !! the accretion; on when RAMSES sink_AGN = .true. and sub2_accretion /= 'none').
    !! The energy is computed by SUB2 from the mass it accretes, with the model and the
    !! parameters of RAMSES AGN_feedback (eAGN_T, eAGN_K, X_floor, TAGN, T2maxAGN, f_ekAGN,
    !! mloadAGN, jetfrac, spin_bh, mad_jet); RAMSES skips these sinks in AGN_feedback.
    !!   thermal (Mdot/Mdot_Edd >= X_floor): energy per mass in the sphere r <= r_fb
    !!   jet (< X_floor): bipolar jet along the spin (or gas angular momentum) in the
    !!     cylinder |z| <= r_fb, R <= r_jet, Gaussian in R of width r_jet, mass loaded from r <= r_fb
    !! r_fb = sub2_fb_rcells dx; 0: max(sub2_nn/8, sub2_acc_rcells + 2). At most sub2_nn/(2 sqrt 2) (the cylinder
    !! stays inside the box).
    real(kind(1.0D0)) ::sub2_fb_rcells = 0.0D0
    !! r_jet = sub2_jet_rcells dx: radius of the jet cylinder; 0: r_fb (a cylinder as wide as it is high,
    !! which spreads the jet heat almost isotropically). In [1, sub2_fb_rcells].
    real(kind(1.0D0)) ::sub2_jet_rcells = 0.0D0
    !! AGN feedback parameters of SUB2 (sub2_feedback, accrete_sub2). Each one left at its
    !! default (< 0, or 'inherit') takes the RAMSES value of &SMBH_PARAMS/&AMR_PARAMS, so a
    !! namelist without them behaves as before; set one to give the grids their own value.
    !!   sub2_agn_xfloor  : X_floor   (Eddington ratio between thermal and jet mode)
    !!   sub2_agn_eff_t   : eAGN_T    (thermal efficiency)
    !!   sub2_agn_eff_k   : eAGN_K    (jet efficiency)
    !!   sub2_agn_tagn    : TAGN [K]  (thermal energy waits until it heats r <= r_fb by TAGN)
    !!   sub2_agn_t2max   : T2maxAGN [K] (temperature cap of a heated cell; times aexp)
    !!   sub2_agn_fek     : f_ekAGN   (kinetic fraction of the jet energy), in [0, 1]
    !!   sub2_agn_mload   : mloadAGN  (jet mass loading)
    !!   sub2_agn_jetfrac : jetfrac   (jet fires when the stored jet mass / M_BH >= jetfrac)
    !!   sub2_agn_eps     : radiative efficiency, in (0, 1); < 0: RAMSES (eps_sink with
    !!                      spin_bh, else 0.1). When set, Mdot_Edd of the grids is
    !!                      4 pi G m_p M / (sigma_T c eps) with this eps.
    !!   sub2_agn_mad     : 'inherit' (mad_jet), 'on', 'off': jet efficiency eps X/X_floor
    !!                      below X_floor
    !!   sub2_agn_jaxis   : jet axis. 'inherit' (bhspin with spin_bh, else the accreted
    !!                      angular momentum jsink, as AGN_blast), 'spin' (bhspin), 'gas'
    !!                      (jsink), 'fixed' (sub2_agn_jvec)
    !!   sub2_agn_jvec    : axis for sub2_agn_jaxis = 'fixed' (normalised, non-zero)
    !!   sub2_agn_msrc    : where the jet mass loading is taken from, within r <= r_fb:
    !!                      'sphere' uniformly (fraction m_l/M(r_fb) of every cell; default),
    !!                      'jet' mostly near the jet (entrainment): cell weight g = 1 for
    !!                      R <= r_jet, exp(-(R - r_jet)^2/(2 r_jet^2)) beyond (R: distance
    !!                      from the axis); cell n gives m_l g_n/sum(m g), at most 0.25 g_n of
    !!                      its mass. The SUB2 RAMSES AGN_blast takes it from the sink cell.
    real(kind(1.0D0)) ::sub2_agn_xfloor = -1.0D0, sub2_agn_eff_t = -1.0D0, sub2_agn_eff_k = -1.0D0
    real(kind(1.0D0)) ::sub2_agn_tagn = -1.0D0, sub2_agn_t2max = -1.0D0, sub2_agn_fek = -1.0D0
    real(kind(1.0D0)) ::sub2_agn_mload = -1.0D0, sub2_agn_jetfrac = -1.0D0, sub2_agn_eps = -1.0D0
    character(len=16) ::sub2_agn_mad = 'inherit', sub2_agn_jaxis = 'inherit', sub2_agn_msrc = 'sphere'
    real(kind(1.0D0)), dimension(1:3) ::sub2_agn_jvec = (/0.0D0, 0.0D0, 1.0D0/)

    !! Viscosity (sub2_viscosity, sub2_visc.f90; every sub-step after the hydro step): the
    !! Navier-Stokes shear stress tau = rho nu (grad v + grad v^T - 2/3 div v I), a
    !! stand-in for the angular momentum transport of a disc that the grid does not
    !! resolve (MRI turbulence, gravitational torques).
    !!   'none'  : off
    !!   'alpha' : nu = sub2_visc_alpha c_s H, H = min(c_s/Omega, r) (Shakura & Sunyaev),
    !!             Omega^2 = max(-g.r_hat, 0)/r from the grid potential (needs sub2_gravity)
    !!   'const' : nu = sub2_visc_nu (code units; tests)
    !! sub2_visc_vsup > 0: only in cells with |v_t|/v_circ > sub2_visc_vsup (rotationally
    !! supported gas; v_t the velocity perpendicular to r, v_circ = sqrt(r |g.r_hat|));
    !! with 'alpha' also not where c_s >= v_circ (pressure supported).
    !! Explicit, sub-cycled inside each hydro sub-step: n = ceil(dt/dt_visc) steps,
    !! dt_visc = 0.15 dx^2/(d nu_max); at most sub2_visc_nmax, beyond which nu is capped
    !! at the stable value (counted in the fine log). No viscous flux through the grid
    !! boundary (except 'periodic'), so the grid conserves mass, momentum and energy and
    !! the exchange with RAMSES is unchanged.
    character(len=8) ::sub2_visc = 'none'
    real(kind(1.0D0)) ::sub2_visc_alpha = 0.1D0     ! alpha (> 0)
    real(kind(1.0D0)) ::sub2_visc_nu    = 0.0D0     ! const: kinematic viscosity (>= 0)
    real(kind(1.0D0)) ::sub2_visc_vsup  = 0.0D0     ! 0: everywhere
    integer ::sub2_visc_nmax = 10                   ! viscous steps per hydro sub-step (>= 1)

    !! Sink mergers (sub2_merge.f90). With sub2_on, RAMSES merge_sink only carries out the
    !! mergers SUB2 has decided (its own criterion is off):
    !!   'inherit': checked at every fine step (sinks move at every fine step). A pair
    !!              merges when the boxes of their grids would overlap (max_d |x_d| <
    !!              box length: forced, also an unbound pair; overlapping grids would hold
    !!              the same gas twice) or when it is within rmerge dx_min and bound
    !!              (vrel_merge: 1/2 mu v_rel^2 < G m1 m2/r). The lighter sink (companion)
    !!              is absorbed at once: its grid is removed (its gas is in the RAMSES
    !!              cells since the last restriction), its stored AGN energy (fb_ewait,
    !!              fb_esave, fb_ejet, fb_mjet, fb_mdef) goes to the grid of the heavier
    !!              sink (main), and RAMSES skips its accretion and AGN feedback. At the
    !!              next coarse step merge_sink adds its mass, momentum, spin, dMsmbh and
    !!              Esave to the main sink, which keeps its position (the main grid does
    !!              not jump to the centre of mass; momentum is kept).
    !!   'nbody'  : as 'inherit', but a companion with q = m_c/m_main <= sub2_merge_qmax is
    !!              handed to SUB2 instead (satellite), when the two grids overlap (a bound
    !!              pair whose grids do not overlap keeps both grids): its grid is removed (stored AGN
    !!              energy kept with it), it stays a RAMSES sink and SUB2 integrates its
    !!              orbit at every fine step (position and velocity written back to
    !!              RAMSES, whose cloud is re-created there at every coarse step):
    !!                outside the host grid box: the RAMSES force field f at its position
    !!                  (CIC, without the external part, which is added at x) minus the
    !!                  RAMSES force of the host on it (CIC point on the lattice Green
    !!                  function, 4th-order gradient, cloud mean) plus the Newtonian force
    !!                  of the host, plus the gas friction (sub2_df_gas);
    !!                inside: -grad phi of the host grid (gas, boundary, external) plus the
    !!                  host as a Plummer point (softening sub2_merge_eps cells); the grid
    !!                  gas feels the satellite as a Plummer point (its RAMSES cloud is
    !!                  removed from the grid source and, split/mass/sink bc, from E).
    !!              Dynamical friction from sub2_df (inside and outside). Satellite state
    !!              on every rank at each coarse step and in the restart (sub2_task_*.out).
    !!              Satellites of one host attract each other (softened points). Inside
    !!              the host box a satellite accretes and feeds back with the models of
    !!              the host (sub2_accretion, AGN feedback), outside it does neither (RAMSES
    !!              skips it; its stored energy waits, and what is left at absorption goes
    !!              to the host). Within sub2_merge_rbin
    !!              SUB2 cells of the host, or of a heavier satellite of the same host, it
    !!              is absorbed as 'inherit'. A sink with satellites can be handed off:
    !!              its satellites then orbit the new host (flat hierarchy).
    !!   'ramses' : RAMSES merge_sink as without SUB2 (rmerge dx_min, centre of mass;
    !!              grids may overlap: comparison only)
    character(len=8) ::sub2_merge = 'inherit'
    real(kind(1.0D0)) ::sub2_merge_qmax = 0.1D0     ! nbody: largest mass ratio handed to SUB2
    real(kind(1.0D0)) ::sub2_merge_rbin = 2.0D0     ! nbody: absorption radius (SUB2 cells)
    real(kind(1.0D0)) ::sub2_merge_eps  = 1.0D0     ! nbody: Plummer softening (SUB2 cells)

    !! Dynamical friction from collisionless matter (stars, dark matter) on the sinks that
    !! SUB2 handles (hosts with a grid and nbody satellites). With sub2_on the RAMSES
    !! drag (drag_part) is not used. Chandrasekhar with a Maxwellian background:
    !!   a = -4 pi G^2 M rho lnL [erf(X) - 2X/sqrt(pi) exp(-X^2)] v/|v|^3,
    !!   v = v_sink - v_bg, X = |v|/(sqrt(2) sigma), lnL = ln(b_max/b_min) >= 0,
    !!   b_min = max(G M/max(v^2, sigma^2), 2 G M/c^2),
    !! summed over two backgrounds (sub2_df_bg):
    !!   analytic : the external potential (gravity_type, Hernquist): rho, sigma
    !!              (isotropic) of the potential at the sink, v_bg = 0
    !!   particles: RAMSES star and DM particles, radial profile around every host (log
    !!              bins out to sub2_df_rmax finest cells, every coarse step); inside the
    !!              first radius with sub2_df_nmin particles a power law rho ~ r^-gamma;
    !!              b_max at most dx_min (the RAMSES force resolves larger b)
    !! Satellites: profiles centred on their host, sigma^2 + G M_host/(2.5 r) and v_bg
    !! mass weighted with the host velocity (stars bound to the host). Hosts: means
    !! within the first radius with sub2_df_nmin particles, b_max that radius.
    !!   sub2_df = 'none', 'chandra' (b_max = r: distance from the host, or from the
    !!             centre of the potential), 'petts' (b_max = min(r, rho/|grad rho|),
    !!             Petts et al. 2015: weaker friction in a core)
    !!   sub2_df_lnlam > 0: fixed lnL instead of ln(b_max/b_min)
    character(len=8) ::sub2_df = 'none'
    character(len=10) ::sub2_df_bg = 'auto'         ! 'auto' (both), 'analytic', 'particles'
    real(kind(1.0D0)) ::sub2_df_rmax  = 4.0D0       ! particle profile radius (finest cells)
    integer           ::sub2_df_nmin  = 32          ! particles for the inner estimate
    real(kind(1.0D0)) ::sub2_df_lnlam = 0.0D0       ! > 0: fixed Coulomb logarithm
    !! Gas dynamical friction of nbody satellites outside the host box (sub2_merge =
    !! 'nbody'; independent of sub2_df), Ostriker (1999) on the RAMSES leaf cell that
    !! contains the satellite, with the relative velocity v and Mach number M = v/c_s:
    !!   a = -4 pi G^2 M_sat rho I(M)/v^2 (along v)
    !!   I = 0.5 ln((1+M)/(1-M)) - M                     (M < 1; M at most 0.99)
    !!     = 0.5 ln(1 - 1/M^2) + ln(b_max/b_min)         (M > 1; M at least 1.01)
    !!   at most ln(b_max/b_min), b_max = the finest cell (RAMSES resolves the wake beyond
    !!   it), b_min = G M_sat/(v^2 + c_s^2). Inside the box the SUB2 hydro resolves the wake.
    logical           ::sub2_df_gas   = .true.

    !! Root of the restart outputs: files are read from
    !!   <sub2_restart_dir>output_XXXXX/[group_YYYYY/]   (RAMSES layout)
    !! '' = working directory, as RAMSES. Must end with '/' when not empty.
    character(len=80) ::sub2_restart_dir = ''

    !! Real kind
    integer, parameter::sub2_dp = kind(1.0D0)  ! Double precision

    namelist/sub2_params/sub2_on,sub2_debug,sub2_nn,sub2_ndim,sub2_smbh,sub2_star, &
        & sub2_ic_type,sub2_ic_rc,sub2_ic_alpha,sub2_ic_fill, &
        & sub2_debug_bc, sub2_bc_massnb, sub2_mp_lmax, sub2_mp_exact, sub2_bc_tinterp, sub2_bc_atm, sub2_bc_deplete, sub2_restart_dir, &
        & sub2_poisson_type, sub2_poisson_tol, sub2_poisson_maxiter, sub2_poisson_every, sub2_time_integ, &
        & sub2_riemann, sub2_slope_type, &
        & sub2_courant_factor, sub2_log_fine, sub2_foutput, sub2_nsub_max, sub2_nsub_cap, sub2_box_factor, sub2_box_remap_tol, sub2_pfix_eta, sub2_sink_soft, sub2_grav_econs, &
        & sub2_gravity, sub2_accretion, sub2_acc_radius, sub2_acc_sample, sub2_acc_rate, sub2_acc_removal, &
        & sub2_acc_lambda, sub2_acc_mgas, sub2_acc_rcells, sub2_acc_alpha, sub2_acc_rhoinf, sub2_active, sub2_restrict, sub2_restrict_wt, sub2_fb_rcells, sub2_jet_rcells, &
        & sub2_agn_xfloor, sub2_agn_eff_t, sub2_agn_eff_k, sub2_agn_tagn, sub2_agn_t2max, sub2_agn_fek, &
        & sub2_agn_mload, sub2_agn_jetfrac, sub2_agn_eps, sub2_agn_mad, sub2_agn_jaxis, sub2_agn_jvec, sub2_agn_msrc, &
        & sub2_visc, sub2_visc_alpha, sub2_visc_nu, sub2_visc_vsup, sub2_visc_nmax, sub2_merge, &
        & sub2_merge_qmax, sub2_merge_rbin, sub2_merge_eps, sub2_df, sub2_df_bg, sub2_df_rmax, sub2_df_nmin, sub2_df_lnlam, &
        & sub2_df_gas

end module sub2_parameters