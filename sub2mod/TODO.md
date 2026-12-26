# SUB2 TODO

Same list as the manual (`note/sections/todo.tex`, which has the details and the test
references). Updated 2026-12-21.

## Before the stable version

1. **NaN of the RAMSES-alone run at 4 ranks × 12 threads (cluster).**
   - Symptom: `t500_ref` (AMR, AGN, cooling, no SUB2) gives NaN from step 2 on the
     cluster (Intel MPI 2021.13). The NaN is deterministic.
   - It runs fine:
     - on the cluster with 12 × 4;
     - on the laptop with 4×1, 2×4 and 4×12;
     - with SUB2 on at 4×12.
   - Next step: run the unpatched RAMSES-yOMP (`eb15b8a`) at 4×12 on the cluster.
     - NaN there: bug of RAMSES-yOMP.
     - No NaN: race in the SUB2 hooks of `pm/sink_particle.f90`. Find it with
       `sub2test/test9_ramses/build.sh DEBUG` (`-ffpe-trap`).
2. Regression after the reorganisation: standalone tests 1–8 and 10, and test9 (1 and
   several ranks, restart, accretion, feedback). Write a script that runs them all and
   compares with reference values.
3. Long self-regulation run with SUB2 (N = 64, 0–500 Myr): check that the energy floors
   and the hand-over mass limits do not grow.
4. Version control for `sub2test/`, which is now outside the RAMSES repository: its own
   repository, or a copy on the cluster.
5. The open RAMSES-yOMP bugs (below): fix them in the core, or keep the work-arounds.
   Then tag the version.
6. Cosmological runs: no verification run of the SUB2 cosmology path (aexp in the units,
   factG, comoving grid, feedback T2max aexp, DF). A zoom run with SUB2 against ref.
7. Several MPI ranks: merge, satellites, `sub2_sat_sync`, satellite restart and state
   transfer were tested on 1 rank only.

## Coupling (active mode)

- **Grid initialisation** (`sub2_set_ic`, `sub2_ic_match`)
  - A new grid takes the velocity and the specific energy of the host cell everywhere;
    `sub2_ic_match` then scales the mass per RAMSES cell but keeps them. Where the box
    overlaps other cells (B > L, sink off the cell centre), their covered parts get the
    host velocity and temperature at the first restriction (weight omega_b), a jump
    where neighbouring cells differ (disc edge, shock). Fill per RAMSES cell of the box
    lattice instead (v and e of each overlapped cell, or a slope-limited interpolation
    as for the ghosts), with the bins of the mass matching. Related: jsink under
    Accretion (a new grid has no rotation below the cell size).
  - s_b is kept in [1/2, 2]: a cell less than half or more than twice as dense as the
    host is not matched fully and the rest of its difference stays constant (logged by
    `sub2_ic_match`); the per-cell fill above would start close to s_b = 1.
- **Cells the box covers in part**
  - Ghost values: the ghosts take the mean state of a RAMSES cell, which holds the
    grid gas of its covered part too (infall piles mass there, a blow-out empties it).
    The uncovered part alone, (U_b V - U_S,b)/((1 - f_b) V), would be closer to the gas
    next to the box, but blows up as f_b -> 1 and goes negative where the grid holds
    more than the cell average; needs a blend (e.g. towards the cell mean as f_b -> 1)
    and a test with strong infall and a blow-out (B = 1.25 L, sink off the cell centre).
  - Sources in a cell two grids share (merger, boxes within 2 L): the restriction scales
    the mass weights down when they sum above 1, `sub2_src_apply` does not (each grid
    takes phi_b of the source on its own rank). Needs the sum of the shares of all grids
    of the cell (one more reduction, or the shares in `sub2_srcdu`).
- **Accretion**
  - jsink of the SUB2 sinks (angular momentum of the accreted gas, `acc_jg`): (1) a new
    grid starts from the mean of one RAMSES cell, so it has no rotation below the cell
    size; the first coarse steps accrete non-rotating gas and jsink points elsewhere
    (rotating test J2: 40-140 deg from the axis for t <= 0.06, 4-10 deg later).
    Initialise the grid with the RAMSES slopes. (2) With almost no accretion in the
    window (feedback-evacuated grid, test J3) jsink is the random direction of a tiny
    mass; a threshold (keep jsink below some accreted mass) could avoid it.
  - MC tracers: not handled by SUB2. They do not follow the gas accreted through SUB2,
    and an SMBH sink of SUB2 skips RAMSES `AGN_feedback`, so `prepare_MC_tracer_to_jet`
    is not called for it (no jet tracers).
  - Star-formation sinks (`sub2_star`): `sub2_sink_role` (sub2_comm.f90) has to tell the
    kind of a sink once RAMSES has one; then the rules between kinds (mergers, DF, which
    feedback) and the star-formation physics in the grid.
  - RT (`rt_AGN`): the AGN luminosity of an SMBH sink of SUB2 is not computed (RAMSES-yOMP
    stops RT with OpenMP anyway).
  - `sub2_accretion = 'none'` with `sub2_merge = 'nbody'`: a satellite inside the host box
    (point mass, softening 1 cell) gathers gas that nothing removes; test RL_accnone
    (data_merge, R1 setup) stops with a NaN CFL step in the first fine step. Without
    satellites (RL_accnone_inh) the run is fine. Needs a rule (e.g. nbody needs accretion,
    or a larger satellite softening without it).
  - `auto` with r_B ≳ L/16: rate limited by the ghost values. Needs a gradient
    reconstruction or an extrapolation at the ghosts.
  - `auto` not yet tested with γ = 5/3, with a moving sink, or with rotating gas.
- **Feedback**
  - Jets at full efficiency and hot gas in the box set the sub-step (~10⁴ sub-steps
    per fine step). Needs a speed cap or a heating limit.
  - Missing: a reference jet run of several Myr.
- **Transport exchange**
  - Sink near a coarser level: those pairs are skipped.
  - The dust variables derived in `godfine1` are not corrected.
- **Cooling**
  - Not yet called every k sub-steps.
  - Metallicity is one value per grid, not per cell.
  - Self-regulation runs against RAMSES alone: in progress.
  - Missing: a test with stars and supernovae next to a grid, and star formation
    inside a grid.
- **Passive scalars** as grid variables: metallicity, dust bins, AGN ejecta markers.
  Only the needed ones, because of cost.
- **Sink mergers, `sub2_merge = 'nbody'`** (stages 2 and 3 done: hand-off, orbit, grid
  gravity; accretion and AGN feedback of the satellites inside the host grid with the
  host's models, `sub2_pt_begin`/`sub2_pt_end`; flat hierarchy; restart; DF)
  - Done 2026-12-21:
    - Hand-off only when the two grids overlap (alternative 1); a bound pair whose grids
      do not overlap keeps both grids (and its RAMSES/SUB2 accretion and feedback).
      Between L/2 and L the satellite is outside the host box: no accretion, its AGN
      feedback is missing (in the manual).
    - Restart: in `sub2_task_<nchar>.out` (rank 1; list, orbit, stored feedback, state,
      last-Poisson flags). Test R1 (data_merge/R1a, R1b): read back, no new hand-off,
      the orbit agrees to 5e-4 after 0.5 Myr, but not bitwise. Lead: the host `vsink` in
      the dump (1.19e-5 code) differs from what the continuous run carries (about 1e-7);
      without a satellite (R2) the difference is 1e-5 relative. Some RAMSES-side state
      of the host (cloud velocities?) with a satellite is not in the output. Open.
    - Fixed with it: a restart stopped if the task list held a sink without a grid
      (owner 0: nbody satellite, or a sink absorbed before the output).
    - Satellite state kept on every rank at each coarse step (`sub2_sat_sync`): survives
      a change of owner rank of the host grid.
    - Satellite feedback in the time step limit (`sub2_dtcap_update`) and its energy
      budget `fb_mbud`.
    - Gas DF outside the box (`sub2_df_gas`, Ostriker 1999, b_max = finest cell).
    - DF lengths in the SUB2 box (comoving finest cell), not the sink dx_min of RAMSES
      (larger by 2**nlevelsheld/aexp in cosmo runs).
  - Stage 4 (TODO, in the manual): below `sub2_merge_rbin`, a sub-grid binary
    (hardening by stars and gas, GW emission) instead of the immediate absorption.
  - Ignored (in the manual): the host does not get the reaction to the unsoftened
    satellite force (order q).
  - Stage 3 limits: accretion and feedback cells of a satellite stop at the grid edge; the
    models see only the satellite's own mass (host potential not in the Bondi radius or
    the binding test of `auto`).
  - DF open: the particle background has no physics test yet (only a code check: 20k DM
    particles from an ascii IC, 2 ranks, the oct-pruned profile equal to the loop over
    every particle, 2026-12-23); no cosmological test run; the host's own friction with particles uses the mean within
    the first radius with sub2_df_nmin particles; only the Hernquist potential as
    analytic background; gas DF of the hosts (RAMSES resolves the wake beyond dx_min).
  - livebc1/2/3: the ghost potential is the RAMSES phi, which holds the softened clouds
    of the host and of the satellites (by design of these modes; split, mass and sink bc
    remove them from E). Use a split/mass/sink bc with nbody.
  - RAMSES moves the satellite's cloud particles with the RAMSES force during the fine
    steps between two coarse steps; they are re-created on the SUB2 orbit at each coarse
    step. In between, the satellite mass in the RAMSES gravity drifts from the SUB2 orbit
    by at most |a_SUB2 - a_RAMSES| t_coarse^2/2.
  - A satellite does not interact with sinks that are not satellites of the same host.
- **Later**
  - Gas drag on the sink.
  - Seed mass of new sinks.
  - Sink acceleration from SUB2.
  - Time delay of the SUB2 → RAMSES transfer.
  - Angular-momentum transport below the grid resolution (α-disk inside r_acc).
  - Grid larger than one finest RAMSES cell (2026-12-20, m7 self-regulation runs: the cold
    disk sits at R ≈ 30–45 pc, r_circ ≈ 20–40 pc, outside the grid half-width 15.6 pc).
    - First: convergence of Ṁ with the box at fixed SUB2 dx, by lowering levelmax and
      raising sub2_nn (levelmax 9/8/7 with nn 32/64/128). No code change, about 8× / 64×
      the SUB2 cost.
    - Then, if Ṁ depends on the box: box = n finest cells. Generalise the 2×2×2
      assumption of the exchange (sub2_synst(:,1:8,:), sub2_restrict, sub2_sync_cells,
      pair_cells), fill sub2_set_ic from several cells, stop if a covered cell is not at
      nlevelmax.
  - Torque-limited supply (Hopkins & Quataert 2011, Anglés-Alcázar et al. 2017) adapted to
    SUB2: Ṁ_T from the gas and stars within R0 ≈ 100 pc used as the supply into the grid,
    not as the BH rate. A torque on the cold rotating gas of the RAMSES cells within R0
    outside the grid, dj/dt = -j/t_T with t_T = M_d/Ṁ_T, so the gas flows in by itself.
    ε_T ≈ 1 (the inner part is SUB2). Steps: Ṁ_T as a diagnostic from dumps (NC2), then
    the module (sub2_torque, off by default); calibrate against a large-box run on a
    gas-rich disk + bulge setup with a stellar disk. No effect expected in m7 (f_d ≈ 1e-5).
  - Rotating bar potential for the test setups (gravity_type = -4: Hernquist + Long &
    Murali bar, time argument in sub2_extpot, sub2_phix updated every sub-step,
    gravity_params(1:16)). A nuclear bar (a ≈ 100 pc) needs levelmax 10–11 there.
  - ref + MHD diagnostic run (no SUB2): the m7 setup with the RAMSES MHD solver (mhd/, no code
    change), hot halo beta ~ 100 (tangled or uniform vertical field). Check whether the cold gas
    reaches beta ~ 1 (isobaric condensation, B ~ rho^(2/3)) and whether its r_circ shrinks
    against hydro ref (magnetic braking; selfreg_disk.py). If r_circ drops inside the SUB2
    half-width: SUB2 MHD, first a Dedner-cleaning cell-centred version inside the grid (HLLD/HLL,
    B taken from RAMSES at the boundary, not returned), then CT with flux-matched coupling.
    MRI inside SUB2 needs lambda_MRI = 2 pi v_A/Omega >= 10 dx, i.e. beta <~ 1 at dx ~ 1 pc;
    unresolvable in the RAMSES cells (v_A ~ v_c needed at 31 pc).

## RAMSES-yOMP bugs

- **Open (cosmo runs):** typo `ds2_sink=ns_sink` for `ns2_sink`, and `r_gal`/`r_bhr`
  set in comoving units for the sink formation (fixes being committed one by one in the
  `yomp_bugfix` clone).

- **Open:** `amr_step` calls `AGN_feedback` whatever `sink_AGN` is. Work-around:
  `eAGN_K = eAGN_T = mloadAGN = 0`.
- **Open:** `grow_bondi` uses the `DF_factor*` arrays, which are allocated only with
  `drag_part = .true.`. Work-around: `drag_part = .true.`
- **Open:** `merge_sink` with `vrel_merge`: `egrav = factG m1 m2 / rr` with `rr` the
  squared distance, so `egrav` is `G m1 m2 / r^2`, larger than the binding energy by
  1/r (r in code units, about 100 at 4 dx_min in m7): almost every pair within
  `rmerge dx_min` counts as bound. Off with SUB2 mergers (`sub2_merge_check` uses
  `G m1 m2 / r`); affects `sub2_merge = 'ramses'` and runs without SUB2.
- **Open (restart with `IOGROUPSIZEREP > 0`):** `dump_all` gives rank 1 the folder
  `output_N/group_00001/`, so the files only rank 1 writes go there, but the restart
  looks for them in `output_N/`. RAMSES: `info_N.txt` (`output_amr.f90`), read by
  `read_params` from `output_N/`, so the restart does not find the requested output.
  SUB2 copies the pattern: `sub2_task` (`sub2_restart_write`; task controller, pending
  transfers, satellites), read from `output_N/` by `sub2_restart_read`, so the run restarts without grids. The
  per-rank files (amr, hydro, part, sink, `sub2_<n>.out<rank>`) are read
  with `group_<g>/` and are fine. Fix both the same way (rank-1 files always in
  `output_N/`); report the RAMSES part upstream. Not used by NC (no `IOGROUPSIZEREP`).
- **Open (`drag_part = .false.`):** `init_sink` allocates `DF_factor`, `DF_factor_new` and
  `DF_factor_all` only when `drag_part` is on, but `grow_bondi` always resets
  `DF_factor_new = 0` (`sink_particle.f90:2778`): segfault in the first fine step
  (found in the Galilean test, 2026-12-22). Work-around: `drag_part = .true.` (with
  `sub2_smbh`, `get_drag_part` is skipped, so no effect on SUB2 sinks). Fix: allocate always,
  or guard the reset with `if(drag_part)`; check the other `DF_factor*` uses. To report upstream.
- **Fixed:** `average_density` read `uold(:, ivar_refine = -1)`. To report upstream.
- **Fixed:** `bin/Makefile` did not include the Makefiles of the patch folders.

## Time stepping and refinement

- `sink_refine` is required. Open cases:
  - a sink formed on a coarser level;
  - `levelhold`.
- Box B = dx_min (fixed physical length), SUB2 level `sub2_lev` = deepest existing level
  (2026-12-23; `sub2_level_update`, `sub2_box_remap`). Still open:
  - the cosmological remap (`sub2_box_remap`) is tested in a small cosmo run (32^3,
    a = 0.09-0.2, 35 remaps, levels 6-8, mass to 1e-13, 2026-12-24); the pending-transfer
    conversion on a level change is checked in a unit test only (indices and sums for
    2->3, 3->2, 2->4->2), not in a run (needs pending transfers at a level change, MPI);
  - `sub2_lev` is set once per coarse step: a level that opens inside a coarse step is
    taken at the next one (the box cells are refined meanwhile and skipped as not at
    `sub2_lev`);
  - while the deep levels are not refined yet (start of a run) B/L is small and SUB2 runs
    on the coarse level;
  - B > L: grid cells across a RAMSES face are split by overlap (sync, sources, mass
    matching) and the plane flux is interpolated along the normal; the mass of a fully
    covered cell then equals the grid mass (200 coarse steps with AGN, B = 1.25 L and
    1.6 L, 2026-12-24). The grid is matched per RAMSES cell again after a level change;
    bins covered by less than one grid cell along an axis (slivers) keep s_b = 1. A donor
    that a box covers in part f_d gives (1 - f_d) of a transfer at its own state and f_d
    as the SUB2 transfer (a sliver of a sink just off the cell centre switched the whole
    transfer before and pushed the covered cell along the offset, B = L, 2026-12-24).
  - `test/test9_ramses/patch/amr_step.f90` is a copy of `amr/amr_step.f90` with test hooks;
    every SUB2 hook change must be made in both (it kept `nlevelmax` until 2026-12-23).
- The ghosts are extrapolated in time, not interpolated. A change of the finest level
  within a coarse step could integrate part of the time twice or skip it.
- No speed cap for very fast boundary states.

## Numerics

- Energy of the gravity source in collapsing cores. `sub2_grav_econs` fails in
  supersonic rotation.
- Gas near an unsoftened point mass. Workarounds: `sub2_sink_soft`, accretion.
- Angular-momentum loss of a torus on the Cartesian grid.
- Other grid types (AMR, spherical).
- Cosmological RAMSES run.
- Mass other than gas inside a cell is spread uniformly (`sub2_get_pdens`).
  - The Poisson source includes anything RAMSES adds, including `rho_ana`.

## Performance

- Hydro step ≈ 89 ns per cell and step. For N = 64, tiling would remove the cache
  penalty.
- One grid per rank, so with one sink the rank count and the threads per rank trade
  RAMSES speed against SUB2 speed.

## Infrastructure and diagnostics

- `IOGROUPSIZE` ordered writing; re-balancing of grids after deletions.
- Host-cell rule `x ≥ x_c` vs `x > x_c` in the boundary extraction.
- Missing: conservation logs of the hand-over.
- Log prefix `SUBSUB` and namelist name `sub2_debug_bc`: kept for the scripts and
  namelists. Rename them together with those.

## Manual

- The theory section is incomplete.
- Implementation section reorganised (2026-12-07). The three older figures `images/impl_bc_*.pdf` could be redrawn in TikZ to match.
- Mark or redo the results affected by `rho_ana` (test9, `gravity_type = -3`, before
  `b04c5a9`).
