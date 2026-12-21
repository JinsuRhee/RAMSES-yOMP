# SUB2 TODO

Same list as the manual (`note/sections/todo.tex`, which has the details and the test
references). Updated 2026-12-06.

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

## Coupling (active mode)

- **Accretion**
  - MC tracers do not follow the gas accreted through SUB2.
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
  host's models, `sub2_pt_begin`/`sub2_pt_end`)
  - A satellite outside its host's box gives no AGN feedback (and does not accrete);
    inside the box it accretes and feeds back with the host's models (decided 2026-12-21).
    **Write this in the manual.**
  - Stage 3 limits: the satellite state (`sub2_satst`) lives on the owner rank of the host
    grid and is lost if that grid changes rank or the host is absorbed by another sink;
    the satellite's feedback is not in the time step limit (`sub2_dtcap_update`, no
    energy budget `fb_mbud`); its accretion and feedback cells stop at the grid edge; the
    models see only the satellite's own mass (host potential not in the Bondi radius or
    the binding test of `auto`); outside the box a satellite neither accretes nor feeds
    back (RAMSES accretion stays off).
  - Stage 4: below `sub2_merge_rbin`, a sub-grid binary (hardening by stars and gas, GW
    emission) instead of the immediate absorption.
  - Dynamical friction (`sub2_df`, done 2026-12-21; RAMSES `drag_part` off with SUB2).
    Verified only with the analytic Hernquist background (data_merge/D1, D2 against
    scripts/df_ref.py). Open: the particle background (profiles from RAMSES stars/DM)
    has no test yet (needs a particle IC, server); cosmological runs (comoving units,
    aexp) not checked; gas friction outside the host box (Ostriker 1999, b_max = dx_min)
    not included; the host's own friction with particles uses the mean within the first
    radius with sub2_df_nmin particles; only the Hernquist potential as analytic background.
  - The host does not get the reaction to the unsoftened satellite force (order q).
  - Satellites are not written to the restart: after a restart they are handed off
    again from `xsink`, `vsink` (stored AGN energy lost).
  - livebc: the RAMSES ghosts hold the softened satellite potential (split, mass and
    sink bc remove its cloud from E).
  - Flat hierarchy (done): a sink with satellites can be handed off; its satellites move
    to the new host with their state; satellites of one host attract each other (direct,
    softened) and merge below `sub2_merge_rbin`. A satellite does not interact with
    sinks that are not satellites of the same host.
  - A satellite outside its host's box neither accretes nor feeds back, even a massive
    one (T1: a 1e7 sink handed off at 4 dx_min of a 1.2e8 sink stops accreting at
    125 pc). Options: hand off only inside the box, or let RAMSES accrete for it outside.
  - RAMSES moves the satellite cloud on its own orbit between coarse steps (it is
    re-created on the SUB2 orbit at each coarse step).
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

- **Open:** `amr_step` calls `AGN_feedback` whatever `sink_AGN` is. Work-around:
  `eAGN_K = eAGN_T = mloadAGN = 0`.
- **Open:** `grow_bondi` uses the `DF_factor*` arrays, which are allocated only with
  `drag_part = .true.`. Work-around: `drag_part = .true.`
- **Open:** `merge_sink` with `vrel_merge`: `egrav = factG m1 m2 / rr` with `rr` the
  squared distance, so `egrav` is `G m1 m2 / r^2`, larger than the binding energy by
  1/r (r in code units, about 100 at 4 dx_min in m7): almost every pair within
  `rmerge dx_min` counts as bound. Off with SUB2 mergers (`sub2_merge_check` uses
  `G m1 m2 / r`); affects `sub2_merge = 'ramses'` and runs without SUB2.
- **Fixed:** `average_density` read `uold(:, ivar_refine = -1)`. To report upstream.
- **Fixed:** `bin/Makefile` did not include the Makefiles of the patch folders.

## Time stepping and refinement

- `sink_refine` is required. Open cases:
  - a sink formed on a coarser level;
  - `levelhold`.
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
