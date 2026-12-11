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
- **Later**
  - Gas drag on the sink.
  - Seed mass of new sinks.
  - Sink acceleration from SUB2.
  - Time delay of the SUB2 → RAMSES transfer.
  - Angular-momentum transport below the grid resolution (α-disk inside r_acc).

## RAMSES-yOMP bugs

- **Open:** `amr_step` calls `AGN_feedback` whatever `sink_AGN` is. Work-around:
  `eAGN_K = eAGN_T = mloadAGN = 0`.
- **Open:** `grow_bondi` uses the `DF_factor*` arrays, which are allocated only with
  `drag_part = .true.`. Work-around: `drag_part = .true.`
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
