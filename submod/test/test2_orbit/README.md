# test2_orbit — two-body orbit with the SUB2 Poisson solver

## Purpose

Test 1 checked the Poisson solver on a fixed, smooth density. This test checks the gravity of the grid **dynamically**, through the orbit of two point masses:

1. Is the force from the grid potential the Newtonian force between the particles, and how does its error depend on resolution (separation in cells) and on the mass assignment kernel?
2. Do energy, angular momentum and momentum stay conserved when the density changes at every step?
3. Is there a self-force, and how strongly does the grid boundary (exact ghosts or the isolated multipole boundary) disturb the orbit?

The hydro solver is not involved. The grid only holds the density of the particles, and the gas does not move.

## Model

### Initial state (`t2_init`)

- **`manual`** (default): positions and velocities come from the namelist.
  - `t2_x1`, `t2_x2`: three components each, relative to the grid centre (the sink), in units of the grid length L. They must satisfy |x| < 0.5.
  - `t2_v1`, `t2_v2`: three components each, in code units. Any direction is allowed, the orbit can be inclined, and the centre of mass may move.
  - The run log prints the circular relative speed √(GM/r₀) as a reference for choosing velocities.
- **`kepler`**: the apocentre of an orbit with separation `t2_d`·L and eccentricity `t2_e`.
  - The orbit lies in the x–y plane, and the centre of mass sits at the grid centre, at rest.
  - The particles start at x₁ = −(m₂/M)r_a and x₂ = +(m₁/M)r_a; the relative speed is v = √(GM(1−e)/r_a) along y.
  - `run_all.sh` uses this mode for its eccentricity series.

The default `manual` values (±0.2 L on the x axis, ∓4.4721 along y) are the circular orbit for m₁ = m₂ = 1 and L = 1/16. This is the same state as `kepler` with d = 0.4 and e = 0, and the two runs give bit-identical results.

### Reference solution

The reference is the two-body (Kepler) solution of the relative orbit, starting from the initial relative state r₀ = x₂−x₁ and u₀ = v₂−v₁:

- 1/a = 2/r₀ − u₀²/(GM), with M = m₁ + m₂;
- e = |((u₀² − GM/r₀) r₀ − (r₀·u₀) u₀)/(GM)|.

It is propagated with the universal-variable formulation (Stumpff functions and Lagrange f, g; `t2o_kepler`). The same formulation covers bound and unbound pairs in any plane.

The time unit **T**:

- bound pair: the orbital period 2π√(a³/GM);
- unbound pair: the circular period at r₀, 2π√(r₀³/GM).

`t2_nstep` (steps per T) and `t2_norbit` (number of T) both count in this unit.

### Every step (leapfrog KDK, dt = T/`t2_nstep`)

1. v += g dt/2, then x += v dt.
2. ρ = masses assigned to the grid (`t2_assign`: ngp, cic or tsc).
3. The ghost φ is set:
   - `exact`: analytic point-mass φ, with `sub2_debug_bc='livebc'`, so the solver keeps the ghosts;
   - `bc`: the SUB2 boundary, here `isolated` (multipoles up to the quadrupole).
4. `sub2_poisson(1)` (core routine, warm start from the previous φ).
5. g = −∇φ by central difference at the kernel cells (as `sub2_kick`), interpolated to the particle with the same kernel.
6. v += g dt/2.

**No self-force on an unbounded grid:** deposit and interpolation use the same kernel and the gradient is antisymmetric, so a particle feels no force from itself.

### Boundary margin (`t2_margin`)

Each particle must stay at least `t2_margin` cells (default 4) from every grid face. When a particle comes closer, the run ends at the previous step, and orbit.txt and summary.txt are still written.

The margin exists because of the exact ghosts. They hold the particle's own singular point-mass φ, while its grid φ is smoothed by the kernel. Within about 3 cells of a face this mismatch acts as a spurious force. In an unbound test with N = 32, dE stayed below 1e-3 down to 4 cells from the face, then grew to 5e-3 at 2 cells and 9e-2 at 0.7 cells.

## Diagnostics

The energy uses the point-mass potential, E = K − G m₁m₂/r. J and P are the total angular momentum (about the grid centre) and total momentum vectors.

| quantity | definition |
|---|---|
| `Fratio` | relative acceleration from the grid along r ÷ $GM/r^2$, at t = 0 |
| `dE` | (E − E₀)/\|E₀\| |
| `dL` | \|J − J₀\| / J_ref, where J_ref = \|J₀\| (μ r₀ √(GM/r₀) if J₀ = 0) |
| `P` | \|P − P₀\| / (μ √(GM/r₀)): the net force, from self-force and boundary asymmetry |
| `err` | \|(x₂−x₁) − (x₂−x₁)_Kepler\| / r_ref: position error of the relative orbit (phase and shape); r_ref = a, or r₀ if unbound |

Because `dE` uses the point-mass potential, it measures how far the motion departs from the Kepler problem. It oscillates along an eccentric orbit as the force error changes with separation.

## Files

| file | content |
|---|---|
| `stub.f90` | RAMSES stand-ins (copy of test1), `&TEST2_PARAMS`, particle state (`t2o_commons`), `t2o_init`, `t2o_place` |
| `t2o_util.f90` | kernel, deposit, force interpolation, analytic ghost φ, Kepler propagation (compiled after the core) |
| `t2o_orbit.f90` | main program |
| `mg_exact.nml`, `mg_iso.nml` | MG with exact ghosts / isolated boundary (`manual` initial state) |
| `run_all.sh` | N × e × kernel × ghost series (`kepler` mode), then a time-step series |
| `Makefile` | own build directory; CORE list read from `../../Makefile` |

The particles are test state (`t2o_commons`), not RAMSES particles. The SUB2 core does not use RAMSES particles, so they are not added to `pm_commons`.

## Parameters (`&TEST2_PARAMS`)

| name | default | meaning |
|---|---|---|
| `t2_lmax` | 4 | RAMSES nlevelmax → L = 1/16 |
| `t2_m1`, `t2_m2` | 1, 1 | masses |
| `t2_init` | `manual` | `manual` \| `kepler` |
| `t2_x1`, `t2_x2` | (∓0.2, 0, 0) | `manual`: positions relative to the grid centre, units of L |
| `t2_v1`, `t2_v2` | (0, ∓4.4721, 0) | `manual`: velocities, code units |
| `t2_d` | 0.4 | `kepler`: apocentre separation / L |
| `t2_e` | 0.0 | `kepler`: eccentricity (0 ≤ e < 1) |
| `t2_norbit` | 10 | run length in units of T |
| `t2_nstep` | 200 | steps per T |
| `t2_margin` | 4.0 | minimum distance to the grid faces, in cells |
| `t2_assign` | `cic` | `ngp` \| `cic` \| `tsc` |
| `t2_ghost` | `exact` | `exact` (needs `livebc`) \| `bc` |
| `t2_nlog` | 1 | orbit.txt line every n steps |
| `t2_nsnap` | 0 | SUB2 output every n steps (0: first and last only) |
| `t2_outdir` | `/Users/jinsurhee/data/SUBSUB/test/test2_orbit/` | results |

Use `sub2_debug=.false.`: in debug mode every Poisson solve prints a line.

## Running

    conda activate subsub
    make                                   # -> t2o_orbit_omp
    OMP_NUM_THREADS=4 ./t2o_orbit_omp mg_exact.nml
    OMP_NUM_THREADS=4 ./t2o_orbit_omp mg_iso.nml
    ./run_all.sh                           # full series

Run with one MPI rank only.

### run_all.sh cost

With MG, 4 threads, tol 1e-10, 200 steps/orbit and 10 orbits, one run takes about:

- N = 32: 6 s;
- N = 64: about 1 min;
- N = 128: about 10–15 min.

The default series is N = 32, 64, 128 × e = 0, 0.5 × cic, tsc × exact, iso, which is 24 runs and 1–2 hours. Narrow it with `NLIST`, `ELIST`, `ALIST`, `GLIST`, `NORBIT` or `STEPLIST`.

## Output

`t2_outdir/<solver>_<ghost>_<assign>_N<nnnn>_<man|kep>_e<e.ee>_s<nstep>/` contains:

- **`orbit.txt`:** `step t t/T x1 y1 z1 x2 y2 z2 vx1 vy1 vz1 vx2 vy2 vz2 r dE dL P err`
- **`output_XXXXX/`:** SUB2 outputs (sub2reader format), where hydro(:,1) is the deposited density and phi is the solved potential.
  - `output_00001` is step 0.
  - Then one output every `t2_nsnap` steps; the last output is the final step.

Here e is the eccentricity of the initial relative orbit. In `manual` mode, two different initial states with the same N, e and step count write to the same folder. Use a different `t2_outdir` for each.

`t2_outdir/summary.txt` gets one line per run:
`solver ghost bc assign init N nthreads r0/L r0/dx e m2/m1 steps/T norbit t_end/T Fratio dE_max dL_max err_max err_end P_max tol wall[s] poisson[s]`

When `t_end/T` is smaller than `norbit`, the run ended at `t2_margin`.

## First checks

All runs: N = 32, MG, exact ghosts, CIC, 4 threads.

| case | r₀/dx | e | Fratio | max\|dE\| | max\|dL\| | err | P |
|---|---|---|---|---|---|---|---|
| circular, m₁ = m₂ (manual = kepler), 2 T | 12.8 | 0 | 1.0047 | 2.7e-4 | 1.4e-4 | 0.065 | 2e-11 |
| same, isolated boundary | 12.8 | 0 | 1.0112 | 9.0e-4 | 3.8e-4 | 0.146 | 2e-11 |
| inclined, m₂/m₁ = 0.5, moving centre of mass, 2 T | 10.7 | 0.415 | 1.0004 | 1.2e-2 | 1.1e-2 | 0.146 | 9.6e-4 |
| unbound (hyperbolic), until `t2_margin` (0.18 T) | 10.1 | 2.82 | 1.0101 | 9.6e-4 | 1.5e-4 | 3.2e-4 | 5e-12 |

What these runs show:

- **Momentum:** in the symmetric cases, momentum is conserved to round-off, so there is no self-force. In the asymmetric case (unequal masses, closer to the boundary), the exact ghosts break Newton's third law slightly, by P ~ 1e-3. The ghost holds the continuous point-mass φ, which differs from the discrete free-space solution of the deposited density. This difference acts as a weak external field.
- **NGP:** NGP breaks momentum conservation more strongly (P ~ 1e-2), because the deposited mass sits at the cell centre, up to dx/2 from the particle.
- **Circular orbit:** `err` grows linearly with time; this is a phase drift. The grid force is about 0.5–1% stronger than Newtonian at 13 cells, so the period is slightly short.
- **Iterations:** the warm start lowers the MG cycles from 18 to 13–14 per step.
- **Eccentric orbits:** at small pericentre distances in cells, the errors are large. With e = 0.5 and N = 32, the pericentre is only 4.3 dx.
