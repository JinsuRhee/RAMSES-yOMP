# test3_periodic — Poisson solver with the periodic boundary

## Purpose

Tests 1 and 2 used Dirichlet ghosts (exact, isolated). This test checks the periodic boundary of the SUB2 Poisson solver (`sub2_debug_bc='periodic'`). Later hydro + gravity tests (Jeans instability, Zel'dovich pancake) need it, and there the gravity part must already be known to work.

On a periodic grid the Poisson problem differs from the Dirichlet one:

- The mean density must be removed (Jeans swindle): the integral of ∇²φ over a periodic box is zero, so only ρ − ρ̄ can be a source.
- φ is fixed only up to a constant: the solver sets mean φ = 0. The operator is singular, so the solvers must converge on a problem without a unique solution.

The test answers:

1. Do the ghosts hold the periodic image, is the mean removed, and is mean φ = 0?
2. Do SOR, CG and multigrid converge to the tolerance on the singular periodic problem?
3. Is the discretisation second order, with the predicted error?
4. Do d = 1 and 2 work? The isolated boundary is 3D only, so tests 1 and 2 never ran them.

There is no hydrodynamics and no time integration: one solve per run, from φ = 0.

## Cases (`t3_case`)

### `modes` (default): plane waves

    rho = rho0 + sum_j a_j cos(k_j . x + psi_j),   k_j = 2 pi n_j / L

A plane wave is an eigenfunction of the discrete Laplacian, so two exact references exist:

| reference | coefficient of cos(k·x + ψ) | difference to it measures |
|---|---|---|
| continuous φ_a | −4πG a / \|k\|² | discretisation error: ∝ N⁻², ≈ (k Δx)²/12 per mode |
| discrete φ_d | −4πG a / λ,  λ = Σ_d (4/Δx²) sin²(k_d Δx/2) | solver error only: ≈ tolerance |

Default modes (`t3_n`, `t3_amp`, `t3_psi`): n = (1,0,0), a = 0.3; n = (0,2,1), a = 0.2, ψ = 0.7; n = (1,1,1), a = 0.1, ψ = 1.3. For d < 3 the inactive components are dropped.

CG converges in as many iterations as the field has distinct eigenvalues (1–6 here). For the solver cost, use the Plummer case.

### `plummer`: mass across the faces

A Plummer sphere (`t3_pm`, `t3_pa`) at `t3_pxc` = (0.4, 0.3, 0.1) L, using the distance to the nearest periodic image. Part of its mass lies across the faces, so a wrong wrap shows up at once. There is no closed form. The notebook solves the same discrete equation by FFT, and the SUB2 φ must agree with it to the tolerance.

### Background (`t3_rho0`)

φ must not depend on a uniform background. `run_all.sh` repeats one run with ρ₀ = 1 and 100.

## Measures (`summary.txt`, one line per run)

| column | meaning |
|---|---|
| `L2`, `Linf` | φ vs. φ_a (modes only, else −1) |
| `L2d`, `Linfd` | φ vs. φ_d (modes only) |
| `gL2` | g = −∇φ (central difference with wrapped neighbours, as `sub2_kick`) vs. −∇φ_a (modes only) |
| `mean` | mean φ / max\|φ\|; should be 0 |
| `ghost` | max\|φ_ghost − φ_wrapped\| / max\|φ\|: the ghost layer is the periodic image; should be 0 |
| `res` | rms residual of the discrete equation, recomputed here with wrapped neighbours, / rms(4πG(ρ − ρ̄)); ≲ tol |

`iters.txt`: iterations of each solve. `run_all.sh` takes them from the `sub2_debug` line of `sub2_poisson`.

## Files

| file | content |
|---|---|
| `stub.f90` | RAMSES stand-ins (copy of test1), `&TEST3_PARAMS`, `t3p_init` |
| `t3p_util.f90` | coordinates, wrapped neighbours, test density, plane-wave references (compiled after the core) |
| `t3p_solve.f90` | main program |
| `sor.nml`, `cg.nml`, `mg.nml` | `sub2_debug_bc='periodic'`, tol 1e-10, `sub2_debug=.true.` (iteration count) |
| `run_all.sh` | the whole series |
| `Makefile` | own build directory; CORE list read from `../../Makefile` |

## Parameters (`&TEST3_PARAMS`)

| name | default | meaning |
|---|---|---|
| `t3_lmax` | 4 | RAMSES nlevelmax → L = 1/16 |
| `t3_case` | `modes` | `modes` \| `plummer` |
| `t3_rho0` | 1.0 | uniform background |
| `t3_nmode` | 3 | number of plane waves (≤ 4) |
| `t3_n(:,j)` | see above | integer wave vector of mode j |
| `t3_amp`, `t3_psi` | see above | amplitude (code units), phase (rad) |
| `t3_pm`, `t3_pa` | 1.0, 0.1 | Plummer mass, scale radius / L |
| `t3_pxc` | (0.4, 0.3, 0.1) | Plummer centre relative to the grid centre / L |
| `t3_write` | `.true.` | SUB2 output of the solved state |
| `t3_outdir` | `/Users/jinsurhee/data/SUBSUB/test/test3_periodic/` | results |

The namelist path is limited to 80 characters (RAMSES `namelist_file`). Keep the namelist in this folder.

## Running

    conda activate subsub
    make                                  # -> t3p_solve_omp
    OMP_NUM_THREADS=4 ./t3p_solve_omp mg.nml
    ./run_all.sh                          # full series

The default series:

- d = 1, 2: N = 16 … 1024; d = 3: N = 16 … 256;
- solvers: sor, cg, mg; cases: modes, plummer;
- then mg, d = 3, N = 64 with ρ₀ = 1 and 100.

Narrow it with `NLIST1`, `NLIST2`, `NLIST3`, `SLIST`, `CLIST`, `THREADS`, `NWRITE` or `NRHO`. Run with one MPI rank only.

SUB2 outputs are written for every plummer run and every mg run, except in 3D for N > `NWRITE` (128). A 3D N = 256 output takes about 0.8 GB.

## Output

`t3_outdir/`:

- `summary.txt`: `solver case d N nthreads rho0 L2 Linf L2d Linfd gL2 mean ghost res tol wall[s]`
- `iters.txt`: `solver case d N rho0 niter`
- `<solver>_d<d>_N<nnnn>_<case>_rho<rho0>/output_00001/`: SUB2 output (sub2reader format), where hydro(:,1) is the density and phi is the solved potential.
- `analysis.ipynb`: checks, error vs. N against the prediction, the FFT comparison of the Plummer case, solver cost, and the background test.

## First checks (N ≤ 64, 4 threads)

- In every run: |mean| ≤ 2e-16, ghost = 0, res ≤ 9e-11.
- Plane waves:
  - The error against the continuous solution equals the prediction ‖φ_d − φ_a‖/‖φ_a‖ to 1e-5 (order 2.0).
  - The error against the discrete solution is ≤ 6e-11 for every solver.
- Plummer across the faces: the error against the FFT solution is ≤ 3.5e-11 for every solver.
- Background ρ₀ = 1 vs. 100: φ differs by ≤ 5e-15, with the same iteration count.
