# test1_gravity — Poisson solver vs. analytic Plummer potential

## Purpose

This test checks the SUB2 self-gravity solver (`sub2_poisson`, `sub2_fine_potential.f90`) by itself, without hydrodynamics.
A static Plummer density is put on one SUB2 grid, the potential is solved once, and the result is compared with the analytic Plummer potential.

It answers three questions:

1. **Discretisation.** Does the interior solution converge at second order, as the (2d+1)-point Laplacian should? (`t1_ghost='exact'`)
2. **Solvers.** Do `sor`, `cg` and `mg` give the same answer, and how much does each one cost?
3. **Isolated boundary.** How accurate is the multipole boundary (`sub2_debug_bc='isolated'`, `t1_ghost='bc'`)?

The test uses the real SUB2 code paths:

- The initial condition is written by `sub2_restart_write`, in the SUB2 output format.
- The solve program reads it back with `sub2_restart_read`, exactly as in a restart.
- The core files are compiled unchanged.

## Model

Plummer sphere of mass M and radius a, centred on the grid centre (the sink position). G = `factG` = 1, because the test is non-cosmological.

    rho(r) = 3M / (4 pi a^3) * (1 + r^2/a^2)^(-5/2)
    phi(r) = -G M / sqrt(r^2 + a^2)

- The density is sampled at the cell centres. The grid box is L = 0.5^`t1_lmax`, and a = `t1_a` × L.
- The stub has `rho_tot = 0`, so the solver works with the full density: Lap(phi) = 4 pi G rho.

## Workflow

    t1g_ic    : t1g_init -> sub2_init -> sub2_coarse (one sink -> one grid)
                -> density = Plummer, momentum = 0, E = rho, phi = 0
                -> sub2_restart_write  ->  <sub2_restart_dir>output_<t1_iout>/
    t1g_solve : t1g_init -> sub2_init (sub2_restart_read of the IC) -> sub2_coarse
                -> ghost phi (see t1_ghost), interior phi = 0
                -> sub2_poisson(1) inside one OpenMP parallel region (as sub2_fine_compute)
                -> errors (summary line) + solved state as a SUB2 output

`t1_ghost` controls the ghost potential:

- **`exact`:** The analytic phi is written into the ghost cells.
  - This needs `sub2_debug_bc='livebc'`, because the solver leaves livebc ghosts untouched.
  - Only the interior discretisation error and the solver error remain.
- **`bc`:** The ghost potential comes from the SUB2 boundary of `sub2_debug_bc`.
  - With `isolated`, this is the monopole + dipole + quadrupole expansion of the mass inside the grid.

## Files

| file | role |
|---|---|
| `stub.f90` | RAMSES stand-ins (`amr_commons`, `pm_commons`, `hydro_commons`, `poisson_commons`, `cmp_cpumap`), `&TEST1_PARAMS`, `t1g_init` (plays read_params / init_sink) |
| `t1g_util.f90` | cell-centre radius and interior test on the SUB2 grid (compiled after the core) |
| `t1g_ic.f90` | initial condition program |
| `t1g_solve.f90` | solve and compare program |
| `Makefile` | own build (`build/`). The CORE list is read from `../../Makefile` |
| `ic.nml`, `sor.nml`, `cg.nml`, `mg.nml` | namelists (N = 64, a/L = 0.1, exact ghosts) |
| `run_all.sh` | full sweep: N = 16–512, all solvers × OpenMP thread counts, plus the isolated boundary |

## Parameters (`&TEST1_PARAMS`)

| name | default | meaning |
|---|---|---|
| `t1_lmax` | 4 | RAMSES `nlevelmax`. Grid box L = 0.5^`t1_lmax` (boxlen = 1) |
| `t1_m` | 1.0 | Plummer mass M (code units) |
| `t1_a` | 0.1 | Plummer radius in units of L |
| `t1_ghost` | `'exact'` | `'exact'` or `'bc'` (see Workflow) |
| `t1_iout` | 1 | output number of the IC under `sub2_restart_dir` |
| `t1_outdir` | `/Users/jinsurhee/data/SUBSUB/test/test1_gravity/` | results directory |

Some `&SUB2_PARAMS` values must be the same in the IC and solve namelists, otherwise the restart header check stops the run:

- `sub2_nn`, `sub2_ndim`, `t1_lmax`, `sub2_restart_dir`

`t1_m` and `t1_a` must also match. They are not checked, but the analytic solution would be wrong if they differ. The solve namelists also set:

- `sub2_poisson_tol = 1e-10`, so that the solver error is far below the discretisation error.
  Do not go down to 1e-12: at N = 128 that target is at the double-precision round-off floor of the residual (about 1e-7 absolute here), and SOR stalls at the iteration cap.
- `sub2_debug = .true.`, so that the iteration count of the solve is printed.

## Running

Run everything from this folder: the namelist path is limited to 80 characters, as in RAMSES.

    make LDFLAGS=-L$(xcrun --show-sdk-path)/usr/lib      # -> t1g_ic_omp, t1g_solve_omp
    ./t1g_ic_omp ic.nml                                 # IC: ic/N064/output_00001/
    OMP_NUM_THREADS=4 ./t1g_solve_omp mg.nml            # also sor.nml, cg.nml
    ./run_all.sh _omp 0.1                               # sweep (suffix, a/L)
    NLIST="64 128 256" TLIST="1 4 8" ./run_all.sh       # other N / thread lists

`run_all.sh` runs these steps for each N in `NLIST` (default `16 32 64 128 256 512`):

1. the IC, once per N;
2. `sor`, `cg` and `mg` with exact ghosts, for every thread count in `TLIST` (default `1 2 4 8`);
3. `mg` with the isolated boundary, at the largest thread count.

Memory and disk:

- **Memory.** One run needs about 171 bytes per cell, with (N+2)^3 cells. Most of it comes from the restart read, which holds the grid and its read buffer at the same time. Measured: 367 MB at N = 128, against an estimate of 358 MB.
  - N = 256 needs about 3 GB.
  - N = 512 needs about 23 GB.
- **Skipping.** An N whose estimate is above `MEMFRAC`% of the physical memory (default 80) is skipped with a message. On a 16 GB machine, N = 512 is skipped.
- **Disk.** The IC and each result output take about 48 bytes per cell: 0.8 GB at N = 256, 6.5 GB at N = 512.

Isolated boundary: in a copy of `mg.nml`, set `sub2_debug_bc='isolated'` and `t1_ghost='bc'`.

A new `t1_a` or `sub2_nn` needs a new IC. Run `t1g_ic` again with the same values. `run_all.sh` does this for you.

## Output (`t1_outdir`)

- **`<solver>_<ghost>_N<nnnn>_a<a/L>/output_<t1_iout>/`:** the solved state in the standard SUB2 output format.
  - It is written by `sub2_restart_write`, the same routine and format as the IC and the outputs of a RAMSES run.
  - `sub2_task_<nchar>.out` holds the task controller.
  - `sub2_<nchar>.out<rank>` holds a header and one record per grid. For each grid the record is `sink_id, sink_mass, mass_tot, hydro(:,1..nhydro), phi(:)`, ghosts included, in the SUB2 key order.
  - In this test `hydro(:,1)` is the Plummer density and `phi` is the solved potential. The analytic potential is not stored, because it follows from the namelist (`t1_m`, `t1_a`, `t1_lmax`, `sub2_nn`).
  - Any SUB2 output reader works on it. This test can also be restarted from it, with `sub2_restart_dir` set to that folder.
- **`summary.txt`:** one line per solve, written by `t1g_solve` and appended. Columns: `solver ghost bc N nthreads a/L a/dx M_grid/M L2 Linf mean L2c Linfc tol wall[s]`. `wall` is the time of the `sub2_poisson` call alone.
- **`timing.txt`:** one line per program run, written by `run_all.sh` and appended. Columns: `program solver ghost N nthreads a/L total_wall[s] peak_rss[MB]`. These are the whole-process wall time and peak memory: setup, IC read, solve and output write.

The error measures are taken over the interior cells, with phi_a the analytic potential:

- `L2 = sqrt(sum (phi - phi_a)^2 / sum phi_a^2)`
- `Linf = max|phi - phi_a| / max|phi_a|`
- `mean = mean(phi - phi_a) / max|phi_a|`. This is the constant offset.
- `L2c`, `Linfc`: the same as L2 and Linf, after removing the mean.

## Expected results

These numbers come from the same solver, measured on 2026-11-28 with a/L = 0.1, tol = 1e-12 and 4 OpenMP threads.

**exact ghosts.** All three solvers agree to every printed digit, and the convergence is second order.

| N | a/dx | L2 | Linf |
|---|---|---|---|
| 16 | 1.6 | 6.49e-3 | 3.36e-2 |
| 32 | 3.2 | 1.74e-3 | 1.31e-2 |
| 64 | 6.4 | 4.30e-4 | 3.56e-3 |
| 128 | 12.8 | 1.07e-4 | 9.08e-4 |

**isolated boundary.** The error stops falling at a floor: L2 ≈ 1.8e-2, mean offset ≈ +4.4e-3.

- The analytic phi includes the Plummer mass outside the grid (about 4% for a/L = 0.1). The grid solution does not.
- That missing mass adds a nearly constant potential inside the grid, so the offset hardly changes the force.
- With the mean removed, L2c falls at second order down to about 2e-4. This floor comes from two things:
  - the missing mass is outside a cube, not a spherical shell;
  - the multipole expansion stops at the quadrupole.
- A larger a/L means more missing mass and a higher floor. For a/L = 0.2, the mean offset is 3.1e-2 and L2c floors at 7e-4.

If a/dx is below about 1, the Plummer core is not resolved and the errors are large. For example, a/L = 0.05 at N = 16 gives M_grid/M = 0.90 and L2 = 4.6e-2.
