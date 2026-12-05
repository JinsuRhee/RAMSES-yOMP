# test6_collapse: adiabatic collapse with self-gravity (TEST ONLY, never ported)

Evrard (1988) collapse of a gas sphere on one grid with the isolated boundary
(one massless sink at the centre of a uniform tree to `t6_lmax`), advanced by
`sub2_fine_compute` itself: kick-drift-kick, multigrid Poisson solver with the
multipole boundary, MUSCL-Hancock hydro, i.e. gravity and hydro as in a run.

Initial state (G = 1): rho = M/(2 pi R^2 r) inside R = `t6_rsph` L, background
`t6_floor` rho(R) outside, u = `t6_u0` G M/R everywhere, gamma = `t6_gamma` (5/3), at rest.

| file | |
|---|---|
| `stub.f90` | RAMSES stand-ins (as test5) + `&TEST6_PARAMS` (`t6_commons`) + `t6_init` (tree, sink) |
| `t6_run.f90` | driver: initial state, `t6_nout` calls of `sub2_fine_compute`, diagnostics (see its header) |
| `evrard.nml` | example (N = 64, R = L/4, t = 3 t_dyn) |

Build: `make` (`OPENMP=0`, `DEBUG=1`, `MPI=1` as the other tests; one MPI rank only;
each configuration has its own build directory).
Run: `./t6_run_omp evrard.nml`.

Outputs in `t6_outdir`: `<tag>.hist` (energies, virial terms per output), `<tag>.prof`
(spherical bins), `<tag>.slice` (plane z = dx/2), `summary.txt`.

Runs, 1D Lagrangian reference, figures and movie of the manual (Test 6):
`SUBSUB/note/study_test6/scripts/` — `run1.sh`, `evrard1d.py`, `ana_t6.py`;
data and movies in `SUBSUB/note/study_test6/data/`.
