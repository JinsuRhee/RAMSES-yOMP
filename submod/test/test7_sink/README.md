# test7_sink: gas around the host sink (TEST ONLY, never ported)

One grid with the host sink (point mass) at the centre, isolated boundary, gas
self-gravity (multigrid, multipole boundary), kick-drift-kick sub-steps written out
in the driver so that the ghosts can be held at the analytic equilibrium (`t7_fixbc`).

| case | |
|---|---|
| `atmos` | hydrostatic polytropic atmosphere, h = G M/r + (beta - 1) G M/r_b (rho ~ r^-3/2 inside) |
| `torus` | Papaloizou-Pringle torus (constant specific angular momentum) in the atmosphere |

`t7_soft > 0` replaces the SUB2 point mass by a softened potential
-G M/sqrt(r^2 + eps^2), eps = `t7_soft` L, added by the driver (SUB2 sink mass 0).

| file | |
|---|---|
| `stub.f90` | RAMSES stand-ins (as test6) + `&TEST7_PARAMS` (`t7_commons`) + `t7_init` (tree, sink of mass `t7_msink`) |
| `t7_run.f90` | driver: equilibria, sub-step loop, diagnostics (see its header) |
| `atmos.nml`, `torus.nml` | examples (N = 64, eps = 0.05 L) |

Build: `make` (`OPENMP=0`, `DEBUG=1`, `MPI=1`; own build directory per configuration).
Run: `./t7_run_omp torus.nml`.
Outputs in `t7_outdir`: `<tag>.hist`, `<tag>.prof` (spherical and cylindrical bins),
`<tag>.slice` (planes z = dx/2 and y = dx/2).

Runs, figures and movies of the manual (Test 7): `SUBSUB/note/study_test7/scripts/`
(`run1.sh`, `run_all.sh`, `ana_t7.py`); data in `SUBSUB/note/study_test7/data/`.
