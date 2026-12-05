# test5_hydro: SUB2 hydrodynamics (TEST ONLY, never ported)

One grid (one massless sink at the centre of a uniform tree to `t5_lmax`), advanced
by the sub-step loop of `sub2_fine_compute` (hydro only) or, for the polytrope, by
`sub2_fine_compute` itself (kick-drift-kick with the Poisson solver).

| file | |
|---|---|
| `stub.f90` | RAMSES stand-ins (as test3) + `&TEST5_PARAMS` (`t5h_commons`) + `t5h_init` (tree, sink, RAMSES gas for the live boundary) |
| `t5h_run.f90` | driver: cases `sod`, `riemann`, `advect`, `gresho`, `sedov`, `live`, `polytrope` (see its header) |
| `sod.nml`, `advect.nml`, `sedov.nml` | examples |

Build: `make` (`OPENMP=0`, `DEBUG=1`, `MPI=1` as the other tests; one MPI rank only).
Run: `./t5h_run_omp sod.nml`.

Outputs in `t5_outdir`: `summary.txt` (one line per run), `<tag>.bin` (all interior
cells), `<tag>.prof` (line along `t5_axis`), `<tag>.hist` (live, polytrope: per fine step).

Sweeps, analysis and figures of the manual (Test 5):
`SUBSUB/note/study_test5/scripts/` — `run_all.sh`, `run_grav.sh`, `run1.sh`,
`ana_t5.py` (with `riemann_exact.py`, `sedov.py`); data in `SUBSUB/note/study_test5/data/`.
