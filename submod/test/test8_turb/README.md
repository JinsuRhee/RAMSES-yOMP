# test8_turb: decaying turbulence, periodic (TEST ONLY, never ported)

One periodic grid, hydro only (no gravity): the sub-step of `sub2_fine_compute`
without Poisson and kicks (`sub2_courant` -> `sub2_boundary` -> `sub2_hydro`).
Initial state: rho = 1, c_s = 1, gamma = `t8_gamma` (1.001, nearly isothermal), velocity =
Fourier modes with `t8_kmin` <= |k| <= `t8_kmax` (units 2 pi/L), Gaussian amplitudes
(own xorshift generator, `t8_seed`), solenoidal weight `t8_zeta`, rms Mach `t8_mach`.
Time unit t_c = L/v_rms(0).

| file | |
|---|---|
| `stub.f90` | RAMSES stand-ins (as test6) + `&TEST8_PARAMS` (`t8_commons`) + `t8_init` |
| `t8_run.f90` | driver: initial field, time loop, diagnostics (see its header) |
| `turb.nml` | example (N = 64, Mach 2, solenoidal) |

Build: `make` (`OPENMP=0`, `DEBUG=1`, `MPI=1`; own build directory per configuration).
Run: `./t8_run_omp turb.nml`.
Outputs in `t8_outdir`: `<tag>.hist` (conservation, energies, Mach, sigma_s), `<tag>.slice`
(plane z = L/2), `<tag>_dNN.bin` (3D rho, v at `t8_ndump` + 1 times).

Runs, spectra, PDFs, figures and movies of the manual (Test 8):
`SUBSUB/note/study_test8/scripts/` (`run1.sh`, `run_all.sh`, `ana_t8.py`); data in
`SUBSUB/note/study_test8/data/`.
