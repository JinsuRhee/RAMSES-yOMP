# test10_bondi: Bondi accretion onto the host sink (TEST ONLY)

One SUB2 grid around a sink in a uniform medium at rest, run through the RAMSES path
(`sub2_init`, `sub2_coarse`, `sub2_fine`) with a live boundary (`livebc2`/`livebc3`):
the RAMSES stub holds the ambient gas (rho_inf, c_inf) and the potential of the sink as a
point mass at the cell centres, so the ghosts feed the grid as a reservoir at r = L/2.
The sink accretes with `sub2_accretion = 'bondi'` (`sub2_accrete`).

- `t10_rbondi`: Bondi radius G M / c_inf^2 in units of the grid box L (sets the sink mass)
- `t10_rhoinf`, `t10_cinf`, `t10_gamma` (1.001: nearly isothermal, lambda = e^1.5/4)
- `t10_tend` (in t_B = r_B/c_inf), `t10_nout`, `t10_nfine` (sub2_fine calls per output)

Outputs: `<tag>_N<N>.hist` (rate, accreted mass, kernel averages per output) and
`<tag>_N<N>.prof` (final spherical profile). Analysis: `note/study_test10/scripts/ana_t10.py`.

```
make                      # -> t10_run_omp
./t10_run_omp bondi.nml
```
