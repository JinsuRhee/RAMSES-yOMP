# SUB2 (SUB²GRID)

SUB2 puts a uniform sub-grid around each sink particle of RAMSES-yOMP and runs its own
hydrodynamics with self-gravity, sub-cycled within the finest RAMSES step. The grid
does the accretion onto the black hole and the AGN feedback, and returns mass,
momentum and energy to the RAMSES cells conservatively.

Documentation: the manual, `note/subsub.tex` (Implementation and Tests sections).

## Files

| File | Role |
|---|---|
| `sub2_parameters.f90`, `sub2_commons.f90` | Modules: namelist `&SUB2_PARAMS`, grid type, shared state |
| `sub2_comm.f90` | The only interface of the core to RAMSES: units, sinks, boundary cells, cooling, MPI |
| `sub2_init.f90` | `sub2_init`: namelist, checks, restart read |
| `sub2_coarse.f90` | `sub2_coarse`: create and remove grids, load balance, snapshots |
| `sub2_fine.f90`, `sub2_fine_compute.f90`, `sub2_fine_potential.f90`, `sub2_godunov.f90` | `sub2_fine`: boundary conditions, Poisson, hydro, sub-cycling, accretion, feedback, cooling |
| `sub2_fine_active.f90` | Active mode: hand-over to RAMSES, transport exchange, sources |
| `sub2_grid.f90`, `sub2_util.f90`, `sub2_io.f90` | Grid set-up, utilities, restart files and snapshots |
| `sub2_sink.f90` | RAMSES side of the coupling (uses RAMSES modules directly) |
| `sub2.mk` | Object lists, included by `bin/Makefile` and by the standalone tests |
| `RAMSES_CHANGES.md` | Every change to the RAMSES sources, by file and routine, with the reason |
| `TODO.md` | Open items |
| `utils/sub2_snap.py` | Reader of the grid snapshots (`sub2_foutput`) |

The core files (all except `sub2_sink.f90`) use RAMSES only through `sub2_comm.f90`, so
the same files build in the standalone tests.

## Build and run

```
cd bin
make          # -> ramses_refmask_omp_qhil3d
```

- SUB2 is always compiled in. It is off unless the namelist has `&SUB2_PARAMS` with
  `sub2_on = .true.`
- A change of `sub2_parameters.f90` or `sub2_commons.f90` rebuilds every object that
  uses them (dependency rules at the end of `bin/Makefile`).
- Compiler: gfortran ≥ 10 with `mpif90` (`-fallow-argument-mismatch` is set). On macOS
  the SDK paths are added automatically.
- Run time:
  - `ulimit -s unlimited` (or 65520) and `OMP_STACKSIZE=512M`, because `godfine1` uses
    large automatic arrays;
  - the sinks of RAMSES-yOMP need `poisson = .true.`;
  - SUB2 requires `sink_refine = .true.` with `m_refine` set.

## Tests

The tests are outside this repository, in `../sub2test/` (next to `RAMSES-yOMP/`):

- `Makefile`: standalone driver of the core with RAMSES stubs;
- `test1_gravity` … `test10_bondi`: standalone tests, each with its own `Makefile`;
- `test9_ramses`: RAMSES + SUB2 with a test patch (`build.sh`, `run_t9.sh`), and the
  self-regulation runs (`reg/`, cluster jobs in `reg/cluster/`).

Set `RAMSES_DIR` if RAMSES-yOMP is elsewhere.
