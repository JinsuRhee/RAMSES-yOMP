# SUB2: changes to the RAMSES-yOMP sources

SUB2 is compiled into RAMSES-yOMP by `bin/Makefile` (no patch folder). This file lists
every change SUB2 makes outside `sub2mod/`, by file and routine, with the reason.

- Base: RAMSES-yOMP commit `eb15b8a` (the last commit before SUBSUB/SUB2).
- Every changed line in the RAMSES sources is marked `! SUB2`.
- With `sub2_on = .false.` (the default, no `&SUB2_PARAMS`) every hook is skipped or
  returns at once. RAMSES then runs as the original, except for the bug fix in
  `average_density`. A 15-step AMR run (ref model of the self-regulation test, 2 ranks
  × 4 threads) gives the same log before and after the merge of the patch folder into
  the core.
- Show the full diff with:

  ```
  git diff eb15b8a -- amr hydro pm bin
  ```

Contents: [the old SUBSUB](#removed-the-old-subsub) · [`bin/Makefile`](#binmakefile) ·
[`amr/adaptive_loop.f90`](#amradaptive_loopf90) · [`amr/amr_step.f90`](#amramr_stepf90) ·
[`amr/output_amr.f90`](#amroutput_amrf90) · [`hydro/godunov_fine.f90`](#hydrogodunov_finef90) ·
[`pm/sink_particle.f90`](#pmsink_particlef90) · [`pm/star_formation.f90`](#pmstar_formationf90) ·
[`sub2mod/sub2_sink.f90`](#sub2modsub2_sinkf90-new-ramses-side) ·
[files left unchanged](#unchanged-on-purpose) · [maintenance](#maintenance)

## Removed: the old SUBSUB

The first prototype (`subsub/`, commits `4665da5`…`e1d4132`) is deleted. SUB2 replaces it.

- **Sources:** the `subsub/` folder (11 files).
- **Hooks put back to the original:**
  - `amr/adaptive_loop.f90`: the `init_subsub` call, and a debug loop with `MPI_BARRIER` and a print in every coarse step.
  - `amr/amr_step.f90`: the `subsub_coarse` and `subsub_fine` calls.
  - `amr/output_amr.f90`: `subsub_backup`.
  - `amr/read_params.f90`: `read_subsub_params`.
  - `amr/update_time.f90`: the deallocations in `clean_stop`.
  - `bin/Makefile`: `subsub_*.o` and `VPATH ../subsub`.
- **Reason:** these hooks ran in every build, and the debug loop slowed every coarse step.

## `bin/Makefile`

| Change | Reason |
|---|---|
| `VPATH` ends with `../sub2mod`; `include ../sub2mod/sub2.mk`; `MODOBJ += $(SUB2_MODOBJ)`; `SUB2OBJ = $(SUB2_COREOBJ) $(SUB2_RAMSESOBJ)` in `AMRLIB` | Builds SUB2 with RAMSES (`cd bin; make`). The modules `sub2_parameters` and `sub2_commons` are compiled with the RAMSES modules, because the RAMSES files below use them. The object lists are kept only in `sub2.mk`, which the standalone tests also read. |
| `sub2_commons.o: sub2_parameters.o` and `$(SUB2_COREOBJ) $(SUB2_RAMSESOBJ) $(SUB2_USERS): sub2_commons.o` | The RAMSES Makefile does not track Fortran module dependencies. After a change of `sub2_commons`, stale objects kept the old type layout and crashed (segmentation fault). Now every user is rebuilt. |
| Pattern rules `%.o: %.f90` (and `%.F`) use `$<` instead of `$^` | Needed for the extra prerequisites above. For the original rules the two are the same, since they have only one prerequisite. |
| Patch Makefiles: `-include $(addsuffix /Makefile,$(subst :, ,$(PATCH)))` replaces the `$(foreach …)` line | The original line never included anything. A patch folder can now add objects, as the test9 patch does with `SUB2OBJ += t9_diag.o`. A patch Makefile must hold variables only: a rule there would become the default goal. |
| gfortran MPI line active, with `-fallow-argument-mismatch`; the Xeon Phi `mpiifort` line commented out | gfortran ≥ 10 rejects the RAMSES MPI calls, which pass buffers of different types, without this flag. The ifort line was the default of the repository before. |
| macOS: `LIBS += -L<sdk>/usr/lib -F<sdk>/System/Library/Frameworks` when `uname` is Darwin | The conda gfortran/OpenMPI on macOS does not find `libm` or the frameworks without these paths. Other systems are unchanged. |

## `amr/adaptive_loop.f90`

`adaptive_loop`
- **Change:** `call sub2_init` after `init_sink` and `create_cloud_from_sink`, before `init_refine_2`.
- **Reason:** this reads `&SUB2_PARAMS`, sets up the task controller and, on restart, reads the grids. It must run after the sinks exist. With `sub2_on = .false.` it returns at once.

## `amr/amr_step.f90`

`amr_step`
- **New module use:** `use sub2_commons, only: sub2_on, sub2_dtcap, sub2_smbh, sub2_lev`.
- **Changes:** all calls are made only with `sub2_on`. Except for `sub2_coarse`, they are made only at `ilevel == sub2_lev`, the SUB2 level: the deepest level that exists (`sub2_level_update`, every coarse step; `nlevelmax` once it is refined to, lower while cosmological levels are not open yet or with `nlevelsheld`).

| Where | Call | Reason |
|---|---|---|
| `levelmin`, after `create_sink` | `sub2_coarse()` | Creates and removes the sink grids, balances the load over the ranks, writes snapshots (`sub2_foutput`). It runs after `create_sink`, so new sinks get a grid in the same coarse step. |
| Start of the step, before the first gravity half kick | `sub2_src(merge(0,1,poisson.and.hydro))` | Gives the grids the sources RAMSES added to the covered cells since the last mark (star formation, `AGN_feedback`, `create_sink`, …). `sub2_src` compares each covered cell with its mark. Without this, the restriction would erase those sources. With gravity, no new mark is set (0): the change made by the kick that follows is left out, because the grid computes its own gravity. |
| Around the mechanical feedback of stars | `sub2_src(1)` before, `sub2_src(0)` after | Marks the cells before the feedback and gives its change to the grids. The gravity kicks are left out. |
| After the second gravity half kick | `sub2_src(1)` | New mark. The sources from here to `sub2_fine` (Bondi accretion and others) are given to the grids by `sub2_src(3)`. |
| After `newdt_fine` | `dtnew(ilevel) = min(dtnew(ilevel), sub2_dtcap)` | Time-step limit from the grids (`sub2_nsub_cap`). A grid needs at most `sub2_nsub_cap` sub-steps per fine step. |
| Before `godunov_fine` (timer `sub2 - fine`) | `sub2_src(3)`, `sub2_fine(dtnew(ilevel))`, `sub2_sync_flag` | Advances every grid by the fine step, then lists the cells whose face fluxes `godfine1` must keep for the transport exchange. It runs before `godunov_fine`, because `uold` is at `t^n` there: the ghosts see the start of the step. |
| After `set_uold` | `sub2_sync_cells`, `sub2_sink_update` | Transport exchange: the RAMSES cells next to the grid face get the flux SUB2 computed (active mode). Then the mass the grids accreted is taken from the cells, the sinks are updated, and the feedback is added to the cells. The SUB2 dynamical friction of the hosts (`sub2_dfdv`) is added to `vsink` and the cloud here. |
| After `cooling_fine` | `sub2_restrict`, `sub2_src(2)` | The covered cells take the mean state of the grid (restriction, `sub2_restrict`). It runs after the cooling of RAMSES, because the grids cool themselves. Then the covered cells get a new mark, summed over the ranks, because of load balancing. |
| Sink accretion, before `grow_bondi` / `grow_jeans` | `if(sub2_on) call sub2_grow(ilevel)` | Rates, Eddington rate and spin of the SMBH sinks of SUB2, which the RAMSES accretion routines skip; works with any `bondi`. |
| `bondi_hoyle` (end of `amr_step`, and in `create_sink`) | called only when `bondi` (as without SUB2), then `if(sub2_on) call sub2_set_jsink` | `jsink` of the SMBH sinks of SUB2 (spin alignment, jet axis, outputs) is the angular momentum of the gas they accreted since the start of the coarse step (`acc_jg` summed in `sub2_acc_apply`, handed over as `sub2_accjg`), as RAMSES `jsink` is that of the gas of the accretion cloud; so `bondi_hoyle` is not needed for them. `create_sink` zeroes `jsink` only of the other sinks; `sub2_set_jsink` overwrites what `bondi_hoyle` gives the SUB2 sinks when `bondi = .true.`. |
| Sink drag (`bondi`/`maximum_accretion`) | `if (drag_part .and. .not. (sub2_on .and. sub2_smbh)) call get_drag_part(ilevel)` | With SUB2 the dynamical friction from stars and dark matter is computed by SUB2 (`sub2_df`, applied in `sub2_sink_update` and in the nbody orbits); the RAMSES drag is not used. This call is skipped whenever SUB2 takes the SMBH sinks (`sub2_on` and `sub2_smbh`), not only at `nlevelmax`. |

## `amr/output_amr.f90`

`dump_all`
- **Change:** `if(sub2_on) call sub2_restart_write(filedir, nchar)`.
- **Reason:** writes the grids (with their accretion and feedback state) and the replicated state (task controller, pending transfers, satellites) into every RAMSES output, as restart files.

## `hydro/godunov_fine.f90`

`godfine1`
- **Change:** at `sub2_lev`, a binary search of `ind_grid` in `sub2_rgrid`. For the listed cells, the face fluxes (times the cell volume) are copied to `sub2_rflux`.
- **Reason:** the transport exchange (`sub2_active`) needs the RAMSES flux through the cells the grid covers, so that the exchange can replace it with the SUB2 flux. With no grid, `sub2_nrgrid = 0` and the block is skipped.

## `pm/sink_particle.f90`

| Routine | Change | Reason |
|---|---|---|
| `make_sink` | No new sink in a cell a grid covers: `sub2_covered`. | That gas belongs to the grid, and a sink there would be a second sink inside the grid. |
| `average_density` | **Bug fix:** `ivar_refine <= 0` is tested before `uold(:,ivar_refine)` is read (variable `okref`). | Fortran may evaluate both operands of `.or.`. With the default `ivar_refine = -1`, every Bondi run without `&REFINE_PARAMS` read `uold(:,-1)` and crashed. This applies with or without SUB2 and should be reported upstream. |
| `grow_bondi`, `grow_jeans` | The cloud particles of an SMBH sink of SUB2 (`sub2_sink_role`) are skipped, and `grow_bondi` computes no rate for it. | SUB2 does its accretion; `sub2_grow` (called before, whatever `bondi` is) sets its rates and spin. |
| `accrete_bondi` | For an SMBH sink of SUB2 (`sub2_sink_role`), `acc_mass = 0`, the sink mass and momentum are not updated here, and the RAMSES gas drag (`drag`) is not applied (a guard only: `grow_bondi` no longer passes its clouds). | `accrete_sub2` (in `sub2_sink.f90`) takes the mass SUB2 removed from the cells it was in. Accreting here as well would count the mass twice. With `sub2_accretion = 'none'` the sink does not accrete at all. |
| `AGN_feedback` | An SMBH sink of SUB2 (`sub2_sink_role`) is skipped (`sub2_skip`): no blast, and `EsaveAGN = 0`. When every sink is one, the routine returns after the `sinkprops` and drag outputs, with only the bookkeeping (`dMsmbh`, `Esave`, `Efeed`, `dMBH_coarse`, `dMEd_coarse` set to 0). | With `sub2_smbh` the AGN feedback of these sinks is done inside the grid only (`sub2_feedback`), and `feedback_sub2` adds it to the RAMSES cells; with `sub2_accretion = 'none'` there is none. The early return saves `average_AGN`, `AGN_blast` and the virtual-boundary updates of every level. |
| `create_sink` | With `sub2_on`, calls `sub2_nbody_fixsink` after `update_sink_position_velocity`. | `sub2_merge = 'nbody'`: the satellite cloud follows the SUB2 orbit, not the RAMSES one. |
| `merge_sink` | With `sub2_on` and `sub2_merge /= 'ramses'`, its own criterion (`rmerge dx_min`, `vrel_merge`) is off: two sinks merge when they have the same root (`sub2_merge_root`), i.e. when SUB2 absorbed one into the other during the coarse step (`sub2_merge_check`). The root keeps its id, age and position; mass, momentum, spin, `dMsmbh` and `Esave` are combined as before. | Sinks move at every fine step, so SUB2 checks the pairs there: grids must not overlap (they would hold the same gas twice), and the main grid must not jump to the centre of mass. |

## `pm/star_formation.f90`

`starform2`
- **Change:** no star forms in a cell a grid covers (`sub2_covered`).
- **Reason:** the grid holds that gas. A star would take mass from the cell that the restriction then puts back from the grid.

## `sub2mod/sub2_sink.f90` (new, RAMSES side)

These are the RAMSES-side routines of the coupling. Unlike the core, they use the RAMSES modules directly. The core reaches RAMSES only through `sub2_comm.f90`.

| Routine | Called from | Does |
|---|---|---|
| `sub2_sink_role` (sub2_comm.f90) | `sub2_grow`, `grow_bondi`, `grow_jeans`, `accrete_bondi`, `AGN_feedback`, `sub2_coarse` | Role of a sink for SUB2: none (RAMSES as without SUB2), SMBH sink of SUB2 (`sub2_smbh`: accretion, AGN feedback, DF and mergers by SUB2; RAMSES moves it), star-formation sink of SUB2 (`sub2_star`, no such sinks yet). |
| `sub2_has_grid`, `sub2_grid_mdot`, `sub2_acc_entry` | `sink_particle.f90` | Tell whether a sink accretes in a grid, and its rate. A sink absorbed in this coarse step (`sub2_absorbed`) counts as having a grid with rate 0: no RAMSES accretion or AGN feedback until it is merged. |
| `sub2_merge_root`, `sub2_absorbed` | `merge_sink`, `sub2_has_grid` | The sink that absorbed a sink in this coarse step (SUB2 mergers). |
| `sub2_is_sat` | `sub2_has_grid`, `sub2_grid_mdot` | `sub2_merge = 'nbody'`: the sink is a satellite whose orbit SUB2 integrates. It has no grid; inside the host box it accretes and feeds back with the host model (outside: neither). |
| `sub2_nbody_fixsink` | `create_sink` | After `update_sink_position_velocity` (which takes the RAMSES cloud mean), puts each satellite back on its SUB2 orbit, so that `create_cloud_from_sink` re-creates its cloud there. |
| `sub2_setsink` (`sub2_comm.f90`) | `sub2_nbody_step` | Writes the SUB2 position and velocity of a satellite into `xsink`, `vsink` at every fine step. |
| `sub2_spin_mass` | `sub2_grow` | Black-hole mass gained through the grids, for `growspin`. |
| `sub2_grow` | `amr_step`, before `grow_bondi` / `grow_jeans` | For the SMBH sinks of SUB2, once per fine step at `sub2_lev`: `dMBHoverdt` = SUB2 rate (`sub2_grid_mdot`), `dMEdoverdt` (Eddington, efficiency of the spin or 0.1), `dMEd_coarse`, and `growspin` with the mass SUB2 gave them. Independent of `bondi`. |
| `sub2_sync_flag`, `sub2_sync_cells`, `pair_cells`, `sub2_sync_entry` | `amr_step` | Transport exchange through the RAMSES faces the grids cross. |
| `sub2_sink_update`, `accrete_sub2`, `feedback_sub2` | `amr_step` | Accretion taken from the cells, sinks updated, feedback added to the cells. |
| `sub2_restrict`, `sub2_src` | `amr_step` | Restriction (a cell two grids cover in parts takes both changes from the same state); the RAMSES sources in covered cells go to the grids. |
| `sub2_covered` | `make_sink`, `starform2` | Whether a cell overlaps a grid box. |

## Unchanged on purpose

These files are the original again: `amr/read_params.f90` (`sub2_init` reads `&SUB2_PARAMS` itself), `amr/update_time.f90`, `poisson/*`, `pm/feedback*`, and the cooling sources.

The RAMSES routines that SUB2 calls (`solve_cooling`, `get_cell_index`, …) are reached only through `sub2mod/sub2_comm.f90`.

## Maintenance

- Merging upstream RAMSES-yOMP: only the files above can conflict. Find the hooks with:

  ```
  grep -n "SUB2" amr/*.f90 hydro/*.f90 pm/*.f90
  ```

- New RAMSES file that uses `sub2_commons`: add its object to `SUB2_USERS` in `sub2mod/sub2.mk`.
- New core file: add it to `SUB2_COREOBJ` in `sub2mod/sub2.mk`, after the files it calls.
