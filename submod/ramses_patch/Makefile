#############################################################################
# SUB2 (submod) patch for RAMSES-yOMP. Use with PATCH = <path>/submod/ramses_patch
# and include this file in bin/Makefile ("include <path>/submod/ramses_patch/Makefile"
# after "# Patch objects": the -sinclude line of this RAMSES version does not work).
#
# Adds the SUB2 core (modules sub2_parameters, sub2_commons before the AMR objects
# that use them; the other core files in AMRLIB) and removes the old SUBSUB
# (subsub/, which SUB2 replaces; its sources do not build any more).
#
# Patched RAMSES files in this folder (lines marked "SUB2 (submod)"):
#   adaptive_loop.f90 : call sub2_init           after init_sink / create_cloud_from_sink
#   amr_step.f90      : call sub2_coarse         at levelmin, after create_sink
#                       call sub2_src          around the gravity kicks, after sub2_restrict
#                                              and before sub2_fine (sources in covered cells)
#                       call sub2_fine(dtnew)    at ilevel == nlevelmax, before godunov_fine,
#                       call sub2_sync_flag      right after it,
#                       call sub2_sync_cells, sub2_sink_update after set_uold (sub2_sink.f90)
#   output_amr.f90    : call sub2_restart_write  in dump_all
#   read_params.f90, update_time.f90 : old SUBSUB calls removed
#   sink_particle.f90 : copy of pm/sink_particle.f90 at RAMSES-yOMP commit 4f44c55
#                       (last change of that file); calls into sub2_sink.f90 only:
#                       grow_bondi    rate of a sink with a grid from SUB2
#                                     (sub2_has_grid, sub2_grid_mdot), and the mass it
#                                     gained through SUB2 for growspin (sub2_spin_mass)
#                       accrete_bondi no accretion for it (drag kept)
#                       AGN_feedback  no blast for it (feedback inside the grid)
#                       average_density: ivar_refine bug fix
#                       make_sink     no new sink in a cell a grid covers (sub2_covered)
#   star_formation.f90 : copy of pm/star_formation.f90 at commit d4ed5fa; starform2
#                       forms no star in a cell a grid covers (sub2_covered)
#   sub2_sink.f90     : new, the RAMSES side of the coupling: sub2_has_grid,
#                       sub2_grid_mdot, sub2_spin_mass; sub2_sync_flag/sub2_sync_cells
#                       (sub2_active: transport exchange through the RAMSES faces crossed
#                       by the grids); sub2_sink_update (after sub2_sync_cells): accretion
#                       taken from the cells (accrete_sub2), sinks updated, AGN feedback
#                       added to the cells (feedback_sub2)
#                       sub2_restrict, sub2_src (sources of RAMSES in the covered cells
#                       to the grids), sub2_covered
#   godunov_fine.f90  : copy of hydro/godunov_fine.f90 at commit 4fd7606; godfine1
#                       stores the face fluxes of the cells of the exchange
#############################################################################
# NOTE: the RAMSES Makefile does not track module dependencies. After a change of
# sub2_parameters.f90 or sub2_commons.f90, delete sub2_*.o, sub2_*.mod and the objects
# of the patched files (amr_step.o, adaptive_loop.o, output_amr.o, sink_particle.o,
# godunov_fine.o, star_formation.o; sub2_sink.o is a sub2_*.o)
# before make.
SUB2DIR := $(abspath $(dir $(lastword $(MAKEFILE_LIST)))..)
VPATH := $(VPATH):$(SUB2DIR)
MODOBJ := $(filter-out subsub_parameters.o subsub_commons.o, $(MODOBJ)) sub2_parameters.o sub2_commons.o
SUBSUBOBJ = sub2_comm.o sub2_util.o sub2_grid.o sub2_io.o sub2_fine_potential.o sub2_godunov.o \
            sub2_fine_compute.o sub2_fine_active.o sub2_fine.o sub2_coarse.o sub2_init.o sub2_sink.o
