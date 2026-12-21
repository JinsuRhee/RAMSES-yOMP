#############################################################################
# SUB2 object lists, in compile (dependency) order.
# Included by bin/Makefile (RAMSES build) and by the standalone test Makefiles
# (sub2test/), so the list exists only here.
#   SUB2_MODOBJ    : Fortran modules (compiled with the RAMSES modules, MODOBJ)
#   SUB2_COREOBJ   : SUB2 core; uses RAMSES only through sub2_comm.f90
#   SUB2_RAMSESOBJ : RAMSES side of the coupling (uses RAMSES modules directly)
# A new core file goes into SUB2_COREOBJ after the files it calls.
#############################################################################
SUB2_MODOBJ    = sub2_parameters.o sub2_commons.o
SUB2_COREOBJ   = sub2_comm.o sub2_util.o sub2_grid.o sub2_io.o sub2_fine_potential.o \
                 sub2_godunov.o sub2_visc.o sub2_fine_compute.o sub2_fine_active.o sub2_df.o sub2_merge.o sub2_fine.o \
                 sub2_coarse.o sub2_init.o
SUB2_RAMSESOBJ = sub2_sink.o
# RAMSES files that use the module sub2_commons (see RAMSES_CHANGES.md)
SUB2_USERS     = amr_step.o output_amr.o godunov_fine.o sink_particle.o star_formation.o
