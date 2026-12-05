#############################################################################
# test4_livebc: ghost potential of the live boundary (livebc1, 2, 3) (TEST ONLY)
#   CORE list is read from ../../Makefile (same files, same order);
#   RAMSES stand-ins, the test setup and the analytic fields come from stub.f90
#   of this folder.
#   Own build directory (module files of stub.f90 must not mix with test/ramses_stub.f90).
#
# Usage (in this folder):
#   make                        # MPI=0, OPENMP=1  -> t4l_solve_omp
#   make OPENMP=0 / DEBUG=1 / MPI=1
#   (macOS: conda activate subsub; SDK link flags are set automatically)
#   make clean
#############################################################################
MPI        = 0
OPENMP     = 1
DEBUG      = 0
F90_SERIAL = gfortran
F90_MPI    = mpif90
# Extra link flags (macOS SDK, see ../../Makefile)
LDFLAGS    =
ifeq ($(shell uname -s),Darwin)
MACOS_SDK := $(shell xcrun --show-sdk-path 2>/dev/null)
ifneq ($(MACOS_SDK),)
LDFLAGS    = -L$(MACOS_SDK)/usr/lib -F$(MACOS_SDK)/System/Library/Frameworks
endif
endif

SUBMOD     = ../..
RAMSES_DIR = ../../..
BUILDDIR   = build
#############################################################################
DEFINES =
CEXEC   =
ifeq ($(MPI),1)
F90 = $(F90_MPI)
CEXEC += _mpi
else
F90 = $(F90_SERIAL)
DEFINES += -DWITHOUTMPI
endif
ifeq ($(OPENMP),1)
OMPFLAG = -fopenmp
CEXEC += _omp
endif
ifeq ($(DEBUG),1)
F90FLAGS = -frecord-marker=4 -ffree-line-length-none -fbacktrace -g -O0 \
           -fbounds-check -Wuninitialized -Wall $(OMPFLAG)
FFLAGS   = -x f95-cpp-input -ffpe-trap=zero,overflow,invalid -finit-real=nan $(DEFINES)
CEXEC += _debug
else
F90FLAGS = -frecord-marker=4 -O3 -ffree-line-length-none -g -fbacktrace $(OMPFLAG)
FFLAGS   = -x f95-cpp-input $(DEFINES)
endif
MODFLAG = -J$(BUILDDIR) -I$(BUILDDIR)

EMPTY :=
SPACE := $(EMPTY) $(EMPTY)
CEXEC := $(subst $(SPACE),$(EMPTY),$(CEXEC))
SOLVE_EXEC = t4l_solve$(CEXEC)
MOVE_EXEC  = t4l_move$(CEXEC)
#############################################################################
# CORE files from the main Makefile ("CORE = a.f90 \ b.f90 ...")
CORE := $(addprefix $(SUBMOD)/,$(shell awk '/^CORE[ \t]*=/{f=1} f{for(i=1;i<=NF;i++) if($$i ~ /\.f90$$/) print $$i; if($$0 !~ /\\[ \t]*$$/) f=0}' $(SUBMOD)/Makefile))

SRC = $(RAMSES_DIR)/amr/mpi_mod.f90 stub.f90 $(CORE)
OBJ = $(addprefix $(BUILDDIR)/,$(notdir $(SRC:.f90=.o)))
#############################################################################
all: $(SOLVE_EXEC) $(MOVE_EXEC)

$(SOLVE_EXEC): $(OBJ) $(BUILDDIR)/t4l_solve.o
	$(F90) $(F90FLAGS) $^ -o $@ $(LDFLAGS)

$(MOVE_EXEC): $(OBJ) $(BUILDDIR)/t4l_move.o
	$(F90) $(F90FLAGS) $^ -o $@ $(LDFLAGS)

$(BUILDDIR):
	mkdir -p $@

# Each object depends on its source and on the previous object (modules first)
define OBJ_RULE
$(BUILDDIR)/$(notdir $(1:.f90=.o)): $(1) $(2) | $(BUILDDIR)
	$$(F90) $$(F90FLAGS) $$(FFLAGS) $$(MODFLAG) -c $$< -o $$@
endef
PREV_OBJ :=
$(foreach src,$(SRC),$(eval $(call OBJ_RULE,$(src),$(PREV_OBJ)))$(eval PREV_OBJ := $(BUILDDIR)/$(notdir $(src:.f90=.o))))
$(eval $(call OBJ_RULE,t4l_solve.f90,$(PREV_OBJ)))
$(eval $(call OBJ_RULE,t4l_move.f90,$(PREV_OBJ)))

clean:
	rm -rf $(BUILDDIR) t4l_solve t4l_solve_* t4l_move t4l_move_*

.PHONY: all clean
#############################################################################
