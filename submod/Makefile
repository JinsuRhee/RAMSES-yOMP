#############################################################################
# Standalone test build for the SUB2 module
#   - CORE files (this directory) are ported to RAMSES unchanged.
#   - TEST files (test/) exist only for this build: RAMSES stubs, test setup,
#     and the wrapper program. RAMSES never compiles them.
#   - Flags / defines follow RAMSES bin/Makefile conventions.
#   - MPI build reuses RAMSES amr/mpi_mod.f90 itself.
#
# Usage:
#   make                       # MPI=1, OPENMP=1 (RAMSES default)
#   make MPI=0                 # -DWITHOUTMPI
#   make MPI=0 OPENMP=0 DEBUG=1
#   make F90_SERIAL=/path/to/gfortran MPI=0
#   (macOS: conda activate subsub; SDK link flags are set automatically)
#   make check-deps            # verify CORE uses only allowed RAMSES modules
#   make clean
#   ./submod_mpi_omp [namelist]   (default namelist: test/sub2_dev.nml)
#############################################################################
# Options
MPI                 = 1
OPENMP              = 1
USE_OLD_MPI_INCLUDE = 0
DEBUG               = 0
EXEC                = submod

# Compilers (override on the command line if needed)
F90_SERIAL = gfortran
F90_MPI    = mpif90
# Extra link flags. macOS (conda gfortran / openmpi, env `subsub`): the SDK
# libraries (-lm) and frameworks (IOKit, for MPI) are not found by default.
# Override on the command line if needed (make LDFLAGS=...).
LDFLAGS    =
ifeq ($(shell uname -s),Darwin)
MACOS_SDK := $(shell xcrun --show-sdk-path 2>/dev/null)
ifneq ($(MACOS_SDK),)
LDFLAGS    = -L$(MACOS_SDK)/usr/lib -F$(MACOS_SDK)/System/Library/Frameworks
endif
endif

# Source locations
RAMSES_DIR = ..
BUILDDIR   = build
#############################################################################
DEFINES =
CEXEC   =

# --- MPI -------------------------------------------------------------------
ifeq ($(MPI),1)
F90 = $(F90_MPI)
CEXEC += _mpi
ifeq ($(USE_OLD_MPI_INCLUDE),1)
DEFINES += -DMPI_OLD
endif
else
F90 = $(F90_SERIAL)
DEFINES += -DWITHOUTMPI
endif

# --- OpenMP ----------------------------------------------------------------
ifeq ($(OPENMP),1)
OMPFLAG = -fopenmp
CEXEC += _omp
endif

# --- Compiler flags (gfortran syntax, same as RAMSES) ----------------------
ifeq ($(DEBUG),1)
F90FLAGS = -frecord-marker=4 -ffree-line-length-none -fbacktrace -g -O0 \
           -fbounds-check -Wuninitialized -Wall $(OMPFLAG)
FFLAGS   = -x f95-cpp-input -ffpe-trap=zero,overflow,invalid -finit-real=nan $(DEFINES)
CEXEC += _debug
else
F90FLAGS = -frecord-marker=4 -O3 -ffree-line-length-none -g -fbacktrace $(OMPFLAG)
FFLAGS   = -x f95-cpp-input $(DEFINES)
endif

# Module files go to BUILDDIR (set per configuration below)

EMPTY :=
SPACE := $(EMPTY) $(EMPTY)
EXEC  := $(subst $(SPACE),$(EMPTY),$(EXEC) $(CEXEC))
# One build directory per configuration (MPI / OpenMP / debug): make tracks only the
# source timestamps, so a shared directory would mix objects built with other flags
BUILDDIR := $(BUILDDIR)$(subst $(SPACE),$(EMPTY),$(CEXEC))
MODFLAG  = -J$(BUILDDIR) -I$(BUILDDIR)
#############################################################################
# Sources, in compile (dependency) order
#
#   CORE : ported to RAMSES unchanged. Must only `use` sub2_* modules,
#          intrinsic modules, or the RAMSES modules listed in RAMSES_MODS.
#          -> add new SUB2 files here, in dependency order.
#   TEST : test only, never ported.
#          ramses_stub  : stand-ins for RAMSES modules used by CORE
#          sub2_modinit : test setup (plays RAMSES read_params/init)
#          submod       : wrapper program
CORE = sub2_parameters.f90 \
       sub2_commons.f90 \
       sub2_comm.f90 \
       sub2_util.f90 \
       sub2_grid.f90 \
       sub2_io.f90 \
       sub2_fine_potential.f90 \
       sub2_godunov.f90 \
       sub2_fine_compute.f90 \
       sub2_fine_active.f90 \
       sub2_fine.f90 \
       sub2_coarse.f90 \
       sub2_init.f90

TEST_STUB = test/ramses_stub.f90
TEST      = test/sub2_modinit.f90 \
            test/submod.f90

SRC = $(RAMSES_DIR)/amr/mpi_mod.f90 $(TEST_STUB) $(CORE) $(TEST)

# RAMSES modules CORE may use (each must be in test/ramses_stub.f90 or
# compiled from RAMSES directly, like mpi_mod)
RAMSES_MODS    = amr_commons pm_commons hydro_commons poisson_commons cooling_module mpi_mod
INTRINSIC_MODS = omp_lib iso_fortran_env iso_c_binding

OBJ = $(addprefix $(BUILDDIR)/,$(notdir $(SRC:.f90=.o)))
#############################################################################
all: check-deps $(EXEC)

$(EXEC): $(OBJ)
	$(F90) $(F90FLAGS) $(OBJ) -o $@ $(LDFLAGS)

$(BUILDDIR):
	mkdir -p $@

# Each object depends on its source and on the previous object in SRC,
# so modules are always built before they are used (just keep SRC ordered).
define OBJ_RULE
$(BUILDDIR)/$(notdir $(1:.f90=.o)): $(1) $(2) | $(BUILDDIR)
	$$(F90) $$(F90FLAGS) $$(FFLAGS) $$(MODFLAG) -c $$< -o $$@
endef
PREV_OBJ :=
$(foreach src,$(SRC),$(eval $(call OBJ_RULE,$(src),$(PREV_OBJ)))$(eval PREV_OBJ := $(BUILDDIR)/$(notdir $(src:.f90=.o))))

# Fail if CORE uses a module that is neither sub2_*, intrinsic, nor in RAMSES_MODS,
# or if CORE defines a RAMSES module (stubs belong in test/)
ALLOWED_RE = $(subst $(SPACE),|,$(strip $(RAMSES_MODS) $(INTRINSIC_MODS)))
RAMSES_RE  = $(subst $(SPACE),|,$(strip $(RAMSES_MODS)))
check-deps:
	@bad=$$(grep -ihoE '^[[:space:]]*use[[:space:]]+[a-z0-9_]+' $(CORE) \
	        | awk '{print tolower($$2)}' | sort -u \
	        | grep -v '^sub2_' | grep -vxE '$(ALLOWED_RE)'); \
	if [ -n "$$bad" ]; then \
	  echo "check-deps: CORE uses module(s) not allowed: $$bad"; \
	  echo "  -> add to RAMSES_MODS (and test/ramses_stub.f90), or remove the dependency"; \
	  exit 1; \
	fi; \
	def=$$(grep -ilE '^[[:space:]]*module[[:space:]]+($(RAMSES_RE))[[:space:]]*$$' $(CORE)); \
	if [ -n "$$def" ]; then \
	  echo "check-deps: RAMSES module defined in CORE file(s): $$def (move to test/)"; \
	  exit 1; \
	fi; \
	echo "check-deps: OK (CORE uses RAMSES modules: $$(grep -ihoE '^[[:space:]]*use[[:space:]]+($(RAMSES_RE))' $(CORE) | awk '{print tolower($$2)}' | sort -u | tr '\n' ' '))"

clean:
	rm -rf build build_*
	rm -f submod submod_*

.PHONY: all clean check-deps
#############################################################################
