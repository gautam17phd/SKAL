# Simple build without CMake.
#   make                        serial
#   make MPI=1                  MPI build with mpif90 (OpenMPI / MPICH)
#   make LAPACK="-framework Accelerate"            (macOS)
#   make LAPACK="-lopenblas"                       (OpenBLAS provides BLAS + LAPACK)
ifeq ($(origin FC),default)
FC      = gfortran
endif
FC      ?= gfortran
MPIFC   ?= mpif90
FFLAGS  ?= -O3 -ffree-line-length-none
LAPACK  ?= -llapack -lblas

ifeq ($(MPI),1)
  FC := $(MPIFC)
  FFLAGS += -DSKAL_MPI
endif

SRC = src/skal_kinds.f90 src/skal_parallel.F90 src/skal_harmonics.f90 src/skal_skf.f90 \
      src/skal_geometry.f90 src/skal_model.f90 src/skal_response.f90 src/skal_sternheimer.f90 src/skal_dftb.f90 src/skal_md.f90 src/skal_banner.f90 \
      app/skal_main.f90
OBJ = $(patsubst %.F90,build/%.o,$(patsubst %.f90,build/%.o,$(notdir $(SRC))))

bin/skal: $(OBJ)
	@mkdir -p bin
	$(FC) $(FFLAGS) -o $@ $(OBJ) $(LAPACK)

build/%.o: src/%.f90 | build
	$(FC) $(FFLAGS) -Jbuild -c $< -o $@
build/%.o: src/%.F90 | build
	$(FC) $(FFLAGS) -cpp -Jbuild -c $< -o $@
build/%.o: app/%.f90 | build
	$(FC) $(FFLAGS) -Jbuild -c $< -o $@
build:
	@mkdir -p build

# module dependencies
build/skal_parallel.o: build/skal_kinds.o
build/skal_harmonics.o: build/skal_kinds.o
build/skal_skf.o: build/skal_kinds.o
build/skal_geometry.o: build/skal_kinds.o
build/skal_model.o: build/skal_skf.o build/skal_geometry.o build/skal_harmonics.o
build/skal_response.o: build/skal_model.o
build/skal_dftb.o: build/skal_model.o build/skal_parallel.o
build/skal_sternheimer.o: build/skal_response.o
build/skal_md.o: build/skal_dftb.o build/skal_model.o build/skal_parallel.o
build/skal_main.o: build/skal_banner.o build/skal_md.o build/skal_dftb.o build/skal_sternheimer.o build/skal_parallel.o

clean:
	rm -rf build bin

.PHONY: clean
