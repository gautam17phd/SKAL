cmake_minimum_required(VERSION 3.16)
project(SKAL VERSION 0.5.5 LANGUAGES Fortran)

option(SKAL_MPI "Build with MPI (OpenMPI, MPICH, Intel MPI)" ON)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  set(CMAKE_Fortran_FLAGS_RELEASE "-O3 -march=native")
  set(CMAKE_Fortran_FLAGS_DEBUG "-O0 -g -fcheck=all -fbacktrace -Wall")
  add_compile_options(-ffree-line-length-none)
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
  set(CMAKE_Fortran_FLAGS_RELEASE "-O3 -xHost")
endif()

find_package(LAPACK REQUIRED)   # also finds BLAS; Accelerate on macOS, OpenBLAS/MKL elsewhere

set(SKAL_SOURCES
  src/skal_kinds.f90
  src/skal_parallel.F90
  src/skal_harmonics.f90
  src/skal_skf.f90
  src/skal_geometry.f90
  src/skal_model.f90
  src/skal_response.f90
  src/skal_sternheimer.f90
  src/skal_dftb.f90
  src/skal_md.f90
  src/skal_banner.f90
)
add_library(skal_core STATIC ${SKAL_SOURCES})
target_link_libraries(skal_core PUBLIC ${LAPACK_LIBRARIES})
set_target_properties(skal_core PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/modules)
target_include_directories(skal_core PUBLIC ${CMAKE_BINARY_DIR}/modules)

if(SKAL_MPI)
  find_package(MPI REQUIRED COMPONENTS Fortran)
  target_compile_definitions(skal_core PUBLIC SKAL_MPI)
  target_link_libraries(skal_core PUBLIC MPI::MPI_Fortran)
endif()

add_executable(skal app/skal_main.f90)
target_link_libraries(skal PRIVATE skal_core)
install(TARGETS skal RUNTIME DESTINATION bin)
