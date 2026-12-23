cmake_minimum_required(VERSION 3.24)

project(coaster CXX C)

include(GNUInstallDirs)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(COASTER_ENABLE_MPI "Enable MPI across AMReX/ERF/REMORA" ON)
option(COASTER_ENABLE_OPENMP "Enable OpenMP across AMReX/ERF/REMORA" OFF)
option(COASTER_ENABLE_TESTS "Enable top-level tests" OFF)
option(COASTER_ENABLE_WW3
       "Couple ERF to WaveWatch III: COASTER then runs as one program of an MPMD pair with WW3"
       OFF)
if(COASTER_ENABLE_WW3 AND NOT COASTER_ENABLE_MPI)
  message(FATAL_ERROR "COASTER_ENABLE_WW3 needs COASTER_ENABLE_MPI: WW3 is a separate MPI program")
endif()
set(COASTER_GPU_BACKEND NONE CACHE STRING "GPU backend for AMReX, ERF, REMORA and the driver")
set_property(CACHE COASTER_GPU_BACKEND PROPERTY STRINGS NONE CUDA)
if(COASTER_GPU_BACKEND STREQUAL "CUDA")
  enable_language(CUDA)
  # nvcc compiles the CUDA sources (all of AMReX, ERF, REMORA and the driver),
  # and unlike the Cray CC wrapper it does not add the Cray PE include paths, so
  # <mpi.h>, NetCDF and PNetCDF headers are not found. ERF's Cray auto-fix adds
  # them only when ERF_ENABLE_RRTMGP is also on (CrayDetection.cmake, "Fix 1"),
  # and this build forces RRTMGP off below, so add them here. They are compile
  # options rather than CMAKE_CUDA_FLAGS so that reconfiguring does not append
  # them to the cache again; every add_subdirectory() below inherits them.
  get_filename_component(_coaster_cxx_name "${CMAKE_CXX_COMPILER}" NAME)
  if(_coaster_cxx_name STREQUAL "CC" AND DEFINED ENV{CRAYPE_VERSION})
    execute_process(
      COMMAND ${CMAKE_CXX_COMPILER} --cray-print-opts=cflags
      OUTPUT_VARIABLE _coaster_cray_cflags
      OUTPUT_STRIP_TRAILING_WHITESPACE
      RESULT_VARIABLE _coaster_cray_cflags_result
      ERROR_QUIET)
    if(_coaster_cray_cflags_result EQUAL 0 AND _coaster_cray_cflags)
      separate_arguments(_coaster_cray_cflags UNIX_COMMAND "${_coaster_cray_cflags}")
      list(TRANSFORM _coaster_cray_cflags PREPEND "$<$<COMPILE_LANGUAGE:CUDA>:")
      list(TRANSFORM _coaster_cray_cflags APPEND ">")
      add_compile_options(${_coaster_cray_cflags})
      message(STATUS "Added the Cray PE include paths (CC --cray-print-opts=cflags) to CUDA compiles")
    else()
      message(WARNING "CC --cray-print-opts=cflags failed; nvcc may not find <mpi.h>. "
                      "Pass -DCMAKE_CUDA_FLAGS=\"$(CC --cray-print-opts=cflags)\".")
    endif()
  endif()
elseif(NOT COASTER_GPU_BACKEND STREQUAL "NONE")
  message(FATAL_ERROR "COASTER_GPU_BACKEND=${COASTER_GPU_BACKEND}: only NONE and CUDA are wired up")
endif()
set(_coaster_enable_fcompare_default OFF)
if(COASTER_ENABLE_TESTS)
  set(_coaster_enable_fcompare_default ON)
endif()
option(COASTER_ENABLE_FCOMPARE
       "Enable fcompare build for top-level regression tests"
       ${_coaster_enable_fcompare_default})
set(COASTER_TEST_FCOMPARE_RTOL "2.0e-10" CACHE STRING
    "Relative tolerance for top-level ERF fcompare-based regression checks")
set(COASTER_TEST_FCOMPARE_ATOL "2.0e-10" CACHE STRING
    "Absolute tolerance for top-level ERF fcompare-based regression checks")
set(COASTER_RRTMGP_DIR "" CACHE PATH
    "RRTMGP coefficient data directory for the regression tests; empty runs them with radiation off")
# Rank counts swept by the upwelling parallel tests. Each entry multiplies the
# suite by two tests per case/mode/variant, and each test writes a full plotfile
# set, so this is the main lever on both CI wall clock and CI disk. A
# GitHub-hosted runner has four cores; 6 and 8 oversubscribe it, which is slow
# and is the concurrency hazard b9c1ce8 describes. ERF makes the same choice
# from the other direction (ERF_PARALLEL_TEST_NRANKS defaults to '1;2;4' and
# oversubscription is opt-in). Pass "2;4;6;8" to restore the full sweep.
set(COASTER_PARALLEL_TEST_NRANKS "2;4" CACHE STRING
    "Semicolon-separated MPI rank counts for the upwelling parallel tests")
message(STATUS "COASTER symbol policy: prefixed (fixed)")

set(AMReX_SPACEDIM 3 CACHE STRING "" FORCE)
set(AMReX_MPI ${COASTER_ENABLE_MPI} CACHE BOOL "" FORCE)
set(AMReX_OMP ${COASTER_ENABLE_OPENMP} CACHE BOOL "" FORCE)
set(AMReX_PRECISION DOUBLE CACHE STRING "" FORCE)
set(AMReX_EB ON CACHE BOOL "" FORCE)
set(AMReX_FORTRAN OFF CACHE BOOL "" FORCE)
set(AMReX_FORTRAN_INTERFACES OFF CACHE BOOL "" FORCE)
set(AMReX_AMRDATA OFF CACHE BOOL "" FORCE)
set(AMReX_PARTICLES ON CACHE BOOL "" FORCE)
set(AMReX_LINEAR_SOLVERS ON CACHE BOOL "" FORCE)
set(AMReX_PLOTFILE_TOOLS ${COASTER_ENABLE_FCOMPARE} CACHE BOOL "" FORCE)
set(AMReX_INSTALL OFF CACHE BOOL "" FORCE)
set(AMReX_ENABLE_TESTS OFF CACHE BOOL "" FORCE)
set(AMReX_ASSERTIONS ON CACHE BOOL "" FORCE)
set(AMReX_FPE OFF CACHE BOOL "" FORCE)
# ERF/REMORA_ENABLE_TINY_PROFILE below only reach AMReX when they build it
# themselves; this build owns AMReX, so it has to be set here.
set(AMReX_TINY_PROFILE ON CACHE BOOL "" FORCE)
# This build owns AMReX, so its backend follows ours. Pick the GPU with
# CMAKE_CUDA_ARCHITECTURES (80 for Perlmutter's A100s).
set(AMReX_GPU_BACKEND ${COASTER_GPU_BACKEND} CACHE STRING "" FORCE)
set(_coaster_cuda OFF)
if(COASTER_GPU_BACKEND STREQUAL "CUDA")
  set(_coaster_cuda ON)
  set(CMAKE_CUDA_STANDARD 17)
  set(CMAKE_CUDA_STANDARD_REQUIRED ON)
endif()
set(ERF_ENABLE_HIP OFF CACHE BOOL "" FORCE)
set(ERF_ENABLE_SYCL OFF CACHE BOOL "" FORCE)
message(STATUS "Coupled GPU backend: ${COASTER_GPU_BACKEND}; precision: DOUBLE")

# RRTMGP radiation uses ERF's AMReX backend, which ERF builds whenever NetCDF is
# on. ERF_ENABLE_RRTMGP would add only the Kokkos backend and Kokkos itself.
set(ERF_ENABLE_RRTMGP OFF CACHE BOOL "" FORCE)
option(ERF_ENABLE_NETCDF "Enable NETCDF" ON)
option(REMORA_ENABLE_PNETCDF "Enable REMORA PNetCDF IO" ON)

add_subdirectory(Submodules/amrex amrex-build)
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/Submodules/amrex/Tools/CMake")
unset(AMReX_DIR CACHE)

set(BUILD_SHARED_LIBS OFF CACHE BOOL "" FORCE)

set(ERF_DIM 3 CACHE STRING "" FORCE)
set(ERF_USE_INTERNAL_AMREX OFF CACHE BOOL "" FORCE)
set(ERF_ENABLE_MPI ${COASTER_ENABLE_MPI} CACHE BOOL "" FORCE)
set(ERF_ENABLE_OPENMP ${COASTER_ENABLE_OPENMP} CACHE BOOL "" FORCE)
set(ERF_ENABLE_TESTS OFF CACHE BOOL "" FORCE)
set(ERF_ENABLE_DOCUMENTATION OFF CACHE BOOL "" FORCE)
set(ERF_ENABLE_HDF5 OFF CACHE BOOL "" FORCE)
set(ERF_ENABLE_PARTICLES OFF CACHE BOOL "" FORCE)
set(ERF_ENABLE_FCOMPARE ${COASTER_ENABLE_FCOMPARE} CACHE BOOL "" FORCE)
set(ERF_PRECISION DOUBLE CACHE STRING "" FORCE)
set(ERF_BUILD_LIBRARY_ONLY ON CACHE BOOL "" FORCE)
set(ERF_ENABLE_MULTIBLOCK ON CACHE BOOL "" FORCE)
set(ERF_ENABLE_TINY_PROFILE ON CACHE BOOL "" FORCE)
set(ERF_ENABLE_CUDA ${_coaster_cuda} CACHE BOOL "" FORCE)

set(REMORA_DIM 3 CACHE STRING "" FORCE)
set(REMORA_USE_INTERNAL_AMREX OFF CACHE BOOL "" FORCE)
set(REMORA_ENABLE_MPI ${COASTER_ENABLE_MPI} CACHE BOOL "" FORCE)
set(REMORA_ENABLE_OPENMP ${COASTER_ENABLE_OPENMP} CACHE BOOL "" FORCE)
set(REMORA_ENABLE_TESTS OFF CACHE BOOL "" FORCE)
set(REMORA_ENABLE_DOCUMENTATION OFF CACHE BOOL "" FORCE)
set(REMORA_ENABLE_FCOMPARE OFF CACHE BOOL "" FORCE)
set(REMORA_PRECISION DOUBLE CACHE STRING "" FORCE)
set(REMORA_BUILD_EXECUTABLES OFF CACHE BOOL "" FORCE)
set(REMORA_BUILD_LIBRARY_ONLY ON CACHE BOOL "" FORCE)
set(REMORA_ENABLE_TINY_PROFILE ON CACHE BOOL "" FORCE)
set(REMORA_ENABLE_CUDA ${ERF_ENABLE_CUDA} CACHE BOOL "" FORCE)
set(REMORA_ENABLE_PNETCDF ${REMORA_ENABLE_PNETCDF} CACHE BOOL "" FORCE)

option(ERF_ENABLE_PNETCDF "Enable PNETCDF" ON)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/Submodules/ERF/CMake")
add_subdirectory(Submodules/ERF erf-build)
add_subdirectory(Submodules/REMORA remora-build)

if(COASTER_ENABLE_FCOMPARE)
  if(WIN32)
    set(FCOMPARE_EXE
        "${CMAKE_BINARY_DIR}/amrex-build/Tools/Plotfile/*/amrex_fcompare.exe"
        CACHE STRING "Path to fcompare executable for regression tests" FORCE)
  else()
    set(FCOMPARE_EXE
        "${CMAKE_BINARY_DIR}/amrex-build/Tools/Plotfile/amrex_fcompare"
        CACHE STRING "Path to fcompare executable for regression tests" FORCE)
  endif()
  message(STATUS "Top-level fcompare executable: ${FCOMPARE_EXE}")

  # Built alongside fcompare by the same AMReX Plotfile target. Used where a
  # check needs a field's range rather than a comparison against a reference.
  if(WIN32)
    set(FEXTREMA_EXE
        "${CMAKE_BINARY_DIR}/amrex-build/Tools/Plotfile/*/amrex_fextrema.exe"
        CACHE STRING "Path to fextrema executable for regression tests" FORCE)
  else()
    set(FEXTREMA_EXE
        "${CMAKE_BINARY_DIR}/amrex-build/Tools/Plotfile/amrex_fextrema"
        CACHE STRING "Path to fextrema executable for regression tests" FORCE)
  endif()

  # Likewise, for a check that needs the values along a line
  if(WIN32)
    set(FEXTRACT_EXE
        "${CMAKE_BINARY_DIR}/amrex-build/Tools/Plotfile/*/amrex_fextract.exe"
        CACHE STRING "Path to fextract executable for regression tests" FORCE)
  else()
    set(FEXTRACT_EXE
        "${CMAKE_BINARY_DIR}/amrex-build/Tools/Plotfile/amrex_fextract"
        CACHE STRING "Path to fextract executable for regression tests" FORCE)
  endif()
endif()

# Bake the library paths this build linked against into the driver's RPATH.
#
# ERF already does this for its own targets — Submodules/ERF/CMake/SetRpath.cmake,
# included at Submodules/ERF/CMakeLists.txt:688 — but CMAKE_INSTALL_RPATH and
# add_link_options() are both directory-scoped. ERF's copy runs inside the scope
# opened by add_subdirectory(Submodules/ERF) above, which closes before
# coaster is defined here, so none of it reaches this executable. It has
# to be included again in this scope, ahead of add_executable(), because
# BUILD_WITH_INSTALL_RPATH and INSTALL_RPATH are read when the target is created.
#
# Without it the driver carries no RPATH for the Cray PE, and the loader resolves
# libmpi/libmpi_gtl_cuda through /opt/cray/pe/lib64 — the *default* PE version —
# regardless of what `module load` selected. On Perlmutter that silently ignores
# the cray-mpich/9.0.1 and cudatoolkit/12.9 pins in
# Submodules/ERF/Build/machines/perlmutter_erf.profile: the run picks up the
# default cray-mpich, whose GTL wants libcudart.so.13, and dies at startup with
# "libcudart.so.13: cannot open shared object file" against the 12.9 that is
# actually loaded. The pins bind at compile time; this is what makes them bind at
# run time too.
#
# The file stands down on its own when CRAY_ADD_RPATH=yes, since the Cray wrappers
# inject RPATH themselves in that case.
include(${CMAKE_CURRENT_SOURCE_DIR}/Submodules/ERF/CMake/SetRpath.cmake)

add_executable(
  coaster
  Source/main.cpp
  Source/CoupledRestartUtils.cpp
  Source/CoasterMBContainer.cpp
  Source/RunERFStandalone.cpp
  Source/RunREMORAStandalone.cpp
)

target_include_directories(
  coaster
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/Source
    ${CMAKE_CURRENT_SOURCE_DIR}/Submodules/ERF/Source
    ${CMAKE_CURRENT_SOURCE_DIR}/Submodules/REMORA/Source
)

target_link_libraries(
  coaster
  PRIVATE
    AMReX::amrex
    erf_api
    remora_api
)

if(COASTER_ENABLE_WW3)
  target_sources(coaster PRIVATE
    Source/CoasterWaveCoupler.cpp
    Source/RunAtmosphereWaves.cpp
  )
  target_compile_definitions(coaster PRIVATE COASTER_USE_WW3)
endif()

# The driver's own sources launch AMReX device lambdas, so they compile as CUDA too.
if(_coaster_cuda)
  setup_target_for_cuda_compilation(coaster)
endif()

install(
  TARGETS coaster
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)

if(COASTER_ENABLE_TESTS AND COASTER_ENABLE_WW3)
  # A WW3 build runs only as one program of an MPMD pair with WW3, so it cannot run the
  # ERF <-> REMORA tests below. Its tests pair it with tests/fake_ww3, which speaks
  # WW3's side of the exchange without WW3 itself.
  enable_testing()
  if(NOT MPIEXEC_EXECUTABLE)
    find_package(MPI REQUIRED COMPONENTS CXX)
  endif()
  add_executable(fake_ww3 tests/fake_ww3.cpp)
  target_link_libraries(fake_ww3 PRIVATE AMReX::amrex)

  set(_ww3_deck ${CMAKE_CURRENT_SOURCE_DIR}/Exec/WW3_ABL/inputs_ERF_WW3)
  # The deck's grid is 41 x 41 and its step 72 s; max_step=2 with an exchange every step
  #    is three exchanges, one at initialization
  set(_ww3_runtime max_step=2 driver.exchange_interval=72 erf.plot_int_1=-1 erf.check_int=-1)

  # coaster_add_ww3_test(<name> <coaster ranks> <fake_ww3 arguments> [COASTER <inputs>...])
  function(coaster_add_ww3_test _name _coaster_nprocs)
    cmake_parse_arguments(PARSE_ARGV 2 _t "" "" "COASTER")
    set(_workdir ${CMAKE_CURRENT_BINARY_DIR}/ww3_tests/${_name})
    file(MAKE_DIRECTORY ${_workdir})
    add_test(
      NAME ${_name}
      COMMAND
        ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 $<TARGET_FILE:fake_ww3> ${_t_UNPARSED_ARGUMENTS}
        : ${MPIEXEC_NUMPROC_FLAG} ${_coaster_nprocs} $<TARGET_FILE:coaster> ${_ww3_deck} ${_ww3_runtime}
          ${_t_COASTER}
      WORKING_DIRECTORY ${_workdir})
  endfunction()

  # The exchange itself: three of them, with the wind gathered from two ranks
  coaster_add_ww3_test(ww3_fake_exchange 2 41 41 3)
  set_tests_properties(ww3_fake_exchange PROPERTIES
    LABELS "ww3"
    PASS_REGULAR_EXPRESSION "2 ERF steps and 3 exchanges"
    FAIL_REGULAR_EXPRESSION "masks of ERF and WW3 disagree;must be the same, cell for cell")
  # An exchange every two steps: four steps are three exchanges
  coaster_add_ww3_test(ww3_fake_exchange_interval 1 43 43 3 ring
    COASTER max_step=4 driver.exchange_interval=144)
  set_tests_properties(ww3_fake_exchange_interval PROPERTIES
    LABELS "ww3"
    PASS_REGULAR_EXPRESSION "4 ERF steps and 3 exchanges"
    FAIL_REGULAR_EXPRESSION "masks of ERF and WW3 disagree;must be the same, cell for cell")
  # An interval that is not a whole number of ERF steps stops the run
  coaster_add_ww3_test(ww3_fake_exchange_interval_not_multiple 1 43 43 3 ring
    COASTER driver.exchange_interval=100)
  set_tests_properties(ww3_fake_exchange_interval_not_multiple PROPERTIES
    LABELS "ww3"
    PASS_REGULAR_EXPRESSION "time must be an integer multiple of dt")
  # A fixed dt over ERF's CFL limit (about 111 s) is lowered, which moves the exchanges
  coaster_add_ww3_test(ww3_fake_exchange_interval_dt_lowered 1 43 43 3 ring
    COASTER erf.fixed_dt=200 driver.exchange_interval=400)
  set_tests_properties(ww3_fake_exchange_interval_dt_lowered PROPERTIES
    LABELS "ww3"
    PASS_REGULAR_EXPRESSION "no longer fall every driver.exchange_interval")
  # A regional WW3 grid: ERF's grid with a ring of boundary points, sent as UNDEF and dropped
  coaster_add_ww3_test(ww3_fake_ring 1 43 43 3 ring)
  set_tests_properties(ww3_fake_ring PROPERTIES
    LABELS "ww3"
    PASS_REGULAR_EXPRESSION "2 ERF steps and 3 exchanges"
    FAIL_REGULAR_EXPRESSION "masks of ERF and WW3 disagree;must be the same, cell for cell")
  # The land point (6,8) of WW3's ringed grid is cell (5,7) of ERF's
  coaster_add_ww3_test(ww3_fake_ring_mask_mismatch 1 43 43 3 ring land 6 8)
  set_tests_properties(ww3_fake_ring_mask_mismatch PROPERTIES
    LABELS "ww3"
    PASS_REGULAR_EXPRESSION "\\(5,7\\) water in ERF, land in WW3")
  # A wave grid that is neither ERF's nor ERF's with a ring stops the run
  coaster_add_ww3_test(ww3_fake_grid_mismatch 1 40 41 3)
  set_tests_properties(ww3_fake_grid_mismatch PROPERTIES
    LABELS "ww3"
    PASS_REGULAR_EXPRESSION "must be the same, cell for cell")
  # A WW3 land point over ERF water stops the run (driver.wave_mask_check = abort)
  coaster_add_ww3_test(ww3_fake_mask_mismatch 1 41 41 3 land 5 7)
  set_tests_properties(ww3_fake_mask_mismatch PROPERTIES
    LABELS "ww3"
    PASS_REGULAR_EXPRESSION "\\(5,7\\) water in ERF, land in WW3")
elseif(COASTER_ENABLE_TESTS)
  enable_testing()
  add_executable(test_coupled_cadence tests/test_coupled_cadence.cpp)
  target_include_directories(test_coupled_cadence PRIVATE Source)
  add_test(NAME coupled_cadence COMMAND test_coupled_cadence)
  set_tests_properties(coupled_cadence PROPERTIES LABELS "cadence")

  function(coaster_add_restart_test _name _input _work_subdir)
    set(options)
    set(oneValueArgs
      ERF_RESTART_SUFFIX
      REMORA_RESTART_SUFFIX
      ERF_COMPARE_SUFFIX
      REMORA_COMPARE_SUFFIX
      EXCHANGE_COMPARE_SUFFIX
      ERF_PLOT_INT
      ERF_CHECK_INT
      REMORA_PLOT_INT
      REMORA_CHECK_INT
      EXCHANGE_PLOT_INT)
    set(multiValueArgs RUNTIME_ARGS)
    cmake_parse_arguments(COASTER "${options}" "${oneValueArgs}" "${multiValueArgs}" ${ARGN})

    list(JOIN COASTER_RUNTIME_ARGS ";" _args_joined)
    add_test(
      NAME ${_name}
      COMMAND
        "${CMAKE_COMMAND}"
        -DCOASTER_EXE=${COASTER_EXE}
        -DCOASTER_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
        -DCOASTER_INPUT_FILE=${_input}
        -DFCOMPARE_EXE=${FCOMPARE_EXE}
        -DCOASTER_TEST_FCOMPARE_RTOL=${COASTER_TEST_FCOMPARE_RTOL}
        -DCOASTER_TEST_FCOMPARE_ATOL=${COASTER_TEST_FCOMPARE_ATOL}
        -DCOASTER_RRTMGP_DIR=${COASTER_RRTMGP_DIR}
        -DCOASTER_WORK_SUBDIR=${_work_subdir}
        -DCOASTER_ERF_RESTART_SUFFIX=${COASTER_ERF_RESTART_SUFFIX}
        -DCOASTER_REMORA_RESTART_SUFFIX=${COASTER_REMORA_RESTART_SUFFIX}
        -DCOASTER_ERF_COMPARE_SUFFIX=${COASTER_ERF_COMPARE_SUFFIX}
        -DCOASTER_REMORA_COMPARE_SUFFIX=${COASTER_REMORA_COMPARE_SUFFIX}
        -DCOASTER_EXCHANGE_COMPARE_SUFFIX=${COASTER_EXCHANGE_COMPARE_SUFFIX}
        -DCOASTER_ERF_PLOT_INT=${COASTER_ERF_PLOT_INT}
        -DCOASTER_ERF_CHECK_INT=${COASTER_ERF_CHECK_INT}
        -DCOASTER_REMORA_PLOT_INT=${COASTER_REMORA_PLOT_INT}
        -DCOASTER_REMORA_CHECK_INT=${COASTER_REMORA_CHECK_INT}
        -DCOASTER_EXCHANGE_PLOT_INT=${COASTER_EXCHANGE_PLOT_INT}
        "-DCOASTER_ARGS=${_args_joined}"
        -P "${COASTER_RESTART_TEST_SCRIPT}"
    )
    set_tests_properties(${_name}
      PROPERTIES
        LABELS "reproducer;restart"
        PROCESSORS 1
    )
  endfunction()

  function(coaster_add_parallel_tests _test_prefix _input _work_subdir_prefix)
    set(options)
    set(oneValueArgs
      ERF_COMPARE_SUFFIX
      REMORA_COMPARE_SUFFIX
      EXCHANGE_COMPARE_SUFFIX
      ERF_PLOT_INT
      REMORA_PLOT_INT
      EXCHANGE_PLOT_INT
      MPI_NPROCS)
    set(multiValueArgs RUNTIME_ARGS)
    cmake_parse_arguments(COASTER "${options}" "${oneValueArgs}" "${multiValueArgs}" ${ARGN})

    list(JOIN COASTER_RUNTIME_ARGS ";" _args_joined)
    add_test(
      NAME ${_test_prefix}_np${COASTER_MPI_NPROCS}_smoke
      COMMAND
        "${CMAKE_COMMAND}"
        -DCOASTER_EXE=${COASTER_EXE}
        -DCOASTER_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
        -DCOASTER_INPUT_FILE=${_input}
        -DCOASTER_RRTMGP_DIR=${COASTER_RRTMGP_DIR}
        -DMPIEXEC_EXECUTABLE=${MPIEXEC_EXECUTABLE}
        -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
        -DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}
        -DCOASTER_WORK_SUBDIR=${_work_subdir_prefix}_smoke
        -DCOASTER_MPI_NPROCS=${COASTER_MPI_NPROCS}
        -DCOASTER_ERF_COMPARE_SUFFIX=${COASTER_ERF_COMPARE_SUFFIX}
        -DCOASTER_REMORA_COMPARE_SUFFIX=${COASTER_REMORA_COMPARE_SUFFIX}
        -DCOASTER_EXCHANGE_COMPARE_SUFFIX=${COASTER_EXCHANGE_COMPARE_SUFFIX}
        -DCOASTER_ERF_PLOT_INT=${COASTER_ERF_PLOT_INT}
        -DCOASTER_REMORA_PLOT_INT=${COASTER_REMORA_PLOT_INT}
        -DCOASTER_EXCHANGE_PLOT_INT=${COASTER_EXCHANGE_PLOT_INT}
        "-DCOASTER_ARGS=${_args_joined}"
        -P "${COASTER_MPI_SMOKE_TEST_SCRIPT}"
    )
    set_tests_properties(${_test_prefix}_np${COASTER_MPI_NPROCS}_smoke
      PROPERTIES
        LABELS "parallel"
        PROCESSORS ${COASTER_MPI_NPROCS}
    )

    add_test(
      NAME ${_test_prefix}_np${COASTER_MPI_NPROCS}_compare_to_np1
      COMMAND
        "${CMAKE_COMMAND}"
        -DCOASTER_EXE=${COASTER_EXE}
        -DCOASTER_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
        -DCOASTER_INPUT_FILE=${_input}
        -DFCOMPARE_EXE=${FCOMPARE_EXE}
        -DCOASTER_TEST_FCOMPARE_RTOL=${COASTER_TEST_FCOMPARE_RTOL}
        -DCOASTER_TEST_FCOMPARE_ATOL=${COASTER_TEST_FCOMPARE_ATOL}
        -DCOASTER_RRTMGP_DIR=${COASTER_RRTMGP_DIR}
        -DMPIEXEC_EXECUTABLE=${MPIEXEC_EXECUTABLE}
        -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
        -DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}
        -DCOASTER_WORK_SUBDIR=${_work_subdir_prefix}_compare
        -DCOASTER_MPI_NPROCS=${COASTER_MPI_NPROCS}
        -DCOASTER_ERF_COMPARE_SUFFIX=${COASTER_ERF_COMPARE_SUFFIX}
        -DCOASTER_REMORA_COMPARE_SUFFIX=${COASTER_REMORA_COMPARE_SUFFIX}
        -DCOASTER_EXCHANGE_COMPARE_SUFFIX=${COASTER_EXCHANGE_COMPARE_SUFFIX}
        -DCOASTER_ERF_PLOT_INT=${COASTER_ERF_PLOT_INT}
        -DCOASTER_REMORA_PLOT_INT=${COASTER_REMORA_PLOT_INT}
        -DCOASTER_EXCHANGE_PLOT_INT=${COASTER_EXCHANGE_PLOT_INT}
        "-DCOASTER_ARGS=${_args_joined}"
        -P "${COASTER_MPI_COMPARE_TEST_SCRIPT}"
    )
    set_tests_properties(${_test_prefix}_np${COASTER_MPI_NPROCS}_compare_to_np1
      PROPERTIES
        LABELS "parallel"
        PROCESSORS ${COASTER_MPI_NPROCS}
    )
  endfunction()

  set(COASTER_EXE "$<TARGET_FILE:coaster>")
  set(COASTER_TEST_SCRIPT "${CMAKE_CURRENT_SOURCE_DIR}/cmake/run_reproducer.cmake")
  set(COASTER_RESTART_TEST_SCRIPT
      "${CMAKE_CURRENT_SOURCE_DIR}/cmake/run_restart_reproducer.cmake")
  set(COASTER_MPI_SMOKE_TEST_SCRIPT
      "${CMAKE_CURRENT_SOURCE_DIR}/cmake/run_mpi_upwelling_smoke.cmake")
  set(COASTER_MPI_COMPARE_TEST_SCRIPT
      "${CMAKE_CURRENT_SOURCE_DIR}/cmake/run_mpi_upwelling_compare.cmake")
  set(COASTER_SST_COVERAGE_TEST_SCRIPT
      "${CMAKE_CURRENT_SOURCE_DIR}/cmake/run_coupled_sst_coverage.cmake")
  set(COASTER_SURFACE_CURRENT_TEST_SCRIPT
      "${CMAKE_CURRENT_SOURCE_DIR}/cmake/run_coupled_surface_current.cmake")
  set(COASTER_LANE_PROVENANCE_TEST_SCRIPT
      "${CMAKE_CURRENT_SOURCE_DIR}/cmake/run_lane_provenance.cmake")
  set(COASTER_NONFINITE_GUARDS_TEST_SCRIPT
      "${CMAKE_CURRENT_SOURCE_DIR}/cmake/run_nonfinite_guards.cmake")

  add_test(
    NAME compile_coaster
    COMMAND
      "${CMAKE_COMMAND}"
      --build "${CMAKE_BINARY_DIR}"
      --target coaster
  )
  # Building relinks coaster every time (the build information is regenerated), so no
  # other test may run meanwhile: one that starts coaster then could find it half written
  set_tests_properties(compile_coaster
    PROPERTIES
      LABELS "compile"
      RUN_SERIAL TRUE
  )

  # Coupled SST must reach ERF only where the ocean grid covers it, and ERF must
  # keep its own lower-boundary value everywhere else. See issue #13.
  add_test(
    NAME reproducer_coupled_sst_coverage
    COMMAND
      "${CMAKE_COMMAND}"
      -DCOASTER_EXE=${COASTER_EXE}
      -DCOASTER_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
      -DCOASTER_INPUT_FILE=Exec/Upwelling/inputs_twoway
      -DFEXTREMA_EXE=${FEXTREMA_EXE}
      -DCOASTER_RRTMGP_DIR=${COASTER_RRTMGP_DIR}
      -DCOASTER_MAX_STEP=2
      -P "${COASTER_SST_COVERAGE_TEST_SCRIPT}"
  )
  set_tests_properties(reproducer_coupled_sst_coverage
    PROPERTIES
      LABELS "reproducer;coupling"
      PROCESSORS 1
  )

  # A refined patch in both solvers: each one's level 1 must receive the coupled fields,
  # also when it appears between exchanges (cmake/run_two_level.cmake)
  if(COASTER_ENABLE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(
      NAME reproducer_two_level
      COMMAND
        "${CMAKE_COMMAND}"
        -DCOASTER_EXE=${COASTER_EXE}
        -DCOASTER_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
        -DMPIEXEC_EXECUTABLE=${MPIEXEC_EXECUTABLE}
        -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
        -DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}
        -DCOASTER_RRTMGP_DIR=${COASTER_RRTMGP_DIR}
        -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/run_two_level.cmake"
    )
    set_tests_properties(reproducer_two_level
      PROPERTIES
        LABELS "reproducer;coupling;amr;parallel"
        PROCESSORS 2
    )
  endif()

  # The driver's average of exchanged fields from a finer level onto the level below. Given
  # exchange plotfiles, the program checks theirs (cmake/run_fine_exchange.cmake)
  add_executable(test_average_down_exchange tests/test_average_down_exchange.cpp)
  target_include_directories(test_average_down_exchange PRIVATE Source)
  target_link_libraries(test_average_down_exchange PRIVATE AMReX::amrex)
  if(_coaster_cuda)
    setup_target_for_cuda_compilation(test_average_down_exchange)
  endif()
  if(COASTER_ENABLE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(NAME average_down_exchange
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
              $<TARGET_FILE:test_average_down_exchange>)
    set_tests_properties(average_down_exchange PROPERTIES
      LABELS "coupling;amr;parallel"
      PROCESSORS 2)
  endif()

  # The same patch with driver.exchange_resolution = finest: each solver's level 1 exchanges
  # with the other's (cmake/run_fine_exchange.cmake)
  if(COASTER_ENABLE_MPI AND MPIEXEC_EXECUTABLE AND FCOMPARE_EXE)
    add_test(
      NAME reproducer_fine_exchange
      COMMAND
        "${CMAKE_COMMAND}"
        -DCOASTER_EXE=${COASTER_EXE}
        -DCOASTER_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
        -DMPIEXEC_EXECUTABLE=${MPIEXEC_EXECUTABLE}
        -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
        -DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}
        -DCOASTER_RRTMGP_DIR=${COASTER_RRTMGP_DIR}
        -DFCOMPARE_EXE=${FCOMPARE_EXE}
        -DAVERAGE_DOWN_EXE=$<TARGET_FILE:test_average_down_exchange>
        -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/run_fine_exchange.cmake"
    )
    set_tests_properties(reproducer_fine_exchange
      PROPERTIES
        LABELS "reproducer;coupling;amr;parallel"
        PROCESSORS 2
    )
  endif()

  # On a cold start with two atmosphere substeps per exchange, the averaged
  # atmos->ocean forcing must equal the atmosphere state after its first
  # substep. See issue #18.
  if(FCOMPARE_EXE)
    add_test(
      NAME reproducer_cold_start_average
      COMMAND
        "${CMAKE_COMMAND}"
        -DCOASTER_EXE=${COASTER_EXE}
        -DCOASTER_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
        -DCOASTER_INPUT_FILE=Exec/Upwelling/inputs_oneway
        -DFCOMPARE_EXE=${FCOMPARE_EXE}
        -DCOASTER_RRTMGP_DIR=${COASTER_RRTMGP_DIR}
        -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/run_cold_start_average.cmake"
    )
    set_tests_properties(reproducer_cold_start_average
      PROPERTIES
        LABELS "reproducer;coupling"
        PROCESSORS 1
    )
  endif()

  # REMORA's surface current must reach ERF's surface layer with
  # driver.couple_currents, and a half-configured run must stop at start-up.
  if(FCOMPARE_EXE)
    add_test(
      NAME reproducer_coupled_surface_current
      COMMAND
        "${CMAKE_COMMAND}"
        -DCOASTER_EXE=${COASTER_EXE}
        -DCOASTER_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
        -DCOASTER_INPUT_FILE=Exec/Upwelling/inputs_twoway
        -DFEXTREMA_EXE=${FEXTREMA_EXE}
        -DFCOMPARE_EXE=${FCOMPARE_EXE}
        -DCOASTER_RRTMGP_DIR=${COASTER_RRTMGP_DIR}
        -DCOASTER_MAX_STEP=4
        -P "${COASTER_SURFACE_CURRENT_TEST_SCRIPT}"
    )
    set_tests_properties(reproducer_coupled_surface_current
      PROPERTIES
        LABELS "reproducer;coupling"
        PROCESSORS 1
    )
  endif()

  # REMORA must receive ERF's relative humidity as a fraction, and use its own
  # where ERF does not reach and when ERF has no moisture model.
  if(FEXTRACT_EXE)
    add_test(
      NAME reproducer_coupled_humidity
      COMMAND
        "${CMAKE_COMMAND}"
        -DCOASTER_EXE=${COASTER_EXE}
        -DCOASTER_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
        -DCOASTER_INPUT_FILE=Exec/Upwelling/inputs_oneway
        -DFEXTRACT_EXE=${FEXTRACT_EXE}
        -DFCOMPARE_EXE=${FCOMPARE_EXE}
        -DCOASTER_RRTMGP_DIR=${COASTER_RRTMGP_DIR}
        -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/run_coupled_humidity.cmake"
    )
    set_tests_properties(reproducer_coupled_humidity
      PROPERTIES
        LABELS "reproducer;coupling"
        PROCESSORS 1
    )
  endif()

  # Every atmos->ocean forcing lane must have exactly one source, and the driver
  # must not hand REMORA a lane ERF never wrote. See issue #4.
  add_test(
    NAME reproducer_lane_provenance
    COMMAND
      "${CMAKE_COMMAND}"
      -DCOASTER_EXE=${COASTER_EXE}
      -DCOASTER_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
      -DCOASTER_INPUT_FILE=Exec/Upwelling/inputs_oneway
      -DCOASTER_RRTMGP_DIR=${COASTER_RRTMGP_DIR}
      -DCOASTER_MAX_STEP=1
      -P "${COASTER_LANE_PROVENANCE_TEST_SCRIPT}"
  )
  set_tests_properties(reproducer_lane_provenance
    PROPERTIES
      LABELS "reproducer;coupling"
      PROCESSORS 1
  )

  # A single NaN in any exchanged lane must stop the run at the guard meant to
  # catch it, at any rank count. See issue #36.
  add_test(
    NAME reproducer_nonfinite_guards
    COMMAND
      "${CMAKE_COMMAND}"
      -DCOASTER_EXE=${COASTER_EXE}
      -DCOASTER_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
      -DCOASTER_INPUT_FILE=Exec/Upwelling/inputs_twoway
      -DCOASTER_RRTMGP_DIR=${COASTER_RRTMGP_DIR}
      -P "${COASTER_NONFINITE_GUARDS_TEST_SCRIPT}"
  )
  set_tests_properties(reproducer_nonfinite_guards
    PROPERTIES
      LABELS "reproducer;coupling"
      PROCESSORS 1
  )
  if(COASTER_ENABLE_MPI AND MPIEXEC_EXECUTABLE)
    foreach(_mpi_nprocs IN LISTS COASTER_PARALLEL_TEST_NRANKS)
      add_test(
        NAME parallel_nonfinite_guards_np${_mpi_nprocs}
        COMMAND
          "${CMAKE_COMMAND}"
          -DCOASTER_EXE=${COASTER_EXE}
          -DCOASTER_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
          -DCOASTER_INPUT_FILE=Exec/Upwelling/inputs_twoway
          -DCOASTER_RRTMGP_DIR=${COASTER_RRTMGP_DIR}
          -DMPIEXEC_EXECUTABLE=${MPIEXEC_EXECUTABLE}
          -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
          -DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}
          -DCOASTER_MPI_NPROCS=${_mpi_nprocs}
          -P "${COASTER_NONFINITE_GUARDS_TEST_SCRIPT}"
      )
      set_tests_properties(parallel_nonfinite_guards_np${_mpi_nprocs}
        PROPERTIES
          LABELS "parallel;coupling"
          PROCESSORS ${_mpi_nprocs}
      )
    endforeach()
  endif()

  # The reproducibility tests below ask whether the coupled run gives the same
  # answer twice: once across rank counts, once across a checkpoint/restart.
  # Both require every other source of run-to-run variation to be absent, so
  # they run the deck's own PBL scheme rather than overriding it, and the deck
  # scheme has to be one that holds still. The deck's scheme is currently
  # erf.pbl_type=MYNN25 (Exec/Upwelling/inputs_ERF), so these tests exercise
  # MYNN25's rank and restart reproducibility; any MYNN option the deck turns
  # on is in their path too.
  #
  # History: these tests once forced erf.pbl_type=None, because MYNN25 in the
  # ERF of the time was neither rank- nor restart-reproducible (cold vs
  # restarted diverged to 1.3 in Kmv, 19% relative). That override also had to
  # supply constant molecular diffusion, because MOST asserts has_diff
  # (ERF.cpp). The deck then moved to MRF, which fcompared to exactly zero, and
  # the override was dropped; the deck has since moved back to MYNN25, which
  # satisfies has_diff on its own, so erf.molec_diff_type=None stands.

  if(FCOMPARE_EXE)
    # Non-integral ocean/atmosphere ratio, with checkpoints at exchange boundaries.
    foreach(_exchange 30 60)
      math(EXPR _ocean_steps "${_exchange} * 2 / 3")
      math(EXPR _final_ocean_steps "${_ocean_steps} * 2")
      math(EXPR _final_atm_steps "${_exchange} * 2")
      if(_final_atm_steps LESS 100)
        set(_atm_compare_suffix "000${_final_atm_steps}")
      else()
        set(_atm_compare_suffix "00${_final_atm_steps}")
      endif()
      coaster_add_restart_test(
        reproducer_restart_independent_exchange_${_exchange}
        Exec/Upwelling/inputs_twoway restart_exchange_${_exchange}
        ERF_RESTART_SUFFIX 000${_exchange}
        REMORA_RESTART_SUFFIX 000${_ocean_steps}
        ERF_COMPARE_SUFFIX ${_atm_compare_suffix}
        REMORA_COMPARE_SUFFIX 000${_final_ocean_steps}
        EXCHANGE_COMPARE_SUFFIX 000${_ocean_steps}
        ERF_PLOT_INT ${_exchange} ERF_CHECK_INT ${_exchange}
        REMORA_PLOT_INT ${_ocean_steps} REMORA_CHECK_INT ${_ocean_steps}
        EXCHANGE_PLOT_INT ${_ocean_steps}
        RUNTIME_ARGS "driver.atm2ocn_mode=flux" "driver.time_average_atm2ocn_flux=1"
          "erf.fixed_dt=1" "remora.fixed_dt=1.5" "remora.ndtfast=3"
          "driver.exchange_interval=${_exchange}" "max_step=${_final_ocean_steps}")
    endforeach()
    set(_coaster_upwelling_cases
      "oneway|Exec/Upwelling/inputs_oneway"
      "twoway|Exec/Upwelling/inputs_twoway")
    set(_coaster_atm2ocn_modes state flux)
    foreach(_case_entry IN LISTS _coaster_upwelling_cases)
      string(REPLACE "|" ";" _case_fields "${_case_entry}")
      list(GET _case_fields 0 _case_name)
      list(GET _case_fields 1 _case_input)
      foreach(_atm2ocn_mode IN LISTS _coaster_atm2ocn_modes)
        coaster_add_restart_test(
          reproducer_restart_${_case_name}_${_atm2ocn_mode}_matched
          ${_case_input}
          restart_${_case_name}_${_atm2ocn_mode}_matched
          ERF_RESTART_SUFFIX 00001
          REMORA_RESTART_SUFFIX 00001
          ERF_COMPARE_SUFFIX 00002
          REMORA_COMPARE_SUFFIX 00002
          EXCHANGE_COMPARE_SUFFIX 00001
          ERF_PLOT_INT 1
          ERF_CHECK_INT 1
          REMORA_PLOT_INT 1
          REMORA_CHECK_INT 1
          EXCHANGE_PLOT_INT 1
          RUNTIME_ARGS
            "driver.atm2ocn_mode=${_atm2ocn_mode}"
            "erf.fixed_dt=1"
            "remora.fixed_dt=1"
            "remora.ndtfast=1"
            "max_step=2"
        )

        coaster_add_restart_test(
          reproducer_restart_${_case_name}_${_atm2ocn_mode}_substep
          ${_case_input}
          restart_${_case_name}_${_atm2ocn_mode}_substep
          ERF_RESTART_SUFFIX 00010
          REMORA_RESTART_SUFFIX 00001
          ERF_COMPARE_SUFFIX 00020
          REMORA_COMPARE_SUFFIX 00002
          EXCHANGE_COMPARE_SUFFIX 00001
          ERF_PLOT_INT 10
          ERF_CHECK_INT 10
          REMORA_PLOT_INT 1
          REMORA_CHECK_INT 1
          EXCHANGE_PLOT_INT 1
          RUNTIME_ARGS
            "driver.atm2ocn_mode=${_atm2ocn_mode}"
            "erf.fixed_dt=1"
            "remora.fixed_dt=10"
            "remora.ndtfast=1"
            "max_step=2"
        )

        if(_atm2ocn_mode STREQUAL "state")
          set(_a2o_average_variant average_state_lanes)
          set(_a2o_average_arg "driver.time_average_atm2ocn_state=1")
        else()
          set(_a2o_average_variant average_flux_lanes)
          set(_a2o_average_arg "driver.time_average_atm2ocn_flux=1")
        endif()
        coaster_add_restart_test(
          reproducer_restart_${_case_name}_${_atm2ocn_mode}_${_a2o_average_variant}_substep
          ${_case_input}
          restart_${_case_name}_${_atm2ocn_mode}_${_a2o_average_variant}_substep
          ERF_RESTART_SUFFIX 00010
          REMORA_RESTART_SUFFIX 00001
          ERF_COMPARE_SUFFIX 00020
          REMORA_COMPARE_SUFFIX 00002
          EXCHANGE_COMPARE_SUFFIX 00001
          ERF_PLOT_INT 10
          ERF_CHECK_INT 10
          REMORA_PLOT_INT 1
          REMORA_CHECK_INT 1
          EXCHANGE_PLOT_INT 1
          RUNTIME_ARGS
            "driver.atm2ocn_mode=${_atm2ocn_mode}"
            "${_a2o_average_arg}"
            "erf.fixed_dt=1"
            "remora.fixed_dt=10"
            "remora.ndtfast=1"
            "max_step=2"
        )
      endforeach()
    endforeach()

    # A refined patch in both solvers: the restarted run must match the cold run on every
    # level. The flux case also averages the fluxes over the exchange and steps level 1
    # three times per level-0 step. Each case runs exchanging on level 0 only and on both
    # levels (driver.exchange_resolution=finest).
    set(_coaster_two_level_args
      "amr.max_level=1" "amr.n_error_buf=0"
      "erf.refinement_indicators=box1" "erf.box1.max_level=1"
      "erf.box1.in_box_lo=10000 4000" "erf.box1.in_box_hi=30000 16000"
      "remora.refinement_indicators=box1" "remora.box1.max_level=1"
      "remora.box1.in_box_lo=10000 4000" "remora.box1.in_box_hi=30000 16000")
    foreach(_atm2ocn_mode state flux state_finest flux_finest)
      set(_mode_args)
      if(_atm2ocn_mode MATCHES "^flux")
        list(APPEND _mode_args "driver.time_average_atm2ocn_flux=1" "erf.dt_ref_ratio=3"
                               "remora.dt_ref_ratio=3")
      endif()
      if(_atm2ocn_mode MATCHES "_finest$")
        list(APPEND _mode_args "driver.exchange_resolution=finest")
      endif()
      string(REGEX REPLACE "_finest$" "" _contract "${_atm2ocn_mode}")
      coaster_add_restart_test(
        reproducer_restart_two_level_${_atm2ocn_mode}
        Exec/Upwelling/inputs_twoway
        restart_two_level_${_atm2ocn_mode}
        ERF_RESTART_SUFFIX 00010
        REMORA_RESTART_SUFFIX 00001
        ERF_COMPARE_SUFFIX 00020
        REMORA_COMPARE_SUFFIX 00002
        EXCHANGE_COMPARE_SUFFIX 00001
        ERF_PLOT_INT 10
        ERF_CHECK_INT 10
        REMORA_PLOT_INT 1
        REMORA_CHECK_INT 1
        EXCHANGE_PLOT_INT 1
        RUNTIME_ARGS
          "driver.atm2ocn_mode=${_contract}"
          "erf.fixed_dt=1"
          "remora.fixed_dt=10"
          "remora.ndtfast=1"
          "max_step=2"
          ${_mode_args}
          ${_coaster_two_level_args}
      )
      set_property(TEST reproducer_restart_two_level_${_atm2ocn_mode} APPEND PROPERTY
                   LABELS "amr")
    endforeach()
  else()
    message(STATUS
      "Skipping top-level restart reproducer test registration because "
      "FCOMPARE_EXE is unset")
  endif()

  if(COASTER_ENABLE_MPI
     AND MPIEXEC_EXECUTABLE
     AND FCOMPARE_EXE)
    set(_coaster_upwelling_cases
      "oneway|Exec/Upwelling/inputs_oneway"
      "twoway|Exec/Upwelling/inputs_twoway")
    set(_coaster_atm2ocn_modes state flux)

    # See the comment above the restart tests for why these run the deck's
    # own PBL scheme rather than overriding it.
    foreach(_case_entry IN LISTS _coaster_upwelling_cases)
      string(REPLACE "|" ";" _case_fields "${_case_entry}")
      list(GET _case_fields 0 _case_name)
      list(GET _case_fields 1 _case_input)
      foreach(_atm2ocn_mode IN LISTS _coaster_atm2ocn_modes)
        foreach(_mpi_nprocs IN LISTS COASTER_PARALLEL_TEST_NRANKS)
          coaster_add_parallel_tests(
            parallel_upwelling_${_case_name}_${_atm2ocn_mode}_matched
            ${_case_input}
            mpi_${_case_name}_${_atm2ocn_mode}_matched_np${_mpi_nprocs}
            MPI_NPROCS ${_mpi_nprocs}
            ERF_COMPARE_SUFFIX 00002
            REMORA_COMPARE_SUFFIX 00002
            EXCHANGE_COMPARE_SUFFIX 00001
            ERF_PLOT_INT 1
            REMORA_PLOT_INT 1
            EXCHANGE_PLOT_INT 1
            RUNTIME_ARGS
              "driver.atm2ocn_mode=${_atm2ocn_mode}"
              "erf.fixed_dt=1"
              "remora.fixed_dt=1"
              "remora.ndtfast=1"
              "max_step=2"
          )

          coaster_add_parallel_tests(
            parallel_upwelling_${_case_name}_${_atm2ocn_mode}_substep
            ${_case_input}
            mpi_${_case_name}_${_atm2ocn_mode}_substep_np${_mpi_nprocs}
            MPI_NPROCS ${_mpi_nprocs}
            ERF_COMPARE_SUFFIX 00020
            REMORA_COMPARE_SUFFIX 00002
            EXCHANGE_COMPARE_SUFFIX 00001
            ERF_PLOT_INT 10
            REMORA_PLOT_INT 1
            EXCHANGE_PLOT_INT 1
            RUNTIME_ARGS
              "driver.atm2ocn_mode=${_atm2ocn_mode}"
              "erf.fixed_dt=1"
              "remora.fixed_dt=10"
              "remora.ndtfast=1"
              "max_step=2"
          )

          if(_atm2ocn_mode STREQUAL "state")
            set(_a2o_average_variant average_state_lanes)
            set(_a2o_average_arg "driver.time_average_atm2ocn_state=1")
          else()
            set(_a2o_average_variant average_flux_lanes)
            set(_a2o_average_arg "driver.time_average_atm2ocn_flux=1")
          endif()
          coaster_add_parallel_tests(
            parallel_upwelling_${_case_name}_${_atm2ocn_mode}_${_a2o_average_variant}_substep
            ${_case_input}
            mpi_${_case_name}_${_atm2ocn_mode}_${_a2o_average_variant}_substep_np${_mpi_nprocs}
            MPI_NPROCS ${_mpi_nprocs}
            ERF_COMPARE_SUFFIX 00020
            REMORA_COMPARE_SUFFIX 00002
            EXCHANGE_COMPARE_SUFFIX 00001
            ERF_PLOT_INT 10
            REMORA_PLOT_INT 1
            EXCHANGE_PLOT_INT 1
            RUNTIME_ARGS
              "driver.atm2ocn_mode=${_atm2ocn_mode}"
              "${_a2o_average_arg}"
              "erf.fixed_dt=1"
              "remora.fixed_dt=10"
              "remora.ndtfast=1"
              "max_step=2"
          )
        endforeach()
      endforeach()
    endforeach()
  else()
    message(STATUS
      "Skipping top-level MPI upwelling test registration because "
      "COASTER_ENABLE_MPI is OFF or MPIEXEC_EXECUTABLE or FCOMPARE_EXE is unset")
  endif()
endif()
