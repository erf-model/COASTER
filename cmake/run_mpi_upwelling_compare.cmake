if(NOT DEFINED COASTER_EXE)
  message(FATAL_ERROR "COASTER_EXE is required")
endif()
if(NOT DEFINED COASTER_SOURCE_DIR)
  message(FATAL_ERROR "COASTER_SOURCE_DIR is required")
endif()
if(NOT DEFINED COASTER_INPUT_FILE)
  message(FATAL_ERROR "COASTER_INPUT_FILE is required")
endif()
if(NOT DEFINED FCOMPARE_EXE)
  message(FATAL_ERROR "FCOMPARE_EXE is required")
endif()
if(NOT DEFINED MPIEXEC_EXECUTABLE)
  message(FATAL_ERROR "MPIEXEC_EXECUTABLE is required")
endif()
if(NOT DEFINED MPIEXEC_NUMPROC_FLAG)
  message(FATAL_ERROR "MPIEXEC_NUMPROC_FLAG is required")
endif()
if(NOT DEFINED COASTER_TEST_FCOMPARE_RTOL)
  set(COASTER_TEST_FCOMPARE_RTOL "2.0e-10")
endif()
if(NOT DEFINED COASTER_TEST_FCOMPARE_ATOL)
  set(COASTER_TEST_FCOMPARE_ATOL "2.0e-10")
endif()
if(NOT DEFINED COASTER_ARGS)
  set(COASTER_ARGS "")
endif()
if(NOT DEFINED COASTER_ERF_COMPARE_SUFFIX)
  set(COASTER_ERF_COMPARE_SUFFIX "00002")
endif()
if(NOT DEFINED COASTER_REMORA_COMPARE_SUFFIX)
  set(COASTER_REMORA_COMPARE_SUFFIX "00002")
endif()
if(NOT DEFINED COASTER_EXCHANGE_COMPARE_SUFFIX)
  set(COASTER_EXCHANGE_COMPARE_SUFFIX "${COASTER_REMORA_COMPARE_SUFFIX}")
endif()
if(NOT DEFINED COASTER_MPI_NPROCS)
  set(COASTER_MPI_NPROCS "2")
endif()
if(NOT DEFINED COASTER_ERF_PLOT_INT)
  set(COASTER_ERF_PLOT_INT "1")
endif()
if(NOT DEFINED COASTER_REMORA_PLOT_INT)
  set(COASTER_REMORA_PLOT_INT "1")
endif()
if(NOT DEFINED COASTER_EXCHANGE_PLOT_INT)
  set(COASTER_EXCHANGE_PLOT_INT "1")
endif()

if(NOT EXISTS "${COASTER_EXE}")
  message(FATAL_ERROR "Missing driver executable: ${COASTER_EXE}")
endif()

set(_input_file "${COASTER_SOURCE_DIR}/${COASTER_INPUT_FILE}")
if(NOT EXISTS "${_input_file}")
  message(FATAL_ERROR "Missing upwelling deck: ${_input_file}")
endif()

get_filename_component(_input_name "${COASTER_INPUT_FILE}" NAME)
set(_work_subdir "mpi_upwelling_compare")
if(DEFINED COASTER_WORK_SUBDIR AND NOT "${COASTER_WORK_SUBDIR}" STREQUAL "")
  set(_work_subdir "${COASTER_WORK_SUBDIR}")
endif()
set(_work_dir "${CMAKE_CURRENT_BINARY_DIR}/${_work_subdir}")
file(REMOVE_RECURSE "${_work_dir}")
file(MAKE_DIRECTORY "${_work_dir}")
file(MAKE_DIRECTORY "${_work_dir}/np1")
set(_rank_tag "np${COASTER_MPI_NPROCS}")
file(MAKE_DIRECTORY "${_work_dir}/${_rank_tag}")

set(_upwelling_dir "${COASTER_SOURCE_DIR}/Exec/Upwelling")
set(_required_files
  "${_input_name}"
  "inputs_ERF"
  "inputs_REMORA"
  "input_sounding_for_ERF"
)
foreach(_fname IN LISTS _required_files)
  set(_src "${_upwelling_dir}/${_fname}")
  if(NOT EXISTS "${_src}")
    message(FATAL_ERROR "Missing MPI compare input dependency: ${_src}")
  endif()
  file(COPY "${_src}" DESTINATION "${_work_dir}")
endforeach()

set(_common_args
  "erf.plot_int_1=${COASTER_ERF_PLOT_INT}"
  "remora.plot_int=${COASTER_REMORA_PLOT_INT}"
  "driver.plot_int_exchange=${COASTER_EXCHANGE_PLOT_INT}"
)
foreach(_arg IN LISTS COASTER_ARGS)
  if(NOT "${_arg}" STREQUAL "")
    list(APPEND _common_args "${_arg}")
  endif()
endforeach()

if(DEFINED COASTER_RRTMGP_DIR AND NOT "${COASTER_RRTMGP_DIR}" STREQUAL "")
  if(NOT IS_DIRECTORY "${COASTER_RRTMGP_DIR}")
    message(FATAL_ERROR "Missing RRTMGP directory: ${COASTER_RRTMGP_DIR}")
  endif()
  list(APPEND _common_args "erf.rrtmgp_file_path=${COASTER_RRTMGP_DIR}")
else()
  list(APPEND _common_args "erf.radiation_model=None")
endif()

separate_arguments(_fcompare_cmd UNIX_COMMAND "${FCOMPARE_EXE}")
if(NOT _fcompare_cmd)
  message(FATAL_ERROR "FCOMPARE_EXE resolved to an empty command")
endif()

set(_mpi_compare_failed_checks)
set(_mpi_compare_status_lines)

function(_coaster_run_case _nranks _tag)
  set(_cmd "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${_nranks}")
  if(DEFINED MPIEXEC_PREFLAGS AND NOT "${MPIEXEC_PREFLAGS}" STREQUAL "")
    separate_arguments(_mpiexec_preflags UNIX_COMMAND "${MPIEXEC_PREFLAGS}")
    list(APPEND _cmd ${_mpiexec_preflags})
  endif()
  list(APPEND _cmd "${COASTER_EXE}" "${_work_dir}/${_input_name}")
  list(APPEND _cmd
    "erf.plot_file_1=${_tag}/erfplt"
    "remora.plot_file=${_tag}/remoraplt"
    "driver.plot_file_exchange_a2o=${_tag}/exchange_a2o"
    "driver.plot_file_exchange_o2a=${_tag}/exchange_o2a"
  )
  list(APPEND _cmd ${_common_args})
  set(_run_log "${_work_dir}/${_tag}.log")
  execute_process(
    COMMAND ${_cmd}
    WORKING_DIRECTORY "${_work_dir}"
    OUTPUT_FILE "${_run_log}"
    ERROR_FILE "${_run_log}"
    RESULT_VARIABLE _run_result
  )
  if(NOT _run_result EQUAL 0)
    file(READ "${_run_log}" _run_log_contents)
    string(REGEX REPLACE "([^\n]*\n){0,200}$" "\\0" _run_log_tail "${_run_log_contents}")
    message(FATAL_ERROR
      "MPI compare run (${_tag}) failed with exit code ${_run_result}\n"
      "Log: ${_run_log}\n"
      "${_run_log_tail}")
  endif()
endfunction()

function(_coaster_compare_output _label _relative_path)
  set(_lhs "${_work_dir}/np1/${_relative_path}")
  set(_rhs "${_work_dir}/${_rank_tag}/${_relative_path}")
  message(STATUS "Comparing ${_label}: ${_lhs} vs ${_rhs}")
  if(EXISTS "${_lhs}" AND EXISTS "${_rhs}")
    execute_process(
      COMMAND ${_fcompare_cmd}
              -a
              -r "${COASTER_TEST_FCOMPARE_RTOL}"
              --abs_tol "${COASTER_TEST_FCOMPARE_ATOL}"
              "${_lhs}"
              "${_rhs}"
      WORKING_DIRECTORY "${_work_dir}"
      RESULT_VARIABLE _compare_result
    )
    if(NOT _compare_result EQUAL 0)
      list(APPEND _mpi_compare_failed_checks
        "MPI compare failed for ${_label}: ${_relative_path} with exit code ${_compare_result}")
      set(_mpi_compare_failed_checks "${_mpi_compare_failed_checks}" PARENT_SCOPE)
      list(APPEND _mpi_compare_status_lines "  - ${_label}: FAILS")
      set(_mpi_compare_status_lines "${_mpi_compare_status_lines}" PARENT_SCOPE)
    else()
      list(APPEND _mpi_compare_status_lines "  - ${_label}: AGREES")
      set(_mpi_compare_status_lines "${_mpi_compare_status_lines}" PARENT_SCOPE)
    endif()
  elseif(EXISTS "${_lhs}" OR EXISTS "${_rhs}")
    list(APPEND _mpi_compare_failed_checks
      "MPI compare output mismatch for ${_label}: ${_relative_path} one side is missing")
    set(_mpi_compare_failed_checks "${_mpi_compare_failed_checks}" PARENT_SCOPE)
    list(APPEND _mpi_compare_status_lines "  - ${_label}: FAILS")
    set(_mpi_compare_status_lines "${_mpi_compare_status_lines}" PARENT_SCOPE)
  else()
    list(APPEND _mpi_compare_status_lines "  - ${_label}: SKIPPED (BOTH OUTPUTS ABSENT)")
    set(_mpi_compare_status_lines "${_mpi_compare_status_lines}" PARENT_SCOPE)
  endif()
endfunction()

_coaster_run_case("1" "np1")
_coaster_run_case("${COASTER_MPI_NPROCS}" "${_rank_tag}")

foreach(_pair
    "REMORA compare|remoraplt${COASTER_REMORA_COMPARE_SUFFIX}"
    "ERF compare|erfplt${COASTER_ERF_COMPARE_SUFFIX}"
    "REMORA packed fields compare|exchange_a2o${COASTER_EXCHANGE_COMPARE_SUFFIX}"
    "ERF packed fields compare|exchange_o2a${COASTER_EXCHANGE_COMPARE_SUFFIX}")
  string(REPLACE "|" ";" _pair_fields "${_pair}")
  list(GET _pair_fields 0 _label)
  list(GET _pair_fields 1 _relative_path)
  _coaster_compare_output("${_label}" "${_relative_path}")
endforeach()

if(_mpi_compare_status_lines)
  string(JOIN "\n" _status_summary ${_mpi_compare_status_lines})
  message(STATUS "===== MPI COMPARE SUMMARY (np1 vs ${_rank_tag}) =====\n${_status_summary}")
endif()

if(_mpi_compare_failed_checks)
  string(JOIN "\n" _failure_summary ${_mpi_compare_failed_checks})
  message(FATAL_ERROR "${_failure_summary}")
endif()

# Reaching here means every check passed, so the plotfiles have no further use.
# The work directory is cleared on entry but never on exit, and ctest keeps all
# of them for the length of the run; at the current matrix size that is enough
# accumulated output to exhaust a GitHub-hosted runner's disk mid-suite. Every
# failure path above exits through FATAL_ERROR, so a failing test still leaves
# its outputs behind for inspection. Set COASTER_TEST_KEEP_WORK_DIR=1 in the
# environment to keep them for a passing test too.
if(NOT "$ENV{COASTER_TEST_KEEP_WORK_DIR}")
  file(REMOVE_RECURSE "${_work_dir}")
endif()
