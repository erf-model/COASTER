# Two-level coupled Upwelling runs with driver.exchange_resolution = finest: each solver's
# level 1 exchanges with the other's level 1. The checks:
#
# 1. With the switch on, the driver builds weights for level 1, and the run finishes in the
#    state contract and in the flux contract with the fluxes averaged over the exchange.
# 2. ERF's level 1 takes REMORA's level-1 SST rather than level 0's. The two runs differ in
#    ERF's level-1 surface temperature by much more than in its level-0 one: level 1's own
#    exchange changes level 1 directly, and level 0 only through the average of level 1.
# 3. REMORA's level 1 takes ERF's level-1 fields rather than level 0's, in the state and in the
#    flux contract: its surface fluxes there differ between exchanging on level 1 and on
#    level 0 only, by more than the feedback through level 0 alone would give.
# 4. A regrid interval stops the run with a message naming the reason.
# 5. The exchange plotfiles carry level 1, and the covered fraction there is 1: the two
#    patches are the same region.
# 6. Different levels and regions. With only REMORA refined, REMORA fills level 1 from its
#    level 0, so its output is the same as when exchanging on level 0 only. With REMORA one
#    level deeper than ERF, level 1 exchanges and the run finishes. With only ERF refined,
#    ERF's level 1 takes fields from REMORA's level 0, which covers it fully. With the
#    patches offset, REMORA's level 1 is covered by ERF's in one part and not in the other.
#    With the patches apart, nothing is remapped on level 1 and the run finishes.
# 7. With grids that do not line up, level 0's exchanged fields are the mean of level 1's under
#    the patch, in both directions. With the patch edges inside level-0 cells, level 0's own
#    remapped value counts for the part level 1 does not cover.

foreach(_var COASTER_EXE COASTER_SOURCE_DIR MPIEXEC_EXECUTABLE MPIEXEC_NUMPROC_FLAG FCOMPARE_EXE
        AVERAGE_DOWN_EXE)
  if(NOT DEFINED ${_var})
    message(FATAL_ERROR "${_var} is required")
  endif()
endforeach()
foreach(_exe "${COASTER_EXE}" "${FCOMPARE_EXE}" "${AVERAGE_DOWN_EXE}")
  if(NOT EXISTS "${_exe}")
    message(FATAL_ERROR "Missing executable: ${_exe}")
  endif()
endforeach()

set(_deck_dir "${COASTER_SOURCE_DIR}/Exec/Upwelling")
set(_work_dir "${CMAKE_CURRENT_BINARY_DIR}/fine_exchange")
file(REMOVE_RECURSE "${_work_dir}")
file(MAKE_DIRECTORY "${_work_dir}")

# The patch of cmake/run_two_level.cmake: the middle of the 50 km x 20 km domain, the same
# in both solvers
set(_common_args
  "erf.fixed_dt=1" "remora.fixed_dt=10" "remora.ndtfast=1" "max_step=2"
  "erf.plot_int_1=-1" "remora.plot_int=2" "erf.check_int=-1" "remora.check_int=-1"
  "erf.plot2d_file_1=tsurf" "erf.plot2d_int_1=20" "erf.plot2d_vars_1=t_surf"
  "amr.max_level=1" "amr.n_error_buf=0"
  "erf.refinement_indicators=box1" "erf.box1.max_level=1"
  "erf.box1.in_box_lo=10000" "4000" "erf.box1.in_box_hi=30000" "16000"
  "remora.refinement_indicators=box1" "remora.box1.max_level=1"
  "remora.box1.in_box_lo=10000" "4000" "remora.box1.in_box_hi=30000" "16000")
if(DEFINED COASTER_RRTMGP_DIR AND NOT "${COASTER_RRTMGP_DIR}" STREQUAL "")
  list(APPEND _common_args "erf.rrtmgp_file_path=${COASTER_RRTMGP_DIR}")
else()
  list(APPEND _common_args "erf.radiation_model=None")
endif()

# Runs inputs_twoway in its own directory; _out_log receives the path of its log.
# With _single_process set, runs one process without mpiexec, so that an abort is reported
# once and the run stops cleanly.
function(_run_case _tag _expect_success _out_log)
  set(_dir "${_work_dir}/${_tag}")
  file(MAKE_DIRECTORY "${_dir}")
  foreach(_fname inputs_twoway inputs_ERF inputs_REMORA input_sounding_for_ERF)
    file(COPY "${_deck_dir}/${_fname}" DESTINATION "${_dir}")
  endforeach()
  set(_log "${_dir}/run.log")
  set(_cmd "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2)
  if(_single_process)
    set(_cmd "")
  elseif(DEFINED MPIEXEC_PREFLAGS AND NOT "${MPIEXEC_PREFLAGS}" STREQUAL "")
    separate_arguments(_mpiexec_preflags UNIX_COMMAND "${MPIEXEC_PREFLAGS}")
    list(APPEND _cmd ${_mpiexec_preflags})
  endif()
  execute_process(
    COMMAND ${_cmd} "${COASTER_EXE}" inputs_twoway ${_common_args} ${ARGN}
    WORKING_DIRECTORY "${_dir}"
    OUTPUT_FILE "${_log}" ERROR_FILE "${_log}"
    RESULT_VARIABLE _result)
  if(_expect_success AND NOT _result EQUAL 0)
    file(READ "${_log}" _contents)
    message(FATAL_ERROR "Run '${_tag}' failed with exit code ${_result}\n${_contents}")
  elseif(NOT _expect_success AND _result EQUAL 0)
    file(READ "${_log}" _contents)
    message(FATAL_ERROR "Run '${_tag}' was expected to stop but finished\n${_contents}")
  endif()
  set(${_out_log} "${_log}" PARENT_SCOPE)
endfunction()

# The largest absolute difference fcompare reports for variable _var on each level of two
# plotfiles, as a list with one entry per level
function(_level_diffs _a _b _var _out)
  execute_process(COMMAND "${FCOMPARE_EXE}" "${_a}" "${_b}"
                  OUTPUT_VARIABLE _text ERROR_VARIABLE _text)
  string(REPLACE "\n" ";" _lines "${_text}")
  set(_diffs "")
  foreach(_line IN LISTS _lines)
    if(_line MATCHES "^ *${_var} +([-+.0-9eE]+) ")
      list(APPEND _diffs "${CMAKE_MATCH_1}")
    endif()
  endforeach()
  set(${_out} "${_diffs}" PARENT_SCOPE)
endfunction()

# The per-box minima and maxima in a MultiFab header, as a list of lines: the lines of numbers
# with a decimal point
function(_min_max_lines _header _out)
  if(NOT EXISTS "${_header}")
    message(FATAL_ERROR "Missing ${_header}")
  endif()
  file(STRINGS "${_header}" _lines REGEX "^[-+]?[0-9]+\\.[0-9]")
  list(TRANSFORM _lines REPLACE ",$" "")
  set(${_out} "${_lines}" PARENT_SCOPE)
endfunction()

# Stops unless a component (0-based) of REMORA's level-1 surface fields has a minimum or a
# maximum that differs between two runs in its first nine digits. Exchanging on level 1
# changes the level-1 fluxes in about the seventh digit. Without it they change only through
# level 0, in about the twelfth.
function(_expect_level1_fluxes_differ _run_a _run_b _comp)
  foreach(_side a b)
    _min_max_lines("${_work_dir}/${_run_${_side}}/remoraplt00002/Level_1/rho2d_H" _lines)
    set(_short_${_side} "")
    foreach(_line IN LISTS _lines)
      string(REPLACE "," ";" _vals "${_line}")
      list(GET _vals ${_comp} _v)
      if(NOT "${_v}" MATCHES "^([-+]?[0-9]\\.[0-9][0-9][0-9][0-9][0-9][0-9][0-9][0-9])[0-9]*([eE].*)$")
        message(FATAL_ERROR "Could not read the number '${_v}'")
      endif()
      list(APPEND _short_${_side} "${CMAKE_MATCH_1}${CMAKE_MATCH_2}")
    endforeach()
  endforeach()
  if("${_short_a}" STREQUAL "" OR "${_short_a}" STREQUAL "${_short_b}")
    message(FATAL_ERROR "REMORA's level-1 surface flux component ${_comp} is the same in "
                        "'${_run_a}' and '${_run_b}' (${_short_a}): level 1 does not take "
                        "ERF's level-1 fields.")
  endif()
endfunction()

# 1, 2 and 3. The state contract, exchanging on level 0 only and on both levels
_run_case(level0 TRUE _log "driver.atm2ocn_mode=state")
_run_case(finest TRUE _log "driver.atm2ocn_mode=state" "driver.exchange_resolution=finest"
  "driver.plot_int_exchange=1")
foreach(_dir exchange_a2o00001 exchange_o2a00001)
  set(_hdr "${_work_dir}/finest/${_dir}/Header")
  if(NOT EXISTS "${_work_dir}/finest/${_dir}/Level_1/Cell_H" OR NOT EXISTS "${_hdr}")
    message(FATAL_ERROR "The exchange plotfile ${_dir} has no level 1")
  endif()
  file(STRINGS "${_hdr}" _vars)
  list(FIND _vars "cover" _icover)
  if(_icover LESS 0)
    message(FATAL_ERROR "The exchange plotfile ${_dir} has no cover field")
  endif()
  # The header's first two lines are its version and the number of fields
  math(EXPR _icover "${_icover} - 2")
  _min_max_lines("${_work_dir}/finest/${_dir}/Level_1/Cell_H" _lines)
  if("${_lines}" STREQUAL "")
    message(FATAL_ERROR "The exchange plotfile ${_dir} gives no level-1 minima and maxima")
  endif()
  foreach(_line IN LISTS _lines)
    string(REPLACE "," ";" _vals "${_line}")
    list(GET _vals ${_icover} _v)
    if(NOT "${_v}" MATCHES "^(1\\.00000000[0-9]*e[+]00|9\\.99999999[0-9]*e-01)$")
      message(FATAL_ERROR "The level-1 covered fraction in ${_dir} is ${_v}, not 1")
    endif()
  endforeach()
endforeach()
_expect_level1_fluxes_differ(level0 finest 1)
file(READ "${_log}" _contents)
if(NOT _contents MATCHES "remap weights onto REMORA level 1 from ERF level 1")
  message(FATAL_ERROR "driver.exchange_resolution=finest built no level-1 weights:\n${_contents}")
endif()
_level_diffs("${_work_dir}/level0/tsurf00020" "${_work_dir}/finest/tsurf00020" t_surf _diffs)
list(LENGTH _diffs _n)
if(NOT _n EQUAL 2)
  message(FATAL_ERROR "Expected fcompare to report t_surf on two levels, got '${_diffs}'")
endif()
list(GET _diffs 0 _d0)
list(GET _diffs 1 _d1)
message(STATUS "ERF t_surf, exchanging on level 1 against level 0 only: largest difference "
               "${_d0} K on level 0, ${_d1} K on level 1")
# math() has no floating point, so the factor of ten is read from the exponents
string(REGEX MATCH "^([-+.0-9]+)[eE]([-+]?[0-9]+)$" _m0 "${_d0}")
set(_m0_mant "${CMAKE_MATCH_1}")
set(_m0_exp "${CMAKE_MATCH_2}")
string(REGEX MATCH "^([-+.0-9]+)[eE]([-+]?[0-9]+)$" _m1 "${_d1}")
set(_m1_mant "${CMAKE_MATCH_1}")
set(_m1_exp "${CMAKE_MATCH_2}")
if("${_m1}" STREQUAL "" OR "${_m0}" STREQUAL "")
  message(FATAL_ERROR "Could not read fcompare's differences '${_d0}' and '${_d1}'")
endif()
# Level 1 must differ by at least ten times as much as level 0: an exponent at least two
# larger, or one larger with a mantissa that makes up the rest
math(EXPR _exp_gap "${_m1_exp} - ${_m0_exp}")
if(_exp_gap LESS 1 OR (_exp_gap EQUAL 1 AND _m1_mant LESS _m0_mant))
  message(FATAL_ERROR "ERF's level-1 t_surf differs between the runs by ${_d1} K, not ten "
                      "times its level-0 difference of ${_d0} K: level 1 does not take "
                      "REMORA's level-1 SST.")
endif()

# 1 and 3. The flux contract with the fluxes averaged over the exchange, exchanging on level 0
#    only and on both levels. The 2D rho fields are plotted in the order h, stflux_temp, shflux.
set(_flux_args "driver.atm2ocn_mode=flux" "driver.time_average_atm2ocn_flux=1"
  "remora.plot_vars_2d=h" "stflux_temp" "shflux")
_run_case(flux_level0 TRUE _log ${_flux_args})
_run_case(flux TRUE _log ${_flux_args} "driver.exchange_resolution=finest")
foreach(_comp 1 2)
  _expect_level1_fluxes_differ(flux_level0 flux ${_comp})
endforeach()

# 4. Startup checks
function(_expect_abort _tag _message)
  set(_single_process TRUE)
  _run_case(${_tag} FALSE _log "driver.atm2ocn_mode=state" "amrex.signal_handling=0"
    "driver.exchange_resolution=finest" ${ARGN})
  file(READ "${_log}" _contents)
  if(NOT _contents MATCHES "${_message}")
    message(FATAL_ERROR "Run '${_tag}' (${ARGN}) did not print '${_message}':\n${_contents}")
  endif()
endfunction()
_expect_abort(regrid "so the grids must not change: amr.regrid_int = 2" "amr.regrid_int=2")
_expect_abort(resolution "driver.exchange_resolution must be level0 or finest"
  "driver.exchange_resolution=all")

# 6. Different regions
# The level-1 covered fractions in the exchange plotfile of run _tag in direction _dirn (a2o
# or o2a): each box's minimum and maximum
function(_level1_cover _tag _dirn _out)
  set(_dir "${_work_dir}/${_tag}/exchange_${_dirn}00001")
  if(NOT EXISTS "${_dir}/Header")
    message(FATAL_ERROR "Run '${_tag}' wrote no exchange plotfile")
  endif()
  file(STRINGS "${_dir}/Header" _vars)
  list(FIND _vars "cover" _icover)
  if(_icover LESS 0)
    message(FATAL_ERROR "Run '${_tag}' wrote no cover field in its ${_dirn} exchange plotfile")
  endif()
  math(EXPR _icover "${_icover} - 2")
  _min_max_lines("${_dir}/Level_1/Cell_H" _lines)
  set(_covers "")
  foreach(_line IN LISTS _lines)
    string(REPLACE "," ";" _vals "${_line}")
    list(GET _vals ${_icover} _v)
    list(APPEND _covers "${_v}")
  endforeach()
  if("${_covers}" STREQUAL "")
    message(FATAL_ERROR "Run '${_tag}' gives no level-1 covered fraction")
  endif()
  set(${_out} "${_covers}" PARENT_SCOPE)
endfunction()
set(_one "^(1\\.00000000[0-9]*e[+]00|9\\.99999999[0-9]*e-01)$")

# Stops unless the log of the last run contains _text
function(_expect_in_log _tag _text)
  file(READ "${_log}" _contents)
  string(FIND "${_contents}" "${_text}" _at)
  if(_at LESS 0)
    message(FATAL_ERROR "Run '${_tag}' did not print '${_text}':\n${_contents}")
  endif()
endfunction()

# REMORA refined, ERF not
_run_case(remora_only_level0 TRUE _log "driver.atm2ocn_mode=state" "erf.box1.max_level=0")
_run_case(remora_only TRUE _log "driver.atm2ocn_mode=state" "erf.box1.max_level=0"
  "driver.exchange_resolution=finest")
_expect_in_log(remora_only "so REMORA fills levels 1 to 1 from the level below")
execute_process(COMMAND "${FCOMPARE_EXE}" "${_work_dir}/remora_only_level0/remoraplt00002"
                        "${_work_dir}/remora_only/remoraplt00002"
                OUTPUT_VARIABLE _text ERROR_VARIABLE _text)
if(NOT _text MATCHES "PLOTFILES? AGREE")
  message(FATAL_ERROR "With only REMORA refined, exchanging on every level changes REMORA's "
                      "output:\n${_text}")
endif()

# REMORA one level deeper than ERF
_run_case(remora_deeper TRUE _log "driver.atm2ocn_mode=state" "driver.exchange_resolution=finest"
  "remora.max_level=2" "remora.refinement_indicators=box1" "box2" "remora.box2.max_level=2"
  "remora.box2.in_box_lo=14000" "6000" "remora.box2.in_box_hi=26000" "14000")
_expect_in_log(remora_deeper "remap weights onto REMORA level 1 from ERF level 1")
_expect_in_log(remora_deeper "so REMORA fills levels 2 to 2 from the level below")

# ERF refined, REMORA not. REMORA rejects a refinement box with max_level = 0, so it gets a
# criterion that tags nothing.
_run_case(erf_only TRUE _log "driver.atm2ocn_mode=state" "remora.refinement_indicators=none"
  "remora.none.field_name=temp" "remora.none.value_greater=1000"
  "driver.exchange_resolution=finest" "driver.plot_int_exchange=1")
_expect_in_log(erf_only "remap weights onto ERF level 1 from REMORA level 0")
_level1_cover(erf_only o2a _covers)
foreach(_v IN LISTS _covers)
  if(NOT "${_v}" MATCHES "${_one}")
    message(FATAL_ERROR "With only ERF refined, its level-1 covered fraction is ${_v}, "
                        "not 1: ${_covers}")
  endif()
endforeach()

# Patches offset by half their width in x: REMORA's level-1 cells west of ERF's patch have
# no ERF level-1 cells over them
_run_case(offset TRUE _log "driver.atm2ocn_mode=state" "driver.exchange_resolution=finest"
  "driver.plot_int_exchange=1" "erf.box1.in_box_lo=20000" "4000" "erf.box1.in_box_hi=40000" "16000")
_level1_cover(offset a2o _covers)
set(_covered FALSE)
set(_uncovered FALSE)
foreach(_v IN LISTS _covers)
  if("${_v}" MATCHES "${_one}")
    set(_covered TRUE)
  elseif("${_v}" MATCHES "^0\\.0+e[+]00$")
    set(_uncovered TRUE)
  endif()
endforeach()
if(NOT _covered OR NOT _uncovered)
  message(FATAL_ERROR "With the patches offset, REMORA's level-1 covered fraction should be 1 "
                      "in part of the patch and 0 in another: ${_covers}")
endif()

# Patches apart in x
_run_case(apart TRUE _log "driver.atm2ocn_mode=state" "driver.exchange_resolution=finest"
  "erf.box1.in_box_lo=34000" "4000" "erf.box1.in_box_hi=46000" "16000")
_expect_in_log(apart "no destination cell overlaps a source cell on this level")
file(READ "${_log}" _contents)
if(_contents MATCHES "carries no forcing")
  message(FATAL_ERROR "With the patches apart, the driver warns that the exchange carries no "
                      "forcing:\n${_contents}")
endif()

# 7. REMORA with 40 cells in x to ERF's 50. On grids that line up, the mean of level 1's
#    remapped values is level 0's own, and the check would pass without the averaging.
_run_case(averaged TRUE _log "driver.atm2ocn_mode=state" "driver.exchange_resolution=finest"
  "driver.plot_int_exchange=1" "remora.n_cell=40" "20" "40")
execute_process(COMMAND "${AVERAGE_DOWN_EXE}" mean "${_work_dir}/averaged/exchange_a2o00001"
                        "${_work_dir}/averaged/exchange_o2a00001"
                OUTPUT_VARIABLE _text ERROR_VARIABLE _text RESULT_VARIABLE _result)
if(NOT _result EQUAL 0)
  message(FATAL_ERROR "The exchanged fields on level 0 are not the mean of level 1's:\n${_text}")
endif()

# On the west side REMORA's patch starts inside an ERF level-0 cell, and on the east side ERF's
# ends inside a REMORA one. The two runs' solutions differ slightly by the time of these
# exchanges, by about 2e-12 of the SST and 4e-10 of the wind, which sets the tolerances. Leaving
# the uncovered part out changes the SST by about 8e-9.
set(_edge_args "driver.atm2ocn_mode=state" "driver.plot_int_exchange=1" "remora.n_cell=40" "20" "40"
  "erf.box1.in_box_hi=29000" "16000"
  "remora.box1.in_box_lo=12500" "4000" "remora.box1.in_box_hi=32500" "16000")
_run_case(edges_level0 TRUE _log ${_edge_args})
_run_case(edges TRUE _log ${_edge_args} "driver.exchange_resolution=finest")
foreach(_case "o2a;1e-10" "a2o;1e-7")
  list(GET _case 0 _dirn)
  list(GET _case 1 _tol)
  execute_process(COMMAND "${AVERAGE_DOWN_EXE}" edge "${_work_dir}/edges/exchange_${_dirn}00001"
                          "${_work_dir}/edges_level0/exchange_${_dirn}00001" ${_tol}
                  OUTPUT_VARIABLE _text ERROR_VARIABLE _text RESULT_VARIABLE _result)
  if(NOT _result EQUAL 0)
    message(FATAL_ERROR "Level 0 is wrong where level 1 is partly covered (${_dirn}):\n${_text}")
  endif()
endforeach()
