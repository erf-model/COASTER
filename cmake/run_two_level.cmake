# Two-level coupled Upwelling runs: a refined patch in both ERF and REMORA, made at
# initialization and kept. Three checks:
#
# 1. ERF's level 1 uses the coupled SST. A two-way and a one-way run differ in level 1's
#    surface temperature by about as much as they do on level 0; were level 1 left on the
#    deck's fixed SST, the two runs would agree there.
# 2. REMORA's level 1 receives the flux contract's fluxes: its surface heat flux is the
#    driver's, not zero.
# 3. Regridding is refused while a solver has more than one level.

foreach(_var COASTER_EXE COASTER_SOURCE_DIR MPIEXEC_EXECUTABLE MPIEXEC_NUMPROC_FLAG)
  if(NOT DEFINED ${_var})
    message(FATAL_ERROR "${_var} is required")
  endif()
endforeach()
if(NOT EXISTS "${COASTER_EXE}")
  message(FATAL_ERROR "Missing driver executable: ${COASTER_EXE}")
endif()

set(_deck_dir "${COASTER_SOURCE_DIR}/Exec/Upwelling")
set(_work_dir "${CMAKE_CURRENT_BINARY_DIR}/two_level")
file(REMOVE_RECURSE "${_work_dir}")
file(MAKE_DIRECTORY "${_work_dir}")
foreach(_fname inputs_twoway inputs_oneway inputs_ERF inputs_REMORA input_sounding_for_ERF)
  file(COPY "${_deck_dir}/${_fname}" DESTINATION "${_work_dir}")
endforeach()

# A patch over the middle of the 50 km x 20 km domain, the same in both solvers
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

# Runs a case in its own directory; _out_log receives the path of its log
function(_run_case _tag _deck _expect_success _out_log)
  set(_dir "${_work_dir}/${_tag}")
  file(MAKE_DIRECTORY "${_dir}")
  foreach(_fname inputs_ERF inputs_REMORA input_sounding_for_ERF ${_deck})
    file(COPY "${_work_dir}/${_fname}" DESTINATION "${_dir}")
  endforeach()
  set(_log "${_dir}/run.log")
  execute_process(
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2 "${COASTER_EXE}" "${_deck}"
            ${_common_args} ${ARGN}
    WORKING_DIRECTORY "${_dir}"
    OUTPUT_FILE "${_log}" ERROR_FILE "${_log}"
    RESULT_VARIABLE _result)
  if(_expect_success AND NOT _result EQUAL 0)
    file(READ "${_log}" _contents)
    message(FATAL_ERROR "Run '${_tag}' failed with exit code ${_result}\n${_contents}")
  endif()
  set(${_out_log} "${_log}" PARENT_SCOPE)
endfunction()

# The minimum and maximum of component _comp over the boxes of a MultiFab header
# (the per-box minima, then the per-box maxima, follow the box list)
function(_header_range _header _comp _out_min _out_max)
  file(STRINGS "${_header}" _lines)
  set(_mins "")
  set(_maxs "")
  set(_block 0)
  set(_in_block FALSE)
  foreach(_line IN LISTS _lines)
    if(_line MATCHES "^[0-9]+,[0-9]+$")
      math(EXPR _block "${_block} + 1")
      set(_in_block TRUE)
      continue()
    endif()
    if(_in_block AND _line MATCHES ",")
      string(REPLACE "," ";" _vals "${_line}")
      list(GET _vals ${_comp} _v)
      if(_block EQUAL 1)
        list(APPEND _mins "${_v}")
      else()
        list(APPEND _maxs "${_v}")
      endif()
    else()
      set(_in_block FALSE)
    endif()
  endforeach()
  if(NOT _mins OR NOT _maxs)
    message(FATAL_ERROR "Could not read the ranges in ${_header}")
  endif()
  set(_lo "")
  foreach(_v IN LISTS _mins)
    if(_lo STREQUAL "" OR _v LESS _lo)
      set(_lo "${_v}")
    endif()
  endforeach()
  set(_hi "")
  foreach(_v IN LISTS _maxs)
    if(_hi STREQUAL "" OR _v GREATER _hi)
      set(_hi "${_v}")
    endif()
  endforeach()
  set(${_out_min} "${_lo}" PARENT_SCOPE)
  set(${_out_max} "${_hi}" PARENT_SCOPE)
endfunction()

# 1. Coupled SST on ERF's level 1
_run_case(twoway inputs_twoway TRUE _log "driver.atm2ocn_mode=state")
_run_case(oneway inputs_oneway TRUE _log "driver.atm2ocn_mode=state")
foreach(_tag twoway oneway)
  foreach(_lev 0 1)
    set(_h "${_work_dir}/${_tag}/tsurf00020/Level_${_lev}/Cell_H")
    if(NOT EXISTS "${_h}")
      message(FATAL_ERROR "Missing ${_h}: the run wrote no level-${_lev} t_surf")
    endif()
    _header_range("${_h}" 0 _lo_${_tag}_${_lev} _hi_${_tag}_${_lev})
    message(STATUS "${_tag} level ${_lev} t_surf: [${_lo_${_tag}_${_lev}}, ${_hi_${_tag}_${_lev}}]")
  endforeach()
endforeach()
# On level 0 the two runs' ranges are apart; level 1 must be apart the same way
if(_lo_twoway_0 GREATER _hi_oneway_0)
  if(NOT _lo_twoway_1 GREATER _hi_oneway_1)
    message(FATAL_ERROR "Level 1 t_surf of the two-way run overlaps the one-way run's, while "
                        "level 0's lies above it: level 1 is not using the coupled SST.")
  endif()
elseif(_hi_twoway_0 LESS _lo_oneway_0)
  if(NOT _hi_twoway_1 LESS _lo_oneway_1)
    message(FATAL_ERROR "Level 1 t_surf of the two-way run overlaps the one-way run's, while "
                        "level 0's lies below it: level 1 is not using the coupled SST.")
  endif()
else()
  message(FATAL_ERROR "Level 0 t_surf ranges of the two-way and one-way runs overlap, so this "
                      "deck cannot show whether level 1 is coupled.")
endif()

# 2. Flux-contract fluxes on REMORA's level 1. The 2D rho fields are plotted in the order
#    h, stflux_temp, lrflux, lhflux, srflux, shflux (Exec/Upwelling/inputs_REMORA).
_run_case(flux inputs_twoway TRUE _log "driver.atm2ocn_mode=flux")
set(_h "${_work_dir}/flux/remoraplt00002/Level_1/rho2d_H")
if(NOT EXISTS "${_h}")
  message(FATAL_ERROR "Missing ${_h}: the run wrote no level-1 surface fields")
endif()
foreach(_comp 1 3 5)
  _header_range("${_h}" ${_comp} _lo _hi)
  if(_lo EQUAL 0 AND _hi EQUAL 0)
    message(FATAL_ERROR "REMORA level 1 surface flux component ${_comp} is zero everywhere: "
                        "the driver's fluxes did not reach level 1.")
  endif()
endforeach()

# 3. No regridding with more than one level
_run_case(regrid inputs_twoway FALSE _log "driver.atm2ocn_mode=state" "erf.regrid_int=2")
file(READ "${_log}" _contents)
if(NOT _contents MATCHES "A coupled run keeps the grids made at initialization")
  message(FATAL_ERROR "A two-level run with erf.regrid_int=2 was not refused:\n${_contents}")
endif()
