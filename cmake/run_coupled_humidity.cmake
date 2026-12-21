# Regression check for the humidity ERF sends REMORA (the Qair lane of the state contract).
#
# REMORA reads a Qair value below 2 as a relative humidity fraction, so the lane has to
# carry one: a mixing ratio in kg/kg would be taken for nearly dry air without any error.
# The reference is ERF's own rel_humidity plot variable, computed by its plotfile code from
# the state after the same step. Only the moisture model SatAdj writes it for this deck.
#
#   moist     - ERF supplies the lane, and it equals rel_humidity on ERF's lowest level in
#               each cell of a west-east line
#   same_rh   - the same run with the lane left to REMORA and remora.air_humidity set to
#               that relative humidity, which is the same in every cell of this deck:
#               REMORA must end in the same state, since it received the same humidity
#   default   - likewise with REMORA's default humidity: REMORA's state must differ, or
#               the humidity does not matter to this run and same_rh shows nothing
#   uncovered - ERF covers only the western half of the ocean: the cells outside it hold
#               -1, which tells REMORA there is no value there, and those inside it still
#               equal rel_humidity
#   own_rh    - the same with remora.air_humidity set and the lane forced to ERF: in the
#               eastern cells, far enough from ERF's edge, REMORA's surface temperature
#               after the step equals that of own_rh_ref, the same run with the lane left
#               to REMORA, and differs from that of uncovered, which has REMORA's default
#               humidity. So REMORA uses its own humidity where ERF has no value.
#   dry       - without a moisture model the lane stays with REMORA
#   dry_erf   - asking for ERF's lane in that run stops at start-up

foreach(_req COASTER_EXE COASTER_SOURCE_DIR COASTER_INPUT_FILE FEXTRACT_EXE FCOMPARE_EXE)
  if(NOT DEFINED ${_req})
    message(FATAL_ERROR "${_req} is required")
  endif()
endforeach()
foreach(_exe "${COASTER_EXE}" "${FEXTRACT_EXE}" "${FCOMPARE_EXE}")
  if(NOT EXISTS "${_exe}")
    message(FATAL_ERROR "Missing executable: ${_exe}")
  endif()
endforeach()

set(_input_file "${COASTER_SOURCE_DIR}/${COASTER_INPUT_FILE}")
if(NOT EXISTS "${_input_file}")
  message(FATAL_ERROR "Missing deck: ${_input_file}")
endif()
get_filename_component(_input_name "${COASTER_INPUT_FILE}" NAME)
get_filename_component(_deck_dir "${_input_file}" DIRECTORY)

set(_work_dir "${CMAKE_CURRENT_BINARY_DIR}/coupled_humidity")
file(REMOVE_RECURSE "${_work_dir}")
file(MAKE_DIRECTORY "${_work_dir}")

# One ERF step, then one exchange, so the lane and ERF's plotfile hold the same state
set(_common_args
  "max_step=1"
  "driver.atm2ocn_mode=state"
  "driver.plot_int_exchange=1"
  "erf.fixed_dt=1"
  "remora.fixed_dt=1"
  "remora.ndtfast=1"
  "erf.plot_int_1=1"
  "erf.plot_vars_1=qv temp pressure rel_humidity"
  "remora.plot_int=1"
  "erf.check_int=-1"
  "remora.check_int=-1"
)
if(DEFINED COASTER_RRTMGP_DIR AND NOT "${COASTER_RRTMGP_DIR}" STREQUAL "")
  list(APPEND _common_args "erf.rrtmgp_file_path=${COASTER_RRTMGP_DIR}")
else()
  list(APPEND _common_args "erf.radiation_model=None")
endif()

# Run the deck in its own subdirectory. _expect is a regular expression the log must
# match; _outcome says whether the run must complete (pass) or stop (stop).
function(_run_case _tag _outcome _expect)
  set(_dir "${_work_dir}/${_tag}")
  file(MAKE_DIRECTORY "${_dir}")
  foreach(_fname "${_input_name}" "inputs_ERF" "inputs_REMORA" "input_sounding_for_ERF")
    if(NOT EXISTS "${_deck_dir}/${_fname}")
      message(FATAL_ERROR "Missing deck dependency: ${_deck_dir}/${_fname}")
    endif()
    file(COPY "${_deck_dir}/${_fname}" DESTINATION "${_dir}")
  endforeach()
  set(_log "${_dir}/run.log")
  execute_process(
    COMMAND "${COASTER_EXE}" "${_dir}/${_input_name}" ${_common_args} ${ARGN}
    WORKING_DIRECTORY "${_dir}"
    OUTPUT_FILE "${_log}"
    ERROR_FILE "${_log}"
    RESULT_VARIABLE _result
  )
  file(READ "${_log}" _log_contents)
  if(_outcome STREQUAL "pass" AND NOT _result EQUAL 0)
    message(FATAL_ERROR "Run '${_tag}' failed with exit code ${_result}\nLog: ${_log}\n${_log_contents}")
  elseif(_outcome STREQUAL "stop" AND _result EQUAL 0)
    message(FATAL_ERROR "Run '${_tag}' completed but must stop.\nLog: ${_log}")
  endif()
  if(NOT _log_contents MATCHES "${_expect}")
    message(FATAL_ERROR "The log of run '${_tag}' does not match '${_expect}'.\nLog: ${_log}")
  endif()
endfunction()

# The values of a variable along the west-east line of cells through the middle of the
# domain at height _z, to 10 decimals. _z = 0 is ERF's lowest level, and -3.75 REMORA's top.
function(_west_east_line _plotfile _var _z _out)
  set(_slice "${_plotfile}_${_var}.slice")
  execute_process(
    COMMAND "${FEXTRACT_EXE}" -d 0 -z ${_z} -e -p 10 -v "${_var}" -s "${_slice}" "${_plotfile}"
    OUTPUT_VARIABLE _ext
    ERROR_VARIABLE _ext
    RESULT_VARIABLE _ext_result
  )
  if(NOT _ext_result EQUAL 0 OR NOT EXISTS "${_slice}")
    message(FATAL_ERROR "fextract failed for ${_var} in ${_plotfile}\n${_ext}")
  endif()
  file(STRINGS "${_slice}" _rows REGEX "^ *[0-9]")
  set(_values "")
  foreach(_row IN LISTS _rows)
    if(NOT _row MATCHES "^ *[^ ]+ +([^ ]+) *$")
      message(FATAL_ERROR "Unexpected line in ${_slice}: ${_row}")
    endif()
    list(APPEND _values "${CMAKE_MATCH_1}")
  endforeach()
  set(${_out} "${_values}" PARENT_SCOPE)
endfunction()

# Whether REMORA's state after the step agrees between two runs, to round-off
function(_same_ocean _tag_a _tag_b _out)
  execute_process(
    COMMAND "${FCOMPARE_EXE}" --rel_tol 2.0e-10
            "${_work_dir}/${_tag_a}/remoraplt00001" "${_work_dir}/${_tag_b}/remoraplt00001"
    OUTPUT_VARIABLE _cmp
    ERROR_VARIABLE _cmp
    RESULT_VARIABLE _cmp_result
  )
  if(NOT _cmp MATCHES "\n *temp +[^ \n]+ +[^ \n]+")
    message(FATAL_ERROR "fcompare did not compare temp for ${_tag_a} and ${_tag_b}:\n${_cmp}")
  endif()
  if(_cmp_result EQUAL 0)
    set(${_out} TRUE PARENT_SCOPE)
  else()
    set(${_out} FALSE PARENT_SCOPE)
  endif()
endfunction()

set(_from_erf "\n +Qair +ERF +packed by ERF")

# ---- moist: the lane is ERF's relative humidity ------------------------------
_run_case("moist" "pass" "${_from_erf}" "erf.moisture_model=SatAdj")
set(_moist_a2o "${_work_dir}/moist/exchange_a2o00000")
_west_east_line("${_moist_a2o}" "Qair" 0 _moist_lane)
_west_east_line("${_work_dir}/moist/erfplt00001" "rel_humidity" 0 _moist_rh)
list(LENGTH _moist_rh _n_moist)
if(_n_moist EQUAL 0 OR NOT _moist_lane STREQUAL _moist_rh)
  message(FATAL_ERROR
    "The Qair lane is not ERF's relative humidity.\nQair:         ${_moist_lane}\n"
    "rel_humidity: ${_moist_rh}")
endif()
list(REMOVE_DUPLICATES _moist_rh)
list(LENGTH _moist_rh _n_distinct)
if(NOT _n_distinct EQUAL 1)
  message(FATAL_ERROR "The relative humidity varies over the deck, so one constant cannot "
                      "stand for it in run 'same_rh': ${_moist_rh}")
endif()
if(NOT _moist_rh GREATER 0 OR _moist_rh GREATER 1)
  message(FATAL_ERROR "Qair is ${_moist_rh}, outside the fraction range (0,1]")
endif()

# ---- same_rh, default: REMORA uses the lane as a relative humidity ------------
set(_withheld "\n +Qair +REMORA +withheld by driver.atm2ocn_lane_source.Qair=remora")
_run_case("same_rh" "pass" "${_withheld}" "erf.moisture_model=SatAdj"
  "driver.atm2ocn_lane_source.Qair=remora" "remora.air_humidity=${_moist_rh}")
_run_case("default" "pass" "${_withheld}" "erf.moisture_model=SatAdj"
  "driver.atm2ocn_lane_source.Qair=remora")
_same_ocean("moist" "same_rh" _agrees)
if(NOT _agrees)
  message(FATAL_ERROR
    "REMORA's state with ERF's humidity differs from its state with remora.air_humidity "
    "= ${_moist_rh}, so it did not take the lane as that relative humidity.")
endif()
_same_ocean("moist" "default" _agrees)
if(_agrees)
  message(FATAL_ERROR
    "REMORA's state is the same with its default humidity as with ERF's, so this test "
    "cannot tell whether REMORA received the lane.")
endif()

# ---- uncovered: ocean cells outside ERF's domain ------------------------------
set(_west_half "erf.prob_hi=25000 20000 9000" "erf.n_cell=25 20 48")
_run_case("uncovered" "pass" "${_from_erf}" "erf.moisture_model=SatAdj" ${_west_half})
_west_east_line("${_work_dir}/uncovered/exchange_a2o00000" "Qair" 0 _lane)
_west_east_line("${_work_dir}/uncovered/erfplt00001" "rel_humidity" 0 _expected)
list(LENGTH _expected _n_covered)
list(LENGTH _lane _n_ocean)
if(NOT _n_covered GREATER 0 OR NOT _n_covered LESS _n_ocean)
  message(FATAL_ERROR "ERF has ${_n_covered} cells over ${_n_ocean} ocean cells; expected fewer")
endif()
foreach(_i RANGE ${_n_covered} ${_n_ocean})
  if(_i LESS _n_ocean)
    list(APPEND _expected "-1.0000000000e+00")
  endif()
endforeach()
if(NOT _lane STREQUAL _expected)
  message(FATAL_ERROR
    "With ERF over part of the ocean, Qair is\n${_lane}\nexpected\n${_expected}")
endif()

# ---- own_rh: REMORA's humidity where ERF has no value ---------------------------
# Neither the deck's humidity nor the default: 0.5
set(_own_rh 0.5)
_run_case("own_rh" "pass" "\n +Qair +ERF +forced by driver.atm2ocn_lane_source.Qair=erf"
  "erf.moisture_model=SatAdj" ${_west_half}
  "driver.atm2ocn_lane_source.Qair=erf" "remora.air_humidity=${_own_rh}")
_run_case("own_rh_ref" "pass" "${_withheld}" "erf.moisture_model=SatAdj" ${_west_half}
  "driver.atm2ocn_lane_source.Qair=remora" "remora.air_humidity=${_own_rh}")
foreach(_tag uncovered own_rh own_rh_ref)
  _west_east_line("${_work_dir}/${_tag}/remoraplt00001" "temp" -3.75 _sst_${_tag})
endforeach()
# Cells within 5 of ERF's edge may feel the covered cells in one step
math(EXPR _first_far "${_n_covered} + 5")
math(EXPR _last "${_n_ocean} - 1")
if(_first_far GREATER _last)
  message(FATAL_ERROR "No ocean cell lies 5 cells beyond ERF's edge")
endif()
foreach(_i RANGE ${_first_far} ${_last})
  list(GET _sst_own_rh ${_i} _own)
  list(GET _sst_own_rh_ref ${_i} _ref)
  list(GET _sst_uncovered ${_i} _def)
  if(NOT _own STREQUAL _ref)
    message(FATAL_ERROR
      "In ocean cell ${_i}, outside ERF, REMORA's surface temperature is ${_own} with the "
      "lane from ERF and ${_ref} with remora.air_humidity = ${_own_rh} alone, so REMORA "
      "did not use its own humidity where ERF has no value.")
  endif()
  if(_own STREQUAL _def)
    message(FATAL_ERROR
      "In ocean cell ${_i} REMORA's surface temperature is the same with "
      "remora.air_humidity = ${_own_rh} as with the default, so this test cannot tell "
      "which humidity REMORA used there.")
  endif()
endforeach()

# ---- dry: the lane is withheld ------------------------------------------------
# Without a moisture model ERF accepts only a dry sounding: the deck's with its third
# column, the mixing ratio, set to zero
file(STRINGS "${_deck_dir}/input_sounding_for_ERF" _sounding)
set(_dry_sounding "")
foreach(_line IN LISTS _sounding)
  string(REGEX REPLACE "^( *[^ ]+ +[^ ]+ +)[^ ]+" "\\10." _line "${_line}")
  string(APPEND _dry_sounding "${_line}\n")
endforeach()
file(WRITE "${_work_dir}/dry_sounding" "${_dry_sounding}")
set(_dry_args "erf.moisture_model=None" "erf.plot_vars_1=temp pressure"
              "erf.input_sounding_file=${_work_dir}/dry_sounding" "erf.most.surf_moist=0.")
_run_case("dry" "pass" "\n +Qair +REMORA +ERF does not fill it" ${_dry_args})
_run_case("dry_erf" "stop" "ERF's pack does not fill the Qair" ${_dry_args}
  "driver.atm2ocn_lane_source.Qair=erf")

message(STATUS
  "Qair equals ERF's relative humidity (${_moist_rh}) in ${_n_moist} cells, REMORA uses it "
  "as one, ${_n_covered} of ${_n_ocean} cells take it when ERF covers part of the ocean "
  "and the others REMORA's own, and it is withheld without moisture")
