# Two-level coupled Upwelling runs: a refined patch in both ERF and REMORA. The checks:
#
# 1. ERF's level 1 uses the coupled SST. A two-way and a one-way run differ in level 1's
#    surface temperature by about as much as they do on level 0; were level 1 left on the
#    deck's fixed SST, the two runs would agree there.
# 2. REMORA's level 1 receives the flux contract's fluxes: its surface heat and salt fluxes
#    are not zero, and its salt flux lies within level 0's.
# 3. REMORA's default of regridding every 2 steps is turned off. A level 1 that appears in
#    a regrid between exchanges uses the coupled fields from its first step: ERF's surface
#    temperature on it is near level 0's, rather than at the deck's fixed value, and
#    REMORA's heat fluxes on it are not zero.
# 4. The refinement ratios: amr.ref_ratio is used in x and y, and a short
#    amr.ref_ratio_vect or a ratio below 1 stops the run with a message naming the key.
# 5. The finer levels keep time with level 0: with two ocean steps and ten atmosphere steps
#    per exchange and a time ratio of 3 that differs from the spatial ratio, each solver's
#    level 1 has taken three steps per level-0 step and ends at level 0's time. The fluxes
#    are averaged over the exchange, and REMORA's level 1 receives the average: its heat
#    fluxes are not zero and lie within level 0's.
# 6. A restart from a two-level checkpoint with fewer levels allowed stops with a message
#    naming the key, instead of failing inside ERF while reading the checkpoint. A restart
#    from a one-level checkpoint with more levels allowed warns, and runs on one level.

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
  # _single_process: run one process without mpiexec (see _expect_abort)
  set(_cmd "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2)
  if(_single_process)
    set(_cmd "")
  elseif(DEFINED MPIEXEC_PREFLAGS AND NOT "${MPIEXEC_PREFLAGS}" STREQUAL "")
    separate_arguments(_mpiexec_preflags UNIX_COMMAND "${MPIEXEC_PREFLAGS}")
    list(APPEND _cmd ${_mpiexec_preflags})
  endif()
  execute_process(
    COMMAND ${_cmd} "${COASTER_EXE}" "${_deck}" ${_common_args} ${ARGN}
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
  if("${_mins}" STREQUAL "" OR "${_maxs}" STREQUAL "")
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

# Fails unless component _comp of level 1 is not zero everywhere and lies within level 0's
# range widened to 0: level 1 is filled from level 0 by interpolation, then masked
function(_check_within_level0 _h0 _h1 _comp _name)
  _header_range("${_h0}" ${_comp} _lo0 _hi0)
  _header_range("${_h1}" ${_comp} _lo1 _hi1)
  message(STATUS "${_name} level 0: [${_lo0}, ${_hi0}], level 1: [${_lo1}, ${_hi1}]")
  if(_lo1 EQUAL 0 AND _hi1 EQUAL 0)
    message(FATAL_ERROR "REMORA level 1 ${_name} is zero everywhere: the driver's fluxes "
                        "did not reach level 1.")
  endif()
  if(_lo0 GREATER 0)
    set(_lo0 0)
  endif()
  if(_hi0 LESS 0)
    set(_hi0 0)
  endif()
  if(_lo1 LESS _lo0 OR _hi1 GREATER _hi0)
    message(FATAL_ERROR "REMORA level 1 ${_name} [${_lo1}, ${_hi1}] lies outside level 0's "
                        "[${_lo0}, ${_hi0}]: level 1 is not filled from level 0's.")
  endif()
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

# The default regrid interval was turned off: REMORA prints a note when its default regrids
foreach(_tag twoway oneway)
  file(READ "${_work_dir}/${_tag}/run.log" _contents)
  if(_contents MATCHES "regrids every")
    message(FATAL_ERROR "Run '${_tag}' left REMORA's default amr.regrid_int on:\n${_contents}")
  endif()
endforeach()

# 2. Flux-contract fluxes on REMORA's level 1. The 2D rho fields are plotted in the order
#    h, stflux_temp, stflux_salt, lrflux, lhflux, srflux, shflux. The ratio is given as
#    amr.ref_ratio, which must become 2 2 1 for both solvers.
_run_case(flux inputs_twoway TRUE _log "driver.atm2ocn_mode=flux" "amr.ref_ratio=2"
  "remora.plot_vars_2d=h" "sustr" "svstr" "stflux_temp" "stflux_salt" "srflux" "shflux"
  "lrflux" "lhflux")
file(READ "${_log}" _contents)
foreach(_solver ERF REMORA)
  if(NOT _contents MATCHES "Coupled refinement: ${_solver} max_level=1 ref_ratio\\[0\\]=\\(2,2,1\\)")
    message(FATAL_ERROR "amr.ref_ratio=2 did not give ${_solver} a ratio of 2 2 1:\n${_contents}")
  endif()
endforeach()
foreach(_lev 0 1)
  set(_h_${_lev} "${_work_dir}/flux/remoraplt00002/Level_${_lev}/rho2d_H")
  if(NOT EXISTS "${_h_${_lev}}")
    message(FATAL_ERROR "Missing ${_h_${_lev}}: the run wrote no level-${_lev} surface fields")
  endif()
endforeach()
foreach(_comp 1 2 4 6)
  _header_range("${_h_1}" ${_comp} _lo _hi)
  if(_lo EQUAL 0 AND _hi EQUAL 0)
    message(FATAL_ERROR "REMORA level 1 surface flux component ${_comp} is zero everywhere: "
                        "the driver's fluxes did not reach level 1.")
  endif()
endforeach()
# Level 1 is interpolated from level 0 and masked, so its salt flux lies within level 0's
# range widened to 0
_check_within_level0("${_h_0}" "${_h_1}" 2 "salt flux")

# 5. Level 1 keeps time with level 0. A checkpoint header lists istep, dt and t_new of each
#    level on three lines that end just before the first box array, which starts with "(".
function(_checkpoint_times _header _out_istep _out_tnew)
  file(STRINGS "${_header}" _lines)
  set(_prev2 "")
  set(_prev1 "")
  set(_prev0 "")
  foreach(_line IN LISTS _lines)
    if(_line MATCHES "^\\(")
      break()
    endif()
    set(_prev2 "${_prev1}")
    set(_prev1 "${_prev0}")
    set(_prev0 "${_line}")
  endforeach()
  string(STRIP "${_prev2}" _prev2)
  string(STRIP "${_prev0}" _prev0)
  string(REPLACE " " ";" _istep "${_prev2}")
  string(REPLACE " " ";" _tnew "${_prev0}")
  set(${_out_istep} "${_istep}" PARENT_SCOPE)
  set(${_out_tnew} "${_tnew}" PARENT_SCOPE)
endfunction()

_run_case(timing inputs_twoway TRUE _log "driver.atm2ocn_mode=flux"
  "driver.time_average_atm2ocn_flux=1" "driver.exchange_interval=10" "remora.fixed_dt=5"
  "max_step=2" "erf.dt_ref_ratio=3" "remora.dt_ref_ratio=3"
  "erf.check_int=10" "remora.check_int=2" "remora.plot_int=2"
  "remora.plot_vars_2d=h" "stflux_temp" "shflux")
foreach(_case "erf;erfchk00010;10" "remora;remorachk00002;2")
  list(GET _case 0 _solver)
  list(GET _case 1 _chk)
  list(GET _case 2 _steps)
  set(_h "${_work_dir}/timing/${_chk}/Header")
  if(NOT EXISTS "${_h}")
    message(FATAL_ERROR "Missing ${_h}: the timing run wrote no ${_solver} checkpoint")
  endif()
  _checkpoint_times("${_h}" _istep _tnew)
  message(STATUS "${_solver} istep per level: ${_istep}; t_new per level: ${_tnew}")
  list(GET _istep 0 _i0)
  list(GET _istep 1 _i1)
  list(GET _tnew 0 _t0)
  list(GET _tnew 1 _t1)
  math(EXPR _i1_want "3 * ${_steps}")
  if(NOT _i0 EQUAL _steps OR NOT _i1 EQUAL _i1_want)
    message(FATAL_ERROR "${_solver} took ${_i0} level-0 and ${_i1} level-1 steps; expected "
                        "${_steps} and ${_i1_want}.")
  endif()
  if(NOT _t0 STREQUAL _t1)
    message(FATAL_ERROR "${_solver} level 1 ends at t = ${_t1}, level 0 at t = ${_t0}.")
  endif()
endforeach()
# The 2D rho fields are plotted in the order h, stflux_temp, shflux
foreach(_lev 0 1)
  set(_t_${_lev} "${_work_dir}/timing/remoraplt00002/Level_${_lev}/rho2d_H")
  if(NOT EXISTS "${_t_${_lev}}")
    message(FATAL_ERROR "Missing ${_t_${_lev}}: the timing run wrote no level-${_lev} fluxes")
  endif()
endforeach()
_check_within_level0("${_t_0}" "${_t_1}" 1 "averaged heat flux (stflux_temp)")
_check_within_level0("${_t_0}" "${_t_1}" 2 "averaged sensible heat flux")

# 3. A level 1 that appears at t = 15 s, between the exchanges at 10 s and 20 s. Each solver
#    makes it in a regrid at the start of its first step after 15 s: ERF's at t = 15 s, and
#    REMORA's (10 s steps) at t = 20 s. The surface temperatures at t = 20 s and REMORA's
#    fluxes at t = 30 s are the first output with level 1, and each comes before the
#    exchange after the regrid. The 2D rho fields are plotted in the order h, stflux_temp,
#    shflux.
_run_case(regrid inputs_twoway TRUE _log "driver.atm2ocn_mode=flux" "max_step=3"
  "remora.plot_int=1" "erf.plot2d_int_1=10" "remora.plot_vars_2d=h" "stflux_temp" "shflux"
  "erf.box1.start_time=15" "remora.box1.start_time=15" "erf.regrid_int=1" "amr.regrid_int=1")
foreach(_out tsurf00010/Level_1 remoraplt00002/Level_1)
  if(EXISTS "${_work_dir}/regrid/${_out}")
    message(FATAL_ERROR "The regrid run made ${_out} before t = 15 s")
  endif()
endforeach()
foreach(_lev 0 1)
  set(_h "${_work_dir}/regrid/tsurf00020/Level_${_lev}/Cell_H")
  if(NOT EXISTS "${_h}")
    message(FATAL_ERROR "Missing ${_h}: the regrid run wrote no level-${_lev} t_surf")
  endif()
  _header_range("${_h}" 0 _lo_${_lev} _hi_${_lev})
endforeach()
message(STATUS "regrid t_surf level 0: [${_lo_0}, ${_hi_0}], level 1: [${_lo_1}, ${_hi_1}]")
# An uncoupled level 1 takes the deck's temperature, as the one-way run's level 1 of check 1
# does. Level 1 must lie on the same side of that as level 0. (The deck's temperature is
# absolute and becomes potential with each level's pressure, so level 1 is close to level 0
# but not an exact copy.)
if(_lo_0 GREATER _hi_oneway_1)
  set(_coupled_side TRUE)
  if(NOT _lo_1 GREATER _hi_oneway_1)
    set(_coupled_side FALSE)
  endif()
elseif(_hi_0 LESS _lo_oneway_1)
  set(_coupled_side TRUE)
  if(NOT _hi_1 LESS _lo_oneway_1)
    set(_coupled_side FALSE)
  endif()
else()
  message(FATAL_ERROR "Level 0 t_surf of the regrid run overlaps the one-way run's level 1, so "
                      "this deck cannot show whether the new level 1 is coupled.")
endif()
if(NOT _coupled_side)
  message(FATAL_ERROR "ERF's level 1 t_surf after the regrid [${_lo_1}, ${_hi_1}] is on the "
                      "uncoupled side of the one-way run's [${_lo_oneway_1}, ${_hi_oneway_1}], "
                      "while level 0's [${_lo_0}, ${_hi_0}] is not: the new level 1 is not using "
                      "the coupled SST.")
endif()
foreach(_lev 0 1)
  set(_r_${_lev} "${_work_dir}/regrid/remoraplt00003/Level_${_lev}/rho2d_H")
  if(NOT EXISTS "${_r_${_lev}}")
    message(FATAL_ERROR "Missing ${_r_${_lev}}: the regrid run wrote no level-${_lev} fluxes")
  endif()
endforeach()
_check_within_level0("${_r_0}" "${_r_1}" 1 "heat flux (stflux_temp) after the regrid")
_check_within_level0("${_r_0}" "${_r_1}" 2 "sensible heat flux after the regrid")

# 4. Inputs that must stop the run at startup, with the message each must print. No
# backtrace is written: making one takes over a minute. Each runs as one process without
# mpiexec, which can stop the job before it has passed on the aborting rank's message.
function(_expect_abort _tag _message)
  set(_single_process TRUE)
  _run_case(${_tag} inputs_twoway FALSE _log "driver.atm2ocn_mode=state"
    "amrex.signal_handling=0" ${ARGN})
  file(READ "${_log}" _contents)
  if(NOT _contents MATCHES "${_message}")
    message(FATAL_ERROR "Run '${_tag}' (${ARGN}) did not print '${_message}':\n${_contents}")
  endif()
endfunction()
_expect_abort(short_ratio "amr.ref_ratio_vect has 3 values, but amr.max_level is 2"
  "amr.max_level=2" "amr.ref_ratio_vect=2" "2" "1")
_expect_abort(zero_ratio "remora.ref_ratio has a ratio below 1" "remora.ref_ratio=0")
_expect_abort(zero_ratio_one_level "amr.ref_ratio has a ratio below 1" "amr.max_level=0"
  "amr.ref_ratio=0")

# 6. The timing run (check 5) wrote two-level checkpoints
_expect_abort(restart_fewer_levels
  "erfchk00010 holds levels 0 to 1, but ERF's max_level is 0. Set amr.max_level"
  "amr.max_level=0" "erf.restart=${_work_dir}/timing/erfchk00010"
  "remora.restart=${_work_dir}/timing/remorachk00002" "remora.fixed_dt=5"
  "driver.exchange_interval=10")

# A one-level checkpoint, restarted with the two-level settings
_run_case(one_level_cold inputs_twoway TRUE _log "driver.atm2ocn_mode=state" "amr.max_level=0"
  "max_step=1" "erf.check_int=10" "remora.check_int=1" "remora.plot_int=-1")
_run_case(restart_more_levels inputs_twoway TRUE _log "driver.atm2ocn_mode=state"
  "erf.restart=${_work_dir}/one_level_cold/erfchk00010"
  "remora.restart=${_work_dir}/one_level_cold/remorachk00001")
file(READ "${_log}" _contents)
foreach(_solver ERF REMORA)
  if(NOT _contents MATCHES "holds levels 0 to 0 and ${_solver}'s max_level is 1")
    message(FATAL_ERROR "The restart from a one-level checkpoint gave no ${_solver} warning:\n"
                        "${_contents}")
  endif()
endforeach()
set(_plt "${_work_dir}/restart_more_levels/remoraplt00002")
if(NOT EXISTS "${_plt}/Level_0")
  message(FATAL_ERROR "Missing ${_plt}: the restarted run wrote no REMORA plotfile")
endif()
if(EXISTS "${_plt}/Level_1" OR EXISTS "${_work_dir}/restart_more_levels/tsurf00020/Level_1")
  message(FATAL_ERROR "The restart from a one-level checkpoint made a level 1")
endif()
