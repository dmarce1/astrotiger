# Exercise config files, CLI precedence, actual timestepping and on-disk profiles.
set(dir "${CMAKE_CURRENT_BINARY_DIR}/test_profiles")
file(MAKE_DIRECTORY "${dir}")
# On Linux opening a directory as an input stream can succeed until the first read.
execute_process(COMMAND "${driver}" --hpx:threads=1 --hpx:use-process-mask
  --run.listProblems "--run.configFile=${dir}"
  RESULT_VARIABLE status ERROR_VARIABLE err OUTPUT_VARIABLE log)
if(NOT status EQUAL 1 OR NOT err MATCHES "configuration file" OR log MATCHES "description")
  message(FATAL_ERROR "Unreadable configuration accepted (${status})\n${log}\n${err}")
endif()

file(WRITE "${dir}/run.ini" [=[
run.problem=gaussian_pulse
output.enabled=false
[run]
finalTime=0.01
[hydro.dualEnergy]
pressureSwitch=0.002
updateSwitch=0.2
]=])
function(run_profile name header)
  file(REMOVE "${dir}/${name}.csv")
  execute_process(COMMAND "${driver}" --hpx:threads=1 --hpx:use-process-mask ${ARGN}
    WORKING_DIRECTORY "${dir}" OUTPUT_VARIABLE log RESULT_VARIABLE status)
  if(NOT status EQUAL 0 OR NOT log MATCHES "problem=${name} ")
    message(FATAL_ERROR "${name} failed (${status})\n${log}")
  endif()
  file(STRINGS "${dir}/${name}.csv" rows)
  list(LENGTH rows count)
  list(GET rows 0 fields)
  if(NOT count EQUAL 257 OR NOT fields STREQUAL header)
    message(FATAL_ERROR "Incorrect ${name} profile")
  endif()
  set(output "${log}" PARENT_SCOPE)
endfunction()

run_profile(gaussian_pulse "x,E,F,E_telegraph,F_telegraph"
  --run.configFile=run.ini --run.finalTime=0.2 --output.enabled=true)
if(NOT output MATCHES "final_time=0.2 " OR
   NOT output MATCHES "telegraph_l2_E=([0-9.e+-]+) telegraph_l2_F=([0-9.e+-]+)" OR
   CMAKE_MATCH_1 GREATER 1e-7 OR CMAKE_MATCH_2 GREATER 1e-7)
  message(FATAL_ERROR "P1 telegraph comparison failed\n${output}")
endif()

run_profile(marshak "x,E,F,material" --run.problem=marshak)
if(NOT output MATCHES "material_left=([0-9.e+-]+) material_right=([0-9.e+-]+)" OR
   CMAKE_MATCH_1 LESS 3 OR CMAKE_MATCH_1 GREATER 4 OR CMAKE_MATCH_2 GREATER 1e-10)
  message(FATAL_ERROR "Marshak heating or cold boundary failed\n${output}")
endif()

# Stationary scattering and source-free transport depend on t/R. Check the
# full profiles, including the P1 comparison and all retained M and P moments.
foreach(name radiation_front gaussian_pulse_m1 gaussian_pulse_m2 gaussian_pulse_m3 gaussian_pulse_m4
    gaussian_pulse_p1 gaussian_pulse_p2 gaussian_pulse_p3 gaussian_pulse_p4)
  if(name STREQUAL "radiation_front")
    set(header "x,E,F")
  elseif(name MATCHES "^gaussian_pulse_[mp]1$")
    set(header "x,E,F,E_telegraph,F_telegraph")
  elseif(name MATCHES "^gaussian_pulse_[mp]2$")
    set(header "x,E,F,Pxx,E_telegraph,F_telegraph")
  elseif(name MATCHES "^gaussian_pulse_[mp]3$")
    set(header "x,E,F,Pxx,Qxxx,E_telegraph,F_telegraph")
  else()
    set(header "x,E,F,Pxx,Qxxx,Rxxxx,E_telegraph,F_telegraph")
  endif()
  run_profile(${name} "${header}" --run.problem=${name} --run.finalTime=0.0078125)
  file(READ "${dir}/${name}.csv" full)
  run_profile(${name} "${header}" --run.problem=${name} --run.finalTime=0.03125
    --radiation.clightRsla=4)
  file(READ "${dir}/${name}.csv" reduced)
  if(NOT full STREQUAL reduced)
    message(FATAL_ERROR "Reduced-speed timing mismatch in ${name}")
  endif()
endforeach()

# Reject invalid material inputs before truncating a previous result.
function(reject_material reason)
  file(WRITE "${dir}/radiation_m1.csv" "previous profile\n")
  execute_process(COMMAND "${driver}" --hpx:threads=1 --hpx:use-process-mask
    --run.problem=radiation_m1 --run.finalTime=0.001 --radiation.groupEdges=3 ${ARGN}
    WORKING_DIRECTORY "${dir}" OUTPUT_VARIABLE log ERROR_VARIABLE err RESULT_VARIABLE status)
  file(READ "${dir}/radiation_m1.csv" content)
  if(NOT status EQUAL 1 OR NOT err MATCHES "${reason}" OR NOT content STREQUAL "previous profile\n")
    message(FATAL_ERROR "Expected rejection without losing prior data (${status})\n${log}\n${err}")
  endif()
endfunction()
reject_material("frequency-independent scattering"
  --radiation.compton=true --radiation.scattering=10,20)
reject_material("outside code-unit range" --radiation.gasTemperature=1e100)

# The thermal energy and density are normal at both scales. Forming T^4
# or multiplying the temperature by the density first can overflow or underflow.
foreach(temp 1e-55 1e78)
  execute_process(COMMAND "${driver}" --hpx:threads=1 --hpx:use-process-mask
    --run.problem=radiation_m1 --run.finalTime=0.001 --radiation.groupEdges=3
    --radiation.gasTemperature=${temp} --radiation.absorption=0 --radiation.scattering=0
    --output.enabled=false WORKING_DIRECTORY "${dir}"
    OUTPUT_VARIABLE log ERROR_VARIABLE err RESULT_VARIABLE status)
  if(NOT status EQUAL 0 OR NOT log MATCHES "steps=")
    message(FATAL_ERROR "Representable material at T=${temp} failed (${status})\n${log}\n${err}")
  endif()
endforeach()

# A short profile can fit entirely in the stream buffer until close.
if(CMAKE_HOST_SYSTEM_NAME STREQUAL "Linux" AND EXISTS "/dev/full")
  set(full "${dir}/full")
  file(MAKE_DIRECTORY "${full}")
  foreach(name radiation_m1 line_source_m1)
    set(mesh)
    if(name STREQUAL "line_source_m1")
      set(mesh --grid.cellsPerAxis=4)
    endif()
    file(CREATE_LINK "/dev/full" "${full}/${name}.csv" SYMBOLIC)
    execute_process(COMMAND "${driver}" --hpx:threads=1 --hpx:use-process-mask
      --run.problem=${name} ${mesh} --run.finalTime=0.001
      WORKING_DIRECTORY "${full}" OUTPUT_VARIABLE log ERROR_VARIABLE err RESULT_VARIABLE status)
    file(REMOVE "${full}/${name}.csv")
    if(NOT status EQUAL 1 OR NOT err MATCHES "astrotiger:" OR log MATCHES "steps=")
      message(FATAL_ERROR "Expected the profile write to fail (status ${status})\n${log}\n${err}")
    endif()
  endforeach()
endif()
