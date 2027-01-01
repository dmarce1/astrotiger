# Exercise the same option through a config file, snapshot and restart.
set(dir "${CMAKE_CURRENT_BINARY_DIR}/test_srhd")
file(MAKE_DIRECTORY "${dir}")
file(WRITE "${dir}/run.ini" [=[
[run]
problem=sod
mode=srhd
finalTime=0.00013
[hydro]
gamma=1.4
]=])
set(cmd "${driver}" --hpx:threads=1 --hpx:use-process-mask)
execute_process(COMMAND ${cmd} --run.configFile=run.ini --checkpoint.interval=1
  WORKING_DIRECTORY "${dir}" OUTPUT_VARIABLE log RESULT_VARIABLE status)
if(NOT status EQUAL 0 OR NOT log MATCHES "mode=srhd hydro[.]gamma=1[.]4 " OR
    NOT log MATCHES "hydro[.]srhdSolver=hllc" OR
    NOT log MATCHES "steps=1 " OR NOT EXISTS "${dir}/srhd_sod.1.silo")
  message(FATAL_ERROR "SRHD config or output failed\n${log}")
endif()
set(resume --checkpoint.restart=srhd_sod.1.chk.h5 --run.finalTime=0.0004)
execute_process(COMMAND ${cmd} --run.configFile=run.ini ${resume} --checkpoint.interval=1
  WORKING_DIRECTORY "${dir}" OUTPUT_VARIABLE log RESULT_VARIABLE status)
if(NOT status EQUAL 0 OR NOT log MATCHES "hydro[.]srhdSolver=hllc" OR NOT log MATCHES "steps=2 ")
  message(FATAL_ERROR "SRHD restart failed\n${log}")
endif()
# A rounded final increment would store a time one ulp past 0.0004.
execute_process(COMMAND ${cmd} --run.configFile=run.ini --output.enabled=false
  --checkpoint.restart=srhd_sod.2.chk.h5 --run.finalTime=0.0004
  WORKING_DIRECTORY "${dir}" OUTPUT_VARIABLE log RESULT_VARIABLE status)
if(NOT status EQUAL 0 OR NOT log MATCHES "steps=2 ")
  message(FATAL_ERROR "Restart at the exact endpoint failed\n${log}")
endif()
list(APPEND resume --output.enabled=false)
file(READ "${dir}/run.ini" newtonian)
string(REPLACE "mode=srhd" "mode=newtonian" newtonian "${newtonian}")
string(REPLACE "gamma=1.4" "gamma=1.6666666666666667" newtonian "${newtonian}")
file(WRITE "${dir}/newtonian.ini" "${newtonian}")
execute_process(COMMAND ${cmd} --run.configFile=newtonian.ini ${resume}
  WORKING_DIRECTORY "${dir}" ERROR_VARIABLE error RESULT_VARIABLE status)
if(status EQUAL 0 OR NOT error MATCHES "Incompatible fields")
  message(FATAL_ERROR "Expected incompatible checkpoint fields\n${error}")
endif()
execute_process(COMMAND ${cmd} --run.configFile=run.ini ${resume} --hydro.gamma=1.5
  WORKING_DIRECTORY "${dir}" ERROR_VARIABLE error RESULT_VARIABLE status)
if(status EQUAL 0 OR NOT error MATCHES "Incompatible fluid_gamma")
  message(FATAL_ERROR "Expected incompatible checkpoint fluid_gamma\n${error}")
endif()

# The checkpoint stores the conserved fields, independent of solver choice.
file(APPEND "${dir}/run.ini" "srhdSolver=hll\n")
execute_process(COMMAND ${cmd} --run.configFile=run.ini ${resume}
  WORKING_DIRECTORY "${dir}" OUTPUT_VARIABLE log RESULT_VARIABLE status)
if(NOT status EQUAL 0 OR NOT log MATCHES "hydro[.]srhdSolver=hll[\r\n]" OR NOT log MATCHES "steps=2 ")
  message(FATAL_ERROR "SRHD HLLC to HLL restart failed\n${log}")
endif()

# Patch restarts must retain the relativistic fields, gamma and mesh.
set(patch ${cmd} --run.configFile=run.ini --amr.levels=1 --grid.cellsPerAxis=32)
execute_process(COMMAND ${patch} --checkpoint.interval=1
  WORKING_DIRECTORY "${dir}" OUTPUT_VARIABLE log RESULT_VARIABLE status)
if(NOT status EQUAL 0 OR NOT log MATCHES "finest_level=1" OR NOT log MATCHES "steps=1 ")
  message(FATAL_ERROR "SRHD patch output failed\n${log}")
endif()
execute_process(COMMAND ${patch} ${resume} --hydro.srhdSolver=hllc
  WORKING_DIRECTORY "${dir}" OUTPUT_VARIABLE log RESULT_VARIABLE status)
if(NOT status EQUAL 0 OR NOT log MATCHES "steps=2 " OR NOT log MATCHES "hydro[.]srhdSolver=hllc")
  message(FATAL_ERROR "SRHD patch HLL to HLLC restart failed\n${log}")
endif()
execute_process(COMMAND ${patch} ${resume} --hydro.gamma=1.5
  WORKING_DIRECTORY "${dir}" ERROR_VARIABLE error RESULT_VARIABLE status)
if(status EQUAL 0 OR NOT error MATCHES "Incompatible gamma")
  message(FATAL_ERROR "Expected incompatible SRHD patch gamma\n${error}")
endif()
