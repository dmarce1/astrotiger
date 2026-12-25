# Exercise INI selection, command-line overrides, and restart metadata.
set(dir "${CMAKE_CURRENT_BINARY_DIR}/test_helmholtz")
file(MAKE_DIRECTORY "${dir}")
file(WRITE "${dir}/run.ini" [=[
[run]
problem=sod
finalTime=0.0001
[hydro]
eos=helmholtz
abar=4
zbar=2
densityUnit=20000
velocityUnit=250000000
]=])
set(cmd "${driver}" --hpx:threads=1 --hpx:use-process-mask --run.configFile=run.ini)
execute_process(COMMAND ${cmd} --checkpoint.interval=1 WORKING_DIRECTORY "${dir}"
  OUTPUT_VARIABLE log RESULT_VARIABLE status)
if(NOT status EQUAL 0 OR NOT log MATCHES "hydro[.]eos=helmholtz hydro[.]abar=4 hydro[.]zbar=2 "
    OR NOT log MATCHES "steps=1 " OR NOT EXISTS "${dir}/helmholtz_sod.1.silo")
  message(FATAL_ERROR "Helmholtz config or output failed\n${log}")
endif()
set(resume --output.enabled=false --checkpoint.restart=helmholtz_sod.1.chk.h5 --run.finalTime=0.0002)
execute_process(COMMAND ${cmd} ${resume} WORKING_DIRECTORY "${dir}"
  OUTPUT_VARIABLE log RESULT_VARIABLE status)
if(NOT status EQUAL 0 OR NOT log MATCHES "steps=2 ")
  message(FATAL_ERROR "Helmholtz restart failed\n${log}")
endif()
foreach(key abar=6 zbar=1 densityUnit=10000 velocityUnit=200000000 eos=ideal)
  execute_process(COMMAND ${cmd} ${resume} --hydro.${key} WORKING_DIRECTORY "${dir}"
    ERROR_VARIABLE error RESULT_VARIABLE status)
  if(status EQUAL 0 OR NOT error MATCHES "Incompatible (fields|helmholtz_)")
    message(FATAL_ERROR "Expected incompatible checkpoint for ${key}\n${error}")
  endif()
endforeach()
