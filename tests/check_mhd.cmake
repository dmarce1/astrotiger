# Compare an interrupted vortex to the same run with exactly the same timesteps.
set(dir "${CMAKE_CURRENT_BINARY_DIR}/test_mhd_restart")
file(MAKE_DIRECTORY "${dir}")
set(cmd "${driver}" --run.problem=orszag-tang --run.finalTime=0.002
  --hpx:threads=1 --hpx:use-process-mask --hydro.gamma=1.4)
execute_process(COMMAND ${cmd} --checkpoint.interval=1 --output.interval=1
  WORKING_DIRECTORY "${dir}" OUTPUT_VARIABLE full RESULT_VARIABLE status)
if(NOT status EQUAL 0 OR NOT full MATCHES "solver=hlld cleaning=ct" OR NOT full MATCHES "steps=[2-9] " OR
    NOT EXISTS "${dir}/orszag_tang.1.silo" OR NOT EXISTS "${dir}/orszag_tang.1.chk.h5")
  message(FATAL_ERROR "MHD snapshot or checkpoint failed\n${full}")
endif()
set(resume --checkpoint.restart=orszag_tang.1.chk.h5 --output.enabled=false)
execute_process(COMMAND ${cmd} ${resume} WORKING_DIRECTORY "${dir}"
  OUTPUT_VARIABLE restarted RESULT_VARIABLE status)
if(NOT status EQUAL 0 OR NOT restarted STREQUAL full)
  message(FATAL_ERROR "MHD restart diagnostics changed\n${full}\n${restarted}")
endif()
execute_process(COMMAND "${driver}" --run.problem=orszag_tang --hpx:threads=1 --hpx:use-process-mask
  ${resume} WORKING_DIRECTORY "${dir}" ERROR_VARIABLE error RESULT_VARIABLE status)
if(status EQUAL 0 OR NOT error MATCHES "Incompatible fluid_gamma")
  message(FATAL_ERROR "Expected a rejected MHD checkpoint after changing gamma\n${error}")
endif()

# Solvers share checkpoint data. Exercise an INI selection and a CLI override
# on the very same HLLD checkpoint, comparing the evolved fields' diagnostics.
file(WRITE "${dir}/solver.ini" "[hydro]\nmhdSolver = hll\n")
execute_process(COMMAND ${cmd} ${resume} --run.configFile=solver.ini
  WORKING_DIRECTORY "${dir}" OUTPUT_VARIABLE hll RESULT_VARIABLE status)
string(REPLACE "solver=hll " "solver=hlld " normalized "${hll}")
if(NOT status EQUAL 0 OR NOT hll MATCHES "solver=hll " OR normalized STREQUAL full)
  message(FATAL_ERROR "HLL restart selection failed\n${hll}")
endif()
# Select GLM for a fresh vortex, then override both INI keys to resume the CT checkpoint.
file(APPEND "${dir}/solver.ini" "mhdCleaning = glm\n")
execute_process(COMMAND ${cmd} --run.configFile=solver.ini --output.enabled=false
  WORKING_DIRECTORY "${dir}" OUTPUT_VARIABLE glm RESULT_VARIABLE status)
if(NOT status EQUAL 0 OR NOT glm MATCHES "solver=hll cleaning=glm")
  message(FATAL_ERROR "INI selection of HLL and GLM failed\n${glm}")
endif()
execute_process(COMMAND ${cmd} ${resume} --run.configFile=solver.ini --hydro.mhdSolver=hlld
  --hydro.mhdCleaning=ct
  WORKING_DIRECTORY "${dir}" OUTPUT_VARIABLE explicit RESULT_VARIABLE status)
if(NOT status EQUAL 0 OR NOT explicit STREQUAL full)
  message(FATAL_ERROR "CLI HLLD and CT overrides failed\n${explicit}")
endif()
execute_process(COMMAND ${cmd} ${resume} --hydro.mhdCleaning=glm WORKING_DIRECTORY "${dir}"
  ERROR_VARIABLE error RESULT_VARIABLE status)
if(status EQUAL 0 OR NOT error MATCHES "Incompatible CT magnetic")
  message(FATAL_ERROR "Expected rejection of CT restart with GLM")
endif()

# GLM checkpoints keep the legacy layout and cannot be resumed as CT.
set(glm_dir "${dir}/glm")
file(MAKE_DIRECTORY "${glm_dir}")
execute_process(COMMAND ${cmd} --hydro.mhdCleaning=glm --checkpoint.interval=1
  WORKING_DIRECTORY "${glm_dir}" OUTPUT_VARIABLE full RESULT_VARIABLE status)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "Failed to write GLM checkpoint")
endif()
execute_process(COMMAND ${cmd} ${resume} --hydro.mhdCleaning=glm WORKING_DIRECTORY "${glm_dir}"
  OUTPUT_VARIABLE restarted RESULT_VARIABLE status)
if(NOT status EQUAL 0 OR NOT restarted STREQUAL full)
  message(FATAL_ERROR "GLM restart diagnostics changed\n${full}\n${restarted}")
endif()
execute_process(COMMAND ${cmd} ${resume} WORKING_DIRECTORY "${glm_dir}"
  ERROR_VARIABLE error RESULT_VARIABLE status)
if(status EQUAL 0 OR NOT error MATCHES "Incompatible CT magnetic")
  message(FATAL_ERROR "Expected rejection of GLM restart with CT")
endif()
