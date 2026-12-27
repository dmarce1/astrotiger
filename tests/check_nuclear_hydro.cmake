# Check both the signed heat diagnostic and the process exit status.
# The driver performs its global energy check after reporting the heat.
execute_process(COMMAND "${driver}" --hpx:threads=1 --hpx:use-process-mask --output.enabled=false
  --run.problem=sod --amr.layout=octree --grid.cellsPerAxis=4
  --burn.hydro=true "--burn.fuel={{0.98,He-4},{0.02,C-12}}" --hydro.densityUnit=2e7
  --hydro.velocityUnit=4e8 --burn.timeUnit=1e-6 --run.finalTime=1e-5
  OUTPUT_VARIABLE log RESULT_VARIABLE status)
if(NOT status STREQUAL "0" OR NOT log MATCHES "burn[.]network=${network} "
    OR NOT log MATCHES "nuclear_heat=([1-9]|0[.]0*[1-9])" OR NOT log MATCHES "steps=[1-9]")
  message(FATAL_ERROR "Coupled ${network} run failed (${status})\n${log}")
endif()
