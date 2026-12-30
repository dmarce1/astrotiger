# Check both the signed heat diagnostic and the process exit status.
# The driver performs its global energy check after reporting the heat.
set(problem sod)
if(gravity)
  set(problem sod_3d)
  set(extra --gravity.selfGravity=true --amr.levels=1 --amr.threshold=0.01)
endif()
execute_process(COMMAND "${driver}" --hpx:threads=1 --hpx:use-process-mask --output.enabled=false
  --run.problem=${problem} --amr.layout=octree --grid.cellsPerAxis=4 ${extra}
  --burn.hydro=true "--burn.fuel={{0.98,He-4},{0.02,C-12}}" --hydro.densityUnit=2e7
  --hydro.velocityUnit=4e8 --burn.timeUnit=1e-6 --run.finalTime=1e-5
  OUTPUT_VARIABLE log RESULT_VARIABLE status)
if(NOT status STREQUAL "0" OR NOT log MATCHES "burn[.]network=${network} "
    OR NOT log MATCHES "nuclear_heat=([1-9]|0[.]0*[1-9])" OR NOT log MATCHES "steps=[1-9]")
  message(FATAL_ERROR "Coupled ${network} run failed (${status})\n${log}")
endif()
if(gravity AND (NOT log MATCHES "gravity=periodic" OR NOT log MATCHES "finest_level=1"
    OR NOT log MATCHES "composition=local" OR NOT log MATCHES "potential_energy=-"
    OR NOT log MATCHES "gravity_constant=1[.]33[0-9]+e-12" OR NOT log MATCHES "energy_balance_error="))
  message(FATAL_ERROR "Missing reacting AMR gravity diagnostics\n${log}")
endif()
