# The shock creates converging cells. Disable the Jeans cutoff for this small
# box so that stellar particles already exist in the first checkpoint.
set(dir "${CMAKE_CURRENT_BINARY_DIR}/test_star_formation")
file(MAKE_DIRECTORY "${dir}/full" "${dir}/restart")
set(base sod_3d_gravity_dm)
set(cmd "${driver}" --hpx:threads=1 --hpx:use-process-mask --hpx:bind=none
  --run.problem=sod_3d --grid.cellsPerAxis=8 --run.finalTime=0.025
  --gravity.darkMatter=true --initial.particleCount=32 --initial.totalMass=0.01
  --hydro.velocityUnit=1e5 --starFormation.enabled=true --starFormation.minimumMass=0
  --starFormation.overdensityThreshold=0 --starFormation.useJeans=false --output.interval=1)
execute_process(COMMAND ${cmd} --checkpoint.interval=1 WORKING_DIRECTORY "${dir}/full"
  OUTPUT_VARIABLE full RESULT_VARIABLE status)
string(REGEX MATCH "steps=([0-9]+) " match "${full}")
if(NOT status EQUAL 0 OR NOT match OR CMAKE_MATCH_1 LESS 2)
  message(FATAL_ERROR "Expected several steps of mixed gas and stars\n${full}")
endif()
set(last "${CMAKE_MATCH_1}")
file(STRINGS "${dir}/full/${base}.1.stars.csv" first LIMIT_COUNT 2)
if(NOT first MATCHES ";32," OR NOT full MATCHES "stars=[1-9][0-9]* .*dark_matter_particles=32")
  message(FATAL_ERROR "Expected stellar IDs to start after the 32 cold particles\n${full}")
endif()
execute_process(COMMAND ${cmd} "--checkpoint.restart=${dir}/full/${base}.1.chk.h5"
  WORKING_DIRECTORY "${dir}/restart" OUTPUT_VARIABLE resumed RESULT_VARIABLE status)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "Could not evolve the mixed checkpoint\n${resumed}")
endif()
foreach(step IN ITEMS 1 "${last}")
  foreach(ext IN ITEMS csv stars.csv)
    set(file "${base}.${step}.${ext}")
    execute_process(COMMAND "${CMAKE_COMMAND}" -E compare_files
      "${dir}/full/${file}" "${dir}/restart/${file}" RESULT_VARIABLE status)
    if(NOT status EQUAL 0)
      message(FATAL_ERROR "Star formation restart changed ${file}")
    endif()
  endforeach()
endforeach()
