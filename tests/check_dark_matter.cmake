# Restart from the first step of the same trajectory, keeping all step limits.
set(cmd "${driver}" --hpx:threads=1 --hpx:use-process-mask --run.problem=dark_matter
  --grid.cellsPerAxis=8 --grid.boxLength=2 --grid.order=4 --grid.scale.initial=0.5
  --grid.scale.hubbleConstant=1 --run.finalTime=0.15)
set(dir "${CMAKE_CURRENT_BINARY_DIR}/test_dark_matter")
file(MAKE_DIRECTORY "${dir}/full" "${dir}/restart")
execute_process(COMMAND ${cmd} --initial.particleCount=101 --initial.totalMass=0.01
  --checkpoint.interval=1 --output.interval=1 WORKING_DIRECTORY "${dir}/full"
  OUTPUT_VARIABLE full RESULT_VARIABLE status)
string(REGEX MATCH "steps=([0-9]+) " match "${full}")
if(NOT status EQUAL 0 OR NOT match OR CMAKE_MATCH_1 LESS 2)
  message(FATAL_ERROR "Expected multiple particle steps\n${full}")
endif()
set(last "dark_matter.${CMAKE_MATCH_1}.csv")
set(restart "--checkpoint.restart=${dir}/full/dark_matter.1.chk.h5")
execute_process(COMMAND ${cmd} ${restart} --checkpoint.interval=0
  WORKING_DIRECTORY "${dir}/restart" OUTPUT_VARIABLE resumed RESULT_VARIABLE status)
if(NOT status EQUAL 0 OR NOT full STREQUAL resumed)
  message(FATAL_ERROR "Particle restart changed diagnostics\n${full}\n${resumed}")
endif()
foreach(file IN ITEMS dark_matter.1.csv "${last}")
  execute_process(COMMAND "${CMAKE_COMMAND}" -E compare_files
    "${dir}/full/${file}" "${dir}/restart/${file}" RESULT_VARIABLE status)
  if(NOT status EQUAL 0)
    message(FATAL_ERROR "Particle restart changed ${file}")
  endif()
endforeach()
file(STRINGS "${dir}/full/${last}" rows)
list(LENGTH rows count)
if(NOT count EQUAL 102)
  message(FATAL_ERROR "Expected a header and 101 particles")
endif()
