# Exercise the full EB solve exactly once. A deliberately noncubic fresh-start
# count on restart detects accidental regeneration, even for deterministic ICs.
set(dir "${CMAKE_CURRENT_BINARY_DIR}/test_lpt")
set(start "${driver}")
if(launcher)
  separate_arguments(launch NATIVE_COMMAND "${launcher}")
  set(start ${launch} "${driver}" --hpx:localities=2 --hpx:ini=hpx.parcel.mpi.enable=1)
  set(dir "${CMAKE_CURRENT_BINARY_DIR}/test_lpt_distributed")
endif()
set(cmd ${start} --hpx:threads=1 --hpx:use-process-mask --run.problem=dark_matter
  --run.mode=2lpt --grid.cellsPerAxis=8 --run.finalTime=4 --output.interval=1)
file(MAKE_DIRECTORY "${dir}/full" "${dir}/restart")
execute_process(COMMAND ${cmd} --initial.particleCount=512 --checkpoint.interval=1
  WORKING_DIRECTORY "${dir}/full" OUTPUT_VARIABLE full RESULT_VARIABLE status)
string(REGEX MATCH "steps=([0-9]+) " match "${full}")
if(NOT status EQUAL 0 OR NOT match OR CMAKE_MATCH_1 LESS 2)
  message(FATAL_ERROR "Expected multiple steps of the 2LPT trajectory\n${full}")
endif()
set(last "dark_matter.${CMAKE_MATCH_1}.csv")
file(STRINGS "${dir}/full/dark_matter.0.csv" rows)
list(LENGTH rows count)
list(GET rows 1 first)
if(NOT count EQUAL 513 OR NOT first MATCHES "^0,0,0[.]02," OR first MATCHES ",0,0,0$")
  message(FATAL_ERROR "Missing initial EB particles or velocities: ${first}")
endif()
execute_process(COMMAND ${cmd} --initial.particleCount=7 --lpt.sigma8=0 --lpt.seed=99
  "--checkpoint.restart=${dir}/full/dark_matter.1.chk.h5" --checkpoint.interval=0
  WORKING_DIRECTORY "${dir}/restart" OUTPUT_VARIABLE resumed RESULT_VARIABLE status)
if(NOT status EQUAL 0 OR NOT full STREQUAL resumed)
  message(FATAL_ERROR "2LPT restart changed diagnostics\n${full}\n${resumed}")
endif()
foreach(file IN ITEMS dark_matter.1.csv "${last}")
  execute_process(COMMAND "${CMAKE_COMMAND}" -E compare_files
    "${dir}/full/${file}" "${dir}/restart/${file}" RESULT_VARIABLE status)
  if(NOT status EQUAL 0)
    message(FATAL_ERROR "2LPT restart changed ${file}")
  endif()
endforeach()
