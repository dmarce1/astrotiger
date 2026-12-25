# Resume the first synchronized checkpoint on a refined periodic mesh.
function(check_restart problem cleaning)
  set(n 16)
  if(problem STREQUAL "alfven_wave_3d")
    set(n 8)
  endif()
  set(cmd "${driver}" --run.problem=${problem} --run.finalTime=0.006
    --grid.cellsPerAxis=${n} --amr.levels=1 --amr.threshold=0.08 --amr.regridInterval=2
    --hpx:threads=1 --hpx:use-process-mask)
  set(resume --checkpoint.restart=${problem}.1.chk.h5 --output.enabled=false)
  set(dir "${CMAKE_CURRENT_BINARY_DIR}/test_amr_mhd_restart/${problem}/${cleaning}")
  file(MAKE_DIRECTORY "${dir}")
  if(cleaning STREQUAL "ct")
    # Exercise the default on the actual evolution and explicit CT on restart.
    set(select)
    set(other glm)
  else()
    set(select --hydro.mhdCleaning=glm)
    set(other ct)
  endif()
  execute_process(COMMAND ${cmd} ${select} --checkpoint.interval=1 --output.interval=1
    WORKING_DIRECTORY "${dir}" OUTPUT_VARIABLE full RESULT_VARIABLE status)
  if(NOT status EQUAL 0 OR NOT full MATCHES "cleaning=${cleaning}" OR
      NOT full MATCHES "finest_level=1 .*stepping=synchronized" OR
      NOT full MATCHES "steps=([2-9]|[1-9][0-9]+) " OR
      NOT EXISTS "${dir}/${problem}.1.silo" OR NOT EXISTS "${dir}/${problem}.1.chk.h5")
    message(FATAL_ERROR "AMR MHD ${cleaning} snapshot or checkpoint failed\n${full}")
  endif()
  if(problem MATCHES "^alfven_wave" AND
      (NOT full MATCHES "coarse_fine_faces=[1-9]" OR NOT full MATCHES "wave_l1=.* rho_l1="))
    message(FATAL_ERROR "Missing coarse/fine interfaces or wave diagnostics\n${full}")
  endif()
  if(cleaning STREQUAL "ct")
    foreach(diagnostic IN ITEMS divB_modal_max Bn_jump_max)
      string(REGEX MATCH "${diagnostic}=([0-9.eE+-]+)" match "${full}")
      if(NOT match OR NOT CMAKE_MATCH_1 LESS 2e-12)
        message(FATAL_ERROR "Failed CT check for ${diagnostic}\n${full}")
      endif()
    endforeach()
  endif()
  execute_process(COMMAND ${cmd} ${resume} --hydro.mhdCleaning=${cleaning}
    WORKING_DIRECTORY "${dir}" OUTPUT_VARIABLE restarted RESULT_VARIABLE status)
  # Each invocation counts only the layout changes it performs.
  string(REGEX REPLACE "layout_changes=[0-9]+" "" reference "${full}")
  string(REGEX REPLACE "layout_changes=[0-9]+" "" actual "${restarted}")
  if(NOT status EQUAL 0 OR NOT actual STREQUAL reference)
    message(FATAL_ERROR "AMR MHD ${cleaning} restart diagnostics changed\n${full}\n${restarted}")
  endif()
  execute_process(COMMAND ${cmd} ${resume} --hydro.mhdCleaning=${other}
    WORKING_DIRECTORY "${dir}" ERROR_VARIABLE error RESULT_VARIABLE status)
  if(status EQUAL 0 OR NOT error MATCHES "Incompatible mhd_ct")
    message(FATAL_ERROR "Expected rejection of ${cleaning} checkpoint with ${other}\n${error}")
  endif()
endfunction()

check_restart(orszag_tang ct)
check_restart(orszag_tang glm)
check_restart(alfven_wave ct)
check_restart(alfven_wave_3d ct)


foreach(option IN ITEMS --amr.subcycle=true --hydro.integrator=ader)
  execute_process(COMMAND "${driver}" --run.problem=alfven_wave --amr.levels=1
    --output.enabled=false --hpx:threads=1 --hpx:use-process-mask ${option}
    ERROR_VARIABLE error RESULT_VARIABLE status)
  if(status EQUAL 0 OR NOT error MATCHES "synchronized Runge-Kutta")
    message(FATAL_ERROR "Expected rejection of ${option} for MHD AMR\n${error}")
  endif()
endforeach()
