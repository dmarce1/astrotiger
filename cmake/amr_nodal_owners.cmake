# Opt in with -DCMAKE_PROJECT_octoII_INCLUDE=/absolute/path/to/amr_nodal_owners.cmake
# and OCTOII_AMR_LAUNCHER set to the two-locality HPX launcher.
function(octoii_nodal_owner_check)
  if(NOT BUILD_TESTING OR NOT OCTOII_AMR_LAUNCHER)
    return()
  endif()
  foreach(check IN ITEMS owners split mixed)
    set(target check_amr_nodal_${check})
    add_executable(${target} tests/${target}.cpp)
    target_link_libraries(${target} PRIVATE amr_parallel)
    target_compile_options(${target} PRIVATE ${CXX_FLAGS})
  endforeach()
  add_test(NAME AmrDistributed.NodalOwners COMMAND ${amr_launcher}
    $<TARGET_FILE:check_amr_nodal_owners> ${amr_hpx_options})
  add_test(NAME AmrDistributed.NodalSplit COMMAND ${amr_launcher}
    $<TARGET_FILE:check_amr_nodal_split> ${amr_hpx_options})
  add_test(NAME AmrDistributed.NodalMixed COMMAND ${amr_launcher}
    $<TARGET_FILE:check_amr_nodal_mixed> ${amr_hpx_options})
  set_tests_properties(AmrDistributed.NodalOwners AmrDistributed.NodalSplit AmrDistributed.NodalMixed
    PROPERTIES PROCESSORS 2 TIMEOUT 60 ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
  add_executable(check_nodal_contact_flux tests/check_nodal_contact_flux.cpp src/nodal_amr_workers.cpp)
  target_include_directories(check_nodal_contact_flux PRIVATE src)
  target_compile_options(check_nodal_contact_flux PRIVATE ${CXX_FLAGS})
  target_link_libraries(check_nodal_contact_flux PRIVATE amr_parallel)
  add_test(NAME AmrDistributed.NodalContactFlux COMMAND ${amr_launcher}
    $<TARGET_FILE:check_nodal_contact_flux> ${amr_hpx_options})
  set_tests_properties(AmrDistributed.NodalContactFlux PROPERTIES PROCESSORS 2 TIMEOUT 1800
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OMP_NUM_THREADS=1")
  if(Python3_Interpreter_FOUND)
    set(OCTOII_NODAL_SINGLE_LAUNCHER "" CACHE STRING "Optional single-site Q3 process wrapper")
    add_executable(check_nodal_cold tests/check_nodal_cold.cpp
      src/nodal_run.cpp src/nodal_amr.cpp src/nodal_amr_workers.cpp src/util.cpp)
    target_include_directories(check_nodal_cold PRIVATE src)
    target_compile_options(check_nodal_cold PRIVATE ${CXX_FLAGS})
    target_link_libraries(check_nodal_cold PRIVATE amr_parallel grid_io ${OCTOII_STACKTRACE_LIBRARY})
    add_test(NAME AmrDistributed.NodalCold COMMAND ${Python3_EXECUTABLE} -B
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_nodal_cold.py
      $<TARGET_FILE:check_nodal_cold> --launcher "${OCTOII_AMR_LAUNCHER}"
      "--single=${OCTOII_NODAL_SINGLE_LAUNCHER}")
    set_tests_properties(AmrDistributed.NodalCold PROPERTIES PROCESSORS 2
      TIMEOUT 630 ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
    add_test(NAME AmrDistributed.NodalMixedRestart COMMAND ${Python3_EXECUTABLE} -B
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_nodal_mixed_restart.py
      $<TARGET_FILE:check_amr_nodal_mixed> --launcher "${OCTOII_AMR_LAUNCHER}"
      "--single=${OCTOII_NODAL_SINGLE_LAUNCHER}")
    set_tests_properties(AmrDistributed.NodalMixedRestart PROPERTIES PROCESSORS 2
      TIMEOUT 420 ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
  endif()
  add_executable(check_amr_nodal_accuracy tests/check_amr_nodal_accuracy.cpp)
  target_compile_options(check_amr_nodal_accuracy PRIVATE ${CXX_FLAGS})
  add_test(NAME NodalAccuracy.SodAndSmooth COMMAND check_amr_nodal_accuracy)
  set_tests_properties(NodalAccuracy.SodAndSmooth PROPERTIES TIMEOUT 180)
endfunction()
cmake_language(DEFER CALL octoii_nodal_owner_check)
