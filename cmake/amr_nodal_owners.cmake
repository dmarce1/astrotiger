# Opt in with -DCMAKE_PROJECT_octoII_INCLUDE=/absolute/path/to/amr_nodal_owners.cmake
# and OCTOII_AMR_LAUNCHER set to the two-locality HPX launcher.
function(octoii_nodal_owner_check)
  if(NOT BUILD_TESTING OR NOT OCTOII_AMR_LAUNCHER)
    return()
  endif()
  add_executable(check_amr_nodal_owners tests/check_amr_nodal_owners.cpp)
  target_link_libraries(check_amr_nodal_owners PRIVATE amr_parallel)
  target_compile_options(check_amr_nodal_owners PRIVATE ${CXX_FLAGS})
  add_test(NAME AmrDistributed.NodalOwners COMMAND ${amr_launcher}
    $<TARGET_FILE:check_amr_nodal_owners> ${amr_hpx_options})
  set_tests_properties(AmrDistributed.NodalOwners PROPERTIES PROCESSORS 2 TIMEOUT 60
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
endfunction()
cmake_language(DEFER CALL octoii_nodal_owner_check)
