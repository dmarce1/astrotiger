# Use the same HPX launcher as the other resident owner checks.
if(BUILD_TESTING AND OCTOII_AMR_LAUNCHER)
  add_executable(check_amr_mhd_owners tests/check_amr_mhd_owners.cpp)
  target_link_libraries(check_amr_mhd_owners PRIVATE amr_mhd grid_io ${OCTOII_STACKTRACE_LIBRARY})
  target_compile_options(check_amr_mhd_owners PRIVATE ${CXX_FLAGS})
  add_test(NAME AmrDistributed.MhdOwners COMMAND ${amr_launcher}
    $<TARGET_FILE:check_amr_mhd_owners> ${amr_hpx_options})
  # The 3D ratio-three cases also run with unoptimized builds.
  set_tests_properties(AmrDistributed.MhdOwners PROPERTIES PROCESSORS 2 TIMEOUT 300
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")

  add_executable(check_amr_mhd_volume tests/check_amr_mhd_volume.cpp)
  target_link_libraries(check_amr_mhd_volume PRIVATE amr_mhd grid_io ${OCTOII_STACKTRACE_LIBRARY})
  target_compile_options(check_amr_mhd_volume PRIVATE ${CXX_FLAGS})
  add_test(NAME AmrDistributed.MhdVolume COMMAND ${amr_launcher}
    $<TARGET_FILE:check_amr_mhd_volume> ${amr_hpx_options} --sites=2)
  set_tests_properties(AmrDistributed.MhdVolume PROPERTIES PROCESSORS 2 TIMEOUT 300
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
endif()
