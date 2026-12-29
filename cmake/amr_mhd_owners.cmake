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

  foreach(phase IN ITEMS Write Resume Coarsen)
    add_test(NAME AmrDistributed.MhdWave${phase} COMMAND ${amr_launcher}
      $<TARGET_FILE:check_amr_mhd_owners> ${amr_hpx_options} Wave${phase})
    set_tests_properties(AmrDistributed.MhdWave${phase} PROPERTIES PROCESSORS 2
      TIMEOUT 180 ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
  endforeach()
  set_tests_properties(AmrDistributed.MhdWaveWrite PROPERTIES FIXTURES_SETUP MhdWaveFiles)
  set_tests_properties(AmrDistributed.MhdWaveResume AmrDistributed.MhdWaveCoarsen
    PROPERTIES FIXTURES_REQUIRED MhdWaveFiles)
  add_test(NAME AmrDistributed.MhdWaveClean COMMAND ${CMAKE_COMMAND} -E rm -f
    wave_rk.h5 wave_rk.ref wave_ader.h5 wave_ader.ref
    wave_rk_core.h5 wave_rk_core.ref wave_ader_core.h5 wave_ader_core.ref)
  set_tests_properties(AmrDistributed.MhdWaveClean PROPERTIES FIXTURES_CLEANUP MhdWaveFiles)

  add_executable(check_amr_mhd_volume tests/check_amr_mhd_volume.cpp)
  target_link_libraries(check_amr_mhd_volume PRIVATE amr_mhd grid_io ${OCTOII_STACKTRACE_LIBRARY})
  target_compile_options(check_amr_mhd_volume PRIVATE ${CXX_FLAGS})
  add_test(NAME AmrDistributed.MhdVolume COMMAND ${amr_launcher}
    $<TARGET_FILE:check_amr_mhd_volume> ${amr_hpx_options} --sites=2)
  set_tests_properties(AmrDistributed.MhdVolume PROPERTIES PROCESSORS 2 TIMEOUT 300
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
endif()
