add_executable(check_dust_radiation_owners tests/test_dust_radiation_owners.cpp src/constants.cpp)
target_link_libraries(check_dust_radiation_owners PRIVATE dust ${OCTOII_STACKTRACE_LIBRARY})
target_compile_options(check_dust_radiation_owners PRIVATE ${CXX_FLAGS})
add_test(NAME Dust.OwnerRadiation COMMAND check_dust_radiation_owners
  --hpx:threads=1 --hpx:use-process-mask)
set_tests_properties(Dust.OwnerRadiation PROPERTIES TIMEOUT 90
  ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_TEST_SITES=1")
if(OCTOII_AMR_LAUNCHER)
  add_test(NAME AmrDistributed.DustRadiation COMMAND ${amr_launcher}
    $<TARGET_FILE:check_dust_radiation_owners> ${amr_hpx_options})
  set_tests_properties(AmrDistributed.DustRadiation PROPERTIES TIMEOUT 90 PROCESSORS 2
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_TEST_SITES=2")
endif()
