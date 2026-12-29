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

add_executable(dust_thermal_tests tests/test_dust_thermal.cpp tests/test_dust_collisions.cpp
  tests/test_dust_phase.cpp
  src/radiation.cpp src/random.cpp)
target_link_libraries(dust_thermal_tests PRIVATE dust_thermal GTest::gtest_main ${OCTOII_STACKTRACE_LIBRARY})
add_test(NAME Dust.Multigroup COMMAND dust_thermal_tests)
add_executable(check_dust_thermal_owners tests/test_dust_thermal_owners.cpp)
target_link_libraries(check_dust_thermal_owners PRIVATE dust_thermal ${OCTOII_STACKTRACE_LIBRARY})
target_compile_options(check_dust_thermal_owners PRIVATE ${CXX_FLAGS})
add_test(NAME Dust.OwnerThermal COMMAND check_dust_thermal_owners
  --hpx:threads=1 --hpx:use-process-mask)
set_tests_properties(Dust.Multigroup Dust.OwnerThermal PROPERTIES TIMEOUT 90
  ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_TEST_SITES=1")
if(OCTOII_AMR_LAUNCHER)
  add_test(NAME AmrDistributed.DustThermal COMMAND ${amr_launcher}
    $<TARGET_FILE:check_dust_thermal_owners> ${amr_hpx_options})
  set_tests_properties(AmrDistributed.DustThermal PROPERTIES TIMEOUT 90 PROCESSORS 2
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_TEST_SITES=2")
endif()
