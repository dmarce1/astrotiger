add_library(curvature_synchrotron STATIC src/curvature_synchrotron.cpp src/constants.cpp)
target_link_libraries(curvature_synchrotron PUBLIC dg_transforms)

add_executable(pulsar_emission benchmark/curvature_synchrotron/main.cpp)
target_link_libraries(pulsar_emission PRIVATE curvature_synchrotron)

if(BUILD_TESTING)
  add_executable(curvature_synchrotron_tests tests/test_curvature_synchrotron.cpp)
  target_link_libraries(curvature_synchrotron_tests PRIVATE curvature_synchrotron GTest::gtest_main)
  gtest_discover_tests(curvature_synchrotron_tests)
  add_test(NAME PulsarEmission.Example COMMAND pulsar_emission)
  set_tests_properties(PulsarEmission.Example PROPERTIES PASS_REGULAR_EXPRESSION "mixed,")
endif()
