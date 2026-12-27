# Local radiation physics is independent of the HPX execution policy.
add_library(gr_radiation STATIC
  src/grrad.cpp
  src/grrad_angles.cpp
  src/grrad_dg.cpp
  src/grrad_diffusion.cpp
  src/grrad_exchange.cpp
  src/grrad_fld.cpp
  src/grrad_run.cpp
  src/grrad_spectrum.cpp
  src/grrad_transport.cpp)
target_link_libraries(gr_radiation PUBLIC fo_ccz4)
target_compile_options(gr_radiation PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
target_link_options(gr_radiation INTERFACE $<$<CONFIG:Debug>:-fsanitize=address,undefined>)

add_executable(grrad benchmark/grrad.cpp)
target_link_libraries(grrad PRIVATE gr_radiation)

if(BUILD_TESTING)
  add_executable(grrad_tests
    tests/test_grrad.cpp
    tests/test_grrad_angles.cpp
    tests/test_grrad_dg.cpp
    tests/test_grrad_diffusion.cpp
    tests/test_grrad_fld.cpp
    tests/test_grrad_spectrum.cpp
    src/pn_cartesian.cpp)
  target_link_libraries(grrad_tests PRIVATE gr_radiation GTest::gtest_main)
  gtest_discover_tests(grrad_tests)

  add_executable(grrad_full_tests tests/test_grrad_spectrum_exchange.cpp src/multigroup.cpp src/planck.cpp
    src/constants.cpp src/m2_closure.cpp src/m3_closure.cpp src/m3_slab.cpp
    src/m4_closure.cpp src/m4_slab.cpp)
  target_link_libraries(grrad_full_tests PRIVATE gr_radiation GTest::gtest_main)
  gtest_discover_tests(grrad_full_tests)

  foreach(mode IN ITEMS m0 m1 m2 m3 m4 p0 p1 p3 p5 fld packet mcfld groups_m1 groups_m2 groups_m3 groups_m4 groups_p3)
    add_test(NAME GrRadRun.${mode} COMMAND grrad ${mode} 8 0.05)
    set_tests_properties(GrRadRun.${mode} PROPERTIES PASS_REGULAR_EXPRESSION "grrad mode=${mode} steps=[1-9]")
  endforeach()
  add_test(NAME GrRadRun.InvalidOrder COMMAND grrad m5)
  set_tests_properties(GrRadRun.InvalidOrder PROPERTIES WILL_FAIL TRUE)
endif()
