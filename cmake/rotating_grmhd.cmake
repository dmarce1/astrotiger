get_filename_component(star_root "${CMAKE_CURRENT_LIST_DIR}/.." ABSOLUTE)
add_executable(rotating_grmhd ${star_root}/src/rotating_grmhd.cpp)
target_link_libraries(rotating_grmhd PRIVATE fo_ccz4)
target_compile_options(rotating_grmhd PRIVATE ${CXX_FLAGS} -fno-fast-math -ffp-contract=off)

if(BUILD_TESTING)
  add_executable(rotating_grmhd_tests ${star_root}/tests/rotating_grmhd/check.cpp)
  target_link_libraries(rotating_grmhd_tests PRIVATE fo_ccz4 GTest::gtest_main)
  target_compile_options(rotating_grmhd_tests PRIVATE ${CXX_FLAGS} -fno-fast-math -ffp-contract=off)
  add_test(NAME RotatingGRMHD.Equilibria COMMAND rotating_grmhd_tests)
  add_test(NAME RotatingGRMHD.Drift COMMAND rotating_grmhd --cells=4 --radial=96 --modes=5 --time=0.01)
  add_test(NAME RotatingGRMHD.BSk24 COMMAND rotating_grmhd --bsk24 --cells=4 --radial=96 --modes=5 --time=0.01)
  add_test(NAME RotatingGRMHD.Seed COMMAND rotating_grmhd --seed --cells=4 --radial=96 --modes=5 --time=0.01)
  set_tests_properties(RotatingGRMHD.Drift RotatingGRMHD.BSk24 RotatingGRMHD.Seed
    PROPERTIES PASS_REGULAR_EXPRESSION "steps=[1-9][0-9]* .*divB="
      FAIL_REGULAR_EXPRESSION "failed|=-?(nan|inf)")
endif()
unset(star_root)
