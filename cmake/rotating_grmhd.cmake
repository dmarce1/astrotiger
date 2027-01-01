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

  set(rotating_control --cells=4 --balance-hydro --time=1)
  add_test(NAME RotatingGRMHD.BalanceHydro COMMAND rotating_grmhd ${rotating_control} --current=0)
  add_test(NAME RotatingGRMHD.BalanceSeed COMMAND rotating_grmhd ${rotating_control} --seed)
  add_test(NAME RotatingGRMHD.BalanceAligned COMMAND rotating_grmhd ${rotating_control} --current=.005)
  unset(rotating_control)
  set_tests_properties(RotatingGRMHD.BalanceHydro RotatingGRMHD.BalanceSeed
    RotatingGRMHD.BalanceAligned PROPERTIES FAIL_REGULAR_EXPRESSION "failed|=-?(nan|inf)")
  set_tests_properties(RotatingGRMHD.BalanceHydro PROPERTIES PASS_REGULAR_EXPRESSION
    "steps=[1-9][0-9]* time=1 .*dMb=0 .*dJ=0 .*drho=0 .*divB=0 .*dE=0 Emag0=0 dEmag=0 ")
  set_tests_properties(RotatingGRMHD.BalanceSeed RotatingGRMHD.BalanceAligned PROPERTIES
    PASS_REGULAR_EXPRESSION "steps=[1-9][0-9]* time=1 .*Emag0=[1-9][^ ]* dEmag=-?[1-9]")
  set(star_control --balance-star --cells=4 --time=1)
  add_test(NAME RotatingGRMHD.Stationary COMMAND rotating_grmhd ${star_control})
  add_test(NAME RotatingGRMHD.StationaryBSk24 COMMAND rotating_grmhd ${star_control} --bsk24)
  add_test(NAME RotatingGRMHD.PressurePulse COMMAND rotating_grmhd ${star_control} --pulse=0.001)
  unset(star_control)
  set_tests_properties(RotatingGRMHD.Stationary RotatingGRMHD.StationaryBSk24 PROPERTIES
    PASS_REGULAR_EXPRESSION
      "steps=[1-9][0-9]* time=1 .*dMb=0 floorMass=0 .*dJ=0 .*drho=0 .*dE=0 Emag0=[1-9][^ ]* dEmag=0 floorTau=0 "
    FAIL_REGULAR_EXPRESSION "failed|=-?(nan|inf)")
  set_tests_properties(RotatingGRMHD.PressurePulse PROPERTIES
    PASS_REGULAR_EXPRESSION "steps=[1-9][0-9]* time=1 .*drho=-?[1-9][^ ]* .*dEmag=-?[1-9]"
    FAIL_REGULAR_EXPRESSION "failed|=-?(nan|inf)")

  add_test(NAME RotatingGRMHD.FixedExterior COMMAND rotating_grmhd
    --cells=4 --time=5 --balance-star --fixed-exterior --pulse=.001)
  set_tests_properties(RotatingGRMHD.FixedExterior PROPERTIES
    PASS_REGULAR_EXPRESSION "time=5 .*drho=-?[1-9].*dEmag=-?[1-9].*exteriorMass=0 .*rejected=0"
    FAIL_REGULAR_EXPRESSION "failed|=-?(nan|inf)")
  add_test(NAME RotatingGRMHD.InvalidExterior COMMAND rotating_grmhd --fixed-exterior)
  add_test(NAME RotatingGRMHD.InvalidSeed COMMAND rotating_grmhd --balance-star --seed)
  add_test(NAME RotatingGRMHD.InvalidBSkPulse COMMAND rotating_grmhd --bsk24 --pulse=-.001)
  set_tests_properties(RotatingGRMHD.InvalidExterior RotatingGRMHD.InvalidSeed
    RotatingGRMHD.InvalidBSkPulse PROPERTIES WILL_FAIL TRUE)
endif()
unset(star_root)
