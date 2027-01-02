# The source exchange runs independently of the coupled driver. The
# single-site case also exercises cross-patch restriction and rollback.
if(BUILD_TESTING)
  add_executable(check_amr_coupling tests/test_amr_coupling.cpp
    src/amr_radiation_hydro.cpp src/radiation.cpp src/constants.cpp src/random.cpp)
  target_link_libraries(check_amr_coupling PRIVATE amr_hydro ${OCTOII_STACKTRACE_LIBRARY})
  target_compile_options(check_amr_coupling PRIVATE ${CXX_FLAGS})
  add_test(NAME AmrCoupled.Source COMMAND check_amr_coupling
    --hpx:threads=1 --hpx:use-process-mask)
  set_tests_properties(AmrCoupled.Source PROPERTIES TIMEOUT 120
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")

  add_executable(check_amr_coupling_gravity tests/test_amr_coupling_gravity.cpp
    src/amr_radiation_hydro.cpp src/radiation.cpp src/constants.cpp src/random.cpp)
  target_link_libraries(check_amr_coupling_gravity PRIVATE
    amr_hydro dark_matter gravity ${OCTOII_STACKTRACE_LIBRARY})
  target_compile_options(check_amr_coupling_gravity PRIVATE ${CXX_FLAGS})
  add_test(NAME AmrCoupled.Gravity COMMAND check_amr_coupling_gravity
    --hpx:threads=1 --hpx:use-process-mask)
  set_tests_properties(AmrCoupled.Gravity PROPERTIES TIMEOUT 180
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_TEST_SITES=1")

  if(OCTOII_AMR_LAUNCHER)
    add_test(NAME AmrDistributed.CoupledSource COMMAND ${amr_launcher}
      $<TARGET_FILE:check_amr_coupling> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.CoupledSource PROPERTIES PROCESSORS 2 TIMEOUT 120
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")

    add_test(NAME AmrDistributed.CoupledGravity COMMAND ${amr_launcher}
      $<TARGET_FILE:check_amr_coupling_gravity> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.CoupledGravity PROPERTIES PROCESSORS 2 TIMEOUT 180
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_TEST_SITES=2")
  endif()
endif()
