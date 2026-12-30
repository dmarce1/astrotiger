# One driver on every HPX locality. No application-level actions are needed.
add_executable(relativistic_amr src/relativistic_amr.cpp)
target_link_libraries(relativistic_amr PRIVATE amr_parallel fo_ccz4)
target_compile_options(relativistic_amr PRIVATE ${CXX_FLAGS} -fno-fast-math -ffp-contract=off)

if(BUILD_TESTING)
  add_executable(check_relativistic_amr tests/check_relativistic_amr.cpp)
  target_link_libraries(check_relativistic_amr PRIVATE amr_parallel fo_ccz4)
  target_compile_options(check_relativistic_amr PRIVATE ${CXX_FLAGS} -fno-fast-math -ffp-contract=off)
  add_test(NAME RelativisticAMR.Serial COMMAND check_relativistic_amr --sites=1
    --hpx:threads=1 --hpx:use-process-mask --hpx:bind=none)
  set_tests_properties(RelativisticAMR.Serial PROPERTIES TIMEOUT 360 ENVIRONMENT "APEX_DISABLE=1")
  add_test(NAME RelativisticAMR.MovingWave COMMAND relativistic_amr --problem=gauge_wave
    --end=0.15 --regrid=1 --hpx:threads=1 --hpx:use-process-mask --hpx:bind=none)
  set_tests_properties(RelativisticAMR.MovingWave PROPERTIES TIMEOUT 90 ENVIRONMENT "APEX_DISABLE=1"
    PASS_REGULAR_EXPRESSION "changes=[1-9]")
  add_test(NAME RelativisticAMR.LargeBox COMMAND relativistic_amr --problem=grhd_tov
    --length=200 --levels=3 --end=0.01 --hpx:threads=1 --hpx:use-process-mask --hpx:bind=none)
  set_tests_properties(RelativisticAMR.LargeBox PROPERTIES TIMEOUT 90 ENVIRONMENT "APEX_DISABLE=1"
    PASS_REGULAR_EXPRESSION "rho_center=0[.]00[01]")
  if(OCTOII_AMR_LAUNCHER)
    separate_arguments(rel_launcher NATIVE_COMMAND "${OCTOII_AMR_LAUNCHER}")
    add_test(NAME RelativisticAMR.Owners COMMAND ${rel_launcher}
      $<TARGET_FILE:check_relativistic_amr> --sites=2 --hpx:localities=2 --hpx:threads=1
      --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:use-process-mask --hpx:bind=none)
    set_tests_properties(RelativisticAMR.Owners PROPERTIES PROCESSORS 2 TIMEOUT 360)
  endif()
endif()
