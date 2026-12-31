# One driver on every HPX locality. No application-level actions are needed.
add_executable(relativistic_amr src/relativistic_amr.cpp)
target_link_libraries(relativistic_amr PRIVATE amr_parallel fo_ccz4)
target_compile_options(relativistic_amr PRIVATE ${CXX_FLAGS} -fno-fast-math -ffp-contract=off)

# Compile each order separately to bound compiler memory use.
foreach(order RANGE 1 4)
  set(obj relativistic_order_${order})
  add_library(${obj} OBJECT src/relativistic_amr_order.cpp)
  target_compile_definitions(${obj} PRIVATE RELATIVISTIC_ORDER=${order})
  target_link_libraries(${obj} PRIVATE amr_parallel fo_ccz4)
  target_compile_options(${obj} PRIVATE ${CXX_FLAGS} -fno-fast-math -ffp-contract=off)
  target_sources(relativistic_amr PRIVATE $<TARGET_OBJECTS:${obj}>)
endforeach()

if(BUILD_TESTING)
  add_executable(check_relativistic_bsk24 tests/check_relativistic_bsk24.cpp)
  target_link_libraries(check_relativistic_bsk24 PRIVATE amr_parallel fo_ccz4)
  target_compile_options(check_relativistic_bsk24 PRIVATE ${CXX_FLAGS} -fno-fast-math -ffp-contract=off)
  add_test(NAME RelativisticAMR.BSk24 COMMAND check_relativistic_bsk24)
  set_tests_properties(RelativisticAMR.BSk24 PROPERTIES TIMEOUT 90 ENVIRONMENT "APEX_DISABLE=1")
  add_executable(check_relativistic_amr tests/check_relativistic_amr.cpp tests/check_relativistic_dg.cpp)
  target_link_libraries(check_relativistic_amr PRIVATE amr_parallel fo_ccz4)
  target_compile_options(check_relativistic_amr PRIVATE ${CXX_FLAGS} -fno-fast-math -ffp-contract=off)
  add_test(NAME RelativisticAMR.Serial COMMAND check_relativistic_amr --sites=1
    --hpx:threads=1 --hpx:use-process-mask --hpx:bind=none)
  set_tests_properties(RelativisticAMR.Serial PROPERTIES TIMEOUT 360 ENVIRONMENT "APEX_DISABLE=1")
  add_test(NAME RelativisticAMR.MovingWave COMMAND relativistic_amr --problem=gauge_wave
    --order=1 --end=0.15 --regrid=1 --hpx:threads=1 --hpx:use-process-mask --hpx:bind=none)
  set_tests_properties(RelativisticAMR.MovingWave PROPERTIES TIMEOUT 90 ENVIRONMENT "APEX_DISABLE=1"
    PASS_REGULAR_EXPRESSION "changes=[1-9]")
  add_test(NAME RelativisticAMR.LargeBox COMMAND relativistic_amr --problem=grhd_tov
    --order=1 --length=200 --levels=3 --end=0.01 --hpx:threads=1 --hpx:use-process-mask --hpx:bind=none)
  set_tests_properties(RelativisticAMR.LargeBox PROPERTIES TIMEOUT 90 ENVIRONMENT "APEX_DISABLE=1"
    PASS_REGULAR_EXPRESSION "rho_center=0[.]00[01]")
  add_test(NAME RelativisticAMR.DG COMMAND check_relativistic_amr --sites=1 --dg
    --hpx:threads=1 --hpx:use-process-mask --hpx:bind=none)
  set_tests_properties(RelativisticAMR.DG PROPERTIES TIMEOUT 360 ENVIRONMENT "APEX_DISABLE=1")
  add_test(NAME RelativisticAMR.DGMovingWave COMMAND relativistic_amr --problem=gauge_wave
    --order=2 --width=4 --end=0.09 --regrid=1 --hpx:threads=1 --hpx:use-process-mask --hpx:bind=none)
  set_tests_properties(RelativisticAMR.DGMovingWave PROPERTIES TIMEOUT 180 ENVIRONMENT "APEX_DISABLE=1"
    PASS_REGULAR_EXPRESSION "changes=[1-9]")
  add_test(NAME RelativisticAMR.DGStar COMMAND relativistic_amr --problem=grmhd_tov
    --width=4 --end=0.001 --hpx:threads=1 --hpx:use-process-mask --hpx:bind=none)
  set_tests_properties(RelativisticAMR.DGStar PROPERTIES TIMEOUT 180 ENVIRONMENT "APEX_DISABLE=1"
    PASS_REGULAR_EXPRESSION "order=3 step=1")
  if(OCTOII_AMR_LAUNCHER)
    separate_arguments(rel_launcher NATIVE_COMMAND "${OCTOII_AMR_LAUNCHER}")
    add_test(NAME RelativisticAMR.Owners COMMAND ${rel_launcher}
      $<TARGET_FILE:check_relativistic_amr> --sites=2 --hpx:localities=2 --hpx:threads=1
      --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:use-process-mask --hpx:bind=none)
    add_test(NAME RelativisticAMR.DGOwners COMMAND ${rel_launcher}
      $<TARGET_FILE:check_relativistic_amr> --sites=2 --dg --hpx:localities=2 --hpx:threads=1
      --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:use-process-mask --hpx:bind=none)
    set_tests_properties(RelativisticAMR.Owners RelativisticAMR.DGOwners PROPERTIES PROCESSORS 2 TIMEOUT 360)
  endif()
endif()
