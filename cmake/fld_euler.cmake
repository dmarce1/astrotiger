# Exercise the coupling separately from the stationary FLD and gravity drivers.
add_library(fld_euler STATIC src/fld_euler.cpp src/fld_euler_mesh.cpp
  src/fld_euler_checkpoint.cpp src/fld_euler_transfer.cpp)
target_link_libraries(fld_euler PUBLIC fld amr_hydro)
target_compile_options(fld_euler PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined>)
add_executable(check_fld_euler tests/test_fld_euler.cpp src/constants.cpp src/random.cpp)
target_link_libraries(check_fld_euler PRIVATE fld_euler ${OCTOII_STACKTRACE_LIBRARY})
target_compile_options(check_fld_euler PRIVATE ${CXX_FLAGS})
add_test(NAME FldEuler.Gray COMMAND check_fld_euler --hpx:threads=1 --hpx:use-process-mask)
set_tests_properties(FldEuler.Gray PROPERTIES TIMEOUT 180 ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
if(OCTOII_AMR_LAUNCHER)
  add_test(NAME AmrDistributed.FldEuler COMMAND ${amr_launcher}
    $<TARGET_FILE:check_fld_euler> ${amr_hpx_options} --sites=2 --save-test)
  add_test(NAME FldEuler.OwnerRestart COMMAND check_fld_euler
    --hpx:threads=1 --hpx:use-process-mask --load-test)
  set_tests_properties(AmrDistributed.FldEuler PROPERTIES PROCESSORS 2 FIXTURES_SETUP FldEulerPair)
  set_tests_properties(FldEuler.OwnerRestart PROPERTIES FIXTURES_REQUIRED FldEulerPair)
  set_tests_properties(AmrDistributed.FldEuler FldEuler.OwnerRestart
    PROPERTIES TIMEOUT 180 ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
endif()
