# Keep the moving material coupling separate from stationary FLD and gravity.
add_library(fld_euler STATIC src/fld_euler.cpp src/fld_euler_mesh.cpp
  src/fld_euler_checkpoint.cpp src/fld_euler_transfer.cpp src/fld_euler_tags.cpp)
target_link_libraries(fld_euler PUBLIC fld amr_hydro)
target_compile_options(fld_euler PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined>)
target_sources(octoII PRIVATE src/fld_euler_run.cpp)
target_link_libraries(octoII PRIVATE fld_euler)

if(NOT BUILD_TESTING)
  return()
endif()

if(Python3_Interpreter_FOUND)
  add_executable(compare_fld_euler tests/compare_fld_euler.cpp)
  target_link_libraries(compare_fld_euler PRIVATE HDF5::HDF5)
  target_compile_options(compare_fld_euler PRIVATE ${CXX_FLAGS})
  set(fld_euler_cli ${Python3_EXECUTABLE} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_fld_euler_cli.py $<TARGET_FILE:octoII> --compare $<TARGET_FILE:compare_fld_euler>)
  add_test(NAME Problems.FldEuler COMMAND ${fld_euler_cli})
  set_tests_properties(Problems.FldEuler PROPERTIES TIMEOUT 240 ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
  if(OCTOII_AMR_LAUNCHER)
    if(OCTOII_WITH_APEX)
      list(APPEND fld_euler_cli --apex)
    endif()
    add_test(NAME AmrDistributed.FldEulerCli COMMAND ${fld_euler_cli}
      --launcher "${OCTOII_AMR_LAUNCHER}")
    set_tests_properties(AmrDistributed.FldEulerCli PROPERTIES PROCESSORS 2 TIMEOUT 360
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
  endif()
endif()

add_executable(check_fld_euler tests/test_fld_euler.cpp src/constants.cpp src/random.cpp src/planck.cpp)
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
