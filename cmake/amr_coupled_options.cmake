# Include alongside the coupled driver only when its CLI and restart path are enabled.
if(BUILD_TESTING AND Python3_Interpreter_FOUND)
  add_test(NAME AmrDistributed.CoupledOptions COMMAND ${Python3_EXECUTABLE} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_coupled_options.py $<TARGET_FILE:octoII> --resident)
  set_tests_properties(AmrDistributed.CoupledOptions PROPERTIES TIMEOUT 180)
endif()
