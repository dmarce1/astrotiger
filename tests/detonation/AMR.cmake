# Optional CMAKE_PROJECT_octoII_INCLUDE for the native regression. Register
# after the root project has set up HPX, compiler features and nuclear types.
function(register_detonation_test)
  if(NOT TARGET white_dwarf OR NOT BUILD_TESTING)
    message(FATAL_ERROR "Detonation.AMR needs testing, Helmholtz and a nuclear network")
  endif()
  add_executable(amr_detonation "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/amr.cpp")
  target_link_libraries(amr_detonation PRIVATE amr_hydro dark_matter white_dwarf
    ${OCTOII_STACKTRACE_LIBRARY})
  add_test(NAME Detonation.AMR COMMAND amr_detonation)
  set_tests_properties(Detonation.AMR PROPERTIES ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
endfunction()
cmake_language(DEFER CALL register_detonation_test)
