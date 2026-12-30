# Use the same benchmark source against a separate pristine checkout.
# Configure with -DCMAKE_PROJECT_octoII_INCLUDE=/absolute/path/to/targets.cmake
function(species_dg_targets)
  if(NOT TARGET amr_detonation OR NOT OCTOII_JAMES)
    message(FATAL_ERROR "Enable BUILD_TESTING, OCTOII_HELMHOLTZ, OCTOII_JAMES and aprox13")
  endif()
  add_executable(species_dg_tests EXCLUDE_FROM_ALL tests/test_species.cpp)
  target_link_libraries(species_dg_tests PRIVATE amr_hydro dark_matter gravity
    GTest::gtest_main ${OCTOII_STACKTRACE_LIBRARY})
  add_executable(species_dg_step EXCLUDE_FROM_ALL "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/step.cpp")
  target_link_libraries(species_dg_step PRIVATE amr_hydro dark_matter white_dwarf
    ${OCTOII_STACKTRACE_LIBRARY})
endfunction()
cmake_language(DEFER CALL species_dg_targets)
