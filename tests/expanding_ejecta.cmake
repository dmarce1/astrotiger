# Opt-in via -DCMAKE_PROJECT_octoII_INCLUDE=$PWD/tests/expanding_ejecta.cmake
function(register_expanding_ejecta)
  if(NOT TARGET dwd_merger OR NOT BUILD_TESTING)
    message(FATAL_ERROR "The ejecta control requires dwd_merger and BUILD_TESTING")
  endif()
  find_package(Python3 REQUIRED COMPONENTS Interpreter)
  add_executable(check_expanding_ejecta tests/check_expanding_ejecta.cpp)
  target_link_libraries(check_expanding_ejecta PRIVATE amr_hydro dark_matter white_dwarf
    ${OCTOII_STACKTRACE_LIBRARY})
  target_compile_options(check_expanding_ejecta PRIVATE -fno-fast-math -ffp-contract=off)
  include(FetchContent)
  FetchContent_GetProperties(microphysics SOURCE_DIR microphysics_dir)
  add_test(NAME DWD.ExpandingEjecta
    COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_expanding_ejecta.py
      $<TARGET_FILE:check_expanding_ejecta> -v)
  set_tests_properties(DWD.ExpandingEjecta PROPERTIES ENVIRONMENT
    "OCTOII_MICROPHYSICS=${microphysics_dir};OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1;MKL_NUM_THREADS=1")
endfunction()

cmake_language(DEFER CALL register_expanding_ejecta)
