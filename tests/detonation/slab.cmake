# Optional focused target via -DCMAKE_PROJECT_octoII_INCLUDE=/.../slab.cmake.
function(add_detonation_slab)
  if(NOT TARGET amr_detonation)
    message(FATAL_ERROR "Enable tests, Helmholtz and aprox13 for the 3D slab")
  endif()
  add_executable(detonation_slab "${CMAKE_SOURCE_DIR}/tests/detonation/slab.cpp")
  target_compile_options(detonation_slab PRIVATE -ffp-contract=off
    $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
  target_link_libraries(detonation_slab PRIVATE amr_hydro dark_matter white_dwarf
    ${OCTOII_STACKTRACE_LIBRARY})
  add_test(NAME Detonation.Slab COMMAND detonation_slab)
  set_tests_properties(Detonation.Slab PROPERTIES ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
endfunction()
cmake_language(DEFER CALL add_detonation_slab)
