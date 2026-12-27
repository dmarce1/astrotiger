# Register only on explicit CMAKE_PROJECT_<name>_INCLUDE.
function(add_gravity_regrid_probes)
  string(TOUPPER "${PROJECT_NAME}" prefix)
  set(source "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/regrid_probe.cpp")
  add_executable(regrid_probe EXCLUDE_FROM_ALL "${source}")
  target_compile_options(regrid_probe PRIVATE -march=native -fno-fast-math -ffp-contract=off)
  target_link_libraries(regrid_probe PRIVATE dg_transforms gravity dark_matter amr_hydro
    HPX::hpx grid_io ${${prefix}_STACKTRACE_LIBRARY})
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    add_executable(regrid_bytes EXCLUDE_FROM_ALL "${source}")
    target_compile_options(regrid_bytes PRIVATE -march=native -fno-fast-math -ffp-contract=off)
    target_compile_definitions(regrid_bytes PRIVATE REGRID_COUNT_ALLOCATIONS)
    target_link_options(regrid_bytes PRIVATE -Wl,--wrap=_Znwm,--wrap=_Znam)
    target_link_libraries(regrid_bytes PRIVATE dg_transforms gravity dark_matter amr_hydro
      HPX::hpx grid_io ${${prefix}_STACKTRACE_LIBRARY})
  endif()
endfunction()
cmake_language(DEFER CALL add_gravity_regrid_probes)
