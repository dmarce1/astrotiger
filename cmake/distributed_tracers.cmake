# Optional registration. Pass as CMAKE_PROJECT_octoII_INCLUDE.
function(add_distributed_tracers)
  if(NOT OCTOII_HELMHOLTZ OR NOT OCTOII_NUCLEAR_NETWORK)
    message(FATAL_ERROR "Distributed tracer capture requires reacting Helmholtz hydro")
  endif()
  add_library(distributed_tracers STATIC src/distributed_tracers.cpp)
  target_link_libraries(distributed_tracers PUBLIC amr_parallel astro_helmholtz)
  target_compile_options(distributed_tracers PRIVATE ${CXX_FLAGS}
    $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
  if(BUILD_TESTING AND OCTOII_NUCLEAR_NETWORK STREQUAL "aprox13")
    find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter)
    add_executable(check_distributed_tracers tests/check_distributed_tracers.cpp)
    target_link_libraries(check_distributed_tracers PRIVATE distributed_tracers ${OCTOII_STACKTRACE_LIBRARY})
    target_compile_options(check_distributed_tracers PRIVATE ${CXX_FLAGS}
      $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
    include(FetchContent)
    FetchContent_GetProperties(microphysics SOURCE_DIR microphysics_dir)
    set(check "${Python3_EXECUTABLE}" -B "${PROJECT_SOURCE_DIR}/tests/check_distributed_tracers.py"
      $<TARGET_FILE:check_distributed_tracers> "${microphysics_dir}" "${OCTOII_WITH_APEX}")
    add_test(NAME Tracers.OneOwner COMMAND ${check})
    set_tests_properties(Tracers.OneOwner PROPERTIES TIMEOUT 120)
    if(OCTOII_AMR_LAUNCHER)
      add_test(NAME Tracers.TwoOwners COMMAND ${check} "${OCTOII_AMR_LAUNCHER}")
      # Open MPI's memory patcher can conflict with ASan's mmap interceptor
      # during HPX parcelport startup. Limit the control to this Debug test.
      set_tests_properties(Tracers.TwoOwners PROPERTIES TIMEOUT 180 PROCESSORS 2
        ENVIRONMENT "$<$<CONFIG:Debug>:OMPI_MCA_memory=^patcher>")
    endif()
  endif()
endfunction()
cmake_language(DEFER CALL add_distributed_tracers)
