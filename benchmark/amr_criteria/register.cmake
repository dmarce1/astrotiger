# Opt in with -DCMAKE_PROJECT_INCLUDE=/absolute/path/to/register.cmake
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR AND PROJECT_NAME STREQUAL "astrotiger")
  function(register_amr_criteria)
    add_executable(amr_criteria EXCLUDE_FROM_ALL
      benchmark/amr_criteria/run.cpp benchmark/amr_criteria/heap.cpp src/util.cpp)
    target_link_libraries(amr_criteria PRIVATE amr_hydro ${ASTROTIGER_STACKTRACE_LIBRARY})
  endfunction()
  cmake_language(DEFER CALL register_amr_criteria)
endif()
