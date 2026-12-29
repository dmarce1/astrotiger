# Optional single-process recorder. Use CMAKE_PROJECT_octoII_INCLUDE in a private build.
function(lightcone_recorder)
  if(OCTOII_CUDA OR OCTOII_DISTRIBUTED_2LPT OR NOT OCTOII_HAVE_2LPT)
    message(FATAL_ERROR "The movie needs the CPU build and local FFTW")
  endif()
  # Tap the exact same NESTED pixel and weight as the native sky. As with
  # the other movie recorders, only the opt-in executable gets a private copy.
  set(source "${PROJECT_SOURCE_DIR}/src/lightcone_map.cpp")
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${source}")
  file(READ "${source}" code)
  set(anchor "int const pixel = project(nside_, direction);")
  string(FIND "${code}" "${anchor}" found)
  if(found EQUAL -1)
    message(FATAL_ERROR "Check the light-cone deposition site")
  endif()
  string(REPLACE "${anchor}"
    "${anchor}\n    extern void recordCrossing(int, int, Vector const &, double);\n    recordCrossing(nside_, pixel, direction, weight);"
    code "${code}")
  set(map "${CMAKE_CURRENT_BINARY_DIR}/movie_lightcone_map.cpp")
  file(WRITE "${map}" "${code}")
  add_executable(lightcone_movie EXCLUDE_FROM_ALL
    "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/record.cpp" "${map}"
    src/dark_matter.cpp src/lightcone.cpp src/constants.cpp)
  target_link_libraries(lightcone_movie PRIVATE lpt gravity)
  target_compile_options(lightcone_movie PRIVATE ${CXX_FLAGS})
endfunction()
cmake_language(DEFER CALL lightcone_recorder)
