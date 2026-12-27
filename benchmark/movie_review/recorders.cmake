# Opt-in movie targets for a private CPU build with CMake 3.19 or newer.
# Set CMAKE_PROJECT_octoII_INCLUDE to this file's absolute path.
function(movie_recorders)
  if(OCTOII_CUDA OR OCTOII_HELMHOLTZ OR OCTOII_DISTRIBUTED_2LPT)
    message(FATAL_ERROR "Use the CPU-only, ideal-gas, local movie configuration")
  endif()
  find_package(Python3 REQUIRED COMPONENTS Interpreter)
  set(tools "${CMAKE_CURRENT_FUNCTION_LIST_DIR}")
  set(src "${PROJECT_SOURCE_DIR}/src")
  set(tmp "${CMAKE_CURRENT_BINARY_DIR}")
  # Only the planar Newtonian RK specialization is needed for the vortex.
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${src}/amr_hydro.cpp")
  file(READ "${src}/amr_hydro.cpp" hydro)
  if(NOT hydro MATCHES "template class HydroImpl<Hydro::RK>;")
    message(FATAL_ERROR "Verify the planar hydro instantiation")
  endif()
  string(REGEX REPLACE "template class HydroImpl<[^;]*>;" "" hydro "${hydro}")
  file(WRITE "${tmp}/movie_hydro.cpp" "${hydro}\ntemplate class amr::HydroImpl<amr::Hydro::RK>;\n")
  add_executable(gresho_amr EXCLUDE_FROM_ALL "${tools}/gresho_amr.cpp"
    "${tmp}/movie_hydro.cpp" "${src}/util.cpp")
  target_include_directories(gresho_amr PRIVATE "${src}")
  target_link_libraries(gresho_amr PRIVATE dg_transforms amr_parallel cosmology grid_io
    HPX::hpx ${OCTOII_STACKTRACE_LIBRARY})

  add_custom_command(OUTPUT "${tmp}/movie_puncture.cpp"
    COMMAND "${Python3_EXECUTABLE}" "${tools}/make_puncture.py" "${tmp}/movie_puncture.cpp"
    DEPENDS "${tools}/make_puncture.py" "${src}/schwarzschild_puncture.cpp"
    WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}" VERBATIM)
  add_executable(puncture_movie EXCLUDE_FROM_ALL "${tools}/puncture_movie.cpp"
    "${tmp}/movie_puncture.cpp" "${src}/fo_ccz4.cpp")
  target_include_directories(puncture_movie PRIVATE "${tools}" "${src}")
  target_link_libraries(puncture_movie PRIVATE dg_transforms)
  foreach(target gresho_amr puncture_movie)
    target_compile_options(${target} PRIVATE -O3 -fno-fast-math -ffp-contract=off)
  endforeach()
endfunction()

cmake_language(DEFER CALL movie_recorders)
