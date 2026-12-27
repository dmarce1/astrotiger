# Opt in through CMAKE_PROJECT_<name>_INCLUDE. No change to the default build.
function(add_gray_study)
  string(TOUPPER "${PROJECT_NAME}" prefix)
  add_executable(gray_study EXCLUDE_FROM_ALL
    benchmark/radiation_moments/study.cpp
    src/radiation_run.cpp src/radiation_plane.cpp src/periodic_radiation.cpp
    src/amr_radiation_launch.cpp src/marshak.cpp src/m2_closure.cpp
    src/m3_closure.cpp src/m3_slab.cpp src/m4_closure.cpp src/m4_slab.cpp
    src/m2_transport.cpp src/multigroup.cpp src/planck.cpp src/gaussian_pulse.cpp
    src/constants.cpp src/util.cpp src/opacities.cpp src/radiation.cpp src/random.cpp)
  target_link_libraries(gray_study PRIVATE amr_parallel dg_transforms HPX::hpx
    grid_io ${${prefix}_STACKTRACE_LIBRARY})
  target_compile_options(gray_study PRIVATE ${CXX_FLAGS} -O3)
endfunction()
cmake_language(DEFER CALL add_gray_study)
