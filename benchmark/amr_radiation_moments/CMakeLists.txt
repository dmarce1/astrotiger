# Focused, CPU-only moment owner tests. No catalog or production target changes.
cmake_minimum_required(VERSION 3.20)
project(MomentOwners LANGUAGES C CXX)
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
find_package(HPX 2 CONFIG REQUIRED)
find_package(HDF5 REQUIRED COMPONENTS CXX)
find_path(SILO_INCLUDE_DIR silo.h REQUIRED)
get_filename_component(root "${CMAKE_CURRENT_SOURCE_DIR}/../.." ABSOLUTE)
add_executable(check_amr_moment_owners
  ${root}/tests/check_amr_moment_owners.cpp
  ${root}/src/gaussian_pulse.cpp
  ${root}/src/amr_collectives.cpp)
target_include_directories(check_amr_moment_owners PRIVATE ${root}/include ${SILO_INCLUDE_DIR})
target_link_libraries(check_amr_moment_owners PRIVATE HPX::hpx HDF5::HDF5)
target_compile_options(check_amr_moment_owners PRIVATE -Wall -fno-fast-math -ffp-contract=off)

enable_testing()
set(OCTOII_AMR_LAUNCHER "" CACHE STRING "Two-locality HPX launcher")
set(args --hpx:threads=1 --hpx:use-process-mask)
add_test(NAME Moments.OneOwner COMMAND check_amr_moment_owners --sites=1 ${args})
set_tests_properties(Moments.OneOwner PROPERTIES TIMEOUT 120)
if(OCTOII_AMR_LAUNCHER)
  separate_arguments(launcher NATIVE_COMMAND "${OCTOII_AMR_LAUNCHER}")
  add_test(NAME Moments.TwoOwners COMMAND ${launcher} $<TARGET_FILE:check_amr_moment_owners>
    --sites=2 ${args} --hpx:localities=2 --hpx:ini=hpx.parcel.mpi.enable=1)
  set_tests_properties(Moments.TwoOwners PROPERTIES TIMEOUT 180 PROCESSORS 2
    FIXTURES_SETUP MovingM1Checkpoint)
  add_test(NAME Moments.RestartOnOne COMMAND check_amr_moment_owners --sites=1 --from-two ${args})
  set_tests_properties(Moments.RestartOnOne PROPERTIES TIMEOUT 120 FIXTURES_REQUIRED MovingM1Checkpoint)
endif()

set(OCTOII_AMR_THREE "" CACHE STRING "Three-locality HPX launcher for the moving DG restart")
if(OCTOII_AMR_THREE AND OCTOII_AMR_LAUNCHER)
  separate_arguments(three NATIVE_COMMAND "${OCTOII_AMR_THREE}")
  add_test(NAME Moments.RestartOnThree COMMAND ${three} $<TARGET_FILE:check_amr_moment_owners>
    --sites=3 ${args} --hpx:localities=3 --hpx:ini=hpx.parcel.mpi.enable=1)
  set_tests_properties(Moments.RestartOnThree PROPERTIES TIMEOUT 180 PROCESSORS 3
    FIXTURES_REQUIRED MovingM1Checkpoint)
endif()

# The thick diagonal wave is a three-dimensional DG problem.
add_executable(check_amr_moment_diffusion
  ${root}/tests/check_amr_moment_diffusion.cpp ${root}/src/amr_collectives.cpp)
target_include_directories(check_amr_moment_diffusion PRIVATE ${root}/include ${SILO_INCLUDE_DIR})
target_link_libraries(check_amr_moment_diffusion PRIVATE HPX::hpx HDF5::HDF5)
target_compile_options(check_amr_moment_diffusion PRIVATE -Wall -fno-fast-math -ffp-contract=off)
add_test(NAME Diffusion.OneOwner COMMAND check_amr_moment_diffusion --sites=1 ${args})
set_tests_properties(Diffusion.OneOwner PROPERTIES TIMEOUT 300)
if(OCTOII_AMR_LAUNCHER)
  add_test(NAME Diffusion.TwoOwners COMMAND ${launcher} $<TARGET_FILE:check_amr_moment_diffusion>
    --sites=2 ${args} --hpx:localities=2 --hpx:ini=hpx.parcel.mpi.enable=1)
  set_tests_properties(Diffusion.TwoOwners PROPERTIES TIMEOUT 300 PROCESSORS 2
    FIXTURES_SETUP DiffusionCheckpoint)
  if(OCTOII_AMR_THREE)
    add_test(NAME Diffusion.RestartOnThree COMMAND ${three} $<TARGET_FILE:check_amr_moment_diffusion>
      --sites=3 ${args} --hpx:localities=3 --hpx:ini=hpx.parcel.mpi.enable=1)
    set_tests_properties(Diffusion.RestartOnThree PROPERTIES TIMEOUT 300 PROCESSORS 3
      FIXTURES_REQUIRED DiffusionCheckpoint)
  endif()
endif()

# Cartesian FV1 GLF controls share native closure and setup objects.
add_library(volume_owner_support STATIC
  ${root}/src/amr_collectives.cpp ${root}/src/volume_radiation_setup.cpp
  ${root}/src/gaussian_pulse.cpp ${root}/src/constants.cpp ${root}/src/opacities.cpp
  ${root}/src/radiation.cpp ${root}/src/random.cpp ${root}/src/m2_transport.cpp
  ${root}/src/m4_closure.cpp ${root}/src/m4_slab.cpp
  ${root}/src/m2_closure.cpp ${root}/src/m3_closure.cpp ${root}/src/m3_slab.cpp)
target_include_directories(volume_owner_support PUBLIC ${root}/include ${root}/src ${SILO_INCLUDE_DIR})
target_link_libraries(volume_owner_support PUBLIC HPX::hpx)
target_compile_options(volume_owner_support PUBLIC -Wall -fno-fast-math -ffp-contract=off)

function(register_volume_test prefix target)
  add_test(NAME ${prefix}.OneOwner COMMAND ${target} ${ARGN} --sites=1 ${args})
  set_tests_properties(${prefix}.OneOwner PROPERTIES TIMEOUT 120)
  if(OCTOII_AMR_LAUNCHER)
    add_test(NAME ${prefix}.TwoOwners COMMAND ${launcher} $<TARGET_FILE:${target}>
      ${ARGN} --sites=2 ${args} --hpx:localities=2 --hpx:ini=hpx.parcel.mpi.enable=1)
    set_tests_properties(${prefix}.TwoOwners PROPERTIES TIMEOUT 120 PROCESSORS 2)
    if(OCTOII_AMR_THREE)
      add_test(NAME ${prefix}.ThreeOwners COMMAND ${three} $<TARGET_FILE:${target}>
        ${ARGN} --sites=3 ${args} --hpx:localities=3 --hpx:ini=hpx.parcel.mpi.enable=1)
      set_tests_properties(${prefix}.ThreeOwners PROPERTIES TIMEOUT 120 PROCESSORS 3)
    endif()
  endif()
endfunction()

foreach(kind IN ITEMS m1 m2 m3 material marshak)
  set(target check_amr_volume_${kind})
  string(REGEX REPLACE "^m" "VolumeM" prefix "${kind}")
  add_executable(${target} ${root}/tests/${target}.cpp)
  target_link_libraries(${target} PRIVATE volume_owner_support)
  register_volume_test(${prefix} ${target})
endforeach()
register_volume_test(VolumeSuOlson check_amr_volume_marshak --su-olson)

add_executable(check_amr_volume_sphere ${root}/tests/check_amr_volume_sphere.cpp)
target_link_libraries(check_amr_volume_sphere PRIVATE volume_owner_support)
register_volume_test(VolumeSphere check_amr_volume_sphere)
register_volume_test(VolumeSphereM4 check_amr_volume_sphere --m4)
register_volume_test(VolumeEquilibrium check_amr_volume_sphere --equilibrium)
register_volume_test(VolumeOptical check_amr_volume_sphere --optical)
foreach(count IN ITEMS OneOwner TwoOwners ThreeOwners)
  if(TEST VolumeSphereM4.${count})
    set_tests_properties(VolumeSphereM4.${count} VolumeOptical.${count} PROPERTIES TIMEOUT 300)
  endif()
endforeach()

add_executable(check_amr_volume_hydro ${root}/tests/check_amr_volume_hydro.cpp)
target_link_libraries(check_amr_volume_hydro PRIVATE volume_owner_support)
register_volume_test(VolumeHydro check_amr_volume_hydro)
register_volume_test(VolumeHydroWalls check_amr_volume_hydro --walls)
