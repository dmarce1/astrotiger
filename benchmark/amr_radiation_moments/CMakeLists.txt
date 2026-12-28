# Focused, CPU-only M1 owner pilot. No catalog or production target changes.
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

# Periodic Cartesian GLF M1 front and pulse.
add_executable(check_amr_volume_m1 ${root}/tests/check_amr_volume_m1.cpp
  ${root}/src/amr_collectives.cpp ${root}/src/volume_radiation_setup.cpp
  ${root}/src/gaussian_pulse.cpp ${root}/src/constants.cpp ${root}/src/opacities.cpp
  ${root}/src/m2_closure.cpp)
target_include_directories(check_amr_volume_m1 PRIVATE ${root}/include ${root}/src ${SILO_INCLUDE_DIR})
target_link_libraries(check_amr_volume_m1 PRIVATE HPX::hpx)
target_compile_options(check_amr_volume_m1 PRIVATE -Wall -fno-fast-math -ffp-contract=off)
add_test(NAME VolumeM1.OneOwner COMMAND check_amr_volume_m1 --sites=1 ${args})
if(OCTOII_AMR_LAUNCHER)
  add_test(NAME VolumeM1.TwoOwners COMMAND ${launcher} $<TARGET_FILE:check_amr_volume_m1>
    --sites=2 ${args} --hpx:localities=2 --hpx:ini=hpx.parcel.mpi.enable=1)
  set_tests_properties(VolumeM1.TwoOwners PROPERTIES PROCESSORS 2)
endif()
if(OCTOII_AMR_THREE AND OCTOII_AMR_LAUNCHER)
  add_test(NAME VolumeM1.ThreeOwners COMMAND ${three} $<TARGET_FILE:check_amr_volume_m1>
    --sites=3 ${args} --hpx:localities=3 --hpx:ini=hpx.parcel.mpi.enable=1)
  set_tests_properties(VolumeM1.ThreeOwners PROPERTIES PROCESSORS 3)
endif()
