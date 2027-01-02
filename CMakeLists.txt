cmake_minimum_required(VERSION 3.18)

# Avoid quota-limited /tmp without caching a scheduler's job-specific TMPDIR.
set(_octoii_tmpdir "")
if(IS_DIRECTORY "/var/tmp" AND ("$ENV{TMPDIR}" STREQUAL "" OR "$ENV{TMPDIR}" MATCHES "^(/var)?/tmp/?$"))
  set(_octoii_tmpdir "/var/tmp")
endif()
set(OCTOII_COMPILER_TMPDIR "${_octoii_tmpdir}" CACHE PATH
  "Compiler temporary directory (empty to inherit the build environment)")
if(OCTOII_COMPILER_TMPDIR)
  if(NOT IS_DIRECTORY "${OCTOII_COMPILER_TMPDIR}")
    message(FATAL_ERROR "OCTOII_COMPILER_TMPDIR is not a directory: ${OCTOII_COMPILER_TMPDIR}")
  endif()
  set(ENV{TMPDIR} "${OCTOII_COMPILER_TMPDIR}")
endif()

option(CMAKE_EXPORT_COMPILE_COMMANDS "Generate the compilation database for C++ editors" ON)
project(octoII LANGUAGES C CXX)

# Make and Ninja run separately from configure. Keep any existing launchers
# (including environment defaults for languages enabled later) in the chain.
if(OCTOII_COMPILER_TMPDIR)
  foreach(lang IN ITEMS C CXX CUDA Fortran)
    foreach(tool IN ITEMS COMPILER LINKER)
      set(launcher CMAKE_${lang}_${tool}_LAUNCHER)
      if(NOT DEFINED ${launcher} AND DEFINED ENV{${launcher}})
        set(${launcher} "$ENV{${launcher}}")
      endif()
      list(PREPEND ${launcher} env "TMPDIR=${OCTOII_COMPILER_TMPDIR}")
    endforeach()
  endforeach()
endif()

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ------------------------------------------------------------------------------
# FLAGS
# ------------------------------------------------------------------------------
set(ALL_FLAGS -std=c++23 -Wall -Wno-comma-subscript -I${PROJECT_SOURCE_DIR}/include)
if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(ppc|powerpc)")
  set(OCTOII_CPU_FLAGS -mcpu=native)
else()
  set(OCTOII_CPU_FLAGS -march=native)
endif()
set(CXX_FLAGS ${ALL_FLAGS} ${OCTOII_CPU_FLAGS})

# The C++ driver needs -pg for both compilation and the final link.
string(APPEND CMAKE_CXX_FLAGS_PROFILE " -g -pg -O2 -DNDEBUG")

# ------------------------------------------------------------------------------
# DEPENDENCIES
# ------------------------------------------------------------------------------
find_package(HDF5 REQUIRED COMPONENTS C CXX)
find_path(SILO_INCLUDE_DIR silo.h REQUIRED)
find_library(SILO_LIBRARY NAMES siloh5 silo REQUIRED)
# Only src/chemistry.cpp needs mathlib's periodic table.
find_path(MATHLIB_INCLUDE_DIR mathlib/physics/periodic_table.hpp
  HINTS "${PROJECT_SOURCE_DIR}/../mathlib/include"
  PATHS "${PROJECT_SOURCE_DIR}/include/third_party" REQUIRED)
add_library(chemistry STATIC src/chemistry.cpp src/abel.cpp src/abel_rates.cpp
  src/abel_cooling.cpp src/abel_modern.cpp)
target_include_directories(chemistry PUBLIC ${PROJECT_SOURCE_DIR}/include PRIVATE ${MATHLIB_INCLUDE_DIR})
target_compile_options(chemistry PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
target_link_options(chemistry INTERFACE $<$<CONFIG:Debug>:-fsanitize=address,undefined>)

add_library(grid_io INTERFACE)
target_include_directories(grid_io INTERFACE ${SILO_INCLUDE_DIR})
target_link_libraries(grid_io INTERFACE HDF5::HDF5 ${SILO_LIBRARY} chemistry)
# CUDA-enabled HPX packages enable the CUDA language during discovery.
list(APPEND CMAKE_SYSTEM_PROGRAM_PATH "/usr/local/cuda/bin")
if(NOT DEFINED CMAKE_CUDA_STANDARD)
  set(CMAKE_CUDA_STANDARD 20)
endif()
find_package(HPX CONFIG REQUIRED PATHS "$ENV{HOME}/local/hpx/${CMAKE_BUILD_TYPE}")
option(OCTOII_WITH_APEX "Instrument solver and I/O phases using the HPX APEX backend" OFF)
if(OCTOII_WITH_APEX AND NOT HPX_WITH_APEX)
  message(FATAL_ERROR "OCTOII_WITH_APEX requires an HPX installation built with HPX_WITH_APEX=ON")
endif()
find_library(OCTOII_STACKTRACE_LIBRARY
  NAMES stdc++exp stdc++_libbacktrace
  HINTS ${CMAKE_CXX_IMPLICIT_LINK_DIRECTORIES}
  REQUIRED
)

# ------------------------------------------------------------------------------
# GOOGLE TEST SETUP
# ------------------------------------------------------------------------------
include(CTest)
if(BUILD_TESTING)
  find_package(GTest 1.11 CONFIG QUIET)
  if(NOT GTest_FOUND)
    if(POLICY CMP0135)
      cmake_policy(SET CMP0135 NEW)
    endif()
    include(FetchContent)
    FetchContent_Declare(
      googletest
      URL https://github.com/google/googletest/archive/refs/tags/v1.15.2.zip
      URL_HASH SHA256=f179ec217f9b3b3f3c6e8b02d3e7eda997b49e4ce26d6b235c9053bec9c0bf9f
    )
    set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
    set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
    FetchContent_MakeAvailable(googletest)
  endif()
  include(GoogleTest)
endif()

# ------------------------------------------------------------------------------
# SOURCES
# ------------------------------------------------------------------------------
set(OCTOII_M2_LATITUDES 64 CACHE STRING "Even Gauss-Legendre order for gray M2 (2N azimuths)")
set_source_files_properties(src/m2_closure.cpp PROPERTIES
  COMPILE_DEFINITIONS OCTOII_M2_LATITUDES=${OCTOII_M2_LATITUDES})

set(OCTOII_M3_LATITUDES 64 CACHE STRING "Even Gauss-Legendre order for gray M3 (2N azimuths)")
set_source_files_properties(src/m3_closure.cpp src/m3_slab.cpp tests/test_literature_radiation.cpp PROPERTIES
  COMPILE_DEFINITIONS OCTOII_M3_LATITUDES=${OCTOII_M3_LATITUDES})

set(OCTOII_M4_LATITUDES 64 CACHE STRING "Even Gauss-Legendre order for gray M4 (2N azimuths)")
set_source_files_properties(src/m4_closure.cpp src/m4_slab.cpp PROPERTIES
  COMPILE_DEFINITIONS "OCTOII_M4_LATITUDES=${OCTOII_M4_LATITUDES};OCTOII_M3_LATITUDES=${OCTOII_M3_LATITUDES}")

# GCC can otherwise skip alignment when the M1 loop needs over ten bytes
# of padding. Align the caller since the convergence check is inlined.
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$")
  set_property(SOURCE src/multigroup.cpp APPEND PROPERTY COMPILE_OPTIONS
    $<$<OR:$<CONFIG:Release>,$<CONFIG:RelWithDebInfo>>:-falign-loops=16>)
endif()

set(octoII_src
  src/main.cpp
  src/problems.cpp
  src/hydro_run.cpp
  src/nodal_run.cpp
  src/nodal_amr.cpp
  src/nodal_amr_workers.cpp
  src/amr_gravity.cpp
  src/amr_resident.cpp
  src/amr_gas.cpp
  src/amr_launch.cpp
  src/mhd_run.cpp
  src/gravity_run.cpp
  src/scf_run.cpp
  src/grrad_problem.cpp
  src/dark_matter_run.cpp
  src/amr_dark_matter.cpp
  src/dark_matter_distributed.cpp
  src/radiation_run.cpp
  src/fld_run.cpp
  src/fld_amr_run.cpp
  src/fld_owner_run.cpp
  src/fld_owners.cpp
  src/fld_owner_adapt.cpp
  src/fld_owner_evolve.cpp
  src/fld_checkpoint.cpp
  src/fld_group_owner.cpp
  src/fld_group_owner_adapt.cpp
  src/fld_group_owner_checkpoint.cpp
  src/mcfld/run.cpp
  src/mcfld/distributed.cpp
  src/mcfld/distributed_diffusion.cpp
  src/mcfld/hpx_hydro.cpp
  src/pn_run.cpp
  src/pn_slab.cpp
  src/pn_exchange.cpp
  src/pn_cartesian.cpp
  src/ensman.cpp
  src/literature_hydro.cpp
  src/literature_gravity.cpp
  src/self_gravity_run.cpp
  src/literature_radiation.cpp
  src/radiation_plane.cpp
  src/volume_radiation_setup.cpp
  src/volume_radiation.cpp
  src/periodic_radiation.cpp
  src/amr_radiation_launch.cpp
  src/amr_light.cpp
  src/amr_radiation_hydro.cpp
  src/amr_radiation_hydro_run.cpp
  src/marshak.cpp
  src/m2_closure.cpp
  src/m3_closure.cpp
  src/m3_slab.cpp
  src/m4_closure.cpp
  src/m4_slab.cpp
  src/m2_transport.cpp
  src/multigroup.cpp
  src/planck.cpp
  src/gaussian_pulse.cpp
  src/constants.cpp
  src/options.cpp
  src/util.cpp
  src/opacities.cpp
  src/opal.cpp
  src/radiation.cpp
  src/random.cpp
)

set(octoII_header
   include/ader.hpp
   include/amr_exchange.hpp
   include/amr_frame.hpp
   include/cosmology.hpp
   include/amr_motion.hpp
   include/amr_rotation.hpp
   include/amr_hydro.hpp
   include/amr_mhd.hpp
   include/amr_potential.hpp
   include/amr_io.hpp
   include/amr_layout.hpp
   include/amr_transfer.hpp
   include/box.hpp
   include/checkpoint.hpp
   include/abel.hpp
   include/abel_modern.hpp
   include/abel_dg.hpp
   include/chemistry.hpp
   include/stellar_composition.hpp
   include/constants.hpp
   include/container_arithmetic.hpp
   include/dg/dg_declarations.hpp
   include/dg/dg_layout.hpp
   include/dg/dg_m1.hpp
   include/dg/dg_matrices.hpp
   include/dg/dg_nodal.hpp
   include/dg/dg_sweep.hpp
   include/dg/dg_tables.hpp
   include/dg/dg_transforms.hpp
   include/eigenvalues.hpp
   include/euler_state.hpp
   include/face.hpp
   include/hyper_subgrid.hpp
   include/weno.hpp
   include/weno_grid.hpp
   include/weno_species.hpp
   include/weno_amr.hpp
   include/weno_amr_species.hpp
   include/weno_mhd.hpp
   include/hyper_subgrid/timestep.ipp
   include/hyper_subgrid/advance.ipp
   include/hyper_subgrid/admissibility.ipp
   include/hyper_subgrid/limiter.ipp
   include/hyper_subgrid/flux.ipp
   include/euler_moments.hpp
   include/matrix.hpp
   include/matrix_core.hpp
   include/constrained_transport.hpp
   include/mhd_problems.hpp
   include/mhd_state.hpp
   include/opacities.hpp
   include/options.hpp
   include/radiation.hpp
   include/gray_exchange.hpp
   include/gray_state.hpp
   include/m3_closure.hpp
   include/m3_exchange.hpp
   include/m3_state.hpp
   include/m3_transport.hpp
   include/pn_slab.hpp
   include/pn_exchange.hpp
   include/pn_cartesian.hpp
   include/pn_dg.hpp
   include/m4_closure.hpp
   include/m4_exchange.hpp
   include/m4_state.hpp
   include/m4_transport.hpp
   src/gray_entropy.hpp
   src/gray_m4.hpp
   src/gray_closure.hpp
   include/m2_closure.hpp
   include/m2_exchange.hpp
   include/m2_state.hpp
   include/m2_transport.hpp
   include/multigroup.hpp
   include/multigroup_dg.hpp
   include/planck.hpp
   src/moment_exchange.hpp
   include/radiation_state.hpp
   include/random.hpp
   include/riemann_solver.hpp
   include/runge_kutta.hpp
   include/silo_output.hpp
   include/simd.hpp
   include/species.hpp
   include/species_ader.hpp
   include/srhd_problems.hpp
   include/srhd_state.hpp
   include/sod_shock_tube.hpp
   include/transverse_shocks.hpp
   include/util.hpp
)


# ------------------------------------------------------------------------------
# HEADER-ONLY DG TRANSFORMS
# ------------------------------------------------------------------------------
add_library(dg_transforms INTERFACE)
target_include_directories(dg_transforms INTERFACE ${PROJECT_SOURCE_DIR}/include)
target_compile_features(dg_transforms INTERFACE cxx_std_23)
target_compile_options(dg_transforms INTERFACE ${OCTOII_CPU_FLAGS})

add_library(linear_gr STATIC src/linear_gr.cpp src/linear_gr_run.cpp)
target_link_libraries(linear_gr PUBLIC dg_transforms)

add_subdirectory(src/mcfld)

include(cmake/bfp.cmake)
add_subdirectory(data EXCLUDE_FROM_ALL)
add_library(fo_ccz4 STATIC src/fo_ccz4.cpp src/fo_ccz4_run.cpp
  src/kerr_schild.cpp src/kerr_schild_run.cpp
  src/schwarzschild_puncture.cpp src/schwarzschild_puncture_run.cpp
  src/valencia.cpp src/valencia_coupled.cpp src/valencia_run.cpp
  src/valencia_atmosphere.cpp src/bsk24.cpp src/tov.cpp src/rotating_star.cpp src/tov_run.cpp
  src/grmhd.cpp src/grmhd_coupled.cpp)
target_link_libraries(fo_ccz4 PUBLIC dg_transforms PRIVATE bsk24_data)

add_executable(ffe_pulsar benchmark/ffe/main.cpp)
target_link_libraries(ffe_pulsar PRIVATE dg_transforms)
add_executable(ffe_oblique benchmark/ffe/oblique.cpp)
target_link_libraries(ffe_oblique PRIVATE fo_ccz4)

include(src/grrad.cmake)

add_library(linear_gr_valencia STATIC src/linear_gr_valencia.cpp src/linear_gr_valencia_run.cpp
  src/linear_gr_poisson.cpp src/linear_gr_poisson_run.cpp)
target_link_libraries(linear_gr_valencia PUBLIC linear_gr fo_ccz4)

add_executable(box_benchmark EXCLUDE_FROM_ALL benchmark/box_benchmark.cpp)
target_compile_options(box_benchmark PRIVATE ${CXX_FLAGS})

add_executable(dg_benchmark EXCLUDE_FROM_ALL benchmark/dg_benchmark.cpp)
target_link_libraries(dg_benchmark PRIVATE dg_transforms)
target_compile_options(dg_benchmark PRIVATE ${CXX_FLAGS})

add_executable(bernstein_minimum_benchmark EXCLUDE_FROM_ALL benchmark/bernstein_minimum.cpp)
target_link_libraries(bernstein_minimum_benchmark PRIVATE dg_transforms)

add_executable(m1_theta_benchmark EXCLUDE_FROM_ALL benchmark/m1_theta.cpp)
target_include_directories(m1_theta_benchmark PRIVATE tests)
target_link_libraries(m1_theta_benchmark PRIVATE dg_transforms)

add_executable(dg_constants_benchmark EXCLUDE_FROM_ALL benchmark/dg_constants.cpp)
target_link_libraries(dg_constants_benchmark PRIVATE dg_transforms)
target_compile_options(dg_constants_benchmark PRIVATE -ffunction-sections -fdata-sections)

add_library(amr_parallel STATIC src/amr_parallel.cpp src/amr_collectives.cpp src/amr_poisson.cpp)
target_link_libraries(amr_parallel PUBLIC dg_transforms HPX::hpx)
if(OCTOII_WITH_APEX)
  add_library(octoII_apex STATIC src/amr_apex.cpp)
  target_link_libraries(octoII_apex PRIVATE HPX::hpx)
  target_compile_definitions(octoII_apex PUBLIC OCTOII_WITH_APEX)
  target_compile_options(octoII_apex PRIVATE ${CXX_FLAGS}
    $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
  target_link_options(octoII_apex INTERFACE $<$<CONFIG:Debug>:-fsanitize=address,undefined>)
  target_link_libraries(amr_parallel PUBLIC octoII_apex)
  target_link_libraries(grid_io INTERFACE octoII_apex)
endif()
target_compile_options(amr_parallel PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
target_link_options(amr_parallel INTERFACE $<$<CONFIG:Debug>:-fsanitize=address,undefined>)

add_library(amr_mhd STATIC src/amr_mhd.cpp src/amr_magnetic_launch.cpp)
target_link_libraries(amr_mhd PUBLIC dg_transforms amr_parallel)
target_compile_options(amr_mhd PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
target_link_options(amr_mhd INTERFACE $<$<CONFIG:Debug>:-fsanitize=address,undefined>)

set(eb_sources src/eb/background.cpp src/eb/boltzmann.cpp src/eb/recombination.cpp)
add_library(cosmology STATIC src/cosmology.cpp ${eb_sources})
target_include_directories(cosmology PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_compile_options(cosmology PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
target_link_options(cosmology INTERFACE $<$<CONFIG:Debug>:-fsanitize=address,undefined>)

add_library(amr_hydro STATIC src/amr_hydro.cpp)
target_link_libraries(amr_hydro PUBLIC dg_transforms HPX::hpx grid_io amr_parallel cosmology)
target_compile_options(amr_hydro PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
target_link_options(amr_hydro INTERFACE $<$<CONFIG:Debug>:-fsanitize=address,undefined>)

add_library(dust INTERFACE)
target_link_libraries(dust INTERFACE amr_hydro)
add_library(dust_thermal STATIC src/dust_thermal.cpp src/dust_phase.cpp src/planck.cpp src/constants.cpp)
target_link_libraries(dust_thermal PUBLIC dust)
target_compile_options(dust_thermal PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
add_executable(dust_thermal_demo EXCLUDE_FROM_ALL benchmark/dust_thermal.cpp src/radiation.cpp src/random.cpp)
target_link_libraries(dust_thermal_demo PRIVATE dust_thermal ${OCTOII_STACKTRACE_LIBRARY})
add_executable(dust_hydro EXCLUDE_FROM_ALL benchmark/dust_hydro.cpp)
target_link_libraries(dust_hydro PRIVATE dust ${OCTOII_STACKTRACE_LIBRARY})
add_executable(dust_radiation EXCLUDE_FROM_ALL benchmark/dust_radiation.cpp
  src/amr_radiation_hydro.cpp src/radiation.cpp src/constants.cpp src/random.cpp)
target_link_libraries(dust_radiation PRIVATE dust ${OCTOII_STACKTRACE_LIBRARY})
if(BUILD_TESTING)
  add_executable(dust_tests tests/test_dust.cpp tests/test_dust_transport.cpp)
  target_link_libraries(dust_tests PRIVATE dust GTest::gtest_main ${OCTOII_STACKTRACE_LIBRARY})
  add_test(NAME Dust.Hydro COMMAND dust_tests)
  add_executable(dust_m1_tests tests/test_dust_radiation.cpp src/amr_radiation_hydro.cpp
    src/radiation.cpp src/constants.cpp src/random.cpp)
  target_link_libraries(dust_m1_tests PRIVATE dust GTest::gtest_main ${OCTOII_STACKTRACE_LIBRARY})
  add_test(NAME Dust.IndependentMeshes COMMAND dust_m1_tests)
  set_tests_properties(Dust.Hydro Dust.IndependentMeshes PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
endif()

option(OCTOII_HELMHOLTZ "Enable the tabulated Helmholtz EOS for Newtonian hydro" OFF)
add_executable(amr_radiation_overlap EXCLUDE_FROM_ALL benchmark/amr_radiation_overlap.cpp)
target_link_libraries(amr_radiation_overlap PRIVATE amr_parallel)
target_compile_options(amr_radiation_overlap PRIVATE ${OCTOII_CPU_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
add_executable(amr_species_halos EXCLUDE_FROM_ALL benchmark/amr_species_halos.cpp)
target_link_libraries(amr_species_halos PRIVATE amr_parallel)
target_compile_options(amr_species_halos PRIVATE
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
add_executable(hpx_patches benchmark/hpx_patches.cpp)
target_link_libraries(hpx_patches PRIVATE amr_hydro)
if(BUILD_TESTING)
  find_package(Python3 QUIET COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    add_test(NAME Problems.RunOptions COMMAND ${Python3_EXECUTABLE} -B
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_run_options.py $<TARGET_FILE:octoII>)
    set_tests_properties(Problems.RunOptions PROPERTIES TIMEOUT 180)
    add_test(NAME AmrDistributed.Catalog COMMAND ${Python3_EXECUTABLE} -B
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_catalog.py $<TARGET_FILE:octoII> --core)
    add_test(NAME AmrDistributed.CatalogVolumeMoments COMMAND ${Python3_EXECUTABLE} -B
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_catalog.py $<TARGET_FILE:octoII> --volume-moments)
    set_tests_properties(AmrDistributed.Catalog PROPERTIES TIMEOUT 180)
    set_tests_properties(AmrDistributed.CatalogVolumeMoments PROPERTIES TIMEOUT 600)
    add_test(NAME AmrDistributed.CoverageChecks COMMAND ${Python3_EXECUTABLE} -B
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_coverage.py)
    add_test(NAME AmrDistributed.CatalogCoverage COMMAND ${Python3_EXECUTABLE} -B
      ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/check_amr_coverage.py $<TARGET_FILE:octoII> --check-catalog)
    set_tests_properties(AmrDistributed.CoverageChecks AmrDistributed.CatalogCoverage
      PROPERTIES TIMEOUT 90)
  endif()
  add_test(NAME AmrDistributed.HpxOnly
    COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_hpx_only.cmake)
  add_executable(compare_patch_fields benchmark/compare_patch_fields.cpp)
  target_link_libraries(compare_patch_fields PRIVATE HDF5::HDF5)
  set(OCTOII_AMR_LAUNCHER "" CACHE STRING "Optional two-locality HPX launcher, e.g. mpiexec -n 2")
  include(cmake/coord_geometry.cmake)
  include(cmake/coord_forest.cmake)
  include(cmake/coord_modal_hydro.cmake)
  include(cmake/coord_amr.cmake)
  include(cmake/coord_nodal_dg.cmake)
  include(cmake/coord_weno.cmake)
  include(cmake/coord_radiation.cmake)
  include(cmake/coord_gravity.cmake)
  include(cmake/coord_particles.cmake)
  include(cmake/coord_mhd.cmake)
  include(cmake/coord_relativity.cmake)
  include(cmake/coord_outer.cmake)
  include(cmake/coord_release.cmake)
  # Keep the same numerical workload available for an uninstrumented comparison.
  add_executable(check_amr_apex tests/check_amr_apex.cpp tests/check_apex_physics.cpp
    src/amr_radiation_hydro.cpp src/radiation.cpp src/constants.cpp src/random.cpp)
  target_link_libraries(check_amr_apex PRIVATE amr_hydro dark_matter ${OCTOII_STACKTRACE_LIBRARY})
  if(NOT OCTOII_WITH_APEX)
    set_target_properties(check_amr_apex PROPERTIES EXCLUDE_FROM_ALL TRUE)
  else()
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    add_test(NAME Amr.Apex COMMAND ${Python3_EXECUTABLE} -B
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_apex.py $<TARGET_FILE:check_amr_apex>)
    set_tests_properties(Amr.Apex PROPERTIES TIMEOUT 120)
    if(OCTOII_AMR_LAUNCHER)
      add_test(NAME AmrDistributed.Apex COMMAND ${Python3_EXECUTABLE} -B
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_apex.py $<TARGET_FILE:check_amr_apex>
        "${OCTOII_AMR_LAUNCHER}")
      set_tests_properties(AmrDistributed.Apex PROPERTIES PROCESSORS 2 TIMEOUT 180)
    endif()
  endif()
  if(OCTOII_AMR_LAUNCHER)
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    set(amr_check_options)
    if(NOT OCTOII_HELMHOLTZ)
      list(APPEND amr_check_options --skip-helmholtz)
    endif()
    foreach(shard RANGE 1 6)
      add_test(NAME AmrDistributed.Checkpoints.${shard} COMMAND ${Python3_EXECUTABLE} -B
        ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/check_hpx_patches.py $<TARGET_FILE:octoII>
        --compare $<TARGET_FILE:compare_patch_fields> --threads 1 --launcher "${OCTOII_AMR_LAUNCHER}"
        --shard ${shard} 6 ${amr_check_options})
      set_tests_properties(AmrDistributed.Checkpoints.${shard} PROPERTIES PROCESSORS 2 TIMEOUT 600)
    endforeach()
    add_test(NAME AmrDistributed.HydroOverlap COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/bench_hydro_overlap.py $<TARGET_FILE:octoII>
      --comparator $<TARGET_FILE:compare_patch_fields> --threads 2 --launcher 2 "${OCTOII_AMR_LAUNCHER}"
      --verify --profile --width 16 --block 4 --end 1e-5)
    set_tests_properties(AmrDistributed.HydroOverlap PROPERTIES PROCESSORS 2 TIMEOUT 120)
    separate_arguments(amr_launcher NATIVE_COMMAND "${OCTOII_AMR_LAUNCHER}")
    set(amr_hpx_options --hpx:localities=2 --hpx:threads=1
      --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:use-process-mask)
    include(cmake/amr_mhd_owners.cmake)
    add_executable(check_amr_hydro_vote tests/test_amr_hydro_vote.cpp)
    target_link_libraries(check_amr_hydro_vote PRIVATE amr_hydro)
    target_compile_options(check_amr_hydro_vote PRIVATE ${CXX_FLAGS})
    add_test(NAME AmrDistributed.HydroVote COMMAND ${amr_launcher}
      $<TARGET_FILE:check_amr_hydro_vote> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.HydroVote PROPERTIES PROCESSORS 2 TIMEOUT 60
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_AMR_PROFILE=1")
    add_executable(check_amr_ownership tests/test_amr_ownership.cpp)
    target_link_libraries(check_amr_ownership PRIVATE amr_hydro)
    target_compile_options(check_amr_ownership PRIVATE ${CXX_FLAGS})
    add_test(NAME AmrDistributed.Ownership COMMAND ${amr_launcher}
      $<TARGET_FILE:check_amr_ownership> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.Ownership PROPERTIES PROCESSORS 2 TIMEOUT 60
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
    add_executable(check_amr_partial tests/test_amr_partial.cpp)
    target_link_libraries(check_amr_partial PRIVATE amr_hydro)
    target_compile_options(check_amr_partial PRIVATE ${CXX_FLAGS})
    add_test(NAME AmrDistributed.FieldHalos COMMAND ${amr_launcher}
      $<TARGET_FILE:check_amr_partial> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.FieldHalos PROPERTIES PROCESSORS 2 TIMEOUT 180
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
    add_executable(check_amr_boundaries tests/check_amr_boundaries.cpp)
    target_link_libraries(check_amr_boundaries PRIVATE amr_parallel)
    target_compile_options(check_amr_boundaries PRIVATE ${CXX_FLAGS})
    add_test(NAME AmrDistributed.PhysicalBoundaries COMMAND ${amr_launcher}
      $<TARGET_FILE:check_amr_boundaries> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.PhysicalBoundaries PROPERTIES PROCESSORS 2 TIMEOUT 60
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
    add_executable(check_amr_light tests/test_amr_light.cpp src/amr_light.cpp)
    target_link_libraries(check_amr_light PRIVATE amr_parallel)
    target_compile_options(check_amr_light PRIVATE ${CXX_FLAGS})
    add_test(NAME AmrDistributed.ResidentLight COMMAND ${amr_launcher}
      $<TARGET_FILE:check_amr_light> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.ResidentLight PROPERTIES PROCESSORS 2 TIMEOUT 60
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_TEST_SITES=2")
    add_executable(check_amr_slabs tests/check_amr_slabs.cpp)
    target_link_libraries(check_amr_slabs PRIVATE amr_parallel gravity)
    target_compile_options(check_amr_slabs PRIVATE
      $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
    add_test(NAME AmrDistributed.PoissonSlabs COMMAND ${amr_launcher}
      $<TARGET_FILE:check_amr_slabs> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.PoissonSlabs PROPERTIES PROCESSORS 2 TIMEOUT 180)
    set_property(TARGET amr_radiation_overlap PROPERTY EXCLUDE_FROM_ALL FALSE)
    add_test(NAME AmrDistributed.RadiationOverlap COMMAND ${amr_launcher}
      $<TARGET_FILE:amr_radiation_overlap> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.RadiationOverlap PROPERTIES PROCESSORS 2 TIMEOUT 60)
    set_property(TARGET amr_species_halos PROPERTY EXCLUDE_FROM_ALL FALSE)
    add_test(NAME AmrDistributed.SpeciesHalos COMMAND ${amr_launcher}
      $<TARGET_FILE:amr_species_halos> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.SpeciesHalos PROPERTIES PROCESSORS 2 TIMEOUT 60)
    add_test(NAME AmrDistributed.Species COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/check_species_hpx.py $<TARGET_FILE:octoII>
      --launcher "${OCTOII_AMR_LAUNCHER}")
    add_test(NAME AmrDistributed.WenoSpecies COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/check_species_hpx.py $<TARGET_FILE:octoII>
      --launcher "${OCTOII_AMR_LAUNCHER}" --reconstruction=weno
      --case euler2_rk_subcycle --case euler2_ader_subcycle)
    set_tests_properties(AmrDistributed.Species AmrDistributed.WenoSpecies
      PROPERTIES PROCESSORS 2 TIMEOUT 600
      SKIP_RETURN_CODE 77 RESOURCE_LOCK species_hpx)
  endif()
  include(cmake/amr_mhd_gravity.cmake)
  include(cmake/dust_radiation.cmake)
  add_test(NAME AmrParallel.Sod COMMAND hpx_patches --hpx:threads=2 --hpx:use-process-mask
    --width=32 --levels=2 --cycles=4 --repeats=1)
  add_test(NAME AmrParallel.OctreeSod COMMAND hpx_patches --hpx:threads=2 --hpx:use-process-mask
    --octree --width=32 --levels=1 --cycles=7 --repeats=1)
  add_test(NAME AmrParallel.Sedov COMMAND hpx_patches --hpx:threads=2 --hpx:use-process-mask
    --volume --octree --width=12 --cycles=2 --repeats=1)
  set_tests_properties(AmrParallel.Sod AmrParallel.OctreeSod AmrParallel.Sedov
    PROPERTIES ENVIRONMENT "APEX_DISABLE=1" PROCESSORS 2)
endif()
add_executable(ader_patch_time EXCLUDE_FROM_ALL benchmark/ader_patch_time/compare.cpp src/util.cpp)
target_compile_options(ader_patch_time PRIVATE ${CXX_FLAGS})
target_link_libraries(ader_patch_time PRIVATE amr_hydro ${OCTOII_STACKTRACE_LIBRARY})
add_executable(amr_benchmark EXCLUDE_FROM_ALL benchmark/amr_benchmark.cpp src/util.cpp)
target_link_libraries(amr_benchmark PRIVATE amr_hydro ${OCTOII_STACKTRACE_LIBRARY})

add_executable(subgrid_benchmark EXCLUDE_FROM_ALL benchmark/subgrid_benchmark.cpp src/util.cpp)
target_compile_options(subgrid_benchmark PRIVATE ${CXX_FLAGS})
target_link_libraries(subgrid_benchmark PRIVATE dg_transforms HPX::hpx grid_io ${OCTOII_STACKTRACE_LIBRARY})

add_executable(moving_quirk EXCLUDE_FROM_ALL benchmark/moving_quirk.cpp)
target_link_libraries(moving_quirk PRIVATE dg_transforms HPX::hpx grid_io ${OCTOII_STACKTRACE_LIBRARY})

add_executable(radiation_diffusion benchmark/radiation_diffusion.cpp)
target_compile_options(radiation_diffusion PRIVATE ${CXX_FLAGS})
target_link_libraries(radiation_diffusion PRIVATE dg_transforms HPX::hpx grid_io ${OCTOII_STACKTRACE_LIBRARY})

set(OCTOII_NUCLEAR_NETWORK "off" CACHE STRING "Constant-density nuclear reaction network")
set_property(CACHE OCTOII_NUCLEAR_NETWORK PROPERTY STRINGS
  off aprox13 he-burn-19am cno_he_burn_34am ase-iron net90)
if(OCTOII_NUCLEAR_NETWORK AND NOT OCTOII_NUCLEAR_NETWORK MATCHES
    "^(aprox13|he-burn-19am|cno_he_burn_34am|ase-iron|net90)$")
  message(FATAL_ERROR "Unknown OCTOII_NUCLEAR_NETWORK: ${OCTOII_NUCLEAR_NETWORK}")
endif()

if(OCTOII_HELMHOLTZ OR OCTOII_NUCLEAR_NETWORK)
  add_subdirectory(third_party/helmholtz)
  set_property(TARGET helmholtz_example PROPERTY EXCLUDE_FROM_ALL TRUE)
endif()

if(OCTOII_NUCLEAR_NETWORK)
  if(OCTOII_NUCLEAR_NETWORK STREQUAL "net90")
    enable_language(Fortran)
  endif()
  # All translation units must see the same Options layout.
  add_compile_definitions(OCTOII_NUCLEAR)
  if(OCTOII_HELMHOLTZ)
    add_compile_definitions(OCTOII_REACTIVE_HYDRO)
  endif()
  add_subdirectory(src/nuclear)
endif()

if(OCTOII_HELMHOLTZ)
  add_library(astro_helmholtz STATIC src/helmholtz_eos.cpp src/saha.cpp)
  target_link_libraries(astro_helmholtz PUBLIC dg_transforms helmholtz::helmholtz)
  target_compile_options(astro_helmholtz PRIVATE
    $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
  target_link_options(astro_helmholtz INTERFACE $<$<CONFIG:Debug>:-fsanitize=address,undefined>)
  target_compile_definitions(astro_helmholtz PUBLIC OCTOII_HELMHOLTZ)
  if(OCTOII_NUCLEAR_NETWORK)
    target_link_libraries(astro_helmholtz PUBLIC astro_nuclear)
  endif()
  target_link_libraries(amr_hydro PUBLIC astro_helmholtz)
endif()

option(OCTOII_BUILD_PHYSICS_MMS "Build composable manufactured solutions with hpxfft" OFF)
option(OCTOII_DISTRIBUTED_2LPT "Distribute fresh 2LPT initial conditions with hpxfft" OFF)
option(OCTOII_DISTRIBUTED_GRAVITY "Distribute periodic and isolated gravity with hpxfft" OFF)
option(OCTOII_BUILD_MMS "Build the periodic manufactured solution study" ON)
find_package(PkgConfig QUIET)
if(PkgConfig_FOUND)
  pkg_check_modules(FFTW3 QUIET IMPORTED_TARGET fftw3)
endif()
option(OCTOII_JAMES "Enable James isolated gravity boundaries with FFTW3" ${FFTW3_FOUND})
# Use just one FFTW implementation in executables that also link James gravity.
function(octoII_add_hpxfft)
  # Keep upstream benchmark programs and their optional launchers out of OctoII.
  set(BUILD_TESTS OFF)
  set(BUILD_SHARED_LIBS OFF)
  set(ENABLE_HPX ON)
  set(DISABLE_FORTRAN ON)
  if(NOT EXISTS "${PROJECT_SOURCE_DIR}/hpxfft/fftw/kernel/ifftw.h")
    message(FATAL_ERROR "Run git submodule update --init --recursive -- hpxfft and prepare its codelets")
  endif()
  add_subdirectory("${PROJECT_SOURCE_DIR}/hpxfft" hpxfft EXCLUDE_FROM_ALL)
endfunction()
if(OCTOII_BUILD_PHYSICS_MMS OR OCTOII_DISTRIBUTED_2LPT OR OCTOII_DISTRIBUTED_GRAVITY)
  octoII_add_hpxfft()
  set(OCTOII_LOCAL_FFTW fftw3)
else()
  set(OCTOII_LOCAL_FFTW PkgConfig::FFTW3)
endif()
if((OCTOII_BUILD_MMS OR OCTOII_JAMES) AND NOT TARGET ${OCTOII_LOCAL_FFTW})
  message(FATAL_ERROR "MMS and James gravity require FFTW3 via pkg-config. Disable both for a build without FFTW3.")
endif()

# Plane symmetry uses direct integration. The 2D/3D scalar projection
# uses the same single-locality FFTW as the existing periodic transforms.
if(TARGET ${OCTOII_LOCAL_FFTW})
  target_sources(linear_gr_valencia PRIVATE src/linear_gr_svt.cpp)
  target_link_libraries(linear_gr_valencia PRIVATE ${OCTOII_LOCAL_FFTW})
  target_compile_definitions(linear_gr_valencia PUBLIC OCTOII_POISSON_FFTW)
endif()

function(gravity_target target)
  add_library(${target} STATIC ${ARGN} src/gravity.cpp src/gravity_fmm.cpp src/gravity_multipole.cpp)
  target_include_directories(${target} PUBLIC ${PROJECT_SOURCE_DIR}/include)
  target_compile_options(${target} PRIVATE ${CXX_FLAGS}
    $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
  target_link_options(${target} INTERFACE $<$<CONFIG:Debug>:-fsanitize=address,undefined>)
  if(TARGET ${OCTOII_LOCAL_FFTW})
    target_sources(${target} PRIVATE src/gravity_fft.cpp)
    target_compile_definitions(${target} PUBLIC OCTOII_GRAVITY_FFTW)
    target_link_libraries(${target} PRIVATE ${OCTOII_LOCAL_FFTW})
  endif()
  if(OCTOII_JAMES)
    target_sources(${target} PRIVATE src/gravity_james.cpp)
    target_compile_definitions(${target} PUBLIC OCTOII_JAMES)
  endif()
endfunction()

gravity_target(gravity)
if(OCTOII_DISTRIBUTED_GRAVITY)
  target_compile_definitions(amr_parallel PUBLIC OCTOII_DISTRIBUTED_GRAVITY)
  target_sources(amr_parallel PRIVATE src/gravity_fft_distributed.cpp)
  target_link_libraries(amr_parallel PRIVATE FFTW3::fftw3_hpx gravity)
  add_executable(gravity_distributed_tests tests/test_gravity_distributed.cpp
    src/gravity_run.cpp src/constants.cpp)
  target_link_libraries(gravity_distributed_tests PRIVATE amr_parallel gravity FFTW3::fftw3_hpx)
  target_compile_options(gravity_distributed_tests PRIVATE ${CXX_FLAGS})
  if(NOT BUILD_TESTING)
    set_target_properties(gravity_distributed_tests PROPERTIES EXCLUDE_FROM_ALL TRUE)
  endif()
  add_executable(gravity_scaling EXCLUDE_FROM_ALL benchmark/gravity_compare/distributed.cpp)
  target_link_libraries(gravity_scaling PRIVATE amr_parallel gravity FFTW3::fftw3_hpx)
  target_compile_options(gravity_scaling PRIVATE ${CXX_FLAGS})
endif()
target_sources(gravity PRIVATE src/scf.cpp)
if(OCTOII_HELMHOLTZ AND OCTOII_NUCLEAR_NETWORK)
  add_library(white_dwarf STATIC src/white_dwarf.cpp)
  target_link_libraries(white_dwarf PUBLIC gravity astro_helmholtz)
  target_compile_options(white_dwarf PRIVATE
    $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
endif()
add_library(fld STATIC src/fld.cpp src/fld_amr.cpp src/fld_regrid.cpp src/fld_reduce.cpp)
target_link_libraries(fld PRIVATE amr_parallel)
target_include_directories(fld PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_compile_options(fld PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
target_link_options(fld INTERFACE $<$<CONFIG:Debug>:-fsanitize=address,undefined>)
if(OCTOII_BUILD_PHYSICS_MMS)
  add_subdirectory(tests/mms)
endif()
# The dark-matter driver is single-locality. Use the same local FFTW as
# James/MMS, retaining checkpoint reads and the other ICs without FFTW.
add_library(lpt STATIC src/lpt/generator.cpp)
target_link_libraries(lpt PUBLIC cosmology)
target_compile_options(lpt PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
target_link_options(lpt INTERFACE $<$<CONFIG:Debug>:-fsanitize=address,undefined>)
if(TARGET ${OCTOII_LOCAL_FFTW})
  set(OCTOII_HAVE_2LPT ON)
  target_sources(lpt PRIVATE src/lpt/lattice.cpp src/lpt/spectrum.cpp)
  target_compile_definitions(lpt PRIVATE OCTOII_2LPT)
  target_link_libraries(lpt PRIVATE ${OCTOII_LOCAL_FFTW} HPX::hpx)
endif()
if(OCTOII_DISTRIBUTED_2LPT)
  target_sources(lpt PRIVATE src/lpt/distributed.cpp)
  target_compile_definitions(lpt PUBLIC OCTOII_DISTRIBUTED_2LPT)
  target_link_libraries(lpt PRIVATE FFTW3::fftw3_hpx)
endif()

add_library(dark_matter STATIC src/dark_matter.cpp src/dark_matter_io.cpp
  src/lightcone.cpp src/lightcone_map.cpp)
target_link_libraries(dark_matter PUBLIC gravity cosmology PRIVATE HDF5::HDF5)
if(OCTOII_WITH_APEX)
  target_link_libraries(dark_matter PUBLIC octoII_apex)
endif()
target_compile_options(dark_matter PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
target_link_options(dark_matter INTERFACE $<$<CONFIG:Debug>:-fsanitize=address,undefined>)

target_sources(dark_matter PRIVATE src/rockstar.cpp src/rockstar_phase.cpp
  src/rockstar_potential.cpp src/rockstar_catalogue.cpp src/rockstar_io.cpp)

if(OCTOII_JAMES)
  function(nodal_star_target target source simd library)
    add_executable(${target} ${ARGN} ${source})
    target_link_libraries(${target} PRIVATE ${library})
    target_compile_definitions(${target} PRIVATE OCTOII_NODAL_MULTIGRID)
    target_compile_options(${target} PRIVATE ${OCTOII_CPU_FLAGS})
    if(simd)
      target_compile_definitions(${target} PRIVATE OCTOII_NODAL_SIMD_GRAVITY)
    endif()
  endfunction()
  nodal_star_target(nodal_star_multigrid benchmark/nodal_star_3d.cpp OFF gravity EXCLUDE_FROM_ALL)
  nodal_star_target(nodal_star_multigrid_simd benchmark/nodal_star_3d.cpp ON gravity EXCLUDE_FROM_ALL)
  foreach(target nodal_star_multigrid nodal_star_multigrid_simd)
    target_compile_definitions(${target} PRIVATE OCTOII_NODAL_TIMING)
  endforeach()
  nodal_star_target(nodal_star_surface benchmark/nodal_star_3d.cpp ON gravity EXCLUDE_FROM_ALL)
  target_compile_definitions(nodal_star_surface PRIVATE OCTOII_NODAL_TIMING
    OCTOII_SURFACE_TIMING)
  # Clock only fine-grid smoothing in this benchmark, including row transposes.
  gravity_target(nodal_smoother_gravity EXCLUDE_FROM_ALL)
  target_compile_definitions(nodal_smoother_gravity PUBLIC OCTOII_SMOOTHER_TIMING)
  nodal_star_target(nodal_star_smoother benchmark/nodal_star_3d.cpp ON nodal_smoother_gravity
    EXCLUDE_FROM_ALL)
  target_compile_definitions(nodal_star_smoother PRIVATE OCTOII_NODAL_TIMING)
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    # Keep all sampling markers out of the normal library and timing controls.
    gravity_target(nodal_profile_gravity EXCLUDE_FROM_ALL)
    target_compile_definitions(nodal_profile_gravity PUBLIC OCTOII_NODAL_PROFILE)
    nodal_star_target(nodal_star_profile benchmark/nodal_star_3d.cpp ON nodal_profile_gravity
      EXCLUDE_FROM_ALL benchmark/nodal_profile.cpp)
    target_compile_definitions(nodal_star_profile PRIVATE OCTOII_NODAL_TIMING)
    target_link_libraries(nodal_star_profile PRIVATE rt)
  endif()
endif()

if(OCTOII_BUILD_MMS)
  add_library(mms_problem STATIC src/mms_profile.cpp src/mms_problem.cpp)
  target_compile_options(mms_problem PRIVATE ${CXX_FLAGS})
  target_link_libraries(mms_problem PRIVATE ${OCTOII_LOCAL_FFTW})
  add_executable(mms_convergence benchmark/mms_convergence.cpp
    src/radiation.cpp src/random.cpp src/constants.cpp)
  target_link_libraries(mms_convergence PRIVATE mms_problem dg_transforms HPX::hpx
    grid_io ${OCTOII_STACKTRACE_LIBRARY})
  add_executable(hydro_benchmark EXCLUDE_FROM_ALL benchmark/hydro_benchmark.cpp
    src/radiation.cpp src/random.cpp src/constants.cpp)
  target_link_libraries(hydro_benchmark PRIVATE mms_problem dg_transforms HPX::hpx
    grid_io ${OCTOII_STACKTRACE_LIBRARY})
  foreach(order RANGE 1 4)
    add_library(mms_order_${order} OBJECT src/mms_run.cpp)
    target_compile_definitions(mms_order_${order} PRIVATE MMS_ORDER=${order})
    target_link_libraries(mms_order_${order} PRIVATE dg_transforms HPX::hpx grid_io)
    target_link_libraries(mms_convergence PRIVATE mms_order_${order})
  endforeach()
endif()

# ------------------------------------------------------------------------------
# OCTOII EXECUTABLE
# ------------------------------------------------------------------------------
# Crash diagnostics use Boost.Stacktrace with libbacktrace.
add_library(octoII_stacktrace STATIC src/stack_trace.cpp include/stack_trace.hpp)
target_include_directories(octoII_stacktrace PUBLIC "${PROJECT_SOURCE_DIR}/include")
if(NOT MSVC)
  if(NOT TARGET Boost::headers)
    find_package(Boost CONFIG REQUIRED)
  endif()
  list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake")
  find_package(Libbacktrace REQUIRED)
  list(POP_BACK CMAKE_MODULE_PATH)
  target_link_libraries(octoII_stacktrace PRIVATE Boost::headers Libbacktrace::libbacktrace ${CMAKE_DL_LIBS})
  target_compile_definitions(octoII_stacktrace PRIVATE BOOST_STACKTRACE_USE_BACKTRACE)
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(octoII_stacktrace PRIVATE -fno-omit-frame-pointer)
  endif()
endif()

add_hpx_executable(
  octoII
  DEPENDENCIES
    amr_hydro
    amr_mhd
    dg_transforms
    fo_ccz4
    gr_radiation
    linear_gr
    linear_gr_valencia
    fld
    mcfld
    gravity
    dark_matter
    lpt
    grid_io
    octoII_stacktrace
    ${OCTOII_STACKTRACE_LIBRARY}
  SOURCES
    ${octoII_src}
  HEADERS
    ${octoII_header}
)
set_target_properties(octoII PROPERTIES ENABLE_EXPORTS ON)
target_link_libraries(octoII PRIVATE opal_data tops_data)
if(BUILD_TESTING AND UNIX)
  add_subdirectory(tests/stacktrace)
endif()
include(cmake/binary_puncture.cmake)
include(cmake/binary_inspiral.cmake)
if(OCTOII_JAMES AND OCTOII_HELMHOLTZ AND OCTOII_NUCLEAR_NETWORK STREQUAL "aprox13")
  add_library(dwd_driver STATIC src/dwd_merger.cpp src/dwd_distributed.cpp src/dwd_orbit.cpp src/dwd_profiles.cpp src/dwd_options.cpp)
  target_link_libraries(dwd_driver PUBLIC amr_hydro dark_matter white_dwarf ${OCTOII_STACKTRACE_LIBRARY})
  target_compile_definitions(dwd_driver PUBLIC OCTOII_DWD)
  target_compile_options(dwd_driver PRIVATE ${CXX_FLAGS})
  target_link_libraries(octoII PRIVATE dwd_driver)
  add_executable(dwd_merger src/dwd_main.cpp src/util.cpp)
  target_link_libraries(dwd_merger PRIVATE dwd_driver)
endif()
include(cmake/amr_spacetime.cmake)
# PASS_REGULAR_EXPRESSION alone ignores nonzero exit codes.
function(checked_output name status pattern target)
  add_test(NAME ${name} COMMAND ${CMAKE_COMMAND} "-Dexpected=${status}" "-Dpattern=${pattern}"
    -P ${PROJECT_SOURCE_DIR}/tests/check_exit_and_output.cmake $<TARGET_FILE:${target}> ${ARGN})
endfunction()
include(cmake/relativistic_amr.cmake)
include(cmake/rotating_grmhd.cmake)
include(cmake/amr_noh.cmake)
include(cmake/amr_corner.cmake)
include(cmake/amr_volume_tube.cmake)
include(cmake/amr_physical.cmake)
include(cmake/amr_mhd_tube.cmake)
include(cmake/amr_coupling.cmake)
include(cmake/amr_coupled_checks.cmake)
include(cmake/amr_coupled_options.cmake)
include(cmake/amr_radiation_cli.cmake)
include(cmake/amr_benchmark_cli.cmake)
include(cmake/curvature_synchrotron.cmake)

if(OCTOII_BUILD_MMS)
  set_source_files_properties(src/problems.cpp PROPERTIES COMPILE_DEFINITIONS OCTOII_BUILD_MMS)
  target_sources(octoII PRIVATE src/amr_mms.cpp)
  target_link_libraries(octoII PRIVATE mms_problem)
  foreach(order RANGE 1 4)
    target_link_libraries(octoII PRIVATE mms_order_${order})
  endforeach()
endif()

if(OCTOII_HELMHOLTZ)
  target_link_libraries(octoII PRIVATE astro_helmholtz)
endif()

if(OCTOII_NUCLEAR_NETWORK)
  target_sources(octoII PRIVATE src/amr_nuclear_burn.cpp)
  target_link_libraries(octoII PRIVATE astro_nuclear)
endif()

target_compile_options(octoII PUBLIC
  $<$<CONFIG:Release>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -O3>>
  $<$<CONFIG:Debug>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -O0 -g -fno-omit-frame-pointer -fsanitize=address>>
  $<$<CONFIG:Profile>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS}>>
)

target_link_options(octoII PUBLIC
  $<$<CONFIG:Debug>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -rdynamic -fsanitize=address>>
)

include(cmake/fld_euler.cmake)

if(BUILD_TESTING)
  function(problem_test name)
    set(defaults --hpx:threads=1 --hpx:use-process-mask --output.enabled=false)
    cmake_parse_arguments(PARSE_ARGV 1 case "" "EXPECT;REJECT" "")
    if(DEFINED case_EXPECT)
      checked_output(Problems.${name} 0 "${case_EXPECT}" octoII ${defaults} ${case_UNPARSED_ARGUMENTS})
    elseif(DEFINED case_REJECT)
      checked_output(Problems.${name} 1 "${case_REJECT}" octoII ${defaults} ${case_UNPARSED_ARGUMENTS})
    else()
      add_test(NAME Problems.${name} COMMAND octoII ${defaults} ${ARGN})
    endif()
    set_tests_properties(Problems.${name} PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  endfunction()
  problem_test(List --run.listProblems)
  add_executable(linear_gr_tests tests/test_linear_gr.cpp tests/test_linear_gr_dg.cpp)
  target_link_libraries(linear_gr_tests PRIVATE linear_gr GTest::gtest_main)
  gtest_discover_tests(linear_gr_tests)
  add_executable(linear_gr_valencia_tests tests/test_linear_gr_valencia.cpp)
  target_link_libraries(linear_gr_valencia_tests PRIVATE linear_gr_valencia GTest::gtest_main)
  gtest_discover_tests(linear_gr_valencia_tests)
  add_executable(linear_gr_poisson_tests tests/test_linear_gr_poisson.cpp)
  target_link_libraries(linear_gr_poisson_tests PRIVATE linear_gr_valencia GTest::gtest_main)
  gtest_discover_tests(linear_gr_poisson_tests)
  problem_test(GrhdPoisson --run.problem=grhd_poisson --grid.cellsPerAxis=8
    --grid.order=3 --run.finalTime=0.125)
  set_tests_properties(Problems.GrhdPoisson PROPERTIES
    PASS_REGULAR_EXPRESSION "grhd_poisson steps=[1-9]")
  if(TARGET ${OCTOII_LOCAL_FFTW})
    add_executable(linear_gr_svt_tests tests/test_linear_gr_svt.cpp)
    target_link_libraries(linear_gr_svt_tests PRIVATE linear_gr_valencia GTest::gtest_main)
    gtest_discover_tests(linear_gr_svt_tests)
    foreach(name grhd_svt grhd_svt_2d grhd_svt_3d)
      problem_test(${name} --run.problem=${name} --grid.cellsPerAxis=5
        --grid.order=2 --run.finalTime=0.02)
      set_tests_properties(Problems.${name} PROPERTIES
        PASS_REGULAR_EXPRESSION "${name} steps=[1-9].*peak_shift=[1-9].*peak_h_tt=[1-9]")
    endforeach()
    foreach(dim 2 3)
      problem_test(GrhdPoisson${dim}D --run.problem=grhd_poisson_${dim}d
        --grid.cellsPerAxis=4 --grid.order=2 --run.finalTime=0.02)
      set_tests_properties(Problems.GrhdPoisson${dim}D PROPERTIES
        PASS_REGULAR_EXPRESSION "grhd_poisson_${dim}d steps=[1-9]")
    endforeach()
  endif()
  problem_test(GrhdLinearGr --run.problem=grhd_linear_gr --grid.cellsPerAxis=8
    --grid.order=3 --run.finalTime=0.125)
  set_tests_properties(Problems.GrhdLinearGr PROPERTIES
    PASS_REGULAR_EXPRESSION "grhd_linear_gr steps=[1-9]")
  foreach(mode wave source)
    problem_test(LinearGr_${mode} --run.problem=linear_gr_${mode} --grid.cellsPerAxis=8
      --grid.order=3 --run.finalTime=0.125)
    set_tests_properties(Problems.LinearGr_${mode} PROPERTIES
      PASS_REGULAR_EXPRESSION "linear_gr steps=[1-9]")
  endforeach()
  option(OCTOII_GRACKLE_TESTS "Compare primordial chemistry with installed Grackle" OFF)
  if(OCTOII_GRACKLE_TESTS)
    find_package(PkgConfig REQUIRED)
    pkg_check_modules(Grackle REQUIRED IMPORTED_TARGET grackle>=3.4)
    add_executable(abel_grackle_tests tests/test_abel_grackle.cpp)
    target_link_libraries(abel_grackle_tests PRIVATE chemistry PkgConfig::Grackle)
    add_test(NAME Abel.Grackle COMMAND abel_grackle_tests)
  endif()
  add_executable(abel_hydro_tests tests/test_abel_hydro.cpp)
  target_link_libraries(abel_hydro_tests PRIVATE amr_hydro GTest::gtest_main
    ${OCTOII_STACKTRACE_LIBRARY})
  add_test(NAME AbelHydro.Split COMMAND abel_hydro_tests)
  set_tests_properties(AbelHydro.Split PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  if(Python3_Interpreter_FOUND)
    add_test(NAME AbelHydro.Gravity COMMAND ${Python3_EXECUTABLE} -B
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_abel_gravity.py $<TARGET_FILE:octoII>
      --compare $<TARGET_FILE:compare_patch_fields> --launcher "${OCTOII_AMR_LAUNCHER}")
  endif()
  problem_test(AbelExpansion --run.problem=sod_3d --grid.cellsPerAxis=4 --amr.levels=1
    --grid.scale.hubbleConstant=1 --abel.hydro=true --abel.spectrum=20:1e8 --run.finalTime=1e-5)
  set_tests_properties(Problems.AbelExpansion PROPERTIES PASS_REGULAR_EXPRESSION "abel_heat=([1-9]|0[.]0*[1-9])")
  if(OCTOII_HAVE_2LPT)
    if(Python3_Interpreter_FOUND)
      add_test(NAME AbelHydro.Live2LPT COMMAND ${Python3_EXECUTABLE} -B
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_abel_lpt.py $<TARGET_FILE:octoII>
        --compare $<TARGET_FILE:compare_patch_fields> --launcher "${OCTOII_AMR_LAUNCHER}")
      if(OCTOII_DISTRIBUTED_2LPT AND OCTOII_AMR_LAUNCHER)
        add_executable(amr_live_lpt_dump tests/amr_live_lpt_dump.cpp)
        target_link_libraries(amr_live_lpt_dump PRIVATE HDF5::HDF5)
        function(add_live_lpt_test name)
          add_test(NAME AmrDistributed.Live2LPT.${name} COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_live_lpt.py $<TARGET_FILE:octoII>
            --reader $<TARGET_FILE:amr_live_lpt_dump> ${ARGN}
            --launcher "${OCTOII_AMR_LAUNCHER}")
          set_tests_properties(AmrDistributed.Live2LPT.${name} PROPERTIES PROCESSORS 2 TIMEOUT 1000
            ENVIRONMENT "APEX_DISABLE=1;OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1")
        endfunction()
        add_live_lpt_test(none --chemistry none)
        add_live_lpt_test(modern_early --chemistry modern --early-abel)
        set_tests_properties(AmrDistributed.Live2LPT.modern_early PROPERTIES TIMEOUT 2500)
        option(OCTOII_LONG_ABEL_TESTS "Run the full distributed 2LPT chemistry restart test" OFF)
        if(OCTOII_LONG_ABEL_TESTS)
          add_live_lpt_test(modern --chemistry modern)
          set_tests_properties(AmrDistributed.Live2LPT.modern PROPERTIES TIMEOUT 30000 LABELS long)
        endif()
      endif()
    endif()
    problem_test(AbelCosmology --run.problem=cosmology_3d --lpt.sigma8=0 --grid.cellsPerAxis=4
      --initial.particleCount=128 --lpt.closePack=true --abel.hydro=true --run.finalTime=1e-5)
    set_tests_properties(Problems.AbelCosmology PROPERTIES PASS_REGULAR_EXPRESSION "abel_redshift=49")
  endif()
  problem_test(AbelHeating --run.problem=sod --amr.layout=octree --grid.cellsPerAxis=4
    --abel.hydro=true --abel.spectrum=20:1e8 --run.finalTime=1e-5)
  problem_test(AbelCooling --run.problem=sod --amr.layout=octree --grid.cellsPerAxis=4
    --hydro.integrator=ader --abel.hydro=true "--abel.initial={{0.625,H},{0.125,H+},{0.25,He}}"
    --abel.model=abel97 --hydro.composition=He,He+,He++,H,H+,H-,H2,H2+ --run.finalTime=1e-5)
  set_tests_properties(Problems.AbelHeating PROPERTIES PASS_REGULAR_EXPRESSION "abel_heat=([1-9]|0[.]0*[1-9])")
  set_tests_properties(Problems.AbelCooling PROPERTIES PASS_REGULAR_EXPRESSION "abel_heat=-([1-9]|0[.]0*[1-9])")
  set_tests_properties(Problems.AbelHeating Problems.AbelCooling PROPERTIES
    FAIL_REGULAR_EXPRESSION "conservation failed|[Ee]xception|[Ee]rror:")
  problem_test(AbelBadModel --abel.hydro=true --abel.model=invalid)
  problem_test(AbelBadFields --abel.hydro=true --hydro.species=8)
  problem_test(AbelBadShield --abel.hydro=true --abel.model=abel97 --abel.shieldingLength=1)
  set_tests_properties(Problems.AbelBadModel Problems.AbelBadFields Problems.AbelBadShield
    PROPERTIES WILL_FAIL TRUE)
  problem_test(AbelBadMode --run.problem=sod --run.mode=srhd --abel.hydro=true)
  problem_test(AbelBadSpectrum --abel.hydro=true --abel.spectrum=20:-1)
  problem_test(AbelBadCharge --abel.hydro=true --abel.initial=H-)
  problem_test(AbelBadClock --abel.hydro=true --abel.timeUnit=0)
  set_tests_properties(Problems.AbelBadMode Problems.AbelBadSpectrum
    Problems.AbelBadCharge Problems.AbelBadClock PROPERTIES WILL_FAIL TRUE)
  if(OCTOII_NUCLEAR_NETWORK)
    problem_test(NuclearBurn --run.problem=nuclear_burn --burn.fuel=He-4)
    set_tests_properties(Problems.NuclearBurn PROPERTIES
      PASS_REGULAR_EXPRESSION "network=${OCTOII_NUCLEAR_NETWORK} ")
    problem_test(NuclearMixture --run.problem=nuclear-burn --burn.density=2e7
      --burn.temperature=1e9 "--burn.fuel={{0.98,He-4},{0.02,C-12}}" --run.finalTime=1e-8)
    set_tests_properties(Problems.NuclearMixture PROPERTIES
      PASS_REGULAR_EXPRESSION "network=${OCTOII_NUCLEAR_NETWORK} density=20000000 ")
    problem_test(NuclearElement --run.problem=nuclear_burn --burn.fuel=He)
    problem_test(NuclearWrongProblem --run.problem=sod --burn.fuel=He-4)
    set_tests_properties(Problems.NuclearElement Problems.NuclearWrongProblem PROPERTIES WILL_FAIL TRUE)
    if(OCTOII_HELMHOLTZ)
      add_executable(nuclear_hydro_tests tests/test_nuclear_hydro.cpp)
      target_link_libraries(nuclear_hydro_tests PRIVATE amr_hydro dark_matter gravity GTest::gtest_main
        ${OCTOII_STACKTRACE_LIBRARY})
      add_test(NAME ReactingHydro.Split COMMAND nuclear_hydro_tests)
      set_tests_properties(ReactingHydro.Split PROPERTIES ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
      if(OCTOII_NUCLEAR_NETWORK STREQUAL "aprox13")
        add_executable(amr_detonation tests/detonation/amr.cpp)
        target_link_libraries(amr_detonation PRIVATE amr_hydro dark_matter white_dwarf
          ${OCTOII_STACKTRACE_LIBRARY})
        add_test(NAME Detonation.AMR COMMAND amr_detonation)
        set_tests_properties(Detonation.AMR PROPERTIES ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
        if(TARGET dwd_merger)
          add_executable(dwd_hot tests/detonation/distributed.cpp)
          target_link_libraries(dwd_hot PRIVATE dwd_driver)
          add_test(NAME DWD.Hot COMMAND dwd_hot --hpx:threads=1 --hpx:bind=none)
          set_tests_properties(DWD.Hot PROPERTIES ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
          if(OCTOII_AMR_LAUNCHER AND Python3_Interpreter_FOUND)
            set(dwd_apex "")
            if(OCTOII_WITH_APEX)
              set(dwd_apex --apex)
            endif()
            add_test(NAME DWD.Distributed COMMAND ${Python3_EXECUTABLE} -B
              ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_dwd_distributed.py $<TARGET_FILE:dwd_hot>
              --launcher "${OCTOII_AMR_LAUNCHER}" ${dwd_apex})
            set_tests_properties(DWD.Distributed PROPERTIES TIMEOUT 240)
          endif()
        endif()
        if(TARGET dwd_merger AND Python3_Interpreter_FOUND)
          add_test(NAME DWD.Merger COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_dwd_merger.py $<TARGET_FILE:dwd_merger>)
          set_tests_properties(DWD.Merger PROPERTIES ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
        endif()
      endif()
      add_test(NAME Problems.NuclearHydro COMMAND ${CMAKE_COMMAND}
        -Ddriver=$<TARGET_FILE:octoII> -Dnetwork=${OCTOII_NUCLEAR_NETWORK}
        -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_nuclear_hydro.cmake)
      set_tests_properties(Problems.NuclearHydro PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
      add_test(NAME Problems.NuclearGravity COMMAND ${CMAKE_COMMAND}
        -Ddriver=$<TARGET_FILE:octoII> -Dnetwork=${OCTOII_NUCLEAR_NETWORK}
        -Dgravity=ON -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_nuclear_hydro.cmake)
      set_tests_properties(Problems.NuclearGravity PROPERTIES ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
      problem_test(NuclearWrongEos --run.problem=sod --burn.hydro=true --hydro.eos=ideal)
      problem_test(NuclearWrongOrder --run.problem=sod --burn.hydro=true --hydro.composition=He-4,C-12)
      problem_test(NuclearBadClock --run.problem=sod --burn.hydro=true --burn.timeUnit=0)
      set_tests_properties(Problems.NuclearWrongEos Problems.NuclearWrongOrder
        Problems.NuclearBadClock PROPERTIES WILL_FAIL TRUE)
    endif()
  endif()
  foreach(model schwarzschild kerr)
    problem_test(KerrSchild_${model} --run.problem=${model} --grid.cellsPerAxis=3
      --grid.order=3 --run.finalTime=0.04 --output.interval=1)
    set_tests_properties(Problems.KerrSchild_${model} PROPERTIES
      PASS_REGULAR_EXPRESSION "${model} steps=[1-9]")
  endforeach()
  problem_test(KerrSchild_InvalidOrder --run.problem=kerr --grid.order=1)
  set_tests_properties(Problems.KerrSchild_InvalidOrder PROPERTIES WILL_FAIL TRUE)
  problem_test(Puncture --run.problem=schwarzschild_puncture --run.finalTime=0.04 --output.interval=1)
  set_tests_properties(Problems.Puncture PROPERTIES
    # Including the buffer, 6^3 elements give 208 * 4^3 DG nodes and 8 * 7^3 FD nodes.
    PASS_REGULAR_EXPRESSION "schwarzschild_puncture steps=[1-9].*limited_elements=8 nodes=16056 ")
  problem_test(PunctureInvalidGrid --run.problem=schwarzschild_puncture --grid.cellsPerAxis=6)
  problem_test(PunctureInvalidOrder --run.problem=schwarzschild_puncture --grid.order=3)
  set_tests_properties(Problems.PunctureInvalidGrid Problems.PunctureInvalidOrder PROPERTIES WILL_FAIL TRUE)
  problem_test(GaugeWave --run.problem=gauge_wave --grid.cellsPerAxis=8 --run.finalTime=0.1)
  set_tests_properties(Problems.GaugeWave PROPERTIES PASS_REGULAR_EXPRESSION "fo_ccz4 steps=[1-9]")
  problem_test(GrhdFlrw --run.problem=grhd_flrw --hydro.gamma=2)
  problem_test(GrhdWave --run.problem=grhd_wave --grid.cellsPerAxis=8 --grid.order=1)
  set_tests_properties(Problems.GrhdFlrw Problems.GrhdWave PROPERTIES
    PASS_REGULAR_EXPRESSION "valencia steps=[1-9]")
  problem_test(GrmhdWave --run.problem=grmhd_wave --grid.cellsPerAxis=8)
  problem_test(GrmhdAlfven --run.problem=grmhd_alfven --grid.cellsPerAxis=8 --grid.order=1)
  set_tests_properties(Problems.GrmhdWave Problems.GrmhdAlfven PROPERTIES
    PASS_REGULAR_EXPRESSION "grmhd steps=[1-9]")
  problem_test(GrhdShock --run.problem=grhd_shock --grid.cellsPerAxis=24 --grid.order=3)
  problem_test(GrmhdShock --run.problem=grmhd_shock --grid.cellsPerAxis=24 --grid.order=4)
  set_tests_properties(Problems.GrhdShock Problems.GrmhdShock PROPERTIES
    PASS_REGULAR_EXPRESSION "limited_cells=[1-9]")
  problem_test(GrmhdAtmosphere --run.problem=grmhd_wave --grid.cellsPerAxis=8
    --hydro.atmosphereDensity=0.01 --hydro.atmospherePressure=0.001
    --hydro.maxMagnetization=1 --run.finalTime=0.001)
  set_tests_properties(Problems.GrmhdAtmosphere PROPERTIES
    PASS_REGULAR_EXPRESSION "atmosphere_resets=[1-9]")
  problem_test(GrhdIncompleteFloor --run.problem=grhd_wave --hydro.atmosphereDensity=1e-6)
  set_tests_properties(Problems.GrhdIncompleteFloor PROPERTIES WILL_FAIL TRUE)
  foreach(model grhd grmhd)
    problem_test(Tov_${model} --run.problem=${model}_tov --grid.cellsPerAxis=8
      --grid.order=2 --run.finalTime=0.125 --output.interval=1)
    set_tests_properties(Problems.Tov_${model} PROPERTIES
      PASS_REGULAR_EXPRESSION "${model}_tov steps=[1-9]")
    problem_test(Tov_BSk24_${model} --run.problem=${model}_tov --hydro.eos=bsk24
      --grid.cellsPerAxis=8 --grid.order=2 --run.finalTime=0.125)
    set_tests_properties(Problems.Tov_BSk24_${model} PROPERTIES
      PASS_REGULAR_EXPRESSION "${model}_tov steps=[1-9].*eos=bsk24 gamma_th=1.75")
  endforeach()
  foreach(eos ideal bsk24)
    problem_test(RotatingStar_${eos} --run.problem=grhd_rotating_star --hydro.eos=${eos}
      --hydro.starOmega=0.015 --grid.cellsPerAxis=8 --grid.order=2 --run.finalTime=0.01)
    set_tests_properties(Problems.RotatingStar_${eos} PROPERTIES
      PASS_REGULAR_EXPRESSION "grhd_rotating_star steps=[1-9].*omega=0.015 .*balance=rotating")
  endforeach()
  problem_test(RotatingStar_InvalidSpin --run.problem=grhd_rotating_star --hydro.starOmega=1)
  problem_test(RotatingStar_OptionScope --run.problem=grhd_tov --hydro.starOmega=0.01)
  set_tests_properties(Problems.RotatingStar_InvalidSpin Problems.RotatingStar_OptionScope
    PROPERTIES WILL_FAIL TRUE)
  problem_test(Tov_InvalidThermal --run.problem=grhd_tov --hydro.eos=bsk24 --hydro.gamma=2.1)
  problem_test(Tov_InvalidEos --run.problem=grhd_wave --hydro.eos=bsk24)
  set_tests_properties(Problems.Tov_InvalidThermal Problems.Tov_InvalidEos PROPERTIES WILL_FAIL TRUE)
  problem_test(Tov_InvalidGamma --run.problem=grhd_tov --hydro.gamma=1.4)
  problem_test(Tov_InvalidBox --run.problem=grmhd_tov --grid.boxLength=8)
  set_tests_properties(Problems.Tov_InvalidGamma Problems.Tov_InvalidBox PROPERTIES WILL_FAIL TRUE)
  add_executable(fo_ccz4_tests tests/test_fo_ccz4.cpp tests/test_fo_ccz4_wave.cpp
    tests/test_valencia.cpp tests/test_valencia_coupled.cpp
    tests/test_valencia_frame_path.cpp
    tests/test_valencia_shock.cpp tests/test_valencia_atmosphere.cpp
    tests/test_kerr_schild.cpp tests/test_kerr_schild_run.cpp
    tests/test_schwarzschild_puncture.cpp
    tests/test_fo_ccz4_box.cpp tests/test_bsk24.cpp tests/test_tov.cpp tests/test_tov_coupled.cpp
    tests/test_rotating_star.cpp tests/test_grmhd.cpp tests/test_grmhd_wave.cpp tests/test_grmhd_coupled.cpp)
  target_link_libraries(fo_ccz4_tests PRIVATE fo_ccz4 GTest::gtest_main)
  gtest_discover_tests(fo_ccz4_tests)

  add_executable(ffe_tests tests/test_ffe.cpp)
  target_link_libraries(ffe_tests PRIVATE dg_transforms GTest::gtest_main)
  gtest_discover_tests(ffe_tests)
  checked_output(FfePulsar.Wind 0 "michel_outer" ffe_pulsar monopole 33 12 3 4 0.4 1 1 1)
  add_test(NAME FfePulsar.InvalidSpin COMMAND ffe_pulsar dipole 33 12 3 4 1 1 1 1)
  set_tests_properties(FfePulsar.InvalidSpin PROPERTIES WILL_FAIL TRUE)

  add_executable(ffe_gr_tests tests/test_ffe_gr.cpp)
  target_link_libraries(ffe_gr_tests PRIVATE fo_ccz4 GTest::gtest_main)
  gtest_discover_tests(ffe_gr_tests)
  add_test(NAME FfeOblique.Star COMMAND ffe_oblique gr 45 13 8 10 36 4 0.01509 1)
  add_test(NAME FfeOblique.Orthogonal COMMAND ffe_oblique flat 90 11 8 8 3 0.2 0.2 1 --fields)
  add_test(NAME FfeOblique.InvalidTilt COMMAND ffe_oblique gr 181)
  set_tests_properties(FfeOblique.InvalidTilt PROPERTIES WILL_FAIL TRUE)

  # Uniform Cartesian cases and oblique periodic MHD waves. Advance all
  # three moment hierarchies through physical faces and material updates.
  foreach(case noh gresho kelvin_helmholtz rayleigh_taylor isentropic_vortex
      acoustic_right acoustic_left acoustic_standing advected_square advected_square_slow
      leblanc double_rarefaction shu_osher interacting_blasts implosion double_mach
      keplerian_disk brio_wu ryu_jones_2a orszag_tang mhd_rotor mhd_blast mhd_blast_axis
      current_sheet mhd_vortex fast_magnetosonic slow_magnetosonic field_loop)
    problem_test(Volume_${case} --run.problem=${case}_3d --grid.cellsPerAxis=8 --run.finalTime=.001)
  endforeach()
  foreach(case crossing_beams single_shadow double_shadow line_source point_source
      emitting_sphere su_olson advected_pulse pressure_tube radiative_acoustic dusty_shell
      ensman_heating ensman_cooling equilibrium_sphere subcritical_shock supercritical_shock
      radiating_blast marshak gaussian_pulse radiation_front radiation)
    set(end_time .03)
    if(case MATCHES "^(advected_pulse|pressure_tube)$")
      set(end_time 1e-8)
    elseif(case STREQUAL "dusty_shell")
      set(end_time .0005)
    elseif(case MATCHES ".*_shock$")
      set(end_time .05)
    elseif(case MATCHES "^(ensman_.*|radiating_blast)$")
      set(end_time 10)
    endif()
    foreach(rank 1 2 3)
      problem_test(Volume_${case}_m${rank} --run.problem=${case}_3d_m${rank}
        --grid.cellsPerAxis=4 --run.finalTime=${end_time})
      set_tests_properties(Problems.Volume_${case}_m${rank} PROPERTIES
        PASS_REGULAR_EXPRESSION "steps=[1-9][0-9]* energy_residual=")
    endforeach()
  endforeach()
  foreach(case crossing_beams emitting_sphere)
    foreach(rank 1 2 3)
      problem_test(VolumeP2_${case}_m${rank} EXPECT "space=P2 time_scheme=SSPRK3 modes=10"
    --run.problem=${case}_3d_m${rank}
        --grid.order=3 --grid.cellsPerAxis=4 --run.finalTime=.16)
    endforeach()
  endforeach()
  problem_test(VolumeRejectOddP2 --run.problem=crossing_beams_3d_m1 --grid.order=3 --grid.cellsPerAxis=5)
  problem_test(VolumeRejectOtherP2 --run.problem=point_source_3d_m2 --grid.order=3 --grid.cellsPerAxis=4)
  set_tests_properties(Problems.VolumeRejectOddP2 Problems.VolumeRejectOtherP2 PROPERTIES WILL_FAIL TRUE)
  problem_test(VolumeCanonicalSuffix EXPECT "problem=line_source_3d_m3"
    --run.problem=line_source_m3_3d --grid.cellsPerAxis=4
    --run.finalTime=.03)
  problem_test(VolumeDefaultMoment EXPECT "problem=point_source_3d_m1"
    --run.problem=point_source_3d --grid.cellsPerAxis=4
    --run.finalTime=.03)
  problem_test(VolumeRejectAMR REJECT "AMR and ADER require periodic" --run.problem=single_shadow_3d_m4 --amr.levels=1)
  problem_test(VolumeRejectGrid --run.problem=current_sheet_3d --grid.cellsPerAxis=7)
  problem_test(VolumeRejectNohTime --run.problem=noh_3d --run.finalTime=1.6)
  problem_test(Volume_noh_wall --run.problem=noh_wall_3d --grid.cellsPerAxis=8)
  problem_test(Literature_noh_wall --run.problem=noh_wall --grid.cellsPerAxis=40)
  set_tests_properties(Problems.Volume_noh_wall Problems.Literature_noh_wall PROPERTIES
    PASS_REGULAR_EXPRESSION "rho_l1=.* shock_exact=0[.]2000007.* e_wall=")
  problem_test(LiteratureRejectNohWallTime --run.problem=noh_wall --run.finalTime=3)
  set_tests_properties(Problems.VolumeRejectGrid
    Problems.VolumeRejectNohTime Problems.LiteratureRejectNohWallTime PROPERTIES WILL_FAIL TRUE)
  set_tests_properties(Problems.List PROPERTIES PASS_REGULAR_EXPRESSION "gaussian_pulse")
  problem_test(Help --help)
  set_tests_properties(Problems.Help PROPERTIES PASS_REGULAR_EXPRESSION "hydro[.]dualEnergy[.]pressureSwitch")
  problem_test(AbbreviatedKey --run.prob=sod --run.listProblems)
  problem_test(InvalidSwitch --hydro.dualEnergy.updateSwitch=-1 --run.listProblems)
  problem_test(InvalidCheckpoint --checkpoint.interval=-1 --run.listProblems)
  set_tests_properties(Problems.AbbreviatedKey Problems.InvalidSwitch Problems.InvalidCheckpoint
    PROPERTIES WILL_FAIL TRUE)
  problem_test(Unknown --run.problem=nonexistent)
  problem_test(InvalidTime --run.problem=sod --run.finalTime=-1)
  set_tests_properties(Problems.Unknown Problems.InvalidTime PROPERTIES WILL_FAIL TRUE)
  problem_test(InvalidEos --hydro.eos=unknown)
  set_tests_properties(Problems.InvalidEos PROPERTIES WILL_FAIL TRUE)
  if(OCTOII_HELMHOLTZ)
    add_test(NAME Problems.HelmholtzSaha COMMAND ${CMAKE_COMMAND}
      -Ddriver=$<TARGET_FILE:octoII> -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_saha.cmake)
    set_tests_properties(Problems.HelmholtzSaha PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
    problem_test(AmrHelmholtzSaha --run.problem=sod --grid.cellsPerAxis=16 --amr.levels=1
      --hydro.eos=helmholtz --hydro.sahaMixture=0.75:1:1,0.23:4:2,0.02:12:6
      --hydro.densityUnit=1e-4 --hydro.velocityUnit=1.25e6 --run.finalTime=1e-5)
    problem_test(AmrHelmholtzSaha3D --run.problem=blast-3d --grid.cellsPerAxis=8 --amr.levels=1
      --hydro.eos=helmholtz --hydro.sahaMixture=0.75:1:1,0.25:4:2 --run.finalTime=1e-7)
    problem_test(AmrHelmholtzComposition --run.problem=sod --grid.cellsPerAxis=16 --amr.levels=1
      --hydro.integrator=rk --hydro.eos=helmholtz --hydro.composition=H2,He-4
      --amr.subcycle=true --run.finalTime=1e-4)
    problem_test(HelmholtzNeutrons --hydro.eos=helmholtz --hydro.composition=neutron,H)
    set_tests_properties(Problems.HelmholtzNeutrons PROPERTIES WILL_FAIL TRUE)
    problem_test(HelmholtzSedov --run.problem=sedov --hydro.eos=helmholtz --run.finalTime=1e-6)
    problem_test(HelmholtzShear --run.problem=kelvin_helmholtz --hydro.eos=helmholtz --run.finalTime=1e-4)
    problem_test(HelmholtzGresho --run.problem=gresho --hydro.eos=helmholtz --run.finalTime=1e-4)
    problem_test(HelmholtzSrhd --hydro.eos=helmholtz --run.mode=srhd)
    problem_test(HelmholtzGravity --hydro.eos=helmholtz --run.problem=gravity)
    problem_test(HelmholtzInvalidCharge --hydro.eos=helmholtz --hydro.zbar=15)
    problem_test(HelmholtzInvalidUnits --hydro.eos=helmholtz --hydro.velocityUnit=0)
    set_tests_properties(Problems.HelmholtzSrhd Problems.HelmholtzGravity
      Problems.HelmholtzInvalidCharge Problems.HelmholtzInvalidUnits PROPERTIES WILL_FAIL TRUE)
    add_test(NAME Problems.HelmholtzRestart COMMAND ${CMAKE_COMMAND}
      -Ddriver=$<TARGET_FILE:octoII> -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_helmholtz.cmake)
    set_tests_properties(Problems.HelmholtzRestart PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  else()
    problem_test(HelmholtzDisabled --hydro.eos=helmholtz --run.finalTime=1e-4)
    set_tests_properties(Problems.HelmholtzDisabled PROPERTIES WILL_FAIL TRUE)
  endif()
  problem_test(SodGamma --run.problem=sod --hydro.gamma=1.6666666666666667 --run.finalTime=1e-6)
  problem_test(SodRejectGamma REJECT "hydro[.]gamma" --run.problem=sod --hydro.gamma=1.4)
  problem_test(ImplosionRejectGamma REJECT "hydro[.]gamma" --run.problem=implosion --hydro.gamma=1.5)
  problem_test(CoupledRejectGamma REJECT "hydro[.]gamma" --run.problem=radiation_hydro_3d --hydro.gamma=1.4)
  problem_test(AdvectedGamma --run.problem=advected_square --hydro.gamma=1.4 --run.finalTime=1e-6)
  problem_test(SodAderRejectGamma REJECT "hydro[.]gamma" --hydro.integrator=ader --hydro.gamma=1.4)
  problem_test(ShuOsherRejectInterval REJECT "checkpoint[.]interval" --run.problem=shu_osher --checkpoint.interval=5)
  problem_test(ShuOsherNoCheckpoint --run.problem=shu_osher --checkpoint.interval=0 --run.finalTime=1e-6)
  problem_test(AmrCpuAutomatic --run.problem=gaussian_pulse_m2 --amr.levels=1 --amr.subcycle=false
    --amr.regridInterval=0 --run.finalTime=1e-6)
  set_property(TEST Problems.AmrCpuAutomatic APPEND PROPERTY ENVIRONMENT "OCTOII_CUDA=auto")
  problem_test(Default EXPECT "problem=sod"
    --run.finalTime=0.001)
  if(Python3_Interpreter_FOUND)
    set(lightcone_check ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_lightcone.py
      $<TARGET_FILE:octoII>)
    if(OCTOII_HAVE_2LPT)
      list(APPEND lightcone_check --lpt)
    endif()
    add_test(NAME Problems.Lightcone COMMAND ${lightcone_check})
    set_tests_properties(Problems.Lightcone PROPERTIES ENVIRONMENT "APEX_DISABLE=1" TIMEOUT 300)
    if(OCTOII_AMR_LAUNCHER)
      add_test(NAME AmrDistributed.Lightcone COMMAND ${lightcone_check} --launcher "${OCTOII_AMR_LAUNCHER}")
      set_tests_properties(AmrDistributed.Lightcone PROPERTIES PROCESSORS 2 TIMEOUT 480
        ENVIRONMENT "APEX_DISABLE=1")
    endif()
  endif()
  add_test(NAME Problems.StarFormationRestart COMMAND ${CMAKE_COMMAND}
    -Ddriver=$<TARGET_FILE:octoII> -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_star_formation.cmake)
  set_tests_properties(Problems.StarFormationRestart PROPERTIES ENVIRONMENT "APEX_DISABLE=1" TIMEOUT 120)
  problem_test(DarkMatter --run.problem=dark_matter --grid.cellsPerAxis=8
    --initial.totalMass=0.03 --initial.particleCount=177 --run.finalTime=0.01)
  set_tests_properties(Problems.DarkMatter PROPERTIES PASS_REGULAR_EXPRESSION "particles=177 mass=0[.]03")
  problem_test(DarkMatterWave --run.problem=dark-matter --run.mode=wave --grid.cellsPerAxis=8
    --grid.order=4 --grid.scale.rate=1 --run.finalTime=0.005)
  set_tests_properties(Problems.DarkMatterWave PROPERTIES PASS_REGULAR_EXPRESSION "scale_factor=1[.]005 particles=32768")
  problem_test(DarkMatterEmpty --run.problem=dark_matter --initial.particleCount=0)
  problem_test(DarkMatterBadWave --run.problem=dark_matter --run.mode=wave --initial.particleCount=7)
  problem_test(DarkMatterDistributedNeedsPeers --run.problem=dark_matter --amr.distributed=true)
  if(OCTOII_AMR_LAUNCHER)
    add_test(NAME AmrDistributed.StarFormation COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_distributed_stars.py $<TARGET_FILE:octoII>
      --compare $<TARGET_FILE:compare_patch_fields> --launcher "${OCTOII_AMR_LAUNCHER}")
    set_tests_properties(AmrDistributed.StarFormation PROPERTIES PROCESSORS 2 TIMEOUT 360
      ENVIRONMENT "APEX_DISABLE=1")
    set(dm_check_args --launcher "${OCTOII_AMR_LAUNCHER}")
    if(OCTOII_DISTRIBUTED_2LPT)
      list(APPEND dm_check_args --lpt)
      add_test(NAME AmrDistributed.Cosmology3D COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/check_amr_lpt.py $<TARGET_FILE:octoII>
        --launcher "${OCTOII_AMR_LAUNCHER}" --compare $<TARGET_FILE:compare_patch_fields>)
      set_tests_properties(AmrDistributed.Cosmology3D PROPERTIES PROCESSORS 2 TIMEOUT 480
        ENVIRONMENT "APEX_DISABLE=1")
    endif()
    add_test(NAME AmrDistributed.DarkMatter COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/check_dark_matter_distributed.py
      $<TARGET_FILE:octoII> ${dm_check_args})
    if(OCTOII_DISTRIBUTED_GRAVITY)
      add_test(NAME AmrDistributed.P3M COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/check_dark_matter_distributed.py
        $<TARGET_FILE:octoII> --launcher "${OCTOII_AMR_LAUNCHER}" --p3m)
      add_test(NAME AmrDistributed.P3MMixed COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/check_mixed_p3m.py
        $<TARGET_FILE:octoII> --compare $<TARGET_FILE:compare_patch_fields> ${dm_check_args})
      set_tests_properties(AmrDistributed.P3M AmrDistributed.P3MMixed PROPERTIES PROCESSORS 2 TIMEOUT 480
        ENVIRONMENT "APEX_DISABLE=1")
      add_test(NAME AmrDistributed.TreePM COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/check_dark_matter_distributed.py
        $<TARGET_FILE:octoII> --launcher "${OCTOII_AMR_LAUNCHER}" --treepm)
      add_test(NAME AmrDistributed.TreePMMixed COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/check_mixed_p3m.py
        $<TARGET_FILE:octoII> --compare $<TARGET_FILE:compare_patch_fields> ${dm_check_args} --treepm)
      set_tests_properties(AmrDistributed.TreePM AmrDistributed.TreePMMixed PROPERTIES PROCESSORS 2 TIMEOUT 480
        ENVIRONMENT "APEX_DISABLE=1")
    endif()
    set_tests_properties(AmrDistributed.DarkMatter PROPERTIES PROCESSORS 2 TIMEOUT 480
      ENVIRONMENT "APEX_DISABLE=1")
  endif()
  problem_test(DarkMatterBadMass --run.problem=dark_matter --initial.totalMass=-1)
  set_tests_properties(Problems.DarkMatterEmpty Problems.DarkMatterBadWave
    Problems.DarkMatterDistributedNeedsPeers Problems.DarkMatterBadMass PROPERTIES WILL_FAIL TRUE)
  add_test(NAME Problems.DarkMatterRestart COMMAND ${CMAKE_COMMAND}
    -Ddriver=$<TARGET_FILE:octoII> -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_dark_matter.cmake)
  set_tests_properties(Problems.DarkMatterRestart PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  if(OCTOII_HAVE_2LPT)
    add_test(NAME Problems.DarkMatter2Lpt COMMAND ${CMAKE_COMMAND}
      -Ddriver=$<TARGET_FILE:octoII> -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_lpt.cmake)
    set_tests_properties(Problems.DarkMatter2Lpt PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
    problem_test(Cosmology3D --run.problem=cosmology_3d --lpt.sigma8=0
      --initial.particleCount=128 --lpt.closePack=true --grid.cellsPerAxis=4 --run.finalTime=1e-5)
    set_tests_properties(Problems.Cosmology3D PROPERTIES PASS_REGULAR_EXPRESSION "particles=128 particle_mass=")
    problem_test(Cosmology3DBadMass --run.problem=cosmology_3d --initial.totalMass=1)
    problem_test(Cosmology3DNoColdMatter --run.problem=cosmology_3d --lpt.omegaC=0)
    set_tests_properties(Problems.Cosmology3DBadMass Problems.Cosmology3DNoColdMatter
      PROPERTIES WILL_FAIL TRUE)
    problem_test(DarkMatter2LptBadCount --run.problem=dark_matter --run.mode=2lpt --initial.particleCount=65)
    problem_test(DarkMatter2LptBadMass --run.problem=dark_matter --run.mode=2lpt --initial.totalMass=1)
    set_tests_properties(Problems.DarkMatter2LptBadCount Problems.DarkMatter2LptBadMass PROPERTIES WILL_FAIL TRUE)
  endif()
  problem_test(DarkMatterGas --run.problem=jeans_stable --amr.levels=1 --amr.layout=octree
    --amr.threshold=5e-7 --grid.cellsPerAxis=8 --gravity.darkMatter=true --initial.particleCount=37
    --initial.totalMass=0.03 --run.finalTime=0.0001)
  set_tests_properties(Problems.DarkMatterGas PROPERTIES PASS_REGULAR_EXPRESSION
    "particles=37 particle_mass=0[.]03")
  problem_test(DarkMatterPlanar --run.problem=sod --gravity.darkMatter=true)
  problem_test(DarkMatterGasExpanding --run.problem=sod_3d --gravity.darkMatter=true --grid.scale.rate=1)
  problem_test(DarkMatterGasEmpty --run.problem=sedov_3d --grid.cellsPerAxis=8
    --gravity.darkMatter=true --initial.particleCount=0)
  set_tests_properties(Problems.DarkMatterPlanar Problems.DarkMatterGasExpanding
    Problems.DarkMatterGasEmpty PROPERTIES WILL_FAIL TRUE)
  problem_test(ScfSingle --run.problem=scf --scf.primary.coreIndex=3 --scf.axisRatio=0.85)
  problem_test(ScfContact --run.problem=scf --run.mode=binary --scf.contact=0.25)
  problem_test(ScfBadContact --run.problem=scf --scf.contact=0.25)
  set_tests_properties(Problems.ScfBadContact PROPERTIES WILL_FAIL TRUE)
  problem_test(Gravity --run.problem=gravity --grid.cellsPerAxis=16 --gravity.multipoleDegree=6
    --initial.totalMass=0.01 --grid.boxLength=2)
  problem_test(GravityPeriodic --run.problem=gravity --run.mode=periodic --grid.order=4
    --grid.cellsPerAxis=16)
  foreach(dim 2 3)
    foreach(boundary multipole james periodic)
      problem_test(GravityFmm${dim}_${boundary} --run.problem=gravity --run.mode=${boundary}
        --gravity.solver=fmm --gravity.dimensions=${dim} --grid.cellsPerAxis=16 --grid.order=4)
      set_tests_properties(Problems.GravityFmm${dim}_${boundary} PROPERTIES
        PASS_REGULAR_EXPRESSION "solver=fmm dimensions=${dim} phi_relative_l2=[0-9]")
      if(TARGET ${OCTOII_LOCAL_FFTW})
        problem_test(GravityFft${dim}_${boundary} --run.problem=gravity --run.mode=${boundary}
          --gravity.solver=fft --gravity.dimensions=${dim} --grid.cellsPerAxis=16 --grid.order=6)
        set_tests_properties(Problems.GravityFft${dim}_${boundary} PROPERTIES
          PASS_REGULAR_EXPRESSION "solver=fft dimensions=${dim} phi_relative_l2=[0-9]")
      endif()
    endforeach()
  endforeach()
  problem_test(GravityFmmBadDimensions --run.problem=gravity --gravity.dimensions=2)
  problem_test(GravityBadSolver --run.problem=gravity --gravity.solver=unknown)
  if(TARGET ${OCTOII_LOCAL_FFTW})
    problem_test(P3MDarkMatter --run.problem=dark_matter --grid.cellsPerAxis=16
      --initial.particleCount=37 --gravity.solver=p3m --run.finalTime=.0001)
    problem_test(P3MAmr --run.problem=sedov_3d --grid.cellsPerAxis=8
      --gravity.selfGravity=true --gravity.solver=p3m --run.finalTime=.0001)
    problem_test(P3MJeans EXPECT "solver=p3m" --run.problem=jeans_stable --gravity.solver=p3m
      --grid.cellsPerAxis=8 --run.finalTime=.0001)
    set_tests_properties(Problems.P3MDarkMatter Problems.P3MAmr
      PROPERTIES PASS_REGULAR_EXPRESSION "solver=p3m")
    problem_test(P3MMixed --run.problem=sedov_3d --grid.cellsPerAxis=8
      --gravity.darkMatter=true --initial.particleCount=37 --gravity.solver=p3m --run.finalTime=.0001)
    set_tests_properties(Problems.P3MMixed PROPERTIES PASS_REGULAR_EXPRESSION "solver=p3m")
    if(OCTOII_HAVE_2LPT)
      problem_test(P3MCosmology --run.problem=cosmology_3d --lpt.sigma8=0 --gravity.solver=p3m
        --initial.particleCount=128 --lpt.closePack=true --grid.cellsPerAxis=4 --run.finalTime=1e-5)
      set_tests_properties(Problems.P3MCosmology PROPERTIES PASS_REGULAR_EXPRESSION "solver=p3m")
    endif()
    problem_test(TreePMDarkMatter --run.problem=dark_matter --grid.cellsPerAxis=16
      --initial.particleCount=37 --gravity.solver=treepm --run.finalTime=.0001)
    problem_test(TreePMMixed --run.problem=sedov_3d --grid.cellsPerAxis=8
      --gravity.darkMatter=true --initial.particleCount=37 --gravity.solver=treepm --run.finalTime=.0001)
    set_tests_properties(Problems.TreePMDarkMatter Problems.TreePMMixed
      PROPERTIES PASS_REGULAR_EXPRESSION "solver=treepm")
    problem_test(TreePMNoParticles --run.problem=gravity --gravity.solver=treepm)
    set_tests_properties(Problems.TreePMNoParticles PROPERTIES WILL_FAIL TRUE)
    problem_test(P3MPlanar --run.problem=gravity --gravity.solver=p3m --gravity.dimensions=2)
    set_tests_properties(Problems.P3MPlanar PROPERTIES WILL_FAIL TRUE)
    foreach(boundary IN ITEMS periodic multipole james)
      problem_test(GravityP3m_${boundary} --run.problem=gravity --run.mode=${boundary}
        --gravity.solver=p3m --grid.cellsPerAxis=16 --grid.order=4)
      set_tests_properties(Problems.GravityP3m_${boundary} PROPERTIES
        PASS_REGULAR_EXPRESSION "solver=p3m dimensions=3 phi_relative_l2=[0-9]")
    endforeach()
  endif()
  set_tests_properties(Problems.GravityFmmBadDimensions Problems.GravityBadSolver PROPERTIES WILL_FAIL TRUE)
  problem_test(GravityFmmDarkMatter --run.problem=dark_matter --grid.cellsPerAxis=8
    --initial.particleCount=37 --gravity.solver=fmm --run.finalTime=.0001)
  problem_test(GravityFmmAmr --run.problem=sedov_3d --grid.cellsPerAxis=8
    --gravity.selfGravity=true --gravity.solver=fmm --run.finalTime=.0001)
  problem_test(GravityFmmJeans EXPECT "solver=fmm" --run.problem=jeans_stable --gravity.solver=fmm
    --grid.cellsPerAxis=8 --run.finalTime=.0001)
  set_tests_properties(Problems.GravityFmmAmr Problems.GravityFmmDarkMatter
    PROPERTIES PASS_REGULAR_EXPRESSION "solver=fmm")
  foreach(mass 1e-170 1e170)
    problem_test(GravityPeriodicMass${mass} --run.problem=gravity --run.mode=periodic
      --grid.cellsPerAxis=8 --initial.totalMass=${mass})
    set_tests_properties(Problems.GravityPeriodicMass${mass} PROPERTIES
      PASS_REGULAR_EXPRESSION "phi_relative_l2=0[.]0530[0-9]+ g_relative_l2=0[.]0519")
  endforeach()
  if(OCTOII_JAMES)
    problem_test(GravityJames --run.problem=gravity --run.mode=james --grid.order=4
      --grid.cellsPerAxis=16)
    set_tests_properties(Problems.GravityJames PROPERTIES PASS_REGULAR_EXPRESSION "screening_cycles=[1-9]")
  endif()
  problem_test(Sedov --run.problem=sedov)
  problem_test(Blast --run.problem=blast --run.finalTime=0.001)
  problem_test(Noh --run.problem=noh --run.mode=newtonian --run.finalTime=0.02)
  problem_test(RayleighTaylor --run.problem=rayleigh-taylor --run.finalTime=0.01)
  problem_test(NohLate --run.problem=noh --run.finalTime=1.51)
  problem_test(SpeciesNoh --run.problem=noh --hydro.species=3 --run.finalTime=.003)
  problem_test(SpeciesWall --run.problem=rayleigh_taylor --hydro.species=4 --run.finalTime=.002)
  problem_test(SpeciesAder --run.problem=sod --hydro.integrator=ader --hydro.species=9
    --run.finalTime=.004)
  problem_test(SpeciesSrhd --run.mode=srhd --hydro.species=5 --run.finalTime=.003)
  problem_test(SpeciesGravity --run.problem=sod_3d --grid.cellsPerAxis=8 --hydro.species=2
    --gravity.selfGravity=true --run.finalTime=.0001)
  problem_test(SpeciesOctree --run.problem=sedov_3d --grid.cellsPerAxis=8 --hydro.species=7
    --amr.levels=1 --amr.layout=octree --amr.subcycle=true --hydro.integrator=ader
    --grid.scale.initial=0.5 --grid.scale.rate=1 --run.finalTime=.00001)
  problem_test(ChemicalMixtures --run.problem=sod "--hydro.composition={{0.75,H},{0.25,He}},H2"
    --run.finalTime=.002)
  problem_test(ChemicalCount --hydro.species=1 --hydro.composition=H,He)
  problem_test(ChemicalFraction --hydro.composition={{0.5,C},{0.7,O}})
  set_tests_properties(Problems.ChemicalCount Problems.ChemicalFraction PROPERTIES WILL_FAIL TRUE)
  problem_test(SpeciesNegative --hydro.species=-1)
  problem_test(SpeciesUnsupported --run.problem=gravity --hydro.species=3)
  set_tests_properties(Problems.SpeciesNegative Problems.SpeciesUnsupported PROPERTIES WILL_FAIL TRUE)
  problem_test(MhdBrioWu EXPECT "mode=mhd hydro[.]gamma=2 solver=hlld "
    --run.problem=brio-wu)
  problem_test(MhdHll EXPECT "solver=hll "
    --run.problem=brio-wu --hydro.mhdSolver=hll)
  problem_test(MhdHlld EXPECT "solver=hlld cleaning=ct"
    --run.problem=alfven_wave --hydro.mhdSolver=hlld --run.finalTime=0.005)
  problem_test(MhdGlm EXPECT "solver=hlld cleaning=glm"
    --run.problem=alfven_wave --hydro.mhdCleaning=glm --run.finalTime=0.005)
  problem_test(MhdInvalidSolver --run.problem=brio_wu --hydro.mhdSolver=hllc)
  problem_test(MhdSolverWithoutMhd --hydro.mhdSolver=hll)
  problem_test(MhdInvalidCleaning --run.problem=alfven_wave --hydro.mhdCleaning=unknown)
  problem_test(MhdCleaningWithoutMhd --hydro.mhdCleaning=ct)
  set_tests_properties(Problems.MhdInvalidSolver Problems.MhdSolverWithoutMhd
    Problems.MhdInvalidCleaning Problems.MhdCleaningWithoutMhd
    PROPERTIES WILL_FAIL TRUE)
  problem_test(MhdAlfven --run.problem=alfven_wave)
  problem_test(MhdVortex --run.problem=orszag_tang --run.finalTime=0.005)
  problem_test(MhdInvalidGamma --run.problem=brio_wu --hydro.gamma=1)
  problem_test(MhdInvalidMode --run.problem=alfven_wave --run.mode=srhd)
  set_tests_properties(Problems.MhdInvalidGamma Problems.MhdInvalidMode PROPERTIES WILL_FAIL TRUE)
  add_test(NAME Problems.MhdRestart COMMAND ${CMAKE_COMMAND}
    -Ddriver=$<TARGET_FILE:octoII> -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_mhd.cmake)
  add_test(NAME Problems.AmrMhdRestart COMMAND ${CMAKE_COMMAND}
    -Ddriver=$<TARGET_FILE:octoII> -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_mhd.cmake)
  set_tests_properties(Problems.MhdRestart Problems.AmrMhdRestart PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  problem_test(SrhdNoh --run.problem=noh --run.mode=srhd)
  problem_test(SrhdRayleighTaylor --run.problem=rayleigh_taylor --run.mode=srhd)
  set_tests_properties(Problems.NohLate Problems.SrhdNoh Problems.SrhdRayleighTaylor
    PROPERTIES WILL_FAIL TRUE)
  problem_test(KelvinHelmholtz --run.problem=kelvin-helmholtz --run.finalTime=0.005)
  problem_test(Gresho --run.problem=gresho --run.finalTime=0.005)
  problem_test(SrhdSod EXPECT "hydro[.]srhdSolver=hllc"
    --run.mode=srhd --run.finalTime=0.005)
  problem_test(SrhdHll EXPECT "hydro[.]srhdSolver=hll[\r\n]"
    --run.mode=srhd --hydro.srhdSolver=hll --run.finalTime=0.005)
  problem_test(SrhdHllc EXPECT "hydro[.]srhdSolver=hllc"
    --run.mode=srhd --hydro.srhdSolver=hllc --run.finalTime=0.005)
  problem_test(SrhdInvalidSolver --run.mode=srhd --hydro.srhdSolver=unknown)
  problem_test(SrhdSolverWithoutSrhd --hydro.srhdSolver=hllc)
  set_tests_properties(Problems.SrhdInvalidSolver Problems.SrhdSolverWithoutSrhd
    PROPERTIES WILL_FAIL TRUE)
  problem_test(SrhdBlast --run.problem=blast --run.mode=srhd
    --hydro.gamma=1.3333333333333333 --run.finalTime=0.01)
  problem_test(SrhdShear --run.problem=kelvin-helmholtz --run.mode=srhd --run.finalTime=0.005)
  problem_test(SrhdGresho --run.problem=gresho --run.mode=srhd --run.finalTime=0.005)
  problem_test(SrhdInvalidGamma --run.mode=srhd --hydro.gamma=2.1)
  problem_test(SrhdInvalidProblem --run.mode=srhd --run.problem=radiation-front)
  problem_test(InvalidHydroMode --run.problem=sod --run.mode=unknown)
  set_tests_properties(Problems.SrhdInvalidGamma Problems.SrhdInvalidProblem
    Problems.InvalidHydroMode PROPERTIES WILL_FAIL TRUE)
  add_test(NAME Problems.SrhdRestart COMMAND ${CMAKE_COMMAND}
    -Ddriver=$<TARGET_FILE:octoII> -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_srhd.cmake)
  set_tests_properties(Problems.SrhdRestart PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  problem_test(SrhdPatches --run.mode=srhd --amr.levels=1 --grid.cellsPerAxis=32 --run.finalTime=0.005)
  set_tests_properties(Problems.SrhdPatches PROPERTIES PASS_REGULAR_EXPRESSION "finest_level=1")
  problem_test(SrhdSubcycle --run.mode=srhd --hydro.srhdSolver=hll --amr.levels=2
    --amr.subcycle=true --grid.cellsPerAxis=16 --run.finalTime=0.003)
  set_tests_properties(Problems.SrhdSubcycle PROPERTIES PASS_REGULAR_EXPRESSION "finest_level=2.*stepping=subcycle")
  problem_test(SrhdPatchesAder --run.mode=srhd --amr.levels=1 --hydro.integrator=ader)
  problem_test(SrhdPatchesBlast --run.mode=srhd --amr.levels=1 --run.problem=sedov --grid.cellsPerAxis=16 --run.finalTime=0.0001)
  set_tests_properties(Problems.SrhdPatchesAder PROPERTIES WILL_FAIL TRUE)
  if(Python3_Interpreter_FOUND)
    add_test(NAME Problems.EnsmanPaper COMMAND ${Python3_EXECUTABLE} -B
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_ensman_paper.py $<TARGET_FILE:octoII>)
  endif()
  add_test(NAME Problems.RadiationCampaign COMMAND ${CMAKE_COMMAND}
    -Ddriver=$<TARGET_FILE:octoII> -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_radiation_campaign.cmake)
  set_tests_properties(Problems.RadiationCampaign PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  foreach(method m1 m2 m3)
    problem_test(gaussian_diffusion_${method} --run.problem=gaussian_diffusion_${method}
      --grid.cellsPerAxis=8 --radiation.clightRsla=2)
    # Reach the radiation-dominated phase where the material heat is small.
    problem_test(radiating_blast_${method} --run.problem=radiating_blast_${method}
      --grid.cellsPerAxis=16)
    problem_test(marshak_${method} --run.problem=marshak_${method})
    set_tests_properties(Problems.marshak_${method} PROPERTIES PASS_REGULAR_EXPRESSION
      "material_left=3[.][0-9]+ material_right=1e-12")
  endforeach()
  # Exercise every additional setup, including boundary and source updates.
  foreach(case isentropic_vortex acoustic_right acoustic_left acoustic_standing
      advected_square advected_square_slow leblanc double_rarefaction shu_osher
      interacting_blasts implosion double_mach keplerian_disk)
    problem_test(Literature_${case} --run.problem=${case} --grid.cellsPerAxis=32 --run.finalTime=.002)
  endforeach()
  # At t=.002 no face of the 32-cell grid lies in the contact search interval.
  set_tests_properties(Problems.Literature_leblanc PROPERTIES FAIL_REGULAR_EXPRESSION " contact_x=")
  if(Python3_Interpreter_FOUND)
    add_test(NAME Problems.Literature_LeBlancResolved COMMAND ${Python3_EXECUTABLE} -B
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_leblanc_contact.py $<TARGET_FILE:octoII>)
    set_tests_properties(Problems.Literature_LeBlancResolved PROPERTIES
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0" TIMEOUT 180)
  endif()
  problem_test(Literature_TinyPrism --run.problem=gravity_prism --run.mode=multipole
    --grid.cellsPerAxis=8 --grid.boxLength=1e-90)
  set_tests_properties(Problems.Literature_TinyPrism PROPERTIES
    PASS_REGULAR_EXPRESSION " phi_relative_l2=.* g_relative_l2=")
  foreach(case mhd_vortex fast_magnetosonic slow_magnetosonic mhd_rotor field_loop
      mhd_blast mhd_blast_axis current_sheet)
    problem_test(Literature_${case} --run.problem=${case} --grid.cellsPerAxis=16 --run.finalTime=.005)
  endforeach()
  problem_test(Literature_RyuJones --run.problem=ryu_jones_2a --run.finalTime=.01)
  foreach(case binary_potential maclaurin_spheroid gravity_prism)
    problem_test(Literature_${case} --run.problem=${case} --grid.cellsPerAxis=16)
  endforeach()
  foreach(case jeans_stable jeans_unstable gravitating_slab)
    problem_test(Literature_${case} --run.problem=${case} --grid.cellsPerAxis=8 --run.finalTime=.05)
  endforeach()
  if(OCTOII_JAMES)
    foreach(case evrard cloud_freefall synchronized_binary)
      problem_test(Literature_${case} --run.problem=${case} --run.finalTime=.001)
    endforeach()
  endif()
  foreach(order m1 m2 m3)
    foreach(case emitting_sphere su_olson crossing_beams single_shadow double_shadow
        line_source radiative_acoustic)
      problem_test(Literature_${case}_${order} --run.problem=${case}_${order}
        --grid.cellsPerAxis=12 --run.finalTime=.45)
    endforeach()
    foreach(case advected_pulse pressure_tube)
      problem_test(Literature_${case}_${order} --run.problem=${case}_${order}
        --grid.cellsPerAxis=32 --run.finalTime=1e-8)
    endforeach()
    problem_test(Literature_dusty_shell_${order} --run.problem=dusty_shell_${order}
      --grid.cellsPerAxis=32 --run.finalTime=.0005)
    set_tests_properties(Problems.Literature_su_olson_${order} PROPERTIES
      PASS_REGULAR_EXPRESSION "energy_residual=.*integral_material=")
  endforeach()
  foreach(case crossing_beams single_shadow double_shadow line_source)
    problem_test(Literature_${case}_m4 --run.problem=${case}_m4 --grid.cellsPerAxis=12 --run.finalTime=.45)
  endforeach()
  problem_test(Literature_ShellAtmosphere --run.problem=dusty_shell_m1 --grid.cellsPerAxis=16)
  problem_test(Literature_SphereAlias --run.problem=emitting_sphere --run.mode=opaque
    --grid.cellsPerAxis=16 --run.finalTime=.1)
  set_tests_properties(Problems.Literature_SphereAlias PROPERTIES
    PASS_REGULAR_EXPRESSION "surface_closure=0.46.*surface_exact=0.33")
  problem_test(Literature_ShiftedSphere --run.problem=emitting_sphere_m3 --grid.cellsPerAxis=11)
  problem_test(Literature_StaticEnd --run.problem=gravity_prism --run.finalTime=1)
  problem_test(Literature_RyuAmrLayout REJECT "ryu_jones_2a AMR requires amr[.]layout=octree"
    --run.problem=ryu_jones_2a --amr.levels=1)
  problem_test(Literature_InvalidVariant --run.problem=single_shadow --run.mode=opaque)
  set_tests_properties(Problems.Literature_ShiftedSphere Problems.Literature_StaticEnd
    Problems.Literature_InvalidVariant PROPERTIES WILL_FAIL TRUE)
  problem_test(HeatingAlias EXPECT "problem=ensman_heating_m1"
    --run.problem=ensman-heating --run.finalTime=6000)
  problem_test(InvalidCampaign --run.problem=subcritical_shock_m2 --grid.order=2)
  set_tests_properties(Problems.InvalidCampaign PROPERTIES WILL_FAIL TRUE)
  problem_test(GrRad --run.problem=grrad --grid.cellsPerAxis=8)
  set_tests_properties(Problems.GrRad PROPERTIES PASS_REGULAR_EXPRESSION "grrad mode=m1 steps=[1-9]")
  problem_test(GrRadGroups --run.problem=grrad --run.mode=groups_m3 --grid.cellsPerAxis=8)
  problem_test(GrRadInvalidSpeed --run.problem=grrad --radiation.clightRsla=2)
  set_tests_properties(Problems.GrRadInvalidSpeed PROPERTIES WILL_FAIL TRUE)

  include(cmake/fld_owners.cmake)
  problem_test(FldGray --run.problem=radiation_fld --grid.cellsPerAxis=8)
  problem_test(FldMultigroup --run.problem=fld --grid.cellsPerAxis=8
    --radiation.groupEdges=2,5 --radiation.absorption=1,10,40
    --radiation.scattering=30,3,0 --radiation.clightRsla=3)
  set_tests_properties(Problems.FldGray PROPERTIES PASS_REGULAR_EXPRESSION
    "radiation_groups=1 .*mg_cycles=[1-9].*energy_error=")
  set_tests_properties(Problems.FldMultigroup PROPERTIES PASS_REGULAR_EXPRESSION
    "radiation_groups=3 .*mg_cycles=[1-9].*energy_error=")
  problem_test(FldAmr --run.problem=fld --grid.cellsPerAxis=8 --amr.layout=octree
    --amr.blockSize=2 --amr.levels=1 --amr.threshold=.15)
  set_tests_properties(Problems.FldAmr PROPERTIES PASS_REGULAR_EXPRESSION
    "finest_level=1 .*stepping=synchronized")
  problem_test(FldAmrGroups --run.problem=radiation_fld --grid.cellsPerAxis=8
    --amr.levels=1 --radiation.groupEdges=2,5 --radiation.absorption=1,10,40)
  set_tests_properties(Problems.FldAmrGroups PROPERTIES PASS_REGULAR_EXPRESSION
    "radiation_groups=3 .*mg_cycles=[1-9].*energy_error=")
  problem_test(FldSubcycle --run.problem=fld --amr.levels=1 --amr.subcycle=true)
  problem_test(FldSingleSite --run.problem=fld --amr.distributed=true)
  set_tests_properties(Problems.FldSubcycle Problems.FldSingleSite PROPERTIES WILL_FAIL TRUE)
  if(OCTOII_AMR_LAUNCHER)
    add_test(NAME AmrDistributed.Fld COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_fld_hpx.py $<TARGET_FILE:octoII>
      --launcher "${OCTOII_AMR_LAUNCHER}")
    set_tests_properties(AmrDistributed.Fld PROPERTIES PROCESSORS 2 TIMEOUT 240)
  endif()
  problem_test(FldBadWidth --run.problem=radiation_fld --grid.cellsPerAxis=6)
  problem_test(FldBadOpacity --run.problem=radiation_fld --radiation.absorption=1,2)
  problem_test(FldBadPhysics --run.problem=radiation_fld --radiation.groupEdges=1
    --radiation.compton=full)
  set_tests_properties(Problems.FldBadWidth Problems.FldBadOpacity Problems.FldBadPhysics
    PROPERTIES WILL_FAIL TRUE)
  # Keep both test executables in the directory that enables CUDA so CMake
  # propagates the device runtime through the static MCFLD library.
  add_executable(mcfld_tests tests/test_mcfld.cpp
    tests/test_mcfld_mesh.cpp
    tests/test_mcfld_amr.cpp
    tests/test_mcfld_regrid.cpp
    tests/test_mcfld_hydro_subcycle.cpp
    tests/test_mcfld_clock.cpp)
  target_link_libraries(mcfld_tests PRIVATE mcfld GTest::gtest_main)
  gtest_discover_tests(mcfld_tests)
  include(cmake/mcfld_packet_owners.cmake)

  problem_test(Mcfld --run.problem=mcfld --grid.cellsPerAxis=4 --run.finalTime=0.04)
  set_tests_properties(Problems.Mcfld PROPERTIES PASS_REGULAR_EXPRESSION
    "mcfld mode=interface .*diffusion_cells=32 .*packets=[1-9]")
  problem_test(McfldHydro --run.problem=mcfld --mcfld.hydro=true --mcfld.packetsPerCell=4
    --grid.cellsPerAxis=4 --run.finalTime=0.01 --mcfld.subcellInterface=true)
  problem_test(McfldSphere --run.problem=mcfld --run.mode=sphere --grid.cellsPerAxis=4
    --run.finalTime=0.005 --mcfld.seed=37 --mcfld.diffusionThreshold=4)
  problem_test(McfldAmr --run.problem=mcfld --amr.levels=2 --amr.regridInterval=1
    --grid.cellsPerAxis=4 --run.finalTime=0.06 --mcfld.packetsPerCell=2)
  set_tests_properties(Problems.McfldAmr PROPERTIES PASS_REGULAR_EXPRESSION "level=2 ")
  problem_test(McfldAmrHydro --run.problem=mcfld --run.mode=sod --amr.layout=octree
    --amr.levels=1 --grid.cellsPerAxis=4 --run.finalTime=0.04)
  problem_test(McfldSubcycle --run.problem=mcfld --amr.levels=1 --amr.subcycle=true
    --amr.regridInterval=0 --grid.cellsPerAxis=4 --run.finalTime=.04 --mcfld.packetsPerCell=2)
  set_tests_properties(Problems.McfldSubcycle PROPERTIES PASS_REGULAR_EXPRESSION "radiation_steps=4 ")
  problem_test(McfldDefaultClock --run.problem=mcfld --amr.levels=1
    --grid.cellsPerAxis=4 --run.finalTime=.04 --mcfld.packetsPerCell=2)
  set_tests_properties(Problems.McfldDefaultClock PROPERTIES PASS_REGULAR_EXPRESSION "radiation_steps=4 ")
  problem_test(McfldDefaultRegrid --run.problem=mcfld --amr.levels=2
    --grid.cellsPerAxis=4 --run.finalTime=.06 --mcfld.packetsPerCell=2)
  set_tests_properties(Problems.McfldDefaultRegrid PROPERTIES PASS_REGULAR_EXPRESSION "regrids=[1-2] ")
  problem_test(McfldSync --run.problem=mcfld --amr.levels=1 --amr.subcycle=false
    --grid.cellsPerAxis=4 --run.finalTime=.04 --mcfld.packetsPerCell=2)
  set_tests_properties(Problems.McfldSync PROPERTIES PASS_REGULAR_EXPRESSION "radiation_steps=2 ")
  problem_test(McfldSingleSite --run.problem=mcfld --amr.levels=1 --amr.distributed=true)
  problem_test(McfldMissingLevels --run.problem=mcfld --amr.subcycle=true)
  if(OCTOII_AMR_LAUNCHER)
    add_test(NAME AmrDistributed.Mcfld COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/check_mcfld_hpx.py $<TARGET_FILE:octoII>
      --launcher "${OCTOII_AMR_LAUNCHER}")
    set_tests_properties(AmrDistributed.Mcfld PROPERTIES PROCESSORS 2 TIMEOUT 300)
  endif()
  problem_test(McfldExcessCells --run.problem=mcfld --amr.levels=1 --mcfld.maxCells=32)
  problem_test(McfldCutAmr --run.problem=mcfld --amr.levels=1 --mcfld.subcellInterface=true
    --grid.cellsPerAxis=4 --run.finalTime=.04 --amr.subcycle=true --mcfld.packetsPerCell=4)
  set_tests_properties(Problems.McfldCutAmr PROPERTIES PASS_REGULAR_EXPRESSION "level=1 .*radiation_steps=4 ")
  set_tests_properties(Problems.McfldSingleSite Problems.McfldMissingLevels
    Problems.McfldExcessCells
    PROPERTIES WILL_FAIL TRUE)
  problem_test(McfldInvalidThreshold --run.problem=mcfld --mcfld.diffusionThreshold=2)
  problem_test(McfldInvalidRsla --run.problem=mcfld --radiation.clightRsla=2)
  problem_test(McfldWrongProblem --run.problem=sod --mcfld.seed=1)
  set_tests_properties(Problems.McfldInvalidThreshold Problems.McfldInvalidRsla
    Problems.McfldWrongProblem PROPERTIES WILL_FAIL TRUE)
  problem_test(Front --run.problem=radiation-front)
  foreach(degree 0 1 2 3 4 7)
    problem_test(GaussianP${degree} --run.problem=gaussian_pulse_p${degree}
      --grid.cellsPerAxis=32 --run.finalTime=0.02)
    problem_test(RadiationP${degree} --run.problem=radiation_p${degree}
      --radiation.clightRsla=2 --grid.cellsPerAxis=16 --run.finalTime=0.02)
    problem_test(CartesianP${degree} --run.problem=gaussian_pulse_3d_p${degree}
      --grid.cellsPerAxis=6 --run.finalTime=0.06)
  endforeach()
  problem_test(GaussianM0 --run.problem=gaussian_pulse_m0 --grid.order=4 --grid.cellsPerAxis=32)
  problem_test(RadiationM0 --run.problem=radiation_m0 --grid.order=1 --radiation.clightRsla=4)
  problem_test(CartesianM0 --run.problem=gaussian_pulse_3d_m0 --grid.cellsPerAxis=6)
  problem_test(CartesianExchangeM0 --run.problem=radiation_m0_3d --grid.cellsPerAxis=6)
  problem_test(CartesianExchangeP0 --run.problem=radiation_3d_p0 --radiation.clightRsla=2)
  add_test(NAME Pn.IsotropicProfiles COMMAND ${CMAKE_COMMAND}
    -Ddriver=$<TARGET_FILE:octoII> -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_isotropic.cmake)
  set_tests_properties(Pn.IsotropicProfiles PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  problem_test(InvalidPn --run.problem=radiation_p00)
  problem_test(InvalidM0Suffix --run.problem=radiation_m01)
  problem_test(InvalidPnSuffix --run.problem=radiation_p2_p4)
  set_tests_properties(Problems.InvalidPn Problems.InvalidPnSuffix Problems.InvalidM0Suffix
    PROPERTIES WILL_FAIL TRUE)
  foreach(kind slab exchange cartesian)
    add_executable(pn_${kind}_tests tests/test_pn_${kind}.cpp src/pn_${kind}.cpp)
    target_link_libraries(pn_${kind}_tests PRIVATE dg_transforms)
    add_test(NAME Pn.${kind} COMMAND pn_${kind}_tests)
  endforeach()
  target_sources(pn_slab_tests PRIVATE src/pn_exchange.cpp src/constants.cpp)
  target_sources(pn_exchange_tests PRIVATE src/constants.cpp)
  add_executable(implicit_ader_study benchmark/implicit_ader/study.cpp src/gaussian_pulse.cpp
    src/pn_slab.cpp)
  target_link_libraries(implicit_ader_study PRIVATE dg_transforms)
  add_test(NAME Ader.ImplicitEndpoint COMMAND implicit_ader_study)

  problem_test(GaussianM1 --run.problem=gaussian_pulse_m1 --run.finalTime=1)
  problem_test(GaussianM2 --run.problem=gaussian_pulse_m2 --radiation.clightRsla=2
    --run.finalTime=0.02)
  problem_test(GaussianM2Order4 --run.problem=gaussian_pulse_m2 --grid.order=4 --run.finalTime=0.001)
  problem_test(ExchangeM2Order1 --run.problem=radiation_m2 --grid.order=1)
  problem_test(InvalidM2Order --run.problem=radiation_m2 --grid.order=5)
  set_tests_properties(Problems.InvalidM2Order PROPERTIES WILL_FAIL TRUE)
  problem_test(GaussianM3 --run.problem=gaussian_pulse_m3 --run.finalTime=0.01)
  problem_test(GaussianM3Order4 --run.problem=gaussian_pulse_m3 --grid.order=4 --run.finalTime=0.001)
  problem_test(ExchangeM3Order1 --run.problem=radiation_m3 --grid.order=1)
  problem_test(InvalidM3Order --run.problem=radiation_m3 --grid.order=5)
  set_tests_properties(Problems.InvalidM3Order PROPERTIES WILL_FAIL TRUE)
  problem_test(GaussianM4 --run.problem=gaussian_pulse_m4 --run.finalTime=0.01)
  problem_test(GaussianM4Order4 --run.problem=gaussian_pulse_m4 --grid.order=4 --run.finalTime=0.001)
  problem_test(ExchangeM4Order1 --run.problem=radiation_m4 --grid.order=1)
  problem_test(InvalidM4Order --run.problem=radiation_m4 --grid.order=5)
  set_tests_properties(Problems.InvalidM4Order PROPERTIES WILL_FAIL TRUE)
  problem_test(MarshakM4 --run.problem=marshak_m4)
  set_tests_properties(Problems.MarshakM4 PROPERTIES PASS_REGULAR_EXPRESSION
    "material_left=3[.][0-9]+ material_right=1e-12")
  problem_test(DiffusionM4 --run.problem=gaussian_diffusion_m4 --grid.cellsPerAxis=8 --radiation.clightRsla=2)
  problem_test(StreamingM4 --run.problem=streaming_wave_m4)
  problem_test(AmrCoupledFineGas EXPECT "hydro_cells=512 radiation_cells=64 "
    --run.problem=radiation_hydro_3d --grid.cellsPerAxis=4
    --amr.levels=1 --amr.threshold=0.02 --amr.radiationLevels=0 --run.finalTime=0.001)
  problem_test(AmrCoupledFineLight EXPECT "hydro_cells=64 radiation_cells=512 "
    --run.problem=radiation_hydro_3d --grid.cellsPerAxis=4
    --amr.radiationLevels=1 --amr.radiationThreshold=0.01 --amr.subcycle=true
    --hydro.integrator=ader --run.finalTime=0.001)
  problem_test(AmrCoupledBadWidth --run.problem=radiation_hydro_3d --grid.cellsPerAxis=8
    --amr.radiationCellsPerAxis=12)
  set_tests_properties(Problems.AmrCoupledBadWidth PROPERTIES WILL_FAIL TRUE)
  problem_test(AmrFrontM4 --run.problem=streaming_front_m4 --grid.cellsPerAxis=8
    --amr.levels=1 --amr.subcycle=true --run.finalTime=.15)
  foreach(method m1 m2 m3 m4)
    problem_test(Exchange_${method} --run.problem=radiation_${method})
    problem_test(Exchange_${method}_rsla --run.problem=radiation_${method} --radiation.clightRsla=4)
  endforeach()
  foreach(method m1 m2 m3)
    problem_test(ComptonFull_${method} --run.problem=radiation_${method}
      --radiation.groupEdges=0.5,1,2,4,8 --radiation.compton=full --radiation.gasBeta=-0.85
      --radiation.gasTemperature=1e10 --radiation.absorption=0 --radiation.scattering=30
      --radiation.clightRsla=2 --grid.order=3 --run.finalTime=0.001)
    problem_test(ComptonRelativistic_${method} --run.problem=radiation_${method}
      --radiation.groupEdges=0.5,1,2,4,8 --radiation.compton=relativistic
      --radiation.gasTemperature=1e10 --radiation.absorption=0 --radiation.scattering=30
      --radiation.clightRsla=2 --grid.order=3 --run.finalTime=0.003)
    problem_test(Compton_${method} --run.problem=radiation_${method}
      --radiation.groupEdges=1,2,4,8 --radiation.compton=true --radiation.absorption=0
      --radiation.scattering=100 --radiation.clightRsla=2 --grid.order=3 --run.finalTime=0.003)
    problem_test(Multigroup_${method} --run.problem=radiation_${method}
      --radiation.groupEdges=2,5 --radiation.absorption=1,10,40 --radiation.scattering=30,3,0
      --radiation.clightRsla=3 --run.finalTime=0.012)
    foreach(order 1 2 3 4)
      problem_test(Multigroup_${method}_order${order} --run.problem=radiation_${method}
        --grid.order=${order} --radiation.groupEdges=3 --radiation.absorption=0,8
        --radiation.scattering=0,32 --run.finalTime=0.004)
    endforeach()
  endforeach()
  set(pair_slab --radiation.groupEdges=0.5,1.5,3 --radiation.gasTemperature=5e9
    --radiation.gasBeta=0.3 --radiation.absorption=0 --radiation.pairFraction=0.02
    --radiation.clightRsla=2 --grid.order=1 --run.finalTime=0.0001)
  foreach(method m1 m2 m3 m4)
    problem_test(Pairs_${method} --run.problem=radiation_${method}
      --radiation.groupEdges=0.5,1,2,4,8 --radiation.pairs=true --radiation.pairFraction=0.002
      --radiation.gasTemperature=5e9 --radiation.gasBeta=0.6 --radiation.absorption=0
      --radiation.clightRsla=2 --grid.order=2 --run.finalTime=0.0005)
    problem_test(Kinetic_${method} --run.problem=radiation_${method} ${pair_slab}
      --radiation.pairGammas=1,1.5,2,4,8 --radiation.pairWeights=0,0,1,0,0)
    problem_test(ThreePhoton_${method} --run.problem=radiation_${method} ${pair_slab}
      --radiation.threePhoton=true --radiation.threePhotonCutoff=0.01)
    problem_test(PairPhysics_${method} --run.problem=radiation_${method} ${pair_slab}
      --radiation.positronium=true --radiation.paraFraction=.002 --radiation.orthoFraction=.003
      --radiation.inverseThreePhoton=true --radiation.nonthermalCompton=true
      --radiation.pairGammas=1,1.25,2.5 --radiation.pairWeights=0,1,0)
  endforeach()
  set(pair_case --run.problem=radiation_m1 --radiation.groupEdges=1,2 --run.finalTime=0.0001)
  problem_test(PairPhysicsThermal ${pair_case} --radiation.positronium=true
    --radiation.paraFraction=.001 --radiation.pairFraction=.002
    --radiation.gasTemperature=5e9 --radiation.absorption=0)
  problem_test(PairPhysicsNoBins ${pair_case} --radiation.nonthermalCompton=true)
  problem_test(PairPhysicsNoBound ${pair_case} --radiation.paraFraction=.001)
  problem_test(PairPhysicsNegative ${pair_case} --radiation.positronium=true
    --radiation.orthoFraction=-.001)
  problem_test(PairPhysicsNoForward ${pair_case} --radiation.inverseThreePhoton=true
    --radiation.threePhoton=false)
  problem_test(PairPhysicsNoPairs ${pair_case} --radiation.positronium=true --radiation.pairs=false)
  set_tests_properties(Problems.PairPhysicsNoBins Problems.PairPhysicsNoBound
    Problems.PairPhysicsNegative Problems.PairPhysicsNoForward Problems.PairPhysicsNoPairs
    PROPERTIES WILL_FAIL TRUE)
  problem_test(KineticDisabled ${pair_case} --radiation.pairs=false --radiation.pairGammas=1,2)
  problem_test(KineticGammas ${pair_case} --radiation.pairGammas=1,3,2)
  problem_test(KineticWeights ${pair_case} --radiation.pairGammas=1,2
    --radiation.pairFraction=0.02 --radiation.pairWeights=1,0,0)
  problem_test(ThreePhotonDisabled ${pair_case} --radiation.pairs=false --radiation.threePhoton=true)
  problem_test(ThreePhotonMissingFlag ${pair_case} --radiation.threePhotonCutoff=0.01)
  problem_test(ThreePhotonTooLow ${pair_case} --radiation.threePhoton=true --radiation.threePhotonCutoff=1e-7)
  problem_test(ThreePhotonTooHigh ${pair_case} --radiation.threePhoton=true --radiation.threePhotonCutoff=0.67)
  set_tests_properties(Problems.KineticDisabled Problems.KineticGammas Problems.KineticWeights
    Problems.ThreePhotonDisabled Problems.ThreePhotonMissingFlag Problems.ThreePhotonTooLow
    Problems.ThreePhotonTooHigh PROPERTIES WILL_FAIL TRUE)
  problem_test(PairsNegative --run.problem=radiation_m2 --radiation.groupEdges=1,4
    --radiation.pairs=true --radiation.pairFraction=-0.1)
  problem_test(PairsWithoutFull --run.problem=radiation_m1 --radiation.groupEdges=1,4
    --radiation.pairs=true --radiation.compton=relativistic)
  problem_test(PairsMissingEdges --run.problem=radiation_m3 --radiation.pairs=true)
  problem_test(PairsDisabled --run.problem=radiation_m1 --radiation.groupEdges=1,4
    --radiation.pairFraction=0.1)
  problem_test(M4GroupedWithoutFull --run.problem=radiation_m4 --radiation.groupEdges=1,4)
  set_tests_properties(Problems.PairsNegative Problems.PairsWithoutFull Problems.PairsMissingEdges
    Problems.PairsDisabled Problems.M4GroupedWithoutFull PROPERTIES WILL_FAIL TRUE)
  problem_test(ComptonSuperluminal --run.problem=radiation_m2 --radiation.groupEdges=1
    --radiation.compton=full --radiation.gasBeta=1)
  problem_test(ComptonBetaWithoutFull --run.problem=radiation_m1 --radiation.groupEdges=1
    --radiation.compton=relativistic --radiation.gasBeta=0.8)
  set_tests_properties(Problems.ComptonSuperluminal Problems.ComptonBetaWithoutFull
    PROPERTIES WILL_FAIL TRUE)
  problem_test(ComptonUnknown --run.problem=radiation_m1 --radiation.groupEdges=1
    --radiation.compton=invalid)
  problem_test(ComptonMissingEdges --run.problem=radiation_m1 --radiation.compton=true)
  problem_test(ComptonNonuniform --run.problem=radiation_m2 --radiation.compton=true
    --radiation.groupEdges=2 --radiation.scattering=2,3)
  problem_test(ComptonTemperature --run.problem=radiation_m3 --radiation.compton=true
    --radiation.groupEdges=2 --radiation.gasTemperature=-1)
  set_tests_properties(Problems.ComptonMissingEdges Problems.ComptonNonuniform
    Problems.ComptonTemperature Problems.ComptonUnknown PROPERTIES WILL_FAIL TRUE)
  problem_test(MultigroupNoTransfer --run.problem=radiation_m3 --radiation.groupEdges=1,4
    --radiation.redistribution=none --run.finalTime=0.004)
  problem_test(MultigroupInvalidTransfer --run.problem=radiation_m2 --radiation.groupEdges=3
    --radiation.redistribution=unknown)
  problem_test(MultigroupMissingEdges --run.problem=radiation_m1 --radiation.redistribution=doppler)
  problem_test(MultigroupEdges --run.problem=radiation_m1 --radiation.groupEdges=3,2)
  problem_test(MultigroupCount --run.problem=radiation_m2 --radiation.groupEdges=2,4
    --radiation.absorption=1,4)
  problem_test(MultigroupOpacity --run.problem=radiation_m3 --radiation.scattering=0,-2)
  problem_test(MultigroupUnsupported --run.problem=marshak --radiation.groupEdges=1)
  set_tests_properties(Problems.MultigroupEdges Problems.MultigroupCount Problems.MultigroupOpacity
    Problems.MultigroupUnsupported Problems.MultigroupInvalidTransfer Problems.MultigroupMissingEdges
    PROPERTIES WILL_FAIL TRUE)
  problem_test(InvalidRsla --run.problem=radiation_front --radiation.clightRsla=0.5)
  set_tests_properties(Problems.InvalidRsla PROPERTIES WILL_FAIL TRUE)
  problem_test(Diffusion --run.problem=radiation_diffusion)
  problem_test(AmrRotatingSod EXPECT "grid[.]omega=[(]1,-2,2[)]"
    --run.problem=sod_3d --grid.cellsPerAxis=8 --amr.levels=1
    --grid.omega.x=1 --grid.omega.y=-2 --grid.omega.z=2 --amr.regridInterval=1
    --run.finalTime=0.0001)
  problem_test(AmrRotatingOctree --run.problem=sedov_3d --grid.cellsPerAxis=12 --amr.levels=1
    --grid.omega.x=1 --grid.omega.y=-2 --grid.omega.z=2 --amr.layout=octree --amr.blockSize=4
    --amr.subcycle=true --hydro.integrator=ader --run.finalTime=0.00001)
  set_tests_properties(Problems.AmrRotatingOctree PROPERTIES PASS_REGULAR_EXPRESSION
    "dimensions=3 layout=octree .*finest_level=1 .*stepping=subcycle fine_steps=2 ")
  foreach(length IN ITEMS 2 0 -1)
    problem_test(UniformHydroInvalidBox_${length} --run.problem=sod --grid.boxLength=${length})
    problem_test(UniformSrhdInvalidBox_${length} --run.problem=sod --run.mode=srhd --grid.boxLength=${length})
    problem_test(UniformMhdInvalidBox_${length} --run.problem=alfven_wave --grid.boxLength=${length})
    set_tests_properties(Problems.UniformHydroInvalidBox_${length} Problems.UniformSrhdInvalidBox_${length}
      Problems.UniformMhdInvalidBox_${length} PROPERTIES WILL_FAIL TRUE)
  endforeach()
  problem_test(AmrHydroInvalidBox --run.problem=sod --amr.levels=1 --grid.boxLength=2)
  problem_test(AmrSrhdInvalidBox --run.problem=sod --run.mode=srhd --amr.levels=1 --grid.boxLength=2)
  problem_test(Amr3DInvalidBox --run.problem=sod_3d --grid.boxLength=2)
  set_tests_properties(Problems.AmrHydroInvalidBox Problems.AmrSrhdInvalidBox
    Problems.Amr3DInvalidBox PROPERTIES WILL_FAIL TRUE)
  problem_test(AmrRotation2D --run.problem=sod --amr.levels=1 --grid.omega.x=1)
  problem_test(AmrRotationInvalidBox --run.problem=sod_3d --grid.omega.z=1 --grid.boxLength=2)
  problem_test(AmrRotationOverflow --run.problem=sod_3d --grid.cellsPerAxis=4 --grid.omega.x=1e308)
  set_tests_properties(Problems.AmrRotation2D Problems.AmrRotationInvalidBox
    Problems.AmrRotationOverflow PROPERTIES WILL_FAIL TRUE)
  problem_test(AmrScaleLinear --run.problem=sod_3d --grid.cellsPerAxis=8 --amr.levels=1
    --grid.scale.initial=0.5 --grid.scale.rate=1 --run.finalTime=0.001 --amr.regridInterval=1)
  set_tests_properties(Problems.AmrScaleLinear PROPERTIES PASS_REGULAR_EXPRESSION
    "scale_factor=0[.]501 ")
  problem_test(AmrScaleFriedmann --run.problem=sedov_3d --grid.cellsPerAxis=8 --amr.levels=1
    --amr.layout=octree --amr.subcycle=true --hydro.integrator=ader --run.finalTime=0.00001
    --grid.scale.hubbleConstant=1 --grid.scale.omegaMatter=1 --grid.scale.omegaLambda=0)
  set_tests_properties(Problems.AmrScaleFriedmann PROPERTIES PASS_REGULAR_EXPRESSION
    "scale_factor=1[.]000009999")
  foreach(mode srhd gravity)
    if(mode STREQUAL "srhd")
      set(mixed_mode --run.mode=srhd)
    else()
      set(mixed_mode --gravity.selfGravity=true)
    endif()
    problem_test(AmrScaleInvalid_${mode} --run.problem=sod_3d --grid.scale.rate=1 ${mixed_mode})
    set_tests_properties(Problems.AmrScaleInvalid_${mode} PROPERTIES WILL_FAIL TRUE)
  endforeach()
  problem_test(AmrScaleMissingLocality REJECT "at least two HPX localities"
    --run.problem=sod_3d --grid.scale.rate=1 --amr.distributed=true)
  problem_test(AmrScaleUnsupported --run.problem=sod --amr.levels=1 --grid.scale.rate=1)
  problem_test(AmrScaleInvalid --run.problem=sod_3d --grid.scale.hubbleConstant=1
    --grid.scale.omegaMatter=-0.5)
  problem_test(AmrScaleRotation EXPECT "grid[.]omega[.]clock=physical"
    --run.problem=sod_3d --grid.cellsPerAxis=4 --amr.levels=1
    --grid.scale.rate=1 --grid.omega.z=1 --run.finalTime=0.0001)
  problem_test(AmrScaleRotationDrift EXPECT "grid[.]omega[.]clock=supercomoving"
    --run.problem=sedov_3d --grid.cellsPerAxis=8 --amr.levels=1
    --hydro.integrator=ader --amr.subcycle=true --grid.omega.clock=supercomoving --grid.omega.y=2
    --grid.scale.initial=0.5 --grid.scale.hubbleConstant=1 --run.finalTime=0.00001)
  problem_test(AmrInvalidRotationClock --run.problem=sod_3d --grid.omega.clock=invalid)
  problem_test(AmrScaleCollapse --run.problem=sod_3d --grid.scale.rate=-2 --run.finalTime=0.5)
  set_tests_properties(Problems.AmrScaleUnsupported Problems.AmrScaleInvalid Problems.AmrScaleCollapse
    Problems.AmrInvalidRotationClock PROPERTIES WILL_FAIL TRUE)
  problem_test(AmrSod3D --run.problem=sod_3d --grid.cellsPerAxis=8 --amr.levels=1
    --run.finalTime=0.0001 --amr.regridInterval=1)
  set_tests_properties(Problems.AmrSod3D PROPERTIES PASS_REGULAR_EXPRESSION
    "dimensions=3 layout=patch .*finest_level=1")
  problem_test(AmrOctree3D --run.problem=sedov_3d --grid.cellsPerAxis=12 --amr.levels=1
    --amr.layout=octree --amr.blockSize=4 --amr.subcycle=true --hydro.integrator=ader
    --run.finalTime=0.00001)
  set_tests_properties(Problems.AmrOctree3D PROPERTIES PASS_REGULAR_EXPRESSION
    "dimensions=3 layout=octree .*finest_level=1 .*stepping=subcycle fine_steps=2 ")
  problem_test(AmrMisalignedSod --run.problem=sod_3d --grid.cellsPerAxis=6
    --amr.layout=octree --amr.blockSize=2 --run.finalTime=0.0001)
  set_tests_properties(Problems.AmrMisalignedSod PROPERTIES WILL_FAIL TRUE)
  problem_test(AmrInvalidLayout --run.problem=sod_3d --amr.layout=unknown)
  problem_test(AmrInvalidBlock --run.problem=sod_3d --amr.layout=octree --amr.blockSize=6)
  problem_test(AmrBlockWithoutOctree --run.problem=sod_3d --amr.blockSize=8)
  problem_test(AmrBrioMissingLevel REJECT "brio_wu AMR requires .*amr[.]levels=1"
    --run.problem=brio_wu --amr.layout=octree)
  set_tests_properties(Problems.AmrInvalidLayout Problems.AmrInvalidBlock
    Problems.AmrBlockWithoutOctree PROPERTIES WILL_FAIL TRUE)
  problem_test(AmrSod --run.problem=sod --amr.levels=1 --run.finalTime=0.003 --amr.regridInterval=1)
  problem_test(AmrMhdAder --run.problem=alfven_wave --hydro.integrator=ader --amr.layout=octree
    --amr.levels=1 --grid.cellsPerAxis=16 --amr.subcycle=true --run.finalTime=0.0001)
  problem_test(AmrMhdAderGlm --run.problem=alfven_wave_3d --hydro.integrator=ader
    --hydro.mhdCleaning=glm --amr.levels=1 --grid.cellsPerAxis=8 --run.finalTime=0.0001)
  foreach(n RANGE 1 3)
    problem_test(AmrRadiationM${n} EXPECT "finest_level=1"
    --run.problem=streaming_front_m${n} --grid.cellsPerAxis=16
      --amr.levels=1 --amr.layout=octree --amr.blockSize=2 --amr.subcycle=true --run.finalTime=0.01)
  endforeach()
  problem_test(AmrRadiationScattering --run.problem=gaussian_diffusion_m1 --grid.cellsPerAxis=8
    --amr.levels=1 --amr.layout=octree --amr.blockSize=2 --amr.subcycle=true --run.finalTime=0.01)
  problem_test(AmrJeans --run.problem=jeans_stable --grid.cellsPerAxis=8 --amr.levels=1
    --amr.layout=octree --amr.threshold=5e-7 --amr.subcycle=true --run.finalTime=0.0001)
  problem_test(AmrGravity --run.problem=sedov_3d --gravity.selfGravity=true --grid.cellsPerAxis=12
    --amr.layout=octree --amr.levels=1 --hydro.integrator=ader --amr.subcycle=true --run.finalTime=0.00001)
  set_tests_properties(Problems.AmrGravity Problems.AmrJeans PROPERTIES PASS_REGULAR_EXPRESSION "gravity=periodic")
  foreach(problem IN ITEMS gresho kelvin_helmholtz sedov_3d sod_3d)
    problem_test(AmrSRHD_${problem} --run.problem=${problem} --run.mode=srhd --grid.cellsPerAxis=12
      --amr.levels=1 --amr.layout=octree --amr.subcycle=true --run.finalTime=0.0001)
  endforeach()
  if(OCTOII_HELMHOLTZ)
    problem_test(AmrHelmholtz --run.problem=sod --hydro.eos=helmholtz --grid.cellsPerAxis=32
      --amr.levels=1 --amr.layout=octree --amr.subcycle=true --run.finalTime=0.0001)
    problem_test(AmrHelmholtz3D --run.problem=sod_3d --hydro.eos=helmholtz --grid.cellsPerAxis=8
      --amr.levels=1 --run.finalTime=0.0001)
  endif()
  set_tests_properties(Problems.AmrSod PROPERTIES PASS_REGULAR_EXPRESSION "finest_level=1.*stepping=subcycle")
  problem_test(AmrSynchronized --run.problem=sod --amr.levels=1 --amr.subcycle=false --run.finalTime=0.003)
  set_tests_properties(Problems.AmrSynchronized PROPERTIES PASS_REGULAR_EXPRESSION "stepping=synchronized")
  problem_test(AmrSubcycle --run.problem=sod --amr.levels=2 --amr.subcycle=true --run.finalTime=0.003 --amr.regridInterval=1)
  set_tests_properties(Problems.AmrSubcycle PROPERTIES PASS_REGULAR_EXPRESSION "stepping=subcycle")
  foreach(r IN ITEMS 2 3 4)
    problem_test(AmrRatio${r} --run.problem=sod --grid.cellsPerAxis=16 --amr.levels=1
      --amr.layout=octree --amr.blockSize=2 --amr.ratio=${r} --run.finalTime=0.00001)
    set_tests_properties(Problems.AmrRatio${r} PROPERTIES
      PASS_REGULAR_EXPRESSION "stepping=subcycle fine_steps=${r} cell_updates=")
  endforeach()
  problem_test(AmrInvalidRatio --run.problem=sod --amr.levels=1 --amr.ratio=1)
  set_tests_properties(Problems.AmrInvalidRatio PROPERTIES WILL_FAIL TRUE)
  problem_test(AmrSubcycleWithoutLevels --run.problem=sod --amr.subcycle=true)
  set_tests_properties(Problems.AmrSubcycleWithoutLevels PROPERTIES WILL_FAIL TRUE)
  problem_test(AmrBlast --run.problem=sedov --amr.levels=2 --grid.cellsPerAxis=32 --run.finalTime=0.0001)
  if(Python3_Interpreter_FOUND)
    add_executable(check_nodal_output tests/check_nodal_output.cpp)
    target_link_libraries(check_nodal_output PRIVATE grid_io)
    add_test(NAME Problems.NodalEuler COMMAND ${Python3_EXECUTABLE} -B
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_nodal_driver.py
      $<TARGET_FILE:octoII> $<TARGET_FILE:check_nodal_output>)
    set_tests_properties(Problems.NodalEuler PROPERTIES TIMEOUT 180
      ENVIRONMENT "OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1")
    include(cmake/nodal_distributed.cmake)
  endif()
  foreach(method rk ader)
    problem_test(WenoCoupled_${method} --run.problem=radiation_hydro_3d --grid.cellsPerAxis=4
      --amr.levels=1 --amr.threshold=0.02 --amr.radiationLevels=0 --run.finalTime=0.001
      --hydro.reconstruction=weno --hydro.integrator=${method})
    problem_test(WenoSod_${method} --run.problem=sod --hydro.reconstruction=weno
      --hydro.integrator=${method} --run.finalTime=0.001)
    problem_test(WenoPatches_${method} --run.problem=sod_3d --hydro.reconstruction=weno
      --hydro.integrator=${method} --grid.cellsPerAxis=4 --amr.levels=1 --amr.subcycle=true
      --run.finalTime=0.0001)
    problem_test(WenoMhd_${method} --run.problem=alfven_wave --hydro.reconstruction=weno
      --hydro.integrator=${method} --amr.layout=octree --grid.cellsPerAxis=8 --run.finalTime=0.0001)
  endforeach()
  problem_test(WenoScattering --run.problem=gaussian_pulse_m1 --hydro.reconstruction=weno
    --run.finalTime=0.0001)
  problem_test(WenoBeams --run.problem=crossing_beams_3d_m2 --grid.cellsPerAxis=4 --grid.order=3
    --hydro.reconstruction=weno --run.finalTime=0.0001)
  problem_test(InvalidReconstruction --run.problem=sod --hydro.reconstruction=unknown)
  problem_test(UnsupportedWeno --run.problem=marshak --hydro.reconstruction=weno)
  set_tests_properties(Problems.InvalidReconstruction Problems.UnsupportedWeno PROPERTIES WILL_FAIL TRUE)
  problem_test(AderSod --run.problem=sod --hydro.integrator=ader --run.finalTime=0.003)
  problem_test(AmrAder --run.problem=sod --hydro.integrator=ader --amr.levels=2 --run.finalTime=0.003)
  problem_test(AmrAderSubcycle --run.problem=sod --hydro.integrator=ader --amr.levels=2 --amr.subcycle=true
    --amr.regridInterval=1 --run.finalTime=0.003)
  set_tests_properties(Problems.AmrAderSubcycle PROPERTIES PASS_REGULAR_EXPRESSION "stepping=subcycle")
  problem_test(AderUnsupported --run.problem=radiation_front --hydro.integrator=ader)
  problem_test(UnknownIntegrator --run.problem=sod --hydro.integrator=unknown)
  set_tests_properties(Problems.AderUnsupported Problems.UnknownIntegrator PROPERTIES WILL_FAIL TRUE)
  problem_test(AmrFront EXPECT "finest_level=2"
    --run.problem=radiation_front --grid.cellsPerAxis=64 --amr.levels=2
    --amr.subcycle=true --run.finalTime=0.02 --amr.regridInterval=1)
  add_test(NAME Problems.AmrRadiationParallel COMMAND ${CMAKE_COMMAND}
    -Ddriver=$<TARGET_FILE:octoII> -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_radiation_parallel.cmake)
  set_tests_properties(Problems.AmrRadiationParallel PROPERTIES ENVIRONMENT "APEX_DISABLE=1" PROCESSORS 2)
  problem_test(AmrMissingLocality --run.problem=sod --amr.levels=1 --amr.distributed=true)
  problem_test(AmrBatchWithoutDistribution --run.problem=sod --amr.levels=1 --amr.batchCycles=2)
  problem_test(AmrUnsupported REJECT "AMR and ADER require periodic" --run.problem=evrard --amr.levels=1)
  problem_test(AmrBadWidth --run.problem=sod --amr.levels=1 --grid.cellsPerAxis=33)
  set_tests_properties(Problems.AmrBadWidth Problems.AmrMissingLocality
    Problems.AmrBatchWithoutDistribution PROPERTIES WILL_FAIL TRUE)
  if(OCTOII_BUILD_MMS)
    problem_test(Mms_coupled_rsla --run.problem=mms --run.mode=coupled --grid.order=2
      --grid.cellsPerAxis=8 --radiation.clightRsla=4)
    foreach(mode hydro radiation coupled)
      problem_test(Mms_${mode} --run.problem=mms --run.mode=${mode} --grid.order=2
        --grid.cellsPerAxis=8)
    endforeach()
  else()
    problem_test(DisabledMms --run.problem=mms)
    set_tests_properties(Problems.DisabledMms PROPERTIES WILL_FAIL TRUE)
  endif()
  add_test(NAME Problems.Profiles COMMAND ${CMAKE_COMMAND}
    -Ddriver=$<TARGET_FILE:octoII> -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_profiles.cmake)
  set_tests_properties(Problems.Profiles PROPERTIES ENVIRONMENT "APEX_DISABLE=1")

  add_test(NAME Radiation.ThickDiffusion
    COMMAND radiation_diffusion --quick --hpx:use-process-mask)
  set_tests_properties(Radiation.ThickDiffusion PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  add_executable(fld_tests tests/test_fld.cpp tests/test_fld_amr.cpp)
  target_link_libraries(fld_tests PRIVATE fld GTest::gtest_main)
  target_compile_options(fld_tests PRIVATE
    $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
  gtest_discover_tests(fld_tests)
  include(cmake/fld_helmholtz.cmake)
  add_executable(boltzmann_tests tests/test_boltzmann.cpp)
  target_link_libraries(boltzmann_tests PRIVATE cosmology GTest::gtest_main)
  target_compile_options(boltzmann_tests PRIVATE ${CXX_FLAGS}
    $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
  gtest_discover_tests(boltzmann_tests)

  if(OCTOII_HAVE_2LPT)
    add_executable(lpt_tests tests/test_lpt.cpp)
    target_include_directories(lpt_tests PRIVATE src/lpt)
    target_link_libraries(lpt_tests PRIVATE lpt GTest::gtest_main)
    target_compile_options(lpt_tests PRIVATE ${CXX_FLAGS}
      $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
    gtest_discover_tests(lpt_tests)
  endif()
  if(OCTOII_DISTRIBUTED_GRAVITY)
    add_test(NAME GravityDistributed.One COMMAND gravity_distributed_tests
      --hpx:threads=1 --hpx:use-process-mask --sites=1)
    if(OCTOII_AMR_LAUNCHER)
      add_test(NAME GravityDistributed.Two COMMAND ${amr_launcher}
        $<TARGET_FILE:gravity_distributed_tests> ${amr_hpx_options} --sites=2)
      set_tests_properties(GravityDistributed.Two PROPERTIES
        PROCESSORS 2 TIMEOUT 180 ENVIRONMENT "APEX_DISABLE=1")
    endif()
  endif()
  if(OCTOII_DISTRIBUTED_2LPT)
    add_executable(lpt_distributed_tests tests/test_lpt_distributed.cpp)
    target_include_directories(lpt_distributed_tests PRIVATE src/lpt)
    target_link_libraries(lpt_distributed_tests PRIVATE lpt FFTW3::fftw3_hpx)
    target_compile_options(lpt_distributed_tests PRIVATE ${CXX_FLAGS}
      $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
    add_test(NAME LptDistributed.One COMMAND lpt_distributed_tests
      --hpx:threads=1 --hpx:use-process-mask --sites=1)
    if(OCTOII_AMR_LAUNCHER)
      add_test(NAME LptDistributed.Two COMMAND ${amr_launcher}
        $<TARGET_FILE:lpt_distributed_tests> ${amr_hpx_options} --sites=2)
      add_test(NAME LptDistributed.Restart COMMAND ${CMAKE_COMMAND}
        -Ddriver=$<TARGET_FILE:octoII> "-Dlauncher=${OCTOII_AMR_LAUNCHER}"
        -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_lpt.cmake)
      set_tests_properties(LptDistributed.Two LptDistributed.Restart PROPERTIES
        PROCESSORS 2 TIMEOUT 600 ENVIRONMENT "APEX_DISABLE=1")
    endif()
  endif()

  add_executable(dark_matter_tests tests/test_dark_matter.cpp tests/test_lightcone.cpp tests/test_p3m.cpp)
  target_link_libraries(dark_matter_tests PRIVATE dark_matter HDF5::HDF5 GTest::gtest_main)
  target_compile_options(dark_matter_tests PRIVATE
    $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
  gtest_discover_tests(dark_matter_tests)
  add_executable(star_formation_tests tests/test_star_formation.cpp src/constants.cpp src/random.cpp)
  target_link_libraries(star_formation_tests PRIVATE gravity dark_matter amr_hydro GTest::gtest_main
    HPX::hpx grid_io ${OCTOII_STACKTRACE_LIBRARY})
  target_compile_options(star_formation_tests PRIVATE ${CXX_FLAGS}
    $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
  gtest_discover_tests(star_formation_tests PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  add_executable(treepm_tests tests/test_treepm.cpp src/constants.cpp src/random.cpp)
  target_link_libraries(treepm_tests PRIVATE gravity dark_matter amr_hydro GTest::gtest_main
    HPX::hpx grid_io ${OCTOII_STACKTRACE_LIBRARY})
  gtest_discover_tests(treepm_tests PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  foreach(test IN ITEMS rockstar rockstar_catalogue rockstar_potential)
    add_executable(${test}_tests tests/test_${test}.cpp)
    target_include_directories(${test}_tests PRIVATE src)
    target_compile_options(${test}_tests PRIVATE ${CXX_FLAGS}
      $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
    target_link_libraries(${test}_tests PRIVATE dark_matter)
    add_test(NAME DarkMatter.${test} COMMAND ${test}_tests)
  endforeach()
  add_executable(rockstar_snapshot tests/rockstar_snapshot.cpp src/constants.cpp)
  target_link_libraries(rockstar_snapshot PRIVATE dark_matter)
  target_compile_options(rockstar_snapshot PRIVATE ${CXX_FLAGS})
  add_test(NAME Problems.Rockstar COMMAND ${CMAKE_COMMAND} -Ddriver=$<TARGET_FILE:octoII>
    -Dfixture=$<TARGET_FILE:rockstar_snapshot> -Dlpt=${OCTOII_HAVE_2LPT}
    "-Dlauncher=${OCTOII_AMR_LAUNCHER}" -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_rockstar.cmake)
  set_tests_properties(Problems.Rockstar PROPERTIES ENVIRONMENT "APEX_DISABLE=1")

  add_executable(scf_tests tests/test_scf.cpp)
  target_link_libraries(scf_tests PRIVATE gravity GTest::gtest_main)
  target_compile_options(scf_tests PRIVATE
    $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
  gtest_discover_tests(scf_tests)
  if(TARGET white_dwarf)
    add_executable(white_dwarf_tests tests/test_white_dwarf.cpp)
    target_link_libraries(white_dwarf_tests PRIVATE white_dwarf amr_hydro
      GTest::gtest_main ${OCTOII_STACKTRACE_LIBRARY})
    add_test(NAME Scf.WhiteDwarf COMMAND white_dwarf_tests)
    set_tests_properties(Scf.WhiteDwarf PROPERTIES ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
  endif()

  add_executable(gravity_tests tests/test_gravity.cpp tests/test_gravity_fmm.cpp tests/test_hermite.cpp
    tests/test_gravity_density.cpp tests/test_hermite_multipole.cpp tests/test_literature_gravity.cpp)
  target_link_libraries(gravity_tests PRIVATE gravity GTest::gtest_main)
  target_sources(gravity_tests PRIVATE tests/test_gravity_fft.cpp)
  if(Python3_Interpreter_FOUND AND CMAKE_EXPORT_COMPILE_COMMANDS AND
      CMAKE_GENERATOR MATCHES "^(Ninja|Unix Makefiles)$")
    add_test(NAME Build.CmakeCoverage COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_cmake_coverage.py
      ${CMAKE_BINARY_DIR}/compile_commands.json "$<CONFIG>" ${CMAKE_CXX_COMPILER}
      $<TARGET_FILE:gravity_tests>)
  endif()
  target_compile_options(gravity_tests PRIVATE ${OCTOII_CPU_FLAGS}
    $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
  if(OCTOII_JAMES)
    target_sources(gravity_tests PRIVATE tests/test_nodal_gravity.cpp)
    nodal_star_target(nodal_star_checks benchmark/check_recovery.cpp OFF gravity)
    nodal_star_target(nodal_star_simd_checks benchmark/check_recovery.cpp ON gravity)
    add_test(NAME NodalGravity.StellarBalanceAndEnergy COMMAND nodal_star_checks)
    add_test(NAME NodalGravity.SimdStellarBalanceAndEnergy COMMAND nodal_star_simd_checks)
    set_tests_properties(NodalGravity.SimdStellarBalanceAndEnergy PROPERTIES SKIP_RETURN_CODE 77)
    add_test(NAME NodalGravity.ReciprocalHermiteBalanceAndEnergy COMMAND nodal_star_simd_checks)
    set_tests_properties(NodalGravity.ReciprocalHermiteBalanceAndEnergy PROPERTIES
      ENVIRONMENT "OCTOII_GRAVITY_HERMITE=james1" SKIP_RETURN_CODE 77)
    add_test(NAME NodalGravity.IndependentJamesBalanceAndEnergy COMMAND nodal_star_simd_checks)
    set_tests_properties(NodalGravity.IndependentJamesBalanceAndEnergy PROPERTIES
      ENVIRONMENT "OCTOII_GRAVITY_HERMITE=jet1" SKIP_RETURN_CODE 77)
    add_test(NAME NodalGravity.HermiteStellarBalanceAndEnergy COMMAND nodal_star_checks)
    add_test(NAME NodalGravity.SimdHermiteStellarBalanceAndEnergy COMMAND nodal_star_simd_checks)
    set_tests_properties(NodalGravity.HermiteStellarBalanceAndEnergy PROPERTIES
      ENVIRONMENT "OCTOII_GRAVITY_HERMITE=1")
    set_tests_properties(NodalGravity.SimdHermiteStellarBalanceAndEnergy PROPERTIES
      ENVIRONMENT "OCTOII_GRAVITY_HERMITE=fv1" SKIP_RETURN_CODE 77)
  endif()
  gtest_discover_tests(gravity_tests)
  add_executable(dg_tests
    tests/test_amr_transfer.cpp
    tests/test_amr_ratio_transfer.cpp
    tests/test_dg.cpp
    tests/test_dg_basis.cpp
    tests/test_dg_lobatto.cpp
    tests/test_dg_m1.cpp
    tests/test_dg_nodal.cpp
    tests/test_dg_projected.cpp
    tests/test_dg_subcell.cpp
  )
  add_executable(octoII_tests
    tests/test_rational.cpp
    tests/test_amr_gravity.cpp
    tests/test_amr_radiation.cpp
    tests/test_amr_radiation_hydro.cpp
    src/amr_radiation_hydro.cpp
    tests/test_amr_parallel.cpp
    tests/test_amr_hydro.cpp
    tests/test_amr_patch_time.cpp
    tests/test_amr_shadow.cpp
    tests/test_amr_ratio.cpp
    tests/test_amr_ratio_radiation.cpp
    tests/test_euler_moments.cpp
    tests/test_amr_io.cpp
    tests/test_amr_coupled_io.cpp
    tests/test_amr_rotation.cpp
    tests/test_scale_factor.cpp
    tests/test_moving_flux.cpp
    tests/test_rotating_hydro.cpp
    tests/test_amr_halos.cpp
    tests/test_amr_layout.cpp
    tests/test_amr_boundaries.cpp
    tests/test_box.cpp
    tests/test_indices.cpp
    tests/test_grid.cpp
    tests/test_hydro_problems.cpp
    tests/test_literature_hydro.cpp
    tests/test_volume_hydro.cpp
    tests/test_volume_setup.cpp
    tests/test_volume_radiation_dg.cpp
    tests/weno_volume.cpp
    src/volume_radiation_setup.cpp
    tests/test_literature_radiation.cpp
    tests/test_srhd.cpp
    tests/test_gaussian_pulse.cpp
    tests/test_radiation_problems.cpp
    tests/test_ensman.cpp
    tests/test_gaussian_octant.cpp
    tests/test_periodic_radiation.cpp
    tests/test_transport_simd.cpp
    tests/test_gray_simd.cpp
    tests/test_marshak.cpp
    src/periodic_radiation.cpp
    src/amr_radiation_launch.cpp
    tests/test_m2_closure.cpp
    tests/test_dg_m2.cpp
    tests/test_dg_m3.cpp
    tests/test_m3_closure.cpp
    tests/test_m3_exchange.cpp
    tests/test_m4_closure.cpp
    tests/test_m4_slab.cpp
    tests/test_dg_m4.cpp
    tests/test_m4_exchange.cpp
    tests/test_m2_exchange.cpp
    tests/test_multigroup.cpp
    tests/test_grrad_spectrum_exchange.cpp
    tests/test_grrad_pair.cpp
    tests/test_pairs.cpp
    tests/test_separate_lepton_transport.cpp
    tests/test_magnetic_pair_production.cpp
    tests/test_planck.cpp
    src/multigroup.cpp
    src/planck.cpp
    tests/test_radiation_transport.cpp
    src/m2_closure.cpp
    src/m3_closure.cpp
    src/m3_slab.cpp
    src/m4_closure.cpp
    src/m4_slab.cpp
    src/m2_transport.cpp
    src/gaussian_pulse.cpp
    tests/test_uniform_limiter.cpp
    tests/test_subgrid.cpp
    tests/test_ader.cpp
    tests/test_physics.cpp
    tests/test_options.cpp
    tests/test_abel.cpp
    tests/test_abel_modern.cpp
    tests/test_abel_rates.cpp
    tests/test_abel_cooling.cpp
    tests/test_chemistry.cpp
    tests/test_species.cpp
    tests/test_opacities.cpp
    tests/test_opal.cpp
    src/opacities.cpp
    src/opal.cpp
    src/radiation.cpp
    src/random.cpp
    src/constants.cpp
  )
  target_link_libraries(octoII_tests PRIVATE opal_data tops_data gr_radiation gravity dark_matter amr_hydro HPX::hpx grid_io ${OCTOII_STACKTRACE_LIBRARY})
  if(OCTOII_BUILD_MMS)
    target_sources(octoII_tests PRIVATE tests/test_mms.cpp tests/test_imex.cpp)
    target_link_libraries(octoII_tests PRIVATE mms_problem mms_order_1)
    problem_test(MmsReducedLightTime --run.problem=mms_radiation --grid.order=1
      --grid.cellsPerAxis=8 --run.finalTime=0.25 --radiation.clightRsla=100)
    set_tests_properties(Problems.MmsReducedLightTime PROPERTIES
      PASS_REGULAR_EXPRESSION "steps=([2-9]|[1-9][0-9]+) ")
    add_test(NAME Mms.RejectSingleWidthCheck
      COMMAND mms_convergence --mode=radiation --order=2 --max-width=8 --check --hpx:use-process-mask)
    set_tests_properties(Mms.RejectSingleWidthCheck PROPERTIES WILL_FAIL TRUE ENVIRONMENT "APEX_DISABLE=1")
    add_test(NAME Mms.FirstOrderCoupledRefinement
      COMMAND mms_convergence --mode=coupled --order=1 --max-width=16 --check --hpx:use-process-mask)
    add_test(NAME Mms.SecondOrderRefinement
      COMMAND mms_convergence --order=2 --max-width=16 --check --hpx:use-process-mask)
    add_test(NAME Mms.AderHydroRefinement
      COMMAND mms_convergence --mode=hydro --integrator=ader --order=3 --max-width=16 --check --hpx:use-process-mask)
    add_test(NAME Mms.WideHydroRefinement
      COMMAND mms_convergence --mode=hydro --filter=wide --integrator=ader --order=2
        --max-width=16 --check --hpx:use-process-mask)
    add_test(NAME Mms.RejectSameWidths
      COMMAND mms_convergence --min-width=16 --max-width=16 --check --hpx:use-process-mask)
    set_tests_properties(Mms.RejectSameWidths PROPERTIES WILL_FAIL TRUE ENVIRONMENT "APEX_DISABLE=1")
    set_tests_properties(Mms.FirstOrderCoupledRefinement Mms.SecondOrderRefinement
      Mms.AderHydroRefinement Mms.WideHydroRefinement
      PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  endif()
  add_executable(mhd_tests tests/test_mhd.cpp tests/test_amr_mhd.cpp tests/test_mhd_literature.cpp)
  target_sources(mhd_tests PRIVATE tests/test_mhd_ohmic.cpp)
  target_link_libraries(mhd_tests PRIVATE amr_mhd HPX::hpx grid_io ${OCTOII_STACKTRACE_LIBRARY})
  target_sources(mhd_tests PRIVATE tests/test_amr_ratio_mhd.cpp tests/test_amr_simd.cpp tests/test_volume_mhd.cpp)
  add_executable(weno_tests tests/weno_reconstruction.cpp tests/weno_uniform.cpp
    tests/weno_amr.cpp tests/weno_mhd.cpp tests/weno_species.cpp)
  target_link_libraries(weno_tests PRIVATE amr_hydro amr_mhd ${OCTOII_STACKTRACE_LIBRARY})
  set(astro_test_targets dg_tests octoII_tests mhd_tests weno_tests)
  if(OCTOII_HELMHOLTZ)
    add_executable(astro_helmholtz_tests tests/test_helmholtz.cpp tests/test_saha.cpp)
    target_link_libraries(astro_helmholtz_tests PRIVATE astro_helmholtz HPX::hpx grid_io
      ${OCTOII_STACKTRACE_LIBRARY})
    list(APPEND astro_test_targets astro_helmholtz_tests)
  endif()
  foreach(target IN LISTS astro_test_targets)
    target_link_libraries(${target} PRIVATE dg_transforms GTest::gtest_main)
    target_compile_options(${target} PRIVATE
      $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
    target_link_options(${target} PRIVATE $<$<CONFIG:Debug>:-fsanitize=address,undefined>)
    gtest_discover_tests(${target} PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  endforeach()
endif()

# Standalone collocated hydro experiment. No modal transform library required.
add_executable(nodal_sod EXCLUDE_FROM_ALL benchmark/nodal_sod.cpp)
target_include_directories(nodal_sod PRIVATE include)
add_executable(nodal_bounds EXCLUDE_FROM_ALL benchmark/nodal_bounds.cpp)
target_include_directories(nodal_bounds PRIVATE include)
add_executable(nodal_bounds_cfl EXCLUDE_FROM_ALL benchmark/nodal_bounds_cfl.cpp)
target_include_directories(nodal_bounds_cfl PRIVATE include)
add_executable(nodal_ader_samples EXCLUDE_FROM_ALL benchmark/nodal_ader_samples.cpp)
target_include_directories(nodal_ader_samples PRIVATE include)
if(BUILD_TESTING)
  add_executable(nodal_tests tests/test_nodal_hydro.cpp tests/test_nodal_amr_transfer.cpp)
  target_include_directories(nodal_tests PRIVATE include src)
  target_link_libraries(nodal_tests PRIVATE GTest::gtest_main)
  gtest_discover_tests(nodal_tests DISCOVERY_MODE PRE_TEST)
endif()

foreach(target nodal_comparison modal_cfl)
  add_executable(${target} EXCLUDE_FROM_ALL benchmark/${target}.cpp)
  target_compile_options(${target} PRIVATE ${CXX_FLAGS})
  target_link_libraries(${target} PRIVATE dg_transforms HPX::hpx grid_io
    ${OCTOII_STACKTRACE_LIBRARY})
endforeach()

option(OCTOII_CUDA "Build optional CUDA solver kernels" OFF)
if(OCTOII_CUDA)
  include(src/cuda.cmake)
  include(src/mcfld/cuda.cmake)
  include(src/fld_cuda.cmake)
elseif(BUILD_TESTING)
  problem_test(McfldCudaUnavailable --run.problem=mcfld --mcfld.cuda=true)
  set_tests_properties(Problems.McfldCudaUnavailable PROPERTIES WILL_FAIL TRUE)
endif()

if(BUILD_TESTING)
  add_executable(check_physical_constants tests/check_physical_constants.cpp src/constants.cpp)
  target_link_libraries(check_physical_constants PRIVATE dg_transforms)
  add_test(NAME Physics.Constants COMMAND check_physical_constants)
  if(Python3_Interpreter_FOUND)
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/.git")
      add_test(NAME Physics.ConstantDuplicates COMMAND ${Python3_EXECUTABLE} -B
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_physical_constants.py)
    endif()
    # The generator compiles a helper outside CMake. Keep the toolchain's ABI
    # flags, in particular the long double format used on POWER.
    add_test(NAME Physics.ConstantBindings COMMAND ${CMAKE_COMMAND} -E env
      "CXX=\"${CMAKE_CXX_COMPILER}\" ${CMAKE_CXX_FLAGS}" ${Python3_EXECUTABLE} -B
      ${CMAKE_CURRENT_SOURCE_DIR}/tools/generate_physical_constants.py --check)
  endif()
  if(OCTOII_CUDA)
    add_executable(check_cuda_physical_constants tests/check_cuda_physical_constants.cu)
    target_include_directories(check_cuda_physical_constants PRIVATE include)
    set_target_properties(check_cuda_physical_constants PROPERTIES CUDA_STANDARD 20 CUDA_STANDARD_REQUIRED ON)
    add_test(NAME Physics.CudaConstants COMMAND check_cuda_physical_constants)
    set_tests_properties(Physics.CudaConstants PROPERTIES SKIP_RETURN_CODE 77 RESOURCE_LOCK gpu)
  endif()

  add_executable(check_floating_point tests/check_floating_point.cpp)
  target_link_libraries(check_floating_point PRIVATE dg_transforms)
  add_test(NAME Arithmetic.FloatingPoint COMMAND check_floating_point)
  if(CMAKE_EXPORT_COMPILE_COMMANDS AND CMAKE_GENERATOR MATCHES "Ninja|Makefiles")
    find_package(Python3 QUIET COMPONENTS Interpreter)
    if(Python3_Interpreter_FOUND)
      add_test(NAME Arithmetic.CompileOptions COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_floating_point_flags.py
        ${CMAKE_BINARY_DIR}/compile_commands.json "${CMAKE_CUDA_COMPILER_ID}")
    endif()
  endif()
endif()

include(src/grrad_parallel.cmake)

# Apply after declaring all targets, including those in project subdirectories.
include(src/floating_point.cmake)
