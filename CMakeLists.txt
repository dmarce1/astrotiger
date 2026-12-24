cmake_minimum_required(VERSION 3.18)

option(CMAKE_EXPORT_COMPILE_COMMANDS "Generate the compilation database for C++ editors" ON)
project(astrotiger LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ------------------------------------------------------------------------------
# FLAGS
# ------------------------------------------------------------------------------
set(ALL_FLAGS -std=c++23 -Wall -Wno-comma-subscript -I${PROJECT_SOURCE_DIR}/include)
set(CXX_FLAGS  ${ALL_FLAGS} -march=native)

# ------------------------------------------------------------------------------
# DEPENDENCIES
# ------------------------------------------------------------------------------
find_package(HDF5 REQUIRED COMPONENTS C CXX)
find_path(SILO_INCLUDE_DIR silo.h REQUIRED)
find_library(SILO_LIBRARY NAMES siloh5 silo REQUIRED)
add_library(grid_io INTERFACE)
target_include_directories(grid_io INTERFACE ${SILO_INCLUDE_DIR})
target_link_libraries(grid_io INTERFACE HDF5::HDF5 ${SILO_LIBRARY})
# CUDA-enabled HPX packages enable the CUDA language during discovery.
list(APPEND CMAKE_SYSTEM_PROGRAM_PATH "/usr/local/cuda/bin")
if(NOT DEFINED CMAKE_CUDA_STANDARD)
  set(CMAKE_CUDA_STANDARD 20)
endif()
find_package(HPX CONFIG REQUIRED PATHS "$ENV{HOME}/local/hpx/${CMAKE_BUILD_TYPE}")
find_library(ASTROTIGER_STACKTRACE_LIBRARY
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
set(astrotiger_src
  src/main.cpp
  src/problems.cpp
  src/hydro_run.cpp
  src/gravity_run.cpp
  src/radiation_run.cpp
  src/gaussian_pulse.cpp
  src/constants.cpp
  src/options.cpp
  src/util.cpp
  src/opacities.cpp
  src/radiation.cpp
  src/random.cpp
)

set(astrotiger_header
   include/box.hpp
   include/checkpoint.hpp
   include/constants.hpp
   include/container_arithmetic.hpp
   include/definitions.hpp
   include/dg/dg_declarations.hpp
   include/dg/dg_layout.hpp
   include/dg/dg_m1.hpp
   include/dg/dg_m1_kernels.hpp
   include/dg/dg_tables.hpp
   include/dg/dg_transforms.hpp
   include/eigenvalues.hpp
   include/euler_state.hpp
   include/face.hpp
   include/hyper_subgrid.hpp
   include/indent.hpp
   include/matrix.hpp
   include/octogrid.hpp
   include/opacities.hpp
   include/options.hpp
   include/radiation.hpp
   include/radiation_state.hpp
   include/random.hpp
   include/real.hpp
   include/riemann_solver.hpp
   include/runge_kutta.hpp
   include/silo_output.hpp
   include/simd.hpp
   include/sod_shock_tube.hpp
   include/symbolic.hpp
   include/util.hpp
)


# ------------------------------------------------------------------------------
# CODEGEN
# ------------------------------------------------------------------------------
add_executable(dg_codegen EXCLUDE_FROM_ALL
  src/codegen.cpp
  src/util.cpp
  include/definitions.hpp
  include/indent.hpp
  include/util.hpp
)

set_target_properties(dg_codegen PROPERTIES OUTPUT_NAME codegen)

target_include_directories(dg_codegen PRIVATE
  ${PROJECT_SOURCE_DIR}/include
)

target_link_libraries(dg_codegen PUBLIC
  ${ASTROTIGER_STACKTRACE_LIBRARY}
)

target_compile_options(dg_codegen PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-O0 -g -fno-omit-frame-pointer>
  $<$<CONFIG:Release>:-O2>
  $<$<CONFIG:Profile>:-g -pg -O2 -DNDEBUG>
)

target_link_options(dg_codegen PUBLIC
  $<$<CONFIG:Debug>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -march=native -rdynamic>>
  $<$<CONFIG:Release>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -march=native>>
  $<$<CONFIG:Profile>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -pg -march=native>>
)

# ------------------------------------------------------------------------------
# COMPILED DG TRANSFORMS
# ------------------------------------------------------------------------------
add_custom_target(generate_code
  COMMAND dg_codegen --output-dir "${PROJECT_SOURCE_DIR}"
  DEPENDS dg_codegen
  COMMENT "Regenerating DG tables and kernels in include/dg and src/dg"
  VERBATIM
)

set(dg_sources)
foreach(type float double simd_float simd_double)
  set(minimum_source "${PROJECT_SOURCE_DIR}/src/dg/dg_${type}_minimum.cpp")
  list(APPEND dg_sources "${minimum_source}")
  if(type MATCHES "^simd_" AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU"
      AND CMAKE_SYSTEM_PROCESSOR STREQUAL "x86_64")
    # Keep native AVX-512 packs intact when lowering the minimum kernel's FMAs.
    set_source_files_properties("${minimum_source}" PROPERTIES COMPILE_OPTIONS -mprefer-vector-width=512)
  endif()
  foreach(order RANGE 1 4)
    list(APPEND dg_sources "${PROJECT_SOURCE_DIR}/src/dg/dg_${type}_${order}.cpp")
  endforeach()
endforeach()

set(missing_sources)
set(dg_headers
  "${PROJECT_SOURCE_DIR}/include/dg/dg_declarations.hpp"
  "${PROJECT_SOURCE_DIR}/include/dg/dg_m1_kernels.hpp"
  "${PROJECT_SOURCE_DIR}/include/dg/dg_tables.hpp")
foreach(file IN LISTS dg_sources dg_headers)
  if(NOT EXISTS "${file}")
    list(APPEND missing_sources "${file}")
  endif()
endforeach()
if(missing_sources)
  add_custom_command(OUTPUT ${missing_sources}
    COMMAND dg_codegen --output-dir "${PROJECT_SOURCE_DIR}"
    DEPENDS dg_codegen
    COMMENT "Generating DG variants for the native SIMD widths"
    VERBATIM
  )
endif()

add_library(dg_transforms STATIC ${dg_sources} ${dg_headers})
target_include_directories(dg_transforms PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_compile_options(dg_transforms PUBLIC -march=native
  PRIVATE -Wall -ffp-contract=off -ffunction-sections -fdata-sections
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>
  $<$<CONFIG:Profile>:-g -pg -O2 -DNDEBUG>)
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 15)
  # GCC 13 otherwise outlines SIMD FMAs in large translation units.
  target_compile_options(dg_transforms PRIVATE --param=inline-unit-growth=400)
endif()
# Discard unused dimensions, operators and rules within each linked object.
target_link_options(dg_transforms INTERFACE
  $<$<PLATFORM_ID:Linux>:LINKER:--gc-sections>
  $<$<CONFIG:Debug>:-fsanitize=address,undefined>
)

add_executable(box_benchmark EXCLUDE_FROM_ALL benchmark/box_benchmark.cpp)
target_compile_options(box_benchmark PRIVATE ${CXX_FLAGS})

add_executable(dg_benchmark EXCLUDE_FROM_ALL benchmark/dg_benchmark.cpp)
target_link_libraries(dg_benchmark PRIVATE dg_transforms)
target_compile_options(dg_benchmark PRIVATE ${CXX_FLAGS})

add_executable(bernstein_minimum_benchmark EXCLUDE_FROM_ALL benchmark/bernstein_minimum.cpp)
target_link_libraries(bernstein_minimum_benchmark PRIVATE dg_transforms)
target_compile_options(bernstein_minimum_benchmark PRIVATE -ffp-contract=off)

add_executable(m1_theta_benchmark EXCLUDE_FROM_ALL benchmark/m1_theta.cpp)
target_include_directories(m1_theta_benchmark PRIVATE tests)
target_link_libraries(m1_theta_benchmark PRIVATE dg_transforms)
target_compile_options(m1_theta_benchmark PRIVATE -ffp-contract=off)

add_executable(dg_constants_benchmark EXCLUDE_FROM_ALL benchmark/dg_constants.cpp)
target_link_libraries(dg_constants_benchmark PRIVATE dg_transforms)
target_compile_options(dg_constants_benchmark PRIVATE -ffp-contract=off -ffunction-sections -fdata-sections)

add_executable(subgrid_benchmark EXCLUDE_FROM_ALL benchmark/subgrid_benchmark.cpp src/util.cpp)
target_compile_options(subgrid_benchmark PRIVATE ${CXX_FLAGS})
target_link_libraries(subgrid_benchmark PRIVATE dg_transforms HPX::hpx grid_io ${ASTROTIGER_STACKTRACE_LIBRARY})

add_executable(radiation_diffusion benchmark/radiation_diffusion.cpp)
target_compile_options(radiation_diffusion PRIVATE ${CXX_FLAGS})
target_link_libraries(radiation_diffusion PRIVATE dg_transforms HPX::hpx grid_io ${ASTROTIGER_STACKTRACE_LIBRARY})

option(ASTROTIGER_BUILD_MMS "Build the periodic manufactured solution study" ON)
find_package(PkgConfig QUIET)
if(PkgConfig_FOUND)
  pkg_check_modules(FFTW3 QUIET IMPORTED_TARGET fftw3)
endif()
option(ASTROTIGER_JAMES "Enable James isolated gravity boundaries with FFTW3" ${FFTW3_FOUND})
if((ASTROTIGER_BUILD_MMS OR ASTROTIGER_JAMES) AND NOT TARGET PkgConfig::FFTW3)
  message(FATAL_ERROR "MMS and James gravity require FFTW3 via pkg-config. Disable both for a build without FFTW3.")
endif()

add_library(gravity STATIC src/gravity.cpp src/gravity_multipole.cpp)
target_include_directories(gravity PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_compile_options(gravity PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
target_link_options(gravity INTERFACE $<$<CONFIG:Debug>:-fsanitize=address,undefined>)
if(ASTROTIGER_JAMES)
  target_sources(gravity PRIVATE src/gravity_james.cpp)
  target_compile_definitions(gravity PUBLIC ASTROTIGER_JAMES)
  target_link_libraries(gravity PRIVATE PkgConfig::FFTW3)
endif()

if(ASTROTIGER_BUILD_MMS)
  add_library(mms_problem STATIC src/mms_profile.cpp src/mms_problem.cpp)
  target_compile_options(mms_problem PRIVATE ${CXX_FLAGS})
  target_link_libraries(mms_problem PRIVATE PkgConfig::FFTW3)
  add_executable(mms_convergence benchmark/mms_convergence.cpp
    src/radiation.cpp src/random.cpp src/constants.cpp)
  target_link_libraries(mms_convergence PRIVATE mms_problem dg_transforms HPX::hpx
    grid_io ${ASTROTIGER_STACKTRACE_LIBRARY})
  foreach(order RANGE 1 4)
    add_library(mms_order_${order} OBJECT src/mms_run.cpp)
    target_compile_definitions(mms_order_${order} PRIVATE MMS_ORDER=${order})
    target_link_libraries(mms_order_${order} PRIVATE dg_transforms HPX::hpx grid_io)
    target_link_libraries(mms_convergence PRIVATE mms_order_${order})
  endforeach()
endif()

# ------------------------------------------------------------------------------
# ASTROTIGER EXECUTABLE
# ------------------------------------------------------------------------------
add_hpx_executable(
  astrotiger
  DEPENDENCIES
    dg_transforms
    gravity
    grid_io
    ${ASTROTIGER_STACKTRACE_LIBRARY}
  SOURCES
    ${astrotiger_src}
  HEADERS
    ${astrotiger_header}
)

if(ASTROTIGER_BUILD_MMS)
  set_source_files_properties(src/problems.cpp PROPERTIES COMPILE_DEFINITIONS ASTROTIGER_BUILD_MMS)
  target_link_libraries(astrotiger PRIVATE mms_problem)
  foreach(order RANGE 1 4)
    target_link_libraries(astrotiger PRIVATE mms_order_${order})
  endforeach()
endif()

target_compile_options(astrotiger PUBLIC
  $<$<CONFIG:Release>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -O3>>
  $<$<CONFIG:Debug>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -O0 -g -fno-omit-frame-pointer -fsanitize=address>>
  $<$<CONFIG:Profile>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -g -pg -O2 -DNDEBUG>>
)

target_link_options(astrotiger PUBLIC
  $<$<CONFIG:Debug>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -rdynamic -fsanitize=address>>
)


if(BUILD_TESTING)
  function(problem_test name)
    add_test(NAME Problems.${name}
      COMMAND astrotiger --hpx:threads=1 --hpx:bind=none --no-output ${ARGN})
    set_tests_properties(Problems.${name} PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  endfunction()
  problem_test(List --list-problems)
  set_tests_properties(Problems.List PROPERTIES PASS_REGULAR_EXPRESSION "gaussian_pulse")
  problem_test(Unknown --problem=nonexistent)
  problem_test(InvalidTime --problem=sod --final-time=-1)
  set_tests_properties(Problems.Unknown Problems.InvalidTime PROPERTIES WILL_FAIL TRUE)
  problem_test(Default --final-time=0.001)
  set_tests_properties(Problems.Default PROPERTIES PASS_REGULAR_EXPRESSION "problem=sod")
  problem_test(Gravity --problem=gravity --gridLength=16)
  problem_test(GravityPeriodic --problem=gravity --mode=periodic --order=4 --gridLength=16)
  if(ASTROTIGER_JAMES)
    problem_test(GravityJames --problem=gravity --mode=james --order=4 --gridLength=16)
    set_tests_properties(Problems.GravityJames PROPERTIES PASS_REGULAR_EXPRESSION "screening_cycles=[1-9]")
  endif()
  problem_test(Sedov --problem=sedov)
  problem_test(KelvinHelmholtz --problem=kelvin-helmholtz --final-time=0.005)
  problem_test(Gresho --problem=gresho --final-time=0.005)
  problem_test(Front --problem=radiation-front)
  problem_test(GaussianM1 --problem=gaussian_pulse_m1 --final-time=1)
  problem_test(Diffusion --problem=radiation_diffusion)
  if(ASTROTIGER_BUILD_MMS)
    foreach(mode hydro radiation coupled)
      problem_test(Mms_${mode} --problem=mms --mode=${mode} --order=2 --gridLength=8)
    endforeach()
  else()
    problem_test(DisabledMms --problem=mms)
    set_tests_properties(Problems.DisabledMms PROPERTIES WILL_FAIL TRUE)
  endif()
  add_test(NAME Problems.Profiles COMMAND ${CMAKE_COMMAND}
    -Ddriver=$<TARGET_FILE:astrotiger> -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_profiles.cmake)
  set_tests_properties(Problems.Profiles PROPERTIES ENVIRONMENT "APEX_DISABLE=1")

  add_test(NAME Radiation.ThickDiffusion
    COMMAND radiation_diffusion --quick --hpx:bind=none)
  set_tests_properties(Radiation.ThickDiffusion PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  add_executable(gravity_tests tests/test_gravity.cpp)
  target_link_libraries(gravity_tests PRIVATE gravity GTest::gtest_main)
  target_compile_options(gravity_tests PRIVATE
    $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
  gtest_discover_tests(gravity_tests)
  add_executable(dg_tests
    tests/test_dg.cpp
    tests/test_dg_basis.cpp
    tests/test_dg_lobatto.cpp
    tests/test_dg_m1.cpp
  )
  target_compile_options(dg_tests PRIVATE -ffp-contract=off)
  add_executable(astrotiger_tests
    tests/test_box.cpp
    tests/test_indices.cpp
    tests/test_grid.cpp
    tests/test_hydro_problems.cpp
    tests/test_gaussian_pulse.cpp
    tests/test_radiation_problems.cpp
    src/gaussian_pulse.cpp
    tests/test_subgrid.cpp
    tests/test_physics.cpp
    tests/test_opacities.cpp
    src/opacities.cpp
    src/radiation.cpp
    src/random.cpp
    src/constants.cpp
  )
  target_link_libraries(astrotiger_tests PRIVATE gravity HPX::hpx grid_io ${ASTROTIGER_STACKTRACE_LIBRARY})
  if(ASTROTIGER_BUILD_MMS)
    target_sources(astrotiger_tests PRIVATE tests/test_mms.cpp tests/test_imex.cpp)
    target_link_libraries(astrotiger_tests PRIVATE mms_problem)
    add_test(NAME Mms.FirstOrderCoupledRefinement
      COMMAND mms_convergence --mode=coupled --order=1 --max-width=16 --check --hpx:bind=none)
    add_test(NAME Mms.SecondOrderRefinement
      COMMAND mms_convergence --order=2 --max-width=16 --check --hpx:bind=none)
    set_tests_properties(Mms.FirstOrderCoupledRefinement Mms.SecondOrderRefinement
      PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  endif()
  foreach(target dg_tests astrotiger_tests)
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
  add_executable(nodal_tests tests/test_nodal_hydro.cpp)
  target_include_directories(nodal_tests PRIVATE include)
  target_link_libraries(nodal_tests PRIVATE GTest::gtest_main)
  # Compare scalar and vector arithmetic without compiler-dependent fusion.
  target_compile_options(nodal_tests PRIVATE
    $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-ffp-contract=off>)
  gtest_discover_tests(nodal_tests DISCOVERY_MODE PRE_TEST)
endif()

foreach(target nodal_comparison modal_cfl)
  add_executable(${target} EXCLUDE_FROM_ALL benchmark/${target}.cpp)
  target_compile_options(${target} PRIVATE ${CXX_FLAGS})
  target_link_libraries(${target} PRIVATE dg_transforms HPX::hpx grid_io
    ${ASTROTIGER_STACKTRACE_LIBRARY})
endforeach()
