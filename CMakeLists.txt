cmake_minimum_required(VERSION 3.18)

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
  src/constants.cpp
  src/options.cpp
  src/util.cpp
  src/radiation.cpp
)

set(astrotiger_header
   include/box.hpp
   include/constants.hpp
   include/container_arithmetic.hpp
   include/definitions.hpp
   include/euler_state.hpp
   include/face.hpp
   include/hdf5.hpp
   include/hyper_subgrid.hpp
   include/indent.hpp
   include/matrix.hpp
   include/octogrid.hpp
   include/options.hpp
   include/radiation.hpp
   include/radiation_state.hpp
   include/real.hpp
   include/runge_kutta.hpp
   include/simd.hpp
   include/sod_shock_tube.hpp
   include/symbolic.hpp
   include/util.hpp
)


# ------------------------------------------------------------------------------
# CODEGEN
# ------------------------------------------------------------------------------
add_executable(dg_codegen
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

target_compile_options(dg_codegen PUBLIC
  $<$<CONFIG:Debug>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -march=native -O0 -g -fno-omit-frame-pointer>>
  $<$<CONFIG:Release>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -march=native -O2>>
  $<$<CONFIG:Profile>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -g -pg -march=native -O2 -DNDEBUG>>
)

target_link_options(dg_codegen PUBLIC
  $<$<CONFIG:Debug>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -march=native -rdynamic>>
  $<$<CONFIG:Release>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -march=native>>
  $<$<CONFIG:Profile>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -pg -march=native>>
)

# ------------------------------------------------------------------------------
# GENERATED CODE
# ------------------------------------------------------------------------------
set(GENERATED_SOURCE_DIR ${CMAKE_BINARY_DIR}/generated_source)
file(MAKE_DIRECTORY ${GENERATED_SOURCE_DIR})
set(GENERATED_DG_TRANSFORMS "${GENERATED_SOURCE_DIR}/dg_transforms.hpp")

add_custom_command(
  OUTPUT  "${GENERATED_DG_TRANSFORMS}"
  COMMAND "${CMAKE_COMMAND}" -E make_directory "${GENERATED_SOURCE_DIR}"
  COMMAND dg_codegen --output-dir "${GENERATED_SOURCE_DIR}"
  DEPENDS dg_codegen
  COMMENT "Running codegen → ${GENERATED_SOURCE_DIR}"
  VERBATIM
)

add_custom_target(generate_code
  DEPENDS "${GENERATED_DG_TRANSFORMS}"
)

add_executable(box_benchmark EXCLUDE_FROM_ALL benchmark/box_benchmark.cpp)
target_compile_options(box_benchmark PRIVATE ${CXX_FLAGS})

add_executable(dg_benchmark EXCLUDE_FROM_ALL benchmark/dg_benchmark.cpp)
add_dependencies(dg_benchmark generate_code)
target_include_directories(dg_benchmark PRIVATE include ${GENERATED_SOURCE_DIR})
target_compile_options(dg_benchmark PRIVATE ${CXX_FLAGS})
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 15)
  # All four types share this translation unit. GCC 13 otherwise outlines SIMD FMAs.
  target_compile_options(dg_benchmark PRIVATE --param=inline-unit-growth=400)
endif()

add_executable(subgrid_benchmark EXCLUDE_FROM_ALL benchmark/subgrid_benchmark.cpp src/util.cpp)
add_dependencies(subgrid_benchmark generate_code)
target_include_directories(subgrid_benchmark PRIVATE include ${GENERATED_SOURCE_DIR})
target_compile_options(subgrid_benchmark PRIVATE ${CXX_FLAGS})
target_link_libraries(subgrid_benchmark PRIVATE HPX::hpx HDF5::HDF5 ${ASTROTIGER_STACKTRACE_LIBRARY})

# ------------------------------------------------------------------------------
# ASTROTIGER EXECUTABLE
# ------------------------------------------------------------------------------
add_hpx_executable(
  astrotiger
  DEPENDENCIES
    HDF5::HDF5
    ${ASTROTIGER_STACKTRACE_LIBRARY}
  SOURCES
    ${astrotiger_src}
  HEADERS
    ${astrotiger_header}
)

add_dependencies(astrotiger generate_code)

target_include_directories(astrotiger
  PUBLIC
    ${PROJECT_SOURCE_DIR}/include
    ${GENERATED_SOURCE_DIR}
)


target_compile_options(astrotiger PUBLIC
  $<$<CONFIG:Release>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -O3>>
  $<$<CONFIG:Debug>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -O0 -g -fno-omit-frame-pointer -fsanitize=address>>
  $<$<CONFIG:Profile>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -g -pg -O2 -DNDEBUG>>
)

target_link_options(astrotiger PUBLIC
  $<$<CONFIG:Debug>:$<$<COMPILE_LANGUAGE:CXX>:${CXX_FLAGS} -rdynamic -fsanitize=address>>
)


if(BUILD_TESTING)
  add_executable(dg_tests
    tests/test_dg.cpp
    tests/test_dg_basis.cpp
    tests/test_dg_lobatto.cpp
  )
  target_compile_options(dg_tests PRIVATE -march=native -ffp-contract=off)
  add_executable(astrotiger_tests
    tests/test_box.cpp
    tests/test_indices.cpp
    tests/test_grid.cpp
    tests/test_subgrid.cpp
    tests/test_physics.cpp
    src/radiation.cpp
    src/constants.cpp
  )
  target_compile_options(astrotiger_tests PRIVATE -march=native)
  target_link_libraries(astrotiger_tests PRIVATE HPX::hpx HDF5::HDF5 ${ASTROTIGER_STACKTRACE_LIBRARY})
  foreach(target dg_tests astrotiger_tests)
    add_dependencies(${target} generate_code)
    target_include_directories(${target} PRIVATE include ${GENERATED_SOURCE_DIR})
    target_link_libraries(${target} PRIVATE GTest::gtest_main)
    target_compile_options(${target} PRIVATE
      $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
    target_link_options(${target} PRIVATE $<$<CONFIG:Debug>:-fsanitize=address,undefined>)
    gtest_discover_tests(${target} PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  endforeach()
endif()
