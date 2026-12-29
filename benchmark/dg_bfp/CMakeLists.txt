cmake_minimum_required(VERSION 3.20)
project(octoII_dg_bfp LANGUAGES CXX)

# An opt-in CPU experiment. No change to the solver or its build flags.
set(root "${CMAKE_CURRENT_SOURCE_DIR}/../..")
if(NOT EXISTS "${root}/third_party/bfp/include/bfp/bfp.hpp")
  message(FATAL_ERROR "Run git submodule update --init -- third_party/bfp from the OctoII root")
endif()
find_path(BOOST_HEADERS boost/multiprecision/cpp_int.hpp REQUIRED)
add_executable(dg_bfp benchmark.cpp)
add_executable(dg_bfp_test test.cpp)
foreach(target IN ITEMS dg_bfp dg_bfp_test)
  target_compile_features(${target} PRIVATE cxx_std_23)
  target_include_directories(${target} PRIVATE "${root}/include"
    "${root}/third_party/bfp/include" "${BOOST_HEADERS}")
  target_compile_options(${target} PRIVATE -march=native -fno-fast-math -ffp-contract=off)
endforeach()

enable_testing()
add_test(NAME fused_dot COMMAND dg_bfp_test)
add_test(NAME dg_volume COMMAND dg_bfp)
