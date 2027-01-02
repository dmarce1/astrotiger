cmake_minimum_required(VERSION 3.22)
project(rotating_grmhd_check LANGUAGES CXX)
include(CTest)
find_package(GTest 1.11 REQUIRED)
get_filename_component(root "${CMAKE_CURRENT_LIST_DIR}/../.." ABSOLUTE)
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
add_compile_options(-march=native -fno-fast-math -ffp-contract=off)
add_library(fo_ccz4 STATIC
  ${root}/src/fo_ccz4.cpp ${root}/src/rotating_star.cpp ${root}/src/tov.cpp
  ${root}/src/valencia.cpp ${root}/src/valencia_coupled.cpp ${root}/src/valencia_atmosphere.cpp
  ${root}/src/grmhd.cpp ${root}/src/grmhd_coupled.cpp ${root}/src/bsk24.cpp)
add_subdirectory("${root}/data/bsk24" bsk24_data)
target_link_libraries(fo_ccz4 PRIVATE bsk24_data)
target_include_directories(fo_ccz4 PUBLIC ${root}/include)
add_executable(rotating_star_regression ${root}/tests/test_rotating_star.cpp)
target_link_libraries(rotating_star_regression PRIVATE fo_ccz4 GTest::gtest_main)
add_test(NAME RotatingStar.Regression COMMAND rotating_star_regression)
include(${root}/cmake/rotating_grmhd.cmake)
