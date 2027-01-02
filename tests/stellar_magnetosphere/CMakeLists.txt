cmake_minimum_required(VERSION 3.20)
project(stellar_magnetosphere LANGUAGES CXX)
enable_testing()
find_package(GTest REQUIRED)

set(root "${CMAKE_CURRENT_LIST_DIR}/../..")
add_library(stellar_surface STATIC
  ${root}/src/stellar_magnetosphere.cpp
  ${root}/src/grmhd.cpp ${root}/src/valencia.cpp ${root}/src/fo_ccz4.cpp
  ${root}/src/bsk24.cpp ${root}/src/tov.cpp ${root}/src/rotating_star.cpp)
add_subdirectory("${root}/data/bsk24" bsk24_data)
target_link_libraries(stellar_surface PRIVATE bsk24_data)
target_include_directories(stellar_surface PUBLIC ${root}/include)
target_compile_features(stellar_surface PUBLIC cxx_std_23)
target_compile_options(stellar_surface PUBLIC -fno-fast-math -ffp-contract=off)

add_executable(stellar_magnetosphere example.cpp)
target_link_libraries(stellar_magnetosphere PRIVATE stellar_surface)
add_executable(check_surface check.cpp ../test_ffe_gr.cpp ../test_ffe.cpp)
target_link_libraries(check_surface PRIVATE stellar_surface GTest::gtest_main)
add_test(NAME Stellar.Surface COMMAND check_surface --gtest_filter=Surface.*)
add_test(NAME Stellar.FFE COMMAND check_surface --gtest_filter=-Surface.*)
add_test(NAME Stellar.Wind COMMAND stellar_magnetosphere wind live)
add_test(NAME Stellar.Prescribed COMMAND stellar_magnetosphere dipole prescribed)
add_test(NAME Stellar.Tilt COMMAND stellar_magnetosphere tilted live)
add_test(NAME Stellar.Equilibrium COMMAND stellar_magnetosphere magnetic live)
