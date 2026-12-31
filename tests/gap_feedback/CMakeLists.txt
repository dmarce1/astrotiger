cmake_minimum_required(VERSION 3.20)
project(gap_feedback LANGUAGES CXX)
enable_testing()

add_library(gap_tube STATIC ../../src/polar_cap_gap.cpp)
target_compile_features(gap_tube PUBLIC cxx_std_23)
target_include_directories(gap_tube PUBLIC ../../include)

foreach(case IN ITEMS check pairs pilot cascade)
    add_executable(gap_feedback_${case} ${case}.cpp)
    target_link_libraries(gap_feedback_${case} PRIVATE gap_tube)
    add_test(NAME gap_feedback_${case} COMMAND gap_feedback_${case})
endforeach()
target_sources(gap_feedback_cascade PRIVATE
    ../../src/polar_cap_cascade.cpp
    ../../src/curvature_synchrotron.cpp
    ../../src/constants.cpp)
