cmake_minimum_required(VERSION 3.20)
project(polar_cap_cascade LANGUAGES CXX)
enable_testing()

add_library(polar_cap_cascade STATIC
    ../../src/polar_cap_cascade.cpp
    ../../src/polar_cap_gap.cpp
    ../../src/curvature_synchrotron.cpp
    ../../src/constants.cpp)
target_compile_features(polar_cap_cascade PUBLIC cxx_std_23)
target_include_directories(polar_cap_cascade PUBLIC ../../include)

foreach(name IN ITEMS example check)
    add_executable(cascade_${name} ${name}.cpp)
    target_link_libraries(cascade_${name} PRIVATE polar_cap_cascade)
    add_test(NAME cascade_${name} COMMAND cascade_${name})
endforeach()
