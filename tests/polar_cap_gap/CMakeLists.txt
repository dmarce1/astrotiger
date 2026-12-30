cmake_minimum_required(VERSION 3.20)
project(polar_cap_gap LANGUAGES CXX)
enable_testing()

add_library(polar_cap_gap STATIC ../../src/polar_cap_gap.cpp)
target_compile_features(polar_cap_gap PUBLIC cxx_std_23)
target_include_directories(polar_cap_gap PUBLIC ../../include)

foreach(name IN ITEMS example check)
    add_executable(polar_cap_${name} ${name}.cpp)
    target_link_libraries(polar_cap_${name} PRIVATE polar_cap_gap)
    add_test(NAME polar_cap_${name} COMMAND polar_cap_${name})
endforeach()
