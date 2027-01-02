cmake_minimum_required(VERSION 3.20)
project(pulsar_evolution LANGUAGES CXX)
enable_testing()

add_library(pulsar_sources STATIC
    ../../src/bsk24.cpp
    ../../src/constants.cpp
    ../../src/fo_ccz4.cpp
    ../../src/grmhd.cpp
    ../../src/grmhd_coupled.cpp
    ../../src/grrad.cpp
    ../../src/grrad_exchange.cpp
    ../../src/polar_cap_gap.cpp
    ../../src/rotating_star.cpp
    ../../src/tov.cpp
    ../../src/valencia.cpp
    ../../src/valencia_atmosphere.cpp
    ../../src/valencia_coupled.cpp)
add_subdirectory("${CMAKE_CURRENT_LIST_DIR}/../../data/bsk24" bsk24_data)
target_link_libraries(pulsar_sources PRIVATE bsk24_data)
target_include_directories(pulsar_sources PUBLIC ../../include)
target_compile_features(pulsar_sources PUBLIC cxx_std_23)

foreach(name IN ITEMS example check)
    add_executable(pulsar_${name} ${name}.cpp)
    target_link_libraries(pulsar_${name} PRIVATE pulsar_sources)
endforeach()

add_test(NAME pulsar_controls COMMAND pulsar_check)
add_test(NAME pulsar_aligned COMMAND pulsar_example aligned)
add_test(NAME pulsar_tilted COMMAND pulsar_example tilted)
add_test(NAME pulsar_wind COMMAND pulsar_example wind)
add_test(NAME pulsar_sources COMMAND pulsar_example sources)

add_executable(pulsar_heating heating.cpp)
target_link_libraries(pulsar_heating PRIVATE pulsar_sources)
add_test(NAME pulsar_heating COMMAND pulsar_heating)

add_executable(pulsar_current current.cpp)
target_link_libraries(pulsar_current PRIVATE pulsar_sources)
add_test(NAME pulsar_current COMMAND pulsar_current)

option(PULSAR_COUPLED "Build the stellar surface and kinetic feedback cases" ON)
if(PULSAR_COUPLED)
    target_sources(pulsar_sources PRIVATE
        ../../src/stellar_magnetosphere.cpp
        ../../src/polar_cap_cascade.cpp
        ../../src/curvature_synchrotron.cpp)
    foreach(name IN ITEMS feedback responding discharge)
        add_executable(pulsar_${name} ${name}.cpp)
        target_link_libraries(pulsar_${name} PRIVATE pulsar_sources)
        add_test(NAME pulsar_${name} COMMAND pulsar_${name})
    endforeach()
    add_test(NAME pulsar_radial COMMAND pulsar_responding radial)
    add_test(NAME pulsar_reaction COMMAND pulsar_responding reaction)
endif()
