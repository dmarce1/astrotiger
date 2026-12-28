cmake_minimum_required(VERSION 3.20)
project(mg_profile LANGUAGES C CXX)

find_package(HPX 2 CONFIG REQUIRED)
find_package(Python3 COMPONENTS Interpreter REQUIRED)
get_filename_component(root "${CMAKE_CURRENT_SOURCE_DIR}/../../.." ABSOLUTE)
set(src "${root}/src")

add_custom_command(OUTPUT probe.cpp access.ipp faces.ipp
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/instrument.py
        ${root} ${CMAKE_CURRENT_BINARY_DIR}
    DEPENDS instrument.py ${src}/amr_poisson.cpp ${src}/amr_poisson_access.ipp
        ${src}/amr_poisson_isolated.ipp
    VERBATIM)

add_executable(mg_profile profile.cpp probe.cpp ${src}/amr_collectives.cpp
    ${src}/gravity_multipole.cpp)
target_compile_features(mg_profile PRIVATE cxx_std_23)
target_include_directories(mg_profile PRIVATE ${root}/include ${src} ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_definitions(mg_profile PRIVATE OCTOII_DISTRIBUTED_GRAVITY)
target_compile_options(mg_profile PRIVATE -O3 -march=native -fno-fast-math -ffp-contract=off)
target_link_libraries(mg_profile PRIVATE HPX::hpx)
