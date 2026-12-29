cmake_minimum_required(VERSION 3.20)
project(qb_mg_profile LANGUAGES CXX)
find_package(HPX 2 CONFIG REQUIRED)
find_package(Python3 COMPONENTS Interpreter REQUIRED)
get_filename_component(root "${CMAKE_CURRENT_SOURCE_DIR}/../../.." ABSOLUTE)
set(src "${root}/src")
set(outputs probe.cpp access.ipp faces.ipp channels.ipp level.ipp)
add_custom_command(OUTPUT ${outputs}
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/instrument.py
        ${src} ${CMAKE_CURRENT_BINARY_DIR}
    DEPENDS instrument.py ${src}/amr_poisson.cpp ${src}/amr_poisson_access.ipp
        ${src}/amr_poisson_isolated.ipp ${src}/amr_poisson_channels.ipp
        ${src}/amr_poisson_level.ipp
    VERBATIM)
add_executable(profile profile.cpp probe.cpp ${src}/amr_collectives.cpp
    ${src}/gravity_multipole.cpp)
target_compile_features(profile PRIVATE cxx_std_23)
target_compile_definitions(profile PRIVATE OCTOII_DISTRIBUTED_GRAVITY)
target_include_directories(profile PRIVATE ${root}/include ${src} ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_options(profile PRIVATE -O3 -march=native -fno-fast-math -ffp-contract=off)
target_link_libraries(profile PRIVATE HPX::hpx)
