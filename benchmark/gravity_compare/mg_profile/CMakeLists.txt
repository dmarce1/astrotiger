cmake_minimum_required(VERSION 3.20)
project(mg_profile LANGUAGES C CXX)

find_package(HPX 2 CONFIG REQUIRED)
find_package(Python3 COMPONENTS Interpreter REQUIRED)
get_filename_component(root "${CMAKE_CURRENT_SOURCE_DIR}/../../.." ABSOLUTE)
set(src "${root}/src")

set(REFERENCE_SRC "" CACHE PATH "Optional src directory extracted from 7ddecd55")
set(inputs)
if(REFERENCE_SRC)
    foreach(file amr_poisson.cpp amr_poisson_access.ipp amr_poisson_isolated.ipp amr_poisson_level.ipp)
        list(APPEND inputs "${REFERENCE_SRC}/${file}")
    endforeach()
endif()

add_custom_command(OUTPUT probe.cpp access.ipp faces.ipp amr_poisson_level.ipp
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/instrument.py
        ${root} ${CMAKE_CURRENT_BINARY_DIR} ${REFERENCE_SRC}
    DEPENDS instrument.py ${inputs}
    VERBATIM)

add_executable(mg_profile profile.cpp probe.cpp ${src}/amr_collectives.cpp
    ${src}/gravity_multipole.cpp)
target_compile_features(mg_profile PRIVATE cxx_std_23)
target_include_directories(mg_profile PRIVATE ${root}/include ${src} ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_definitions(mg_profile PRIVATE OCTOII_DISTRIBUTED_GRAVITY)
target_compile_options(mg_profile PRIVATE -O3 -march=native -fno-fast-math -ffp-contract=off)
target_link_libraries(mg_profile PRIVATE HPX::hpx)
