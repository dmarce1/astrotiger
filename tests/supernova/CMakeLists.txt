cmake_minimum_required(VERSION 3.25)
project(OctoIITracerTest LANGUAGES CXX)
get_filename_component(root "${CMAKE_CURRENT_SOURCE_DIR}/../.." ABSOLUTE)
find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter)
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(OCTOII_NUCLEAR_NETWORK aprox13)
set(OCTOII_HELMHOLTZ ON)
set(BUILD_TESTING OFF)
find_path(MATHLIB_INCLUDE_DIR mathlib/physics/periodic_table.hpp
    HINTS "${root}/../mathlib/include" REQUIRED)
add_compile_definitions(OCTOII_NUCLEAR OCTOII_REACTIVE_HYDRO OCTOII_HELMHOLTZ)
add_subdirectory("${root}/third_party/helmholtz" helmholtz EXCLUDE_FROM_ALL)
add_library(chemistry STATIC "${root}/src/chemistry.cpp")
target_include_directories(chemistry PUBLIC "${root}/include" PRIVATE "${MATHLIB_INCLUDE_DIR}")
add_subdirectory("${root}/src/nuclear" nuclear EXCLUDE_FROM_ALL)
add_executable(check_supernova "${root}/tests/check_supernova.cpp"
    "${root}/src/helmholtz_eos.cpp" "${root}/src/saha.cpp")
target_compile_options(check_supernova PRIVATE -Wall -Wextra -Wpedantic -ffp-contract=off)
target_link_libraries(check_supernova PRIVATE astro_nuclear helmholtz::helmholtz)

# The production subdirectory owns the exact Microphysics and AMReX pins.
include(FetchContent)
FetchContent_GetProperties(microphysics SOURCE_DIR microphysics_dir)
enable_testing()
add_test(NAME Supernova.Pipeline COMMAND "${Python3_EXECUTABLE}" -B
    "${root}/tests/check_supernova.py" $<TARGET_FILE:check_supernova> -v)
foreach(part IN ITEMS network transport artis)
    add_test(NAME Supernova.${part} COMMAND "${Python3_EXECUTABLE}" -B
        "${root}/tests/check_supernova_${part}.py" -v)
endforeach()
set_tests_properties(Supernova.Pipeline Supernova.network Supernova.transport Supernova.artis
    PROPERTIES ENVIRONMENT
    "OCTOII_MICROPHYSICS=${microphysics_dir};OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1;MKL_NUM_THREADS=1")
