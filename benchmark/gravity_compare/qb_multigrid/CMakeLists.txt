cmake_minimum_required(VERSION 3.20)
project(gravity_qb LANGUAGES C CXX)

find_package(HPX 2 CONFIG REQUIRED)
get_filename_component(root "${CMAKE_CURRENT_SOURCE_DIR}/../../.." ABSOLUTE)
set(BUILD_TESTS OFF)
set(BUILD_SHARED_LIBS OFF)
set(ENABLE_HPX ON)
set(DISABLE_FORTRAN ON)
add_subdirectory("${root}/hpxfft" hpxfft EXCLUDE_FROM_ALL)

set(src "${root}/src")
add_compile_options(-O3 -march=native -fno-fast-math -ffp-contract=off)
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
include_directories("${root}/include" "${src}")
add_library(fields STATIC ${src}/amr_collectives.cpp ${src}/gravity_multipole.cpp
    ${src}/gravity_fft_distributed.cpp)
target_link_libraries(fields PUBLIC HPX::hpx FFTW3::fftw3_hpx)
target_compile_definitions(fields PUBLIC OCTOII_DISTRIBUTED_GRAVITY OCTOII_GRAVITY_FFTW)
add_library(slab STATIC ${src}/amr_poisson.cpp)
target_link_libraries(slab PUBLIC fields patch_work)
add_executable(compare compare.cpp)
target_link_libraries(compare PRIVATE slab)

# Optional unmodified pre-change source directory for matched control runs.
if(REFERENCE_SRC)
    add_executable(before compare.cpp "${REFERENCE_SRC}/amr_poisson.cpp")
    target_compile_definitions(before PRIVATE REFERENCE_MG)
    target_link_libraries(before PRIVATE fields)
endif()

# Check both feature configurations against the same reference as the main build.
add_library(serial STATIC EXCLUDE_FROM_ALL ${src}/gravity.cpp ${src}/gravity_fmm.cpp
    ${src}/gravity_fft.cpp ${src}/gravity_james.cpp)
target_link_libraries(serial PUBLIC fields)
target_compile_definitions(serial PUBLIC OCTOII_JAMES)
add_executable(gravity_checks EXCLUDE_FROM_ALL ${root}/tests/test_gravity_distributed.cpp
    ${src}/gravity_run.cpp ${src}/constants.cpp)
target_link_libraries(gravity_checks PRIVATE slab serial)
add_library(patch_work STATIC EXCLUDE_FROM_ALL ${src}/amr_parallel.cpp)
target_link_libraries(patch_work PUBLIC HPX::hpx)
add_executable(slab_checks EXCLUDE_FROM_ALL ${root}/tests/check_amr_slabs.cpp)
target_link_libraries(slab_checks PRIVATE slab serial patch_work)
add_executable(periodic_checks EXCLUDE_FROM_ALL ${root}/tests/check_amr_slabs.cpp
    ${src}/amr_poisson.cpp ${src}/amr_collectives.cpp ${src}/gravity.cpp
    ${src}/gravity_fmm.cpp ${src}/gravity_multipole.cpp)
target_link_libraries(periodic_checks PRIVATE patch_work)
