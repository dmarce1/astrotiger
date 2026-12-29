cmake_minimum_required(VERSION 3.20)
project(gravity_worker_profile LANGUAGES C CXX)

find_package(HPX 2 CONFIG REQUIRED)
find_package(Python3 COMPONENTS Interpreter REQUIRED)
set(bench "${CMAKE_CURRENT_SOURCE_DIR}/../qb_multigrid")
get_filename_component(root "${bench}/../../.." ABSOLUTE)
set(src "${root}/src")
set(BUILD_TESTS OFF)
set(BUILD_SHARED_LIBS OFF)
set(ENABLE_HPX ON)
set(DISABLE_FORTRAN ON)
add_subdirectory("${root}/hpxfft" hpxfft EXCLUDE_FROM_ALL)
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
add_compile_options(-O3 -march=native -fno-fast-math -ffp-contract=off)
include_directories("${root}/include" "${src}" "${bench}" "${CMAKE_CURRENT_SOURCE_DIR}")
add_library(fields STATIC ${src}/amr_collectives.cpp ${src}/gravity_multipole.cpp
    ${src}/gravity_fft_distributed.cpp)
target_compile_definitions(fields PUBLIC OCTOII_DISTRIBUTED_GRAVITY OCTOII_GRAVITY_FFTW)
target_link_libraries(fields PUBLIC HPX::hpx FFTW3::fftw3_hpx)
add_library(patch_work STATIC ${src}/amr_parallel.cpp)
target_link_libraries(patch_work PUBLIC HPX::hpx)
add_library(slab STATIC ${src}/amr_poisson.cpp)
target_link_libraries(slab PUBLIC fields patch_work)

set(inputs "${src}/amr_poisson.cpp")
foreach(part IN ITEMS access isolated channels level paired)
    list(APPEND inputs "${src}/amr_poisson_${part}.ipp")
endforeach()
set(outputs worker.cpp probe.cpp channels.ipp level.ipp paired.ipp isolated.ipp)
add_custom_command(OUTPUT ${outputs}
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/instrument.py"
        "${src}" "${bench}/compare.cpp" "${CMAKE_CURRENT_BINARY_DIR}"
    DEPENDS instrument.py "${bench}/compare.cpp" ${inputs}
    VERBATIM)
add_custom_target(generate DEPENDS ${outputs})
add_library(driver OBJECT worker.cpp)
add_executable(plain $<TARGET_OBJECTS:driver>)
add_executable(probe $<TARGET_OBJECTS:driver> probe.cpp)
foreach(target IN ITEMS driver plain probe)
    add_dependencies(${target} generate)
    target_link_libraries(${target} PRIVATE fields patch_work)
endforeach()
target_link_libraries(plain PRIVATE slab)

# An optional second screen uses the same generated files, with a separate
# residual loop and driver. The original timing binaries stay unchanged.
add_custom_command(OUTPUT prefix/run.cpp prefix/solver.cpp prefix/level.ipp
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/prefix.py"
        "${CMAKE_CURRENT_BINARY_DIR}"
    DEPENDS prefix.py ${outputs}
    VERBATIM)
add_executable(reject EXCLUDE_FROM_ALL prefix/run.cpp prefix/solver.cpp)
add_dependencies(reject generate)
target_include_directories(reject PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")
target_link_libraries(reject PRIVATE fields patch_work)
