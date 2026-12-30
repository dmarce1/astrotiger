cmake_minimum_required(VERSION 3.20)
project(poisson_streams LANGUAGES C CXX)

find_package(HPX 2 CONFIG REQUIRED)
option(OCTOII_WITH_APEX "Profile the Poisson driver and solver with HPX APEX" OFF)
get_filename_component(root "${CMAKE_CURRENT_SOURCE_DIR}/../../.." ABSOLUTE)
set(POISSON_SRC "${root}/src" CACHE PATH "Directory containing the Poisson implementation and its .ipp files")
set(SLAB_OBJECT "" CACHE FILEPATH "Optional project CUDA slab object compiled for the target device")

add_executable(poisson_streams
    "${root}/tests/check_poisson_streams.cpp"
    "${root}/src/amr_collectives.cpp"
    "${root}/src/amr_parallel.cpp"
    "${POISSON_SRC}/amr_poisson.cpp")
target_include_directories(poisson_streams PRIVATE "${root}/include" "${root}/src")
target_compile_features(poisson_streams PRIVATE cxx_std_23)
target_link_libraries(poisson_streams PRIVATE HPX::hpx)
if(OCTOII_WITH_APEX)
    if(NOT HPX_WITH_APEX)
        message(FATAL_ERROR "OCTOII_WITH_APEX requires HPX built with HPX_WITH_APEX=ON")
    endif()
    target_sources(poisson_streams PRIVATE "${root}/src/amr_apex.cpp")
    target_compile_definitions(poisson_streams PRIVATE OCTOII_WITH_APEX)
endif()
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(poisson_streams PRIVATE -fno-fast-math -ffp-contract=off)
endif()
if(SLAB_OBJECT)
    find_package(CUDAToolkit REQUIRED)
    target_sources(poisson_streams PRIVATE "${SLAB_OBJECT}")
    set_source_files_properties("${POISSON_SRC}/amr_poisson.cpp" PROPERTIES COMPILE_DEFINITIONS OCTOII_CUDA)
    target_link_libraries(poisson_streams PRIVATE CUDA::cudart)
endif()
