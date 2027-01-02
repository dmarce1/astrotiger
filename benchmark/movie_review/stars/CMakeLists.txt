# Standalone movie driver. From the main tree invoke with cmake -S .../stars.
cmake_minimum_required(VERSION 3.22)
project(bsk24_orbit LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
list(APPEND CMAKE_SYSTEM_PROGRAM_PATH "/usr/local/cuda/bin")
if(NOT DEFINED CMAKE_CUDA_STANDARD)
    set(CMAKE_CUDA_STANDARD 20)
endif()
find_package(HPX CONFIG REQUIRED PATHS "$ENV{HOME}/local/hpx/${CMAKE_BUILD_TYPE}")

get_filename_component(root "${CMAKE_CURRENT_SOURCE_DIR}/../../.." ABSOLUTE)
add_executable(bsk24_orbit adaptive.cpp
    ${root}/src/amr_collectives.cpp ${root}/src/fo_ccz4.cpp
    ${root}/src/tov.cpp ${root}/src/bsk24.cpp ${root}/src/valencia.cpp
    ${root}/src/valencia_coupled.cpp ${root}/src/valencia_atmosphere.cpp
    ${root}/src/grmhd.cpp)
add_subdirectory("${root}/data/bsk24" bsk24_data)
target_link_libraries(bsk24_orbit PRIVATE bsk24_data)
target_include_directories(bsk24_orbit PRIVATE ${root}/src ${root}/include)
target_link_libraries(bsk24_orbit PRIVATE HPX::hpx)
set(BSK24_ORDER "3" CACHE STRING "BSk24 orbit spatial order (1 for the original FV control, 3 for ADER-DG)")
if(NOT BSK24_ORDER MATCHES "^(1|3)$")
    message(FATAL_ERROR "BSK24_ORDER must be 1 or 3")
endif()
target_compile_definitions(bsk24_orbit PRIVATE BSK24_ORDER=${BSK24_ORDER})
target_compile_options(bsk24_orbit PRIVATE -Wall -Wextra -march=native
    -fno-fast-math -ffp-contract=off -ffunction-sections -fdata-sections)
target_link_options(bsk24_orbit PRIVATE -Wl,--gc-sections)
