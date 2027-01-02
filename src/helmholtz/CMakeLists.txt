cmake_minimum_required(VERSION 3.25)
project(helmholtz VERSION 1.0.0 LANGUAGES CXX)

include(CTest)
include(GNUInstallDirs)

get_filename_component(octoii_root "${CMAKE_CURRENT_SOURCE_DIR}/../.." ABSOLUTE)
if(NOT TARGET helmholtz_data)
    add_subdirectory("${octoii_root}/data/helmholtz" helmholtz_data)
endif()

add_library(helmholtz eos.cpp temperature.cpp)
target_link_libraries(helmholtz PRIVATE helmholtz_data)
add_library(helmholtz::helmholtz ALIAS helmholtz)
target_compile_features(helmholtz PUBLIC cxx_std_23)
set_target_properties(helmholtz PROPERTIES CXX_EXTENSIONS OFF)
target_include_directories(helmholtz PUBLIC
    $<BUILD_INTERFACE:${octoii_root}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(helmholtz PRIVATE -Wall -Wextra -Wpedantic -ffp-contract=off)
endif()

add_executable(helmholtz_example "${octoii_root}/tools/helmholtz/evaluate.cpp")
target_link_libraries(helmholtz_example PRIVATE helmholtz::helmholtz)

option(HELMHOLTZ_FORTRAN_VALIDATION "Compare with the original Timmes Fortran" OFF)
if(BUILD_TESTING)
    add_subdirectory("${octoii_root}/tests/helmholtz" tests)
endif()

install(TARGETS helmholtz helmholtz_data EXPORT helmholtzTargets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(DIRECTORY "${octoii_root}/include/helmholtz" DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES "${octoii_root}/include/physical_constants.hpp" DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(EXPORT helmholtzTargets NAMESPACE helmholtz::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/helmholtz)
include(CMakePackageConfigHelpers)
configure_package_config_file("${octoii_root}/cmake/helmholtzConfig.cmake.in"
    ${CMAKE_CURRENT_BINARY_DIR}/helmholtzConfig.cmake
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/helmholtz)
write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/helmholtzConfigVersion.cmake
    VERSION ${PROJECT_VERSION} COMPATIBILITY SameMajorVersion)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/helmholtzConfig.cmake
    ${CMAKE_CURRENT_BINARY_DIR}/helmholtzConfigVersion.cmake
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/helmholtz)
install(FILES "${octoii_root}/docs/helmholtz/README.md" "${octoii_root}/docs/helmholtz/THIRD_PARTY_NOTICES.md"
    DESTINATION ${CMAKE_INSTALL_DATADIR}/doc/helmholtz)
