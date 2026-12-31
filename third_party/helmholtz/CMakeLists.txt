cmake_minimum_required(VERSION 3.25)
project(helmholtz VERSION 1.0.0 LANGUAGES CXX)

include(CTest)
include(GNUInstallDirs)

# The same C++ constants header is used by the standalone and OctoII builds.
set(octoii_constants_dir "${CMAKE_CURRENT_SOURCE_DIR}/../../include")

add_library(helmholtz src/eos.cpp src/temperature.cpp)
foreach(field f fd ft fdd ftt fdt fddt fdtt fddtt dpdf dpdfd dpdft dpdfdt ef efd eft efdt xf xfd xft xfdt)
    target_sources(helmholtz PRIVATE src/embedded/${field}.cpp)
endforeach()
add_library(helmholtz::helmholtz ALIAS helmholtz)
target_compile_features(helmholtz PUBLIC cxx_std_23)
set_target_properties(helmholtz PROPERTIES CXX_EXTENSIONS OFF)
target_include_directories(helmholtz PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<BUILD_INTERFACE:${octoii_constants_dir}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(helmholtz PRIVATE -Wall -Wextra -Wpedantic -ffp-contract=off)
endif()

add_executable(helmholtz_example examples/evaluate.cpp)
target_link_libraries(helmholtz_example PRIVATE helmholtz::helmholtz)

option(HELMHOLTZ_FORTRAN_VALIDATION "Compare with the original Timmes Fortran" OFF)
if(BUILD_TESTING)
    find_package(Threads REQUIRED)
    add_executable(helmholtz_tests tests/test_eos.cpp)
    target_link_libraries(helmholtz_tests PRIVATE helmholtz::helmholtz Threads::Threads)
    add_test(NAME helmholtz_tests COMMAND helmholtz_tests
        ${CMAKE_CURRENT_SOURCE_DIR}/data/helm_table.dat)

    add_executable(helmholtz_table_tests tests/test_embedded_table.cpp)
    target_include_directories(helmholtz_table_tests PRIVATE src)
    target_link_libraries(helmholtz_table_tests PRIVATE helmholtz::helmholtz)
    add_test(NAME embedded_table_integrity COMMAND helmholtz_table_tests
        ${CMAKE_CURRENT_SOURCE_DIR}/data/helm_table.dat)

    add_executable(helmholtz_device_core_tests tests/test_device_core.cpp)
    target_link_libraries(helmholtz_device_core_tests PRIVATE helmholtz::helmholtz)
    add_test(NAME device_core COMMAND helmholtz_device_core_tests)

    add_executable(helmholtz_inverse_tests tests/test_temperature.cpp)
    target_link_libraries(helmholtz_inverse_tests PRIVATE helmholtz::helmholtz)
    add_test(NAME temperature_inversion COMMAND helmholtz_inverse_tests)

    if(HELMHOLTZ_FORTRAN_VALIDATION)
        enable_language(Fortran)
        find_package(Python3 REQUIRED COMPONENTS Interpreter)
        # Use the original Timmes algorithms with generated constants so the
        # comparison measures EOS arithmetic under the same physical inputs.
        set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
            third_party/timmes/helmholtz.f90)
        file(READ third_party/timmes/helmholtz.f90 timmes_source)
        string(FIND "${timmes_source}" "      subroutine read_helm_table" routines_start)
        string(SUBSTRING "${timmes_source}" ${routines_start} -1 timmes_routines)
        string(REPLACE "include 'const.dek'" "include 'physical_constants.inc'"
            timmes_routines "${timmes_routines}")
        string(REPLACE "sioncon,forth,forpi,kergavo,ikavo,asoli3,light2"
            "forth,forpi,ikavo,asoli3" timmes_routines "${timmes_routines}")
        string(REGEX REPLACE "sioncon = [^
]+
 +forth" "forth"
            timmes_routines "${timmes_routines}")
        string(REGEX REPLACE " +kergavo = [^
]+
" ""
            timmes_routines "${timmes_routines}")
        string(REGEX REPLACE "asoli3  = asol/3[.]0d0, &
 +light2  = clight [*] clight"
            "asoli3  = asol/3.0d0" timmes_routines "${timmes_routines}")
        string(REPLACE "a1,b1,c1,d1,e1,a2,b2,c2,third,esqu" "a1,b1,c1,d1,e1,a2,b2,c2,third"
            timmes_routines "${timmes_routines}")
        string(REGEX REPLACE "third =  1[.]0d0/3[.]0d0, &
 +esqu  =  qe [*] qe"
            "third =  1.0d0/3.0d0" timmes_routines "${timmes_routines}")
        string(REPLACE "subroutine pretty_eos_out(whose)
      include 'implno.dek'"
            "subroutine pretty_eos_out(whose)
      include 'implno.dek'
      include 'physical_constants.inc'"
            timmes_routines "${timmes_routines}")
        string(REGEX REPLACE "double precision ye,xcess,avo,kerg,xka
[^
]+
[^
]+
[^
]+"
            "double precision ye,xcess\n      double precision, parameter :: xka = kergavo" timmes_routines "${timmes_routines}")
        file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/timmes_routines.f90 "${timmes_routines}")
        add_executable(helmholtz_fortran_reference tests/reference_driver.f90
            ${CMAKE_CURRENT_BINARY_DIR}/timmes_routines.f90)
        target_include_directories(helmholtz_fortran_reference PRIVATE tests third_party/timmes)
        if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
            target_compile_options(helmholtz_fortran_reference PRIVATE -ffree-line-length-none -ffp-contract=off)
        endif()
        add_executable(helmholtz_cpp_reference tests/cpp_oracle.cpp)
        target_link_libraries(helmholtz_cpp_reference PRIVATE helmholtz::helmholtz)
        add_test(NAME fortran_equivalence COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/compare_fortran.py
            $<TARGET_FILE:helmholtz_fortran_reference>
            $<TARGET_FILE:helmholtz_cpp_reference>
            ${CMAKE_CURRENT_SOURCE_DIR}/data/helm_table.dat)
    endif()
endif()

install(TARGETS helmholtz EXPORT helmholtzTargets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES "${octoii_constants_dir}/physical_constants.hpp" DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(EXPORT helmholtzTargets NAMESPACE helmholtz::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/helmholtz)
include(CMakePackageConfigHelpers)
configure_package_config_file(cmake/helmholtzConfig.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/helmholtzConfig.cmake
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/helmholtz)
write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/helmholtzConfigVersion.cmake
    VERSION ${PROJECT_VERSION} COMPATIBILITY SameMajorVersion)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/helmholtzConfig.cmake
    ${CMAKE_CURRENT_BINARY_DIR}/helmholtzConfigVersion.cmake
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/helmholtz)
install(FILES README.md THIRD_PARTY_NOTICES.md DESTINATION ${CMAKE_INSTALL_DATADIR}/doc/helmholtz)
