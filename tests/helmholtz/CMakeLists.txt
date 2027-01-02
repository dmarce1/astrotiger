find_package(Threads REQUIRED)
add_executable(helmholtz_tests test_eos.cpp)
target_link_libraries(helmholtz_tests PRIVATE helmholtz::helmholtz Threads::Threads)
add_test(NAME helmholtz_tests COMMAND helmholtz_tests
    "${octoii_root}/data/helmholtz/helm_table.dat")

add_executable(helmholtz_table_tests test_embedded_table.cpp)
target_compile_features(helmholtz_table_tests PRIVATE cxx_std_20)
target_link_libraries(helmholtz_table_tests PRIVATE helmholtz_data)
add_test(NAME embedded_table_integrity COMMAND helmholtz_table_tests
    "${octoii_root}/data/helmholtz/helm_table.dat")

add_executable(helmholtz_device_core_tests test_device_core.cpp)
target_link_libraries(helmholtz_device_core_tests PRIVATE helmholtz::helmholtz)
add_test(NAME device_core COMMAND helmholtz_device_core_tests)

add_executable(helmholtz_inverse_tests test_temperature.cpp)
target_link_libraries(helmholtz_inverse_tests PRIVATE helmholtz::helmholtz)
add_test(NAME temperature_inversion COMMAND helmholtz_inverse_tests)

if(HELMHOLTZ_FORTRAN_VALIDATION)
    enable_language(Fortran)
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    # Use the original Timmes algorithms with generated constants so the
    # comparison measures EOS arithmetic under the same physical inputs.
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
        timmes/helmholtz.f90)
    file(READ timmes/helmholtz.f90 timmes_source)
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
    add_executable(helmholtz_fortran_reference reference_driver.f90
        ${CMAKE_CURRENT_BINARY_DIR}/timmes_routines.f90)
    target_include_directories(helmholtz_fortran_reference PRIVATE . timmes)
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        target_compile_options(helmholtz_fortran_reference PRIVATE -ffree-line-length-none -ffp-contract=off)
    endif()
    add_executable(helmholtz_cpp_reference cpp_oracle.cpp)
    target_link_libraries(helmholtz_cpp_reference PRIVATE helmholtz::helmholtz)
    add_test(NAME fortran_equivalence COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/compare_fortran.py
        $<TARGET_FILE:helmholtz_fortran_reference>
        $<TARGET_FILE:helmholtz_cpp_reference>
        "${octoii_root}/data/helmholtz/helm_table.dat")
endif()
