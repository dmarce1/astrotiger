# Include after the Helmholtz dependency and GTest have been configured.
# This module provides only the stationary material step, independent of HPX.
if(OCTOII_HELMHOLTZ)
  get_filename_component(fld_helmholtz_root "${CMAKE_CURRENT_LIST_DIR}" DIRECTORY)
  if(NOT TARGET opal_data)
    add_subdirectory("${fld_helmholtz_root}/data" data EXCLUDE_FROM_ALL)
  endif()
  add_library(fld_helmholtz STATIC
    "${fld_helmholtz_root}/src/fld_helmholtz.cpp"
    "${fld_helmholtz_root}/src/opal.cpp"
    "${fld_helmholtz_root}/src/constants.cpp")
  target_include_directories(fld_helmholtz PUBLIC "${fld_helmholtz_root}/include")
  target_link_libraries(fld_helmholtz PRIVATE helmholtz::helmholtz opal_data tops_data)
  target_compile_options(fld_helmholtz PRIVATE ${CXX_FLAGS} -fno-fast-math -ffp-contract=off
    $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
  target_link_options(fld_helmholtz INTERFACE $<$<CONFIG:Debug>:-fsanitize=address,undefined>)

  if(BUILD_TESTING)
    include(GoogleTest)
    add_executable(fld_helmholtz_tests "${fld_helmholtz_root}/tests/test_fld_helmholtz.cpp")
    target_link_libraries(fld_helmholtz_tests PRIVATE
      fld_helmholtz helmholtz::helmholtz GTest::gtest_main)
    target_compile_options(fld_helmholtz_tests PRIVATE ${CXX_FLAGS} -fno-fast-math -ffp-contract=off
      $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
    gtest_discover_tests(fld_helmholtz_tests DISCOVERY_MODE PRE_TEST)
  endif()
  unset(fld_helmholtz_root)
endif()
