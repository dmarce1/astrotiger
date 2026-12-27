# The CPU solver owns no worker pool. Boost.Units is header-only.
find_path(MCFLD_BOOST_INCLUDE_DIR boost/units/systems/cgs.hpp REQUIRED)
add_library(mcfld STATIC mesh.cpp amr.cpp core.cpp cut_cell.cpp hydro.cpp material.cpp regions.cpp
  census.cpp transport.cpp diffusion.cpp radiation.cpp)
target_link_libraries(mcfld PUBLIC dg_transforms)
target_include_directories(mcfld SYSTEM PUBLIC ${MCFLD_BOOST_INCLUDE_DIR})
target_compile_options(mcfld PRIVATE -Wall
  $<$<CXX_COMPILER_ID:GNU,Clang>:-fopenmp-simd>
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
target_link_options(mcfld INTERFACE $<$<CONFIG:Debug>:-fsanitize=address,undefined>)

if(BUILD_TESTING)
  add_executable(mcfld_tests ${PROJECT_SOURCE_DIR}/tests/test_mcfld.cpp
    ${PROJECT_SOURCE_DIR}/tests/test_mcfld_mesh.cpp
    ${PROJECT_SOURCE_DIR}/tests/test_mcfld_amr.cpp
    ${PROJECT_SOURCE_DIR}/tests/test_mcfld_regrid.cpp)
  target_link_libraries(mcfld_tests PRIVATE mcfld GTest::gtest_main)
  gtest_discover_tests(mcfld_tests)
endif()
