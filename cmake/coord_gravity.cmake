# Include inside BUILD_TESTING after GoogleTest setup.
add_executable(coord_gravity_tests "${CMAKE_CURRENT_LIST_DIR}/../tests/coord_gravity.cpp")
target_include_directories(coord_gravity_tests PRIVATE "${CMAKE_CURRENT_LIST_DIR}/../include")
target_link_libraries(coord_gravity_tests PRIVATE GTest::gtest_main)
add_test(NAME Coord.GravityReference COMMAND coord_gravity_tests)
