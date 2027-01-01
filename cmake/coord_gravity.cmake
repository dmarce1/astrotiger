# Include inside BUILD_TESTING after GoogleTest setup.
add_executable(coord_gravity_tests "${CMAKE_CURRENT_LIST_DIR}/../tests/coord_gravity.cpp")
target_include_directories(coord_gravity_tests PRIVATE "${CMAKE_CURRENT_LIST_DIR}/../include")
target_link_libraries(coord_gravity_tests PRIVATE GTest::gtest_main)
add_test(NAME Coord.GravityReference COMMAND coord_gravity_tests)

add_executable(coord_gravity_modal "${CMAKE_CURRENT_LIST_DIR}/../tests/coord_gravity_modal.cpp")
target_include_directories(coord_gravity_modal PRIVATE "${CMAKE_CURRENT_LIST_DIR}/../include")
target_compile_features(coord_gravity_modal PRIVATE cxx_std_23)
target_compile_options(coord_gravity_modal PRIVATE ${CXX_FLAGS} -fno-fast-math -ffp-contract=off)
add_test(NAME Coord.GravityModal COMMAND coord_gravity_modal)
set_tests_properties(Coord.GravityModal PROPERTIES LABELS "mapped_evolution")
