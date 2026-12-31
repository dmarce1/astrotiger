# Include from the root BUILD_TESTING block after GoogleTest setup.
add_executable(coord_outer tests/coord_outer.cpp)
target_include_directories(coord_outer PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_compile_options(coord_outer PRIVATE ${OCTOII_CPU_FLAGS} -Wall -fno-fast-math -ffp-contract=off)
target_link_libraries(coord_outer PRIVATE GTest::gtest_main)
add_test(NAME Coord.Outer COMMAND coord_outer)
