add_executable(coord_release_geometry tests/coord_release/check_geometry.cpp)
target_include_directories(coord_release_geometry PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(coord_release_geometry PRIVATE cxx_std_23)
target_compile_options(coord_release_geometry PRIVATE ${CXX_FLAGS})
add_test(NAME Coord.ReleaseGeometry COMMAND coord_release_geometry)
if(Python3_Interpreter_FOUND)
  add_test(NAME Coord.CartesianChecks
    COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/tests/coord_release/test_check_cartesian.py)
endif()
