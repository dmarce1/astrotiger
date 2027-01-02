add_executable(coord_release_geometry tests/coord_release/check_geometry.cpp)
target_include_directories(coord_release_geometry PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(coord_release_geometry PRIVATE cxx_std_23)
target_compile_options(coord_release_geometry PRIVATE ${CXX_FLAGS})
add_test(NAME Coord.ReleaseGeometry COMMAND coord_release_geometry)
if(Python3_Interpreter_FOUND)
  add_test(NAME Coord.CartesianChecks
    COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/tests/coord_release/test_check_cartesian.py)
endif()

add_executable(coord_release_moments tests/coord_release/check_moments.cpp)
target_include_directories(coord_release_moments PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(coord_release_moments PRIVATE cxx_std_23)
target_compile_options(coord_release_moments PRIVATE ${CXX_FLAGS} -fno-fast-math -ffp-contract=off)
add_test(NAME Coord.SectorMoments COMMAND coord_release_moments)

add_executable(coord_release_replay tests/coord_release/check_replay.cpp)
target_include_directories(coord_release_replay PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(coord_release_replay PRIVATE cxx_std_23)
target_compile_options(coord_release_replay PRIVATE ${CXX_FLAGS} -fno-fast-math -ffp-contract=off)
target_link_libraries(coord_release_replay PRIVATE HDF5::HDF5)
if(Python3_Interpreter_FOUND)
  add_test(NAME Coord.ReleaseReplay
    COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/tests/coord_release/check_replay.py
      $<TARGET_FILE:coord_release_replay>)
  set_tests_properties(Coord.ReleaseReplay PROPERTIES LABELS "mapped_evolution" TIMEOUT 360)
else()
  message(STATUS "Coord.ReleaseReplay requires a Python 3 interpreter")
endif()
