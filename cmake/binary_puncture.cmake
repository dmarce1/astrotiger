# The binary driver shares the production FO-CCZ4 operator. Its fixed
# axisymmetric layout requires neither HPX initialization nor a 3D volume.
target_sources(fo_ccz4 PRIVATE src/binary_puncture.cpp)

set_property(SOURCE src/binary_puncture.cpp APPEND PROPERTY COMPILE_OPTIONS
  -fno-fast-math -ffp-contract=off)

add_executable(binary_puncture src/binary_puncture_main.cpp)
target_link_libraries(binary_puncture PRIVATE fo_ccz4)
if(BUILD_TESTING)
  add_executable(check_binary_puncture tests/check_binary_puncture.cpp)
  target_link_libraries(check_binary_puncture PRIVATE fo_ccz4)
  add_test(NAME BinaryPuncture.HeadOn COMMAND check_binary_puncture)
  set_tests_properties(BinaryPuncture.HeadOn PROPERTIES TIMEOUT 60)
endif()
