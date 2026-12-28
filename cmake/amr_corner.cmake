# Two-dimensional physical faces and conservative synchronized Noh transfers.
add_library(amr_corner STATIC src/amr_corner_mesh.cpp src/amr_corner_checkpoint.cpp)
target_link_libraries(amr_corner PUBLIC amr_parallel HDF5::HDF5)
target_compile_options(amr_corner PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)

if(BUILD_TESTING)
  add_executable(amr_corner_tests tests/test_amr_corner_mesh.cpp)
  target_link_libraries(amr_corner_tests PRIVATE amr_corner GTest::gtest_main)
  target_compile_options(amr_corner_tests PRIVATE ${CXX_FLAGS})
  gtest_discover_tests(amr_corner_tests PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  if(OCTOII_AMR_LAUNCHER)
    add_executable(compare_amr_corner tests/check_amr_corner_evolution.cpp)
    target_link_libraries(compare_amr_corner PRIVATE amr_corner)
    target_compile_options(compare_amr_corner PRIVATE ${CXX_FLAGS})
    set(corner_launch --launcher "${OCTOII_AMR_LAUNCHER}")
    set(corner_sites 2)
    if(OCTOII_AMR_THREE_LAUNCHER)
      list(APPEND corner_launch --three "${OCTOII_AMR_THREE_LAUNCHER}")
      set(corner_sites 3)
    endif()
    add_executable(check_amr_corner tests/check_amr_corner.cpp)
    target_link_libraries(check_amr_corner PRIVATE amr_corner)
    target_compile_options(check_amr_corner PRIVATE ${CXX_FLAGS})
    add_test(NAME AmrDistributed.CornerTransfer COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_corner.py
      $<TARGET_FILE:check_amr_corner> ${corner_launch})
    set_tests_properties(AmrDistributed.CornerTransfer PROPERTIES PROCESSORS ${corner_sites} TIMEOUT 120)
  endif()
endif()

function(octoii_corner_enable_evolution_test)
  if(BUILD_TESTING AND OCTOII_AMR_LAUNCHER)
    add_test(NAME AmrDistributed.NohCorner COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_corner_evolution.py $<TARGET_FILE:octoII>
      $<TARGET_FILE:compare_amr_corner> ${corner_launch})
    set_tests_properties(AmrDistributed.NohCorner PROPERTIES PROCESSORS ${corner_sites} TIMEOUT 300)
  endif()
endfunction()

function(octoii_corner_enable_driver)
  target_sources(octoII PRIVATE src/amr_corner.cpp)
  target_link_libraries(octoII PRIVATE amr_corner)
  if(BUILD_TESTING)
    target_sources(amr_corner_tests PRIVATE tests/test_amr_corner_fv.cpp)
  endif()
endfunction()

octoii_corner_enable_driver()
octoii_corner_enable_evolution_test()
