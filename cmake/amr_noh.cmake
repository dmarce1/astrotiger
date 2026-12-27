# Synchronized planar Noh FV. Use the same AMR communication and FP policy
# in the solver and in the offline checkpoint comparison.
add_library(amr_noh STATIC src/amr_noh_mesh.cpp src/amr_noh_checkpoint.cpp)
target_link_libraries(amr_noh PUBLIC amr_parallel HDF5::HDF5)
target_compile_options(amr_noh PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)

if(BUILD_TESTING)
  add_executable(amr_noh_tests tests/test_amr_noh_mesh.cpp)
  target_link_libraries(amr_noh_tests PRIVATE amr_noh GTest::gtest_main)
  target_compile_options(amr_noh_tests PRIVATE ${CXX_FLAGS})
  gtest_discover_tests(amr_noh_tests PROPERTIES ENVIRONMENT "APEX_DISABLE=1")
  add_executable(compare_amr_noh tests/check_amr_noh.cpp)
  target_link_libraries(compare_amr_noh PRIVATE amr_noh)
  target_compile_options(compare_amr_noh PRIVATE ${CXX_FLAGS})
endif()

function(octoii_noh_enable_driver)
  target_sources(octoII PRIVATE src/amr_noh.cpp)
  target_link_libraries(octoII PRIVATE amr_noh)
  if(BUILD_TESTING)
    target_sources(amr_noh_tests PRIVATE tests/test_amr_noh_fv.cpp)
  endif()
endfunction()

function(octoii_noh_enable_evolution_test)
  if(BUILD_TESTING AND OCTOII_AMR_LAUNCHER)
    add_test(NAME AmrDistributed.NohWall COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_noh.py $<TARGET_FILE:octoII>
      $<TARGET_FILE:compare_amr_noh> --launcher "${OCTOII_AMR_LAUNCHER}")
    set_tests_properties(AmrDistributed.NohWall PROPERTIES PROCESSORS 2 TIMEOUT 240)
  endif()
endfunction()

octoii_noh_enable_driver()
octoii_noh_enable_evolution_test()
