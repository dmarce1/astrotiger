# Synchronized planar FV. Use the same AMR communication and FP policy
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
  add_executable(compare_amr_leblanc tests/check_amr_leblanc.cpp)
  target_link_libraries(compare_amr_leblanc PRIVATE amr_noh)
  target_compile_options(compare_amr_leblanc PRIVATE ${CXX_FLAGS})
  add_executable(compare_amr_acoustic tests/check_amr_acoustic.cpp)
  target_link_libraries(compare_amr_acoustic PRIVATE amr_noh)
  target_compile_options(compare_amr_acoustic PRIVATE ${CXX_FLAGS})
  add_executable(compare_amr_tubes tests/check_amr_tubes.cpp)
  target_link_libraries(compare_amr_tubes PRIVATE amr_noh)
  target_compile_options(compare_amr_tubes PRIVATE ${CXX_FLAGS})
endif()

function(octoii_noh_enable_driver)
  target_sources(octoII PRIVATE src/amr_noh.cpp)
  target_link_libraries(octoII PRIVATE amr_noh)
  if(BUILD_TESTING)
    target_sources(amr_noh_tests PRIVATE tests/test_amr_noh_fv.cpp tests/test_amr_leblanc.cpp
      tests/test_amr_tubes.cpp tests/test_amr_acoustic.cpp)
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

function(octoii_leblanc_enable_evolution_test)
  if(BUILD_TESTING AND OCTOII_AMR_LAUNCHER)
    set(launch --launcher "${OCTOII_AMR_LAUNCHER}")
    set(sites 2)
    if(OCTOII_AMR_THREE_LAUNCHER)
      list(APPEND launch --three "${OCTOII_AMR_THREE_LAUNCHER}")
      set(sites 3)
    endif()
    add_test(NAME AmrDistributed.LeBlanc COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_leblanc.py $<TARGET_FILE:octoII>
      $<TARGET_FILE:compare_amr_leblanc> ${launch})
    set_tests_properties(AmrDistributed.LeBlanc PROPERTIES PROCESSORS ${sites} TIMEOUT 300)
    foreach(problem IN ITEMS acoustic_left acoustic_right acoustic_standing)
      add_test(NAME AmrDistributed.Acoustic_${problem} COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_acoustic.py $<TARGET_FILE:octoII>
        $<TARGET_FILE:compare_amr_acoustic> --case ${problem} ${launch})
      set_tests_properties(AmrDistributed.Acoustic_${problem} PROPERTIES PROCESSORS ${sites} TIMEOUT 420)
    endforeach()
    foreach(problem IN ITEMS double_rarefaction interacting_blasts shu_osher)
      add_test(NAME AmrDistributed.Tube_${problem} COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_tubes.py $<TARGET_FILE:octoII>
        $<TARGET_FILE:compare_amr_tubes> --case ${problem} ${launch})
      set_tests_properties(AmrDistributed.Tube_${problem} PROPERTIES PROCESSORS ${sites} TIMEOUT 420)
    endforeach()
  endif()
endfunction()

octoii_noh_enable_driver()
octoii_noh_enable_evolution_test()
octoii_leblanc_enable_evolution_test()
