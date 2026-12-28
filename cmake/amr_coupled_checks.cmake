# Private registration for the coupled pilot. The distributed test requires
# both launcher sizes so the changed-count restart cannot silently disappear.
if(BUILD_TESTING AND Python3_Interpreter_FOUND)
  add_test(NAME AmrCoupled.CoverageChecks COMMAND ${Python3_EXECUTABLE} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_coupled_controls.py)
  set(OCTOII_AMR_THREE_LAUNCHER "" CACHE STRING "Three-locality HPX launcher for restart tests")
  if(OCTOII_AMR_LAUNCHER AND OCTOII_AMR_THREE_LAUNCHER)
    add_executable(inspect_amr_coupled tests/check_amr_coupled.cpp)
    target_link_libraries(inspect_amr_coupled PRIVATE HDF5::HDF5)
    target_compile_options(inspect_amr_coupled PRIVATE ${CXX_FLAGS})
    add_test(NAME AmrDistributed.CoupledEvolution COMMAND ${Python3_EXECUTABLE} -B
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_coupled.py $<TARGET_FILE:octoII>
      --inspect $<TARGET_FILE:inspect_amr_coupled>
      --compare $<TARGET_FILE:compare_patch_fields> --source $<TARGET_FILE:check_amr_coupling>
      --launcher "${OCTOII_AMR_LAUNCHER}" --three "${OCTOII_AMR_THREE_LAUNCHER}")
    set_tests_properties(AmrDistributed.CoupledEvolution PROPERTIES PROCESSORS 3 TIMEOUT 900)
  endif()
endif()
