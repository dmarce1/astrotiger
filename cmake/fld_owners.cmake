# Private owner-resident CPU pilot. Keep the command-line solver unchanged.
if(BUILD_TESTING AND OCTOII_AMR_LAUNCHER)
  # MultigroupExchange<1> shares its realizability checks with the higher
  # moment closures. No multigroup transport is exercised by this pilot.
  add_executable(check_fld_owners tests/test_fld_owners.cpp src/fld_owners.cpp
    src/fld_owner_adapt.cpp
    src/multigroup.cpp src/planck.cpp src/constants.cpp src/m2_closure.cpp
    src/m3_slab.cpp src/m4_slab.cpp src/m3_closure.cpp src/m4_closure.cpp)
  target_link_libraries(check_fld_owners PRIVATE fld amr_parallel)
  target_compile_options(check_fld_owners PRIVATE ${CXX_FLAGS})
  add_test(NAME FldOwners.Serial COMMAND check_fld_owners
    --hpx:threads=1 --hpx:use-process-mask)
  add_test(NAME AmrDistributed.FldOwners COMMAND ${amr_launcher}
    $<TARGET_FILE:check_fld_owners> ${amr_hpx_options})
  set_tests_properties(FldOwners.Serial PROPERTIES TIMEOUT 60
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_TEST_SITES=1")
  set_tests_properties(AmrDistributed.FldOwners PROPERTIES PROCESSORS 2 TIMEOUT 60
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_TEST_SITES=2")
endif()
