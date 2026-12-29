# Solver-level controls exercise the same CPU owners as radiation_fld.
if(BUILD_TESTING AND OCTOII_AMR_LAUNCHER)
  set(fld_owner_args --launcher "${OCTOII_AMR_LAUNCHER}")
  set(fld_owner_sites 2)
  if(OCTOII_FLD_THREE_LAUNCHER)
    list(APPEND fld_owner_args --three "${OCTOII_FLD_THREE_LAUNCHER}")
    set(fld_owner_sites 3)
  endif()
  add_test(NAME AmrDistributed.FldGroupLifecycle COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_fld_owners.py $<TARGET_FILE:octoII> --groups ${fld_owner_args})
  set_tests_properties(AmrDistributed.FldGroupLifecycle PROPERTIES PROCESSORS ${fld_owner_sites} TIMEOUT 420)
  add_test(NAME AmrDistributed.FldLifecycle COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_fld_owners.py $<TARGET_FILE:octoII> ${fld_owner_args})
  set_tests_properties(AmrDistributed.FldLifecycle PROPERTIES PROCESSORS ${fld_owner_sites} TIMEOUT 420)
  # Exercise the same HPX entry point and closure checks as the driver.
  add_executable(check_fld_owners tests/test_fld_owners.cpp src/fld_owners.cpp
    src/fld_owner_adapt.cpp src/fld_owner_evolve.cpp src/fld_checkpoint.cpp src/fld_owner_run.cpp
    src/fld_group_owner.cpp src/fld_group_owner_adapt.cpp src/fld_group_owner_checkpoint.cpp
    src/multigroup.cpp src/planck.cpp src/constants.cpp src/m2_closure.cpp
    src/m3_slab.cpp src/m4_slab.cpp src/m3_closure.cpp src/m4_closure.cpp)
  target_link_libraries(check_fld_owners PRIVATE fld amr_parallel HDF5::HDF5)
  target_compile_options(check_fld_owners PRIVATE ${CXX_FLAGS})
  add_test(NAME FldOwners.Serial COMMAND check_fld_owners
    --hpx:threads=1 --hpx:use-process-mask)
  add_test(NAME AmrDistributed.FldOwners COMMAND ${amr_launcher}
    $<TARGET_FILE:check_fld_owners> ${amr_hpx_options})
  set_tests_properties(FldOwners.Serial PROPERTIES TIMEOUT 60
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_TEST_SITES=1")
  set_tests_properties(AmrDistributed.FldOwners PROPERTIES PROCESSORS 2 TIMEOUT 60
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_TEST_SITES=2")

  add_test(NAME AmrDistributed.FldWrite2 COMMAND ${amr_launcher}
    $<TARGET_FILE:check_fld_owners> ${amr_hpx_options})
  set_tests_properties(AmrDistributed.FldWrite2 PROPERTIES PROCESSORS 2 TIMEOUT 90
    FIXTURES_SETUP gray_fld_restart
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_TEST_SITES=2;OCTOII_FLD_RESTART=write")
  add_test(NAME FldOwners.Restore1 COMMAND check_fld_owners
    --hpx:threads=1 --hpx:use-process-mask)
  set_tests_properties(FldOwners.Restore1 PROPERTIES TIMEOUT 90
    FIXTURES_REQUIRED gray_fld_restart
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_TEST_SITES=1;OCTOII_FLD_RESTART=read")
  # The standard launcher may be pinned to two processes. Use a separate
  # three-locality command only when the caller has one.
  if(OCTOII_FLD_THREE_LAUNCHER)
    separate_arguments(fld_three NATIVE_COMMAND "${OCTOII_FLD_THREE_LAUNCHER}")
    string(REPLACE "--hpx:localities=2" "--hpx:localities=3" fld_options "${amr_hpx_options}")
    add_test(NAME AmrDistributed.FldRestore3 COMMAND ${fld_three}
      $<TARGET_FILE:check_fld_owners> ${fld_options})
    set_tests_properties(AmrDistributed.FldRestore3 PROPERTIES PROCESSORS 3 TIMEOUT 90
      FIXTURES_REQUIRED gray_fld_restart
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_TEST_SITES=3;OCTOII_FLD_RESTART=read")
  endif()
endif()
