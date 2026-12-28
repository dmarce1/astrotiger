# Private dust pilot. The caller supplies the HPX test launcher.
if(BUILD_TESTING)
  add_executable(check_amr_dust_drag tests/test_amr_dust_drag.cpp)
  target_link_libraries(check_amr_dust_drag PRIVATE dust ${OCTOII_STACKTRACE_LIBRARY})
  target_compile_options(check_amr_dust_drag PRIVATE ${CXX_FLAGS})
  add_test(NAME Dust.OwnerDrag COMMAND check_amr_dust_drag
    --hpx:threads=1 --hpx:use-process-mask)
  set_tests_properties(Dust.OwnerDrag PROPERTIES TIMEOUT 90
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_TEST_SITES=1")
  if(OCTOII_AMR_LAUNCHER)
    add_test(NAME AmrDistributed.DustDrag COMMAND ${amr_launcher}
      $<TARGET_FILE:check_amr_dust_drag> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.DustDrag PROPERTIES PROCESSORS 2 TIMEOUT 90
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_TEST_SITES=2")
  endif()
endif()
