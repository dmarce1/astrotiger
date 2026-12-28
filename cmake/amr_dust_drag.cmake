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

    foreach(mode IN ITEMS 1 2 3)
      if(mode EQUAL 1)
        set(name AmrDistributed.DustCheckpointWrite)
      elseif(mode EQUAL 2)
        set(name AmrDistributed.DustRestartTwoToOne)
      else()
        set(name AmrDistributed.DustRestartReversed)
      endif()
      if(mode EQUAL 2)
        add_test(NAME ${name} COMMAND check_amr_dust_drag
          --hpx:threads=1 --hpx:use-process-mask)
        set(sites 1)
      else()
        add_test(NAME ${name} COMMAND ${amr_launcher}
          $<TARGET_FILE:check_amr_dust_drag> ${amr_hpx_options})
        set(sites 2)
      endif()
      set_tests_properties(${name} PROPERTIES PROCESSORS ${sites} TIMEOUT 90
        ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_TEST_SITES=${sites};OCTOII_DUST_CHECKPOINT=${mode}")
    endforeach()
    set_tests_properties(AmrDistributed.DustCheckpointWrite PROPERTIES FIXTURES_SETUP DustFiles)
    set_tests_properties(AmrDistributed.DustRestartTwoToOne AmrDistributed.DustRestartReversed
      PROPERTIES FIXTURES_REQUIRED DustFiles)
  endif()
endif()

# The slip case uses a two-owner trajectory as the checkpoint fixture.
if(BUILD_TESTING AND OCTOII_AMR_LAUNCHER)
  add_executable(amr_dust_slip benchmark/amr_dust_slip/slip.cpp)
  target_link_libraries(amr_dust_slip PRIVATE dust ${OCTOII_STACKTRACE_LIBRARY})
  target_compile_options(amr_dust_slip PRIVATE ${CXX_FLAGS})

  function(dust_slip_case mode sites)
    set(name AmrDistributed.DustSlip${mode})
    if(sites EQUAL 1)
      add_test(NAME ${name} COMMAND amr_dust_slip --hpx:threads=1 --hpx:use-process-mask)
    else()
      if(sites EQUAL 3)
        separate_arguments(amr_launcher NATIVE_COMMAND "${OCTOII_AMR_THREE_LAUNCHER}")
        list(TRANSFORM amr_hpx_options REPLACE "--hpx:localities=2" "--hpx:localities=3")
      endif()
      add_test(NAME ${name} COMMAND ${amr_launcher}
        $<TARGET_FILE:amr_dust_slip> ${amr_hpx_options})
    endif()
    set_tests_properties(${name} PROPERTIES PROCESSORS ${sites} TIMEOUT 120
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_TEST_SITES=${sites};OCTOII_SLIP=${mode}")
    if(mode STREQUAL "SeamWrite")
      set_tests_properties(${name} PROPERTIES FIXTURES_SETUP DustSeamFiles)
    elseif(mode MATCHES "^Seam")
      set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED DustSeamFiles)
    elseif(mode STREQUAL "Write")
      set_tests_properties(${name} PROPERTIES FIXTURES_SETUP DustSlipFiles)
    else()
      set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED DustSlipFiles)
    endif()
  endfunction()

  dust_slip_case(SeamWrite 2)
  dust_slip_case(SeamOne 1)
  dust_slip_case(Write 2)
  dust_slip_case(One 1)
  dust_slip_case(Reversed 2)
  if(OCTOII_AMR_THREE_LAUNCHER)
    dust_slip_case(Three 3)
    dust_slip_case(SeamThree 3)
  endif()
endif()
