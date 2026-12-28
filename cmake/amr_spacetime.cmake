# Compare the fixed periodic vacuum line to the uniform DG solver with
# the same arithmetic on each owner and in the local reference.
if(BUILD_TESTING)
  add_executable(check_amr_spacetime tests/check_amr_spacetime.cpp)
  target_link_libraries(check_amr_spacetime PRIVATE amr_parallel fo_ccz4)
  target_compile_options(check_amr_spacetime PRIVATE ${CXX_FLAGS} -fno-fast-math -ffp-contract=off)
  add_test(NAME AmrSpacetime.Serial COMMAND check_amr_spacetime
    --hpx:localities=1 --hpx:threads=1 --hpx:use-process-mask --sites=1)
  set_tests_properties(AmrSpacetime.Serial PROPERTIES TIMEOUT 60 ENVIRONMENT "APEX_DISABLE=1")
  if(OCTOII_AMR_LAUNCHER)
    separate_arguments(spacetime_launcher NATIVE_COMMAND "${OCTOII_AMR_LAUNCHER}")
    add_test(NAME AmrSpacetime.RefinedOwners COMMAND ${spacetime_launcher}
      $<TARGET_FILE:check_amr_spacetime> --hpx:localities=2 --hpx:threads=1
      --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:use-process-mask --sites=2)
    set_tests_properties(AmrSpacetime.RefinedOwners PROPERTIES PROCESSORS 2 TIMEOUT 60
      ENVIRONMENT "APEX_DISABLE=1")
  endif()
endif()
