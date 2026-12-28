# Opt-in adaptive multigroup owner proof. Load after root targets.
if(BUILD_TESTING)
  add_executable(check_fld_group_owner tests/test_fld_group_owner.cpp src/fld_group_owner.cpp
    src/fld_group_owner_adapt.cpp
    src/multigroup.cpp src/planck.cpp src/constants.cpp src/m2_closure.cpp
    src/m3_slab.cpp src/m4_slab.cpp src/m3_closure.cpp src/m4_closure.cpp)
  target_link_libraries(check_fld_group_owner PRIVATE fld amr_parallel)
  target_compile_options(check_fld_group_owner PRIVATE ${CXX_FLAGS})
  function(fld_group_test sites command)
    set(name FldGroupOwner.Sites${sites})
    separate_arguments(launcher NATIVE_COMMAND "${command}")
    set(args --hpx:threads=1 --hpx:use-process-mask)
    if(sites GREATER 1)
      list(APPEND args --hpx:localities=${sites} --hpx:ini=hpx.parcel.mpi.enable=1)
    endif()
    add_test(NAME ${name} COMMAND ${launcher} $<TARGET_FILE:check_fld_group_owner> ${args})
    set_tests_properties(${name} PROPERTIES PROCESSORS ${sites} TIMEOUT 120
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_TEST_SITES=${sites};OCTOII_CUDA=0")
  endfunction()
  fld_group_test(1 "")
  if(OCTOII_AMR_LAUNCHER)
    fld_group_test(2 "${OCTOII_AMR_LAUNCHER}")
  endif()
  if(OCTOII_FLD_THREE_LAUNCHER)
    fld_group_test(3 "${OCTOII_FLD_THREE_LAUNCHER}")
  endif()
endif()
