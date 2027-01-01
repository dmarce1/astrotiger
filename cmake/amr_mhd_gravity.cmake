# HPX worker options are selected on every locality before hpx::init.
add_executable(check_amr_mhd_gravity tests/check_amr_mhd_gravity.cpp)
target_link_libraries(check_amr_mhd_gravity PRIVATE amr_mhd dark_matter grid_io ${OCTOII_STACKTRACE_LIBRARY})
target_compile_options(check_amr_mhd_gravity PRIVATE ${CXX_FLAGS})

foreach(magnetic_case IN ITEMS Modal Weno Ader WenoAder Glm GlmAder GlmWeno GlmWenoAder)
  set(magnetic_args)
  foreach(flag IN ITEMS Weno Ader Glm)
    if(magnetic_case MATCHES "${flag}")
      list(APPEND magnetic_args ${flag})
    endif()
  endforeach()
  add_test(NAME Amr.MhdGravity${magnetic_case} COMMAND check_amr_mhd_gravity
    --hpx:threads=1 --hpx:use-process-mask ${magnetic_args})
  set_tests_properties(Amr.MhdGravity${magnetic_case} PROPERTIES TIMEOUT 180
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
  if(OCTOII_AMR_LAUNCHER)
    add_test(NAME AmrDistributed.MhdGravity${magnetic_case} COMMAND ${amr_launcher}
      $<TARGET_FILE:check_amr_mhd_gravity> ${amr_hpx_options} ${magnetic_args})
    set_tests_properties(AmrDistributed.MhdGravity${magnetic_case} PROPERTIES PROCESSORS 2 TIMEOUT 180
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
  endif()
endforeach()
unset(magnetic_args)
