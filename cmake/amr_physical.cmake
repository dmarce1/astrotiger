# Fixed 2D/3D physical domains. Both use the same synchronized FV1 update.
add_library(amr_physical STATIC src/amr_planar_fv.cpp src/amr_volume_physical_run.cpp)
target_link_libraries(amr_physical PUBLIC amr_parallel)
target_compile_options(amr_physical PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
target_link_libraries(octoII PRIVATE amr_physical)

if(BUILD_TESTING)
  foreach(kind IN ITEMS planar_fv volume_physical)
    set(check amr_${kind}_tests)
    add_executable(${check} tests/test_amr_${kind}.cpp)
    target_link_libraries(${check} PRIVATE amr_physical)
    target_compile_options(${check} PRIVATE ${CXX_FLAGS})
    add_test(NAME AmrPhysical.${kind} COMMAND ${check} --hpx:threads=1 --hpx:use-process-mask --sites=1)
    set_tests_properties(AmrPhysical.${kind} PROPERTIES TIMEOUT 120 ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
    if(OCTOII_AMR_LAUNCHER)
      add_test(NAME AmrPhysical.${kind}Two COMMAND ${amr_launcher} $<TARGET_FILE:${check}> ${amr_hpx_options} --sites=2)
      set_tests_properties(AmrPhysical.${kind}Two PROPERTIES PROCESSORS 2 TIMEOUT 120
        ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
      add_test(NAME AmrPhysical.${kind}Evolution COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_${kind}.py $<TARGET_FILE:octoII>
        --launcher "${OCTOII_AMR_LAUNCHER}")
      set_tests_properties(AmrPhysical.${kind}Evolution PROPERTIES PROCESSORS 2 TIMEOUT 300)
    endif()
  endforeach()
endif()
