# Fixed three-dimensional octree tubes with physical x boundaries.
add_library(amr_volume_tube STATIC src/amr_volume_tube_mesh.cpp src/amr_volume_tube_run.cpp)
target_link_libraries(amr_volume_tube PUBLIC amr_parallel)
target_compile_options(amr_volume_tube PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
target_link_libraries(octoII PRIVATE amr_volume_tube)

if(BUILD_TESTING)
  add_executable(amr_volume_tube_mesh_tests tests/test_amr_volume_tube_mesh.cpp)
  target_link_libraries(amr_volume_tube_mesh_tests PRIVATE amr_volume_tube)
  target_compile_options(amr_volume_tube_mesh_tests PRIVATE ${CXX_FLAGS})
  add_executable(amr_volume_tube_fv_tests tests/test_amr_volume_tube_fv.cpp)
  target_link_libraries(amr_volume_tube_fv_tests PRIVATE amr_volume_tube)
  target_compile_options(amr_volume_tube_fv_tests PRIVATE ${CXX_FLAGS})
  foreach(kind IN ITEMS mesh fv)
    set(check amr_volume_tube_${kind}_tests)
    add_test(NAME AmrVolumeTube.${kind} COMMAND ${check} --hpx:threads=1 --hpx:use-process-mask --sites=1)
    set_tests_properties(AmrVolumeTube.${kind} PROPERTIES TIMEOUT 120 ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
    if(OCTOII_AMR_LAUNCHER)
      add_test(NAME AmrVolumeTube.${kind}Two COMMAND ${amr_launcher} $<TARGET_FILE:${check}> ${amr_hpx_options} --sites=2)
      set_tests_properties(AmrVolumeTube.${kind}Two PROPERTIES PROCESSORS 2 TIMEOUT 120
        ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
    endif()
  endforeach()
  if(OCTOII_AMR_LAUNCHER)
    add_test(NAME AmrVolumeTube.Evolution COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_volume_tube.py $<TARGET_FILE:octoII>
      --launcher "${OCTOII_AMR_LAUNCHER}")
    set_tests_properties(AmrVolumeTube.Evolution PROPERTIES PROCESSORS 2 TIMEOUT 300)
  endif()
endif()
