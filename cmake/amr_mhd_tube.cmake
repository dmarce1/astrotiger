# Fixed synchronized MHD shock tubes and periodic volumes.
add_library(amr_mhd_tube STATIC src/amr_mhd_tube.cpp src/amr_volume_mhd_tube.cpp)
target_link_libraries(amr_mhd_tube PUBLIC amr_parallel)
target_compile_options(amr_mhd_tube PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
target_link_libraries(octoII PRIVATE amr_mhd_tube)

if(BUILD_TESTING)
  foreach(kind IN ITEMS mhd_tube volume_mhd_tube mhd_periodic)
    set(check amr_${kind}_tests)
    add_executable(${check} tests/test_amr_${kind}.cpp)
    target_link_libraries(${check} PRIVATE amr_mhd_tube)
    if(kind STREQUAL "mhd_tube")
      target_link_libraries(${check} PRIVATE grid_io ${OCTOII_STACKTRACE_LIBRARY})
    endif()
    target_compile_options(${check} PRIVATE ${CXX_FLAGS})
    add_test(NAME AmrMhdTube.${kind} COMMAND ${check} --hpx:threads=1 --hpx:use-process-mask --sites=1)
    set_tests_properties(AmrMhdTube.${kind} PROPERTIES TIMEOUT 120 ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
    if(OCTOII_AMR_LAUNCHER)
      add_test(NAME AmrMhdTube.${kind}Two COMMAND ${amr_launcher} $<TARGET_FILE:${check}> ${amr_hpx_options} --sites=2)
      set_tests_properties(AmrMhdTube.${kind}Two PROPERTIES PROCESSORS 2 TIMEOUT 120
        ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
      add_test(NAME AmrMhdTube.${kind}Evolution COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_${kind}.py $<TARGET_FILE:octoII>
        --launcher "${OCTOII_AMR_LAUNCHER}")
      set_tests_properties(AmrMhdTube.${kind}Evolution PROPERTIES PROCESSORS 2 TIMEOUT 300)
    endif()
  endforeach()

  add_executable(amr_volume_mhd_restart_tests tests/test_amr_volume_mhd_restart.cpp)
  target_link_libraries(amr_volume_mhd_restart_tests PRIVATE amr_mhd_tube)
  target_compile_options(amr_volume_mhd_restart_tests PRIVATE ${CXX_FLAGS})
  if(OCTOII_AMR_LAUNCHER)
    set(ct_restart_launch --launcher "${OCTOII_AMR_LAUNCHER}")
    set(ct_restart_sites 2)
    if(OCTOII_AMR_THREE_LAUNCHER)
      list(APPEND ct_restart_launch --three "${OCTOII_AMR_THREE_LAUNCHER}")
      set(ct_restart_sites 3)
    endif()
    add_test(NAME AmrMhdTube.volume_mhd_restart COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_volume_mhd_restart.py
      $<TARGET_FILE:amr_volume_mhd_restart_tests> ${ct_restart_launch})
    set_tests_properties(AmrMhdTube.volume_mhd_restart PROPERTIES PROCESSORS ${ct_restart_sites} TIMEOUT 600
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
  endif()
endif()
