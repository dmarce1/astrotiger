# Shared-memory, distributed and accelerator paths share the same field layout.
add_library(grrad_execution STATIC src/grrad_parallel.cpp src/grrad_channels.cpp
  src/grrad_dispatch.cpp src/grrad_parallel_fld.cpp src/grrad_parallel_packets.cpp)
target_link_libraries(grrad_execution PUBLIC gr_radiation HPX::hpx)
target_link_libraries(octoII PRIVATE grrad_execution)

if(OCTOII_CUDA)
  add_library(grrad_kernels STATIC src/grrad_stencil.cu src/grrad_cg.cu src/grrad_cuda_moments.cu
    src/grrad_cuda_exchange.cu src/grrad_cuda_packets.cu
    src/grrad_cuda_compton.cu src/grrad_cuda_pairs.cu src/grrad_cuda_cooling.cu
    src/grrad_cuda_ps.cu src/grrad_cuda_three.cu src/grrad_cuda_stream.cu)
  target_include_directories(grrad_kernels PRIVATE ${PROJECT_SOURCE_DIR}/include)
  set_target_properties(grrad_kernels PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)
  target_sources(grrad_execution PRIVATE src/grrad_cuda_moments.cpp
    src/grrad_cuda_exchange.cpp src/grrad_cuda_packets.cpp src/grrad_cuda_ps.cpp
    src/grrad_cuda_stream.cpp)
  set_source_files_properties(src/grrad_cuda_stream.cpp PROPERTIES COMPILE_DEFINITIONS
    "OCTOII_M2_LATITUDES=${OCTOII_M2_LATITUDES};OCTOII_M3_LATITUDES=${OCTOII_M3_LATITUDES};OCTOII_M4_LATITUDES=${OCTOII_M4_LATITUDES}")
  target_compile_definitions(grrad_execution PUBLIC GRRAD_CUDA)
  target_link_libraries(grrad_execution PRIVATE grrad_kernels)
endif()

if(BUILD_TESTING)
  target_sources(grrad_tests PRIVATE tests/test_grrad_deposition.cpp)
  add_test(NAME Problems.GrRadOutput COMMAND ${CMAKE_COMMAND}
    -DPROGRAM=$<TARGET_FILE:octoII> -P ${PROJECT_SOURCE_DIR}/tests/grrad_output.cmake)
  add_library(grrad_collision_checks STATIC src/multigroup.cpp src/planck.cpp src/constants.cpp
    src/m2_closure.cpp src/m3_closure.cpp src/m3_slab.cpp src/m4_closure.cpp src/m4_slab.cpp)
  target_link_libraries(grrad_collision_checks PUBLIC grrad_execution)
  add_executable(grrad_parallel_tests tests/grrad_parallel.cpp tests/grrad_parallel_spectrum.cpp)
  target_link_libraries(grrad_parallel_tests PRIVATE grrad_collision_checks)
  add_test(NAME GrRadParallel.Local COMMAND grrad_parallel_tests --hpx:threads=1)
  set_tests_properties(GrRadParallel.Local PROPERTIES ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
  if(OCTOII_AMR_LAUNCHER)
    add_test(NAME GrRadParallel.Distributed COMMAND ${amr_launcher}
      $<TARGET_FILE:grrad_parallel_tests> ${amr_hpx_options})
    set_tests_properties(GrRadParallel.Distributed PROPERTIES PROCESSORS 2 TIMEOUT 300
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
  endif()
  if(OCTOII_CUDA)
    add_test(NAME GrRadParallel.Cuda COMMAND grrad_parallel_tests --hpx:threads=1)
    set_tests_properties(GrRadParallel.Cuda PROPERTIES RESOURCE_LOCK gpu SKIP_RETURN_CODE 77
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=1")
    if(OCTOII_AMR_LAUNCHER)
      add_test(NAME GrRadParallel.DistributedCuda COMMAND ${amr_launcher}
        $<TARGET_FILE:grrad_parallel_tests> ${amr_hpx_options})
      set_tests_properties(GrRadParallel.DistributedCuda PROPERTIES RESOURCE_LOCK gpu
        PROCESSORS 2 TIMEOUT 300 SKIP_RETURN_CODE 77 ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=1")
    endif()
    add_library(grrad_deposition_device STATIC tests/grrad_deposition.cu)
    set_target_properties(grrad_deposition_device PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)
    add_executable(grrad_cuda_tests tests/test_grrad_cuda_moments.cpp tests/test_grrad_deposition.cpp
      tests/test_grrad_cuda_exchange.cpp tests/test_grrad_cuda_packets.cpp
      tests/test_grrad_cuda_pairs.cpp tests/test_grrad_cuda_implicit.cpp
      tests/test_grrad_cuda_ps.cpp tests/test_grrad_cuda_three.cpp
      tests/test_grrad_cuda_cooling.cpp tests/test_grrad_cuda_leptons.cpp)
    target_link_libraries(grrad_cuda_tests PRIVATE grrad_collision_checks grrad_deposition_device GTest::gtest_main)
    gtest_discover_tests(grrad_cuda_tests PROPERTIES RESOURCE_LOCK gpu)
  endif()
endif()
