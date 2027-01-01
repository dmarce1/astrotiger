# Called after the project enables CUDA. The typed bridge stays in the
# host library, so NVCC never has to parse Boost.Units or HPX.
add_library(mcfld_cuda STATIC src/mcfld/cuda_transport.cu src/mcfld/cuda_diffusion.cu
  src/mcfld/cuda_geometry.cu)
target_include_directories(mcfld_cuda PRIVATE ${PROJECT_SOURCE_DIR}/include)
set_target_properties(mcfld_cuda PROPERTIES CUDA_STANDARD 20 CUDA_STANDARD_REQUIRED ON)
target_sources(mcfld PRIVATE src/mcfld/cuda_transport.cpp)
target_compile_definitions(mcfld PUBLIC OCTOII_MCFLD_CUDA)
target_link_libraries(mcfld PRIVATE mcfld_cuda)

if(BUILD_TESTING)
  add_executable(mcfld_cuda_tests tests/test_mcfld_cuda.cpp)
  target_link_libraries(mcfld_cuda_tests PRIVATE mcfld GTest::gtest_main)
  gtest_discover_tests(mcfld_cuda_tests PROPERTIES RESOURCE_LOCK gpu)
  problem_test(McfldCudaAmr --run.problem=mcfld --grid.cellsPerAxis=4 --amr.levels=1
    --amr.regridInterval=1 --mcfld.cuda=true --run.finalTime=0.04)
  set_tests_properties(Problems.McfldCudaAmr PROPERTIES RESOURCE_LOCK gpu
    SKIP_REGULAR_EXPRESSION "MCFLD CUDA backend requested but no usable device is available"
    PASS_REGULAR_EXPRESSION "backend=cuda .*level=1")
  problem_test(McfldCudaCutAmr --run.problem=mcfld --grid.cellsPerAxis=4 --amr.levels=1
    --amr.subcycle=true --mcfld.subcellInterface=true --mcfld.cuda=true --run.finalTime=0.04)
  set_tests_properties(Problems.McfldCudaCutAmr PROPERTIES RESOURCE_LOCK gpu
    SKIP_REGULAR_EXPRESSION "MCFLD CUDA backend requested but no usable device is available"
    PASS_REGULAR_EXPRESSION "backend=cuda .*level=1 .*radiation_steps=4 ")
  set(mcfld_cut_environment "APEX_DISABLE=1;OCTOII_CUDA=1;OCTOII_MCFLD_CHECKPOINT=run_production_cuda")
  add_test(NAME McfldCuda.CutRestart COMMAND check_mcfld_packet_owners
    --hpx:threads=1 --hpx:use-process-mask)
  set_tests_properties(McfldCuda.CutRestart PROPERTIES RESOURCE_LOCK gpu TIMEOUT 180
    SKIP_REGULAR_EXPRESSION "MCFLD CUDA backend requested but no usable device is available"
    ENVIRONMENT "${mcfld_cut_environment}")
  if(OCTOII_AMR_LAUNCHER)
    add_test(NAME AmrDistributed.McfldCudaCuts COMMAND ${amr_launcher}
      $<TARGET_FILE:check_mcfld_packet_owners> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.McfldCudaCuts PROPERTIES PROCESSORS 2 TIMEOUT 240
      RESOURCE_LOCK gpu ENVIRONMENT "${mcfld_cut_environment}"
      SKIP_REGULAR_EXPRESSION "Distributed MCFLD CUDA requires a usable device")
    add_test(NAME AmrDistributed.McfldCuda COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/check_mcfld_hpx.py $<TARGET_FILE:octoII>
      --launcher "${OCTOII_AMR_LAUNCHER}" --cuda)
    set_tests_properties(AmrDistributed.McfldCuda PROPERTIES PROCESSORS 2 TIMEOUT 300
      RESOURCE_LOCK gpu
      SKIP_REGULAR_EXPRESSION "MCFLD CUDA backend requested but no usable device is available")
  endif()
endif()
