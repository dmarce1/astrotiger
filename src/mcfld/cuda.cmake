# Called after the project enables CUDA. The typed bridge stays in the
# host library, so NVCC never has to parse Boost.Units or HPX.
add_library(mcfld_cuda STATIC src/mcfld/cuda_transport.cu src/mcfld/cuda_diffusion.cu)
target_include_directories(mcfld_cuda PRIVATE ${PROJECT_SOURCE_DIR}/include)
set_target_properties(mcfld_cuda PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)
target_compile_options(mcfld_cuda PRIVATE $<$<CUDA_COMPILER_ID:NVIDIA>:--fmad=false>)
target_sources(mcfld PRIVATE src/mcfld/cuda_transport.cpp)
target_compile_definitions(mcfld PUBLIC ASTROTIGER_MCFLD_CUDA)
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
endif()
