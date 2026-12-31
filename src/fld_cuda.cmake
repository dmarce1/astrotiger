# FLD has its own CUDA target. Keep kernels, flags and storage out of gravity.
add_library(fld_cuda STATIC src/fld_gpu.cu src/fld_material.cu src/fld_startup.cu)
set_target_properties(fld_cuda PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)
target_include_directories(fld_cuda PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(fld PRIVATE fld_cuda)
target_compile_definitions(fld PRIVATE OCTOII_FLD_CUDA)
set_property(SOURCE src/fld_run.cpp src/fld_amr_run.cpp
  APPEND PROPERTY COMPILE_DEFINITIONS OCTOII_FLD_CUDA)

if(BUILD_TESTING)
  add_executable(fld_cuda_tests tests/test_fld_cuda.cpp)
  target_include_directories(fld_cuda_tests PRIVATE ${PROJECT_SOURCE_DIR}/src)
  target_link_libraries(fld_cuda_tests PRIVATE fld GTest::gtest_main)
  gtest_discover_tests(fld_cuda_tests PROPERTIES RESOURCE_LOCK gpu)
  if(OCTOII_AMR_LAUNCHER)
    add_test(NAME AmrDistributed.FldCuda COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_fld_hpx.py $<TARGET_FILE:octoII>
      --launcher "${OCTOII_AMR_LAUNCHER}" --cuda)
    set_tests_properties(AmrDistributed.FldCuda PROPERTIES
      PROCESSORS 2 TIMEOUT 300 SKIP_RETURN_CODE 77 RESOURCE_LOCK gpu)
  endif()
endif()
