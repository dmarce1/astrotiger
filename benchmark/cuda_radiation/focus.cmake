# Apply only to isolated comparison builds. Keep production compiler flags
# and dependencies, but build just the HPX-only radiation test subset.
function(radiation_targets)
  string(TOUPPER "${PROJECT_NAME}" prefix)
  set_property(TARGET astro_cuda PROPERTY SOURCES src/cuda_backend.cu src/cuda_radiation.cu)
  set_property(TARGET cuda_tests PROPERTY SOURCES
    tests/test_cuda_radiation.cpp src/m2_transport.cpp src/m2_closure.cpp
    src/m3_closure.cpp src/m3_slab.cpp src/constants.cpp src/opacities.cpp src/radiation.cpp src/random.cpp)
  if(EXISTS "${PROJECT_SOURCE_DIR}/src/m4_closure.cpp")
    target_sources(cuda_tests PRIVATE src/m4_closure.cpp src/m4_slab.cpp)
  endif()
  set_property(TARGET cuda_tests PROPERTY LINK_LIBRARIES
    astro_cuda GTest::gtest_main HPX::hpx grid_io dg_transforms ${${prefix}_STACKTRACE_LIBRARY})
  add_executable(split "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/split.cpp")
  target_link_libraries(split PRIVATE astro_cuda HPX::hpx grid_io dg_transforms ${${prefix}_STACKTRACE_LIBRARY})
  add_library(wrap OBJECT "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/wrap.cu")
  add_executable(audit "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/audit.cpp" $<TARGET_OBJECTS:wrap>)
  set_target_properties(wrap PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)
  target_compile_options(audit PRIVATE $<$<COMPILE_LANGUAGE:CXX>:-march=native>)
  target_include_directories(audit PRIVATE "${PROJECT_SOURCE_DIR}/include")
  target_link_libraries(audit PRIVATE astro_cuda HPX::hpx ${${prefix}_STACKTRACE_LIBRARY})
  target_link_options(audit PRIVATE -Wl,--wrap=cudaMalloc,--wrap=cudaFree,--wrap=cudaMemcpy,--wrap=cudaGetDevice)
  if(REUSE)
    target_compile_definitions(audit PRIVATE REUSE=1)
  endif()
endfunction()
cmake_language(DEFER CALL radiation_targets)
