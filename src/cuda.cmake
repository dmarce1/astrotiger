# Compile device code separately. HPX, the host SIMD headers and -march=native
# are only needed by the C++23 adapters, never by nvcc.
enable_language(CUDA)
add_library(astro_cuda STATIC
  src/cuda_backend.cu src/cuda_gravity.cu src/cuda_hydro.cu src/cuda_weno.cu
  src/cuda_slab_poisson.cu src/cuda_slab_gas.cu src/cuda_slab_particles.cu src/cuda_owner_gravity.cu
  src/cuda_euler_field.cu src/cuda_euler_work.cu src/cuda_euler_remap.cu
  src/cuda_mhd.cu src/cuda_radiation.cu src/cuda_species.cu src/cuda_species_volume.cu
  src/cuda_species_positivity.cu)
if(TARGET ${OCTOII_LOCAL_FFTW})
  find_package(CUDAToolkit REQUIRED)
  target_sources(astro_cuda PRIVATE src/cuda_p3m_mesh.cu src/cuda_p3m_pairs.cu)
  target_link_libraries(astro_cuda PRIVATE CUDA::cufft)
  target_link_libraries(dark_matter PUBLIC astro_cuda)
endif()
target_include_directories(astro_cuda PUBLIC ${PROJECT_SOURCE_DIR}/include)
set_target_properties(astro_cuda PROPERTIES CUDA_STANDARD 20 CUDA_STANDARD_REQUIRED ON)
target_sources(astro_cuda PRIVATE src/cuda_radiation_exchange.cu)
# The strict slab differential compares each stored double. Keep multiply and
# add separate on both sides of the shared implicit solve.
set_property(SOURCE src/cuda_radiation_exchange.cu APPEND PROPERTY COMPILE_OPTIONS
  "$<$<CUDA_COMPILER_ID:NVIDIA>:--fmad=false;--ftz=false;--prec-div=true;--prec-sqrt=true>")
set_property(SOURCE src/radiation.cpp APPEND PROPERTY COMPILE_OPTIONS
  "$<$<COMPILE_LANG_AND_ID:CXX,GNU,Clang,AppleClang>:-ffp-contract=off>")
target_compile_definitions(astro_cuda INTERFACE OCTOII_CUDA)
set_property(SOURCE src/periodic_radiation.cpp src/amr_radiation_launch.cpp src/m2_transport.cpp src/cuda_radiation.cu
  APPEND PROPERTY COMPILE_DEFINITIONS
  OCTOII_M2_LATITUDES=${OCTOII_M2_LATITUDES}
  OCTOII_M3_LATITUDES=${OCTOII_M3_LATITUDES})

target_link_libraries(grid_io INTERFACE astro_cuda)
foreach(target gravity amr_mhd amr_parallel)
  target_link_libraries(${target} PRIVATE astro_cuda)
endforeach()
if(BUILD_TESTING)
  if(TARGET ${OCTOII_LOCAL_FFTW})
    add_executable(cuda_p3m_tests tests/test_cuda_p3m.cpp src/constants.cpp src/random.cpp)
    target_link_libraries(cuda_p3m_tests PRIVATE astro_cuda gravity dark_matter amr_hydro
      GTest::gtest_main HPX::hpx grid_io ${OCTOII_STACKTRACE_LIBRARY})
    gtest_discover_tests(cuda_p3m_tests PROPERTIES ENVIRONMENT "APEX_DISABLE=1" RESOURCE_LOCK gpu)
    if(OCTOII_AMR_LAUNCHER AND OCTOII_DISTRIBUTED_GRAVITY)
      add_test(NAME AmrDistributed.CudaP3M COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/check_dark_matter_distributed.py
        $<TARGET_FILE:octoII> --launcher "${OCTOII_AMR_LAUNCHER}" --p3m)
      add_test(NAME AmrDistributed.CudaP3MMixed COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/check_mixed_p3m.py
        $<TARGET_FILE:octoII> --compare $<TARGET_FILE:compare_patch_fields> ${dm_check_args})
      set_tests_properties(AmrDistributed.CudaP3M AmrDistributed.CudaP3MMixed PROPERTIES
        PROCESSORS 2 TIMEOUT 600 RESOURCE_LOCK gpu ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=1"
        SKIP_REGULAR_EXPRESSION "OCTOII_CUDA=1 requires an accessible CUDA device")
      add_test(NAME AmrDistributed.CudaTreePM COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/check_dark_matter_distributed.py
        $<TARGET_FILE:octoII> --launcher "${OCTOII_AMR_LAUNCHER}" --treepm)
      add_test(NAME AmrDistributed.CudaTreePMMixed COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/check_mixed_p3m.py
        $<TARGET_FILE:octoII> --compare $<TARGET_FILE:compare_patch_fields> ${dm_check_args} --treepm)
      set_tests_properties(AmrDistributed.CudaTreePM AmrDistributed.CudaTreePMMixed PROPERTIES
        PROCESSORS 2 TIMEOUT 600 RESOURCE_LOCK gpu ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=1"
        SKIP_REGULAR_EXPRESSION "OCTOII_CUDA=1 requires an accessible CUDA device")
    endif()
  endif()
  add_executable(cuda_euler_work_checks tests/cuda_euler_work.cu)
  # The CUDA link driver can be the host compiler. Keep nvcc-only
  # flags on compilation and let CMake supply the CUDA runtime at link.
  set_target_properties(cuda_euler_work_checks PROPERTIES LINKER_LANGUAGE CXX
    CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)
  target_include_directories(cuda_euler_work_checks PRIVATE ${PROJECT_SOURCE_DIR}/src)
  target_link_libraries(cuda_euler_work_checks PRIVATE astro_cuda)
  add_test(NAME AmrGravity.CudaColdMortarWork COMMAND cuda_euler_work_checks)
  set_tests_properties(AmrGravity.CudaColdMortarWork PROPERTIES SKIP_RETURN_CODE 77 RESOURCE_LOCK gpu)
  add_executable(cuda_weno_tests tests/test_cuda_weno.cpp tests/test_cuda_weno_modes.cpp
    tests/test_cuda_weno_amr.cpp tests/test_cuda_weno_mhd.cpp)
  target_link_libraries(cuda_weno_tests PRIVATE astro_cuda amr_hydro amr_mhd
    GTest::gtest_main HPX::hpx grid_io ${OCTOII_STACKTRACE_LIBRARY})
  gtest_discover_tests(cuda_weno_tests PROPERTIES ENVIRONMENT "APEX_DISABLE=1" RESOURCE_LOCK gpu)
  add_executable(cuda_tests tests/test_cuda_backend.cpp tests/test_cuda_gravity.cpp
    tests/test_cuda_hydro.cpp tests/test_cuda_mhd.cpp tests/test_cuda_radiation.cpp
    tests/test_cuda_residency.cpp tests/test_cuda_limiter.cpp tests/test_cuda_mhd_faces.cpp
    tests/test_cuda_mhd_subcycle.cpp tests/test_cuda_species.cpp tests/test_cuda_species_positivity.cpp
    src/periodic_radiation.cpp src/amr_radiation_launch.cpp src/m2_transport.cpp src/m3_slab.cpp src/m2_closure.cpp
    src/m3_closure.cpp src/m4_closure.cpp src/m4_slab.cpp src/constants.cpp src/opacities.cpp src/radiation.cpp src/random.cpp)
  target_sources(cuda_tests PRIVATE tests/test_cuda_radiation_exchange.cpp)
  target_link_libraries(cuda_tests PRIVATE astro_cuda gravity amr_hydro amr_mhd
    GTest::gtest_main HPX::hpx grid_io ${OCTOII_STACKTRACE_LIBRARY})
  gtest_discover_tests(cuda_tests PROPERTIES ENVIRONMENT "APEX_DISABLE=1" RESOURCE_LOCK gpu)
  add_executable(cuda_gravity_hpx EXCLUDE_FROM_ALL tests/cuda_gravity_hpx.cpp
    src/amr_launch.cpp src/constants.cpp)
  target_link_libraries(cuda_gravity_hpx PRIVATE amr_hydro dark_matter gravity
    HPX::hpx grid_io ${OCTOII_STACKTRACE_LIBRARY})
  if(OCTOII_AMR_LAUNCHER)
    set_property(TARGET cuda_gravity_hpx PROPERTY EXCLUDE_FROM_ALL FALSE)
    add_test(NAME AmrDistributed.CudaGravity COMMAND ${amr_launcher}
      ${CMAKE_COMMAND} -E env OCTOII_CUDA=1 APEX_DISABLE=1
      $<TARGET_FILE:cuda_gravity_hpx> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.CudaGravity PROPERTIES PROCESSORS 2 TIMEOUT 600 RESOURCE_LOCK gpu)
    add_test(NAME AmrDistributed.CudaHydro COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/check_cuda_patches.py $<TARGET_FILE:octoII>
      --compare $<TARGET_FILE:compare_patch_fields> --launcher "${OCTOII_AMR_LAUNCHER}")
    set_tests_properties(AmrDistributed.CudaHydro PROPERTIES PROCESSORS 2 TIMEOUT 600 RESOURCE_LOCK gpu)
    add_test(NAME AmrDistributed.CudaSpecies COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/check_species_hpx.py $<TARGET_FILE:octoII>
      --launcher "${OCTOII_AMR_LAUNCHER}" --cuda)
    set_tests_properties(AmrDistributed.CudaSpecies PROPERTIES PROCESSORS 2 TIMEOUT 600
      SKIP_RETURN_CODE 77 RESOURCE_LOCK "gpu;species_hpx")
  endif()
endif()
