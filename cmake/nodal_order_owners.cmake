# Exercise the production owner dispatch with exactly two HPX localities.
if(BUILD_TESTING AND OCTOII_AMR_LAUNCHER)
  add_executable(check_nodal_order_owners
    tests/check_nodal_order_owners.cpp src/nodal_amr_workers.cpp)
  target_include_directories(check_nodal_order_owners PRIVATE src)
  target_link_libraries(check_nodal_order_owners PRIVATE amr_parallel)
  target_compile_options(check_nodal_order_owners PRIVATE ${CXX_FLAGS}
    $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)
  add_test(NAME AmrDistributed.NodalOrderOwners COMMAND ${amr_launcher}
    $<TARGET_FILE:check_nodal_order_owners> ${amr_hpx_options})
  set_tests_properties(AmrDistributed.NodalOrderOwners PROPERTIES PROCESSORS 2 TIMEOUT 420
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endif()
