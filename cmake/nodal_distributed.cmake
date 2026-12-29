# The production Euler test uses the same HPX launchers as the other AMR tests.
include_guard(GLOBAL)
function(octoii_nodal_distributed_check)
  if(NOT BUILD_TESTING OR NOT OCTOII_AMR_LAUNCHER OR NOT TARGET check_nodal_output)
    return()
  endif()
  set(OCTOII_NODAL_SINGLE_LAUNCHER "" CACHE STRING "Optional single-site Q3 process wrapper")
  set(launch --launcher "${OCTOII_AMR_LAUNCHER}" "--one=${OCTOII_NODAL_SINGLE_LAUNCHER}")
  set(sites 2)
  if(OCTOII_AMR_THREE_LAUNCHER)
    list(APPEND launch --three "${OCTOII_AMR_THREE_LAUNCHER}")
    set(sites 3)
  endif()
  add_test(NAME AmrDistributed.NodalEuler COMMAND ${Python3_EXECUTABLE} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_nodal_distributed.py
    $<TARGET_FILE:octoII> $<TARGET_FILE:check_nodal_output> ${launch})
  set_tests_properties(AmrDistributed.NodalEuler PROPERTIES PROCESSORS ${sites} TIMEOUT 600
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endfunction()
octoii_nodal_distributed_check()

add_executable(check_nodal_convergence tests/check_nodal_convergence.cpp)
target_include_directories(check_nodal_convergence PRIVATE include src)
target_compile_options(check_nodal_convergence PRIVATE ${CXX_FLAGS})
add_test(NAME NodalAmr.Convergence COMMAND check_nodal_convergence)
set_tests_properties(NodalAmr.Convergence PROPERTIES TIMEOUT 240)
include(cmake/nodal_order_owners.cmake)
