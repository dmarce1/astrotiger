# Copyright (c) 2026 AUTHORS
# Distributed under the Boost Software License, Version 1.0.

find_package(Threads REQUIRED)
add_executable(stacktrace_fixture fixture.cpp)
target_link_libraries(stacktrace_fixture PRIVATE octoII_stacktrace Threads::Threads)

foreach(fixture hpx_fixture worker_traps)
  add_executable(stacktrace_${fixture} ${fixture}.cpp
    "${PROJECT_SOURCE_DIR}/src/main.cpp" "${PROJECT_SOURCE_DIR}/src/util.cpp")
  target_link_libraries(stacktrace_${fixture} PRIVATE
    HPX::hpx HPX::wrap_main octoII_stacktrace ${OCTOII_STACKTRACE_LIBRARY})
endforeach()

# Keep source locations available in the fixtures even for Release builds.
foreach(target stacktrace_fixture stacktrace_hpx_fixture)
  set_target_properties(${target} PROPERTIES ENABLE_EXPORTS ON)
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(${target} PRIVATE -g -fno-omit-frame-pointer -fno-optimize-sibling-calls)
  endif()
endforeach()

add_test(NAME Stacktrace.Lifecycle COMMAND stacktrace_fixture lifecycle)
add_test(NAME Stacktrace.Startup COMMAND stacktrace_hpx_fixture
  --hpx:threads=1 --hpx:use-process-mask --hpx:bind=none)
set_tests_properties(Stacktrace.Lifecycle Stacktrace.Startup PROPERTIES
  TIMEOUT 30 LABELS stacktrace ENVIRONMENT "APEX_DISABLE=1")

add_test(NAME Stacktrace.WorkerTraps COMMAND stacktrace_worker_traps
  --hpx:threads=2 --hpx:use-process-mask --hpx:bind=compact)
set_tests_properties(Stacktrace.WorkerTraps PROPERTIES
  TIMEOUT 30 PROCESSORS 2 LABELS stacktrace ENVIRONMENT "APEX_DISABLE=1"
  SKIP_REGULAR_EXPRESSION "Hardware floating-point traps unavailable")

find_package(Python3 QUIET COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  function(stacktrace_test name mode target)
    add_test(NAME Stacktrace.${name} COMMAND ${Python3_EXECUTABLE}
      "${CMAKE_CURRENT_SOURCE_DIR}/run.py" ${mode} $<TARGET_FILE:${target}>)
    set_tests_properties(Stacktrace.${name} PROPERTIES
      TIMEOUT 60 LABELS stacktrace ENVIRONMENT "APEX_DISABLE=1")
  endfunction()
  stacktrace_test(ThreadCrash thread-crash stacktrace_fixture)
  stacktrace_test(BlockedDiagnostic blocked stacktrace_fixture)
  stacktrace_test(FloatingPoint fpe stacktrace_hpx_fixture)
  if(HPX_WITH_NETWORKING AND HPX_WITH_PARCELPORT_TCP)
    stacktrace_test(Distributed distributed stacktrace_hpx_fixture)
    stacktrace_test(DistributedCrash distributed-crash stacktrace_hpx_fixture)
    set_tests_properties(Stacktrace.Distributed Stacktrace.DistributedCrash PROPERTIES
      PROCESSORS 2 RUN_SERIAL TRUE)
  endif()
endif()
