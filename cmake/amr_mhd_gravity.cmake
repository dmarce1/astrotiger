# In script mode each command waits for a separate HPX lifetime, so a load
# cannot accidentally reuse an in-memory mesh, potential or owner partition.
if(CMAKE_SCRIPT_MODE_FILE)
  string(RANDOM LENGTH 16 ALPHABET 0123456789abcdef token)
  set(prefix "magnetic_${token}")
  function(restart_case sites file expected)
    if(sites EQUAL 2)
      set(command ${launcher} "${driver}" ${hpx_options})
    else()
      set(command "${driver}" --hpx:threads=1 --hpx:use-process-mask)
    endif()
    execute_process(COMMAND ${command} "Path=${file}" ${flags} ${ARGN}
      RESULT_VARIABLE status OUTPUT_VARIABLE report TIMEOUT 180)
    message("${report}")
    if(NOT status STREQUAL "0")
      message(FATAL_ERROR "Magnetic restart failed for ${file}, ${sites} sites, status ${status}")
    endif()
    if(expected)
      string(FIND "${report}" "${expected}" found)
      if(found EQUAL -1)
        message(FATAL_ERROR "Missing magnetic restart result: ${expected}")
      endif()
    endif()
  endfunction()
  if(DEFINED driver_case)
    restart_case(${sites} "${prefix}.driver" "PASS ${driver_case} sites=${sites} " ${case_arg})
    file(REMOVE "${prefix}.driver" "${prefix}.driver.stall")
    return()
  endif()
  if(sites EQUAL 2)
    restart_case(2 "${prefix}.two" "PASS save sites=2 " Save)
    restart_case(2 "${prefix}.two" "PASS load sites=2->2 " Same)
    restart_case(1 "${prefix}.two" "PASS load sites=2->1 ")
    restart_case(1 "${prefix}.one" "PASS save sites=1 " Save)
    restart_case(2 "${prefix}.one" "PASS load sites=1->2 ")
    file(REMOVE "${prefix}.two" "${prefix}.two.writer" "${prefix}.two.coarse2"
      "${prefix}.two.coarse1" "${prefix}.one.coarse2")
  else()
    restart_case(1 "${prefix}.one" "PASS save sites=1 " Save)
    restart_case(1 "${prefix}.one" "PASS load sites=1->1 " Same)
    restart_case(1 "${prefix}.bad" "" Reject)
    file(REMOVE "${prefix}.one.coarse1" "${prefix}.bad")
  endif()
  file(REMOVE "${prefix}.one" "${prefix}.one.writer")
  return()
endif()

# HPX worker options are selected on every locality before hpx::init.
add_executable(check_amr_mhd_gravity tests/check_amr_mhd_gravity.cpp)
target_link_libraries(check_amr_mhd_gravity PRIVATE amr_mhd dark_matter grid_io ${OCTOII_STACKTRACE_LIBRARY})
target_compile_options(check_amr_mhd_gravity PRIVATE ${CXX_FLAGS})

add_executable(check_amr_mhd_gravity_checkpoint tests/check_amr_mhd_gravity_checkpoint.cpp)
target_link_libraries(check_amr_mhd_gravity_checkpoint PRIVATE amr_mhd dark_matter grid_io ${OCTOII_STACKTRACE_LIBRARY})
target_compile_options(check_amr_mhd_gravity_checkpoint PRIVATE ${CXX_FLAGS}
  $<$<CONFIG:Debug>:-fsanitize=address,undefined -fno-omit-frame-pointer>)

function(magnetic_restart_tests name)
  foreach(suite IN ITEMS Amr AmrDistributed)
    if(suite STREQUAL "AmrDistributed")
      if(NOT OCTOII_AMR_LAUNCHER)
        continue()
      endif()
      set(sites 2)
    else()
      set(sites 1)
    endif()
    set(test "${suite}.MhdRestart${name}")
    add_test(NAME ${test} COMMAND "${CMAKE_COMMAND}"
      "-Ddriver=$<TARGET_FILE:check_amr_mhd_gravity_checkpoint>" "-Dflags=${ARGN}"
      "-Dsites=${sites}" "-Dlauncher=${amr_launcher}" "-Dhpx_options=${amr_hpx_options}"
      -P "${CMAKE_CURRENT_LIST_FILE}")
    set_tests_properties(${test} PROPERTIES TIMEOUT 960 PROCESSORS ${sites}
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
  endforeach()
endfunction()

foreach(magnetic_case IN ITEMS Modal Weno Ader WenoAder Glm GlmAder GlmWeno GlmWenoAder)
  set(magnetic_args)
  foreach(flag IN ITEMS Weno Ader Glm)
    if(magnetic_case MATCHES "${flag}")
      list(APPEND magnetic_args ${flag})
    endif()
  endforeach()
  magnetic_restart_tests(${magnetic_case} ${magnetic_args})
  magnetic_restart_tests(${magnetic_case}Subcycle ${magnetic_args} Subcycle)
  add_test(NAME Amr.MhdGravity${magnetic_case} COMMAND check_amr_mhd_gravity
    --hpx:threads=1 --hpx:use-process-mask ${magnetic_args})
  set_tests_properties(Amr.MhdGravity${magnetic_case} PROPERTIES TIMEOUT 180
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
  if(OCTOII_AMR_LAUNCHER)
    add_test(NAME AmrDistributed.MhdGravity${magnetic_case} COMMAND ${amr_launcher}
      $<TARGET_FILE:check_amr_mhd_gravity> ${amr_hpx_options} ${magnetic_args})
    set_tests_properties(AmrDistributed.MhdGravity${magnetic_case} PROPERTIES PROCESSORS 2 TIMEOUT 180
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
  endif()
endforeach()
unset(magnetic_args)
magnetic_restart_tests(ZeroB ZeroB Subcycle)


add_executable(check_amr_mhd_gravity_driver tests/check_amr_mhd_gravity_driver.cpp)
target_link_libraries(check_amr_mhd_gravity_driver PRIVATE amr_mhd dark_matter grid_io ${OCTOII_STACKTRACE_LIBRARY})
target_compile_options(check_amr_mhd_gravity_driver PRIVATE ${CXX_FLAGS})

function(magnetic_driver_test suite name sites case_arg driver_case)
  add_test(NAME "${suite}.MhdGravityDriver${name}" COMMAND "${CMAKE_COMMAND}"
    "-Ddriver=$<TARGET_FILE:check_amr_mhd_gravity_driver>" "-Dflags=${ARGN}"
    "-Dsites=${sites}" "-Dlauncher=${amr_launcher}" "-Dhpx_options=${amr_hpx_options}"
    "-Dcase_arg=${case_arg}" "-Ddriver_case=${driver_case}" -P "${CMAKE_CURRENT_FUNCTION_LIST_FILE}")
  set_tests_properties("${suite}.MhdGravityDriver${name}" PROPERTIES PROCESSORS ${sites} TIMEOUT 190
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
endfunction()

magnetic_driver_test(Amr ModalClocks 1 Clocks clocks)
magnetic_driver_test(Amr WenoAderGlmClocks 1 Clocks clocks Weno Ader Glm)
if(OCTOII_AMR_LAUNCHER)
  magnetic_driver_test(AmrDistributed ModalRetry 2 Retry retry)
  magnetic_driver_test(AmrDistributed WenoAderRetry 2 Retry retry Weno Ader)
endif()
