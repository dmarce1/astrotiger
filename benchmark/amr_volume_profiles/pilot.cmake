# Optional owner check. Pass this file as CMAKE_PROJECT_octoII_INCLUDE.
function(add_volume_profile_check)
  add_executable(check_amr_volume_profiles EXCLUDE_FROM_ALL tests/check_amr_volume_profiles.cpp
    tests/check_amr_volume_acoustic.cpp tests/check_amr_volume_transport.cpp
    src/amr_gas.cpp src/amr_resident.cpp src/amr_launch.cpp src/constants.cpp src/random.cpp src/util.cpp)
  target_include_directories(check_amr_volume_profiles PRIVATE src)
  target_compile_options(check_amr_volume_profiles PRIVATE ${CXX_FLAGS} -ffunction-sections -fdata-sections)
  target_link_libraries(check_amr_volume_profiles PRIVATE amr_hydro lpt gravity dark_matter amr_parallel
    ${OCTOII_STACKTRACE_LIBRARY})
  if(TARGET astro_nuclear)
    target_link_libraries(check_amr_volume_profiles PRIVATE astro_nuclear)
  endif()
  target_link_options(check_amr_volume_profiles PRIVATE -Wl,--gc-sections)
  if(BUILD_TESTING)
    set(prefix "${CMAKE_CURRENT_BINARY_DIR}/volume_profiles_")
    add_test(NAME AmrVolume.One COMMAND check_amr_volume_profiles
      --hpx:threads=1 --hpx:use-process-mask --sites=1 --prefix=${prefix})
    set_tests_properties(AmrVolume.One PROPERTIES TIMEOUT 120 FIXTURES_SETUP volume_checkpoint
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
    add_test(NAME AmrVolume.AcousticOne COMMAND check_amr_volume_profiles
      --hpx:threads=1 --hpx:use-process-mask --sites=1 --prefix=${prefix} --acoustic --end=0.02)
    set_tests_properties(AmrVolume.AcousticOne PROPERTIES TIMEOUT 180 FIXTURES_SETUP acoustic_checkpoint
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
    add_test(NAME AmrVolume.TransportOne COMMAND check_amr_volume_profiles
      --hpx:threads=1 --hpx:use-process-mask --sites=1 --prefix=${prefix} --transport)
    set_tests_properties(AmrVolume.TransportOne PROPERTIES TIMEOUT 180 FIXTURES_SETUP air_checkpoint
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
    if(OCTOII_AMR_LAUNCHER)
      add_test(NAME AmrVolume.TransportTwo COMMAND ${amr_launcher}
        $<TARGET_FILE:check_amr_volume_profiles> ${amr_hpx_options} --sites=2 --prefix=${prefix} --transport)
      set_tests_properties(AmrVolume.TransportTwo PROPERTIES TIMEOUT 240 PROCESSORS 2
        FIXTURES_REQUIRED air_checkpoint ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
      if(OCTOII_AMR_TRANSPORT_SUSTAIN)
        add_test(NAME AmrVolume.TransportVortex COMMAND ${amr_launcher}
          $<TARGET_FILE:check_amr_volume_profiles> ${amr_hpx_options} --sites=2 --prefix=${prefix}ref_ --vortex-reference)
        set_tests_properties(AmrVolume.TransportVortex PROPERTIES TIMEOUT 1500 PROCESSORS 2
          ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
        add_test(NAME AmrVolume.TransportExtended COMMAND ${amr_launcher}
          $<TARGET_FILE:check_amr_volume_profiles> ${amr_hpx_options} --sites=2 --prefix=${prefix} --transport --sustain)
        set_tests_properties(AmrVolume.TransportExtended PROPERTIES TIMEOUT 2400 PROCESSORS 2
          FIXTURES_REQUIRED air_checkpoint ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
      endif()
      add_test(NAME AmrVolume.AcousticTwo COMMAND ${amr_launcher}
        $<TARGET_FILE:check_amr_volume_profiles> ${amr_hpx_options} --sites=2
        --prefix=${prefix} --acoustic --end=0.02)
      set_tests_properties(AmrVolume.AcousticTwo PROPERTIES TIMEOUT 240 PROCESSORS 2
        FIXTURES_REQUIRED acoustic_checkpoint ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
      if(OCTOII_AMR_ACOUSTIC_PERIOD)
        add_test(NAME AmrVolume.AcousticPeriod COMMAND ${amr_launcher}
          $<TARGET_FILE:check_amr_volume_profiles> ${amr_hpx_options} --sites=2
          --prefix=${prefix} --acoustic --end=1)
        set_tests_properties(AmrVolume.AcousticPeriod PROPERTIES TIMEOUT 2400 PROCESSORS 2
          FIXTURES_REQUIRED acoustic_checkpoint ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
      endif()
      add_test(NAME AmrVolume.Two COMMAND ${amr_launcher}
        $<TARGET_FILE:check_amr_volume_profiles> ${amr_hpx_options} --sites=2 --prefix=${prefix})
      set_tests_properties(AmrVolume.Two PROPERTIES TIMEOUT 180 PROCESSORS 2
        FIXTURES_REQUIRED volume_checkpoint ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
    endif()
  endif()
endfunction()
cmake_language(DEFER CALL add_volume_profile_check)
