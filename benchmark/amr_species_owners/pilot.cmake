# Optional HPX pilot. Pass this file as CMAKE_PROJECT_octoII_INCLUDE.
function(add_species_owner_check)
  if(NOT OCTOII_HELMHOLTZ OR NOT OCTOII_NUCLEAR_NETWORK STREQUAL "aprox13")
    message(FATAL_ERROR "Select Helmholtz and aprox13 for the species owner check")
  endif()
  add_library(h3_gas STATIC EXCLUDE_FROM_ALL src/amr_gas.cpp src/amr_resident.cpp
    src/amr_launch.cpp src/constants.cpp src/random.cpp src/util.cpp)
  target_include_directories(h3_gas PUBLIC src)
  target_compile_options(h3_gas PUBLIC ${CXX_FLAGS} -ffunction-sections -fdata-sections)
  target_link_libraries(h3_gas PUBLIC amr_hydro lpt gravity dark_matter amr_parallel
    astro_nuclear ${OCTOII_STACKTRACE_LIBRARY})
  add_executable(check_amr_species_owners EXCLUDE_FROM_ALL tests/check_amr_species_owners.cpp)
  target_link_libraries(check_amr_species_owners PRIVATE h3_gas)
  target_link_options(check_amr_species_owners PRIVATE -Wl,--gc-sections)
  if(BUILD_TESTING)
    add_test(NAME AmrSpecies.Parcels COMMAND check_amr_species_owners
      --hpx:threads=1 --hpx:use-process-mask --sites=1)
    add_test(NAME AmrSpecies.Evolve COMMAND check_amr_species_owners
      --hpx:threads=1 --hpx:use-process-mask --sites=1 --evolve)
    set_tests_properties(AmrSpecies.Parcels AmrSpecies.Evolve PROPERTIES TIMEOUT 90
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
    if(OCTOII_AMR_LAUNCHER)
      add_test(NAME AmrSpecies.TwoOwners COMMAND ${amr_launcher}
        $<TARGET_FILE:check_amr_species_owners> ${amr_hpx_options} --sites=2)
      add_test(NAME AmrSpecies.EvolveTwo COMMAND ${amr_launcher}
        $<TARGET_FILE:check_amr_species_owners> ${amr_hpx_options} --sites=2 --evolve)
      set_tests_properties(AmrSpecies.TwoOwners AmrSpecies.EvolveTwo PROPERTIES PROCESSORS 2 TIMEOUT 120
        ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
    endif()
  endif()
endfunction()
cmake_language(DEFER CALL add_species_owner_check)
