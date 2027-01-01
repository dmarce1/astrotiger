if(BUILD_TESTING AND Python3_Interpreter_FOUND)
  function(octoii_catalog_check name suite)
    add_test(NAME AmrDistributed.Catalog${name} COMMAND ${Python3_EXECUTABLE} -B
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_catalog.py $<TARGET_FILE:octoII> --${suite})
    set_tests_properties(AmrDistributed.Catalog${name} PROPERTIES TIMEOUT 180)
  endfunction()
  octoii_catalog_check(FixedHydro fixed-hydro)
  octoii_catalog_check(Slab slab)
  octoii_catalog_check(Transport transport)
  octoii_catalog_check(VolumePulse volume-pulse)
  octoii_catalog_check(VolumeSlab volume-slab)
  octoii_catalog_check(VolumeSource volume-source)
  set_tests_properties(AmrDistributed.CatalogVolumeSource PROPERTIES TIMEOUT 600)
  octoii_catalog_check(Radiation radiation)
  add_test(NAME AmrDistributed.Radiation.GaussianLocal COMMAND ${Python3_EXECUTABLE} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_gaussian_fv.py $<TARGET_FILE:octoII>)
  set_tests_properties(AmrDistributed.Radiation.GaussianLocal PROPERTIES TIMEOUT 180)
  add_executable(check_amr_pn_cartesian tests/check_amr_pn_cartesian.cpp src/pn_cartesian.cpp)
  target_link_libraries(check_amr_pn_cartesian PRIVATE amr_parallel)
  target_include_directories(check_amr_pn_cartesian PRIVATE ${PROJECT_SOURCE_DIR}/src)
  add_test(NAME AmrDistributed.Radiation.P1Local COMMAND check_amr_pn_cartesian --sites=1
    --hpx:threads=1 --hpx:use-process-mask --hpx:bind=none)
  if(OCTOII_AMR_LAUNCHER AND OCTOII_AMR_THREE_LAUNCHER)
    function(octoii_radiation_check name script)
      add_test(NAME AmrDistributed.Radiation.${name} COMMAND ${Python3_EXECUTABLE} -B
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_amr_${script}.py $<TARGET_FILE:octoII>
        --launcher "${OCTOII_AMR_LAUNCHER}" --three "${OCTOII_AMR_THREE_LAUNCHER}" ${ARGN})
      set_tests_properties(AmrDistributed.Radiation.${name} PROPERTIES PROCESSORS 3 TIMEOUT 900)
    endfunction()
    foreach(problem IN ITEMS pn_exchange diffusion_cli dusty_shell advected_pulse emitting_sphere
        ensman equilibrium_sphere gaussian_fv gaussian_moments gray_slab marshak planar_radiation
        pn_cartesian pn_cube pn_pulse pn_zero radiating_blast radiative_acoustic su_olson)
      octoii_radiation_check(${problem} ${problem})
    endforeach()
    # Each optics case already checks both layouts and one, two and three owners.
    # Bound each independently so a slow case cannot hide the rest.
    foreach(profile IN ITEMS line_source crossing_beams single_shadow double_shadow)
      foreach(degree RANGE 1 4)
        octoii_radiation_check(plane_optics.${profile}_m${degree} plane_optics
          --case ${profile}_m${degree})
        if(NOT profile STREQUAL "line_source" AND
            NOT (profile STREQUAL "single_shadow" AND degree EQUAL 4))
          octoii_radiation_check(volume_optics.${profile}_3d_m${degree} volume_optics
            --case ${profile}_3d_m${degree})
        endif()
      endforeach()
    endforeach()
    foreach(sites IN ITEMS 2 3)
      if(sites EQUAL 2)
        separate_arguments(launcher NATIVE_COMMAND "${OCTOII_AMR_LAUNCHER}")
      else()
        separate_arguments(launcher NATIVE_COMMAND "${OCTOII_AMR_THREE_LAUNCHER}")
      endif()
      add_test(NAME AmrDistributed.Radiation.P1Owners${sites} COMMAND ${launcher}
        $<TARGET_FILE:check_amr_pn_cartesian> --sites=${sites} --hpx:localities=${sites}
        --hpx:threads=1 --hpx:use-process-mask --hpx:bind=none --hpx:ini=hpx.parcel.mpi.enable=1)
      set_tests_properties(AmrDistributed.Radiation.P1Owners${sites} PROPERTIES PROCESSORS ${sites} TIMEOUT 180)
    endforeach()
    foreach(profile IN ITEMS dusty_shell radiating_blast)
      foreach(degree RANGE 1 3)
        octoii_radiation_check(volume_shell.${profile}_3d_m${degree} volume_shell
          --case ${profile}_3d_m${degree})
      endforeach()
    endforeach()
  endif()
endif()
