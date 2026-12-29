# Internal packet-owner verification and production uniform CPU distribution.
if(BUILD_TESTING)
  add_executable(check_mcfld_packet_owners tests/check_mcfld_packet_owners.cpp
    src/mcfld/packet_owners.cpp src/mcfld/packet_owners_checkpoint.cpp
    src/mcfld/packet_owners_thermal.cpp src/mcfld/packet_owners_hydro.cpp src/mcfld/distributed.cpp
    src/mcfld/distributed_diffusion.cpp src/mcfld/hpx_hydro.cpp)
  target_include_directories(check_mcfld_packet_owners PRIVATE src/mcfld)
  target_link_libraries(check_mcfld_packet_owners PRIVATE mcfld amr_parallel HPX::hpx)
  target_compile_options(check_mcfld_packet_owners PRIVATE ${CXX_FLAGS})
  add_test(NAME Mcfld.PacketOwners COMMAND check_mcfld_packet_owners
    --hpx:threads=1 --hpx:use-process-mask)
  set_tests_properties(Mcfld.PacketOwners PROPERTIES TIMEOUT 120
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
  add_test(NAME Mcfld.PacketRun COMMAND check_mcfld_packet_owners
    --hpx:threads=1 --hpx:use-process-mask)
  set_tests_properties(Mcfld.PacketRun PROPERTIES TIMEOUT 120
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_local")
  add_test(NAME Mcfld.ThermalOwners COMMAND check_mcfld_packet_owners
    --hpx:threads=1 --hpx:use-process-mask)
  set_tests_properties(Mcfld.ThermalOwners PROPERTIES TIMEOUT 120
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_thermal_local")
  add_test(NAME Mcfld.RetryOwners COMMAND check_mcfld_packet_owners
    --hpx:threads=1 --hpx:use-process-mask)
  set_tests_properties(Mcfld.RetryOwners PROPERTIES TIMEOUT 120
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_retry_local")
  add_test(NAME Mcfld.HydroOwners COMMAND check_mcfld_packet_owners
    --hpx:threads=1 --hpx:use-process-mask)
  set_tests_properties(Mcfld.HydroOwners PROPERTIES TIMEOUT 120
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_hydro_local")
  add_test(NAME Mcfld.SourceOwners COMMAND check_mcfld_packet_owners
    --hpx:threads=1 --hpx:use-process-mask)
  set_tests_properties(Mcfld.SourceOwners PROPERTIES TIMEOUT 120
    ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_source_local")
  if(OCTOII_AMR_LAUNCHER)
    add_test(NAME AmrDistributed.McfldUniform COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_mcfld_uniform.py $<TARGET_FILE:octoII>
      --launcher "${OCTOII_AMR_LAUNCHER}")
    set_tests_properties(AmrDistributed.McfldUniform PROPERTIES PROCESSORS 2 TIMEOUT 240)
    add_test(NAME AmrDistributed.McfldAdaptive_two COMMAND ${amr_launcher}
      $<TARGET_FILE:check_mcfld_packet_owners> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.McfldAdaptive_two PROPERTIES PROCESSORS 2 TIMEOUT 120
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_adaptive_two")
    add_test(NAME AmrDistributed.McfldDiffusion_two COMMAND ${amr_launcher}
      $<TARGET_FILE:check_mcfld_packet_owners> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.McfldDiffusion_two PROPERTIES PROCESSORS 2 TIMEOUT 120
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_diffusion_two")
    add_test(NAME AmrDistributed.McfldPacketOwners COMMAND ${amr_launcher}
      $<TARGET_FILE:check_mcfld_packet_owners> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.McfldPacketOwners PROPERTIES PROCESSORS 2 TIMEOUT 120
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0")
    add_test(NAME AmrDistributed.McfldSave2 COMMAND ${amr_launcher}
      $<TARGET_FILE:check_mcfld_packet_owners> ${amr_hpx_options})
    add_test(NAME Mcfld.Restore1 COMMAND check_mcfld_packet_owners
      --hpx:threads=1 --hpx:use-process-mask)
    add_test(NAME AmrDistributed.McfldRestore2 COMMAND ${amr_launcher}
      $<TARGET_FILE:check_mcfld_packet_owners> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.McfldSave2 PROPERTIES PROCESSORS 2 TIMEOUT 120
      FIXTURES_SETUP mcfld_owner_restart
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=write")
    set_tests_properties(Mcfld.Restore1 PROPERTIES TIMEOUT 120
      FIXTURES_REQUIRED mcfld_owner_restart
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=one")
    set_tests_properties(AmrDistributed.McfldRestore2 PROPERTIES PROCESSORS 2 TIMEOUT 120
      FIXTURES_REQUIRED mcfld_owner_restart
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=two")
    add_test(NAME AmrDistributed.McfldPacketRun COMMAND ${amr_launcher}
      $<TARGET_FILE:check_mcfld_packet_owners> ${amr_hpx_options})
    add_test(NAME Mcfld.PacketRunRestart1 COMMAND check_mcfld_packet_owners
      --hpx:threads=1 --hpx:use-process-mask)
    add_test(NAME AmrDistributed.McfldPacketRunRestart2 COMMAND ${amr_launcher}
      $<TARGET_FILE:check_mcfld_packet_owners> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.McfldPacketRun PROPERTIES PROCESSORS 2 TIMEOUT 120
      FIXTURES_SETUP mcfld_sustained
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_write")
    set_tests_properties(Mcfld.PacketRunRestart1 PROPERTIES TIMEOUT 120
      FIXTURES_REQUIRED mcfld_sustained
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_one")
    set_tests_properties(AmrDistributed.McfldPacketRunRestart2 PROPERTIES PROCESSORS 2 TIMEOUT 120
      FIXTURES_REQUIRED mcfld_sustained
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_two")
    add_test(NAME AmrDistributed.McfldThermalOwners COMMAND ${amr_launcher}
      $<TARGET_FILE:check_mcfld_packet_owners> ${amr_hpx_options})
    add_test(NAME Mcfld.ThermalRestart1 COMMAND check_mcfld_packet_owners
      --hpx:threads=1 --hpx:use-process-mask)
    add_test(NAME AmrDistributed.McfldThermalRestart2 COMMAND ${amr_launcher}
      $<TARGET_FILE:check_mcfld_packet_owners> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.McfldThermalOwners PROPERTIES PROCESSORS 2 TIMEOUT 120
      FIXTURES_SETUP mcfld_thermal
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_thermal_write")
    set_tests_properties(Mcfld.ThermalRestart1 PROPERTIES TIMEOUT 120
      FIXTURES_REQUIRED mcfld_thermal
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_thermal_one")
    set_tests_properties(AmrDistributed.McfldThermalRestart2 PROPERTIES PROCESSORS 2 TIMEOUT 120
      FIXTURES_REQUIRED mcfld_thermal
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_thermal_two")
    add_test(NAME AmrDistributed.McfldRetryOwners COMMAND ${amr_launcher}
      $<TARGET_FILE:check_mcfld_packet_owners> ${amr_hpx_options})
    add_test(NAME Mcfld.RetryRestart1 COMMAND check_mcfld_packet_owners
      --hpx:threads=1 --hpx:use-process-mask)
    add_test(NAME AmrDistributed.McfldRetryRestart2 COMMAND ${amr_launcher}
      $<TARGET_FILE:check_mcfld_packet_owners> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.McfldRetryOwners PROPERTIES PROCESSORS 2 TIMEOUT 120
      FIXTURES_SETUP mcfld_retry
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_retry_write")
    set_tests_properties(Mcfld.RetryRestart1 PROPERTIES TIMEOUT 120
      FIXTURES_REQUIRED mcfld_retry
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_retry_one")
    set_tests_properties(AmrDistributed.McfldRetryRestart2 PROPERTIES PROCESSORS 2 TIMEOUT 120
      FIXTURES_REQUIRED mcfld_retry
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_retry_two")
    add_test(NAME AmrDistributed.McfldHydroOwners COMMAND ${amr_launcher}
      $<TARGET_FILE:check_mcfld_packet_owners> ${amr_hpx_options})
    add_test(NAME Mcfld.HydroRestart1 COMMAND check_mcfld_packet_owners
      --hpx:threads=1 --hpx:use-process-mask)
    add_test(NAME AmrDistributed.McfldHydroRestart2 COMMAND ${amr_launcher}
      $<TARGET_FILE:check_mcfld_packet_owners> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.McfldHydroOwners PROPERTIES PROCESSORS 2 TIMEOUT 120
      FIXTURES_SETUP mcfld_hydro
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_hydro_write")
    set_tests_properties(Mcfld.HydroRestart1 PROPERTIES TIMEOUT 120
      FIXTURES_REQUIRED mcfld_hydro
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_hydro_one")
    set_tests_properties(AmrDistributed.McfldHydroRestart2 PROPERTIES PROCESSORS 2 TIMEOUT 120
      FIXTURES_REQUIRED mcfld_hydro
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_hydro_two")
    add_test(NAME AmrDistributed.McfldSourceOwners COMMAND ${amr_launcher}
      $<TARGET_FILE:check_mcfld_packet_owners> ${amr_hpx_options})
    add_test(NAME Mcfld.SourceRestart1 COMMAND check_mcfld_packet_owners
      --hpx:threads=1 --hpx:use-process-mask)
    add_test(NAME AmrDistributed.McfldSourceRestart2 COMMAND ${amr_launcher}
      $<TARGET_FILE:check_mcfld_packet_owners> ${amr_hpx_options})
    set_tests_properties(AmrDistributed.McfldSourceOwners PROPERTIES PROCESSORS 2 TIMEOUT 120
      FIXTURES_SETUP mcfld_source
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_source_write")
    set_tests_properties(Mcfld.SourceRestart1 PROPERTIES TIMEOUT 120
      FIXTURES_REQUIRED mcfld_source
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_source_one")
    set_tests_properties(AmrDistributed.McfldSourceRestart2 PROPERTIES PROCESSORS 2 TIMEOUT 120
      FIXTURES_REQUIRED mcfld_source
      ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_source_two")
    if(OCTOII_AMR_THREE_LAUNCHER)
      separate_arguments(mcfld_three NATIVE_COMMAND "${OCTOII_AMR_THREE_LAUNCHER}")
      set(mcfld_three_options ${amr_hpx_options})
      list(TRANSFORM mcfld_three_options REPLACE "^--hpx:localities=2$" "--hpx:localities=3")
      add_test(NAME AmrDistributed.McfldCold COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_mcfld_restart.py $<TARGET_FILE:octoII>
        --launcher "${OCTOII_AMR_LAUNCHER}" --three "${OCTOII_AMR_THREE_LAUNCHER}")
      set_tests_properties(AmrDistributed.McfldCold PROPERTIES PROCESSORS 3 TIMEOUT 300)
      # Each stage starts a fresh HPX runtime. Only the two accepted
      # checkpoints cross the process and placement boundaries.
      foreach(mode IN ITEMS seed resume)
        add_test(NAME AmrDistributed.McfldHybrid_${mode} COMMAND ${amr_launcher}
          $<TARGET_FILE:check_mcfld_packet_owners> ${amr_hpx_options})
        set_tests_properties(AmrDistributed.McfldHybrid_${mode} PROPERTIES PROCESSORS 2 TIMEOUT 120
          ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_hybrid_${mode}")
      endforeach()
      add_test(NAME AmrDistributed.McfldHybrid_middle COMMAND ${mcfld_three}
        $<TARGET_FILE:check_mcfld_packet_owners> ${mcfld_three_options})
      set_tests_properties(AmrDistributed.McfldHybrid_seed PROPERTIES FIXTURES_SETUP mcfld_hybrid_2)
      set_tests_properties(AmrDistributed.McfldHybrid_middle PROPERTIES PROCESSORS 3 TIMEOUT 120
        FIXTURES_REQUIRED mcfld_hybrid_2 FIXTURES_SETUP mcfld_hybrid_3
        ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_hybrid_middle")
      set_tests_properties(AmrDistributed.McfldHybrid_resume PROPERTIES FIXTURES_REQUIRED mcfld_hybrid_3)
      foreach(mode IN ITEMS seed resume)
        add_test(NAME AmrDistributed.McfldProduction_${mode} COMMAND ${amr_launcher}
          $<TARGET_FILE:check_mcfld_packet_owners> ${amr_hpx_options})
        set_tests_properties(AmrDistributed.McfldProduction_${mode} PROPERTIES PROCESSORS 2 TIMEOUT 120
          ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_production_${mode}")
      endforeach()
      add_test(NAME AmrDistributed.McfldProduction_middle COMMAND ${mcfld_three}
        $<TARGET_FILE:check_mcfld_packet_owners> ${mcfld_three_options})
      set_tests_properties(AmrDistributed.McfldProduction_seed PROPERTIES FIXTURES_SETUP mcfld_production_2)
      set_tests_properties(AmrDistributed.McfldProduction_middle PROPERTIES PROCESSORS 3 TIMEOUT 120
        FIXTURES_REQUIRED mcfld_production_2 FIXTURES_SETUP mcfld_production_3
        ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_production_middle")
      set_tests_properties(AmrDistributed.McfldProduction_resume PROPERTIES FIXTURES_REQUIRED mcfld_production_3)
      add_test(NAME AmrDistributed.McfldAdaptive_three COMMAND ${mcfld_three}
        $<TARGET_FILE:check_mcfld_packet_owners> ${mcfld_three_options})
      set_tests_properties(AmrDistributed.McfldAdaptive_three PROPERTIES PROCESSORS 3 TIMEOUT 120
        ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_adaptive_three")
      add_test(NAME AmrDistributed.McfldDiffusion_three COMMAND ${mcfld_three}
        $<TARGET_FILE:check_mcfld_packet_owners> ${mcfld_three_options})
      set_tests_properties(AmrDistributed.McfldDiffusion_three PROPERTIES PROCESSORS 3 TIMEOUT 120
        ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_diffusion_three")
      foreach(mode IN ITEMS routes three restart3 empty3)
        add_test(NAME AmrDistributed.McfldPacket_${mode} COMMAND ${mcfld_three}
          $<TARGET_FILE:check_mcfld_packet_owners> ${mcfld_three_options})
        set_tests_properties(AmrDistributed.McfldPacket_${mode} PROPERTIES PROCESSORS 3 TIMEOUT 120
          ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_${mode}")
      endforeach()
      set_tests_properties(AmrDistributed.McfldPacket_restart3 AmrDistributed.McfldPacket_empty3
        PROPERTIES FIXTURES_REQUIRED mcfld_sustained)
      foreach(mode IN ITEMS three restart3 empty3)
        add_test(NAME AmrDistributed.McfldThermal_${mode} COMMAND ${mcfld_three}
          $<TARGET_FILE:check_mcfld_packet_owners> ${mcfld_three_options})
        set_tests_properties(AmrDistributed.McfldThermal_${mode} PROPERTIES PROCESSORS 3 TIMEOUT 120
          ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_thermal_${mode}")
      endforeach()
      set_tests_properties(AmrDistributed.McfldThermal_restart3 AmrDistributed.McfldThermal_empty3
        PROPERTIES FIXTURES_REQUIRED mcfld_thermal)
      foreach(mode IN ITEMS three restart3)
        add_test(NAME AmrDistributed.McfldRetry_${mode} COMMAND ${mcfld_three}
          $<TARGET_FILE:check_mcfld_packet_owners> ${mcfld_three_options})
        set_tests_properties(AmrDistributed.McfldRetry_${mode} PROPERTIES PROCESSORS 3 TIMEOUT 120
          ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_retry_${mode}")
      endforeach()
      set_tests_properties(AmrDistributed.McfldRetry_restart3
        PROPERTIES FIXTURES_REQUIRED mcfld_retry)
      foreach(mode IN ITEMS three restart3)
        add_test(NAME AmrDistributed.McfldHydro_${mode} COMMAND ${mcfld_three}
          $<TARGET_FILE:check_mcfld_packet_owners> ${mcfld_three_options})
        set_tests_properties(AmrDistributed.McfldHydro_${mode} PROPERTIES PROCESSORS 3 TIMEOUT 120
          ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_hydro_${mode}")
      endforeach()
      set_tests_properties(AmrDistributed.McfldHydro_restart3
        PROPERTIES FIXTURES_REQUIRED mcfld_hydro)
      foreach(mode IN ITEMS three restart3 empty3)
        add_test(NAME AmrDistributed.McfldSource_${mode} COMMAND ${mcfld_three}
          $<TARGET_FILE:check_mcfld_packet_owners> ${mcfld_three_options})
        set_tests_properties(AmrDistributed.McfldSource_${mode} PROPERTIES PROCESSORS 3 TIMEOUT 120
          ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=0;OCTOII_MCFLD_CHECKPOINT=run_source_${mode}")
      endforeach()
      set_tests_properties(AmrDistributed.McfldSource_restart3 AmrDistributed.McfldSource_empty3
        PROPERTIES FIXTURES_REQUIRED mcfld_source)
    endif()
  endif()
endif()
