# Internal packet-owner verification only. The MCFLD problem retains its
# existing transport driver and the uniform CPU restriction on planar cuts.
if(BUILD_TESTING)
  add_executable(check_mcfld_packet_owners tests/check_mcfld_packet_owners.cpp
    src/mcfld/packet_owners.cpp src/mcfld/packet_owners_checkpoint.cpp
    src/mcfld/distributed.cpp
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
  if(OCTOII_AMR_LAUNCHER)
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
  endif()
endif()
