if(BUILD_TESTING)
  foreach(test IN ITEMS coord_forest coord_forest_geometry coord_forest_hpx coord_forest_packets)
    add_executable(${test} ${CMAKE_CURRENT_LIST_DIR}/../tests/${test}.cpp)
    target_include_directories(${test} PRIVATE ${CMAKE_CURRENT_LIST_DIR}/../include)
    target_compile_features(${test} PRIVATE cxx_std_23)
    target_compile_options(${test} PRIVATE ${CXX_FLAGS})
  endforeach()
  # HPX exports -no-as-needed on some installations. Keep unused parcelport
  # dependencies out of this executable's direct dependencies.
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_link_libraries(coord_forest_hpx PRIVATE "-Wl,--as-needed")
  endif()
  target_link_libraries(coord_forest_hpx PRIVATE amr_parallel HPX::hpx)
  target_compile_options(coord_forest_packets PRIVATE -fno-fast-math -ffp-contract=off)
  add_test(NAME Coord.ForestPackets COMMAND coord_forest_packets)
  add_test(NAME Coord.Forest COMMAND coord_forest)
  add_test(NAME Coord.ForestGeometry COMMAND coord_forest_geometry)
  add_test(NAME Coord.ForestHPX COMMAND coord_forest_hpx --sites=1 --hpx:threads=1 --hpx:use-process-mask)
  set_tests_properties(Coord.ForestHPX PROPERTIES TIMEOUT 60)
  if(OCTOII_AMR_LAUNCHER)
    separate_arguments(coord_forest_launcher NATIVE_COMMAND "${OCTOII_AMR_LAUNCHER}")
    add_test(NAME Coord.ForestDistributed COMMAND ${coord_forest_launcher}
      $<TARGET_FILE:coord_forest_hpx> --sites=2 --hpx:localities=2 --hpx:threads=1
      --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:use-process-mask)
    # As in Tracers.TwoOwners, avoid Open MPI patching the ASan mmap interceptor.
    set_tests_properties(Coord.ForestDistributed PROPERTIES PROCESSORS 2 TIMEOUT 60
      ENVIRONMENT "$<$<CONFIG:Debug>:OMPI_MCA_memory=^patcher>")
  endif()
endif()
