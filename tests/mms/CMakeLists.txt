# Keep upstream benchmark programs and their optional launchers out of AstroTiger.
set(BUILD_TESTS OFF)
set(BUILD_SHARED_LIBS OFF)
set(ENABLE_HPX ON)
set(DISABLE_FORTRAN ON)
if(NOT EXISTS "${PROJECT_SOURCE_DIR}/hpxfft/fftw/kernel/ifftw.h")
  message(FATAL_ERROR "Run git submodule update --init --recursive -- hpxfft and prepare its codelets")
endif()
add_subdirectory("${PROJECT_SOURCE_DIR}/hpxfft" hpxfft EXCLUDE_FROM_ALL)

add_library(mms_kernels STATIC physics.cpp spacetime.cpp spectral.cpp)
target_link_libraries(mms_kernels PUBLIC FFTW3::fftw3_hpx gravity fo_ccz4 chemistry
  ${ASTROTIGER_STACKTRACE_LIBRARY})
if(TARGET astro_nuclear)
  target_sources(mms_kernels PRIVATE burn.cpp)
  target_link_libraries(mms_kernels PUBLIC astro_nuclear)
endif()

add_executable(mms_physics main.cpp study.cpp)
target_link_libraries(mms_physics PRIVATE mms_kernels)

if(BUILD_TESTING)
  foreach(suite IN ITEMS single coupled)
    add_test(NAME PhysicsMMS.${suite} COMMAND mms_physics --hpx:use-process-mask --physics=${suite} --check)
  endforeach()
  set_tests_properties(PhysicsMMS.coupled PROPERTIES DEPENDS PhysicsMMS.single)
  add_test(NAME PhysicsMMS.reject_unknown COMMAND mms_physics --hpx:use-process-mask --physics=hydro+typo)
  set_tests_properties(PhysicsMMS.reject_unknown PROPERTIES WILL_FAIL TRUE)
endif()

if(ASTROTIGER_BUILD_MMS)
  add_executable(mms_dg dg_main.cpp dg_gravity.cpp dg_gr.cpp
    ${PROJECT_SOURCE_DIR}/src/radiation.cpp ${PROJECT_SOURCE_DIR}/src/random.cpp
    ${PROJECT_SOURCE_DIR}/src/constants.cpp)
  target_link_libraries(mms_dg PRIVATE mms_kernels mms_problem dg_transforms grid_io HPX::hpx)
  if(TARGET astro_nuclear AND ASTROTIGER_HELMHOLTZ)
    target_sources(mms_dg PRIVATE dg_nuclear.cpp)
    target_link_libraries(mms_dg PRIVATE helmholtz::helmholtz)
  endif()
  foreach(order RANGE 1 4)
    add_library(mms_mhd_${order} OBJECT dg_mhd.cpp)
    target_compile_definitions(mms_mhd_${order} PRIVATE MMS_ORDER=${order})
    target_link_libraries(mms_mhd_${order} PRIVATE dg_transforms HPX::hpx grid_io)
    target_link_libraries(mms_dg PRIVATE mms_order_${order} mms_mhd_${order})
    if(TARGET astro_nuclear AND ASTROTIGER_HELMHOLTZ)
      add_library(mms_reacting_${order} OBJECT dg_reacting_hydro.cpp)
      target_compile_definitions(mms_reacting_${order} PRIVATE MMS_ORDER=${order})
      target_link_libraries(mms_reacting_${order} PRIVATE dg_transforms HPX::hpx grid_io
        astro_helmholtz astro_nuclear helmholtz::helmholtz)
      target_link_libraries(mms_dg PRIVATE mms_reacting_${order} astro_helmholtz)
    endif()
  endforeach()
  if(BUILD_TESTING)
    add_test(NAME PhysicsDG.single COMMAND mms_dg --hpx:use-process-mask
      --physics=single --order=2 --min-width=4 --max-width=8)
    add_test(NAME PhysicsDG.coupled COMMAND mms_dg --hpx:use-process-mask
      --physics=coupled --order=2 --min-width=4 --max-width=8)
    set_tests_properties(PhysicsDG.coupled PROPERTIES DEPENDS PhysicsDG.single)
    add_test(NAME PhysicsDG.check COMMAND mms_dg --hpx:use-process-mask
      --physics=hydro+gravity --order=2 --min-width=8 --max-width=16 --check)
    add_test(NAME PhysicsDG.reject_unknown COMMAND mms_dg --hpx:use-process-mask
      --physics=hydro+typo)
    set_tests_properties(PhysicsDG.reject_unknown PROPERTIES WILL_FAIL TRUE)
  endif()
endif()
