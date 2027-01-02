# The upstream headers have global, network-dependent types. Compile one
# network per build and keep all provider symbols out of the public headers.
include(FetchContent)
find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter)
if(POLICY CMP0135)
  cmake_policy(SET CMP0135 NEW)
endif()

set(net "${OCTOII_NUCLEAR_NETWORK}")
set(gen "${CMAKE_CURRENT_BINARY_DIR}/${net}")
add_library(astro_nuclear STATIC nuclear.cpp)
target_link_libraries(astro_nuclear PUBLIC chemistry PRIVATE helmholtz::helmholtz)
target_include_directories(astro_nuclear PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")

if(OCTOII_HELMHOLTZ)
  target_sources(astro_nuclear PRIVATE hydro.cpp)
  target_include_directories(astro_nuclear PRIVATE "${MATHLIB_INCLUDE_DIR}")
endif()

if(net STREQUAL "net90")
  set(nuclei 89)
  FetchContent_Declare(net90
    URL https://codeload.github.com/rmcabezon/net90/tar.gz/1e5aa0fd64a1210a5d46eff4eb61721affc64012
    URL_HASH SHA256=f527424712e3189e1069cf6101d145e6ecd26afc22b329b4b50dcbb9f180de38
    SOURCE_SUBDIR unused)
  FetchContent_MakeAvailable(net90)
  set(src "${net90_SOURCE_DIR}/src")
  add_custom_command(OUTPUT "${gen}/nuclear90_module.f90" "${gen}/net90.f90"
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/prepare_net90.py"
            "${src}" "${gen}"
    DEPENDS prepare_net90.py "${PROJECT_SOURCE_DIR}/tools/physical_constants.py"
            "${src}/nuclear90_module.f90" "${src}/net90.f90"
            "${src}/TableratesFFNT9_corr.dat" VERBATIM)
  target_sources(astro_nuclear PRIVATE net90.cpp net90_bridge.f90 "${src}/interp.f90"
    "${gen}/nuclear90_module.f90" "${gen}/net90.f90")
  set_target_properties(astro_nuclear PROPERTIES Fortran_MODULE_DIRECTORY "${gen}")
  target_compile_options(astro_nuclear PRIVATE
    $<$<COMPILE_LANG_AND_ID:Fortran,GNU>:-ffree-line-length-none>)
else()
  if(net STREQUAL "aprox13")
    set(nuclei 13)
    set(directory aprox13)
    set(species aprox13.net)
  else()
    set(species pynucastro.net)
    string(REPLACE "_" "-" folder "${net}")
    set(directory "he-burn/${folder}")
    if(net STREQUAL "he-burn-19am")
      set(nuclei 19)
    elseif(net STREQUAL "cno_he_burn_34am")
      set(nuclei 34)
    elseif(net STREQUAL "ase-iron")
      set(nuclei 28)
    else()
      message(FATAL_ERROR "Unknown OCTOII_NUCLEAR_NETWORK: ${net}")
    endif()
  endif()

  # Match the pinned Castro release. Only Base headers are needed from AMReX.
  FetchContent_Declare(amrex_headers
    URL https://codeload.github.com/AMReX-Codes/amrex/tar.gz/015c14b65715b277fbc54706ebe7455b196d2254
    URL_HASH SHA256=f3b914b107c60e3b1ba4585398901eb6169559a531e59d16b821341b8affa55e
    SOURCE_SUBDIR unused)
  FetchContent_Declare(microphysics
    URL https://codeload.github.com/AMReX-Astro/Microphysics/tar.gz/99b9b47cdb6d0d459deefeacdd4d78639bbd5f93
    URL_HASH SHA256=f4d93512843466bd44840b0846e402356e85bd9c828431c1db4ed3aa5ca19fa2
    SOURCE_SUBDIR unused)
  FetchContent_MakeAvailable(amrex_headers microphysics)
  set(m "${microphysics_SOURCE_DIR}")
  set(network "${m}/networks/${directory}")
  # Upstream Microphysics includes the EOS adapter under this exact name.
  configure_file(eos.hpp "${gen}/eos.H" COPYONLY)
  configure_file(microphysics_constants.hpp "${gen}/fundamental_constants.H" COPYONLY)
  set(headers "${gen}/AMReX_Config.H" "${gen}/network_properties.H" "${gen}/extern_parameters.H")
  if(NOT net STREQUAL "aprox13")
    list(APPEND headers "${gen}/partition_functions.H" "${gen}/table_rates.H")
    set(table_sources "${network}/partition_functions.H" "${network}/table_rates.H")
  endif()
  add_custom_command(OUTPUT ${headers}
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/prepare_microphysics.py"
            "${m}" "${network}" "${gen}"
    DEPENDS prepare_microphysics.py ${table_sources} "${network}/${species}" "${network}/_parameters"
      "${m}/networks/general_null/network_header.template" "${m}/networks/general_null/write_network.py"
      "${m}/networks/general_null/network_param_file.py" "${m}/util/build_scripts/write_probin.py"
      "${m}/util/build_scripts/runtime_parameters.py" "${m}/networks/_parameters"
      "${m}/integration/_parameters" "${m}/integration/VODE/_parameters"
      "${m}/neutrinos/_parameters" "${m}/screening/_parameters" VERBATIM)
  target_sources(astro_nuclear PRIVATE microphysics.cpp ${headers})
  target_include_directories(astro_nuclear SYSTEM PRIVATE "${gen}" "${network}"
    "${amrex_headers_SOURCE_DIR}/Src/Base" "${m}/util" "${m}/util/autodiff"
    "${m}/util/approx_math" "${m}/util/gcem/include" "${m}/constants" "${m}/EOS"
    "${m}/networks" "${m}/rates" "${m}/screening" "${m}/neutrinos" "${m}/interfaces"
    "${m}/integration" "${m}/integration/VODE" "${m}/integration/utils")
  target_compile_definitions(astro_nuclear PRIVATE STRANG REACTIONS NAUX_NET=0
    SCREENING SCREEN_METHOD=SCREEN_METHOD_screen5 NEUTRINOS NEUTRINO_METHOD=NEUTRINO_METHOD_sneut5
    NET_LOOP_UNROLL_LEN=4 AUTODIFF_DEVICE_FUNC=AMREX_GPU_HOST_DEVICE ALLOW_JACOBIAN_CACHING)
  if(net STREQUAL "aprox13")
    target_compile_definitions(astro_nuclear PRIVATE RATES)
    target_sources(astro_nuclear PRIVATE "${m}/rates/aprox_rates_data.cpp")
  endif()
endif()

# Changing networks only invalidates callers that include nuclear.hpp.
configure_file(nuclear_config.hpp.in nuclear_config.hpp @ONLY)
target_include_directories(astro_nuclear PUBLIC "${CMAKE_CURRENT_BINARY_DIR}")
if(OCTOII_CUDA)
  enable_language(CUDA)
  target_sources(astro_nuclear PRIVATE gpu.cu)
  target_include_directories(astro_nuclear PRIVATE "${PROJECT_SOURCE_DIR}/src")
  target_link_libraries(astro_nuclear PUBLIC astro_cuda)
  target_compile_definitions(astro_nuclear PUBLIC OCTOII_NUCLEAR_CUDA)
  set_target_properties(astro_nuclear PROPERTIES CUDA_STANDARD 20 CUDA_STANDARD_REQUIRED ON)
  target_compile_options(astro_nuclear PRIVATE
    $<$<COMPILE_LANG_AND_ID:CUDA,NVIDIA>:--expt-relaxed-constexpr --extended-lambda>)
  if(net STREQUAL "net90")
    target_compile_definitions(astro_nuclear PRIVATE OCTOII_GPU_NET90)
    target_include_directories(astro_nuclear PRIVATE "${gen}")
    add_custom_command(OUTPUT "${gen}/gpu90_tables.inc" "${gen}/gpu90_rhs.inc"
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/prepare_gpu90.py"
              "${src}" "${gen}"
      DEPENDS prepare_gpu90.py prepare_net90.py "${src}/nuclear90_module.f90" "${src}/net90.f90"
              "${src}/TableratesFFNT9_corr.dat" VERBATIM)
    target_sources(astro_nuclear PRIVATE "${gen}/gpu90_tables.inc" "${gen}/gpu90_rhs.inc")
  endif()
endif()
if(BUILD_TESTING)
  add_executable(nuclear_tests ../../tests/test_nuclear.cpp)
  if(OCTOII_CUDA)
    target_sources(nuclear_tests PRIVATE ../../tests/test_nuclear_cuda.cpp)
    if(OCTOII_HELMHOLTZ)
      add_test(NAME ReactingHydro.Cuda COMMAND $<TARGET_FILE:nuclear_hydro_tests>)
      set_tests_properties(ReactingHydro.Cuda PROPERTIES RESOURCE_LOCK gpu
        ENVIRONMENT "APEX_DISABLE=1;OCTOII_CUDA=1" SKIP_REGULAR_EXPRESSION "No CUDA device")
    endif()
  endif()
  target_include_directories(nuclear_tests PRIVATE ${MATHLIB_INCLUDE_DIR})
  target_link_libraries(nuclear_tests PRIVATE astro_nuclear helmholtz::helmholtz GTest::gtest_main)
  gtest_discover_tests(nuclear_tests TEST_PREFIX "${net}." DISCOVERY_MODE PRE_TEST
    PROPERTIES RESOURCE_LOCK gpu)
endif()
