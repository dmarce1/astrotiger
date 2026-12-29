# Opt in with -DCMAKE_PROJECT_octoII_INCLUDE=/absolute/path/to/here/targets.cmake.
# GATHER_REFERENCE must hold only the baseline amr_slab_gas.hpp.
function(attach_gas_comparison)
    if(NOT EXISTS "${GATHER_REFERENCE}/amr_slab_gas.hpp")
        message(FATAL_ERROR "Set GATHER_REFERENCE to the baseline header directory")
    endif()
    foreach(target gas_reference gas_candidate)
        add_executable(${target} EXCLUDE_FROM_ALL "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/gather.cpp")
        target_link_libraries(${target} PRIVATE amr_parallel gravity ${OCTOII_STACKTRACE_LIBRARY})
        target_compile_options(${target} PRIVATE ${CXX_FLAGS} -fno-fast-math -ffp-contract=off)
    endforeach()
    target_include_directories(gas_reference BEFORE PRIVATE "${GATHER_REFERENCE}")
endfunction()

cmake_language(DEFER CALL attach_gas_comparison)
