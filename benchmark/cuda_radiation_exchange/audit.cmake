# Pass this file through CMAKE_PROJECT_INCLUDE in a dedicated audit build.
# Production and wall-time runs must leave this include unset.
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
  set_property(SOURCE "${PROJECT_SOURCE_DIR}/src/cuda_radiation_exchange.cu"
    APPEND PROPERTY COMPILE_DEFINITIONS OCTOII_AUDIT_SLAB_EXCHANGE)
endif()
