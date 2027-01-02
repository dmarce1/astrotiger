include_guard(GLOBAL)

add_library(bfp INTERFACE)
target_include_directories(bfp INTERFACE "${CMAKE_CURRENT_LIST_DIR}/../include")
target_compile_features(bfp INTERFACE cxx_std_17)

option(BFP_EXPERIMENTAL_SIMD "Enable the <experimental/simd> hybrid fallback when available" OFF)
if(BFP_EXPERIMENTAL_SIMD)
  target_compile_definitions(bfp INTERFACE $<$<COMPILE_LANGUAGE:CXX>:BFP_EXPERIMENTAL_SIMD>)
endif()
