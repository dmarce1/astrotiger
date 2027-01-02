include_guard(GLOBAL)

add_library(bsk24_data STATIC "${CMAKE_CURRENT_LIST_DIR}/../src/bsk24_segments.cpp")
target_compile_features(bsk24_data PRIVATE cxx_std_17)
