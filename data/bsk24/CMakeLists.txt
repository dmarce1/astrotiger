add_library(bsk24_data STATIC bsk24_segments.cpp)
target_compile_features(bsk24_data PRIVATE cxx_std_17)
target_include_directories(bsk24_data INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}")
