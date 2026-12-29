# Only for a dedicated HPX solver audit build. Do not time this executable.
function(octoII_slab_audit)
  add_library(slab_audit OBJECT "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/audit.cu")
  set_target_properties(slab_audit PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)
  target_sources(octoII PRIVATE $<TARGET_OBJECTS:slab_audit>)
  target_link_options(octoII PRIVATE -Wl,--wrap=cudaMemcpy,--wrap=cudaLaunchKernel)
endfunction()
cmake_language(DEFER CALL octoII_slab_audit)
