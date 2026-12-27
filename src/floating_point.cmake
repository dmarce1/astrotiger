# Apply the same arithmetic to the solver, its libraries, tests and benchmarks.
# Visit only our own targets. In particular, leave fetched dependencies alone.
function(astrotiger_floating_point directory)
  get_property(targets DIRECTORY "${directory}" PROPERTY BUILDSYSTEM_TARGETS)
  foreach(target IN LISTS targets)
    get_target_property(kind ${target} TYPE)
    if(NOT kind MATCHES "^(EXECUTABLE|STATIC_LIBRARY|SHARED_LIBRARY|MODULE_LIBRARY|OBJECT_LIBRARY)$")
      continue()
    endif()

    # -fno-fast-math can reset the contraction mode. Keep these in order.
    target_compile_options(${target} PRIVATE
      "$<$<COMPILE_LANG_AND_ID:CXX,GNU,Clang,AppleClang,IntelLLVM>:-fno-fast-math;-ffp-contract=off>"
      "$<$<COMPILE_LANG_AND_ID:Fortran,GNU>:-fno-fast-math;-ffp-contract=off>"
      "$<$<COMPILE_LANG_AND_ID:CUDA,Clang>:-fno-fast-math;-ffp-contract=off>"
      "$<$<COMPILE_LANG_AND_ID:CUDA,NVIDIA>:--fmad=false;--ftz=false;--prec-div=true;--prec-sqrt=true;-Xcompiler=-fno-fast-math,-ffp-contract=off>")
    if(kind STREQUAL "EXECUTABLE")
      # Avoid linking crtfastmath, which can flush subnormals process-wide.
      target_link_options(${target} PRIVATE
        "$<$<LINK_LANG_AND_ID:CXX,GNU,Clang,AppleClang,IntelLLVM>:-fno-fast-math>"
        "$<$<LINK_LANG_AND_ID:CUDA,NVIDIA>:-Xcompiler=-fno-fast-math>")
    endif()
  endforeach()

  get_property(children DIRECTORY "${directory}" PROPERTY SUBDIRECTORIES)
  foreach(child IN LISTS children)
    file(RELATIVE_PATH path "${PROJECT_SOURCE_DIR}" "${child}")
    if(path MATCHES "^(src|tests|benchmark)(/|$)")
      astrotiger_floating_point("${child}")
    endif()
  endforeach()
endfunction()

# Benchmark hooks registered by CMAKE_PROJECT_astrotiger_INCLUDE add targets
# with DEFER. Run after them on versions of CMake that support those hooks.
if(CMAKE_VERSION VERSION_LESS 3.19)
  astrotiger_floating_point("${PROJECT_SOURCE_DIR}")
else()
  cmake_language(DEFER CALL astrotiger_floating_point "${PROJECT_SOURCE_DIR}")
endif()
