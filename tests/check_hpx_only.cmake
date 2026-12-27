# Check project sources only. HPX is free to implement a parcelport internally.
get_filename_component(root "${CMAKE_CURRENT_LIST_DIR}/.." ABSOLUTE)
file(GLOB files "${root}/*.sh" "${root}/CMakeLists.txt" "${root}/*.cmake")
foreach(dir IN ITEMS include src tests benchmark)
  file(GLOB_RECURSE entries LIST_DIRECTORIES false "${root}/${dir}/*")
  list(FILTER entries INCLUDE REGEX "[.](c|cc|cpp|cxx|cu|cuh|h|hpp|hxx|ipp|inl|inc|cmake|sh|py|in)$|/CMakeLists[.]txt$")
  list(APPEND files ${entries})
endforeach()
list(REMOVE_ITEM files "${CMAKE_CURRENT_LIST_FILE}")

# Catch MPI API identifiers, headers, communicator access and build hooks.
# An HPX launcher or a parcelport setting is not an application dependency.
set(api "(^|[^a-z0-9_])(p?mpi_[a-z0-9_]+|mpi::|mpi4py|mpi[.]h|mpicxx|mpicc)([^a-z0-9_]|$)")
set(link "find_package[ \t\r\n]*\\([ \t\r\n]*mpi([^a-z0-9_]|$)|-lmpi([^a-z0-9_]|$)|hpx/mpi_base/")
foreach(path IN LISTS files)
  file(READ "${path}" source)
  string(TOLOWER "${source}" source)
  if(source MATCHES "${api}|${link}")
    message(FATAL_ERROR "Use HPX for inter-locality communication. Found '${CMAKE_MATCH_0}' in ${path}")
  endif()
endforeach()
