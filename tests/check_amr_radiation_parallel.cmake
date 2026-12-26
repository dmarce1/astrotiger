cmake_minimum_required(VERSION 3.18)

# Use a fresh directory so neither an old CSV nor user configuration can
# make an unsuccessful run look like a match.
string(RANDOM LENGTH 12 suffix)
set(dir "${CMAKE_CURRENT_BINARY_DIR}/test_amr_radiation_${suffix}")
file(MAKE_DIRECTORY "${dir}")

function(check_transport problem dimensions width layout levels subcycle stop)
  if(dimensions EQUAL 1)
    set(header "x,E,F,level,dx")
  else()
    set(header "x,y,z,E,Fx,Fy,Fz,level,dx")
  endif()
  if(subcycle)
    set(stepping subcycle)
  else()
    set(stepping synchronized)
  endif()
  set(block)
  if(layout STREQUAL "octree")
    set(block --amr.blockSize=2)
  endif()
  set(profile "${dir}/${problem}.csv")
  foreach(parallel IN ITEMS false true)
    execute_process(COMMAND "${driver}" --run.problem=${problem} --run.finalTime=${stop}
      --grid.cellsPerAxis=${width} --amr.layout=${layout} --amr.levels=${levels}
      ${block} --amr.regridInterval=1 --amr.subcycle=${subcycle}
      --amr.parallel=${parallel} --output.enabled=true --hpx:threads=2 --hpx:use-process-mask
      WORKING_DIRECTORY "${dir}" OUTPUT_VARIABLE out ERROR_VARIABLE err
      RESULT_VARIABLE status TIMEOUT 120)
    if(NOT status STREQUAL "0" OR NOT EXISTS "${profile}")
      message(FATAL_ERROR "${problem} parallel=${parallel} failed (${status})\n${out}\n${err}")
    endif()

    # Exclude runtime banners and timings. Require multiple patches, active
    # refinement and enough steps to use the regridded mesh.
    string(REGEX MATCH "amr dimensions=${dimensions} layout=${layout} patches=([0-9]+) cells=[1-9][0-9]* finest_level=${levels} layout_changes=[0-9]+ stepping=${stepping} fine_steps=([0-9]+) cell_updates=[1-9][0-9]*" work "${out}")
    if(NOT work OR CMAKE_MATCH_1 LESS 2)
      message(FATAL_ERROR "Missing adaptive patches in ${problem}\n${out}")
    endif()
    set(fine_steps "${CMAKE_MATCH_2}")
    string(REGEX MATCH "steps=([0-9]+) (mean_)?energy=" matched "${out}")
    set(steps "${CMAKE_MATCH_1}")
    if(NOT matched OR steps LESS 2 OR (subcycle AND fine_steps LESS_EQUAL steps)
        OR (NOT subcycle AND NOT fine_steps EQUAL steps))
      message(FATAL_ERROR "Unexpected stepping in ${problem}\n${out}")
    endif()

    file(STRINGS "${profile}" first LIMIT_COUNT 2)
    list(LENGTH first count)
    list(GET first 0 columns)
    if(NOT count EQUAL 2 OR NOT columns STREQUAL header)
      message(FATAL_ERROR "Missing leaf profile in ${profile}")
    endif()
    file(SHA256 "${profile}" digest)
    if(parallel)
      if(NOT digest STREQUAL serial_digest OR NOT work STREQUAL serial_work
          OR NOT steps EQUAL serial_steps)
        message(FATAL_ERROR "${problem} differs between serial and HPX patch execution\nSerial: ${serial_work} steps=${serial_steps} SHA256=${serial_digest}\nHPX: ${work} steps=${steps} SHA256=${digest}")
      endif()
    else()
      set(serial_digest "${digest}")
      set(serial_work "${work}")
      set(serial_steps "${steps}")
    endif()
    file(REMOVE "${profile}")
  endforeach()
endfunction()

check_transport(radiation_front 1 64 patch 2 true 0.02)
foreach(order RANGE 1 3)
  check_transport(streaming_front_m${order} 3 16 octree 1 true 0.125)
endforeach()
check_transport(gaussian_diffusion_m1 3 8 octree 1 false 0.05)
file(REMOVE_RECURSE "${dir}")
