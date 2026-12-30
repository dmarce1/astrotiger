cmake_minimum_required(VERSION 3.18)

# Hydro inputs and Saha checkpoints. Both mixtures below have Abar=4, Zbar=2.
set(dir "${CMAKE_CURRENT_BINARY_DIR}/test_saha")
file(MAKE_DIRECTORY "${dir}")
file(WRITE "${dir}/saha.ini" [=[
[run]
problem=sod
finalTime=0.00001
[hydro]
eos=helmholtz
sahaMixture=0.25:2:1,0.75:6:3
densityUnit=0.0001
velocityUnit=1250000
]=])
set(cmd "${driver}" --hpx:threads=1 --hpx:use-process-mask)
set(ini --run.configFile=saha.ini)
set(mixture "0.25:2:1,0.75:6:3")
function(check_run expected)
  execute_process(COMMAND ${cmd} ${ARGN} WORKING_DIRECTORY "${dir}"
    OUTPUT_VARIABLE log ERROR_VARIABLE error RESULT_VARIABLE rc)
  if(expected MATCHES "^[12]$")
    if(NOT rc EQUAL 0 OR NOT log MATCHES "hydro[.]sahaMixture=${mixture}" OR
        NOT log MATCHES "steps=${expected} ")
      message(FATAL_ERROR "Saha run failed \n${log}\n${error}")
    endif()
  elseif(rc EQUAL 0 OR NOT error MATCHES "${expected}")
    message(FATAL_ERROR "Expected rejection matching '${expected}' for ${ARGN}\n${log}\n${error}")
  endif()
endfunction()
check_run(1 ${ini} --checkpoint.interval=1)
set(resume --checkpoint.restart=helmholtz_sod.1.chk.h5 --run.finalTime=0.00002 --output.enabled=false)
check_run(2 ${ini} ${resume})
check_run("Incompatible helmholtz_saha_count" ${ini} ${resume} --hydro.sahaMixture=1:4:2)
check_run("Incompatible helmholtz_saha_0" ${ini} ${resume} --hydro.sahaMixture=0.75:6:3,0.25:2:1)
check_run("Incompatible helmholtz_zbar" ${resume} --hydro.eos=helmholtz --hydro.abar=4 --hydro.zbar=2
  --hydro.densityUnit=0.0001 --hydro.velocityUnit=1250000)
execute_process(COMMAND ${cmd} --hydro.eos=helmholtz --hydro.abar=4 --hydro.zbar=2
    --hydro.densityUnit=0.0001 --hydro.velocityUnit=1250000 --run.finalTime=0.00001
    --checkpoint.interval=1 WORKING_DIRECTORY "${dir}" RESULT_VARIABLE rc)
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "Fully ionized checkpoint write failed")
endif()
check_run("Incompatible helmholtz_zbar" ${ini} ${resume})
check_run("sahaMixture requires" ${ini} --hydro.abar=4)
check_run("sahaMixture requires" ${ini} --hydro.zbar=2)
check_run("sahaMixture requires" ${ini} --hydro.eos=ideal)
foreach(invalid 0.75:1:1 1:64:31 1:12:0 1:2:3 -1:1:1 nan:4:2 1:inf:1 1:2:1.5 1:1:1, 1:2)
  check_run("sahaMixture|Saha mixture" ${ini} --hydro.sahaMixture=${invalid})
endforeach()

set(mixture local)
set(local ${ini} --hydro.sahaMixture=local)
check_run("requires hydro.composition" ${local})
check_run("H through Zn" ${local} --hydro.composition=H2,Ga)
check_run("sahaMixture requires" ${local} --hydro.composition=H2 --hydro.abar=1)
set(labels --hydro.composition=H2,He-4,H,HD)
check_run(1 ${local} ${labels} --checkpoint.interval=1)
check_run(2 ${local} ${labels} ${resume})
set(full --hydro.eos=helmholtz --hydro.densityUnit=0.0001 --hydro.velocityUnit=1250000)
check_run("Incompatible helmholtz_abar" ${full} ${labels} ${resume})
check_run("Incompatible helmholtz_abar" ${ini} ${labels} ${resume})

# The new energy reference must be selected consistently on restart.
check_run("sahaH2 requires" ${full} --hydro.sahaH2=true)
check_run("Incompatible helmholtz_zbar" ${local} ${labels} --hydro.sahaH2=true ${resume})
set(molecular ${local} ${labels} --hydro.sahaH2=true --hydro.velocityUnit=400000)
check_run(1 ${molecular} --checkpoint.interval=1)
check_run(2 ${molecular} ${resume})
check_run("Incompatible helmholtz_zbar" ${local} ${labels} --hydro.velocityUnit=400000 ${resume})

# HD and D2 use independent isotope inventories and a separate energy reference.
set(resolved --hydro.sahaDeuterium=true)
check_run("sahaDeuterium requires" ${local} ${labels} ${resolved})
check_run("supports only H and D" ${ini} --hydro.sahaMixture=1:3:1 --hydro.sahaH2=true ${resolved})
check_run("Incompatible helmholtz_zbar" ${molecular} ${resolved} ${resume})
check_run(1 ${molecular} ${resolved} --checkpoint.interval=1)
check_run(2 ${molecular} ${resolved} ${resume})
check_run("Incompatible helmholtz_zbar" ${molecular} ${resume})

# Both pooled and isotope-resolved ions change charge and energy.
set(ions --hydro.sahaHydrogenIons=true)
check_run("sahaHydrogenIons requires" ${local} ${labels} ${ions})
check_run("Incompatible helmholtz_zbar" ${molecular} ${resolved} ${ions} ${resume})
check_run(1 ${molecular} ${ions} --checkpoint.interval=1)
check_run(2 ${molecular} ${ions} ${resume})
check_run("Incompatible helmholtz_zbar" ${molecular} ${resume})
check_run("Incompatible helmholtz_zbar" ${molecular} ${resolved} ${ions} ${resume})
check_run(1 ${molecular} ${resolved} ${ions} --checkpoint.interval=1)
check_run(2 ${molecular} ${resolved} ${ions} ${resume})
check_run("Incompatible helmholtz_zbar" ${molecular} ${resolved} ${resume})

set(dions --hydro.sahaDeuteriumIons=true)
check_run("sahaDeuteriumIons requires" ${molecular} ${resolved} ${dions})
check_run("sahaDeuteriumIons requires" ${molecular} ${ions} ${dions})
set(all_ions ${molecular} ${resolved} ${ions} ${dions})
check_run("Incompatible helmholtz_zbar" ${all_ions} ${resume})
check_run(1 ${all_ions} --checkpoint.interval=1)
check_run(2 ${all_ions} ${resume})
check_run("Incompatible helmholtz_zbar" ${molecular} ${resolved} ${ions} ${resume})

set(hydrides --hydro.sahaHeliumHydrides=true)
check_run("sahaHeliumHydrides requires" ${molecular} ${hydrides})
set(lithium --hydro.sahaLithiumHydrides=true)
check_run("sahaLithiumHydrides requires" ${molecular} ${lithium})
set(oxygen --hydro.sahaOxygenMolecules=true)
check_run("sahaOxygenMolecules requires" ${molecular} ${oxygen})
set(heavy --hydro.sahaDeuteratedOxygen=true)
check_run("sahaDeuteratedOxygen requires" ${molecular} ${resolved} ${heavy})
foreach(molecules IN ITEMS "${hydrides}" "${lithium}" "${hydrides};${lithium}"
    "${oxygen}" "${hydrides};${lithium};${oxygen}"
    "${oxygen};${heavy}" "${hydrides};${lithium};${oxygen};${heavy}")
  foreach(mode IN ITEMS resolved hydrogen both)
    set(flags ${molecular} ${resolved} ${molecules})
    if(NOT mode STREQUAL "resolved")
      list(APPEND flags ${ions})
    endif()
    if(mode STREQUAL "both")
      list(APPEND flags ${dions})
    endif()
    check_run("Incompatible helmholtz_zbar" ${flags} ${resume})
    check_run(1 ${flags} --checkpoint.interval=1)
    check_run(2 ${flags} ${resume})
  endforeach()
endforeach()
# Keep the exact same ions and hydrides but drop just OD/HDO/D2O.
check_run("Incompatible helmholtz_zbar" ${all_ions} ${hydrides} ${lithium} ${oxygen} ${resume})
check_run("Incompatible helmholtz_zbar" ${all_ions} ${resume})

# Toggle just the oxygen cations. They work independently of H- and D-.
set(oxygen_ions --hydro.sahaOxygenIons=true)
check_run("sahaOxygenIons requires" ${molecular} ${resolved} ${oxygen_ions})
foreach(base IN ITEMS "${molecular};${resolved};${oxygen}" "${all_ions};${oxygen};${heavy}")
  check_run("Incompatible helmholtz_zbar" ${base} ${oxygen_ions} ${resume})
  check_run(1 ${base} ${oxygen_ions} --checkpoint.interval=1)
  check_run(2 ${base} ${oxygen_ions} ${resume})
  check_run("Incompatible helmholtz_zbar" ${base} ${resume})
endforeach()

# Reject either missing prerequisite and detect changes in both directions.
set(heavy_ions --hydro.sahaDeuteratedOxygenIons=true)
set(both ${all_ions} ${oxygen} ${heavy} ${oxygen_ions})
check_run("sahaDeuteratedOxygenIons requires" ${all_ions} ${oxygen} ${heavy} ${heavy_ions})
check_run("sahaDeuteratedOxygenIons requires" ${all_ions} ${oxygen} ${oxygen_ions} ${heavy_ions})
check_run("Incompatible helmholtz_zbar" ${both} ${heavy_ions} ${resume})
check_run(1 ${both} ${heavy_ions} --checkpoint.interval=1)
check_run(2 ${both} ${heavy_ions} ${resume})
check_run("Incompatible helmholtz_zbar" ${both} ${resume})

# Formyl association uses CO directly and works without the water ions.
set(formyl --hydro.sahaFormylIons=true)
check_run("sahaFormylIons requires" ${molecular} ${resolved} ${formyl})
check_run("Incompatible helmholtz_zbar" ${both} ${heavy_ions} ${formyl} ${resume})
check_run(1 ${molecular} ${resolved} ${oxygen} ${formyl} --checkpoint.interval=1)
check_run(2 ${molecular} ${resolved} ${oxygen} ${formyl} ${resume})
check_run("Incompatible helmholtz_zbar" ${molecular} ${resolved} ${oxygen} ${resume})

# Old formyl checkpoints keep the two oxygen-bound isomers disabled.
set(isoformyl --hydro.sahaIsoformylIons=true)
set(carbon ${molecular} ${resolved} ${oxygen})
check_run("sahaIsoformylIons requires" ${carbon} ${isoformyl})
check_run("Incompatible helmholtz_zbar" ${carbon} ${formyl} ${isoformyl} ${resume})
check_run(1 ${carbon} ${formyl} ${isoformyl} --checkpoint.interval=1)
check_run(2 ${carbon} ${formyl} ${isoformyl} ${resume})
check_run("Incompatible helmholtz_zbar" ${carbon} ${formyl} ${resume})

# Carbon hydrides are independent of the oxygen and formyl modes.
set(ch --hydro.sahaCarbonHydrides=true)
check_run("sahaCarbonHydrides requires" ${molecular} ${ch})
check_run("Incompatible helmholtz_zbar" ${carbon} ${formyl} ${isoformyl} ${ch} ${resume})
check_run(1 ${molecular} ${resolved} ${ch} --checkpoint.interval=1)
check_run(2 ${molecular} ${resolved} ${ch} ${resume})
check_run("Incompatible helmholtz_zbar" ${molecular} ${resolved} ${resume})

set(methylene --hydro.sahaMethylene=true)
check_run("sahaMethylene requires" ${molecular} ${resolved} ${methylene})
check_run("Incompatible helmholtz_zbar" ${molecular} ${resolved} ${ch} ${methylene} ${resume})
check_run(1 ${molecular} ${resolved} ${ch} ${methylene} --checkpoint.interval=1)
check_run(2 ${molecular} ${resolved} ${ch} ${methylene} ${resume})
check_run("Incompatible helmholtz_zbar" ${molecular} ${resolved} ${ch} ${resume})
