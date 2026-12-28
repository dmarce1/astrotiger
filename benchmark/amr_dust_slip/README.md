# Periodic gas and dust slip on adaptive meshes

This private CPU check uses the concentration, initial velocities and grain
parameters from [dust_hydro.cpp](../dust_hydro.cpp). Start both meshes on
a uniform 6³ grid of 2³ blocks. Cap each synchronized interval at the next
of 32 equally spaced times through 0.05. Check the gas jump indicator every
two steps and the dust density every four steps. The gas can refine once
and the grains twice. At step 4 both fields refine. At step 8 the two dust
bands straddle the tag threshold, so only one reaches the finest resolution.

## Running the checks

Set `work` to an existing absolute scratch directory and `two` and `three`
to the launcher commands. Use an empty `three` for a two-site build.
In a private test build, supply the normal HPX and HDF5 dependencies,
enable testing and provide a two-locality HPX launcher. The optional second
launcher adds the three-locality restart. Each launcher takes the executable
and its arguments and places one HPX worker per assigned physical core.

```sh
printf '%s\n' 'cmake_language(DEFER CALL include "${PROJECT_SOURCE_DIR}/cmake/amr_dust_drag.cmake")' > "$work/register.cmake"
cmake -S . -B "$work/build" -DBUILD_TESTING=ON -DOCTOII_CUDA=OFF \
  -DCMAKE_PROJECT_octoII_INCLUDE="$work/register.cmake" \
  -DOCTOII_AMR_LAUNCHER="$two" -DOCTOII_AMR_THREE_LAUNCHER="$three"
cmake --build "$work/build" --target amr_dust_slip
ctest --test-dir "$work/build" -R 'AmrDistributed.DustSlip' --no-tests=error -V
```

The two-owner writer saves the accepted step 4 before and after the joint
remap and the completed step 32. The one-owner run checks the uniform prefix
against serial `dust::Hydro`, then compares the complete adaptive run with
the writer. Each restart changes ownership to one, two reversed or three
localities. The last owner vetoes both staged grids. Every owner checks
its old state, clock and revisions, retries the remap, and compares all
gas modes and dust fields bit for bit at the remap and final endpoints.
The checkpoints stream at most 64 rows per batch. Verification reads a
second owner-local state for comparison.

## Reading the output

The unit-volume cosine has zero discrete mean. Gas mass is 1, dust mass
is 0.1, total momentum is (0, 0, 0.0025) and initial energy is 0.01503125.
`dv` is the difference between mass-weighted axial velocities. The profile
is spatially varying, so the homogeneous [DUSTYBOX solution of Laibe and
Price](https://arxiv.org/abs/1106.1736) does not predict this velocity.
`gas_gain` measures total gas energy gained since initialization. `dE`
measures the change in gas plus dust energy since the segment started,
adding back the measured kinetic losses during pressureless transport
and remapping. `drag_residual` isolates the source exchange.

- `start` is the accepted step at entry. `steps` is the final step.
  `updates` counts gas and dust cells advanced during that segment.
- `migrated` counts same-resolution cells whose owner changed during a
  remap. `first_dust` counts the subset moved at the joint remap.
  `finer` counts remote drag overlaps in fine cells, gas first.
- `gas`, `dust`, `drag`, `regrid` and `checkpoint` give outgoing logical
  bytes and packets for successful evolution and its own field I/O.
  Checkpoint metadata bytes are separate. These counters exclude the
  verification reads, rejected remap, diagnostic reduction, collective
  votes and HPX framing. They measure work and payload only.
