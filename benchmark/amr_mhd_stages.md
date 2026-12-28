# Stage and rollback checks for the cold CT current sheet

This private diagnostic extends the [112-step experiment](amr_mhd_coarse_sheet.md)
with the same energy correction, thresholds, timestep calculation, initial
data and mesh. The first comparison adds observation only. A separate
replay tests a bounded extension of the projection. Both are test-only.

[Guillet et al., §4.3](https://ifm.mathematik.uni-wuerzburg.de/~klingen/ewExternalFiles/Guillet_et_al_2018.pdf#page=11)
apply positivity limiting at Runge–Kutta substeps and check cell and
face quadrature. The corresponding sample set here is the solver's
native Lobatto grid plus all fine-facing traces of the coarse cells.
I found no proof that the specific HLLD, CT and energy retry combination
remains admissible indefinitely. The [previous analysis](amr_mhd_sheet.md)
explains the fixed-curl constraint.

## What the audit observes

The [generator](amr_mhd_stages.py) reads the production translation unit,
the RK implementation and the existing volume test. It checks that each
insertion point is unique and writes private copies only in a new build
directory. The [observer](../tests/amr_mhd_stage.hpp) records one line
per inspected state. It stores counts, extrema and node indices without
retaining the samples.

| Event | Observed state |
|---|---|
| E | Entry to the ordinary solver, including calls on a proposed correction |
| 1, 2, 3 | A completed RK stage after the existing limiter and physical checks |
| V | Rejected trial after leaving the exception handler, before restoring the saved state |
| R | Restored fluid, potential and magnetic projection, before halving the timestep |

Each row scans 2,304 × 64 native samples and 1,024 × 16 coarse subface
samples using the solver's own node and trace operations. On entry, after
each completed stage and on rollback, every sampled density and gas
pressure must be positive, finite and pass the existing physical test.
The scan also checks the eight totals against the current solver call's
entry values and measures modal divergence and normal jump. The usual
2e-12 limit applies to all three. At rollback it compares every evolved
fluid coefficient and CT potential bitwise with the solver's saved state.

A trial that was vetoed can have invalid samples. It is counted separately.
The observer sees the state left by the veto, which can include partially
processed cells. The lowest reported pressure is the minimum in that
state, not necessarily the first sample visited by the solver. If density
is invalid, that sample is counted as bad without dividing by its density.
There is no claim of positivity before limiting or between sample points.

The [log checker](amr_mhd_stage_check.py) verifies the RK event order,
exact timestep halvings, interval clock, restart of the attempt count after
exhaustion, matching entry and rollback diagnostics, and the final time.
A separate build uses the untouched solver and original volume test.
Its two HPX localities run a serial reference and the actual distributed
computation in sequence. This comparison checks all modal fields and
potentials bitwise after each accepted step. Across the two executables
the checker compares the printed physical summaries and recovery history.

## Reproduce

Start at the repository root with the CPU dependencies available. Prepare
a fresh, out-of-tree directory and generate the observation units.

```sh
root=$PWD
work=$(mktemp -d)
python3 benchmark/amr_mhd_stages.py "$work/build/observed"
python3 -B benchmark/amr_mhd_projection.py "$work/build/probe.cpp"
```

Save the following as `$work/CMakeLists.txt`. The standard solver is in
a static archive. The audit executable supplies its observed translation
unit first, so the linker uses the archive only for the other components.

```cmake
cmake_minimum_required(VERSION 3.22)
project(sheet_stages LANGUAGES C CXX)
set(CMAKE_CXX_STANDARD 23)
find_package(HPX CONFIG REQUIRED)
find_package(HDF5 REQUIRED COMPONENTS C CXX)
find_library(stack NAMES stdc++exp stdc++_libbacktrace
    HINTS ${CMAKE_CXX_IMPLICIT_LINK_DIRECTORIES} REQUIRED)
include_directories("${repo}/include")
add_compile_options(-Wall -O1 -g0 -march=native -fno-fast-math -ffp-contract=off)
add_library(amr_mhd STATIC "${repo}/src/chemistry.cpp" "${repo}/src/amr_mhd.cpp"
    "${repo}/src/amr_parallel.cpp" "${repo}/src/amr_magnetic_launch.cpp"
    "${repo}/src/amr_collectives.cpp")
target_include_directories(amr_mhd PRIVATE "${repo}/include/third_party")
target_link_libraries(amr_mhd PUBLIC HPX::hpx)
set(obs "${CMAKE_CURRENT_BINARY_DIR}/observed")
add_library(observed OBJECT "${obs}/observed_mhd.cpp")
add_executable(sheet_audit "${obs}/observed_volume.cpp" $<TARGET_OBJECTS:observed>)
add_executable(sheet_probe "${CMAKE_CURRENT_BINARY_DIR}/probe.cpp" $<TARGET_OBJECTS:observed>)
foreach(target observed sheet_audit sheet_probe)
    target_include_directories(${target} PRIVATE "${repo}/src" "${repo}/tests"
        "${repo}/include/third_party")
    target_link_libraries(${target} PRIVATE HPX::hpx)
endforeach()
add_executable(check_amr_mhd_volume "${repo}/tests/check_amr_mhd_volume.cpp")
foreach(target sheet_audit sheet_probe check_amr_mhd_volume)
    target_link_libraries(${target} PRIVATE amr_mhd HDF5::HDF5 siloh5 ${stack})
endforeach()
```

```sh
cmake -S "$work" -B "$work/build" -Drepo="$root" -DCMAKE_BUILD_TYPE=Release
cmake --build "$work/build" --target sheet_audit sheet_probe check_amr_mhd_volume --parallel 2
"$work/build/sheet_audit" --sustain=current_sheet_3d --solver=hlld --mixed-retry \
    --sheet-checkpoint=320 --hpx:threads=1 > "$work/audit.log" 2>&1
```

Use one worker per locality. With the HPX launcher run
`$work/build/check_amr_mhd_volume` on two localities with the same
profile, solver and retry options, `--sites=2` and the checkpoint
described below. Capture both streams in `$work/control.log`. Then run

```sh
python3 benchmark/amr_mhd_stage_check.py "$work/audit.log" "$work/control.log"
```

The audit stops at the first accepted step reaching t ≥ 0.1, at 320
accepted steps, or at a physical rejection. Both solvers still receive
t = 10 as the eventual end time. On success pass the observed step count
as `--sheet-checkpoint` to the control. On rejection use the last accepted
count plus one so that the control must try the rejected step as well.

## Rejection at step 172

On MrCharlie, synchronized W8 DG3, HLLD and CT, the serial audit and
the unmodified paired run both stopped after 171 accepted intervals
at t = 0.061610945093825913. The control requested step 172. Both returned
failure with `No admissible patch MHD timestep`. The initial refinement
produced 2,304 cells with 1,024 coarse/fine faces. The four-step regrid
decisions left the topology unchanged.

| Last attempted interval | Final dt | Minimum native p | Patch/cell/node | Minimum subface p |
|---|---:|---:|---|---:|
| Ordinary | 5.349864797e-6 | −7.542467343e-7 | 217/1/38 | 0.002723787178 |
| Fine energy retry | 5.340716081e-6 | −7.479578869e-7 | 265/1/38 | 0.002723787468 |

Each call exhausted 12 trials. Each last veto had 16 invalid native nodes
and zero invalid subface nodes. On rollback the coldest native node was
89/1/38 at p = 9.959241659e-7, even with the fine proposal. The original
serial and distributed control checked the accepted counters and restored
fields on terminal rejection. The largest high magnetic mode difference
between the regenerated curl and the unadvanced cache was 2.776e-17.

Through acceptance, the minimum density and pressure of cell means were
0.989979 and 0.00394211. The lowest accepted native and coarse trace
pressures were 4.620545757e-10 and 0.00272395717. Maximum absolute drift,
divergence and normal jump were 5.329e-15, 6.939e-16 and 5.833e-15.
The 38 recoveries edited 1,600 cells cumulatively, including 128 coarse
cells across five mixed retries. Peak retained edit capacity was 12,288
bytes, excluding growth, allocator overhead and the comparison mesh.

| Two-locality control | Logical bytes | Buffers | Remote cells | Remote faces | Mixed edges |
|---|---:|---:|---:|---:|---:|
| Through acceptance | 11,151,009,520 | 8,920 | 2,568,960 | 4,281,600 | 71,360 |
| Terminal rejection alone | 119,997,888 | 96 | 27,648 | 46,080 | 768 |

The accepted history includes 2,459,956,704 bytes in 1,968 buffers from
solver calls that failed before successful recovery. Counts exclude HPX
overhead. The single-locality run reported zero traffic.

## Bounded projection replay

With density, momentum and magnetic field fixed, lower bounds on nodal
pressure are linear inequalities in the nine nonconstant energy modes.
[Motzkin and Schoenberg](https://doi.org/10.4153/CJM-1954-038-x) study
successive projections for linear inequalities. The existing test
projects onto the constraint of the lowest-pressure node. A 32-iteration
failure alone cannot establish infeasibility.

The [replay](amr_mhd_projection.py) reproduces the first 171 intervals
once with distribution off. At this point it copies the state into the
serial reference and compares each subsequent interval on one and two
owners. The checker requires the serial RK records to match the original
audit exactly through its rejection. From that interval onward it also
compares each RK record and projection diagnostic against the owner path.
The original volume check still compares accepted fields, timestep and
counters, and checks terminal rollback if the extension fails.

Only after the existing retries fail, the [probe](../tests/amr_mhd_projection.hpp)
rebuilds the ordinary fine proposal. For cold fine cells where the first
projection failed, it tries up to seven more blocks of 32 iterations,
carrying forward the same coefficients. The first check of each block
tests the last update of the preceding one. The target remains one eighth
of the cell mean state's pressure, with the existing 99% acceptance test,
pressure improvement and margin checks. There is no pressure floor.
The constant energy mode, CT potential, magnetic faces and other fields
remain untouched. Before one further solver call the probe checks all
samples and exact equality of the totals, divergence and normal jump with
their pre-edit values. A veto undoes the edits.

Run `$work/build/sheet_probe` under the same two-locality HPX launcher,
using `--sustain=current_sheet_3d --solver=hlld --mixed-retry --sites=2`
and `--sheet-checkpoint=176`. Capture both streams in `$work/probe.log`.
The control and audit are expected to exit nonzero on this input. Validate
the logged outcome rather than ignoring an arbitrary failure.

```sh
python3 benchmark/amr_mhd_stage_check.py "$work/audit.log" "$work/control.log" \
    --probe "$work/probe.log"
```

## Verified bounds

The original stage audit recorded 214 entries, 513 completed stages
and 1,741 rejected trials, each with a matching rollback. Every veto
occurred during the first stage. Across 4,209 scans there were 620,642,304
native and 68,960,256 subface sample visits. The vetoed states had
1,117,097 invalid native visits and no invalid subface visits. All other
scans passed. Among those scans the native and subface pressure minima
were 4.620545757e-10 and 0.002723943766. The maxima for call-relative
drift, divergence and jump were 7.883e-15, 7.533e-16 and 5.920e-15.
Deleting the first rollback record caused the checker to fail.

Of 64 selected fine cells on step 172, 48 passed the original projection
and 16 exhausted its budget. All 16 passed after additional iterations.
For the first such cell, patch 34 cell 2, the coldest node was 41 with
p = 9.959241659e-7 and anchor pressure −0.007613404. Its minimum pressure
divided by mean-state pressure rose from 0.00007509323 to 0.06258015 after
32 projections. After seven blocks the ratio was still 0.12321338, below
the 0.12375 criterion. The eighth block accepted at 0.12380964.

The additional proposal accepted step 172 with dt = 0.0006683148224.
Steps 173 through 176 also passed, including an ordinary energy recovery
at step 175. The serial and distributed records for the five intervals
agreed exactly across 8 solver entries, 58 vetoes, 58 rollbacks and 15
completed stages per path. The two-locality comparison passed for all
accepted fields and potentials. At t = 0.06478179935 the cumulative
minimum mean density and pressure were 0.988819 and 0.00393922. Accepted
native and trace pressure minima were 4.620545757e-10 and 0.002627840271.
The drift, divergence and jump maxima through acceptance remained
5.329e-15, 6.939e-16 and 5.833e-15. The 40 cumulative recoveries
edited 1,696 cells. Peak retained edit capacity stayed at 12,288 bytes.

Only the five paired intervals incurred remote work in this replay.
The solver counted 365,081,896 bytes in 292 buffers, including 179,996,832
bytes in 144 buffers from unsuccessful calls. There were 84,096 remote
cell evaluations, 140,160 remote face evaluations and 2,336 cross-owner
mixed edge visits.

This establishes a projection-budget failure on this interval. The test
stopped at 176 accepted steps. Sustained evolution to t = 0.1 or t = 10,
different layouts, accuracy and long-term stability remain unverified.
The repeated vetoes and small pressure margin argue against enabling
this diagnostic in the public driver.
