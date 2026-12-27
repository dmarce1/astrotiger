# Avoid sampling a mesh that will stay unchanged

AMReX [checks whether grids have changed](https://github.com/AMReX-Codes/amrex/blob/development/Src/Amr/AMReX_Amr.cpp#L2573-L2602)
before rebuilding data structures when efficient regridding is enabled.
The [AMReX overview](https://arxiv.org/abs/2009.12009) describes this
block-structured hierarchy. AstroTiger already compares the full layout
in `MHD::regrid`. The change defers the old-mesh diagnostic until that
comparison says there will be a change. The callback runs before WENO
reconstruction or transfer. Repeated requests for the existing layout
now skip a traversal of the leaf mesh. Actual changes still take both
samples. The tagging pass runs once in either case.

## Measurements

The control is `50bd904`. Both versions use GCC 13.3, C++23, `-O3
-march=native -DNDEBUG` and the same serial host adapter. The driver
comes from the literature-problem branch of `evolvePatchMHD` with a
counter inserted at the start of the sample lambda. These are times
for the **adapt call only**, including tagging and layout construction.
They exclude initialization, solver advances, checkpointing and reports.

The cases use P2 with constrained transport, one refinement level, patch
width parameter 2 and the smooth fast wave. Repeating the tag time of zero
requests the same layout. Alternating tag times 0.125 and zero changes
the layout every time. The two initial warm-up calls change and then
retain the layout. Each [pair](pairs.csv) then measures 96 static calls
or six moving ones per executable. Order alternated over 12 pairs on
MrCharlie CPU 10 with sibling 34 idle. Times are medians in microseconds
per call. Speedup is the median of paired ratios.

| Base grid | Layout | Samples per call, old → new | Control (µs) | Deferred (µs) | Speedup | Wins |
|---|---|---:|---:|---:|---:|---:|
| 32² | Fixed | 1 → 0 | 437.04 | 1.38 | 316.73× | 12/12 |
| 8³ | Fixed | 1 → 0 | 7562.65 | 2.57 | 2953.48× | 12/12 |
| 32² | Moving | 2 → 2 | 1722.82 | 1725.99 | 1.0004× | 6/12 |
| 8³ | Moving | 2 → 2 | 23678.51 | 23734.43 | 0.9975× | 4/12 |

The moving cases show no consistent gain. In 3D the median paired
slowdown was 0.25%. Median process peak RSS for the combined cases
was 15,256 KiB for the control and 15,260 KiB for the candidate.
One locality sends no messages or bytes between localities. Counts
refer to actual diagnostic calls. Hardware instruction and memory
traffic counters were not collected.

## Validation

The untimed comparison covers both dimensions, both layout sequences
and both synchronized and subcycled stepping. Each starts on the same
refined grid, attempts four adaptations and advances after each one.
The harness checks an in-memory restore halfway through. It requires
identical finite field and potential fingerprints, cell counts, timesteps,
fine steps, divergence, normal jumps, minimum pressure, energy and
printed reports, allowing only the expected change in sample count.
The timed harness checks all final results on every repetition group.

In addition, 42 tests across the patch, literature and volume suites
passed with HPX on one locality. The same eight checks with real HDF5
round trips in place of the in-memory restore matched the candidate
output byte for byte. This separate check enabled fine-step regridding,
wrote cycle 2 at t = 0.02 with offset 1, read with a final time of 0.04,
and checked all three metadata values. The serial harness below only
needs the in-memory restore.

## Reproduction

Use a fresh scratch directory, set `REPO` to the absolute path of this
repository and set `NEW` to the commit containing this change. Reserve a
physical core with its sibling and set `CPU` and `SIBLING` accordingly.

~~~bash
set -euo pipefail
cp "$REPO"/benchmark/mhd_regrid/{build.sh,check.sh,trial.cpp,pairs.py} .
for tree in control deferred; do
    mkdir "$tree"
    revision=50bd904
    if [[ $tree == deferred ]]; then revision=$NEW; fi
    git -C "$REPO" archive "$revision" include src/amr_mhd.cpp src/amr_mhd \
        src/mhd_run.cpp src/mhd_volume_run.hpp src/cuda_mhd_basis.hpp \
        src/cuda_mhd_schedule.hpp benchmark/amr_mhd_nested/serial.cpp |
        tar -xf - -C "$tree"
done
taskset -c "$CPU,$SIBLING" bash build.sh
taskset -c "$CPU" bash check.sh
taskset -c "$CPU" python3 pairs.py 12 6
~~~
