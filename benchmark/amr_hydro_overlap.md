# Overlapping distributed hydro traces with patch work

**Single-worker RK localities benefited most.** On MrCharlie with four
physical cores, overlap reduced total problem time at four localities
by 10.9% at 64³ and 13.0% at 80³. All five RK pairs improved.
One locality with four workers was faster than every distributed
configuration. This experiment measures two process layouts against
one HPX locality on the same host. It cannot predict multi-node scaling.

The default for distributed CPU hydro is overlap for RK when the local
HPX pool has one worker. ADER and larger pools keep the immediate wait.
Set `ASTROTIGER_AMR_HYDRO_OVERLAP=1` on all localities to force overlap
for either integrator, or `0` for the immediate wait. The selection
does not affect the HPX collective order or volume of data.

## Median problem times

Seconds around `problems::run` with output disabled, including mesh
initialization, distribution and gathering. Each HPX layout is written
as **localities × workers per locality**. Both percentages compare the
overlap time to the named control. Negative means faster. The last
column counts trials with lower problem time than the paired wait.
See the [50 individual trials](amr_hydro_overlap.csv) for process
wall time including startup and shutdown, memory and worker profiles.

| Sedov | Distributed | 1×4 | Wait | Overlap | vs wait | vs 1×4 | Faster pairs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| RK 64³ | 2×2 | 4.292 | 5.066 | 5.091 | +0.5% | +18.6% | 2/3 |
| RK 64³ | 4×1 | 4.292 | 7.177 | 6.394 | −10.9% | +49.0% | 3/3 |
| ADER 64³ | 2×2 | 3.750 | 4.847 | 5.098 | +5.2% | +35.9% | 0/3 |
| ADER 64³ | 4×1 | 3.750 | 5.754 | 5.680 | −1.3% | +51.5% | 2/3 |
| RK 80³ | 2×2 | 6.996 | 9.430 | 9.719 | +3.1% | +38.9% | 1/2 |
| RK 80³ | 4×1 | 6.996 | 13.171 | 11.457 | −13.0% | +63.7% | 2/2 |
| ADER 80³ | 2×2 | 7.277 | 9.102 | 9.191 | +1.0% | +26.3% | 1/2 |
| ADER 80³ | 4×1 | 7.277 | 10.562 | 10.631 | +0.7% | +46.1% | 1/2 |

Each fresh launch ran one coarse step and two fine steps with 8³
octree blocks and one level of refinement. At 64³ there were 568
patches, 290,816 leaf cells and 323,584 updates. At 80³ there were
1,056 patches, 540,672 leaf cells and 573,440 updates. The previous
[48³ comparison](amr_3d_sync.md) had 139,264 leaf cells and ran
three coarse steps. The short interval here gives setup and gathering
more weight. The three 64³ repeats and two 80³ repeats are too few to
resolve small differences confidently.

## Where the time went

Each pair of values is **wait → overlap**. Seconds are the median of
the largest per-locality counter in each run. The evolve clock includes
the solver's waits. The exchange clock includes posting and exposed
wait, excluding the callback's interior work. The reduction clock
includes arrival skew. Maxima can come from different ranks and must
not be added. The memory column sums the localities' peak RSS from GNU
time for each run and reports the median in MiB. Peaks can occur at
different times, and shared pages can be counted more than once.

| Sedov | HPX | Evolve (s) | Exchange (s) | Reduction (s) | Sum of peaks (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: |
| RK 64³ | 2×2 | 2.541 → 2.464 | 0.044 → 0.042 | 0.179 → 0.107 | 1796 → 1786 |
| RK 64³ | 4×1 | 4.318 → 3.449 | 1.748 → 0.826 | 2.114 → 1.272 | 1977 → 1976 |
| ADER 64³ | 2×2 | 2.792 → 2.785 | 0.024 → 0.018 | 0.176 → 0.180 | 1355 → 1356 |
| ADER 64³ | 4×1 | 3.154 → 3.201 | 0.349 → 0.363 | 0.584 → 0.580 | 1528 → 1528 |
| RK 80³ | 2×2 | 4.548 → 4.811 | 0.072 → 0.069 | 0.403 → 0.477 | 3205 → 3193 |
| RK 80³ | 4×1 | 7.587 → 5.845 | 3.042 → 1.405 | 3.757 → 2.004 | 3446 → 3446 |
| ADER 80³ | 2×2 | 4.984 → 5.202 | 0.032 → 0.045 | 0.376 → 0.496 | 2401 → 2399 |
| ADER 80³ | 4×1 | 5.635 → 5.669 | 0.605 → 0.590 | 1.156 → 1.183 | 2633 → 2632 |

At 4×1 the RK evolution alone improved by 20.1% and 23.0%. At 80³
its exposed exchange fell by 1.64 s. The two-worker localities had
only 72 ms of exposed RK exchange at that size. For ADER at 4×1 the
evolution clock was slightly slower in all five pairs, even though
the total problem time sometimes improved. A predictor is exchanged
once per active step. RK sends the final limited trace at every stage.
These counts and the short exposed ADER waits help explain the different
opportunity for overlap.

## Data transferred

Within each row the measured counts matched in every trial of both
schedules. Bytes and nonempty peer buffers are logical totals across
ranks. Exchange and maximum calls are per rank. HPX framing and the
transport's packetization are outside these counters.

| Sedov | HPX | Trace bytes | Trace buffers | Halo bytes | Halo buffers | Exchanges | Maxima |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| RK 64³ | 2×2 | 72,291,840 | 28 | 72,364,544 | 30 | 15 | 18 |
| RK 64³ | 4×1 | 149,122,560 | 168 | 149,177,472 | 174 | 16 | 18 |
| ADER 64³ | 2×2 | 25,113,600 | 8 | 25,186,304 | 10 | 5 | 10 |
| ADER 64³ | 4×1 | 51,801,600 | 48 | 51,856,512 | 54 | 6 | 10 |
| RK 80³ | 2×2 | 103,257,600 | 28 | 103,392,768 | 30 | 15 | 18 |
| RK 80³ | 4×1 | 211,914,240 | 168 | 212,016,000 | 174 | 16 | 18 |
| ADER 80³ | 2×2 | 36,172,800 | 8 | 36,307,968 | 10 | 5 | 10 |
| ADER 80³ | 4×1 | 74,227,200 | 48 | 74,328,960 | 54 | 6 | 10 |

The halo counters include the [ordered patch moment sum](../include/amr_moment_sum.hpp).
The trace columns subtract this sum. There is one synchronization per
coarse step and one row of 16 doubles per patch. Two localities exchange
all rows in two buffers. With four equal owners, three ranks send their
rows to rank zero and receive one combined row each, for six buffers.
The separate distribution and collection totals at 64³ were 139,599,742
bytes in two buffers at 2×2 and 209,411,706 in six at 4×1. At 80³ these
were 259,537,454 and 389,328,522 bytes with the same buffer counts.

## Validation and timing conditions

The timed revision was `97dc5ee`, with the CPU schedules from `b6c73a3`,
GCC 13.3 Release, native CPU instructions and the HPX parcelport on
MrCharlie. Both orders were forced in one binary, SHA-256
`b57ccc42417dfa622e16685632373c6559d31aac613ba266383d311695adf26b`. The final default
in `8741b96` follows the measurements. The timed host was 100% idle at
preflight under the global and CPU locks. An earlier preflight found
compilers and exited before launching any trials. The five-second
monitor saw at most 0.152 cores of combined activity outside cores 8–11,
including a single sample with a desktop process. All measured runs are
included.

On MrCharlie, the integrated preview `0f36842` combined `5f53401` with
the dark-matter changes in `7283059`. All 69 distributed checkpoint
cases, four Euler restarts, the HPX-only check and both overlap tests
passed. The earlier serial reference had trapped in the gravity heat
redistribution on two heavy-particle restarts. The integrated checks
require a clean rejection for the original inputs and two crossings
for the separate lighter-particle case. At 64³ subcycled and 16³
synchronized, both hydro schedules matched the one-locality control
byte for byte for the checkpoint datasets and numeric attributes
with two total workers. The timing matrix used four total workers and
compared work counts and printed diagnostics without writing checkpoints.

The final default and the merged physics inputs at `8741b96` passed
the same 69-case suite, both overlap tests, the HPX-only check and a
separate synchronized 16³ comparison on Sagan.

## What can run while a halo is in flight?

[Charrier, Hazelwood and Weinzierl](https://arxiv.org/pdf/1806.07984#page=16)
distinguish work internal to a subdomain from work on its boundary.
The [radiation schedule](amr_radiation_overlap.md) already exploits that
distinction in AstroTiger. Hydro has two different dependencies.

* **RK** retains the first exchange for limiter stencils and the coarse
  stage history. The owner limits the state, enforces realizability and
  prepares the derivative before posting the final stage traces. The
  patch derivative writes the stage increment while those traces are
  in flight. This ordering matters for SRHD and Helmholtz, whose node
  checks can change the outgoing state.
* **ADER** computes cell predictors and volume terms first. The owner
  posts the space-time coefficients, then computes internal face fluxes
  and the moment drift when required. The fluxes modify the provisional
  solution and leave the predictors unchanged.

Both paths wait and unpack before solving interfaces between patches.
They retain the same active levels, coarse/fine time interpolation and
face order for synchronized and subcycled steps. There is no second
state copy. The [partition](../include/amr_distribution.hpp) packs
each active donor once per peer. Even a locality without active cells
participates. If an interior throws, the [HPX exchange](../src/amr_collectives.cpp)
drains the outstanding future before the existing face-phase failure
vote. No collective was added. The single-locality and CUDA batch
schedules remain unchanged.

## Reproducing the comparison

Use the CPU Release build with distributed HPX. `mpiexec` launches HPX
localities on this host. All communication is through HPX.
The launcher for each rank is a shell script with executable permissions
that sets a CPU mask and executes the command passed to it. For the
MrCharlie run, save this as `pin` and make it executable.

```bash
#!/bin/bash
set -eu
rank=$OMPI_COMM_WORLD_LOCAL_RANK
case "$OMPI_COMM_WORLD_LOCAL_SIZE" in
    2) mask=$((8+2*rank)),$((9+2*rank)) ;;
    4) mask=$((8+rank)) ;;
    *) exit 2 ;;
esac
exec taskset -c "$mask" "$@"
```

```bash
launch=(--threads 4 --launcher 2 "mpiexec -n 2 --bind-to none $PWD/pin"
                   --launcher 4 "mpiexec -n 4 --bind-to none $PWD/pin")
for width in 64 80; do
    repeats=3
    if [ "$width" = 80 ]; then repeats=2; fi
    taskset -c 8-11 python3 benchmark/bench_hydro_overlap.py build/astrotiger \
        "${launch[@]}" --width "$width" --block 8 --end 1e-6 --repeats "$repeats" \
        --profile --peak-rss > "hydro_$width.csv"
done
```

The [driver](bench_hydro_overlap.py) rotates and reverses the execution
order. It checks the solver diagnostics, mesh and update counts against
the one-locality control. It also checks distributed traffic and, with
`--profile`, collective counts against the immediate-wait run with the
same number of localities. With `--verify`, it compares final numeric
checkpoint attributes and datasets using `compare_patch_fields` in
place of timing. Add `--synchronized` to turn off subcycling.
`AmrDistributed.HydroOverlap` runs a small checkpoint comparison when
CMake's `ASTROTIGER_AMR_LAUNCHER` is set to a two-locality launcher.
