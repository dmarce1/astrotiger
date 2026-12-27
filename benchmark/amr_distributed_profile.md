# Historical MrCharlie AMR measurements

These measurements predate the HPX-only implementation. They describe
a retired transport and do not predict performance of the current code.
For current usage see [distributed AMR](amr_distributed.md). All new
comparisons must use HPX for inter-locality communication.

## Median problem time

[All 84 samples](amr_distributed_large.csv) were taken on December 26, 2026.
Times are milliseconds. Headers use localities × workers per locality.
The gain divides the old distributed time by the new distributed time.
The last column compares the optimized versions. Below 1 favors a single
locality.

| Problem | Control 1×4 | Control 2×2 | New 1×4 | New 2×2 | Distributed gain | New 1×4 / 2×2 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Euler RK, 128² | 1824.5 | 3047.8 | 1789.0 | 1905.7 | 1.599× | 0.939× |
| Euler RK, 24³ | 938.6 | 1691.3 | 937.0 | 1249.2 | 1.354× | 0.750× |
| Euler ADER, 24³ | 1261.2 | 2488.3 | 1262.7 | 1683.0 | 1.478× | 0.750× |
| SRHD RK, 128² | 452.7 | 823.8 | 445.8 | 498.9 | 1.651× | 0.894× |
| Self-gravity RK, 24³ | 1387.9 | 2532.4 | 1394.3 | 1896.0 | 1.336× | 0.735× |
| Gaussian M1, 32³ | 97.7 | 158.5 | 98.9 | 121.1 | 1.308× | 0.817× |
| Streaming M2, 32³ | 152.2 | 196.5 | 152.2 | 164.9 | 1.192× | 0.923× |

Euler on three levels was the closest to breaking even. It took 6.5% longer
on two localities. Self-gravity took 36.0% longer. The single-locality
medians moved by at most 2% between builds. With three trials per mode,
small differences warrant caution.

## Why the two processes waited

The first profile showed substantial time outside the explicit exchange and
reduction calls. This included a hidden synchronization point. On distributed
HPX, [the runtime worker count](https://github.com/TheHPXProject/hpx/blob/2aa123f05abf77956eaf88fadbe004070b16373e/libs/full/runtime_distributed/src/runtime_distributed.cpp#L1570-L1575)
calls `get_num_overall_threads` through AGAS, the HPX address service.
The old scheduler asked that question at each parallel patch phase and
face wave. The remote locality could wait for the console to run that
request. It sized each local task queue for both sites, even when the
local pool had just one worker.

The [scheduler](../src/amr_parallel.cpp) now asks its current HPX pool
for the number of workers. The retired transport
exchanged known-size halos directly between peers. Both changes matter.
In the one-worker diagnostic runs, changing reductions alone left the ranks
out of phase. Changing only the worker count left time in HPX buffer
exchange. The paired timings measure the combined change.

This follows the use of runtime traces to study concurrency in
[HPX applications](https://arxiv.org/abs/2210.06437) and the use of
[AMReX layout information](https://amrex-codes.github.io/amrex/doxygen/AMReX__FabArrayCommI_8H_source.html)
to prepare explicit receives and sends. The [communication guide](amr_distributed.md#distributed-cpu-paths)
describes how the current HPX-only transport works.

![Two locality CPU activity](amr_distributed_timeline.svg)

These [diagnostic samples](amr_distributed_timeline.csv) came from two
processes, **one worker per process** on CPUs 19 and 20, in a separate
shared-machine session. The darkest cells have the highest fraction of
samples in the application executable. Alternating dark bands in the
control show how often the ranks took turns. The optimized runs show
more simultaneous activity.

| Case | Version | Executable | HPX libraries | MPI libraries | Other |
| --- | --- | ---: | ---: | ---: | ---: |
| 128² SRHD | Control | 1,028 | 782 | 134 | 413 |
| 128² SRHD | Optimized | 1,039 | 80 | 15 | 245 |
| 24³ ADER | Control | 2,961 | 2,278 | 274 | 803 |
| 24³ ADER | Optimized | 2,960 | 822 | 75 | 425 |

A temporary Linux sampler recorded the instruction pointer and monotonic
timestamp on a 2 ms process CPU timer (`ITIMER_PROF`). After each run,
`dladdr` identified shared objects. The executable includes inlined code
and templates. Each pair of ranks shares a time axis from the first to the
last sample of its run, divided into 100 equal bins. Samples include
startup and shutdown. They estimate where CPU time went and cannot count
instructions, network packets or time asleep. Only the separate exclusive
runs in the timing tables support speed comparisons.


## Where the time went

A [separate profile](amr_distributed_profile.csv) ran each configuration
once. The table gives milliseconds accumulated over all intervals on each
rank. Each pair shows control → optimized. Buffer exchange includes variable
length transfers. Reduction time includes waiting for the other rank to
arrive. Other evolution time is the remainder after subtracting those two
timers from the evolution interval. It includes solver work and scheduling.
Times on different ranks overlap.

| Case, rank | Exchanges | Maxima | Exchange ms | Reduction ms | Other evolution ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| Euler 128², 0 | 203 | 219 | 114.7 → 19.8 | 1089.5 → 41.4 | 1516.3 → 1563.8 |
| Euler 128², 1 | 203 | 219 | 29.7 → 14.2 | 15.1 → 23.0 | 2670.0 → 1556.0 |
| ADER 24³, 0 | 20 | 37 | 6.8 → 13.1 | 1137.6 → 342.3 | 1160.0 → 1163.6 |
| ADER 24³, 1 | 20 | 37 | 17.7 → 15.1 | 2.5 → 310.9 | 2272.7 → 1165.0 |
| SRHD 128², 0 | 42 | 49 | 11.5 → 2.3 | 340.7 → 2.8 | 367.8 → 372.9 |
| SRHD 128², 1 | 42 | 49 | 5.3 → 2.2 | 2.8 → 3.7 | 709.5 → 370.5 |

On the 128² Euler control, rank 1 spent 1.15 s longer than rank 0
outside explicit collectives during evolution. Rank 0 waited about 1.09 s
in reductions. After the changes the difference outside collectives shrank
to 8 ms. Counting that whole second as network latency would misidentify the
problem.

Two residual costs stand out.

* On the optimized 24³ ADER case, rank 0 still spent 342 ms in 37 maxima
  compared with 13 ms exchanging buffers. Rank 1 spent 311 ms in maxima.
  The profile includes phase imbalance, runtime scheduling and MPI progress.
  It cannot separate them. The 3D self-gravity run also spent 316 ms
  in rank 0 reductions and 62 ms in exchanges. It keeps the Poisson solve
  on the console.
* The M2 front cut crosses no active face. It sends zero halos. On rank 1
  other evolution time fell from 92 to 57 ms. Rank 0 spent 50 ms outside
  its worker inside dispatch before the change and 13 ms afterwards.
  The optimized console still spent 24 ms constructing its worker state.
  The improvement in this case cannot be attributed to smaller halo messages.

## Work and logical traffic

The two implementations carried the same application payloads and nonempty
buffer counts for these workloads. The retired transport used one point-to-point send
per nonempty halo buffer here. It avoids a separate count exchange and skips
empty peers. These are logical payloads. MPI control packets, reductions, AGAS
requests, relays and serialization overhead are excluded. The [guide](amr_distributed.md#traffic-and-tuning) describes
how to vary the number of cycles per redistribution.

| Problem | Updates | Halo bytes | Buffers | Dispatch bytes | Buffers | Gravity bytes | Buffers |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Euler RK, 128² | 1,118,208 | 23,790,592 | 406 | 25,575,900 | 4 | 0 | 0 |
| Euler RK, 24³ | 86,016 | 84,223,744 | 120 | 9,834,318 | 2 | 0 | 0 |
| Euler ADER, 24³ | 86,016 | 26,952,064 | 40 | 9,834,318 | 2 | 0 | 0 |
| SRHD RK, 128² | 135,168 | 4,036,608 | 84 | 5,509,614 | 2 | 0 | 0 |
| Self-gravity RK, 24³ | 129,024 | 126,335,616 | 180 | 19,668,636 | 4 | 2,900,032 | 32 |
| Gaussian M1, 32³ | 471,040 | 1,679,360 | 20 | 4,553,166 | 6 | 0 | 0 |
| Streaming M2, 32³ | 835,584 | 0 | 0 | 10,649,178 | 2 | 0 | 0 |

## Median process time in milliseconds

Launching two processes on this host added roughly 0.62–0.66 seconds to
the distributed application clock, compared with roughly 0.08–0.09 seconds
for one. Startup and shutdown matter especially on short radiation runs.

| Problem | Control 1×4 | Control 2×2 | New 1×4 | New 2×2 |
| --- | ---: | ---: | ---: | ---: |
| Euler RK, 128² | 1913.4 | 3688.9 | 1881.3 | 2556.1 |
| Euler RK, 24³ | 1016.8 | 2344.3 | 1012.5 | 1904.7 |
| Euler ADER, 24³ | 1337.4 | 3137.7 | 1340.0 | 2331.1 |
| SRHD RK, 128² | 537.1 | 1475.1 | 533.3 | 1147.3 |
| Self-gravity RK, 24³ | 1474.9 | 3174.1 | 1482.7 | 2538.4 |
| Gaussian M1, 32³ | 180.7 | 780.2 | 181.8 | 740.4 |
| Streaming M2, 32³ | 231.2 | 819.6 | 231.2 | 796.7 |

## Archived setup

The matched builds shared physics and all objects except the parallel
patch library at `e2d7055`. The control used HPX collectives and global
worker counts. The other configuration used locality-specific worker
counts and the retired transport. The changes were measured together.
Release builds used native CPU instructions with GCC 13.3. Each mode
had one warmup and three recorded trials in rotating order on CPUs
12, 13, 19 and 20 of socket 1. All SMT siblings were reserved. The
harness rejected work or diagnostic differences. The problem clock
excluded startup, shutdown and the launcher. Output was disabled.

## Archived validation data

The [larger checkpoint checks](amr_distributed_large_checks.csv) and
[integration comparisons](amr_distributed_integration.csv) belong to
the historical binaries above. The current test matrix is described in
[distributed AMR](amr_distributed.md).
