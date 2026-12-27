# Overlapping radiation halos with patch interiors

**On MrCharlie, one worker per locality benefited in all 80 paired
trials.** At 48³ with four physical cores, four localities fell from
109.71 to 68.86 ms. One locality with four workers took 86.36 ms in
the control. These are warmed advance times for one CPU host. They
exclude process startup and do not establish scaling between nodes.
[Fresh-process timings](#startup-and-first-advance) show why
one locality remains the better choice for short runs on this host.

Use overlap by default on single-worker localities. With two workers per
locality the result was mixed. The 16³ run took 6.2% longer with overlap,
32³ with 8³ blocks took 2.1% longer, and the largest improvement was
0.6%. The production driver keeps the original wait on multi-worker
localities. The benchmark can still force either ordering. This choice
changes neither the collective sequence nor the payload, so different
local pool sizes are compatible.

## Timings

Each row gives **localities × workers per locality**. Grids use 2:1
subcycling unless marked sync. The speed ratio divides median control
time by median overlap time. Faster pairs count lower wall times with
overlap. The one-locality control columns both use the same code.
See [all 960 per-rank records](amr_radiation_overlap.csv).

| Grid | Block | Cycles | HPX | Wait (ms) | Overlap (ms) | Wait / overlap | Faster pairs | Peak MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16³ | 4³ | 24 | 1×2 | 68.50 | 68.83 | 0.995× | 2/8 | 23.3 |
| 16³ | 4³ | 24 | 2×1 | 93.06 | 65.55 | 1.420× | 8/8 | 40.1 |
| 16³ | 4³ | 24 | 1×4 | 49.71 | 49.07 | 1.013× | 3/8 | 24.7 |
| 16³ | 4³ | 24 | 2×2 | 43.09 | 45.77 | 0.941× | 1/8 | 41.3 |
| 16³ | 4³ | 24 | 4×1 | 47.67 | 37.82 | 1.260× | 8/8 | 40.1 |
| 32³ | 4³ | 8 | 1×2 | 80.30 | 80.11 | 1.002× | 6/8 | 32.9 |
| 32³ | 4³ | 8 | 2×1 | 101.99 | 69.85 | 1.460× | 8/8 | 43.1 |
| 32³ | 4³ | 8 | 1×4 | 59.94 | 59.71 | 1.004× | 6/8 | 37.4 |
| 32³ | 4³ | 8 | 2×2 | 47.14 | 47.04 | 1.002× | 6/8 | 47.3 |
| 32³ | 4³ | 8 | 4×1 | 53.51 | 38.14 | 1.403× | 8/8 | 42.4 |
| 32³ | 8³ | 6 | 1×2 | 104.45 | 103.57 | 1.008× | 5/8 | 37.0 |
| 32³ | 8³ | 6 | 2×1 | 165.23 | 100.36 | 1.646× | 8/8 | 45.4 |
| 32³ | 8³ | 6 | 1×4 | 66.48 | 66.19 | 1.004× | 5/8 | 37.3 |
| 32³ | 8³ | 6 | 2×2 | 58.92 | 60.16 | 0.980× | 2/8 | 49.5 |
| 32³ | 8³ | 6 | 4×1 | 91.08 | 56.64 | 1.608× | 8/8 | 43.1 |
| 48³ | 8³ | 4 | 1×2 | 131.23 | 131.59 | 0.997× | 3/8 | 55.7 |
| 48³ | 8³ | 4 | 2×1 | 199.40 | 120.97 | 1.648× | 8/8 | 51.8 |
| 48³ | 8³ | 4 | 1×4 | 86.36 | 85.96 | 1.005× | 4/8 | 60.5 |
| 48³ | 8³ | 4 | 2×2 | 74.25 | 73.79 | 1.006× | 5/8 | 60.5 |
| 48³ | 8³ | 4 | 4×1 | 109.71 | 68.86 | 1.593× | 8/8 | 46.5 |
| 32³ sync | 8³ | 8 | 1×2 | 86.00 | 86.69 | 0.992× | 2/8 | 36.9 |
| 32³ sync | 8³ | 8 | 2×1 | 145.48 | 86.15 | 1.689× | 8/8 | 44.5 |
| 32³ sync | 8³ | 8 | 1×4 | 52.67 | 53.23 | 0.989× | 4/8 | 43.1 |
| 32³ sync | 8³ | 8 | 2×2 | 48.63 | 48.54 | 1.002× | 5/8 | 49.1 |
| 32³ sync | 8³ | 8 | 4×1 | 78.45 | 48.79 | 1.608× | 8/8 | 42.8 |

## What held up the peers

In the first profiled 48³ trial at 2×1, locality 1 spent 98.26 ms in
halo exchange while locality 0 spent 98.99 ms at the reduction. With
overlap those intervals fell to 21.56 and 20.97 ms. This pattern is
consistent with a single worker delaying progress on a peer's result
while doing its own flux work. The timers include scheduling and arrival
skew. They do not measure network latency directly. In the 2×2 control,
the longest exchange time in that trial was only 1.12 ms. There was
little exposed wait left to hide.

The two times in each column are **wait → overlap**, measured on the
slowest rank for that counter. Counts of halo calls and votes are per
rank. Bytes and buffers are per trial across all ranks. Both orders
have identical counts. Peak MiB in the wall table is per process.

| Grid | Block | HPX | Exchange (ms) | Votes (ms) | Halo calls | Votes | Halo bytes | Buffers | Active peer slots |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16³ | 4³ | 2×1 | 44.38 → 19.49 | 43.85 → 18.70 | 48 | 48 | 1474560 | 96 | 100.0% |
| 16³ | 4³ | 2×2 | 2.72 → 1.96 | 1.84 → 3.90 | 48 | 48 | 1474560 | 96 | 100.0% |
| 16³ | 4³ | 4×1 | 20.06 → 10.80 | 18.54 → 9.07 | 48 | 48 | 2949120 | 384 | 66.7% |
| 32³ | 4³ | 2×1 | 50.45 → 19.52 | 50.46 → 18.72 | 16 | 16 | 1277952 | 32 | 100.0% |
| 32³ | 4³ | 2×2 | 1.20 → 0.91 | 1.64 → 1.71 | 16 | 16 | 1277952 | 32 | 100.0% |
| 32³ | 4³ | 4×1 | 25.36 → 10.29 | 25.42 → 9.89 | 16 | 16 | 2555904 | 128 | 66.7% |
| 32³ | 8³ | 2×1 | 81.07 → 19.76 | 81.16 → 18.85 | 12 | 12 | 1474560 | 24 | 100.0% |
| 32³ | 8³ | 2×2 | 1.08 → 1.44 | 2.18 → 0.99 | 12 | 12 | 1474560 | 24 | 100.0% |
| 32³ | 8³ | 4×1 | 44.53 → 12.94 | 45.20 → 11.16 | 12 | 12 | 2949120 | 96 | 66.7% |
| 48³ | 8³ | 2×1 | 99.36 → 21.62 | 99.33 → 20.84 | 8 | 8 | 1638400 | 16 | 100.0% |
| 48³ | 8³ | 2×2 | 1.06 → 0.85 | 1.80 → 4.15 | 8 | 8 | 1638400 | 16 | 100.0% |
| 48³ | 8³ | 4×1 | 55.32 → 13.56 | 54.38 → 13.00 | 8 | 8 | 3276800 | 64 | 66.7% |
| 32³ sync | 8³ | 2×1 | 70.90 → 18.06 | 68.01 → 14.77 | 8 | 8 | 1441792 | 16 | 100.0% |
| 32³ sync | 8³ | 2×2 | 0.86 → 0.59 | 0.74 → 0.65 | 8 | 8 | 1441792 | 16 | 100.0% |
| 32³ sync | 8³ | 4×1 | 39.62 → 10.13 | 39.07 → 9.21 | 8 | 8 | 2883584 | 64 | 66.7% |

Active peer slots divide nonempty buffers by the number of directed
remote pairs times the halo calls per rank. At two localities every
remote slot carried data. At four, two of three destinations per
sender were active on average. Empty slots already carry zero halo
values. A sparse replacement would still need to deliver eight directed
buffers per four-locality tick. These measurements do not isolate any
cost of the four empty slots. Retain the HPX collective for these dense
layouts and revisit sparse actions at higher locality counts.

## Startup and first advance

**One locality finished this short job fastest.** On four physical
cores, 4×1 with overlap completed the four warm advances in 66.66 ms
versus 80.82 ms for 1×4. Including launch and shutdown, 4×1 took
726.66 ms versus 180.85 ms for 1×4. The distributed console alone
spent over 360 ms getting from process entry to the HPX user function.
This benchmark uses one mesh per process, a fresh HPX runtime and a
single 48³ problem with 8³ blocks. Each launch performs one initial
subcycled advance followed by four more, totaling 860,160 cell updates.

All times below are medians in milliseconds, **wait → overlap**.
For each phase take the largest rank time in each launch, then the
median of six launches per schedule. Process wins count faster launches
with overlap. The [raw records](amr_radiation_startup.csv) cover all
60 launches. The [driver notes](#fresh-processes) define the clocks.

| HPX | Whole process | HPX startup | Mesh setup | First advance | Next four | Process wins |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1×2 | 236.18 → 235.88 | 19.01 → 18.91 | 15.52 → 17.98 | 36.65 → 36.99 | 126.35 → 126.67 | 2/6 |
| 2×1 | 828.57 → 765.45 | 346.36 → 347.81 | 10.28 → 10.35 | 43.95 → 50.44 | 193.20 → 119.57 | 6/6 |
| 1×4 | 180.85 → 184.66 | 22.34 → 23.31 | 16.22 → 20.02 | 24.68 → 24.01 | 80.82 → 81.44 | 1/6 |
| 2×2 | 733.09 → 736.38 | 371.64 → 369.44 | 12.95 → 12.69 | 26.74 → 24.33 | 76.14 → 75.68 | 1/6 |
| 4×1 | 773.34 → 726.66 | 369.44 → 363.34 | 10.25 → 10.40 | 29.19 → 27.16 | 108.15 → 66.66 | 6/6 |

At 2×1 and 4×1, overlap won every process and warm comparison, reducing
total process time by 7.6% and 6.0% respectively. The first advance at
2×1 took 14.8% longer by median, with three wins and three losses.
At 2×2, overlap won just one of six launches. Its median process time
rose 0.4%. The console startup and setup phases precede the schedule
choice taking effect. Differences there indicate launch variability.

All 30 pairs agreed on the per-rank energy sums, work and traffic.
Payload counts cover all five advances across all senders. RSS is the
median of the largest per-process high-water mark at the end of the
advances, before shutdown. Memory used by separate processes adds up
across localities, even when the per-process figure falls.

| HPX | Halo bytes | Buffers | RSS in MiB, wait → overlap |
| --- | ---: | ---: | ---: |
| 1×2 | 0 | 0 | 33.61 → 33.56 |
| 2×1 | 2,048,000 | 20 | 45.38 → 45.38 |
| 1×4 | 0 | 0 | 33.76 → 33.54 |
| 2×2 | 2,048,000 | 20 | 46.68 → 46.50 |
| 4×1 | 4,096,000 | 80 | 43.80 → 43.13 |

The CPU executable at `445b30c` used the production schedule code
merged in `7c6cbed`. The driver forces both schedules. All 485 audited inputs
matched the MrCharlie copy. This separate exclusive run used
the same physical cores as the paired matrix. The host was 100% idle
at preflight. The monitor saw one kernel migration thread on CPU 25
and no competing application. Outside activity peaked at 0.238 cores
over a five-second sample. All trials are included.

* Executable SHA-256 `c268e90143450f413f1bfd486c866ad31b08ef5a7fa46e19dc8348fea1bedb6a`
* CSV SHA-256 `f92455d6121529ff7ae93c0640a7590427f8c3768e795da8255b77939a3fd126`

## Where the wait moved

[Octo-Tiger's boundary action](https://github.com/STEllAR-GROUP/octotiger/blob/623bf699f/src/node_server_actions_3.cpp#L72-L81)
tags each payload with a direction and cycle. Its
[radiation exchange](https://github.com/STEllAR-GROUP/octotiger/blob/623bf699f/src/radiation/rad_grid.cpp#L755-L787)
sends to neighbors before it joins the receive continuations and
finishes the AMR boundary. [Marcello et al., §2.10](https://arxiv.org/pdf/2101.08226#page=8)
describe the sibling exchanges. Two related Octo-Tiger studies discuss
[completion futures](https://arxiv.org/pdf/2303.08058#page=5) and
[buffer lifetimes for aggregated tasks](https://arxiv.org/pdf/2210.06438#page=5).
[Hünich and Knüpfer](https://peerj.com/articles/cs-1203.pdf#page=12)
separate the cost of posting halos, working on interiors, waiting and
updating boundaries. The measurements here are for AstroTiger on CPUs.

AstroTiger at `de832a8` and the HPX-only baseline `394dde0` waited
immediately after starting each halo transpose. The experiment changes
when the [radiation solver](../include/amr_radiation.hpp) waits. Each
owner still packs the unique active donors for each peer once. It sets
aside its own buffer and starts a generation of HPX `all_to_all`.
While the future is pending, the driver runs the existing patch loop.
Interior fluxes read only owned current states and write pending states.
The driver then gets the future, restores the local buffer, unpacks the
halo and updates interfaces in the original order. There is no additional
mesh copy or task per peer. The [collective](../src/amr_collectives.cpp)
borrows the callback only for the duration of the call.

An idle locality participates in the same generations. If the interior
fails, the driver saves the exception and leaves the handler before
waiting, since HPX can migrate the task during suspension. It drains
the exchange before propagating the error to the existing failure vote.
All owners roll back previously accepted fine ticks on rejection.
Every future completes before the driver exits or HPX releases the
communicators at shutdown.

## What the benchmark measures

The [paired driver](amr_radiation_overlap.cpp) advances 3D M1 on a
periodic octree with a single refined level. Tags on either side of
the center refine eight parent blocks. The driver uses a spatially
varying energy, three nonzero flux components and scattering. Each
timed interval covers the specified cycles of the production advance,
including packing, communication, fluxes, scattering and votes.
It excludes initialization, runtime startup, the initial distribution,
regridding, final gathering and verification. Compare the separate
[3D hydro results](amr_3d_sync.md) for application timings.

Each trial uses the maximum wall time across localities. Tables report
the median of eight unprofiled trials per schedule. Both schedules use
the same executable, layout and initial conditions. The driver alternates
the first schedule in each pair and checks every owned state byte,
outgoing payload total and nonempty buffer count after each pair.
One locality runs the same local loop for either schedule, providing a
control for timing noise. The two profiled pairs per distributed layout
are separate from the wall samples. The exchange timer includes initiation
and the remaining wait, excluding interior work. Maxima for exchange
and votes can occur on different ranks and should not be added.

Peak RSS is the largest per-process lifetime high-water mark from
`getrusage`. Both test meshes coexist in the process, so the figure
cannot isolate a memory difference between the schedules. Bytes and
nonempty buffers count the logical halo traffic summed over senders.
HPX may split or combine parcels. These counts exclude transport
headers, collective internals and votes.

## Host and checks

The December 26, 2026 run used a Release CPU build at `84223e1`
with GCC 13.3, native instructions and APEX disabled. It produced the
same benchmark executable as `7df9dba`, SHA-256
`fcf600e564322f2b0d0e90a694e4697e4db76433b2552af0f802c1b360582206`.
Open MPI 4.1.6 launched the localities and served HPX's internal parcelport.
All inter-locality calls are HPX. CPUs 13 and 21 were used for two
workers total, with 22 and 23 added for four. All four are on socket 1.
The SMT siblings stayed idle. The host was 100% idle at preflight.
The five-second monitor found no competing jobs and at most 0.188
busy cores outside the reserved physical CPUs.

The benchmark matched all 200 unprofiled pairs and 30 profiled pairs.
Before timing, it injects an interior exception on one rank, checks
self and empty buffers in subsequent generations, and rejects a final
tick after a previous fine tick in the subcycled case. It requires a
successful retry identical to the control. A two-patch slab exercises
an idle owner on three or more localities. A development version that
waited in an exception handler intermittently terminated. After moving
the wait outside the handler, 20 consecutive two-locality, two-worker
stress runs passed.

The production policy in `f108226` selects overlap when the local pool
has one worker. The diagnostic timer also excludes a rejected interior's
work. These changes leave both successful forced schedules available.

The integrated CPU build on `429a862` (local merge `7c6cbed`) matched
all 484 audited inputs on MrCharlie. The [application checks](check_hpx_patches.py)
matched 15 serial and distributed profiles byte for byte, including
M1 through M4 streaming fronts, waves and Gaussian diffusion.
`AmrDistributed.HpxOnly` and `AmrDistributed.RadiationOverlap`
passed in Release. AddressSanitizer and UndefinedBehaviorSanitizer
Debug runs passed the one- and two-locality driver checks. Leak
detection was disabled. ASan warned that it ignored a request for
`__asan_handle_no_return` on the HPX alternate stack.

## Reproduction

The [comparison target](amr_radiation_overlap.cpp) runs the same executable
with both schedules. A local single-process example uses two HPX workers.

```sh
cmake --build build --target amr_radiation_overlap
./build/amr_radiation_overlap --hpx:threads=2 --width=32 --block=8 \
    --cycles=6 --repeats=8
```

For two localities on the timing host, use the physical cores reserved
for the run. The launcher below only starts HPX processes.

```sh
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
unset ASTROTIGER_AMR_PROFILE
cat >physics_rank <<'RANK'
#!/bin/bash
set -eu
case "$OMPI_COMM_WORLD_LOCAL_RANK" in
    0) mask=13,21 ;;
    1) mask=22,23 ;;
    *) exit 2 ;;
esac
exec taskset -c "$mask" "$@"
RANK
chmod u+x physics_rank
taskset -c 13,21,22,23 mpiexec -n 2 --bind-to none "$PWD/physics_rank" \
    ./build/amr_radiation_overlap --hpx:localities=2 --hpx:threads=2 \
    --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:use-process-mask \
    --width=32 --block=8 --cycles=6 --repeats=8
```

For a two-node follow-up, assign one HPX locality to each node and two
physical cores per locality. On a Slurm allocation configured for HPX's
MPI parcelport, one example is

```sh
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
srun -N2 -n2 --ntasks-per-node=1 -c2 --cpu-bind=cores \
    ./build/amr_radiation_overlap --hpx:localities=2 --hpx:threads=2 \
    --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:use-process-mask \
    --width=32 --block=8 --cycles=6 --repeats=8
```

Add `--synchronized` for common timesteps. Set
`ASTROTIGER_AMR_PROFILE=1` for a separate diagnostic run. Unset it
for wall timing. Only the profiled rows populate the exchange and
reduction clock and call fields. Use `--repeats=2` for the profiled pairs.

### Fresh processes

Use the [startup driver](bench_radiation_startup.py) to launch one schedule
at a time in a fresh process. With the two-locality wrapper above, run

```sh
taskset -c 13,21,22,23 python3 benchmark/bench_radiation_startup.py \
    ./build/amr_radiation_overlap --localities 2 --threads 2 \
    --launcher "mpiexec -n 2 --bind-to none $PWD/physics_rank" \
    --width 48 --block 8 --cycles 4 --repeats 6
```

The script alternates which schedule starts first. It checks traffic,
work and the unweighted sum of energy values on each locality against
the first run. For a bytewise check use the paired driver above. The
CSV records seconds and one row per locality for each process launch.

* `process` measures launcher start through exit, including shutdown.
* `startup` measures console entry into `main` through entry into the
  HPX user function. The same console time appears in every rank's row.
* `setup` covers the layout, partition and initial states on each locality.
* `first` is the first advance, including creation of HPX communicators
  on demand. No test vote or halo exchange precedes it.
* `warm` covers the next `--cycles` advances on the same mesh.
  Work counts and traffic include the first advance. `updates` is global
  and repeated per locality. Sum only `bytes` and `buffers` over senders.

The phases can overlap across localities. The job uses a fresh runtime
without attempting to clear the host filesystem cache.
