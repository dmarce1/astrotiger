# Balancing 3D AMR subcycles on MrCharlie

**The new partition cut two-locality problem time by 16.7–17.4% on the
48³ runs.** The ranks were doing unequal amounts of work between
reductions. Scaling the Morton coordinates and partitioning each level
balanced the steps and reduced halo traffic. On the centered 24³ and
48³ runs, scaling alone gives the same two halves. The measurements
therefore reflect the combined change.

One HPX locality remained fastest on these four cores, taking
3.88–4.37 seconds for the three 48³ problems. Use one locality for these
single-host workloads when the process layout is optional. These measurements do not establish how
the code scales between nodes.

## Median problem time

Seconds from [81 recorded trials](amr_3d_sync/timings.csv). **One locality**
uses four workers. **Original** and **Level** use two localities with
two workers each and the same HPX collectives. The last column is
the extra time for Level relative to one HPX locality. Every case uses
2:1 subcycling except the synchronized control.

| Problem | Block | Cell updates | One locality | Original | Level | Original / level | Level vs one locality |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| RK 24³ | 4³ | 86,016 | 0.945 | 1.306 | 1.057 | 1.235× | +11.9% |
| ADER 24³ | 4³ | 86,016 | 1.241 | 1.699 | 1.369 | 1.241× | +10.3% |
| ADER 32³ | 4³ | 121,344 | 1.889 | 2.068 | 2.041 | 1.013× | +8.1% |
| RK 36³ | 6³ | 217,728 | 2.349 | 2.735 | 2.571 | 1.064× | +9.4% |
| RK 36³ sync | 6³ | 176,256 | 1.931 | 2.321 | 2.206 | 1.052× | +14.2% |
| RK 40³ | 4³ | 215,040 | 2.670 | 3.270 | 2.893 | 1.131× | +8.3% |
| RK 48³ | 8³ | 516,096 | 4.005 | 5.421 | 4.502 | 1.204× | +12.4% |
| ADER 48³ | 8³ | 516,096 | 3.875 | 5.227 | 4.317 | 1.211× | +11.4% |
| Gravity RK 48³ | 8³ | 516,096 | 4.368 | 5.855 | 4.876 | 1.201× | +11.6% |

The 48³ cases have 139,264 leaf cells, eight times the 24³ count. They
advance six times as many cells over a shorter integration interval.
The 40³ case raises the patch count from 272 to 1,056. The 32³ cube
already gives the same two equal halves with either policy. Synchronized
36³ retains the original owner map by design. Their 1.3% and 5.2%
differences are evidence of timing variation even without repartitioning.

### Trial ranges

Minimum to maximum seconds over the three repeats for each mode. These
describe run-to-run variation. Three trials cannot establish small gains.

| Problem | One locality | Original | Level |
| --- | ---: | ---: | ---: |
| RK 24³ | 0.910–0.952 | 1.261–1.313 | 1.013–1.076 |
| ADER 24³ | 1.240–1.274 | 1.684–1.713 | 1.344–1.389 |
| ADER 32³ | 1.845–1.901 | 2.037–2.094 | 2.032–2.077 |
| RK 36³ | 2.257–2.425 | 2.723–2.770 | 2.562–2.724 |
| RK 36³ sync | 1.807–1.939 | 2.218–2.331 | 2.204–2.315 |
| RK 40³ | 2.553–2.695 | 3.134–3.336 | 2.889–3.018 |
| RK 48³ | 3.831–4.008 | 5.417–5.538 | 4.499–4.570 |
| ADER 48³ | 3.856–3.929 | 5.199–5.278 | 4.292–4.403 |
| Gravity RK 48³ | 4.298–4.447 | 5.774–5.914 | 4.871–5.342 |

The global timing lock excluded other AstroTiger tasks. The initial
one-second idle sample was 100%. A five-second interval during the
gravity measurements showed activity equivalent to 1.87 CPUs outside
the reserved physical cores. The slowest Level trial took 5.342 s.
All trials were kept. The original and Level ranges overlap on
both controls and narrowly on RK 36³, and are disjoint for the other
six cases.

## Where the imbalance came from

The [HPX implementation](../src/amr_collectives.cpp) uses HPX actions to
dispatch batches, `all_to_all` to exchange buffers and `all_reduce` to take
componentwise maxima. All configurations use the same implementation,
including the control. A stage ends with a collective failure check before
any participant proceeds or retries. The original partition balanced
patch updates **over a whole cycle**. The failure checks expose imbalance
**within each step**.

Here are the patch counts for the 24³ base grid with 4³ blocks and the
48³ grid with 8³ blocks. Both have 208 coarse leaves and 64 fine leaves.
Each entry is a pair of counts for ranks 0 and 1.

| Ownership | Coarse | Fine | Coarse + fine step | Fine-only step | Updates per cycle |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original Morton | 56 / 152 | 56 / 8 | 112 / 160 | 56 / 8 | 168 / 168 |
| Level | 104 / 104 | 32 / 32 | 136 / 136 | 32 / 32 | 168 / 168 |

The rank starting more patches switched between steps. The other rank
often reached the [next failure agreement](../src/amr_hydro.cpp) early.
A simple model counts the larger number of patch starts at each step.
That sum drops from $160+56=216$ to $136+32=168$ per cycle. Endpoint
work follows the patches that finish on each step. Face solves,
coarse/fine coupling, limiting, scheduling and communication also
affect the time. The counts alone cannot predict runtime.

## How the waits were measured

Following [Mao et al. on MPI wait states](https://apps.fz-juelich.de/jsc-pubsystem/aigaion/attachments/eurompi2014_wait_state_profiling.pdf-b6d7e7e6405ed500338cc29c69392772.pdf),
the driver records when each rank enters and returns from every componentwise
maximum. All processes on MrCharlie share the Linux monotonic clock. For each
call the [trace reader](reduce_amr_sync.py) subtracts the first arrival from
the last and the last arrival from the last return. The two intervals have
different interpretations.

- The **arrival spread** measures how long the first rank reached the
  reduction ahead of the last. It includes imbalance in earlier tasks and
  delays in scheduling them.
- The **time after the last arrival** includes HPX collective processing, scheduling
  and the time for the final participant to return. It is an upper bound on
  how much could be saved inside that part of the reduction.

These intervals partition the wall span of each call. Adding both workers'
elapsed reduction times would count overlapping work twice. The tables
exclude call 1, which includes the first use of the HPX collective
communicators. The raw trace retains it. No clock corrections
were applied. Use these differences only within a common clock domain.

## Partition choices

The control, `--amr.partition=morton`, sorts the patch centers by their
finest-grid Morton key. The weight of a patch with $V$ cells on level
$\ell$ is $V2^\ell$ under subcycling. The cut for each rank is the
nearer of the two patch boundaries around its target weight, leaving
at least one patch per remaining active rank.

The `domain` option scales coordinates before that cut. For a cubic domain of
finest-grid width $W$, let $x$ be the center in half cells. The new
integer coordinate is $\lfloor 2^{15}x/W\rfloor$. This gives 16-bit
coordinates before [Morton interleaving](https://dcgi.fel.cvut.cz/home/bittner/emc/emc2017.pdf#page=2).
A power-of-two width simply shifts the bits. At other widths the top bit
now corresponds to the actual domain midpoint.

For subcycled 3D grids the default, `level`, uses these coordinates and partitions each level
separately, following the [AMReX level-by-level approach](https://amrex-codes.github.io/amrex/docs_html/LoadBalancing.html).
A four-bit level prefix above the 48 spatial bits groups the patches in
one sort. All ranks compute the same ordering from the topology. There is
no second owner map or additional message per interval. The policy is an unsigned-char
enum in the initial options broadcast. Within each level, heavier
rectangles carry proportionately more weight. If any occupied level has
fewer patches than localities, the entire layout falls back to the
`domain` cut. This avoids leaving the same ranks idle at every level.

These changes apply to the 3D paths that weight work for subcycling.
Synchronized runs, 1D and 2D use the original ordering. The CT ADER
interior path already evaluates every patch on its finest clock and
continues using unweighted ownership. No CFL, failure, retry or
coarse/fine synchronization checks were dropped.

## Reduction traces

![Which rank arrived early at each maximum](amr_3d_sync/arrivals.svg)

The bars show the signed difference between rank 1 and rank 0 entry times.
In the original 48³ ADER trace rank 0 waited a total of 930 ms for rank 1,
and rank 1 waited 843 ms for rank 0. With level cuts those totals fell
to 37 and 23 ms. This accounts for the alternating signs. The large
differences occur even though the scalar reduction payload is just four
doubles.

The table sums milliseconds over the indicated calls in **one diagnostic
run per mode** with the same four cores. The [paired readings](amr_3d_sync/arrivals.csv)
include 698 maximum operations across eight cases, and the
[summary](amr_3d_sync/summary.csv) also records the owner counts.
The time budget for these profiles excluded the 40³ run. A trace includes
instrumentation overhead. For end-to-end changes use the separate
unprofiled timing table above.

| Problem | Calls | Arrival spread, original | Arrival spread, level | After last, original | After last, level |
| --- | ---: | ---: | ---: | ---: | ---: |
| RK 24³ | 68 | 400.0 | 16.7 | 5.6 | 7.2 |
| ADER 24³ | 36 | 654.2 | 20.8 | 2.8 | 2.9 |
| ADER 32³ | 27 | 10.0 | 12.5 | 2.5 | 2.6 |
| RK 36³ | 51 | 108.9 | 27.5 | 4.5 | 6.0 |
| RK 36³ sync | 30 | 10.9 | 25.6 | 2.2 | 2.1 |
| RK 48³ | 51 | 1558.1 | 116.4 | 5.8 | 5.9 |
| ADER 48³ | 27 | 1773.3 | 60.4 | 3.1 | 3.0 |
| Gravity RK 48³ | 51 | 1539.4 | 88.0 | 5.7 | 5.5 |

An early rank can spend a second waiting even when the wall-time
penalty is roughly half that large. Shifting half the excess work from
the late rank to its peer shortens the critical path while making the
other rank busier. The arrival spreads are **not** a prediction of time
saved by deleting reductions.

### Other costs on 48³

The [worker and dispatch measurements](amr_3d_sync/workers.txt) still show
work outside the balanced stages. With level cuts the console spent
85–86 ms packing and unpacking each 48³ run. Initializing worker data
took 160–339 ms per rank. Explicit buffer exchanges took up to 119 ms
per rank on RK and 28 ms on ADER. On the gravity run the remote worker
spent 345 ms in exchanges, including waiting for the shared Poisson solve.
These intervals overlap. They identify costs that remain after balancing
the phases, without attributing the entire difference from one locality to
communication.

## Communication volume

These are summed outgoing **logical** halo bytes and nonempty peer
buffers. Both policies use the same number of buffers for each two-rank
case. Transport headers, HPX parcels, reductions, initial distribution, final
gathering and gravity transfers are outside these counts.

| Problem | Original MiB | Level MiB | Fewer halo bytes | Buffers per run |
| --- | ---: | ---: | ---: | ---: |
| RK 24³ | 80.32 | 50.44 | 37.2% | 120 |
| ADER 24³ | 25.70 | 16.83 | 34.5% | 40 |
| ADER 32³ | 18.88 | 18.88 | 0.0% | 30 |
| RK 36³ | 168.49 | 80.23 | 52.4% | 90 |
| RK 36³ sync | 129.45 | 129.45 | 0.0% | 48 |
| RK 40³ | 148.97 | 77.49 | 48.0% | 90 |
| RK 48³ | 247.04 | 138.02 | 44.1% | 90 |
| ADER 48³ | 78.89 | 47.34 | 40.0% | 30 |
| Gravity RK 48³ | 247.04 | 138.02 | 44.1% | 90 |

For example, initial distribution plus final gathering on each 48³ case
also went from 78,647,118 to 66,850,638 bytes in two buffers. The gravity
case sent another 9,058,768 bytes for gravity, down from 10,632,784,
in 22 buffers under either policy.

### Three localities

The [three-core comparison](amr_3d_sync/three_sites.csv) used CPUs
19, 20 and 21 and one worker per rank, or three on one locality.
The same RK 24³ problem ran once for warmup and three times for timing
in each mode. The columns count fine patches by rank and total logical
halo bytes and buffers per run.

| Policy | Fine patches | Halo bytes | Buffers | Median seconds | Range |
| --- | --- | ---: | ---: | ---: | ---: |
| One locality | 64 | 0 | 0 | 1.171 | 1.126–1.189 |
| Original Morton | 28 / 36 / 0 | 137,511,680 | 296 | 2.223 | 2.217–2.229 |
| Domain | 23 / 22 / 19 | 127,275,520 | 352 | 1.971 | 1.958–1.976 |
| Level | 21 / 22 / 21 | 131,652,608 | 352 | 1.971 | 1.961–1.975 |

Both normalized policies used 56 extra buffers and fewer bytes than the
old cut and kept all ranks active on the fine step. Both remained about 68% slower than one locality. Domain used the fewest
bytes. Its timing range overlaps Level's. For these centered two-rank 24³
and 48³ layouts a single normalized cut already bisects each populated
level. Per-level cuts also balance unevenly placed refined regions, where
one spatial cut can put all the fine patches on one rank. Use the policy
switch to measure this tradeoff for other geometries or transports.

## Measurement setup

The timed executable came from `hpx_patches` at `bf3100f` (local merge
`092bae2`, identical tree). All 434 checked source, build and script
inputs matched the Git blobs. The executable SHA-256 was
`f75f1f9b26dc2e75c39f16c79c065f829e692d65259d349a42b4436e9c6abdba`. The CPU-only Release
build used GCC 13.3, native optimization, Helmholtz enabled and MMS
disabled. The HPX parcelport used Open MPI 4.1.6 internally. The
application communicates only via HPX. The source check
[`AmrDistributed.HpxOnly`](../tests/check_hpx_only.cmake) passed,
and the rebuilt AMR collective object had no native MPI references.

On December 26, 2026, MrCharlie ran all modes on the same physical
cores of one Intel Xeon Gold 5118. The single locality used CPUs 19–22.
Two localities used 19–20 and 21–22, on the same socket. The SMT siblings
were reserved and idle. APEX was off and OpenMP and OpenBLAS used one
thread each. Each mode got one discarded warmup and three recorded
trials per problem. The starting mode rotated across repeats.

The primary clock surrounds [`problems::run`](../src/main.cpp) and includes
initialization, mesh adaptation, distribution, time integration,
gathering and final diagnostics. Output was disabled. Process time also
covers the launcher, startup, option distribution and shutdown. The
harness rejected differences in printed diagnostics or work. Separate
runs produced the profiles and checkpoint comparisons.

## Correctness checks

The same application as in the timing table passed all 178 selected
CTest cases on MrCharlie, including the new off-center ownership and
sparse-level fallback tests, the options round trip and the HPX-only
source guard. The [output comparisons](amr_3d_sync/checks.csv) compare
serial patch loops with HPX on the same host. Each line represents one
checkpoint or radiation profile. Regrids can produce multiple files.

| Configuration | Cases passed |
| --- | ---: |
| Two localities, one worker each | 65/65 |
| Restart on two localities from a serial checkpoint | 13/13 |
| Three localities, one worker each, gather every cycle | 17/17 |
| Two localities, two workers each, gather every cycle | 17/17 |
| Nine volume problems, two localities, one worker each | 9/9 |

The [comparator](compare_patch_fields.cpp) checks numerical HDF5
attributes and datasets bit for bit. Each volume case compared seven
datasets. Radiation compares exported leaf profiles byte for byte.
The checks also require matching work and diagnostics. Only the
correctness runs used CPUs 19 and 20 with their SMT siblings when needed.

An initial 64/65 run found that the particle migration fixture put both
ends of its periodic path on one owner with the new subcycle partition.
The [fixture repair](compare_patch_fields.cpp) in `3999959` starts the
two particles in the middle x and y blocks of the three-block root
mesh. The opposite z faces now lie on different owners with both cuts.
Their equal masses and opposite velocities are unchanged. The solver
executable stayed fixed. The rerun required at least two migrations,
matching particle rows and identical gas and gravity results. Both
stepping modes also passed with a gather after each cycle.

## Reproduction

Use a Release build with the HPX MPI parcelport and reserve the same physical cores for
each mode. In this Open MPI example the wrapper keeps the per-rank traces
separate in the harness's temporary working directory.

```sh
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cat > pin_rank <<'SH'
#!/bin/sh
set -eu
case "$OMPI_COMM_WORLD_LOCAL_RANK" in
    0) mask=19,20 ;;
    1) mask=21,22 ;;
    *) exit 2 ;;
esac
if [ "${ASTROTIGER_AMR_PROFILE:-}" = sync ]; then
    exec 2>amr_rank_"$OMPI_COMM_WORLD_LOCAL_RANK".log
fi
exec taskset -c "$mask" "$@"
SH
chmod +x pin_rank
launcher="mpiexec -n 2 --bind-to none $PWD/pin_rank"
taskset -c 19-22 python3 benchmark/bench_distributed.py ./build/astrotiger \
  --launcher "$launcher" --threads 4 --volume --compare-morton \
  --warmups 1 --repeats 3 > timings.csv
taskset -c 19-22 python3 benchmark/bench_distributed.py ./build/astrotiger \
  --launcher "$launcher" --threads 4 --volume --compare-morton \
  --sync-trace --check-only > checks.txt 2> trace.txt
python3 benchmark/reduce_amr_sync.py < trace.txt > arrivals.csv
```

The trace command also covers the 40³ case omitted from the archived trace.
Use `--compare-domain` to also run the single normalized cut. For a
different number of ranks change the wrapper, launcher and
`--localities` in the harness and trace reader. The
[case definitions](bench_distributed.py) specify grid width, block size
and final time. Stop times shrink with increasing resolution because
the initial Sedov deposit occupies eight base cells and the initial
signal speed grows approximately as $N^{3/2}$. Only compare methods
within the same workload.
