# What limits distributed multigrid beyond 32 workers?

**Reduce the work on the finest faces first.** With the existing
tree reductions and spaced owners, moving from 32 to 64 workers on
256³ lowered local computation but nearly doubled the halo payload.
Most of the extra interlevel time came from fine owners waiting for
the correction while the coarse solve ran. Moving more data to fewer
coarse owners did not reliably help.

On four Queen Bee 4 nodes, the best practical 256³ candidates were
different for the two smooth sources. Only the benchmark uses these
controls. The production smoother stays unchanged.

- **Periodic wave.** Use one pre-sweep and one post-sweep on the
  finest level, two elsewhere, and pair the red and black exchange
  on every distributed level. At 64 workers this cut 408.42 to
  **244.79 ms** (1.67×). At 128 it cut 279.43 to **184.31 ms** (1.52×).
- **Isolated sphere.** Use one sweep each way throughout the V-cycle,
  keeping the bottom solve unchanged, and pair the colors. At 64
  workers this cut 432.00 to **343.80 ms** (1.26×). At 128 it cut
  296.94 to **255.26 ms** (1.16×).
- **For exact field parity**, keep the original sweep counts and pair
  colors. This halved halo sends and reproduced the baseline field
  hashes, residuals and cycle counts. At 64 workers on 256³ the
  follow-up saved 10.5% periodic and 6.5% isolated. The savings fell
  to 5.9% and 2.3% at 128 workers. Redundant work is most expensive
  on the thinnest slabs.

## Wall time and scaling

Warm solve-only medians in ms from the follow-up. Reference is the
solver compiled without probe instrumentation. Base uses the same
algorithm in the probe with timers off. Compare variants against Base
to reduce code-layout bias. Pair keeps the sweep counts. Fine + pair
and One + pair use the periodic and isolated candidates above.

| Boundary | Grid | Workers | Reference | Base | Pair | Fine + pair | One + pair |
|---|---:|---:|---:|---:|---:|---:|---:|
| Periodic | 128³ | 32 | 48.22 | 47.69 | 42.63 | 37.26 | 40.37 |
| Periodic | 128³ | 64 | 53.61 | 53.87 | 51.58 | 43.26 | 47.20 |
| Isolated | 128³ | 32 | 50.82 | 50.69 | 47.32 | 53.52 | 48.65 |
| Isolated | 128³ | 64 | 57.87 | 48.98 | 48.32 | 55.99 | 50.48 |
| Periodic | 256³ | 32 | 382.56 | 384.27 | 342.02 | 229.48 | 301.01 |
| Periodic | 256³ | 64 | 410.49 | 408.42 | 365.62 | 244.79 | 321.76 |
| Periodic | 256³ | 128 | 290.98 | 279.43 | 262.92 | 184.31 | 233.34 |
| Isolated | 256³ | 32 | 425.78 | 425.82 | 396.27 | 379.05 | 355.78 |
| Isolated | 256³ | 64 | 430.98 | 432.00 | 403.80 | 362.90 | 343.80 |
| Isolated | 256³ | 128 | 294.03 | 296.94 | 290.15 | 283.27 | 255.26 |

On 256³ the 32 → 128 speedup of the periodic candidate was 1.25×
versus 1.38× for Base. The isolated candidate achieved 1.39×
versus 1.43×. **The candidates improve time to solution but do not
improve this fourfold scaling ratio.** At 64 workers periodic was
still slower than at 32, and isolated was only 3.4% faster. Going
to 128 did help both. For 128³ the reference was slower at 64 than
at 32 for both sources. The isolated 128³ reference and Base differ
by up to 18% even with identical fields. Small timing changes on this
mesh should be treated cautiously.

### What the combined changes save

Full-solve counts for 256³ at 64 workers in the follow-up. MB is
decimal. All transfers include same-host locality links.

| Boundary and mode | Cycles | Halo rounds | Halo sends | Halo MB | Interlevel sends | Interlevel MB |
|---|---:|---:|---:|---:|---:|---:|
| Periodic base | 12 | 384 | 33,792 | 4139.78 | 1,512 | 58.10 |
| Periodic finePair | 12 | 168 | 13,824 | 2677.54 | 1,512 | 58.10 |
| Isolated base | 13 | 416 | 35,776 | 4412.34 | 1,638 | 62.94 |
| Isolated onePair | 18 | 144 | 12,384 | 3257.89 | 2,268 | 87.15 |

With the reduced sweep counts alone, times were 253.53 ms periodic
and 358.09 ms isolated. Pairing saved another 8.74 and 14.29 ms at
the cost of extra cache and payload. The periodic wave retained 12
cycles. The sphere needed five extra cycles, so its interlevel sends
actually increased. Pairing alone with the original sweep counts
grew halo traffic to 4288.15 MB periodic and 4568.56 MB isolated.

All 268 probe cases passed the 1e-11 residual test. The worst reported
relative residual was 9.80e-12. Relative force L2 errors on 256³
remained 5.020e-5 periodic and 1.033e-4 isolated to four significant
digits. Across all cases the absolute change in reported relative
force error against Base was below 6e-12. This comparison of norms gives no
pointwise bound. Only the controls that keep the original smoothing
counts are required to preserve the field fingerprint. The wave and
centered sphere do not establish a safe universal smoothing policy.

## Where the extra time goes

![Breakdown of two 256-cubed solves on four nodes](profile.svg)

**Four-node, 256³ profile.** Numbers are mean ms per worker, from
the median trace of the first job. Halo is pack, post, unpack and
exposed wait. Transfer includes posting, copying and active-owner
completion waits. The next column separates fine owners waiting
for the coarse hierarchy to return. The final column includes
arithmetic, overlapped interior work and global reductions.

| Boundary | Workers | Halo | Transfer | Waiting for correction | Remaining | Total |
|---|---:|---:|---:|---:|---:|---:|
| Periodic | 32 | 137.46 | 1.08 | 8.11 | 235.74 | 382.39 |
| Periodic | 64 | 179.86 | 2.03 | 21.53 | 205.30 | 408.73 |
| Periodic | 128 | 128.47 | 5.90 | 38.55 | 107.00 | 279.92 |
| Isolated | 32 | 121.35 | 1.03 | 7.88 | 292.97 | 423.22 |
| Isolated | 64 | 157.67 | 2.45 | 21.77 | 252.23 | 434.12 |
| Isolated | 128 | 116.28 | 5.39 | 42.03 | 134.00 | 297.70 |

- At 32 → 64 workers the finest slabs shrink from eight planes to
  four. The ordinary face overlap has six interior planes at 32,
  two at 64 and none at 128. At 64 workers the finest level alone
  accounts for 143.0 of 179.9 ms of periodic halo time and 121.5 of
  157.7 ms isolated. Both posting and waiting matter.
- The total halo payload across **all** locality links rises from
  2.13 to 4.14 GB periodic and 2.23 to 4.41 GB isolated. Yet the
  four-node cross-host portion stays at 267.39 and 217.25 MB,
  respectively, even at 128 workers. With blocked rank placement
  the number of host boundaries stays fixed. At 64 workers, going
  from four hosts to one left reference times at 421.36 vs 410.79 ms
  periodic and 438.03 vs 429.41 ms isolated. Inter-host bandwidth
  alone does not explain the slowdown. These comparisons also change
  cache, memory bandwidth and NUMA placement.
- With 32 workers the 128³ → 64³ transition is local. With 64 workers
  it retires half the owners. They spend 17.04 ms periodic and
  16.87 ms isolated in the return wait at this level, averaged over
  all workers. They can enter that wait while peers are still solving.
  A faster transport cannot eliminate the computation in that interval.
  At 128 workers there is another transfer at 256³ → 128³.
- At 128³ on 64 workers the same problem appears one level sooner.
  Waiting for corrections takes 16.36 of 53.95 ms periodic and
  13.96 of 49.54 ms isolated, averaged over the trace. Avoiding a
  redistribution by moving more work onto fewer owners has a cost.

### A limit on reducing interlevel messages

For these dyadic, nested partitions with spaced owners, a transition
from A owners to B retires A−B slabs. Each departing slab sends one
restricted slice and receives one correction. Summed over levels
down to one owner, this is **2(P−1) interlevel sends per cycle** for P
finest owners. Merging two transitions can remove a synchronization
stage but leaves this count unchanged. At 64 workers that means 1,512
interlevel messages periodic and 1,638 isolated for the 12- and
13-cycle baseline. Each return includes two extra coarse planes for
interpolation. When one restricted plane moves, three come back.

For example, requiring four planes per coarse owner instead of two
on 256³ at 64 workers reduced periodic halo sends from 33,792 to
23,040, yet raised interlevel payload from 58.10 to 345.49 MB and
waiting for correction from 21.53 to 47.60 ms. The corresponding
isolated figures changed from 35,776 to 24,128 halo sends, 62.94 to
374.28 MB of interlevel data and 21.77 to 51.16 ms waiting. Both got
slower. Increasing the one-owner cutoff to 32 also produced no
consistent gain. Keep cutoff 16 for this workload.

### Where to go next

1. Make pairing an optional adaptive CPU path. First test arbitrary
   partitions, asymmetric sources, high dynamic range and repeated
   solves with changing density. Keep the full residual check. Choose
   reduced sweep counts only where the convergence rate supports them.
2. Keep the existing nested placement. At 256³ and 64 workers,
   `skip64` removes the 64³ → 32³ redistribution by dropping directly
   from 64 to 16 owners at 128³ → 64³. This raised periodic
   interlevel payload from 58.10 to 76.97 MB and isolated from 62.94
   to 83.39 MB. Times changed by just −1.8% and +0.3%. The more
   aggressive `skip128` raised interlevel payload to 309.76 and 335.57 MB.
3. To reduce the **number** of interlevel transfers per cycle, test
   fewer HPX localities with multiple pinned workers collaborating
   within each slab. At 64 cores, 32 two-worker localities would
   reduce the formula from 126 to 62 sends per cycle and double
   the fine slab depth. Maintaining 64 cores of useful parallelism
   requires threading the stencil, residual and prolongation within
   slabs. This projection is unmeasured. Compare it against the
   single-worker data here with the same total cores and host layout.
   A complementary target is the two correction ghost planes sent
   with every returned slice. Any compressed or reconstructed return
   must account for the full trilinear interpolation stencil.

## What is counted

One worker per HPX locality. Each measurement starts with a newly filled
source, a zero potential and a warm solver. We time the solve through the
slowest locality. Setup, density generation, field diagnostics, gathering
counters and evaluating accelerations are outside the timer. Both
boundaries use the optimized CPU tree and spaced coarse owners, including
an explicit periodic tree selection. The default adaptive coarse cutoff
is 16. No production file or default changes in this study.

[The driver](driver.cpp) measures a reference build without timers and a
separate [instrumented copy](instrument.py). Both omit the unused FFT
adapter. The latter adds exclusive timers around the same HPX sends and
receives and supports the experiments below. One untimed warm-up precedes
three untraced solves, interleaved with three traced solves in the probe.
Timing comparisons between variants use the median of the three untraced
maxima in the **same probe and job**. Profiles use the trace whose
maximum is the median, averaged over all participating workers. An
inactive worker contributes zero to the halo time on that level.
Phase times can include scheduling or imbalance. They cannot be read
as physical network latency or summed as a critical path.

[Samples](samples.csv) retain each slowest-rank time, the reference
median, cycles, relative L2 errors, residual, fingerprint and summed
traffic. [Levels](levels.csv) gives the distributed widths of each
trace. A transfer is labeled by its **fine** width. Times are ms,
payloads are bytes. A send is a nonlocal HPX channel packet. The
`cross` counters use different hostnames for its endpoints. They
exclude headers, control collectives, startup and protocol overhead.
`faces` covers packing, posting and unpacking. `wait_faces` is exposed
wait after interior updates, and `replay` times redundant ghost work.
`down` and `up` are the corresponding nonwait costs of restriction
and correction transfers. `wait_down` and `wait_up` count completion
waits on the way down and for active coarse owners on the way up.
`parked` counts the remaining return waits. `local` times overlapped
interior work and is already included in `remainder`, which covers
everything outside the above communication and replay scopes.

### Controls

- `base` uses two red-black sweeps before and after coarse correction.
  `pair` performs one exchange per red-black sweep on distributed
  levels. `small` pairs only widths up to 64. `cut32` collapses to
  one owner at 32 instead of 16. `small32` combines those last two.
  `four` requires at least four planes per coarse owner.
- `skip64` limits the 64³ grid to 16 owners, the same as 32³.
  `skip128` limits the 128³ coarse grid to 32 owners. The finest grid
  is always unchanged. A cap can move a transition earlier or leave
  it unchanged when there are already few workers. `skipPair`
  combines `skip64` and `pair`.
- `pre` and `post` remove one sweep on the named side. `one`
  uses one pre-sweep and one post-sweep, `fine` makes that change
  only on the finest grid, and `thin` only where distributed slabs
  have two planes. The 2³ bottom solve stays unchanged. `onePair`
  and `finePair` add pairing. `skipOne` and `skipFine` also apply
  the 64³ cap. Changing sweep counts changes the iteration. All
  controls keep the full residual check and 1e-11 tolerance.

### Why pairing can be exact

[The experimental smoother](paired.ipp) updates the first and second
planes of each slab in red. It sends the red halves of both planes in
one packet and computes the interior during the exchange. Each receiver
can now update the neighbor's adjacent black ghost with the original
stencil, using those two red planes, its own red boundary, and a cached
half-plane of black source values. It refreshes the cache once per
right-hand side, on the first sweep of the solve on the finest grid
and once per cycle on the coarser grids. Isolated fine levels include
the four transverse boundary rows in the refresh. Coarse isolated
ghosts use the existing reflection coefficient.

This halves color rounds while preserving the ordinary red-black
order. The two red halves together have the same size as the old
red and black halves. The cache refresh **adds** traffic. The extra
black work per sweep is one half-plane per neighbor. On an interior
slab of depth k it adds 1/k to the update count. At 256³ with both
neighbors on every distributed level, persistent extra cache storage
is 680 KiB per periodic worker at most and 696 KiB for isolated, before
allocator overhead. In-flight packets are larger too. The control is
for adaptive CPU V-cycles on the tested dyadic partitions. It does
not validate fixed adjoint cycles, GPUs or arbitrary owner counts.

### Prior work

[Basu et al.](https://people.csail.mit.edu/skamil/wosc/papers/wosc13-basu.pdf)
describe trading redundant ghost-zone work for fewer communication
rounds in geometric multigrid. [Shan et al.](https://amirkamil.com/papers/pgas15.pdf)
analyze message granularity and synchronization in HPGMG.
[Reisner, Olson and Moulton](https://arxiv.org/abs/1803.02481) choose
incremental coarse-grid redistribution with a performance model.
Here we test specific nested owner counts directly. The variable
V-cycle discussed by [Vassilevski, chapter 5](https://ndl.ethernet.edu.et/bitstream/123456789/24474/1/Panayot%20S.%20Vassilevski.pdf#page=157)
motivates varying smoothing effort across levels. The [previous
Queen Bee study](../qb_multigrid/trees.md) established the optimized
tree and coarse-placement baseline.

## Reproduction

Queen Bee 4, four 64-core nodes with two Intel Xeon Platinum 8358
sockets per node and SMT off. One rank per physical core used,
equal consecutive rank blocks per host. GCC 13.2, HPX 2 with its MPI
parcelport, Open MPI 5.0.11 launcher. Solver flags were
`-O3 -march=native -fno-fast-math -ffp-contract=off`. Application
communication uses HPX exclusively. The solver sources were unchanged
from OctoII `708db487`.

Jobs 1300109 and 1300130 built the first and second copies and ran
checks at 1, 4 and 16 localities. For the exact first study check out
the benchmark at `cb32c7b5`. For the combined study use this directory.
The second build includes all first-study modes. Both use the same
noninstrumented solver path. The driver refuses inconsistent locality
counts. Use one CPU allocation with all 64 slots per host available.
In an out-of-tree working directory set `bench` to the absolute path
of this source directory and `build` to the build directory. Match
the compiler and launcher to the installed HPX.

```sh
cmake -S "$bench" -B "$build" -DHPX_DIR="$HPX_DIR" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -march=native"
cmake --build "$build" --parallel 6
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MG_REPS=3
measure() {
    export MG_NODES="$1" MG_SITES="$2" MG_WIDTH="$3" MG_BASE="$4" MG_REVERSE="$5"
    for tool in plain probe
    do
        prefix="$out/${MG_NODES}_${MG_SITES}_${MG_WIDTH}_$tool"
        mpiexec -n "$MG_SITES" --map-by "ppr:$((MG_SITES/MG_NODES)):node" \
            --rank-by slot --bind-to core "$build/$tool" \
            --hpx:threads=1 --hpx:use-process-mask --hpx:localities="$MG_SITES" \
            --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:ini=hpx.parcel.bootstrap=mpi \
            > "$prefix.csv" 2> "$prefix.err" || return 1
        grep -q '^MG_VERIFIED' "$prefix.csv" || return 1
    done
}
set -e
mkdir -p screen follow
out=screen
export MG_FOLLOW=0
measure 4 32 128 0 0
measure 4 64 128 0 1
measure 4 64 256 0 0
measure 4 32 256 0 1
measure 4 128 256 0 1
measure 4 16 128 1 0
measure 4 16 256 1 0
measure 1 64 128 0 0
measure 1 64 256 0 1
out=follow
export MG_FOLLOW=1
measure 4 128 256 0 0
measure 4 64 256 0 1
measure 4 32 256 0 0
measure 4 64 128 0 0
measure 4 32 128 0 1
python3 "$bench/reduce.py" screen follow
```

The first screen ran in job 1300113 and was checked in 1300138.
The follow-up ran in 1300132. Job 1300173 verified all 268 rows and
932 per-level records. The last argument reverses variant
order after the baseline. The [reducer](reduce.py) verifies placement,
repeats, the noninstrumented control, field hashes, accuracy, reported
traffic and the per-level slice sizes. The two studies share control
modes so their run-to-run variation can be inspected. Three timed
samples per row are insufficient to distinguish small effects reliably.
