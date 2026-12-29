# Why multigrid still trails FFT on Queen Bee 4

**Start by reducing the work needed to reject an unconverged cycle.**
Testing just enough of the residual to prove failure saved time in all
16 paired comparisons, including both method orders and both boundaries.
Median savings were 10.6%. This preserved the 10⁻¹¹ target, final field
fingerprint, residual, cycle count and reported traffic on every case.
These are benchmark-only experiments. Production solvers are unchanged.

On 256³ with 256 cores use **64 HPX localities × 4 workers**. The
production periodic solve took 123.79 ms against 13.92 ms for FFT4
(8.9×). Isolated took 131.63 ms against 45.40 ms (2.9×). Periodic MG
also showed a marked first-method effect. A repeated full scan inside
the diagnostic executable took 90.21 ms, still about 6.5 times the
production FFT4 time. See the [timing controls](#timing-controls) before
interpreting small differences.

## What takes the time?

The periodic wave required 12 V-cycles and the isolated sphere 18. Each
traverses the hierarchy, exchanges boundary data, forms a correction,
and scans the finest grid for convergence. A locality active down to
32³ made **168 paired exchange rounds periodic and 144 isolated**.
The finest grid accounts for 24 and 36 rounds respectively. Isolated
uses fewer sweeps per intermediate level but needs more cycles. FFT4
reuses its plan and kernel and does one forward transform, spectral
product and inverse transform per solve.

![Exclusive solver phases for four worker configurations](profile.svg)

Mean milliseconds per locality on 256³ with **64 × 4**. These times
partition the profiled solve, averaged over the two orders. They exclude
the separate acceleration readout. Each row represents the same
phase across all localities, including inactive ones.

| Phase | Periodic | Isolated |
|---|---:|---:|
| Smoothing stencils and local joins | 15.10 | 19.92 |
| Restriction and prolongation | 6.80 | 17.19 |
| Halo packing, posting and replay | 23.61 | 29.79 |
| Exposed halo wait | 8.16 | 8.96 |
| Local residual scan | 10.10 | 23.64 |
| Residual vote and final reduction | 6.61 | 9.09 |
| Waiting for correction without a coarse slab | 12.11 | 15.30 |
| Other interlevel routing and waits | 1.51 | 2.63 |
| Preparation, boundaries, restoration and remaining work | 6.03 | 5.82 |
| **Total** | **90.03** | **132.34** |

The halo path plus convergence checks occupied **54% of profiled time
for each boundary**. Even the purely local smoothing, restriction and prolongation
work took about 22 ms periodic. That exceeds the full periodic FFT solve.
The isolated multipole calculation, broadcast and face fill together
took only 2.88 ms. Focusing on the isolated boundary kernel would miss
most of the cost.

On the same layout FFT4 averaged 9.05 ms periodic and 38.79 ms isolated
in the transform pair including spectral multiplication. Loading and
extracting slabs took 2.70 and 5.69 ms. Normalization and the remaining
driver work bring the means to 13.74 and 45.21 ms. The isolated FFT uses
pruned, padded free-space transforms.

## Scaling

Warm production solve times in ms, same four nodes and 256³ input.
Each launch contributes its median slowest-locality time from three
warm calls. Where a layout ran twice, the table averages the two medians.

| Cores | Localities × workers | Periodic MG | Periodic FFT4 | Isolated MG | Isolated FFT4 |
|---:|---|---:|---:|---:|---:|
| 32 | 32 × 1 | 241.26 | 22.88 | 342.80 | 126.08 |
| 64 | 16 × 4 | 210.94 | 21.97 | 312.57 | 117.99 |
| 64 | 32 × 2 | 205.54 | 18.31 | 289.54 | 100.85 |
| 64 | 64 × 1 | 264.74 | 20.43 | 331.09 | 103.70 |
| 128 | 32 × 4 | 142.72 | 15.96 | 191.81 | 70.72 |
| 128 | 64 × 2 | 153.61 | 16.76 | 184.67 | 62.68 |
| 128 | 128 × 1 | 205.46 | 22.95 | 240.72 | 64.62 |
| 256 | 64 × 4 | 123.79 | 13.92 | 131.63 | 45.40 |
| 256 | 128 × 2 | 139.78 | 20.94 | 153.15 | 47.41 |

* **More workers per locality help until serial work takes over.** At
  fixed 64 localities, increasing from one to four workers sped up MG
  2.14× periodic and 2.52× isolated. With four workers the sum of chunk
  wall spans divided by joined phase wall time was 2.77 and 3.04. That
  is an overlap indicator, not CPU utilization. On the 128³ intermediate
  grid it was about 1.7–1.8 in the first run. At 64³ and below the row
  phases were serial. Holding slabs at 32 and adding workers leaves
  local norm time almost flat at 20–22 ms periodic and 46–48 ms isolated.
* **Twice as many slabs can hurt at fixed core count.** On 256 cores,
  128 × 2 leaves only two finest planes per owner. Half the ranks lose
  ownership immediately on the first descent. Average waits for a
  correction were 32.48 and 39.01 ms versus 12.11 and 15.30 ms at
  64 × 4. The returning message can arrive only after the coarse solve.
  These waits include useful work on other ranks. Rank zero stays
  active throughout and records no such wait. Its serial 16³-and-below
  levels took about 0.9 and 1.4 ms in the first 64 × 4 run.
* **Shrinking the grid exposes the slab ceiling.** At 128³ and 128 total
  workers, 32 × 4 took 30.16 and 38.52 ms. At 128 × 1 half the
  localities had no fine planes and times rose to 60.72 and 74.99 ms.
  Time at the convergence vote on the empty ranks includes waiting
  for active ranks to finish computing.
* **The interconnect alone does not explain the gap.** Keeping 32 × 2
  and 256³ fixed on a single node gave 211.42 and 302.36 ms compared
  with 205.54 and 289.54 ms spread across four nodes. This also changes
  memory bandwidth, NUMA placement and processor load, so it is not
  a measure of network latency.

### Count local sends as well as remote sends

Per solve on 256³. The HPX packet and payload counts include explicit
solver sends. Off-node estimates use verified contiguous locality
placement. GB and MB are decimal. Implicit collectives, protocol
overhead and diagnostic transfers are excluded.

| Boundary | Layout | Packets | GB | Off-node packets | Off-node MB |
|---|---|---:|---:|---:|---:|
| periodic | 32 × 4 | 10115 | 1.410 | 1647 | 178.26 |
| periodic | 64 × 4 | 15651 | 2.736 | 1647 | 178.26 |
| periodic | 128 × 2 | 20706 | 4.782 | 1650 | 178.26 |
| isolated | 32 × 4 | 9016 | 1.667 | 1329 | 163.09 |
| isolated | 64 × 4 | 14967 | 3.345 | 1356 | 163.10 |
| isolated | 128 × 2 | 22199 | 6.400 | 1404 | 163.11 |

With 64 × 4, FFT4 reported 8,192 packets and 0.401 GB periodic, or
8,130 packets and 1.326 GB isolated. Finer slab partitioning increases
local HPX message volume and repeated packing while the amount crossing
node boundaries stays nearly constant for MG. Timed waits include
scheduling and late senders. They cannot be read as pure network time.

## Which changes helped?

A second executable tests **early rejection**. It visits the original
residual in order, eight transverse rows at a time within each pair of
planes. If the square root of a local prefix sum of squares already
exceeds the global tolerance, the existing maximum vote must reject the
cycle. A candidate for success still evaluates the complete norm. No
decision is skipped. This follows the [partial-distance early exit
principle](https://www.mdpi.com/2227-7390/12/23/3787). For production,
also test invalid values in a skipped suffix because this diagnostic
can delay their detection.

Warm ms, mean of the two order medians. Full is the repeated unmodified
scan in the same diagnostic binary. Parallel adds splitting the black
ghost replay across workers to early rejection. Late skips the first
nine checks entirely and scans normally from cycle ten.

| Boundary | Layout | Full | Early rejection | Parallel | Late | Early time saved |
|---|---|---:|---:|---:|---:|---:|
| periodic | 32 × 4 | 126.09 | 105.11 | 110.86 | 105.01 | 16.6% |
| periodic | 64 × 2 | 127.80 | 118.31 | 114.75 | 116.81 | 7.4% |
| periodic | 64 × 4 | 90.21 | 81.89 | 78.46 | 78.74 | 9.2% |
| periodic | 128 × 2 | 116.28 | 110.37 | 114.57 | 109.91 | 5.1% |
| isolated | 32 × 4 | 193.58 | 150.58 | 145.95 | 165.10 | 22.2% |
| isolated | 64 × 2 | 189.33 | 166.09 | 166.89 | 171.78 | 12.3% |
| isolated | 64 × 4 | 133.12 | 112.74 | 109.05 | 115.69 | 15.3% |
| isolated | 128 × 2 | 156.34 | 147.34 | 146.34 | 144.17 | 5.8% |

1. **Prioritize early rejection.** The 32 × 4 isolated profile spends
   nearly 48 ms in a serial norm scan. Early rejection saves 43 ms at
   this layout. It still works if an easier source converges before
   cycle ten. A delayed first test, as supported by [PETSc](https://petsc.org/release/manualpages/KSP/KSPSetCheckNormIteration/),
   also removes collective calls, but can waste cycles on an easy source.
2. **Reduce serial work at slab boundaries.** Trial parallel replay was
   most useful for four-worker isolated cases combined with early
   rejection. Splitting replay alone saved a median of only 0.8%
   over 12 comparisons. Test contiguous packing directly into sized
   buffers and local HPX transfers that avoid an extra copy. Tune
   on the finest grids first. [Basu et al.](https://people.csail.mit.edu/skamil/wosc/papers/wosc13-basu.pdf)
   also tune threading by phase when trading redundant work for
   communication. Globally lowering the task threshold from 16,384 to
   4,096 cells saved a median 0.07%. Raising it to 65,536 lost all
   12 comparisons.
3. **Avoid two-plane owners before tuning the bottom grid.** Use four
   workers on 64 localities here. Consider node-aware grouping at the
   first ownership contraction, following [coarse-grid redistribution
   work](https://arxiv.org/abs/1803.02481). Reducing the bottom solve
   alone cannot recover all the observed correction waits.
4. **Target the cycle count for larger gains.** Try [full multigrid
   initialization](https://epubs.siam.org/doi/10.1137/1.9781611970753.ch7)
   to start with a coarse approximation instead of zero. Keep the same
   residual and force checks. Neither this nor a different decomposition
   was tested here. Even the faster residual diagnostics still leave a
   substantial gap to FFT4.

## Timing controls

The reference links unchanged production MG. The probe runs a full
scan before and after the variants, with a separate instrumented trial.
The first periodic solver in a process was often slower even after a
cold call. At 64 × 4 the probe's first and repeated full scans took
124.79 and 92.91 ms. The traced solve took about 90 ms. Comparing
a later variant only to that first trial would overstate the gain.
For isolated the corresponding full scans were 133.83 and 135.45 ms.
We do not infer a specific cause of the ordering effect. The absolute
solver comparison uses the unmodified production executable, and the
variant comparisons use the repeated full scan. Small differences are
uncertain with three warm samples.

Both executables use the same analytic wave and compact sphere as the
[previous worker study](../qb_mg_workers/README.md). MG uses tree reductions,
spaced owners, cutoff 16, paired exchanges, and selective smoothing
(`fine` periodic and `one` isolated). FFT4 uses fourth-order centered
forces. Relative force L2 errors on 256³ were 5.02 × 10⁻⁵ and
1.03 × 10⁻⁴ for MG, 1.21 × 10⁻⁸ and 1.26 × 10⁻⁷ for FFT4. This comparison
holds the grid and source fixed. The two solvers have different
discretization errors. Every MG variant matched the production digest,
residual, cycles and explicit traffic at the same partition. The main
study also checks different worker counts at fixed partition.

## Reproduction

Queen Bee 4, qbd447–450, Intel Xeon Platinum 8358, one hardware thread
per core. Base `51f470a6`, HPX FFT `b65d666e`, GCC 13.2, HPX 2, FFTW
3.3.11 with AVX2, Open MPI 5.0.11 launcher and HPX parcelport. OctoII
and probe flags included `-O3 -march=native -fno-fast-math -ffp-contract=off`.
Use the [existing build environment](../qb_multigrid/README.md#reproduction)
with this directory as the CMake source. Set `build` to an absolute build
path. Use the same HPX environment for all jobs and one BLAS/OpenMP
thread. Inside a four-node, 256-core CPU allocation, run from here.

```sh
cmake --build "$build" --parallel 6 --target plain probe reject
bash measure.sh "$build" raw
python3 reduce.py raw
bash experiments.sh "$build" extra
python3 verify_prefix.py samples.csv extra
```

The build generates diagnostic copies under the build directory from
the specified production sources. Each launch validates nonoverlapping
CPU masks, placement and HPX pool sizes. Profiling uses exclusive timers
on each locality's single driver. Worker spans are recorded separately
and never added to the driver total. Diagnostic transfers piggyback on
the HPX field comparison after all timed solves. Each call uses a new
source and zero guess. The timed solve excludes acceleration readout,
setup, analytic errors and diagnostic transfers.

* [Samples](samples.csv) cover 200 solver rows. Jobs 1300907, 1300945 and
  1300969 built and checked the solver, measured and validated it.
  The program labels `base` and `repeat` bracket the probes. `small`
  and `large` change task thresholds, `split` shares black replay, and
  `both` combines replay with delayed checking.
* [Phases](phases.csv) retain the actual median sample's slowest rank,
  rank zero and mean over all ranks. Times are ms, payloads bytes.
  [Levels](levels.csv) reports the active-owner means at each level.
  Width zero collects whole-solve work. Transfers are attributed to
  the finer side. No phase maxima from different ranks are summed.
* [Early-rejection trials](reject.csv) cover 80 solver rows. Jobs
  1300976, 1300978 and 1300979 checked, measured and verified the
  separate loop. `prefix` is early rejection, `parallel` adds split replay.
