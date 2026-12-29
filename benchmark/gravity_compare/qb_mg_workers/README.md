# Paired halos and HPX workers on Queen Bee 4

On 256³ and 128 cores, four HPX workers per locality gave the fastest
periodic multigrid solve, **125.10 ms**. Two workers gave the fastest
isolated solve, **189.98 ms**. With one worker and the original color
exchange the times were 276.70 and 284.65 ms. Combining layout and
algorithm changes gave **2.21× periodic and 1.50× isolated**. At the same
128-core budget FFT4 took **14.50 and 62.92 ms** with two workers per
locality. It also had lower force error on both sources.

For repeated solves on these sources choose FFT4. Multigrid can be
competitive for a **single isolated solve**. On 64 localities with two
workers each, constructor time plus first solve was 198.39 ms for selective
multigrid and 239.89 ms for FFT4, including its free-space kernel setup.
These are sums of two separate maxima and single cold samples. The first
method in a launch can also pay for runtime initialization.

![Warm multigrid and FFT4 solve times across four nodes](workers.svg)

## Using the multigrid options

The existing solver selection stays unchanged. For the measured CPU
configuration set these on locality zero before the solver's first call.

```sh
export OCTOII_POISSON_REDUCTION=tree
export OCTOII_POISSON_PLACEMENT=spaced
export OCTOII_POISSON_COARSE=16
export OCTOII_POISSON_HALO=paired
export OCTOII_POISSON_SMOOTH=fine
```

* `paired` is the adaptive CPU default on levels with at least three
  active owners. `color` retains two exchanges per red-black sweep.
  One- and two-owner levels keep their original specialized exchange.
* `full` is the default smoothing schedule, with two pre- and two
  post-sweeps. It preserves the original iteration history. `fine`
  uses one sweep in each direction on the finest grid, keeping two
  on coarser grids. `one` uses one in each direction on every nonbottom
  grid. The 2³ bottom solve and the relative residual goal of 10⁻¹¹
  are unchanged. Use `fine` for the periodic wave and `one` for the
  256³ isolated sphere. Keep `full` for the 128³ sphere.
* Periodic reductions still default to `ordered` for serial parity.
  Isolated reductions default to `tree`. Both use spaced coarse owners
  and cutoff 16 by default. The first collective configuration vote also
  distributes the new controls. Fixed adjoint cycles and the CUDA path
  ignore both new controls.
* Set `--hpx:threads=N` and give each locality N physical cores. The CPU
  solver shares the local HPX pool across independent smoothing rows,
  restriction blocks and prolongation rows. At most one task per worker
  participates, with at least 16,384 fine grid cells per task. The single
  driver performs communication and serial norm folds. Idle owners still
  participate in collectives.

## Strong scaling

Each entry gives **warm solve ms (HPX workers per locality)** on four
nodes. Columns give total physical cores. Each entry picks the smallest
median among one, two and four workers at that core count, so the chosen
layout can change along a row. Paired keeps full smoothing. Selective
pairs colors with `fine` for periodic or `one` for isolated. FFT2 and
FFT4 use second- and fourth-order centered forces.

| Grid and boundary | Solver | 16 | 32 | 64 | 128 |
|---|---|---:|---:|---:|---:|
| 128³ periodic | Paired | 51.52 (1) | 39.90 (1) | 36.16 (2) | 36.76 (4) |
| 128³ periodic | Selective | 43.22 (1) | 33.93 (1) | 35.83 (2) | 28.64 (4) |
| 128³ periodic | FFT2 | 3.42 (1) | 3.08 (2) | 2.92 (4) | 3.45 (4) |
| 128³ periodic | FFT4 | 3.53 (1) | 3.22 (2) | 3.51 (4) | 3.51 (4) |
| 128³ isolated | Paired | 60.79 (1) | 43.48 (1) | 39.23 (2) | 37.79 (4) |
| 128³ isolated | Selective | 63.87 (1) | 44.53 (1) | 40.47 (2) | 37.83 (4) |
| 128³ isolated | FFT2 | 16.02 (1) | 10.02 (1) | 8.53 (2) | 7.18 (4) |
| 128³ isolated | FFT4 | 23.26 (1) | 14.99 (1) | 12.63 (1) | 10.38 (4) |
| 256³ periodic | Paired | 428.09 (1) | 325.03 (1) | 276.50 (4) | 173.35 (4) |
| 256³ periodic | Selective | 295.43 (1) | 221.04 (1) | 197.88 (2) | 125.10 (4) |
| 256³ periodic | FFT2 | 32.70 (1) | 21.61 (1) | 17.04 (2) | 14.53 (4) |
| 256³ periodic | FFT4 | 33.57 (1) | 22.81 (1) | 18.12 (2) | 14.50 (2) |
| 256³ isolated | Paired | 517.65 (1) | 378.81 (1) | 321.06 (2) | 205.67 (4) |
| 256³ isolated | Selective | 488.98 (1) | 341.21 (1) | 291.56 (2) | 189.98 (2) |
| 256³ isolated | FFT2 | 155.34 (1) | 100.36 (1) | 76.51 (1) | 47.66 (2) |
| 256³ isolated | FFT4 | 207.33 (1) | 127.74 (1) | 97.47 (1) | 62.92 (2) |

The 128³ grid can assign only 64 active fine MG slabs. At 128 cores,
using four workers per locality leaves 32 active owners with four
planes each. At 16 cores this grouping leaves just four owners, where
more work falls on the serial parts of each solve. FFT also has an
optimum locality count. Increasing cores did little for 128³ periodic
FFT4 beyond 32 cores.

### Same layout comparisons

Warm 256³ solve medians in ms at 128 cores. The last two columns use
the **same workers per locality** at 32 and 128 cores to measure strong
scaling over a 4× increase in resources. The baseline uses the same
threaded row kernels and tree reductions as the two new routes.

| Boundary | Workers per locality | Color | Paired | Selective | FFT4 | Selective speedup | FFT4 speedup |
|---|---:|---:|---:|---:|---:|---:|---:|
| periodic | 1 | 276.70 | 249.63 | 179.60 | 21.63 | 1.23× | 1.05× |
| periodic | 2 | 189.54 | 175.80 | 131.45 | 14.50 | 1.84× | 1.74× |
| periodic | 4 | 189.60 | 173.35 | 125.10 | 15.69 | 2.38× | 2.19× |
| isolated | 1 | 284.65 | 280.21 | 253.94 | 63.32 | 1.34× | 2.02× |
| isolated | 2 | 207.30 | 213.74 | 189.98 | 62.92 | 2.05× | 2.24× |
| isolated | 4 | 202.99 | 205.67 | 193.34 | 72.62 | 2.41× | 2.34× |

At the fastest MG layouts, changing the algorithm alone cut 189.60 to
125.10 ms periodic (1.52×) and 207.30 to 189.98 ms isolated (1.09×).
Pairing without reducing sweeps was faster than separate colors in
44 of 48 comparisons. With one sweep each way the isolated solver
needed 18 cycles instead of 13 on 256³ and 18 instead of 12 on 128³.
The extra cycles ate up the savings on the smaller grid. That schedule
lost to paired full smoothing at all 12 isolated 128³ placements.

**Including acceleration evaluation**, the fastest 128-core medians
for 256³ were 130.68 ms periodic and 194.02 ms isolated for selective
MG, versus 27.91 and 67.37 ms for FFT4. The benchmark reads all three
force components and accumulates their squared norm serially within
each locality. The best isolated FFT4 layout for this measure had
one worker per locality. The [samples](workers.csv) separate setup,
first calls and all warm observations for both timing definitions.

## Accuracy

Relative L2 errors against the analytic periodic wave and isolated
sphere. Each cell shows **potential / vector acceleration**. The final
field on every owned cell was checked at each placement. FFT2 has a
larger force error than MG on both sources. FFT4 meets or improves on
MG force accuracy at each grid size.

| Grid and boundary | Selective MG | FFT2 | FFT4 |
|---|---:|---:|---:|
| 128³ periodic | 2.008e-4 / 2.008e-4 | 3.016e-16 / 4.015e-4 | 3.016e-16 / 1.935e-7 |
| 128³ isolated | 7.946e-5 / 4.133e-4 | 1.276e-13 / 7.284e-4 | 1.279e-13 / 2.014e-6 |
| 256³ periodic | 5.020e-5 / 5.020e-5 | 3.249e-16 / 1.004e-4 | 3.249e-16 / 1.210e-8 |
| 256³ isolated | 1.985e-5 / 1.033e-4 | 1.152e-14 / 1.822e-4 | 1.147e-14 / 1.261e-7 |

Pairing with full smoothing reproduced the original potential/force
fingerprint, convergence residual and cycle count in all 48 comparisons.
MG fields also repeated at fixed partitions across worker counts. The
largest change in either relative error from selective smoothing was
5.11 × 10⁻¹² in absolute terms. Its largest relative residual was
9.72 × 10⁻¹² or less. This is a test of two smooth sources. Neither the
best schedule nor the FFT error advantage is guaranteed for other spectra,
discontinuous densities or less compact isolated sources.

## Communication and memory

Each sender packs the red cells in its two boundary planes. The receiver
reconstructs the neighboring black plane from those reds, its own updated
red plane and the neighbor's black source. It uses the same addition order
and old reflected center as the owner. Each incoming face caches half a
plane of doubles plus 4n transverse values on the isolated finest grid.
The cache refreshes once per fine solve and once per coarse descent.
There is no additional volume array. A pair of neighboring slabs can
therefore finish a sweep with one exchange round. Other traffic remains,
including restriction, prolongation and reduction messages.

Solver-reported totals on 256³, 128 cores at the best MG layouts.
Entries give **HPX packets / decimal GB** per solve. These are logical
payloads summed across owners, including same-node sends. Runtime
protocol overhead and implicit collective traffic are excluded.

| Boundary | Layout | Color | Paired | Selective | FFT4 |
|---|---|---:|---:|---:|---:|
| periodic | 32 × 4 | 22,403 / 2.134 | 11,651 / 2.216 | 10,115 / 1.410 | 2,048 / 0.329 |
| isolated | 64 × 2 | 37,729 / 4.475 | 19,841 / 4.632 | 14,967 / 3.345 | 8,130 / 1.326 |

The initial source refresh explains the extra bytes with pairing alone.
At fixed layout, combining pairing with selective smoothing reduced both
packet count and bytes. Grouping workers further reduces the number of
slab boundaries. Serial reductions within each slab, packing and black
plane reconstruction still limit scaling. These measurements do not
separately time those phases.

## Reproduction and checks

This implements the [earlier halo study](../qb_mg_halos/README.md)
controls. [Basu et al.](https://people.csail.mit.edu/skamil/wosc/papers/wosc13-basu.pdf)
trade redundant smoothing for fewer communication rounds and tune the
threading pattern. [Vassilevski, chapter 5](https://ndl.ethernet.edu.et/bitstream/123456789/24474/1/Panayot%20S.%20Vassilevski.pdf#page=157)
describes variable V-cycles with more smoothing on coarser levels.
The two schedules and red-only packet layout here are implementation
choices tested on OctoII's slab decomposition.

Queen Bee 4 job 1300497 ran on qbd447–450 with Xeon Platinum 8358
processors and one hardware thread per core. Base `64e95ba1` plus this
change, HPX FFT `b65d666e`, GCC 13.2, HPX 2, Open MPI 5.0.11 launcher,
FFTW 3.3.11 codelets. CPU flags included
`-O3 -march=native -fno-fast-math -ffp-contract=off`. All transfers use
HPX. The SHA-256 of `compare` was
`853af78927b117750e5efc0c4ec18dfa8e771bcf02c08b8e8e689864df5ef7c0`.
Build the [benchmark](../qb_multigrid/README.md#reproduction) as before.
In a four-node CPU allocation run from this directory with the same
HPX environment and one BLAS/OpenMP thread.

```sh
bash workers.sh "$build/compare" raw
python3 summarize_workers.py raw
```

The [launcher](workers.sh) uses `MG_TUNE=3`. Each HPX process records
its CPU set before runtime initialization and confirms its worker count.
The [reducer](summarize_workers.py) checks disjoint masks, contiguous
rank placement per host, complete trials, accuracy, traffic and parity.
Job 1300501 verified 240 rows across 24 launches. Each row records the
slowest locality per call, with one initial and three warm calls, fresh
density and a zero initial guess. Warm times exclude initialization,
source generation and error analysis. Solver order was fixed. Treat
small timing differences as uncertain.

Job 1300503 checked 1, 2, 3, 5, 6 and 8 localities including empty and
uneven slabs, cutoff 4, source changes, retries, symmetric cycles and
builds with and without distributed FFT. Job 1300444 exposed a
pre-existing floating-point flag check across an HPX suspension.
Job 1300493 reproduced it with the unmodified solver when the task
changed OS workers. The test now clears and checks all workers. Job
1300498 verified deliberate exception injection and physical values
with one, two and four workers per locality.
