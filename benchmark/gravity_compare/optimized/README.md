# Distance-dependent FMM, multigrid and periodic FFT

This benchmark compares the 3D periodic wave and compact isolated sphere
from the [fixed-order study](../tuned/README.md). Each run measures a
potential solve plus accelerations at every cell, excluding setup.
Both the potential and the vector acceleration must meet the corresponding
multigrid relative L₂ errors against the analytic continuum fields. For
isolated boundaries the method must meet the tighter of the exterior
multipole and James limits **for each norm**.

## MrCharlie results

[Summary and errors](results.csv) · [All 366 measurements](timed.csv) ·
[Accuracy screen](screen.csv)

**The spectral FFT was fastest on every periodic grid. Multigrid with
exterior multipoles was fastest on every isolated grid.** At MG4 accuracy
the FMM beat periodic multigrid at 8³ and 16³ and beat James on all four
isolated grids. At 64³ the selected FMM took 7.21 times as long as periodic
MG4 and 2.16 times as long as isolated exterior MG4. It took 77% of the
time of James on the sphere.

The tables show median milliseconds per potential solve plus full force
pass. MG on the sphere uses exterior multipoles. James uses the same MG
order with screening. Both FMM columns use the new near field and FMA.
A dash means the selected case is the fixed case. The final column uses
the median of the six **paired** ratios, which can differ from the ratio
of medians, especially on the small grids.

### Periodic wave at MG4 accuracy

| Grid | MG4 | Spectral FFT | Fixed FMM | Selected FMM | Squared cutoffs | FMM / MG4 |
| ---: | ---: | ---: | ---: | ---: | :--- | ---: |
| 8³ | 0.496 | 0.00834 | 0.0489 | 0.0489 | — | 0.0986× |
| 16³ | 1.74 | 0.0663 | 1.23 | 1.23 | — | 0.712× |
| 32³ | 11.4 | 0.529 | 54.7 | 54.1 | 36 | 4.76× |
| 64³ | 95.7 | 5.13 | 1331 | 698.1 | 11, 18, 29 | 7.21× |

### Isolated sphere at MG4 accuracy

| Grid | MG4 | James | Fixed FMM | Selected FMM | Squared cutoffs | FMM / MG4 |
| ---: | ---: | ---: | ---: | ---: | :--- | ---: |
| 8³ | 0.306 | 2.31 | 0.577 | 0.577 | — | 1.44× |
| 16³ | 1.23 | 8.66 | 2.20 | 2.20 | — | 1.80× |
| 32³ | 8.70 | 36.2 | 17.7 | 17.3 | 6, 10 | 2.00× |
| 64³ | 77.5 | 217.7 | 184.2 | 167.4 | 7, 10, 17, 26 | 2.16× |

### Periodic wave at MG2 accuracy

| Grid | MG2 | Spectral FFT | Fixed FMM | Selected FMM | Squared cutoffs | FMM / MG2 |
| ---: | ---: | ---: | ---: | ---: | :--- | ---: |
| 8³ | 0.153 | 0.00843 | 0.0525 | 0.0525 | — | 0.343× |
| 16³ | 0.852 | 0.0662 | 1.37 | 1.37 | — | 1.61× |
| 32³ | 5.43 | 0.532 | 14.3 | 14.3 | — | 2.63× |
| 64³ | 45.8 | 5.17 | 277.4 | 190.9 | 6, 10 | 4.16× |

### Isolated sphere at MG2 accuracy

| Grid | MG2 | James | Fixed FMM | Selected FMM | Squared cutoffs | FMM / MG2 |
| ---: | ---: | ---: | ---: | ---: | :--- | ---: |
| 8³ | 0.155 | 0.688 | 0.443 | 0.443 | — | 2.86× |
| 16³ | 0.759 | 2.52 | 2.20 | 2.20 | — | 2.91× |
| 32³ | 4.91 | 13.7 | 11.7 | 11.7 | — | 2.38× |
| 64³ | 41.7 | 96.6 | 89.0 | 89.0 | — | 2.14× |

### What changed at 64³

Compared with the [previous quiet run](../tuned/results.csv), the MG4-matched
FMM times fell from 1,547 to 698 ms periodic and from 333 to 167 ms
isolated. Those ratios of separate medians (2.22× and 1.99×) include the
compiler policy change and other solver changes. They cannot isolate a
single optimization. Within this executable the cuts alone reduced the
paired time by 47.6% on the wave and 8.5% on the sphere. At 32³ the
corresponding differences were only 1.0% and 2.2%. Six rounds provide
limited evidence for small differences. See the ranges in the summary.

| MG4 problem and solver | Relative L₂ potential | Relative L₂ acceleration |
| --- | ---: | ---: |
| Periodic MG4 | 1.03125e−6 | 2.06176e−6 |
| Periodic FMM, degree 12 to 6 | 2.61574e−7 | 1.34779e−6 |
| Spectral FFT | 2.59494e−16 | 6.38348e−9 |
| Isolated MG4 | 1.63449e−6 | 2.28288e−5 |
| Isolated James | 1.63882e−6 | 2.28196e−5 |
| Isolated FMM, degree 14 to 6 | 1.89625e−7 | 1.58538e−5 |

The wave fills the periodic tree. Cutting ranks reduces the cost of
each distant interaction but leaves the number of box pairs and the near
stencil unchanged. The [earlier profile](../tuned/profile/README.md)
counts 1.56 billion direct pairs on that wave. The compact isolated
sphere leaves many source boxes empty. For these uniform periodic grids
the FFT takes advantage of the diagonal Fourier operator. It is a
benchmark control only. Results do not establish a preferred method for
adaptive grids or arbitrary densities.

## Expansion order and near field

The first four `gravity::FmmOptions` values retain their meanings. Set
`degreeCuts2` to up to four increasing squared distances in box widths,
followed by zeros. At each threshold reduce the maximum combined source
and target rank by two, down to a minimum of six. An empty list retains
fixed order. The optional cuts apply in both two and three dimensions.
For example, a smooth 3D solve can use

```cpp
gravity::Options const options{
    .boundary = gravity::Boundary::periodic,
    .order = 4,
    .method = gravity::Method::fmm,
    .fmm = {.degree = 12, .separation2 = 9, .leaf = 4, .smooth = true,
        .degreeCuts2 = {11, 18, 29}}};
```

Offsets with squared norm below nine in this example stay direct. Ordinary
M2Ls starting at 9, 11, 18 and 29 retain total degrees 12, 10, 8 and 6
respectively. The root Ewald tensor, coarsest folded image sums and
upward and downward shifts retain full degree. A reflection or exchange
of source and target preserves the cutoff. The same schedule handles
dense SIMD packets, sparse packets, scalar tails and scalar traversal.
The generated rows use the rank-ordered prefixes of both tensors and
the pair table of the retained degree. The high-order accumulators from
closer interactions remain live.

[Wang](https://doi.org/10.1016/j.jcp.2004.04.003) varies treecode order
according to separation. [Dehnen](https://arxiv.org/abs/1405.2255)
estimates errors for gravity interactions. Our table uses a fixed
geometric schedule calibrated on these particular sources. It supplies
no error guarantee for other densities. The [earlier derivative-masking
probe](../tuned/profile/strict/orders.csv) is an independent numerical
check of the 64³ wave.

[Malhotra and Biros](https://padas.oden.utexas.edu/static/papers/pvfmm.pdf)
precompute near-interaction operators for volume potentials. Here each
neighbor uses one compact list of nonzero masses and pointers into an
existing displacement table. On AVX-512 a four-cell leaf can accumulate
16 contiguous four-double rows per tile, while an eight-cell leaf handles
one plane of eight eight-double rows at a time. Partial ghost leaves skip
discarded direct targets. Local dot products interleave neighboring cells.
Each target retains its source and coefficient order. Explicit fused
multiply-add instructions perform a single rounding where selected, as
described in the [IEEE arithmetic guide](https://docs.nvidia.com/cuda/floating-point/index.html).
The build keeps automatic contraction off.

## Periodic controls

The benchmark uses reusable single-thread FFTW plans and one in-place
padded buffer. It removes the density mean and sets the potential zero
mode to zero. Following the distinction in [SailFFish](https://arxiv.org/pdf/2301.01145#page=6),
the discrete controls `fft2` and `fft4` invert the second- and fourth-order
MG operators and use the matching centered derivative. With
$u=\sin^2(\pi k/N)$, the positive one-axis contributions to the
dimensionless denominator are $4u$ and $4u(1+u/3)$.
The spectral `fft` control substitutes $(2\pi k/N)^2$ with signed
frequencies and uses the same sixth-order centered acceleration stencil
as smooth FMM. All three measure the inverse transform, the full force
pass and its checksum. The discrete solution can differ slightly from
finite-tolerance MG, so the threshold check is applied independently.

## Validation

Benchmark inputs are the solver at `f5f21dc` with the fourth-order
multigrid stencil from `637a43b`. The later common multigrid cycle
refactoring was included in a separate integration test. The solver
and test build used GCC 13.3.0 on MrCharlie with `-march=native`,
`-fno-fast-math` and `-ffp-contract=off`. Optimization was `-O3` for
the solver and benchmarks. The [accuracy screen](screen.csv) has
78 cases. The same screen with the earlier multigrid stencil gave
identical norms and checksums.

For the 64³ wave, the schedule 11, 18, 29 reduces the modelled M2L work
from 17.405 to 5.958 billion coefficient products. At 32³ only the cutoff
36 passed among the four trial schedules. At degree 12 the fixed-order SIMD
row functions in the GCC validation executable went from 14,495 static
instructions to 7,588. The disassembly changed from 4,701 ZMM multiply
and add pairs to 4,701 ZMM FMAs. Stack references went from 4,728 to zero.
These static counts describe the compiled rows. Actual work depends on the
distance, packet occupancy and number of translations.

On signed dense and sparse 32³ sources, the largest absolute difference
between the old and new fixed-order fields was 3.61 × 10⁻¹⁶. The 30 checks
covered all five degrees, periodic and isolated boundaries, three occupancy
patterns, three layers of potential ghosts and all interior acceleration
components. Repeated fields were bitwise identical. The 63 baseline and
66 revised gravity tests passed. The revised suite passed again on the
combined integration tree. We also ran the 12 focused tests on AVX2 with
FMA and on the scalar solver with AddressSanitizer.

The [FFT check](check_fft.cpp) independently verifies a mixed-axis mode,
a constant and repeatability. On seeded broadband densities across these
grids, the discrete FFT differed from converged MG by at most 1.37 × 10⁻⁹
in relative L₂ potential and 5.57 × 10⁻¹⁰ in acceleration. On the analytic
wave, one discrete FFT norm exceeds the corresponding MG norm by at most
5 × 10⁻¹¹ in absolute terms. The larger norm is acceleration at MG4 8³,
potential in the other seven cases. Only the spectral FFT met both strict MG limits at all
sizes. The raw results include both FFT variants. For isolated problems
`qualified` compares every row with both boundary treatments, so an
individual MG row can miss the other treatment’s tighter limit.

## Protocol

The exclusive run used CPU 10 on MrCharlie (Xeon Gold 5118, SMT sibling
34 reserved) on December 27, 2026, 04:18:03–04:18:32 CST. Both logical
CPUs were idle at preflight. During timing, CPU 10 was busy 100%,
its sibling 0.108%, and all other logical CPUs averaged 0.210% busy
including the sibling. The executable SHA-256 was
`0158df1b18fc3e6e21ac3019a051fbebb0a8a6619a60919e06d14cd5a4a30621`. All six
rounds in all 61 groups reproduced the screened errors and checksums.

1. Reuse the previous [matched settings](../tuned/results.csv) for degree,
   squared separation and leaf width for each multigrid target and grid.
   [compare.py](compare.py) tries nested cutoff lists, most aggressive
   first. Use the first passing schedule or fall back to fixed order.
   Degree six already has no ranks to drop. Select before timing.
2. Run each accuracy case in a fresh process. Recheck the 64³ periodic
   degree-12 errors against the independent masked derivatives. Keep
   setup out of the comparisons and record peak process RSS separately.
3. Rotate methods between rounds in one process per problem and target,
   after one warm-up each. Each round batches eight calls at 8³, two at
   16³ and one at 32³ and 64³. Report medians of the combined measurements,
   medians of the separate components and paired time ratios. Verify the
   frozen norms and checksums for every round. Speed ratios above one
   favor the denominator.

From the checkout root with a reserved physical core and idle sibling,
use GCC, FFTW3, pkg-config and Python 3. Use the same executable throughout.
Run the timing command only during a quiet window.

```bash
d=benchmark/gravity_compare
export TMPDIR=/var/tmp
b=$(mktemp -d "$TMPDIR/gravity_distance.XXXXXXXX")
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
bash "$d/build.sh" "$b"
g++ -std=c++23 -O3 -DNDEBUG -march=native -fno-fast-math -ffp-contract=off \
    -DASTROTIGER_JAMES -Iinclude $(pkg-config --cflags fftw3) \
    "$d/optimized/check_fft.cpp" "$b"/gravity*.o $(pkg-config --libs fftw3) -o "$b/check_fft"
"$b/check_fft"
python3 "$d/optimized/compare.py" screen "$b" --exe "$b/tune" > "$b/screen.csv"
python3 "$d/optimized/compare.py" time "$b" --exe "$b/tune" > "$b/timed.csv"
python3 "$d/optimized/compare.py" report "$b" > "$b/results.csv"
```
