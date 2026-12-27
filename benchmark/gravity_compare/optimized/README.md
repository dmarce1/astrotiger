# Distance-dependent FMM, multigrid and periodic FFT

This benchmark compares the 3D periodic wave and compact isolated sphere
from the [fixed-order study](../tuned/README.md). Each run measures a
potential solve plus accelerations at every cell, excluding setup.
Both the potential and the vector acceleration must meet the corresponding
multigrid relative L₂ errors against the analytic continuum fields. For
isolated boundaries the method must meet the tighter of the exterior
multipole and James limits **for each norm**.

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
