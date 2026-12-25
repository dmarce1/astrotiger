# SIMD smoothing on the finest gravity grid

On Sagan fine-grid smoothing sped up by **3.29×** across the ten 8³ DG cases
and **3.28×** for the 16³ DG check. The corresponding speedups for
the full time integration were **1.25×** and **1.22×**. Both modes
used SIMD interior DG and the original scalar surface treatment.
The [surface comparison](nodal_gravity_surface.md) holds the SIMD
smoother fixed. Grid sizes below refer to DG elements
unless labeled as gravity cells.

## Matched single-core measurements

The 8³ suite covers LLF and HLLC for hydrostatic equilibrium, a radial
kick, translation, supplied rotation and recovered rotation for 0.1 dynamical
times. Each repeat sums ten runs, with 440 Euler stages on a 16³ gravity
grid. The 16³ check uses one HLLC step with recovered rotation for
0.01 dynamical times, with ten stages on 32³ gravity cells. The workloads
have different durations, so their run times do not measure scaling.

Each entry gives median wall time in milliseconds over six paired repeats.
Speedups are medians of the six scalar/SIMD ratios. Ranges give the
observed minimum and maximum of those ratios. Columns are summarized
independently, so median times need not add exactly.

| DG workload | Region | Scalar smoother (ms) | SIMD smoother (ms) | Speedup | Range |
| --- | --- | ---: | ---: | ---: | ---: |
| 8³ suite | Fine smoother | 2,037.5 | 611.9 | 3.29× | 3.16–3.44× |
| 8³ suite | All gravity | 4,228.9 | 2,793.9 | 1.50× | 1.45–1.55× |
| 8³ suite | Hydro | 2,671.5 | 2,678.8 | 0.99× | 0.96–1.03× |
| 8³ suite | Full advance | 6,899.8 | 5,472.7 | 1.25× | 1.21–1.30× |
| 16³ check | Fine smoother | 343.8 | 104.9 | 3.28× | 3.01–3.54× |
| 16³ check | All gravity | 606.4 | 370.6 | 1.63× | 1.50–1.75× |
| 16³ check | Hydro | 651.2 | 661.6 | 0.98× | 0.91–1.06× |
| 16³ check | Full advance | 1,260.2 | 1,035.6 | 1.22× | 1.12–1.31× |

Smoothing is included in gravity, and gravity plus hydro gives the full
advance. On the 8³ suite the fine-grid smoother fell from 48.2% to
21.9% of gravity time. On the 16³ check it fell from 56.5% to
28.2%. The same hydro kernels run in both cases.

[Raw paired measurements](results/nodal_gravity_smoother_sagan.csv)
include elapsed seconds, counters and conservation diagnostics.
[Per-case medians](results/nodal_gravity_smoother_summary_sagan.csv)
include the ten-case sums formed before taking medians.

## What changed

The [smoother](../src/gravity.cpp) groups points of the same color
`(k - i - j) mod 4`. A row holds four runs of contiguous values, one per
residue class of the padded index. With two ghost cells on each end,
every run has length `(n + 4) / 4`. A SIMD lane updates one cell. Its
neighbors at distances one and two along any axis have a different
color. Only the source needs strided reads. The smoother loads each
of the 12 neighbors from a contiguous run and writes the updated
potential in one vector store.

The fixed symmetric V-cycle keeps two passes through colors 0, 1, 2, 3
before the coarse correction and two through 3, 2, 1, 0 afterwards.
Periodic ghosts are refreshed after each color. Isolated boundary
values stay fixed. Restriction, prolongation, convergence checks and
James screening see the original layout. Consecutive fixed cycles reuse
packed rows across the post/pre boundary. The transpose needs one
scratch row of 160 bytes at width 16 or 288 bytes at width 32. Second-order
levels, grids too narrow for a complete pack and builds without SIMD
support use the scalar routine.

[Ruiz's HPCG implementation](https://developer.arm.com/community/arm-community-blogs/b/servers-and-cloud-computing-blog/posts/parallelizing-hpcg)
interleaves independent blocks of one color to expose parallelism in
Gauss–Seidel. [Henretty et al., §3.1](https://teaching.wence.uk/comp52315/lecture-slides/2021-22/stencil-data-layout.pdf#page=6)
transpose stencil data to make related streams contiguous. Here the
existing color order determines which cells share a pack. The
[original profile](nodal_gravity_profile.md) identifies the cost of the
scalar sweeps.

## Verification

The [gravity tests](../tests/test_gravity.cpp) compare the scalar and SIMD
fields directly. They include a single symmetric cycle, a transition
between consecutive cycles and adaptive solves. All tested potential
values (including both ghost layers), accelerations, residuals and cycle
counts matched exactly for periodic, James and multipole cases where
applicable. The suite exercises the specialized 16³ and 32³ grids and
the general kernel on 64³.

All 60 Release gravity, nodal gravity and nodal hydro tests passed,
including linearity, weighted reciprocity, stellar balance and energy.
The six standalone stellar checks passed. A two-lane build without
James passed nine gravity tests. All 14 gravity and transfer tests passed
under AddressSanitizer and UndefinedBehaviorSanitizer with leak detection
disabled.

Both hydro variants using SIMD gravity reproduced the
[ten previous comparison rows](results/nodal_gravity_simd_sagan.csv).
The [timing script](nodal_gravity_smoother.py) compares every non-timing
final CSV column except the smoother width in each pair, including the
warmup. All matched at printed precision. There were no retries or
fallbacks. The ten 8³ cases had peak relative mass and energy imbalances
of 8.04 × 10⁻¹⁷ and 3.32 × 10⁻¹⁵. The corresponding 16³ values were
1.61 × 10⁻¹⁸ and 4.12 × 10⁻¹⁷.

## Reproduce

The benchmark uses the `gravity` worktree based on `499aadd`, GCC 15.2,
Release, `-O3 -march=native`, FFTW 3.3.10 and a Ryzen 9 3900X.
The stellar driver disables floating-point contraction. The gravity
library keeps its normal compiler settings. One executable selects
`ASTROTIGER_GRAVITY_SMOOTHER=scalar` or `simd` for each run, with one
or four double lanes respectively. Pin the script to one CPU and
leave its SMT sibling idle. These runs used CPU 11 with CPU 23 reserved.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DASTROTIGER_JAMES=ON
cmake --build build --target nodal_star_smoother
ASTROTIGER_SURFACE=scalar OMP_NUM_THREADS=1 \
    taskset -c 11 python3 benchmark/nodal_gravity_smoother.py \
    build/nodal_star_smoother timings.csv --repeats 6 > summary.csv
```

Every pair runs serially, alternating which smoother goes first. One
warmup per case per mode is excluded. The timed interval covers only
the [stellar advance](nodal_gravity.md#single-core-timings), excluding
initialization, equilibrium recovery, diagnostics and output. The
benchmark-only clock covers both pre- and post-smoothing, including
all row conversions. Each field performs two 24-cycle Poisson solves
with 96 timed groups of two fine sweeps each. The regular solver
contains no smoother clocks.
