# MrCharlie gravity at matched accuracy

A [later comparison](../optimized/README.md) adds distance-dependent orders,
explicit FMA, a revised near field and periodic FFTs.

[Results](results.csv) · [Quiet trials](timed.csv) · [All screening cases](screen.csv) ·
[Refinement](refined.csv) · [Previous solver](../README.md) · [M2L profile](../profile/README.md)

**The tuned FMM met both multigrid error limits at every tested grid.**
At 64³, for the fourth-order targets, the periodic wave took 1,547 ms
with FMM and 87.3 ms with multigrid. The isolated sphere took 333 ms
with FMM, 68.9 ms with multigrid using exterior multipoles, and 162 ms
with James screening. The smallest periodic grid favors FMM. Multigrid
with exterior multipoles wins on every isolated grid.

![Solve plus force times and both FMM errors relative to the multigrid limits](matched.png)

The gray curve uses the new implementation and the same smooth-density
rule as the tuned solver at the original parameters. The two coincide
at 64³ periodic. The periodic 32³ force error is just 0.39% below the
limit. A different density can require different settings.

## What bought the speedup

Compare **solve only** against the [original fourth-order runs](../summary.csv)
to match the older timer. These are ratios of medians from separate
quiet windows on the same host. The old run used CPU 8 and the new one
used CPU 10.

| 64³ problem | Original ms | SIMD at original settings, ms | Speedup | Tuned for MG4, ms | Overall speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| Periodic | 6,676 | 1,550 | 4.31× | 1,542 | 4.33× |
| Isolated | 1,821 | 805 | 2.26× | 328 | 5.55× |

The middle control keeps the original quadrature and derivative as well
as degree 12, squared separation 9 and leaf width 4. Its two error norms
agree with the original FMM within 1.4e−15 absolute across all eight cases.
All 24 multigrid reference cases reproduced both original errors.

* **Periodic 64³** kept the original tree settings at MG4 accuracy.
  The throughput improvement comes from the implementation. The smooth
  rule brought potential error down from 2.93e−6 to 2.40e−7.
* **Isolated 64³** used degree 14, squared separation 5 and width 8.
  Fewer translations more than offset the higher degree. With the
  smooth rule held fixed, changing the three parameters together gave
  another 2.46× on the combined timer, using 14.4 instead of 18.1 MiB
  of peak process memory. The original stencil missed the MG4 force
  limit. Tuning consumed some of the accuracy margin of the smooth rule.

The remaining tables use **milliseconds per solve plus a full acceleration
pass**. MG2 and MG4 mean second- and fourth-order multigrid. On isolated
grids “MG” alone denotes exterior multipoles. The settings are degree
$p$, squared separation $s=1/\theta^2$ and leaf width $B$ in cells.
“Passed” counts settings meeting both limits out of 110. A time ratio
above one favors multigrid.

## Time at the MG4 limits

| Grid | Periodic FMM | Periodic MG | Isolated FMM | MG multipole | MG James |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | 0.0877 | 0.536 | 0.449 | 0.323 | 1.92 |
| 16³ | 2.82 | 1.87 | 2.49 | 1.2 | 5.38 |
| 32³ | 74.9 | 9.32 | 28 | 7.12 | 23.6 |
| 64³ | 1550 | 87.3 | 333 | 68.9 | 162 |

| Boundary | Grid | p / s / B | Passed | Potential L₂ | Acceleration L₂ | FMM / MG | FMM / James |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| periodic | 8³ | 6 / 13 / 8 | 110 | 1.56e-5 | 1.50e-3 | 0.163 | — |
| periodic | 16³ | 6 / 11 / 8 | 102 | 6.41e-6 | 2.91e-5 | 1.51 | — |
| periodic | 32³ | 8 / 8 / 4 | 73 | 1.39e-5 | 3.27e-5 | 8.03 | — |
| periodic | 64³ | 12 / 9 / 4 | 38 | 2.40e-7 | 9.85e-7 | 17.7 | — |
| isolated | 8³ | 6 / 4 / 8 | 110 | 1.53e-3 | 4.45e-2 | 1.39 | 0.234 |
| isolated | 16³ | 6 / 4 / 4 | 110 | 6.46e-5 | 1.96e-3 | 2.07 | 0.461 |
| isolated | 32³ | 10 / 4 / 8 | 100 | 4.26e-6 | 1.90e-4 | 3.94 | 1.18 |
| isolated | 64³ | 14 / 5 / 8 | 76 | 1.90e-7 | 1.59e-5 | 4.78 | 2.06 |

## Time at the MG2 limits

| Grid | Periodic FMM | Periodic MG | Isolated FMM | MG multipole | MG James |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | 0.0876 | 0.154 | 0.441 | 0.176 | 0.654 |
| 16³ | 2.21 | 0.868 | 2.48 | 0.775 | 2.05 |
| 32³ | 20.9 | 5.45 | 14.1 | 4.98 | 11.9 |
| 64³ | 361 | 52.4 | 107 | 42.7 | 89.1 |

| Boundary | Grid | p / s / B | Passed | Potential L₂ | Acceleration L₂ | FMM / MG | FMM / James |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| periodic | 8³ | 6 / 13 / 8 | 110 | 1.56e-5 | 1.50e-3 | 0.569 | — |
| periodic | 16³ | 6 / 4 / 4 | 110 | 6.58e-4 | 1.09e-3 | 2.55 | — |
| periodic | 32³ | 6 / 4 / 4 | 110 | 7.00e-4 | 1.67e-3 | 3.85 | — |
| periodic | 64³ | 10 / 4 / 4 | 98 | 1.20e-4 | 4.21e-4 | 7.1 | — |
| isolated | 8³ | 6 / 4 / 8 | 110 | 1.53e-3 | 4.45e-2 | 2.72 | 0.698 |
| isolated | 16³ | 6 / 4 / 4 | 110 | 6.46e-5 | 1.96e-3 | 3.2 | 1.21 |
| isolated | 32³ | 6 / 4 / 4 | 110 | 7.06e-5 | 1.95e-3 | 2.84 | 1.19 |
| isolated | 64³ | 6 / 5 / 4 | 108 | 4.75e-5 | 1.54e-3 | 2.51 | 1.21 |

## Accuracy and memory at 64³

| Boundary | Method | Potential L₂ | Acceleration L₂ | Setup (ms) | Peak MiB | Solve (ms) | Force (ms) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| periodic | FMM default, order 4 | 2.93e-6 | 9.36e-7 | 27.2 | 18.3 | 1550 | 3.74 |
| periodic | FMM smooth, 12 / 9 / 4 | 2.40e-7 | 9.85e-7 | 27.5 | 18.5 | 1540 | 4.49 |
| periodic | Tuned for MG4 | 2.40e-7 | 9.85e-7 | 27.5 | 18.5 | 1540 | 4.32 |
| periodic | MG4 | 1.03e-6 | 2.06e-6 | 4.15 | 11.3 | 83.6 | 3.68 |
| periodic | Tuned for MG2 | 1.20e-4 | 4.21e-4 | 16.9 | 16.1 | 357 | 4.49 |
| periodic | MG2 | 8.04e-4 | 8.03e-4 | 4.57 | 11.0 | 49.4 | 2.82 |
| isolated | FMM default, order 4 | 1.07e-6 | 2.69e-5 | 25.2 | 17.9 | 805 | 3.68 |
| isolated | FMM smooth, 12 / 9 / 4 | 1.34e-8 | 6.68e-7 | 25.9 | 18.1 | 807 | 4.25 |
| isolated | Tuned for MG4 | 1.90e-7 | 1.59e-5 | 31.1 | 14.4 | 328 | 4.26 |
| isolated | MG4 | 1.63e-6 | 2.28e-5 | 4.28 | 11.2 | 65.2 | 3.68 |
| isolated | James4 | 1.64e-6 | 2.28e-5 | 19.7 | 13.9 | 158 | 3.68 |
| isolated | Tuned for MG2 | 4.75e-5 | 1.54e-3 | 7.18 | 13.1 | 103 | 4.24 |
| isolated | MG2 | 3.18e-4 | 1.65e-3 | 4.1 | 10.9 | 40.1 | 2.65 |
| isolated | James2 | 3.25e-4 | 1.64e-3 | 19 | 13.6 | 86.5 | 2.64 |

## How to select the solver

These settings are local to the CPU gravity solver. The defaults remain
degree 12, squared separation 9, four cells per leaf edge in 3D and the
usual centered gradient. Existing callers pick up the M2L acceleration
without changing their options. The 2D logarithmic solver retains its
degree, opening rule and eight-cell leaf width. Multigrid currently
requires a cube, so the accuracy comparison is 3D.

```cpp
gravity::Options const options{
    .boundary = gravity::Boundary::periodic,
    .order = 4,
    .method = gravity::Method::fmm,
    .fmm = {.degree = 12, .separation2 = 9, .leaf = 4, .smooth = true},
};
gravity::Solver solver(64, 2., options);
```

This example uses the periodic 64³ winner at the MG4 error limits.
For isolated sources use the isolated row and either `Boundary::multipole`
or `Boundary::james` with FMM. Both evaluate the same free-space kernel.
The controls are in the [C++ API](../../../include/gravity.hpp).
The existing command-line solver selection still uses the defaults.

* Degree $p$ bounds the sum of source and local ranks, including the
  highest source moment for the potential.
* For box width $w$ and center distance $r$, pairs open when
  $r^2 < s w^2$. Thus the maximum accepted $w/r$ is
  $\theta=1/\sqrt{s}$, or $\sqrt{3}\theta$ for the sum of circumsphere
  radii divided by distance. The integer $s$ also determines the direct
  image subtraction in the root Ewald term.
* A leaf has $B^3$ cells, clipped to the input width. Larger leaves
  reduce translation work but increase direct summation.

## What changed

The [profile](../profile/README.md) traced most of the original time to
M2L. The [production implementation](../../../src/gravity_fmm.cpp)
adapts CosmicTiger's independent SIMD interactions and generated Cartesian
contractions to the precomputed kernel tables here. As in
[Dehnen](https://arxiv.org/abs/1405.2255) and
[Coles and Bieri](https://arxiv.org/abs/1811.06332), the goal is to
keep independent translations in flight and remove repeated indexing.

* The compiler generates constant Green indices for each admissible
  product. Each source vector feeds up to eight target coefficients
  before the next source. The compact row table also serves the scalar
  path. At degree 12 it stores 5,794 indices, down from 28,900.
* On fully occupied periodic levels each lane updates a different
  sibling. Reflections share one Green tensor. At the two coarsest
  translated levels, periodic images of the same source are folded.
* For isolated levels and sparse unfolded periodic levels the solver
  packs active source-target pairs over reflections of each displacement.
  It scatters in order because lanes can share a target. It skips empty
  boxes by occupancy, preserving signed sources with zero total mass.
* AVX-512 uses eight doubles per packet. AVX2 uses four. Small tails,
  sparse folded levels and targets without those instruction sets keep
  a scalar path. A depth-first walk keeps only one local sibling group
  per depth and one shared packet workspace.

## Why there is a smooth-density option

The periodic test is a single Fourier mode. With the same centered
gradient as multigrid its [response](../README.md#why-the-periodic-force-ranking-changes)
is $D<1$. Projection of the acceleration error onto that mode gives
$e_g \geq 1-D-D e_\Phi$. Multigrid's slightly amplified potential lies
on this bound up to iterative error. With this gradient, matching both
limits would require reproducing its wave amplitude almost exactly.
On 64³ the original FMM was already better in acceleration while missing
the potential target.

The opt-in smooth rule uses a local quadrature correction and a six-point
centered derivative with three ghost layers. It requires 3D and order 4.
Use it for smooth, sampled volume densities with a smooth zero extension
at isolated boundaries. It changes the self and adjacent-cell weights.
Leave it off for point masses, deposited particles or discontinuous
densities without separate validation.

The [corrected Coulomb quadrature literature](https://www.sciencedirect.com/science/article/pii/S0898122105000556)
motivates correcting weights near the singularity. Here the existing
central weight removes the constant lattice error. For dimensionless
wavevector $q=h k$, the nonzero reciprocal images of $-4\pi/|q|^2$
then give the leading term

$$
-4\pi\sum_{m\ne0}
\left(\frac{4(2\pi m\cdot q)^2}{|2\pi m|^6}
      -\frac{|q|^2}{|2\pi m|^4}\right)
=-\frac{Z_3(2)}{12\pi^3}|q|^2.
$$

Cubic symmetry gives the factor $1/3$ in the angular average.
$Z_3(2)=\sum_{m\ne0}|m|^{-4}\simeq16.532316$
([Eq. A.20](https://arxiv.org/pdf/1108.0120#page=14)).
The seven-point negative Laplacian has symbol $|q|^2+O(|q|^4)$.
Add six times $Z_3(2)/(12\pi^3)$ at the origin and subtract one copy
at each axial neighbor. These weights sum to zero, respect reciprocity
and cancel the leading error for smooth densities. The remaining
$O(|q|^4)$ term carries the $h^2$ kernel scale. This sixth-order
quadrature estimate excludes FMM truncation and edge regularity effects.

For $\Delta_j=\Phi(x-jh)-\Phi(x+jh)$ the acceleration component is
$(45\Delta_1-9\Delta_2+\Delta_3)/(60h)$. Both changes use the same
density samples on the original mesh. Neither uses a fitted solution
amplitude or a correction based on the analytic field.

## Measurement and selection

The [run record](run.txt) covers the quiet measurements on December 27,
2026 (CST). The host was MrCharlie, Intel Xeon Gold 5118 with AVX-512,
GCC 13.3, C++23, double precision, `-O3 -DNDEBUG -march=native` and
`-ffp-contract=off` for gravity.cpp. The standalone [build](../build.sh)
includes FFTW and James. CPU 10 was fully occupied. Its reserved sibling
34 was 0.033% busy. The other logical CPUs averaged 0.209% busy.

The [input manifest](inputs.sha256) identifies the final verified build.
Rebuilding after a compile-time indexing simplification for Clang gave
a byte-identical MrCharlie benchmark. During integration, Box added checks
to volume and reversed copying. The gravity loops use neither operation.
The three solver objects including that header were byte-identical before
and after the header change on Sagan. To check out the exact benchmark
inputs in a scratch tree, take this revision and restore `include/box.hpp`
from `10135c0`.

Both methods receive the same [cell-centered samples](../problem.hpp) as
in the [first comparison](../README.md#what-was-measured). The cube has
length 2, mass 0.75 and G = 1. The periodic cosine wave fills the domain.
The isolated sphere has radius 0.75 and density proportional to
$(1-r^2/R^2)^6$ inside. Spherical symmetry favors multigrid's exterior
multipoles. The empty region also benefits FMM. The results apply to
these sources and this CPU.

For each grid and multigrid order, both relative L₂ errors must be
at most those of multigrid. We compare potential and the vector norm
of the three acceleration components against the continuum fields over
every physical cell. On isolated grids each error must pass against
**both** degree-four exterior multipoles and James screening. The
multigrid stopping tolerance is $10^{-10}$ for each solve. The FMM
labels `fmm2` and `fmm4` denote these two targets. Both use the same
smooth-density discretization.

1. On a shared MrCharlie host, the [sweep](../sweep.py) screened 110
   triples per problem and resolution. Degrees were 6, 8, 10, 12 and 14.
   Squared distances were 4 through 16, omitting 7 and 15 because neither
   is a sum of three integer squares. The equivalent cuts 8 and 16 are
   included. Leaf widths were 4 and 8.
2. Screening used a fresh process per configuration. At each target the
   three fastest qualifying candidates went into a combined shortlist.
   After one warm-up, the three-round median of solve plus force time
   on this shortlist selected the frozen settings. Repeated runs can
   select different near ties. This is a finite search with noisy
   preliminary rankings.
3. During a separate quiet run, each solver was constructed and warmed
   once per grid. We rotated the starting method through 6 rounds,
   batching eight solves on 8³, two on 16³ and one on larger grids.
   Each timed call includes the potential solve, ghost fill, all cell
   accelerations and a sum of squares. The first round also checks both
   errors outside the timer. Construction, density generation and I/O
   are excluded. James includes both solves and its boundary transforms.
4. The [report](../report_tuning.py) checks coverage, selection, rotation,
   both error limits, agreement with screening and force checksums.
   It reports the median of the combined time and individual medians of
   its two components. `over_mg` and `over_james` are median within-round
   ratios of FMM time to multigrid time. `smooth_over_tuned` uses the
   original FMM parameters and the same smooth rule as its numerator.
   `qualified` counts passing triples out of 110.

Setup and memory are from the independent screening processes.
`setup_ms` is one constructor observation. `peak_kib` is Linux VmHWM
after the solve and reference check, including the executable, libraries,
input, solver and working storage. The later multi-solver trials have
zero in the raw peak column because those processes share allocations.

## Reproduction

From the repository root on a reserved Linux core with an idle sibling,
GCC, Python 3, FFTW3 development files and pkg-config, run

```bash
d=benchmark/gravity_compare
b=build/gravity_tuned
bash "$d/build.sh" "$b"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
taskset -c 10 python3 "$d/sweep.py" screen "$b/tune" both > "$b/screen.csv"
taskset -c 10 python3 "$d/sweep.py" refine "$b/tune" both --screen "$b/screen.csv" > "$b/refined.csv"
taskset -c 10 python3 "$d/sweep.py" time "$b/tune" both --rounds 6 \
    --screen "$b/screen.csv" --refined "$b/refined.csv" > "$b/timed.csv"
python3 -B "$d/report_tuning.py" "$b" > "$b/results.csv"
```

To reproduce the chosen settings exactly, supply the checked-in
[screen](screen.csv) and [shortlist](refined.csv) files to the timing
command. To check the archived results, pass `"$d/tuned"` to the report.
To redraw the archived figure with Matplotlib, run `python3 "$d/plot_tuning.py"`.
The archived screening ran each boundary on a dedicated physical core,
CPU 8 for periodic and 19 for isolated, with both SMT siblings reserved.
