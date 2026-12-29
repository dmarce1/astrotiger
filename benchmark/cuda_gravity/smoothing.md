# Compact periodic CUDA gravity smoother

The new path computes the colored cell and its wrapped neighbors with unsigned shifts and masks. It runs 128 threads per block. With the same field layout and arithmetic, 15 of 16 device, width and order combinations had faster median paired times in the block-size experiment. The exception was fourth order on MrCharlie at 64³.

## Two forward sweeps

Times are medians of warmed batches in microseconds. Each ratio is the median of original time divided by candidate time within a pair. A ratio above one means the candidate ran faster. Wins count faster pairs. These tests ran on December 29, 2026.

| Case | P400 old | P400 new | Ratio | Wins | 3090 old | 3090 new | Ratio | Wins |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 16³, order 2 | 16.56 | 14.30 | 1.158× | 8/8 | 11.31 | 9.37 | 1.210× | 8/8 |
| 16³, order 4 | 42.79 | 37.64 | 1.135× | 8/8 | 28.39 | 19.39 | 1.376× | 8/8 |
| 32³, order 2 | 69.02 | 58.72 | 1.175× | 8/8 | 11.01 | 10.45 | 1.052× | 7/8 |
| 32³, order 4 | 212.59 | 194.49 | 1.093× | 8/8 | 26.70 | 22.23 | 1.201× | 8/8 |
| 64³, order 2 | 904.64 | 901.44 | 1.004× | 8/8 | 25.98 | 24.06 | 1.078× | 8/8 |
| 64³, order 4 | 1953.82 | 1964.90 | 0.994× | 0/8 | 70.88 | 61.34 | 1.155× | 8/8 |
| 128³, order 2 | 8307.71 | 7820.93 | 1.062× | 8/8 | 249.86 | 246.67 | 1.014× | 7/8 |
| 128³, order 4 | 28980.86 | 28169.86 | 1.029× | 8/8 | 628.48 | 505.09 | 1.235× | 8/8 |

We measured 64, 128 and 256 threads per block. The 128-thread version won 62 of 64 pairs on the RTX 3090 and 56 of 64 on the P400. At fourth order, it beat the 256-thread version on the 3090 at every tested width by median time. A single block size keeps the launch policy simple. The P400's fourth-order 64³ result was 0.994×, with all eight ratios between 0.9931× and 0.9954× after rounding. Changing block size alone did not remove this cost.

## Production dispatch on a 64³ grid

Independent binaries used the original solver from `c14c72c9` and the final 128-thread dispatch. For two fourth-order forward sweeps, Sagan went from 70.37 to 60.93 µs (1.156×) and MrCharlie went from 1953.54 to 1967.39 µs (0.993×). This second experiment used six alternating pairs. It confirmed the P400 slowdown in all six pairs (0.9923–0.9940×), while Sagan improved in all six (1.1077–1.1630×). The 32³ fourth-order adaptive solves improved on both GPUs, with paired speed ratios of 1.063× on MrCharlie and 1.057× on Sagan.

| Case | P400 old | P400 new | Ratio | Wins | 3090 old | 3090 new | Ratio | Wins |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Adaptive V-cycle, order 2 | 3093.76 | 3064.96 | 1.009× | 6/6 | 193.80 | 185.36 | 1.045× | 6/6 |
| Symmetric V-cycle, order 2 | 3938.69 | 3905.28 | 1.008× | 6/6 | 246.42 | 237.96 | 1.036× | 6/6 |
| Adaptive solve, order 2 | 33634.45 | 33351.90 | 1.008× | 6/6 | 2452.87 | 2552.71 | 0.982× | 3/6 |
| Three fixed cycles, order 2 | 13616.52 | 13495.96 | 1.010× | 5/6 | 1167.32 | 1113.30 | 1.023× | 4/6 |
| Adaptive V-cycle, order 4 | 5512.83 | 5517.70 | 0.999× | 0/6 | 292.99 | 269.44 | 1.088× | 6/6 |
| Symmetric V-cycle, order 4 | 6479.87 | 6482.94 | 1.000× | 2/6 | 353.28 | 329.73 | 1.072× | 6/6 |
| Adaptive solve, order 4 | 58090.37 | 58222.27 | 0.998× | 0/6 | 3504.30 | 3313.88 | 1.052× | 5/6 |
| Three fixed cycles, order 4 | 21438.95 | 21450.77 | 1.001× | 4/6 | 1537.42 | 1498.54 | 0.997× | 3/6 |

CUDA events measure resident cycles. Solve times use a host clock around synchronous compact periodic calls, including transfers and convergence checks. The same solver storage is reused. The adaptive solve uses two opposite unit sources and relative tolerance 1e-10. The fixed case runs three symmetric cycles with a final convergence check. Wall times are noisier, especially on Sagan. The faster kernels do not guarantee faster end-to-end solves.

## Measurement conditions

MrCharlie used a Quadro P400 with CUDA 12.0.140, SM 6.1, GCC 8 as the CUDA host compiler and no other GPU workloads at entry. Sagan used a GeForce RTX 3090 with CUDA 13.1.115, SM 8.6, with the normal desktop and Steam active. The host process was pinned to one primary thread and its sibling reserved. Both runs used strict floating-point settings as shown below.

On Sagan the initial and final correctness preflights showed 27–36% at 420–645 MHz and 24–34% at 435–720 MHz. Device samples during the five seconds before kernel timing showed 27–40% at 435–645 MHz. A separate process sample attributed up to 53% SM utilization to Steam WebHelper. Before the final integrated timing, the device showed 27–34% at 435–540 MHz. Only GNOME, Xwayland, the ChatGPT desktop app and Steam WebHelper were observed as background graphics, with no competing compute or video engine activity. These times include the desktop load. All measured pairs, including outliers, were retained.

## Why the indexing is equivalent

For a compact periodic grid of width `n = 2^s`, the flattened cell index is `(i * n + j) * n + k`. Each coordinate occupies its own group of `s` bits. To move along an axis, keep the untouched bits and take just that axis from the displaced unsigned index. Carry and borrow at a periodic seam disappear when the other bits are restored. The outermost axis can wrap by masking the entire volume. No halo array or coordinate table is needed.

Each thread starts at `t = thread * order`. The row number `t >> s` is `i * n + j`. Since both stencil orders divide the width, its low bits supply the same color offset as `j`. Each launch covers an integral number of blocks for both orders. A width of 1024 requires 30 bits for the cell index. Small grids retain the existing single-block code, and padded, nonperiodic and larger levels keep the original general kernel. A padded periodic solve can still use the compact path on its coarse levels.

The code retains the exact neighbor-pair sums, shell order, right-hand side addition, reciprocal multiply, color schedule and kernel boundaries. It adds no device storage, memory transfers or launches. The second- and fourth-order register counts fell from 64 to 22 and 59 to 29 on the P400, and from 64 to 26 and 54 to 36 on the RTX 3090. Both versions reported zero local memory per thread.

## Verification

The [standalone check](smoothing.cu) compares every byte of the potential after each color against the original general kernel, then checks the production dispatch after two sweeps. It covers both directions, both orders, 16³ through 128³, and 256, 128 and 64 threads per specialized block. All 160 field comparisons passed on each GPU, covering 95,846,400 double values per machine.

Separately compiled solvers at the reference and candidate revisions matched in all 32 controls per GPU. These included periodic and isolated boundaries, widths 8, 16, 32 and 64, both orders, adaptive and fixed-cycle solves. Cycle counts, hexadecimal residuals and transfer counters were identical. The SHA-256 of concatenated binary fields was `9d9a784435497ac17a1993694a14a742bf60b7382b3f85a633932f3590a2d831` for all four builds. No GPU timings were collected above width 128.

## Reproduce the focused comparison

From the project root, substitute `sm_61` and a compatible host compiler for the P400. Use a dedicated device reservation. On Sagan, keep builds and intermediates on the SSD.

```sh
export TMPDIR=/var/tmp
work=$(mktemp -d "$TMPDIR/gravity_smooth.XXXXXXXX")
nvcc -std=c++17 -O3 -DNDEBUG --fmad=false -Xcompiler=-ffp-contract=off \
    -arch=sm_86 -Iinclude -Isrc benchmark/cuda_gravity/smoothing.cu \
    -o "$work/smoothing"
"$work/smoothing" --check && "$work/smoothing" --time >"$work/paired.csv"
```

The timing mode uses CUDA events for two forward sweeps. For each pair, both kernels start from identical fields and run two warmups before the measured batch. The original goes first in odd pairs and second in even pairs. Each batch contains 128, 64, 16 or 4 repetitions for widths 16, 32, 64 or 128 respectively. The general kernel always uses 256 threads. The main table uses the 128-thread candidate against the original 256-thread kernel.

The [HPGMG analysis](https://amcr.lbl.gov/wp-content/uploads/2025/11/cug19-roofline-final.pdf#page=4) compares ways of assigning colored updates to GPU threads. [NVIDIA’s stencil example](https://developer.nvidia.com/blog/finite-difference-methods-cuda-cc-part-1/) discusses periodic boundaries and memory reuse. Here the thread assignment and array layout stay fixed.
