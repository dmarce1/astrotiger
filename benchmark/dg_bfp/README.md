# Fused block floating point volume kernels

This standalone experiment evaluates order 3 total-degree DG in two and three dimensions. It leaves OctoII's solver defaults unchanged. The BFP library is an optional Git submodule.

## Build and run

Use Linux with GCC 13 or newer, libstdc++ experimental SIMD, Boost.Multiprecision headers and CMake 3.20 or newer. The accelerated dot product requires AVX-512F. Other CPUs use the exact implementation for both fused paths. The accuracy check expects an extended-precision `long double`.

From the OctoII root, after reserving a physical core and its sibling, set `cpu` to the logical CPU on which to run.

```sh
git submodule update --init -- third_party/bfp
export TMPDIR=/var/tmp
build=$(mktemp -d /var/tmp/octoII_dg_bfp.XXXXXXXX)
cmake -S benchmark/dg_bfp -B "$build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$build" -j1
ctest --test-dir "$build" --output-on-failure
taskset -c "$cpu" "$build/dg_bfp" > "$build/accuracy.csv"
taskset -c "$cpu" "$build/dg_bfp" --time > "$build/timings.csv"
python3 benchmark/dg_bfp/summarize.py "$build/accuracy.csv" "$build/timings.csv"
```

## What the experiment measures

Each cell supplies 6 modes in 2D or 10 in 3D. Gauss–Lobatto synthesis yields 16 or 64 nodal values. The kernel applies the scalar flux u²/2, then projects its weak derivative along axis 0 to 3 or 4 output coefficients. The BFP paths group the same mode across 32 adjacent cells. The arrays occupy 132 bytes per block, compared with 128 for float and 256 for double.

| CSV method | Field storage | Arithmetic |
|---|---|---|
| float | float | OctoII native float SIMD |
| double | double | OctoII native double SIMD |
| storage | BFP | Unpack, native double SIMD, repack |
| separate | BFP | BFP products and sums rounded separately |
| fused | BFP | Original fused dot products rounded once per row |
| optimized | BFP | Paired synthesis with unit-weight shortcuts and direct output writes |

The last three paths use the same BFP coefficients, graded index maps and quadrature tables. All three use integer block multiplication for the square and exact exponent scaling for the factor 1/2. The flux assumes ordinary magnitudes for which the square and the subsequent exponent adjustment are representable. Fusion applies to each tensor contraction. There is still rounding between axes and at the flux.

The synthetic field has a smooth mean of order one and smaller higher modes. It repeats after 4,096 cells. RMS and peak errors use every stored output coefficient of the 4,096-cell case against a long-double DG evaluation of the original binary64 inputs. These errors describe a single kernel invocation. The experiment does not establish accumulated solution error, shock behavior or stability.

## Optimized rows

[Kronbichler and Kormann](https://arxiv.org/abs/1711.03590) exploit even–odd symmetry in one-dimensional DG kernels. Here the order-3 Legendre basis has even constant and quadratic terms and an odd linear term. Each pair of mirrored Lobatto nodes shares its input loads, exponent bounds and products. The two sums differ by the sign of the linear term. Each result selects its own peak and exponent and rounds separately.

At the endpoints all weights are ±1. When the exponent spread is at most 30, the kernel aligns the mantissas with shifts and adds or subtracts them as signed integers. Three terms of magnitude at most (2³¹ − 1) × 2³⁰ fit in a signed 64-bit lane. The interior pair also uses a shift for the constant term. Its other products retain the two chunks described below. An arithmetic right shift on the signed low sum propagates either carry or borrow.

The AVX-512 synthesis and projection routines write directly to distinct destination blocks. This avoids the temporary block return that GCC previously compiled into two short stores and a wider reload, a [store forwarding hazard described by Intel](https://cdrdv2-public.intel.com/671488/248966-Software-Optimization-Manual-V1-048.pdf#page=809). The projection rows keep individual scale bounds because their coefficients differ. If the alignment or output scale cannot be represented by a fast path, the exact implementation supplies that row.

## How rounding is checked

Each row has at most four terms. The AVX-512 kernel forms signed 32-by-32-bit products. It sets the high chunk's least significant bit one position above the largest product exponent. The extra bit leaves room for four products without overflowing a signed 64-bit lane. The low chunk retains the next 32 bits. With at most 31 bits of exponent spread every product is represented exactly. Its shifted high part uses floor division, so its low part is always nonnegative, including for negative products. The four low parts need at most 34 bits in total. Each lane propagates their carry once.

When the high part still needs a right shift after cancellation, the kernel uses the peak integer magnitude to select the output exponent. A nonzero low remainder distinguishes an exact tie from a value above it. For larger exponent gaps, severe cancellation and exponent limits, the exact path aligns all products to the least significant bit using arbitrary-precision integers. Both paths round once to nearest with ties to even.

The tests cover hand-derived cases, 960 seeded original dots, 1,280 seeded pairs of mirrored rows and 320 seeded direct projections. They verify scalar contraction order against OctoII and compare every output mantissa and exponent of both fused methods with the exact path.

[Kohl, McCormick and Tamstorf](https://arxiv.org/abs/2307.00124) study BFP matrix-vector products with controlled intermediate precision. [De Dinechin et al., section 4.3](https://www.cl.cam.ac.uk/research/srg/han/ACS-P35/readinglist/when-floating-point-is-better-on-fpga-DINECHIN-2007.pdf#page=8) discuss exact accumulation of products. [Neal](https://arxiv.org/abs/1505.05571) uses overlapping integer chunks to defer carries. These short DG rows typically need only two chunks per SIMD lane.

## Timing protocol

All inputs start resident in the method's storage format. Each measured invocation includes reading those inputs and writing the final outputs. Initial field construction, accuracy checks and warm-ups are excluded. The storage method pays for both conversions inside the kernel. Timings rotate method order, reversing every six rounds, with at least 3 ms of warm-up before each sample. The timed batch repeats the same number of invocations as that warm-up. This reduces the sensitivity of short samples to the preceding method's [AVX frequency state](https://arxiv.org/abs/1901.04982). There are 24 rounds at 4,096 cells and 12 at both 64 and 65,536 cells. The summary reports median nanoseconds per field per cell, quartiles and ratios of medians. Values below one in the time_over_fused column indicate a faster method.
