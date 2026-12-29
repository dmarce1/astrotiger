# Fused block floating point volume kernels

This standalone experiment evaluates order 3 total-degree DG in two and three dimensions. It leaves OctoII's solver defaults unchanged. The BFP library is an optional Git submodule.

## Build and run

Use Linux with GCC 13 or newer, libstdc++ experimental SIMD, Boost.Multiprecision headers and CMake 3.20 or newer. The accelerated dot product requires AVX-512F. Other CPUs use the exact implementation for the fused path. The accuracy check expects an extended-precision `long double`.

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
| fused | BFP | BFP dot products rounded once per row |

The last two paths use the same BFP coefficients, graded index maps and quadrature tables. Both also use integer block multiplication for the square and exact exponent scaling for the factor 1/2. The flux assumes ordinary magnitudes for which the square and the subsequent exponent adjustment are representable. Fusion applies to each tensor contraction. There is still rounding between axes and at the flux.

The synthetic field has a smooth mean of order one and smaller higher modes. It repeats after 4,096 cells. RMS and peak errors use every stored output coefficient of the 4,096-cell case against a long-double DG evaluation of the original binary64 inputs. These errors describe a single kernel invocation. The experiment does not establish accumulated solution error, shock behavior or stability.

## How rounding is checked

Each row has at most four terms. The AVX-512 kernel forms signed 32-by-32-bit products. It sets the high chunk's least significant bit one position above the largest product exponent. The extra bit leaves room for four products without overflowing a signed 64-bit lane. The low chunk retains the next 32 bits. With at most 31 bits of exponent spread every product is represented exactly. Its shifted high part uses floor division, so its low part is always nonnegative, including for negative products. The four low parts need at most 34 bits in total. Each lane propagates their carry once.

When the high part still needs a right shift after cancellation, the kernel uses the peak integer magnitude to select the output exponent. A nonzero low remainder distinguishes an exact tie from a value above it. For larger exponent gaps, severe cancellation and exponent limits, the exact path aligns all products to the least significant bit using arbitrary-precision integers. Both paths round once to nearest with ties to even.

The tests check hand-derived cases and 960 seeded comparisons, verify the scalar contraction order against OctoII, and compare all fused output blocks with the exact path.

[Kohl, McCormick and Tamstorf](https://arxiv.org/abs/2307.00124) study BFP matrix-vector products with controlled intermediate precision. [De Dinechin et al., section 4.3](https://www.cl.cam.ac.uk/research/srg/han/ACS-P35/readinglist/when-floating-point-is-better-on-fpga-DINECHIN-2007.pdf#page=8) discuss exact accumulation of products. [Neal](https://arxiv.org/abs/1505.05571) uses overlapping integer chunks to defer carries. These short DG rows typically need only two chunks per SIMD lane.

## Timing protocol

All inputs start resident in the method's storage format. Each measured invocation includes reading those inputs and writing the final outputs. Initial field construction, accuracy checks and warm-ups are excluded. The storage method pays for both conversions inside the kernel. Timings rotate method order, reversing every five rounds, with an untimed call before each sample. The summary reports median nanoseconds per field per cell, quartiles and ratios of medians.
