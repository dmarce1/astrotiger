# Fused block floating point volume kernels

This standalone experiment evaluates order 3 total-degree DG in two and three dimensions. It leaves OctoII's solver defaults unchanged. The benchmark links OctoII’s [header-only BFP library](../../bfp/README.md).

## Build and run

Use Linux with GCC 13 or newer, libstdc++ experimental SIMD, Boost.Multiprecision headers and CMake 3.20 or newer. The accelerated dot product requires AVX-512F. Other CPUs use the exact implementation for all fused paths. The accuracy check expects an extended-precision `long double`.

From the OctoII root, after reserving a physical core and its sibling, set `cpu` to the logical CPU on which to run.

```sh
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
| guarded | BFP | Optimized plus a specialized square, verified synthesis shifts and mirrored projection |
| specialized | BFP | Guarded with inline fixed shifts and equal-exponent projection |
| streamed | BFP | Reused slices, deferred magnitude correction and paired flux projection |

The last six paths use the same BFP coefficients, graded index maps and quadrature tables. All six use integer block multiplication for the square and exact exponent scaling for the factor 1/2. The flux assumes ordinary magnitudes for which the square and the subsequent exponent adjustment are representable. Fusion applies to each tensor contraction. There is still rounding between axes and at the flux.

The synthetic field has a smooth mean of order one and smaller higher modes. It repeats after 4,096 cells. RMS and peak errors use every stored output coefficient of the 4,096-cell case against a long-double DG evaluation of the original binary64 inputs. These errors describe a single kernel invocation. The experiment does not establish accumulated solution error, shock behavior or stability.

## Optimized rows

[Kronbichler and Kormann](https://arxiv.org/abs/1711.03590) exploit even–odd symmetry in one-dimensional DG kernels. Here the order-3 Legendre basis has even constant and quadratic terms and an odd linear term. Each pair of mirrored Lobatto nodes shares its input loads, exponent bounds and products. The two sums differ by the sign of the linear term. Each result selects its own peak and exponent and rounds separately.

At the endpoints all weights are ±1. When the exponent spread is at most 30, the kernel aligns the mantissas with shifts and adds or subtracts them as signed integers. Three terms of magnitude at most (2³¹ − 1) × 2³⁰ fit in a signed 64-bit lane. The interior pair also uses a shift for the constant term. Its other products retain the two chunks described below. An arithmetic right shift on the signed low sum propagates either carry or borrow.

The AVX-512 synthesis and projection routines write directly to distinct destination blocks. This avoids the temporary block return that GCC previously compiled into two short stores and a wider reload, a [store forwarding hazard described by Intel](https://cdrdv2-public.intel.com/671488/248966-Software-Optimization-Manual-V1-048.pdf#page=809). The projection rows keep individual scale bounds because their coefficients differ. If the alignment or output scale cannot be represented by a fast path, the exact implementation supplies that row.

## Guarded kernels

The guarded method retains the optimized method for comparison. All three changes preserve the original block format and round at the same points.

* **Square and halve.** A normalized input has peak magnitude between 2³⁰ and 2³¹ − 1. The square needs a shift of 30 or 31. The first input magnitude whose square reaches the upper rounding threshold (2³² − 1) × 2²⁹ is 1,518,500,250. A vector comparison on the original mantissas selects the shift. No horizontal reduction of the squares is needed. A shift-30 halfway case would require a square with 29 trailing zero bits. For a shift-31 tie the square is 2³⁰ times an odd square, so the truncated quotient is even. Thus adding half a unit minus one and shifting implements nearest-even rounding in both cases. Zero, small peaks and exponent limits use the library path. We found no close precedent for this exact square shortcut.
* **Synthesis.** [Kohl et al., section 6](https://arxiv.org/pdf/2307.00124#page=15) investigate predicting a result scale to skip normalization. Here each node verifies its own prediction. The constant mode suggests shift 30 at the endpoints and 29 in the interior given the alignment bases. With T(s) = (2³² − 1) × 2^(s−1), the proposed shift s is exact if any lane reaches T(s−1) and no lane reaches T(s). The thresholds include ties that carry into the next exponent. On failure the ordinary peak reduction reuses the same sums.
* **Projection.** Extend the even–odd symmetry to the mirrored pairs (0, 3) and (1, 2). When the product exponents agree, add the two signed 64-bit products before splitting them into high and low chunks. Their sum fits because 2 × (2³¹ − 1)² < 2⁶³. This keeps the independently quantized weights and avoids overflowing a signed 32-bit sum of inputs. Each unmatched pair aligns its products individually.

## Specialized kernels

The specialized method preserves the guarded baseline. Its fixed-shift writer rounds in registers with an immediate arithmetic shift. It uses the same threshold checks as the guarded method for synthesis (30 at endpoints, 29 at interior points). An unsuccessful prediction uses the full peak reduction. Both paths check the exponent range before storing anything.

When the four projection inputs share exponent e, symmetry and powers of two in the individually quantized weights allow the following exact sums. Define P = x₀ + x₃, Q = x₁ + x₂, U = x₃ − x₀ and V = x₂ − x₁ for integer mantissas x. The four rows are specific to this quadrature. Compile-time checks compare their weights against the DG matrices.

| Row | Sum | Scale | Predicted shift |
|---|---|---|---|
| Analysis even | 1431655765 P / 4 + 1789569707 Q | 2^(e−32) | 32 |
| Analysis odd | 268435456 U + 600239927 V | 2^(e−30) | 26 or 25 |
| Derivative even | P + 5 Q | 2^(e−2) | Full reduction |
| Derivative odd | 335544320 U + 750299909 V | 2^(e−28) | Full reduction |

The implementation widens before summing or takes pairs of products to accommodate 33-bit inputs to the formulas. The three integer sums have magnitude at most 2171688458 × (2³¹ − 1). For even analysis the integer part has magnitude at most 2⁶³ − 3 × 2³⁰. The two fractional bits are retained through peak selection and rounding. The extra bit of precision relative to the guarded base changes its common shift from 31 to 32. For unequal exponents the existing mirrored projection handles the entire row. The derivative uses the original independently quantized coefficients.

These optimizations combine the even–odd and scale prediction ideas cited above with fixed-point accumulation. We found no direct precedent for these four quantized DG rows.

## Streamed kernels

The streamed method keeps the specialized method as its baseline. It uses three changes together.

* **Stream one line.** Expand the final axis into four nodal blocks, round each square and project immediately. Contract the next axis after all four children return. A child reads its entire modal input before writing its shorter result into the same slice. Scratch is initialized once per field traversal and reused across 32-cell groups. The 3D nodal buffer shrinks from 64 to four blocks (8,448 to 528 bytes). The complete 3D slice storage including the two outer axes is (6 + 3 + 1) × 4 × 132 = 5,280 bytes. This excludes function frames, inputs and outputs.
* **Bound the peak.** Let h be the signed high word after carry and let A = max |h|. For a negative value with a nonzero fraction, the floored magnitude is |h| − 1. Thus the exact floored peak lies between A − 1 and A. A strict lower test T(s−1) < A and the usual A < T(s) certify the shift before correcting any negative lane. Otherwise compute the corrected peak. Both paths keep the fractional bits for nearest-even rounding.
* **Project both rows.** The rounded flux is nonnegative. With equal exponents, each pair sum fits an unsigned 32-bit integer and each difference fits a signed 32-bit integer. Share the four input loads and exponent checks, then use widening products and the two analysis formulas above. The even row preserves the low two bits of the outer product. Its peak needs no sign correction. Each output rounds independently. Unequal exponents use the mirrored projection.

These changes build on the DG symmetry and normalization work cited above. We found no direct precedent for this exact signed threshold check or joint integer flux projection.

## How rounding is checked

Each row has at most four terms. The AVX-512 kernel forms signed 32-by-32-bit products. It sets the high chunk's least significant bit one position above the largest product exponent. The extra bit leaves room for four products without overflowing a signed 64-bit lane. The low chunk retains the next 32 bits. With at most 31 bits of exponent spread every product is represented exactly. Its shifted high part uses floor division, so its low part is always nonnegative, including for negative products. The four low parts need at most 34 bits in total. Each lane propagates their carry once.

When the high part still needs a right shift after cancellation, the kernel uses the peak integer magnitude to select the output exponent. A nonzero low remainder distinguishes an exact tie from a value above it. For larger exponent gaps, severe cancellation and exponent limits, the exact path aligns all products to the least significant bit using arbitrary-precision integers. Both paths round once to nearest with ties to even.

The tests cover hand-derived cases, 960 seeded original dots, 1,280 seeded pairs of mirrored rows, 320 seeded direct projections, 1,280 seeded specialized projections and 512 seeded squares. Additional cases cover shift and square thresholds, the half tie, mixed matched and unmatched pairs, cancellation and exponent boundaries. Streamed tests add 320 seeded pairs of flux rows, 64 in-place volumes with reused scratch and signed threshold cases with fractional remainders. They verify scalar contraction order against OctoII and compare every output mantissa and exponent of all fused methods with the exact path.

[Kohl, McCormick and Tamstorf](https://arxiv.org/abs/2307.00124) study BFP matrix-vector products with controlled intermediate precision. [De Dinechin et al., section 4.3](https://www.cl.cam.ac.uk/research/srg/han/ACS-P35/readinglist/when-floating-point-is-better-on-fpga-DINECHIN-2007.pdf#page=8) discuss exact accumulation of products. [Neal](https://arxiv.org/abs/1505.05571) uses overlapping integer chunks to defer carries. These short DG rows typically need only two chunks per SIMD lane.

## Paired double unpacking

The separate storage comparison ports [BFP's two-block loop](../../bfp/bench/cpu_field.hpp) to the DG volume kernel. The imported headers from 98a5e133 are identical to those at 87bab9f3. [The upstream results](../../bfp/docs/unpack/README.md) measure conversion alone. Unrolling can expose independent memory operations and increase register pressure, as described in [MIT-LCS-TR-938](https://publications.csail.mit.edu/lcs/pubs/pdf/MIT-LCS-TR-938.pdf#page=2). Here both timings include unpacking, native double SIMD, and output packing.

The original `storage` control unpacks one block per mode. The `storage_pair` path reads two adjacent blocks of the same mode into separate halves of a 64-double row. Each load uses the stored exponent of that block. The second block reuses the output scratch only after the first is packed. A final unpaired block uses the one-block code. Decoded input scratch grows from 1,536 to 3,072 bytes in 2D and from 2,560 to 5,120 bytes in 3D. Output scratch is unchanged. The integer methods and the default nine-method timing run are unchanged.

After building as above, run the focused comparison on a reserved core.

```sh
taskset -c "$cpu" "$build/dg_bfp" --check-storage
for run in 1 2 3; do
    taskset -c "$cpu" "$build/dg_bfp" --time-storage > "$build/storage$run.csv"
done
python3 benchmark/dg_bfp/summarize_storage.py "$build"/storage[123].csv
```

The storage test compares every output mantissa and exponent for 0, 1, 2, 3, 4, 5, 7, 31, 127, 128, 129 and 2,048 blocks. It repeats the check with alternating signs, widely separated exponents and zero blocks. The unit of a tail is a complete 32-cell block. The benchmark runs both methods on the same arrays and alternates which runs first each round. Each sample uses the warm-up and batch protocol below. The 32- and 96-cell cases exercise the tail alone and after a pair. Each pass includes 36 pairs at 4,096 cells and 24 at every other size. The summary pools samples across the supplied files. A positive change_pct means the paired version took more time. The paired median change uses the individual same-round ratios.

## Timing protocol

All inputs start resident in the method's storage format. Each measured invocation includes reading those inputs and writing the final outputs. Initial field construction, accuracy checks and warm-ups are excluded. The storage method pays for both conversions inside the kernel. Timings rotate method order, reversing every nine rounds, with at least 3 ms of warm-up before each sample. The timed batch repeats the same number of invocations as that warm-up. This reduces the sensitivity of short samples to the preceding method's [AVX frequency state](https://arxiv.org/abs/1901.04982). There are 36 rounds at 4,096 cells and 18 at both 64 and 65,536 cells. The summary reports median nanoseconds per field per cell, quartiles and ratios of medians. The time_over_fused, time_over_optimized, time_over_guarded and time_over_specialized columns divide each median by the corresponding baseline. Values below one indicate a faster method.
