# Tilted Sod at equal accuracy on MrCharlie

**SSPRK(10,4) at 79 × 79 elements matched ADER at 64 × 64 and took 15.9% less time.** The median times were 2.040 s and 2.426 s, a 1.19× speedup for SSPRK. SSPRK used 52.4% more elements but needed 18 full steps to ADER’s 58. At equal resolution SSPRK had a 2.65× speed advantage, so most of that advantage disappeared at equal accuracy.

Both solvers used Q3, HLLC, sensor-free cubic density bounds and the periodic 45° Sod problem at t = 0.06. The [ADER reference](nodal_ader_substep.md) used fixed CFL 0.28 and corrected each of two FV substeps. SSPRK used the same startup as the previous comparison, CFL 3/7 on the first step and 1.2 thereafter. Only the last step was shortened to hit the end time.

![Density and pressure errors across mesh widths and elapsed time for selected matching meshes](results/nodal_ader_rk_equal_mrcharlie.png)

## Why the first match depends on the mesh

The 79² run had 0.37% lower density error and 0.17% lower pressure error using the 12 × 12 interior Gauss rule. The denser 24 × 24 rule gave 0.81% and 0.78% lower errors. Both rules produced the same pass/fail classification at all 33 SSPRK widths. If the comparison also requires both errors at the evolved Lobatto nodes to meet the target, the first match moves to **83²**. At 79², Lobatto pressure error exceeded the target by 0.023%.

The [initialization](nodal_sod.hpp) integrates the exact area cut by each diagonal jump, but the position of the jump relative to the grid changes with resolution. Errors oscillate with width. For example, the 80² run completed in 1.840 s but missed the interior pressure target by 2.02%. The first match preserving the original jump alignment (width divisible by four) was **84²**, which took 6.7% less time than ADER. The first match with complete eight-element SIMD packs on every row was **88²**, which took 4.9% less time. The 79² run leaves seven elements per row in the scalar tail.

## Error against the exact solution

The [resolution sweep](results/nodal_ader_rk_equal_sweep_mrcharlie.csv) covers every integer width from 64 through 96. A match requires both quadrature-weighted L¹ errors at or below ADER’s on the same quadrature rule. The reference rule uses 12 × 12 interior Gauss points per element. The 24 × 24 rule independently checks the final reconstruction. The nodal Lobatto errors are included in the CSV.

| Solver and mesh | Steps | 12² density | 12² pressure | 24² density | 24² pressure | Meets both rules |
|---|---:|---:|---:|---:|---:|---|
| ADER 64² | 58 | 0.00458775 | 0.00340339 | 0.00461124 | 0.00342673 | Reference |
| SSPRK 64² | 14 | 0.00557526 | 0.00431797 | 0.00559783 | 0.00433574 | No |
| SSPRK 75² | 17 | 0.00470248 | 0.00347730 | 0.00473213 | 0.00349317 | No |
| SSPRK 76² | 17 | 0.00472876 | 0.00366245 | 0.00474703 | 0.00366701 | No |
| SSPRK 77² | 17 | 0.00498882 | 0.00368817 | 0.00499444 | 0.00368583 | No |
| SSPRK 78² | 17 | 0.00492939 | 0.00394301 | 0.00496138 | 0.00395197 | No |
| SSPRK 79² | 18 | 0.00457066 | 0.00339766 | 0.00457394 | 0.00340001 | Yes |
| SSPRK 80² | 18 | 0.00449777 | 0.00347210 | 0.00450228 | 0.00346567 | No |
| SSPRK 81² | 18 | 0.00481545 | 0.00351035 | 0.00479480 | 0.00352192 | No |
| SSPRK 82² | 18 | 0.00460615 | 0.00357780 | 0.00461849 | 0.00357815 | No |
| SSPRK 83² | 18 | 0.00439350 | 0.00329533 | 0.00439611 | 0.00328656 | Yes |
| SSPRK 84² | 19 | 0.00425682 | 0.00328795 | 0.00428043 | 0.00329508 | Yes |
| SSPRK 85² | 19 | 0.00455172 | 0.00337321 | 0.00458734 | 0.00337195 | Yes |
| SSPRK 86² | 19 | 0.00445827 | 0.00347690 | 0.00444842 | 0.00346566 | No |
| SSPRK 87² | 19 | 0.00412568 | 0.00299376 | 0.00415465 | 0.00300566 | Yes |
| SSPRK 88² | 19 | 0.00413684 | 0.00321014 | 0.00413462 | 0.00321783 | Yes |

## Single-core performance on MrCharlie

The [timing log](results/nodal_ader_rk_equal_timing_mrcharlie.csv) includes one warmup (cycle 0) and six measured runs of each case. Three forward/reverse pairs rotated the order of the eight cases. Each ran on CPU 5 of a Xeon Gold 5118 under the shared benchmark lock, with sibling 29 reserved idle. Times include all evolution work, including timestep estimation, limiting and any predictor fallbacks. They exclude initialization and error evaluation. Every timed run reproduced its corresponding nodal results at the recorded precision.

| Solver and mesh | Median s | Range s | Time / ADER | Δ density error | Δ pressure error | Minimum interior p |
|---|---:|---:|---:|---:|---:|---:|
| ADER 64² | 2.4255 | 2.4030–2.4633 | 1.000× | +0.00% | +0.00% | 0.03184 |
| SSPRK 64² | 0.9140 | 0.9057–0.9487 | 0.377× | +21.52% | +26.87% | 0.08519 |
| SSPRK 79² | 2.0403 | 2.0211–2.0899 | 0.841× | -0.37% | -0.17% | 0.08691 |
| SSPRK 80² | 1.8403 | 1.8227–1.8772 | 0.759× | -1.96% | +2.02% | 0.08519 |
| SSPRK 83² | 2.0816 | 2.0601–2.0961 | 0.858× | -4.23% | -3.18% | 0.08689 |
| SSPRK 84² | 2.2627 | 2.2377–2.3159 | 0.933× | -7.21% | -3.39% | 0.08519 |
| SSPRK 85² | 2.4047 | 2.3610–2.4854 | 0.991× | -0.79% | -0.89% | 0.08544 |
| SSPRK 88² | 2.3058 | 2.2648–2.3297 | 0.951× | -9.83% | -5.68% | 0.08519 |

Error changes use the 12 × 12 rule relative to ADER. All 34 cases finished with positive density, raw pressure and entropy tracer in the FV and corrected nodal updates and at 12 × 12 Gauss points after every completed full step. The last column reports the minimum over these post-step interior samples. This check cannot guarantee positivity everywhere in a polynomial. Maximum absolute drift in any conserved integral was 7.8e-16.

## Reproduction

The [benchmark driver](nodal_bounds_cfl.cpp) accepts an optional `--cells=N` before the sampling argument. The default width remains 64. With `sample24`, the [sampler](nodal_samples.hpp) performs the usual 12 × 12 checks and adds a 24 × 24 final-time check. Omit the sampling argument for timings. The solver and operator implementations are unchanged from the [per-substep ADER experiment](nodal_ader_substep.md). Both 64² cases reproduced the saved reference errors and counters at full CSV precision.

Build the standalone executable on Sagan with GCC 13.4, then use the same binary on MrCharlie. The SSPRK driver divides the requested full CFL by six internally. No step retries are enabled.

```sh
g++-13 -std=c++23 -O3 -DNDEBUG -Wall -Wextra -march=skylake-avx512 \
  -mprefer-vector-width=512 -Iinclude -Ibenchmark -static -s \
  benchmark/nodal_bounds_cfl.cpp -o probe

./probe cubic 0.28 0.28 ader_each 2 --cells=64 sample24
for n in $(seq 64 96)
do
    ./probe cubic 0.42857142857142855 1.2 rk10 1 --cells="$n" sample24
done
taskset -c 5 ./probe cubic 0.28 0.28 ader_each 2 --cells=64
taskset -c 5 ./probe cubic 0.42857142857142855 1.2 rk10 1 --cells=79
```
