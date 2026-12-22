# SIMD nodal DG on MrCharlie at C = 1/7

**Vectorizing the nodal solver and flux correction across eight elements reduced median runtime from 4.229 s to 1.893 s (2.23×)** on the 64² tilted Sod problem. Both variants took 112 SSPRK3 steps. The measured errors agree to the displayed precision.

## Matched comparison

The [comparison driver](nodal_comparison.cpp) repeats the [periodic 45° Sod experiment](nodal_fct.md) through t = 0.06. The FCT variants and cubic modal LLF control all use C = Δt Σₐ maxᵢ(|vᵢ,ₐ| + cᵢ) / h = 1/7 with the last step shortened to reach the requested time. The HLLC controls retain the production timestep rules, SSPRK3 for P₂ and SSPRK(10,4) for P₃. Both cubic nodal variants use 16 values per field per element. Cubic modal DG uses 10 and quadratic modal DG uses six.

The [36 serial measurements](results/nodal_simd_mrcharlie.csv) contain six passes. Each case occupied every position once. Seconds denote median and observed range for evolution alone. Errors are quadrature-weighted L1 norms against the analytic solution on a common 4 × 4 Lobatto grid in each element.

| Solver | Grid | Steps | Stages | ρ L1 | p L1 | Median s | Range s |
|---|---:|---:|---:|---:|---:|---:|---:|
| Q₃ scalar FCT | 64² | 112 | 336 | 0.005853 | 0.004504 | 4.229 | 4.180–4.467 |
| Q₃ SIMD FCT | 64² | 112 | 336 | 0.005853 | 0.004504 | 1.893 | 1.845–1.998 |
| P₃ modal LLF | 64² | 110 | 330 | 0.013659 | 0.010837 | 1.804 | 1.775–1.944 |
| P₂ modal HLLC | 64² | 83 | 249 | 0.012676 | 0.010390 | 0.959 | 0.933–0.970 |
| P₃ modal HLLC | 64² | 19 | 190 | 0.012286 | 0.009889 | 1.016 | 1.006–1.052 |
| P₃ modal HLLC | 96² | 28 | 280 | 0.008264 | 0.006588 | 3.642 | 3.605–3.694 |

* With LLF and SSPRK3 matched, SIMD FCT used 4.9% more median time than cubic modal DG. Their timing ranges overlap. The density error fell by 57.1% and the pressure error by 58.4%. Median time per accepted stage was 12.59 ms for scalar FCT, 5.63 ms for SIMD FCT and 5.47 ms for cubic modal LLF.
* The 64² production P₂ HLLC default ran in 0.959 s. SIMD FCT took 1.97× as long and reduced density and pressure errors by 53.8% and 56.7%.
* Against 96² cubic HLLC, 64² SIMD FCT used 48.0% less time and reduced density and pressure errors by 29.2% and 31.6%. On a common 12 × 12 Gauss grid per element the corresponding errors were 0.005719 and 0.004552 for SIMD FCT versus 0.008392 and 0.006708 for 96² HLLC. The finer modal solution had a smaller interior pressure undershoot, with minimum 0.09897 versus 0.08946 for SIMD FCT. The exact minimum is 0.1.

## Implementation and validation

[SimdHydro](../include/nodal_simd.hpp) advances the FCT method. The existing [Hydro](../include/nodal_hydro.hpp) remains the scalar reference. In the spirit of [Kronbichler and Kormann's vectorization across DG cells](https://arxiv.org/abs/1711.03590), each field at a given local node is contiguous across a row of elements. The modal solver's `forEachSimd<double>` and `cell_simd` helpers handle native packs and scalar row tails. A periodic neighbor load wraps only the affected lane. The mesh needs no padded elements.

Wave speeds, the unsplit LLF predictor, the DG flux differences, the shock sensor, density bounds, positivity bisection and RK updates operate on packs. The scalar and vector implementations share the correction algorithm. Each element has independent acceptance factors, and the density stencil reads a frozen predictor. The three full grid buffers occupy 7.5 MiB in total at 64², equal to the scalar allocation. The correction fluxes and increments use temporary storage per pack. A failed stage leaves the accepted state and statistics unchanged.

A separate GCC 13 check compared all five fields at all 65,536 nodes after **every** accepted step, totaling 36,700,160 comparisons. The largest absolute discrepancy was 6.99 × 10⁻¹⁵. The largest difference in Δt was 4.34 × 10⁻¹⁹. The scalar run counted 1,727,690 limited internal faces and the SIMD run counted 1,727,594 out of 33,030,144. The count uses a strict fraction < 1 test. With implicit contraction disabled for both solvers, all field values and timesteps matched exactly, and both counted 1,724,424 limited faces. The performance runs used normal contraction.

Minimum RK stage density, raw pressure and tracer in the normal arithmetic check were 0.118978, 0.070402 and 0.290837. The largest absolute drift in mass, either momentum or total energy across the timed runs was below 10⁻¹⁶. No final sample needed the entropy fallback. The checks cover nodal positivity and sampled interior values. They give no continuous positivity guarantee.

The [20 tests](../tests/test_nodal_hydro.cpp) passed on MrCharlie in GCC 15 Release and GCC 13 ASan/UBSan builds. Tests disable implicit floating-point contraction to compare scalar and SIMD kernels with matching arithmetic. They include periodic seams, odd row lengths, a tracer spike that forces element-local rescaling and rejection of a step with one inadmissible lane.

## Reproduction

The original command requested CPU 5 via `taskset`, but the HPX worker placement was unverified. A [later comparison](nodal_ader.md) showed that `--hpx:bind=none` could put that worker on CPU 0. The commands below now use the process mask and print the binding.

Sagan compiled the comparison with GCC 13, C++23, `-O3 -DNDEBUG -march=skylake-avx512 -mprefer-vector-width=512` using the [same MrCharlie HPX and DG dependencies](nodal_comparison.md#reproduction) as the previous comparison. The operator snapshot was unchanged. MrCharlie ran a single HPX worker on a Xeon Gold 5118. The comparison executable reported eight native double lanes. Build for the execution CPU, since the normal project build uses `-march=native` for the comparison.

```sh
cmake --build build --target nodal_tests nodal_sod nodal_comparison
```

Run the resulting binaries on MrCharlie. The standalone driver uses `fct_simd` for the new solver and `fct` for the scalar implementation.

```sh
export APEX_DISABLE=1
taskset -c 5 ./nodal_tests
taskset -c 5 ./nodal_sod 4 64 fct_simd 2 0.06 0.14285714285714285
taskset -c 5 ./nodal_comparison --case=simd --repeats=6 --hpx:threads=1 --hpx:use-process-mask --hpx:print-bind
```
