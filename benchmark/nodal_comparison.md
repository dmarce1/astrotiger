# Tilted Sod on MrCharlie

The [comparison driver](nodal_comparison.cpp) runs the modal solver from `main` at `dcbde74` and the [nodal experiment](nodal_sod.md) at `a04d9f2` with its `8c27a6a` operator snapshot. The modal implementation is unchanged. Both methods evolve the periodic 45° tube to t = 0.06, with γ = 5/3, high state (ρ, p) = (1, 1), low state (0.125, 0.1) and zero initial velocity. The low state occupies 0.25 < (x + y) mod 1 < 0.75.

A [follow-up comparison](nodal_fct.md) includes a posteriori flux correction, an element CFL sweep and new timings of the original controls.

## Equal meshes

All entries use 64 × 64 elements. Errors are weighted discrete L1 norms against the exact solution at the same 4 × 4 Lobatto points per element as the original nodal benchmark. Pressure minima are over that same set at the final time. Times are the medians of three interleaved measurements of the full evolution, excluding setup, initialization, initial limiting and final diagnostics.

| Solver | Values per field per element | ρ L1 | p L1 | Min p | Steps | Stages | Median s | Range s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Modal P₂, HLLC, production default | 6 | 0.012676 | 0.010390 | 0.08921 | 83 | 249 | 0.942 | 0.940–0.961 |
| Modal P₃, HLLC | 10 | 0.012286 | 0.009889 | 0.09305 | 19 | 190 | 1.035 | 1.004–1.079 |
| Modal P₃, LLF, SSPRK3 | 10 | 0.013659 | 0.010836 | 0.08752 | 110 | 330 | 1.759 | 1.758–1.791 |
| Nodal Q₂, sensor | 9 | 0.011298 | 0.009358 | 0.09384 | 235 | 705 | 3.108 | 3.084–3.118 |
| Nodal Q₃, strict | 16 | 0.006739 | 0.005268 | 0.09398 | 472 | 1,416 | 10.719 | 10.714–10.776 |
| Nodal Q₃, sensor | 16 | 0.006542 | 0.004994 | 0.09550 | 477 | 1,431 | 11.420 | 11.306–12.607 |

The cubic nodal sensor reduced density error by 48.4% and pressure error by 51.9% against the production default. Its 12.13× runtime ratio factors into 5.75× as many stages and 2.11× as much elapsed time per stage (7.98 versus 3.78 ms, amortized). With both cubic methods using LLF and SSPRK3, the ratio is 6.49×, comprising 4.34× as many stages and 1.50× as much time per stage. This comparison still includes different bases, storage, vectorization, time-step restrictions and tracer treatment. It cannot isolate the cost of the limiter alone.

### Interior check

Evaluating the reconstructed polynomials at a common 12 × 12 Gauss–Legendre grid per element gave ρ and p errors of 0.012569 and 0.010465 for the production default, 0.012167 and 0.009976 for cubic modal HLLC, and 0.006439 and 0.005109 for the cubic nodal sensor. The ordering in integrated error survives. The interior minimum pressure was 0.08593 for the sensor and 0.09579 for cubic modal HLLC. The true minimum is 0.1. Neither sampling rule locates the continuous minimum in general.

## Comparable numbers of unknowns

At 64², nodal Q₃ carries 65,536 unknowns per field. Modal P₂ on 104² carries 64,896 and modal P₃ on 80² carries 64,000. These counts describe the physical solution alone. Time integration and temporary storage differ.

| Solver | ρ L1 | p L1 | Min p | Median s | Range s |
|---|---:|---:|---:|---:|---:|
| Modal P₂, 104² | 0.008125 | 0.006685 | 0.09316 | 4.431 | 4.415–4.443 |
| Modal P₃, 80² | 0.010019 | 0.008357 | 0.04123 | 1.992 | 1.985–2.017 |
| Nodal Q₃ sensor, 64² | 0.006542 | 0.004994 | 0.09550 | 11.420 | 11.306–12.607 |

At nearly equal counts the sensor reduced the errors by 19.5% and 25.3% against P₂ for 2.58× the time. The unusually low 80² P₃ pressure was reproducible with both sampling rules. Its interior minimum was 0.04410. Pointwise undershoot varies with grid alignment and refinement.

## Similar runtimes

The first refined-grid runs showed substantial timing variation. The 128² P₃ case took 9.72–21.20 s and the 136² P₂ case took 12.09–24.58 s. We therefore ran a second comparison, alternating the modal and nodal cases in three passes. The table uses only that follow-up batch. All timings, including the slower ones, are in the CSV. Ranges are the shortest and longest observed wall times in each batch.

| Solver | Values per field | ρ L1 | p L1 | Min p | Median s | Range s |
|---|---:|---:|---:|---:|---:|---:|
| Modal P₂, 120² | 86,400 | 0.007169 | 0.005641 | 0.06541 | 7.437 | 7.390–7.496 |
| Modal P₃, 120² | 144,000 | 0.006866 | 0.005342 | 0.06164 | 7.590 | 7.501–7.665 |
| Modal P₃, 128² | 163,840 | 0.006346 | 0.004923 | 0.09811 | 10.522 | 10.458–11.793 |
| Nodal Q₃ sensor, 64² | 65,536 | 0.006542 | 0.004994 | 0.09550 | 11.829 | 11.804–13.218 |
| Modal P₂, 136² | 110,976 | 0.006398 | 0.005123 | 0.08328 | 12.083 | 11.948–12.118 |

The 128² P₃ run was 11% faster by median time in the follow-up. It had 3.0% less density error and 1.4% less pressure error than the 64² nodal sensor, with 2.5× as many solution values. On the interior grid the same errors were 0.006400 and 0.005010 for P₃ versus 0.006439 and 0.005109 for the sensor. The measured timing spread on this shared host warrants treating the two costs as comparable. The 136² production-order scheme also nearly matches the sensor in time and integrated errors but has a larger pressure undershoot.

## Implementation and checks

* The [current modal solver](../include/hyper_subgrid.hpp) uses a total-degree Legendre expansion, directional characteristic moment limiting, Bernstein positivity bounds and entropy tracer synchronization. The default [hydro driver](../src/hydro_run.cpp) uses order 3, HLLC and SSPRK(3,3). The order-4 variant uses SSPRK(10,4). The LLF control retains the modal limiter and uses SSPRK(3,3).
* The nodal solver uses the same equation of state, LLF, SSPRK(3,3), and a tensor-product polynomial. It transports the entropy tracer conservatively without synchronization. Each solver uses its own time-step rule. Modal uses the normal `advanceHydro` with the native RK CFL coefficient. Nodal uses 0.8 times its subcell bound. The production modal solver vectorizes across cells. The nodal solver uses scalar line sweeps.
* The comparison uses the same unshifted diaphragm and exact cut fractions as the [original tilted tube](nodal_sod.md). For modal initialization, directly project the discontinuity onto the retained Legendre modes. Every cut bisects the reference square along ξ + η = 0. If A is below the cut and B above, the mean is (A+B)/2. The x and y coefficients are (B−A)/2. The two mixed cubic coefficients are (A−B)/2. All remaining nonconstant coefficients vanish. This avoids bias from evaluating a jump at Gauss nodes. Apply the production limiter, then verify that every conserved element average agrees with its exact initial average to 10⁻¹² in every run. Nodal initialization uses the original implementation of the weighted subcell averages.
* Reconstruct both solutions in a common tensor Legendre basis outside the timed region. Compare point values of density and recovered pressure to the analytic ideal-gas solution with γ = 5/3. L1 is a weighted sum of absolute differences with unit domain volume. Pressure is recovered after interpolating conserved variables. The drift column checks the maximum absolute change in the integrals of density, both momenta and total energy. The tracer is excluded because the production solver resynchronizes it. Every final diagnostic sample used the resolved energy branch. Maximum drift was below 1.6 × 10⁻¹⁶ throughout the 45 successful measurements.

## Reproduction

The original command requested CPU 5 via `taskset`, but the HPX worker placement was unverified. A [later comparison](nodal_ader.md) showed that `--hpx:bind=none` could put that worker on CPU 0. The commands below now use the process mask and print the binding.

The [raw measurements](results/nodal_comparison_mrcharlie.csv) retain batch and execution order. Sagan compiled the binaries using GCC 13, C++23, `-O3 -DNDEBUG -march=skylake-avx512` and MrCharlie’s HPX 2.0 headers and libraries. The DG translation units used `-ffp-contract=off` and the project’s GCC 13 inlining setting. We ran one HPX worker on MrCharlie, a Xeon Gold 5118. No output or diagnostics are included in the evolution timer. The same executable runs both algorithms within a batch.

The target below uses the project's normal host toolchain. For cross-machine builds, target the execution CPU consistently in all translation units and link against its HPX installation. Standard project CMake flags include `-march=native`.

```sh
cmake --build build --target nodal_comparison
```

On the test machine, run each batch from the binary directory.

```sh
export APEX_DISABLE=1
taskset -c 5 ./nodal_comparison --hpx:threads=1 --hpx:use-process-mask --hpx:print-bind --case=base --repeats=3
taskset -c 5 ./nodal_comparison --hpx:threads=1 --hpx:use-process-mask --hpx:print-bind --case=refined --repeats=3
```

The follow-up batch uses separate invocations of the same driver. Pass each method name from the paired batch of the CSV in the recorded order via `--case=NAME` with the same affinity and HPX flags. Omitting `--case` runs all configurations, including the later `flux` and `boundary` batches. The earlier batches were built before the additional widths were registered. The numerical routines are identical.
