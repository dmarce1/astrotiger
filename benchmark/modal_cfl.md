# Modal HLLC SSPRK(10,4) on tilted Sod

**For this test I would use fixed CFL 2.60 with the optional pressure bound.** It took six steps and 0.328 s on MrCharlie. Compared with the native modal run at 6/7, it took 67.0% less time and reduced the density and pressure errors by 1.3% and 3.5%. Nodal DG at 3/7 → 1.20 took 0.748 s and gave about half the error. The largest fixed pressure-bounded CFL, 6.143711, cut the step count to two but increased pressure error by a factor of 3.44 relative to 2.60.

## What remained positive

The [3,480 distinct modal runs](results/modal_cfl_sweep_mrcharlie.csv) used the periodic 45° Sod tube with γ = 5/3, 64² elements and final time 0.06. Full-step CFL is C = Δt Σₐ maxᵢ(|vᵢ,ₐ| + cᵢ) / h, using each solver’s own wave speeds at the start of the step. The production cubic modal scheme uses C = 6/7. All sweep cases used [the same initialization and step routine](modal_sod.hpp) with **no retry or timestep halving**. An arrow gives the first step followed by the target for all subsequent steps, subject to the final-time cutoff.

**Native modal P₃.** The [characteristic moment limiter](../include/hyper_subgrid.hpp) bounds density, total energy and tracer τ. The [equation of state](../include/euler_state.hpp) recovers pressure from τ when the thermal residual falls to 0.001 E or below. At 6/7, stage 2 of the first step already had a negative raw pressure at a Lobatto point. The minimum over the run was −0.013596, although the minimum raw pressure of the means was 0.099909. The final solution had positive pressure without recovery. Final diagnostics alone missed the intermediate failures.

All 576 native runs that reached the end used recovery at some stage, and 50 had nonpositive raw pressure in a cell mean. The other 706 attempts stopped on an invalid average. The fixed sweep included 0.10, 0.15, 0.20, 0.25 and the usual 6/7. No tested fixed or two-level schedule passed the strict raw pressure test. With recovery, 3.258017 passed, 3.258018 failed at stage 5 of step 1, and some larger values passed again. At 3.258017 the minimum raw pressure was −13.33.

**Pressure-bounded modal P₃.** The optional [benchmark policy](modal_sod.hpp) leaves the production default unchanged. It enforces a slightly stronger condition than raw positivity, keeping each state above the recovery threshold. For positive density, g(U) = E − |m|²/(2ρ) − 0.001 E is concave. [Zhang and Shu, Eq. (1.3)](https://www.math.purdue.edu/~zhan1966/research/paper/euler.pdf#page=3) use concavity of Euler pressure to limit toward the conserved mean. [Hajduk et al., p. 5](https://www.mathematik.tu-dortmund.de/papers/HajdukKuzminKolevTomovTomasShadid2019.pdf#page=5) describe the nonnegative Bernstein basis whose functions sum to one. I combined these properties for the modal test. After the native bound, let b be the minimum of g over the 16 matched Bernstein control states and a = g(mean). Reject a nonpositive a. When b falls below δ = √ε a, multiply all nonconstant modes by the additional factor (a−δ)/(a−b). This preserves the mean. Concavity bounds g throughout the polynomial at that limited stage, up to roundoff. This spatial argument does not ensure the next stage has an admissible mean.

The [probe](modal_cfl.cpp) checked means and the modal solver’s 5 × 5 Lobatto grid at initialization, all ten limited stage states and each completed step. I repeated all 2,198 bounded trials with an additional check of every final set of 4 × 4 Bernstein control states, including τ after synchronization. All 1,290 successful runs needed zero pressure recoveries. The smallest control density, raw pressure and τ across those runs were 6.08 × 10⁻⁹, 4.21 × 10⁻⁹ and 0.1235. Of the failures, 701 failed the native average test and 207 failed the additional mean bound.

| Modal policy | First step | Highest sampled target reached | Steps | Nearby target that failed | Failure |
|---|---|---:|---:|---:|---|
| Native with recovery | Fixed | 6.157280 | 3 | 6.157281 | Step 1 average |
| Native with recovery | 3/7 | 8.5730 | 3 | 8.5731 | Step 2 average |
| Native with recovery | 0.553 | 8.4684 | 3 | 8.4685 | Step 2 average |
| Pressure bound | Fixed | 6.143711 | 2 | 6.143712 | Step 1 mean pressure bound |
| Pressure bound | 3/7 | 8.3241 | 3 | 8.3242 | Step 2 mean pressure bound |
| Pressure bound | 0.553 | 8.5612 | 3 | 8.5613 | Step 2 average |

All listed nearby failures occurred in the final combination of the indicated step. These are empirical limits on selected schedules. The passes above the first native failure show why a single binary search would be misleading. The sweep also varied the first step independently. A pressure-bounded first step of 4.75986 followed by a requested 32 reached **22.95327** on the second and final step. The step-start wave speed had increased sharply. This is a single large step on a short run and gives no evidence for sustained operation at that CFL. The largest sampled fixed-CFL run also took just two steps.

In the CSV, `strict=0` permits the native pressure recovery and `strict=1` enables the pressure bound. `pass` refers to the selected policy. The raw pressure columns use (γ−1)(E−|m|²/(2ρ)). Stage 11 denotes the final combination. A failure row records completed steps and time before the failed attempt. Its minima cover states that could be inspected and its peak CFL includes the attempt. The recovery counts are sample counts in the probe. They include repeated visits to the same point. The unused native Bernstein columns are blank. The sweep table rounds results to 12 significant digits and retains the requested CFL values for replay.

## Accuracy and performance on MrCharlie

Both cubic solvers use HLLC at element faces and SSPRK(10,4). Native and bounded modal P₃ store 10 coefficients per field per element. SIMD nodal Q₃ uses 16 values with a posteriori subcell flux correction and LLF for its internal low-order reference. Its [positivity sweep](nodal_rk10_cfl.md) tested raw stage and predictor pressure, with separate interior samples after completed steps. The comparison below reran the nodal cases on the same CPU. Accuracy and timing are at equal mesh size.

The [timing driver](nodal_comparison.cpp) checks the initial cut-cell means to 10⁻¹². The errors are quadrature-weighted absolute L1 differences against the exact solution at t = 0.06, using the same 4 × 4 Lobatto and 12 × 12 Gauss points for both methods. All final diagnostic samples used the thermal residual. The largest absolute change in an integral of density, either momentum or total energy was 8.844e-17.

The [256 timing records](results/modal_cfl_timing_mrcharlie.csv) cover 16 interleaved passes. Every case occupied every position once. The timer includes limiting, wave speed estimates and evolution, excluding initialization, diagnostics and output. The additional pressure bound is inside the timer for bounded cases. The 6/7 control uses the normal modal stepper. The no-retry probe independently completed the same 19 steps. HPX reported the worker on physical CPU 5, confirmed by the OS.

| Method | Full-step CFL | Steps | Lobatto ρ | Lobatto p | Gauss ρ | Gauss p | Median s | Range s |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Native | 6/7 | 19 | 0.012286 | 0.009889 | 0.012167 | 0.009976 | 0.993 | 0.982–1.287 |
| Native | 2.60 | 6 | 0.011771 | 0.009275 | 0.011716 | 0.009391 | 0.314 | 0.310–0.334 |
| Native | 3.258017 | 5 | 0.013773 | 0.011606 | 0.013705 | 0.011706 | 0.261 | 0.259–0.282 |
| Native | 6.15728 | 3 | 0.029454 | 0.029413 | 0.029271 | 0.029039 | 0.158 | 0.157–0.176 |
| Native | 3/7 → 1.20 | 14 | 0.012184 | 0.009782 | 0.012079 | 0.009872 | 0.734 | 0.724–0.844 |
| Bounded | 0.8269128 | 19 | 0.012222 | 0.009897 | 0.012116 | 0.010004 | 1.041 | 1.036–1.077 |
| Bounded | 3/7 → 1.20 | 14 | 0.012200 | 0.009780 | 0.012096 | 0.009867 | 0.768 | 0.759–0.819 |
| Bounded | 0.553 → 1.5182 | 12 | 0.012228 | 0.009767 | 0.012135 | 0.009881 | 0.661 | 0.652–0.776 |
| Bounded | 2.60 | 6 | 0.012130 | 0.009548 | 0.012059 | 0.009653 | 0.328 | 0.324–0.355 |
| Bounded | 3.20 | 5 | 0.012647 | 0.010513 | 0.012544 | 0.010602 | 0.273 | 0.270–0.297 |
| Bounded | 6.143711 | 2 | 0.028366 | 0.032862 | 0.028049 | 0.032733 | 0.109 | 0.108–0.134 |
| Bounded | 3/7 → 8.3241 | 3 | 0.021123 | 0.024896 | 0.020634 | 0.024483 | 0.164 | 0.163–0.171 |
| Bounded | 4.75986 → 22.95327¹ | 2 | 0.023944 | 0.030030 | 0.023558 | 0.029856 | 0.110 | 0.108–0.137 |
| Nodal | 0.8269128 | 19 | 0.005686 | 0.004362 | 0.005517 | 0.004426 | 1.030 | 1.021–1.154 |
| Nodal | 3/7 → 1.20 | 14 | 0.006065 | 0.004637 | 0.005903 | 0.004678 | 0.748 | 0.742–0.826 |
| Nodal | 0.553 → 1.5182 | 12 | 0.008382 | 0.005256 | 0.008222 | 0.005222 | 0.641 | 0.629–0.655 |

¹ The requested target was 32. The last step reached the final time at the displayed CFL.

* At 2.60 the pressure bound cost 4.5% extra time over the native run at the same CFL. At 3/7 → 1.20 nodal DG reduced the density and pressure errors by 50.3% and 52.6% relative to bounded modal DG. Their timing ranges overlapped.
* At the separate practical settings, bounded modal 2.60 ran 2.28× as fast as nodal 3/7 → 1.20, with 2.00× the density error and 2.06× the pressure error. Compared with the fastest nodal schedule tested, 0.553 → 1.5182, the same modal run was 1.96× as fast with 1.45× the density error and 1.82× the pressure error.
* The higher modal CFLs trade accuracy for fewer steps. Positivity over this particular short problem does not establish stability for longer evolutions, different data or other meshes.

## Reproduction

Sagan built both executables from `nodal` at `55f8328` plus these benchmark changes and the default-disabled limiter hook. The [DG operator snapshot](../include/dg) remained at tree `8b980f10`. The build used GCC 13, C++23, `-O3 -DNDEBUG -march=skylake-avx512 -mprefer-vector-width=512` and the same [HPX 2.0 and DG dependencies](nodal_comparison.md#reproduction) as before. The timed executable used eight double lanes. A separate regression pass on MrCharlie reproduced all 12 cases of the [previous RK10 suite](results/nodal_rk10_cfl_timing_mrcharlie.csv) exactly in every reported column except elapsed time. Use compatible target flags when building for a different host.

```sh
cmake --build build --target modal_cfl nodal_comparison
```

On MrCharlie, the untimed probes used one worker per process across CPUs 2–11. The input format is the pressure-bound flag, target CFL and starting CFL. This excerpt replays the fixed boundary. To replay all schedules, supply columns 1, 3 and 4 of the sweep file as whitespace-separated input after skipping its header.

```sh
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
printf '%s\n' '1 6.143711 6.143711' '1 6.143712 6.143712' |
  taskset -c 5 ./modal_cfl --hpx:threads=1 --hpx:use-process-mask
taskset -c 5 ./nodal_comparison --case=modal_cfl --repeats=16 \
  --hpx:threads=1 --hpx:use-process-mask --hpx:print-bind
```
