# How far can nodal HLLC ADER push the CFL?

**I would use SSPRK(10,4) on this problem.** Even the fastest positive ADER run took 1.72× as long and had 26.0% more density error and 17.8% more pressure error. If using ADER, a first step at 1/7 followed by 0.22 cut runtime by 36.4% from fixed 1/7 without a predictor fallback. Going to 0.2238 saved one more step and gave noticeably larger errors.

## Observed positivity limits

The [1,237 ADER trials](results/nodal_ader_cfl_sweep_mrcharlie.csv) cover the unchanged [SIMD solver](../include/nodal_simd.hpp) at `6e92c9b`. The same [periodic 45° Sod tube](nodal_ader.md) uses 64² cubic elements with 4 × 4 Lobatto nodes, HLLC at element faces and LLF for the internal low-order flux. The end time is 0.06. The full-step Courant number is Δt Σₐ maxᵢ(|vᵢ,ₐ| + cᵢ) / h, evaluated at the start of each step. The last step is shortened. There are no step retries.

| Startup | Highest target with no predictor fallback | Highest target with fallback allowed |
|---|---:|---:|
| Fixed CFL from the start | 0.191009 | 0.23819 |
| First step at a different CFL | 0.2238 after 1/7 | 0.24889 after 0.18 |

These are the highest **sampled** passes. Successful runs do not form one continuous interval. Among 687 fixed-CFL cases, the lowest tested failure was 0.2261. Fixed 0.23819 passed with a minimum FV predictor pressure of just 5.18 × 10⁻⁵. At 0.238191 the predictor failed after 61 accepted steps. Of the 550 cases with a separate first step, 0.18 → 0.24889 completed while 0.18 → 0.24888 and 0.18 → 0.24890 failed after 37 and 39 steps. The high targets are sensitive to the limiter and predictor decisions. The search samples densely near changes in outcome, so the fraction of successful cases has no statistical interpretation.

The [space-time predictor](../include/nodal_ader.hpp) checks its Picard iterates at Gauss times. If a trial state is inadmissible, the element uses its initial spatial polynomial at every time node for this step. Each such element-step counts as one fallback. At 0.191010 this occurred 128 times, compared with zero at 0.191009. At 0.18 → 0.24889 it occurred 2,688 times in 270,336 element-steps (0.99%). A fallback means an intermediate prediction failed the admissibility test even though the accepted evolution stayed positive.

The [subcell correction](../include/nodal_hydro.hpp) separately requires a positive low-order FV reference and positive updated nodal density, raw pressure and tracer. A bad FV reference rejects the whole step. Of 992 failed runs, 978 stopped on pressure, nine on the tracer and five on density. The largest drift of any conserved integral across the 245 completed runs was 2.23 × 10⁻¹⁶ or less.

## Accuracy and cost on MrCharlie

In both tables the arrow separates the first **full** step from all following steps. RK10 denotes nodal HLLC SSPRK(10,4) using the [previous startup rule](nodal_ader.md). Its 19 steps used 190 stage updates. ADER performs a local space-time solve and four temporal flux samples per step. Errors are weighted L1 norms against the exact solution on the Lobatto nodes. Times are medians and observed ranges from [seven interleaved passes](results/nodal_ader_cfl_timing_mrcharlie.csv). Every case occupied each position once.

| Integrator and CFL | Steps | ρ L1 | p L1 | Median s | Range s | Time / RK10 |
|---|---:|---:|---:|---:|---:|---:|
| RK10, 3/7 → 6/7 | 19 | 0.005590 | 0.004276 | 1.059 | 1.031–1.095 | 1.00× |
| ADER, 1/7 | 112 | 0.005544 | 0.004232 | 3.181 | 3.070–3.311 | 3.00× |
| ADER, 0.191009 | 84 | 0.005571 | 0.004356 | 2.309 | 2.250–2.374 | 2.18× |
| ADER, 1/7 → 0.22 | 74 | 0.005775 | 0.004415 | 2.024 | 1.997–2.143 | 1.91× |
| ADER, 1/7 → 0.2238 | 73 | 0.006010 | 0.004608 | 2.006 | 1.972–2.106 | 1.89× |
| ADER, 0.23819 | 69 | 0.006319 | 0.004535 | 1.880 | 1.875–1.949 | 1.78× |
| ADER, 0.18 → 0.24889 | 66 | 0.007046 | 0.005037 | 1.818 | 1.805–1.933 | 1.72× |

At 1/7 → 0.22 ADER took 1.91× as long as RK10 and gave 3.3% more density error and 3.2% more pressure error. The errors of ADER at 1/7 were slightly smaller on the Lobatto nodes. Its interior pressure error was 1.7% larger.

## Between nodes

The [independent sampler](nodal_ader_samples.cpp) evaluated all five conserved fields at 12 × 12 Gauss points in every element at initialization and after **every accepted full step** for [32 selected runs](results/nodal_ader_cfl_samples_mrcharlie.csv). It computes raw pressure from total energy and momentum before any tracer fallback. All sampled densities, pressures and tracers were positive. These checks cannot establish pointwise positivity everywhere in the spatial or space-time polynomial.

FV p is the minimum pressure of the low-order reference. Stage p covers the accepted nodal updates, including all RK stages. Gauss p covers reconstructed samples after full steps, excluding initialization. The initial Gauss pressure minimum was 0.04891. The last three columns apply at t = 0.06. The exact pressure minimum is 0.1.

| Integrator and CFL | Fallbacks | Min FV p | Min stage p | Min Gauss p | Final min Gauss p | Gauss ρ L1 | Gauss p L1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| RK10, 3/7 → 6/7 | 0 | 0.0834341 | 0.06427 | 0.07702 | 0.08888 | 0.005440 | 0.004320 |
| ADER, 1/7 | 0 | 0.0811497 | 0.05248 | 0.05605 | 0.08023 | 0.005441 | 0.004394 |
| ADER, 0.191009 | 0 | 0.0723027 | 0.04289 | 0.04845 | 0.07764 | 0.005428 | 0.004442 |
| ADER, 1/7 → 0.22 | 0 | 0.0672588 | 0.04456 | 0.04850 | 0.07484 | 0.005666 | 0.004588 |
| ADER, 1/7 → 0.2238 | 0 | 0.0694898 | 0.04002 | 0.04482 | 0.07768 | 0.005828 | 0.004689 |
| ADER, 0.23819 | 1920 | 0.0000518 | 0.03828 | 0.04123 | 0.07438 | 0.006203 | 0.004673 |
| ADER, 0.18 → 0.24889 | 2688 | 0.0097125 | 0.01840 | 0.03368 | 0.06902 | 0.006952 | 0.005237 |

## Reproduction

Sagan built the standalone executables for MrCharlie with GCC 13 and C++23. The rebuilt timing executable matched the sweep binary byte for byte. The [GCC 15 cross-check](results/nodal_ader_cfl_gcc15_mrcharlie.csv) reproduced the outcomes, step counts and fallback counts for nine selected cases. The operator snapshot was unchanged (`include/dg` tree `8b980f10`). Runs used the standalone executable without HPX. The parallel sweep supplied only the numerical results. The seven-way comparison ran serially on CPU 5 of MrCharlie’s Xeon Gold 5118, with sibling 29 reserved idle. Only the evolution loop was timed. Interior sampling ran separately.

```sh
g++-13 -std=c++23 -O3 -DNDEBUG -Wall -Wextra -march=skylake-avx512 -mprefer-vector-width=512 -Iinclude -static -s benchmark/nodal_sod.cpp -o nodal_sod
g++-13 -std=c++23 -O3 -DNDEBUG -Wall -Wextra -march=skylake-avx512 -mprefer-vector-width=512 -Iinclude -static -s benchmark/nodal_ader_samples.cpp -o nodal_ader_samples
```

On MrCharlie, the two arguments after the end time are the target and first CFL. For RK10 only, these inputs apply to the forward Euler update and are multiplied by six for the full step. The timing CSV keeps the inputs in this convention. The sweep CSV records the CFL pair for each trial. Failed rows give the last accepted time and step count.

```sh
taskset -c 5 ./nodal_sod 4 64 fct_simd_hllc_rk10 2 0.06 0.14285714285714285 0.07142857142857142
taskset -c 5 ./nodal_sod 4 64 fct_simd_hllc_ader 2 0.06 0.22 0.14285714285714285
taskset -c 5 ./nodal_sod 4 64 fct_simd_hllc_ader 2 0.06 0.24889 0.18
taskset -c 5 ./nodal_ader_samples ader 0.22 0.14285714285714285
taskset -c 5 ./nodal_ader_samples rk10 0.14285714285714285 0.07142857142857142
```
