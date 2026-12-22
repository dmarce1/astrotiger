# A posteriori subcell flux correction on the periodic tilted Sod tube

**For this problem, C = 1/7 is a good operating point.** It matched the cubic modal LLF timestep to within two steps, cut the previous nodal sensor's wall time by a factor of 2.68, and reduced its density and pressure L1 errors by 10.5% and 9.8%. The low-order pressure margin shrinks rapidly near the largest successful fixed C.

See the [SIMD follow-up](nodal_simd.md) for the vectorized solver, numerical parity checks and updated 1/7 timings. The original results below use scalar FCT.

## How far the timestep reached

Here C = Δt Σₐ maxᵢ(|vᵢ,ₐ| + cᵢ) / h, computed from the state at the beginning of each SSPRK3 step. Only the final step is shortened to hit t = 0.06. The earlier [sensor](nodal_sod.md) uses 0.8 of a different bound, corresponding to roughly C = 1/30 for cubic LGL elements. The cubic modal LLF control uses C = 1/7. A fixed C still permits Δt to vary with wave speed.

The [48 trials](results/nodal_fct_sweep_mrcharlie.csv) use 64² elements with four Lobatto nodes per axis. Every failed trial stopped at the first inadmissible stage without retrying or clipping any state. The diagnostic identifies the failed test. A failed trial's time and step count refer to its last accepted state. Trial timings include concurrent work and are excluded from the serial comparisons.

| First C | Subsequent C | Steps | Min LLF predictor p | Min stage ρ | Min stage p | Min stage τ |
|---:|---:|---:|---:|---:|---:|---:|
| 1/7 | 1/7 | 112 | 0.07848 | 0.11898 | 0.07040 | 0.29084 |
| 0.15 | 0.15 | 107 | 0.07448 | 0.11868 | 0.06737 | 0.28812 |
| 0.16 | 0.16 | 100 | 0.00951 | 0.11663 | 0.06992 | 0.28609 |
| 0.160616 | 0.160616 | 100 | 0.00000416 | 0.11685 | 0.07012 | 0.28591 |
| 0.14 | 0.19 | 85 | 0.06402 | 0.11649 | 0.07157 | 0.28728 |
| 0.14 | 0.196 | 83 | 0.01792 | 0.11816 | 0.07157 | 0.28672 |

* **Fixed C.** 0.160616 completed. At 0.160617 the second stage of the first step produced nonpositive LLF predictor pressure. The accepted states at 0.160616 were comfortably positive, but the low-order predictor barely passed.
* **Smaller first step.** Taking just the first step at 0.14 moved the first observed failure to a later time. All sampled targets through 0.193 completed. At 0.1935, 0.194 and 0.195 the LLF tracer became nonpositive after 30–32 accepted steps, yet 0.196 completed. At 0.19625 the LLF predictor pressure failed after 26 steps. The largest observed pass is an isolated result. A bisection assuming monotonicity would be misleading.
* **Checks.** Predictor and stage pressures above use (γ−1)(E−|m|²/(2ρ)), before entropy fallback. Each step checks the low-order predictor, the corrected forward Euler state, and the resulting RK stage for positive density, raw thermal energy and tracer. Stage columns cover all RK stages at all nodes. The largest drift in any conserved integral, including the tracer, was 2.23 × 10⁻¹⁶ or less across completed sweep runs.

These thresholds are empirical for the specified mesh, initialization, solver and final time. They do not establish an invariant-domain or linear stability limit for general data.

## Matched serial timings

The [comparison driver](nodal_comparison.cpp) uses the same periodic 45° Sod tube, initial subcell fractions, analytic solution, quadrature and [production modal implementation](nodal_comparison.md) as before. Here γ = 5/3, the velocity is initially zero, and the low (ρ,p) = (0.125,0.1) state occupies 0.25 < (x+y) mod 1 < 0.75, with (1,1) elsewhere. Every initial element mean is checked. The reported errors are quadrature-weighted absolute errors on a common 4 × 4 Lobatto grid per element. Min p in these tables is the minimum there at the **final** time.

Each batch has three interleaved passes, with evolution timed separately from setup and diagnostics. Both solvers used a single HPX worker on MrCharlie, a Xeon Gold 5118. See the [36 measurements in execution order](results/nodal_fct_comparison_mrcharlie.csv). Arrows mean one step at the first CFL and all remaining steps at the second.

### Equal meshes

| Method | Grid | Steps | ρ L1 | p L1 | Min p | Median s | Range s |
|---|---:|---:|---:|---:|---:|---:|---:|
| Modal P₂ HLLC | 64² | 83 | 0.012676 | 0.010390 | 0.08921 | 0.976 | 0.926–1.083 |
| Modal P₃ HLLC | 64² | 19 | 0.012286 | 0.009889 | 0.09305 | 1.031 | 0.983–1.053 |
| Modal P₃ LLF RK3 | 64² | 110 | 0.013659 | 0.010836 | 0.08752 | 1.824 | 1.783–1.838 |
| Nodal Q₃ sensor | 64² | 477 | 0.006542 | 0.004994 | 0.09550 | 11.348 | 11.314–11.550 |
| FCT 0.10 | 64² | 160 | 0.005804 | 0.004421 | 0.09983 | 6.204 | 6.111–6.303 |
| FCT 1/7 | 64² | 112 | 0.005853 | 0.004504 | 0.09986 | 4.240 | 4.183–4.297 |
| FCT 0.16 | 64² | 100 | 0.005999 | 0.004670 | 0.09984 | 3.839 | 3.728–3.897 |
| FCT 0.14 → 0.19 | 64² | 85 | 0.006248 | 0.004839 | 0.09983 | 3.200 | 3.140–3.216 |

With LLF and SSPRK3 matched at 1/7, FCT used 336 stages and modal DG used 330. FCT reduced density and pressure errors by 57.1% and 58.4% for 2.33× the time. The amortized time per accepted stage was 12.62 ms for FCT, 7.93 ms for the old sensor and 5.53 ms for cubic modal LLF. The scalar FCT solver has 16 values per field per element and recomputes internal LLF fluxes to save storage. Cubic modal DG uses 10 values and SIMD across elements. The production P₂ HLLC default uses SSPRK3 and the cubic HLLC variant uses SSPRK(10,4). The production solver also synchronizes the entropy tracer. The timings measure each whole solver.

### Similar runtimes and upper limits

| Method | Grid | Steps | ρ L1 | p L1 | Min p | Median s | Range s |
|---|---:|---:|---:|---:|---:|---:|---:|
| FCT 1/7 | 64² | 112 | 0.005853 | 0.004504 | 0.09986 | 4.240 | 4.235–4.254 |
| Modal P₃ HLLC | 96² | 28 | 0.008264 | 0.006588 | 0.09885 | 3.700 | 3.690–3.778 |
| FCT 0.160616 | 64² | 100 | 0.006013 | 0.004680 | 0.09984 | 3.791 | 3.770–3.863 |
| FCT 0.14 → 0.196 | 64² | 83 | 0.006277 | 0.004815 | 0.09984 | 3.085 | 3.025–3.085 |

The 64² fixed-C run at 0.160616 used 2.5% more median time than 96² cubic modal HLLC, with 27.2% less density error and 29.0% less pressure error. It used 65,536 solution values per field versus 92,160. The measured timing ranges overlap. The repeat of 1/7 connects the two batches.

**Between nodes.** Reconstructing on a common 12 × 12 Gauss grid gives (ρ L1, p L1, min p) of (0.005719, 0.004552, 0.08946) for FCT at 1/7, (0.005847, 0.004743, 0.08991) at 0.160616, (0.006439, 0.005109, 0.08593) for the old sensor, and (0.008392, 0.006708, 0.09897) for 96² P₃ HLLC. The exact minimum is 0.1. FCT improved the integrated errors, while modal DG on the finer mesh had a smaller interior undershoot. No final diagnostic sample used entropy fallback. Sampling cannot certify positivity everywhere in the reconstructed polynomial.

## Algorithm

The [implementation](../include/nodal_hydro.hpp) follows the predictor and flux correction strategy in [Pazner (2021)](https://www.sciencedirect.com/science/article/pii/S0045782521002139) and [Rueda-Ramírez, Pazner and Gassner (2022)](https://arxiv.org/abs/2202.00576). The low-order bounds and relative positivity margin follow [Rueda-Ramírez et al., equations 42–45 and 50](https://arxiv.org/html/2303.00374v1#S2.SS2.SSS3). The sensor choice and common element rescaling are implementation choices.

1. For each forward Euler part of SSPRK3, predict the unsplit low-order update Uᴸ with LLF on all faces. Reject inadmissible predictors. The previous accepted state and statistics remain available.
2. For each internal face form A = Fᴰᴳ − Fᴸᴸᶠ. Its contributions to the left and right states are −2Δt A/(h wₗ) and +2Δt A/(h wᵣ). The DG and LLF fluxes coincide on element boundaries, so only internal faces need correction.
3. At nodes on any sensor-flagged line, take density extrema from the frozen Uᴸ at the node and its immediate axial neighbors, including those across element boundaries. Sum positive and negative density contributions separately over all internal faces. For each sign, bound the retained fraction by the available density change divided by the corresponding sum, capped at one. Use the smaller of the two nodes' applicable fractions for every field on a face. Unflagged nodes impose no local density bound.
4. Require each corrected forward Euler state to retain at least 10% of the predictor density, raw pressure and tracer. When needed, bisect toward Uᴸ with a common factor for the whole element. Each internal flux retains equal and opposite weighted contributions. The density bounds remain satisfied by convexity. This additional rescaling never fired in the successful Sod sweep runs. Unit tests exercise it directly.
5. Form the SSPRK stage, verify positivity and record minima. Scratch arrays hold only one element's corrections. The three grid-sized buffers are unchanged.

## Reproduction

The original command requested CPU 5 via `taskset`, but the HPX worker placement was unverified. A [later comparison](nodal_ader.md) showed that `--hpx:bind=none` could put that worker on CPU 0. The commands below now use the process mask and print the binding.

The comparison and sweep used locally built GCC 13 C++23 binaries with `-O3 -DNDEBUG -march=skylake-avx512` and the [same target HPX configuration](nodal_comparison.md#reproduction). The standalone sweep was statically linked. Build on the development host targeting the execution CPU. Run the tests and benchmarks on MrCharlie.

```sh
cmake --build build --target nodal_tests nodal_sod nodal_comparison
```

```sh
export APEX_DISABLE=1
taskset -c 5 ./nodal_tests
taskset -c 5 ./nodal_sod 4 64 fct 2 0.06 0.14285714285714285
taskset -c 5 ./nodal_sod 4 64 fct 2 0.06 0.19 0.14
taskset -c 5 ./nodal_comparison --case=flux --repeats=3 --hpx:threads=1 --hpx:use-process-mask --hpx:print-bind
taskset -c 5 ./nodal_comparison --case=boundary --repeats=3 --hpx:threads=1 --hpx:use-process-mask --hpx:print-bind
```

The second batch adds the 96² registration and the two upper-limit cases to the same numerical code. The [17 tests](../tests/test_nodal_hydro.cpp) passed on MrCharlie in GCC 13 Release, GCC 13 ASan/UBSan and the project CMake GCC 15 Release build. GCC 15 spot checks reproduced the pass at 0.160616, failure at 0.160617, and with first C = 0.14 the passes at 0.19 and 0.196 and tracer failure at 0.1935. Small differences in errors appeared across builds, including density L1 of 0.005855 at 1/7 with GCC 15. The reported comparisons consistently use GCC 13.
