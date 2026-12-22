# Nodal hydro with subcell flux limiting

For vectorized FCT use `fct_simd`. The [SIMD comparison](nodal_simd.md) measures it against the scalar and modal solvers at C = 1/7.

The [a posteriori flux correction experiment](nodal_fct.md) improves the 64² sensor result and tests the element CFL limit on MrCharlie.

Among the original methods below, **the sensor gave the smallest errors on the 32² and 64² grids**. It also preserved the unlimited scheme’s accuracy on a smooth contact. Both limiting variants kept the nodes admissible in these runs. Both allowed pressure to dip below the exact minimum of 0.1.

See the [matched modal DG comparison](nodal_comparison.md) for equal meshes, comparable solution sizes and similar wall times.

## Run the experiment

Configure a Release build with the [project dependencies](../README.md). Build the two standalone targets.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DASTROTIGER_BUILD_MMS=OFF
cmake --build build --target nodal_tests nodal_sod
```

On the test machine, run the binaries from the build directory.

```sh
./nodal_tests
./nodal_sod 4 32 sensor 2 0.06 0.8
./nodal_sod 4 32 limited 2 0.06 0.8
./nodal_sod 4 32 fv 2 0.06 0.8
./nodal_sod 4 32 dg 2 0.06 0.8
```

Arguments in order are nodes per axis per element (1–4), elements per axis, method, dimension (1 or 2), final time (0 < t ≤ 0.08) and CFL factor (0 < CFL ≤ 1). Defaults are `4 32 limited 2 0.06 0.8`. The last command above reproduces the unlimited DG failure on the tested build. A failed stage leaves the accepted solution intact and returns an error. An optional final argument overrides the CFL for the first step only. For `fct` and `fct_simd`, both CFL arguments are element Courant numbers, with default 0.5/(2N−1). The other methods use fractions of the subcell bound.

## What changes at an interface

[Hydro](../include/nodal_hydro.hpp) evolves double precision Euler states on a periodic unit box in one to three dimensions using three grid buffers. Each tensor line has N collocated Legendre–Gauss–Lobatto nodes, degree N−1 and reference weights w summing to 2. N = 1 uses the midpoint and reduces to finite volume. The [dg2 operators](../include/dg/dg_nodal.hpp) supply nodes, weights, the strong derivative and the optional density transform. Each node represents a width h wᵢ/2 in the conservative update. These widths generally differ from the spacing of the points and from equal-width subcells.

Inside an element the high-order flux H follows from the strong derivative D of the physical flux F. All methods use a single shared local Lax–Friedrichs (LLF) flux at element boundaries. For each internal interface between nodes i and i+1, use

    H = F₀ + sum(k = 0 ... i) w[k] (D F)[k]
    G = (Fᴸ + Fᴿ − λ (Uᴿ − Uᴸ)) / 2
    F* = G + θ (H − G)

Here λ is the maximum of |vₙ| + c on the two sides. Both adjacent nodes use the same flux with opposite signs. The factor θ is the DG fraction, so the finite-volume weight in [Rueda-Ramírez, Pazner & Gassner, §2.3, Eqs. 17–18](https://arxiv.org/abs/2202.00576) is 1−θ.

| Method | Choice of θ |
|---|---|
| `fv` | Zero everywhere inside the element. |
| `dg` | One everywhere inside the element. |
| `limited` | Apply local density bounds and positivity constraints at each internal face. |
| `sensor` | Apply local density bounds only on flagged lines. Retain positivity constraints at every internal face. |
| `fct`, `fct_simd` | Limit flux corrections after predicting the full LLF update. See [algorithm and CFL](nodal_fct.md). |

The `limited` and `sensor` methods use the two corrected LLF intermediate states B ∓ θ d, where B = (Uᴸ + Uᴿ − (Fᴿ − Fᴸ)/λ)/2 and d = (H − G)/λ. Each node's local density range spans its own density and the densities of its two incident LLF intermediate states in that direction. One θ satisfies both sides and all fields. It also protects density, the advected entropy tracer and ρE − |m|²/2 using a linear sufficient bound for the quadratic pressure constraint. This adapts [Rueda-Ramírez et al., §§2.1–2.2, Eqs. 5–13, 31–35, 40](https://arxiv.org/html/2303.00374v1#S2) with a common factor. It omits their sequential velocity and specific energy limiting and entropy correction. No entropy stability or between-node positivity guarantee is implied.

The optional sensor compares the two highest nonconstant density modes with the cumulative modal energy through each mode. A ratio above 0.5 × 10^(−1.8 N^0.25) activates local bounds on the line. It uses only the linear mode for N = 2. This is a binary, directional use of [Eqs. 19 and 21 in the 2022 paper](https://arxiv.org/abs/2202.00576). The final blend still varies by interface. The strict method needs no modal transform.

Time integration uses SSPRK(3,3) for every N. For the four original methods, take the maximum in each direction over nodes of 2(λ₋ + λ₊)/(h wᵢ). Sum these maxima over directions. The first stage sets Δt to the CFL factor divided by that sum, capped by the remaining time. If Δt times the recomputed sum exceeds one at a later stage, restart with a smaller step. The experiment transports the Euler entropy tracer conservatively without resynchronizing it and requires positive resolved thermal energy. It does not replace the production hydro, radiation or restart paths.

## MrCharlie measurements

[Raw CSV](results/nodal_sod_mrcharlie.csv) contains successful runs in execution order. Sagan built the CMake Release binaries with GCC 15.2, `-O3 -DNDEBUG -march=skylake-avx512 -static`. MrCharlie ran them on one Xeon Gold 5118 hardware thread, CPU 5. Times cover the evolution only. The 32² entries are medians of three interleaved runs. The 64² entries are single runs. Timing comparisons on this shared machine are approximate.

The tube has γ = 5/3, zero initial velocity and (ρ,p) = (0.125,0.1) for (x+y) mod 1 between 0.25 and 0.75, with (1,1) elsewhere. Initialization uses exact area fractions on weight-defined subcells. The analytical comparison uses the nearest diaphragm with distance scaled by 1/√2. Errors are quadrature-weighted absolute differences from the exact **point values at the Lobatto nodes**, including both one-sided element endpoints. They measure a discrete L1 error for all methods. Minimum pressure is over final nodes only. The FV percentage averages internal face weights over all accepted stages. With no internal faces the CSV records zero.

| Grid | Method | ρ L1 | p L1 | Min p | Mean FV | Steps | Seconds |
|---|---|---:|---:|---:|---:|---:|---:|
| 32² | FV | 0.038863 | 0.045767 | 0.10054 | 100% | 212 | 0.753 |
| 32² | Limited | 0.012157 | 0.010394 | 0.09479 | 42.02% | 234 | 1.254 |
| 32² | Sensor | 0.011656 | 0.009621 | 0.09611 | 3.88% | 234 | 1.251 |
| 64² | FV | 0.030148 | 0.029303 | 0.10000 | 100% | 441 | 7.121 |
| 64² | Limited | 0.006739 | 0.005268 | 0.09398 | 54.05% | 472 | 10.833 |
| 64² | Sensor | 0.006542 | 0.004994 | 0.09550 | 1.95% | 477 | 12.332 |

All rows use N = 4, t = 0.06 and CFL = 0.8. The largest absolute change in any integrated field, including the tracer, was 3.34 × 10⁻¹⁶ or less. Unlimited DG completed the 16² run. It encountered nonpositive internal energy after 122 accepted steps on each finer grid, at t = 0.0310315 on 32² (all three runs) and t = 0.0155158 on 64².

In the smooth 1D contact test with N = 4, density L1 errors at 16 and 32 elements were 2.05731 × 10⁻⁶ and 9.03571 × 10⁻⁸ for both the sensor and unlimited DG. With strict bounds they were 9.01573 × 10⁻⁴ and 4.42565 × 10⁻⁴. This is one refinement pair. The test suite passed all 12 cases in Release and in a separate GCC 13 AddressSanitizer and UndefinedBehaviorSanitizer build on MrCharlie.
