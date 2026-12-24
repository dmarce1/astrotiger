# Eliminating thermal retries at a free stellar surface

**MrCharlie · Euler–Poisson · Cartesian nodal DG with FV surface elements**

**All 30 runs with both changes completed at their requested timesteps.** The 18 translations used 858 full steps and 8,580 accepted Euler stages. There were no retries in either flux, including the two-dynamical-time tests. All six stationary stars and all six radial expansions also finished without a retry.

The test is a discrete index-3/2 polytrope in [−5, 5]³ with γ = 5/3, live isolated self-gravity, open boundaries and exact exterior vacuum. Each cubic element has 4³ Gauss–Lobatto nodes. The hydrostatic FV treatment applies when the minimum density is at most 2% of the maximum. The rest use limited DG. HLLC is the element boundary solver in every case. The LLF or HLLC label specifies internal subcell fluxes. The well-balanced update, directed correction of the first mass moment, energy correction, momentum projection and SSPRK(10,4) integrator remain active.

## What changed in translation

I compared three versions on MrCharlie. The control is the previous 24 directed runs at `fc52e3d`. I ran 24 new cases with a conservative exchange of heat between adjacent elements, then 30 with that exchange and a numerically stable HLLC pressure calculation. The **splits** column shows the number of timestep subdivisions in that order. All new cases retained the old retry logic, positivity checks and CFL.

The star starts at speed 0.08 along x. The center of mass should travel 0.08 t, with each dynamical time defined by √(R³/GM) using the Lane–Emden radius and initial quadrature mass. No momentum escaped in the translation tests. The relative lag is the absolute displacement error divided by expected travel at the end of a run.

L1 is the volume-integrated absolute difference from the translated initial density, divided by initial mass. The reference uses cubic interpolation of the initial potential and hydrostatic density recovery. It includes interpolation and quadrature error. The profile is independent of the center-of-mass constraint. Energy and momentum drift are peak relative changes in total gas plus gravitational energy and in the vector linear momentum. The tables give fractions unless marked with a percent sign.

### One dynamical time at CFL 0.48

| Grid | Flux | Splits | Old L1 | New L1 | Relative lag | Energy drift | Momentum drift |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 0 → 0 → 0 | 1.0523% | 1.0523% | 7.68 × 10⁻¹⁷ | 2.10 × 10⁻¹⁶ | 7.59 × 10⁻¹⁷ |
| 8³ | HLLC | 2 → 0 → 0 | 1.6026% | 1.5963% | 9.70 × 10⁻¹⁷ | 3.61 × 10⁻¹⁶ | 4.95 × 10⁻¹⁷ |
| 12³ | LLF | 0 → 0 → 0 | 0.5847% | 0.5847% | 1.98 × 10⁻¹⁶ | 1.32 × 10⁻¹⁶ | 2.59 × 10⁻¹⁷ |
| 12³ | HLLC | 1 → 0 → 0 | 0.8447% | 0.8438% | 2.17 × 10⁻¹⁶ | 2.01 × 10⁻¹⁶ | 3.45 × 10⁻¹⁷ |
| 16³ | LLF | 7 → 0 → 0 | 0.3197% | 0.3203% | 1.40 × 10⁻¹⁶ | 9.78 × 10⁻¹⁷ | 5.58 × 10⁻¹⁷ |
| 16³ | HLLC | 1 → 1 → 0 | 0.4624% | 0.4613% | 1.03 × 10⁻¹⁶ | 1.86 × 10⁻¹⁶ | 4.46 × 10⁻¹⁷ |

The heat exchange eliminated the thermal shortfalls. It exposed two separate HLLC predictor failures, one in this table and one at CFL 0.24. Both disappeared after the contact-pressure change. The largest increase in density error across the 12 matched translations was 0.00060 percentage points. At 16³ the mass-weighted RMS velocity errors relative to uniform translation were 0.00181 with LLF and 0.00302 with HLLC.

### One dynamical time at CFL 0.24

| Grid | Flux | Splits | Old L1 | New L1 | Relative lag |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 1 → 0 → 0 | 1.1531% | 1.1530% | 2.76 × 10⁻¹⁶ |
| 8³ | HLLC | 0 → 0 → 0 | 1.7263% | 1.7263% | 3.29 × 10⁻¹⁷ |
| 12³ | LLF | 0 → 0 → 0 | 0.6018% | 0.6018% | 6.24 × 10⁻¹⁷ |
| 12³ | HLLC | 1 → 1 → 0 | 0.8627% | 0.8628% | 2.38 × 10⁻¹⁶ |
| 16³ | LLF | 0 → 0 → 0 | 0.3327% | 0.3327% | 7.54 × 10⁻¹⁷ |
| 16³ | HLLC | 1 → 0 → 0 | 0.4808% | 0.4808% | 2.44 × 10⁻¹⁶ |

The previous method required 14 subdivisions in the 12 runs at these two CFLs. They were all classified as thermal shortfalls. With the heat exchange alone, both remaining subdivisions were triggered by negative density during a predictor. I reproduced the two runs in an instrumented local build. Their saved trajectories matched the corresponding MrCharlie runs byte for byte.

### Two dynamical times at CFL 0.48

An exchange is one element asking neighbors to settle its remaining energy difference at one RK mix. Numerous requests can involve a negligible fraction of the stellar energy. The shared column sums their absolute magnitudes in units of the initial absolute total energy.

| Grid | Flux | Steps | Splits | Exchanges | Shared fraction | L1 | Energy drift | Momentum drift |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 38 | 0 | 0 | 0 | 1.1018% | 3.25 × 10⁻¹⁶ | 7.59 × 10⁻¹⁷ |
| 8³ | HLLC | 38 | 0 | 4 | 1.09 × 10⁻²² | 2.0592% | 4.75 × 10⁻¹⁶ | 7.79 × 10⁻¹⁷ |
| 12³ | LLF | 58 | 0 | 184 | 6.50 × 10⁻¹⁶ | 0.6185% | 1.32 × 10⁻¹⁶ | 5.44 × 10⁻¹⁷ |
| 12³ | HLLC | 58 | 0 | 132 | 5.69 × 10⁻¹⁶ | 1.0274% | 3.27 × 10⁻¹⁶ | 3.89 × 10⁻¹⁷ |
| 16³ | LLF | 76 | 0 | 884 | 4.42 × 10⁻¹⁶ | 0.3686% | 1.30 × 10⁻¹⁶ | 7.39 × 10⁻¹⁷ |
| 16³ | HLLC | 76 | 0 | 936 | 7.56 × 10⁻¹⁶ | 0.5694% | 1.87 × 10⁻¹⁶ | 4.68 × 10⁻¹⁷ |

Across all 18 translations, the largest peak relative errors were 1.13 × 10⁻¹⁶ or less in mass, 1.19 × 10⁻¹⁶ or less in momentum and 4.75 × 10⁻¹⁶ or less in energy. The maximum final relative lag was 2.76 × 10⁻¹⁶. The largest relative lag at any saved output was 1.16 × 10⁻¹⁵ or less. Every accepted gas state had positive density and internal energy. The smallest recorded internal energy density in gas was 3.71 × 10⁻⁴⁴. No absolute density or pressure floor was introduced.

**Longer controls on Sagan.** At CFL 0.48 the old LLF runs needed 0, 30 and 163 subdivisions on 8³, 12³ and 16³. Old HLLC needed 2 and 20 on 8³ and 12³. The old 16³ HLLC run stopped at step 67 with an invalid energy-update input after exhausting the retry depth. It had already recorded 63 subdivisions through step 66 at 1.737 dynamical times. None of these local controls is counted as a new MrCharlie run. On the 16³ LLF test, L1 at two dynamical times went from 0.3629% on the old run to 0.3686% on the new one. The new 16³ HLLC run completed with L1 of 0.5694%.

## Rest and expansion

At rest, the peak absolute density drift was at most 1.58 × 10⁻¹⁴ in units of central density. No gas entered the initial vacuum. The last two columns compare peak fractional growth of the RMS radius in a separate one-dynamical-time expansion initialized with radial speed 0.06 r/R. No face exchange was needed for these tests. Peak expansion matched the controls at the recorded precision.

| Grid | Flux | Time at rest | Peak Δρ | Energy drift | Old growth | New growth |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 5 | 9.77 × 10⁻¹⁵ | 2.59 × 10⁻¹⁵ | 3.2807% | 3.2807% |
| 8³ | HLLC | 5 | 1.58 × 10⁻¹⁴ | 3.05 × 10⁻¹⁵ | 3.2333% | 3.2333% |
| 12³ | LLF | 2 | 1.23 × 10⁻¹⁴ | 9.01 × 10⁻¹⁶ | 3.8963% | 3.8963% |
| 12³ | HLLC | 2 | 1.32 × 10⁻¹⁴ | 5.32 × 10⁻¹⁵ | 3.8633% | 3.8633% |
| 16³ | LLF | 1 | 6.66 × 10⁻¹⁵ | 6.55 × 10⁻¹⁶ | 4.0845% | 4.0845% |
| 16³ | HLLC | 1 | 8.55 × 10⁻¹⁵ | 1.58 × 10⁻¹⁵ | 4.0544% | 4.0544% |

## Conserving energy across a depleted element

At fixed density and momentum the gas energy density E can change without altering the gravitational field, the first mass moment or momentum. Let K = |m|²/(2ρ) and I = E − K. For gravitational work and RK mixing, a wet node retains its existing lower bound B. This is K plus the larger of 10% of the pre-correction I and 16 times machine epsilon times K, capped at the uncorrected E. Vacuum must return to the exact zero state.

The first energy correction after a gravity solve is −Δρ ΔΦ/2, where Δ denotes a change across the Euler stage. For an RK blend with weight t on the second state, the correction is t(1 − t) Δρ ΔΦ/2 with differences between those two inputs. These quadratic terms are required for the linear, weighted self-adjoint potential solve. The older local repair preserved this energy separately in each element, even when an element's gas was almost gone. If the corrected total was below the sum of its nodal bounds, that local problem had no solution.

1. Apply the unchanged local repair where possible. In a depleted element put every wet node at its bound, clear dry nodes and record the signed, quadrature-weighted energy change D relative to the corrected candidates.
2. Finish the local pass on all elements before processing any requests. This also works when the RK output overwrites one input. The previous DG scratch array now holds each node's original bound B.
3. For D > 0, compute the remaining heat S = Σ wᵢ (Eᵢ − Bᵢ) in wet nodes of the six face neighbors. If S ≥ D, decrease each donor energy density by (D/S)(Eᵢ − Bᵢ). The common fraction is at most one, so every donor retains its bound. Recompute available heat for each request. Two receivers cannot spend the same heat twice.
4. An entirely dry element with a surplus instead distributes it in proportion to neighboring internal energy, limiting the increase to 10% per request up to rounding. If either direction lacks capacity, reject the stage and subdivide the step as before.
5. Accumulate the actual change in extended precision. Try to reduce residual rounding error on a single wet neighbor whose reserve permits the adjustment. Record the remaining absolute mismatch. Its largest cumulative value in any translation was below 4.56 × 10⁻²⁷ of initial absolute energy.

All 2,188 exchanges in the final translation runs occurred during RK mixing. The post-gravity correction uses the same option. The earlier hydrodynamic predictor still uses only the local budget. The exchange is conservative over the affected neighborhood, allowing individual elements to change their energy. It adds no gravity solve or global reduction. A distributed implementation would have to coordinate shared donor capacity across ranks. The test here is a scalar, single-process benchmark.

## Why the second change matters

In the first 16³ HLLC test with heat sharing alone, one face connected densities about 9.61 × 10⁻³¹ and 2.46 × 10⁻⁷. The solver averaged two algebraically equal contact pressures. Cancellation in the denser state's jump condition overwhelmed the dilute pressure. The resulting spurious impulse accelerated trace gas to speed 32.5, and the following predictor tried to remove more gas than was present.

Let qₖ = ρₖ (Sₖ − uₖ) for the left or right signal speed. The HLLC jump relation gives p⋆ = pₖ + qₖ(S⋆ − uₖ) from either side. An error δS⋆ in contact speed changes that estimate by qₖ δS⋆. The solver now chooses the side with smaller absolute qₖ. Existing wave bounds, positivity checks and the HLLE fallback remain in force. This arithmetic change applies to the shared Euler HLLC solver, including element boundaries in LLF runs.

The added regression uses a density ratio of 10²⁴, mirrored states, a positive-pressure contact, and a negative star pressure requiring HLLE. It fails on the old arithmetic and passes with the change. All 42 physics and 27 nodal hydro tests passed. Focused tests also covered a shared donor near its limit, a cold donor one representable increment above kinetic energy, dry deficits and surpluses, infeasible budgets, unequal quadrature volumes, and aliased RK outputs. The neighbor tests passed address, leak and undefined-behavior sanitizer checks.

## Relation to prior work and limits

[Conservative repair in compressible flow](https://www.sciencedirect.com/science/article/abs/pii/S0021999105002706) redistributes conserved quantities subject to local bounds. [Liu, Buzzard and Zhang](https://arxiv.org/abs/2402.15645) correct total-energy cell averages by constrained optimization to enforce positive internal energy in a DG method. The [HLLC pressure jump relation](https://www.blastfoam.org/static/blastFoam_User_Guide-c09d6c02353f2ecaf5d0aa59616990e5.pdf#page=16) underlies the choice of side here. I found no direct precedent for this particular correction of self-gravitating RK blends at an exact vacuum surface.

This experiment does not establish a general positivity theorem or maximum stable CFL. A patch with too little heat can still trigger a retry. Requests sharing a donor are processed in mesh order. Another order could distribute heat differently. The previous directed moment correction still needs enough wet FV neighbors. There was no speed benchmark.

## Reproduction

The standalone benchmark uses GCC 13 and FFTW double precision. Each MrCharlie case ran on one physical CPU. The new heat exchange is opt-in. The earlier `positive` option keeps the local heat budget, and the HLLC arithmetic change applies to both options. To reproduce the exact original control use `fc52e3d`.

```sh
g++-13 -std=c++23 -O3 -DNDEBUG -march=x86-64-v3 -ffp-contract=off \
    -Iinclude benchmark/nodal_star_3d.cpp -lfftw3 -o star3d
./star3d LLF 16 boost wb 2 0.48 neighbor momentum directed
./star3d HLLC 16 boost wb 2 0.48 neighbor momentum directed
```

[Individual cases and diagnostics](results/nodal_heat_mrcharlie.csv)
