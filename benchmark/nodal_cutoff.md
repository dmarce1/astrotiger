# Rotating stellar equilibrium without a roundoff cutoff

**AstroTiger · Cartesian nodal DG/FV · MrCharlie**

Across 26 equilibrium tests the largest change at any node was **3.25 × 10⁻¹⁴ of the initial central density**. The four longest MrCharlie runs followed one full rotation each. The complete comparison covers 42 automatically fitted stars, 16 supplied-profile controls and 8 runs isolating the surface effects. Both the 128ε element test and the dry-edge flux cutoff are gone. Every step evaluates the live gas and solves for its self-gravity.

When initialized with the computed reference itself, the focused test gave a bitwise-zero update. A separate initializer reaches a slightly different representation of the same equilibrium. Its residual is small, finite and allowed to evolve. This distinction explains the change from the exact zeros in the [earlier report](nodal_recovery.md).

## Full rotation

Each full turn on the 8³ mesh took 414 steps of SSPRK(10,4). The axial spin was (0, 0, 0.09) and the oblique spin was (0.03, 0.06, 0.06). These values go to the initializer and diagnostic code. The recovery infers its own angular velocity. All relative changes are fractions unless marked otherwise. Peak Δρ is the largest pointwise density change divided by the initial central density of one. L1 is the integral of absolute density change divided by the initial mass.

| Axis | Flux | Peak Δρ | Peak L1 | Peak rel. ΔE | Peak rel. ΔL |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Axial | HLLC | 2.78 × 10⁻¹⁴ | 9.67 × 10⁻¹⁵ | 4.11 × 10⁻¹⁵ | 1.10 × 10⁻¹⁴ |
| Axial | LLF | 2.16 × 10⁻¹⁴ | 1.04 × 10⁻¹⁴ | 2.80 × 10⁻¹⁵ | 7.26 × 10⁻¹⁵ |
| Oblique | HLLC | 3.25 × 10⁻¹⁴ | 8.69 × 10⁻¹⁵ | 2.44 × 10⁻¹⁵ | 1.10 × 10⁻¹⁴ |
| Oblique | LLF | 2.55 × 10⁻¹⁴ | 7.02 × 10⁻¹⁵ | 3.75 × 10⁻¹⁵ | 9.54 × 10⁻¹⁵ |

The long runs cover about 17.216 dynamical times. The four equilibrium runs and all shorter equilibrium checks kept every initially dry node empty without a fallback or step subdivision. The diagnostics measure stationarity in the inertial frame.

## Isolating the two surface effects

The following comparison uses the same gas, recovered model, steps and solver in each column. The first two controls start from commit 265a523 with **both** roundoff tests disabled. Its historical unfiltered mode still discarded tiny mass fluxes. The second control changes only the lift to the vacuum edge. The final scheme adds diffusion of the perturbation jump across two neighboring surface elements and uses one shared face potential. The table gives peak Δρ through each indicated time on 8³.

| Axis | Time | Removed HLLC | Removed LLF | Lift HLLC | Lift LLF | Final HLLC | Final LLF |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Axial | 1 | 8.66 × 10⁻¹⁵ | 7.33 × 10⁻¹⁵ | 8.66 × 10⁻¹⁵ | 7.33 × 10⁻¹⁵ | 9.99 × 10⁻¹⁵ | 8.66 × 10⁻¹⁵ |
| Axial | 4 | — | — | 1.65 × 10⁻¹⁴ | 1.23 × 10⁻¹⁴ | 2.09 × 10⁻¹⁴ | 1.63 × 10⁻¹⁴ |
| Oblique | 1 | 6.99 × 10⁻⁶ | 9.81 × 10⁻⁶ | 6.11 × 10⁻¹⁵ | 8.33 × 10⁻¹⁵ | 7.77 × 10⁻¹⁵ | 9.33 × 10⁻¹⁵ |
| Oblique | 4 | — | — | 1.32 × 10⁻⁷ | 1.32 × 10⁻⁷ | 2.05 × 10⁻¹⁴ | 1.64 × 10⁻¹⁴ |

The controls show why a single dynamical time is a weak test of stability. In the tilted run, the lift alone kept the density error small initially. By four dynamical times the peak error with only the lift had grown to 1.32 × 10⁻⁷ for both solvers even though the wet support was unchanged. The extra dissipation reduced that growth. The controls test numerical stationarity, without establishing linear or nonlinear stability for arbitrary data.

## Shorter equilibria

The mesh has four Legendre–Gauss–Lobatto nodes per dimension in each element. The reverse case uses angular velocity −0.06 along z. The static star checks the zero-spin limit. Time is in dynamical units based on the actual stellar mass and the nonrotating Lane–Emden radius. The density and pressure columns are peak absolute changes.

| Grid | Case | Time | HLLC Δρ | LLF Δρ | HLLC Δp | LLF Δp |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | Axial | 1 | 9.99 × 10⁻¹⁵ | 8.66 × 10⁻¹⁵ | 2.44 × 10⁻¹⁵ | 3.11 × 10⁻¹⁵ |
| 8³ | Oblique | 1 | 7.77 × 10⁻¹⁵ | 9.33 × 10⁻¹⁵ | 2.66 × 10⁻¹⁵ | 3.61 × 10⁻¹⁵ |
| 8³ | Reverse | 1 | 9.77 × 10⁻¹⁵ | 1.03 × 10⁻¹⁴ | 3.83 × 10⁻¹⁵ | 5.38 × 10⁻¹⁵ |
| 8³ | Static | 1 | 6.94 × 10⁻¹⁵ | 6.99 × 10⁻¹⁵ | 2.22 × 10⁻¹⁵ | 2.11 × 10⁻¹⁵ |
| 12³ | Axial | 1 | 1.09 × 10⁻¹⁴ | 1.27 × 10⁻¹⁴ | 3.00 × 10⁻¹⁵ | 4.94 × 10⁻¹⁵ |
| 12³ | Oblique | 1 | 1.24 × 10⁻¹⁴ | 1.31 × 10⁻¹⁴ | 2.83 × 10⁻¹⁵ | 4.77 × 10⁻¹⁵ |
| 12³ | Axial | 3 | 2.65 × 10⁻¹⁴ | 1.91 × 10⁻¹⁴ | 4.72 × 10⁻¹⁵ | 5.83 × 10⁻¹⁵ |
| 12³ | Oblique | 3 | 2.84 × 10⁻¹⁴ | 1.78 × 10⁻¹⁴ | 2.83 × 10⁻¹⁵ | 6.00 × 10⁻¹⁵ |
| 12³ | Reverse | 1 | 9.88 × 10⁻¹⁵ | 1.25 × 10⁻¹⁴ | 3.33 × 10⁻¹⁵ | 5.11 × 10⁻¹⁵ |
| 16³ | Axial | 1 | 1.60 × 10⁻¹⁴ | 1.37 × 10⁻¹⁴ | 1.94 × 10⁻¹⁵ | 2.61 × 10⁻¹⁵ |
| 16³ | Oblique | 1 | 1.90 × 10⁻¹⁴ | 1.78 × 10⁻¹⁴ | 3.44 × 10⁻¹⁵ | 4.83 × 10⁻¹⁵ |

A separate three-turn oblique check on Sagan at 8³ gave peak Δρ of 4.24 × 10⁻¹⁴ for HLLC and 4.16 × 10⁻¹⁴ for LLF. The one-turn HLLC replay on Sagan reproduced the full MrCharlie CSV byte for byte.

## Conservation and positivity

The errors below are peak magnitudes and the counts are totals over 42 automatic runs, including 16 perturbed stars. Energy includes self-gravity, Σ w (E + ρ Φ / 2). The balances include mass, total energy, linear impulse and angular impulse exported across all six open boundaries. The energy carried out uses F_E + Φ F_ρ. Linear impulse is scaled by mass because the initial net momentum is nearly zero. Ratios involving initial angular momentum exclude the static case.

| Diagnostic | HLLC | LLF |
| :--- | ---: | ---: |
| Peak ΔM / M₀ | 1.30 × 10⁻¹⁵ | 1.36 × 10⁻¹⁵ |
| Peak ΔE / E₀ | 4.11 × 10⁻¹⁵ | 3.75 × 10⁻¹⁵ |
| Peak ΔP / M₀ | 1.29 × 10⁻¹⁵ | 1.52 × 10⁻¹⁵ |
| Peak ΔL / L₀ | 1.10 × 10⁻¹⁴ | 9.54 × 10⁻¹⁵ |
| Accepted Euler stages | 17410 | 17330 |
| Fallback stages | 0 | 0 |
| Step subdivisions | 9 | 1 |
| Thermal shortfalls | 0 | 0 |

The automatic runs completed 34,740 accepted Euler stages with 10 timestep subdivisions. No accepted stage used the hydrostatic fallback. All subdivisions followed an inadmissible mass or tracer predictor. For the 38 automatic cases repeated from 265a523 the fallback count changed from 333 to 0, and subdivisions from 45 to 10.

The minimum recorded thermal energy density in gas was 5.09 × 10⁻¹⁹⁸. The maximum fraction of the local momentum correction allowance was 0.0059%. The largest absolute net exported mass and energy fractions at the final time were 2.00 × 10⁻³⁵ and 5.97 × 10⁻³⁶. The data file also includes changes inside the box.

The original limiter, heat exchange and momentum projection remain active. The solver checks for positive density, entropy tracer and raw internal energy, or an exactly empty node. A failed rotating mass or tracer predictor restarts the full stage with ordinary hydrostatic balancing. An inadmissible step can be subdivided. Counters for accepted stages exclude attempts rolled back by a subdivision. These safeguards retain a single conservative flux per interface. The tests give empirical positivity at nominal CFL 0.48.

## Resolved disturbances

The tiny pulse adds a radial velocity of 10⁻⁹ at the nonrotating stellar radius. The table compares the peak pointwise density changes over three dynamical times with those from 265a523. The supplied controls use the new fluxes with an explicitly supplied profile.

| Grid | Flux | Previous Δρ | Final Δρ | Supplied Δρ | Final velocity RMS |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 8³ | HLLC | 1.63 × 10⁻⁹ | 1.63 × 10⁻⁹ | 1.63 × 10⁻⁹ | 1.65 × 10⁻¹⁰ |
| 8³ | LLF | 1.52 × 10⁻⁹ | 1.52 × 10⁻⁹ | 1.52 × 10⁻⁹ | 1.53 × 10⁻¹⁰ |
| 12³ | HLLC | 1.62 × 10⁻⁷ | 1.68 × 10⁻⁹ | 1.68 × 10⁻⁹ | 3.40 × 10⁻¹⁰ |
| 12³ | LLF | 1.62 × 10⁻⁷ | 1.68 × 10⁻⁹ | 1.68 × 10⁻⁹ | 3.06 × 10⁻¹⁰ |

On 12³ the peak response to the tiny kick fell by a factor of about 97 with both fluxes. The response remained comparable to that on 8³.

The finite pulse uses radial velocity 0.02 at the same radius. The two-lobed disturbance multiplies the density by 1 + 0.04 (x² − y²) / R² and retains the isentrope and velocity. Both disturbances are applied **before** automatic fitting. The L1 gap measures the maximum difference between automatic and supplied scalar density-change histories at matching outputs. These are consistency checks. There is no exact transient solution in this comparison.

| Grid | Flux | Case | Density L1 | L1 gap | Fallbacks | Splits |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | HLLC | Pulse | 1.6228% | 1.00 × 10⁻¹⁴ | 0 | 0 |
| 8³ | HLLC | Two lobes | 0.6699% | 4.05 × 10⁻¹⁰ | 0 | 0 |
| 8³ | LLF | Pulse | 1.6789% | 1.00 × 10⁻¹⁴ | 0 | 0 |
| 8³ | LLF | Two lobes | 0.6655% | 3.00 × 10⁻¹⁵ | 0 | 0 |
| 12³ | HLLC | Pulse | 2.3627% | 2.48 × 10⁻¹¹ | 0 | 1 |
| 12³ | HLLC | Two lobes | 0.6520% | 9.83 × 10⁻¹¹ | 0 | 3 |
| 12³ | LLF | Pulse | 2.4003% | 1.00 × 10⁻¹⁴ | 0 | 0 |
| 12³ | LLF | Two lobes | 0.6518% | 1.00 × 10⁻¹⁵ | 0 | 0 |
| 16³ | HLLC | Pulse | 2.6790% | 1.93 × 10⁻¹¹ | 0 | 0 |
| 16³ | HLLC | Two lobes | 0.6626% | 5.93 × 10⁻¹¹ | 0 | 5 |
| 16³ | LLF | Pulse | 2.6960% | 3.08 × 10⁻¹² | 0 | 0 |
| 16³ | LLF | Two lobes | 0.6657% | 1.82 × 10⁻¹² | 0 | 1 |

## How the method works

The model assumes one centered, uniformly rotating isentropic star with index 3/2, γ = 5/3 and G = 1/(4π). It has a free surface on [−5, 5]³ without an atmosphere. A one-time isolated self-consistent field solve fits the mass, integrated advected entropy tracer and three angular momentum components, starting from a compact spherical polynomial. A separate isolated FFT convolution uses the evolving gas at every stage. Interelement fluxes always use HLLC. The LLF and HLLC labels select the internal subcell fluxes.

**Gas next to model vacuum.** On a mixed internal FV edge, the Riemann states are lifted to the larger effective potential Ψ = Φ − |Ω × x|² / 2. Since h + Ψ = C in the wet part of the model, the wet enthalpy left after the rise to the dry node is

    h_w − (Ψ_d − Ψ_w) = C − Ψ_d ≤ 0.

This prevents a rotating background from feeding a spurious vacuum fan. A positive excess can still open the edge. Any common outgoing background mass is canceled by scaling the complete gas packet with the nonnegative fraction of excess mass. This accepts a one-ulp excess in either orientation. Gravitational work, the pressure source and RK energy corrections continue to use the physical potential Φ.

**Shared faces.** The solver uses FV in an element if the minimum density is at most 2% of the maximum in either the model or the evolving gas. The shared-face correction uses only the fixed model classification. On a shared face of two model FV elements, the flux adds

    D = ½ (|v*| + c*) [(U_L − U*_L) − (U_R − U*_R)].

Here * denotes the recovered model. Both sides use the left model trace for the speed and the same oriented mass, momentum and energy flux. The full speed damps trace differences even for nearly tangential motion. Subtracting each model trace separately makes D exactly zero on the fixed point, including when the two copies of a node differ in their last bits. It acts at all perturbation amplitudes. The previous density-weighted dissipation within the surface elements is retained.

The fixed stencil flag replaces the per-stage matching mask. The gas never gets replaced by the reference. Tolerances used to solve the nonlinear model and test the rank of the inertia tensor remain separate from the evolution.

## Verification and limits

The focused test changes the density and entropy scale and uses a different oblique spin. Both solvers preserve the computed discrete model bit for bit over one full RK step. The independently initialized scaled polytrope changed by at most 1.34 × 10⁻¹⁵ in any gas component in one step. Velocity kicks of +10⁻¹⁴, −10⁻¹⁴ and +2×10⁻¹⁴ at the origin produced opposite-trace momentum changes of +8.95×10⁻¹⁶, −8.53×10⁻¹⁶ and +1.75×10⁻¹⁵. A separate packet test verifies that one representable step above the outgoing model mass flux survives.

This standalone experiment assumes rigid rotation and one isolated, centered star. The extra face diffusion can affect surface transients. No convergence order, maximum CFL, production AMR behavior or distributed performance is inferred from these results.

## Related methods

[Käppeli, Eq. 176](https://www.sam.math.ethz.ch/sam_reports/reports_final/reports2022/2022-40_fp.pdf#page=49) describes rotation using an effective potential. [Bollermann et al.](https://arxiv.org/abs/1412.3580) address positivity at wet/dry transitions in shallow water. [Pareschi and Rey](https://arxiv.org/abs/1602.02711) and [Berberich et al.](https://arxiv.org/abs/1903.05154) formulate updates relative to a reference solution. [Guermond et al.](https://arxiv.org/abs/1710.00417) use wave-speed-based graph viscosity and convex limiting for Euler flow. I found no direct precedent for the combination tested here. Their invariant-domain proofs do not extend automatically to the present self-gravitating surface treatment.

## Reproduction

Build from the AstroTiger root with double-precision FFTW. The old unfiltered argument is retained as an alias for auto.

~~~sh
g++-13 -std=c++23 -O3 -DNDEBUG -march=x86-64-v3 -ffp-contract=off -Iinclude benchmark/nodal_star_3d.cpp -lfftw3 -o star3d
g++-13 -std=c++23 -O3 -DNDEBUG -march=x86-64-v3 -ffp-contract=off -Iinclude benchmark/check_recovery.cpp -lfftw3 -o check_recovery
./check_recovery
./star3d HLLC 8 tilt auto 17.21599289288 0.48 neighbor angular directed
./star3d LLF 8 spin auto 17.21605523746 0.48 neighbor angular directed
./star3d HLLC 12 tiny auto 3 0.48 neighbor angular directed
./star3d LLF 16 bar auto 1 0.48 neighbor angular directed
~~~

[All 66 MrCharlie runs and diagnostics](results/nodal_cutoff_mrcharlie.csv)
