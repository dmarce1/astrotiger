# Conserving linear momentum in a translating star

**MrCharlie · Cartesian nodal DG · Free stellar surface · Live self-gravity**

**The corrected scheme held linear momentum and total energy to roundoff with both LLF and HLLC.** Across the 12 corrected translations, peak momentum error was 7.73 × 10⁻¹⁷ or less relative to the initial stellar momentum. Peak relative energy drift was 5.30 × 10⁻¹⁶ or less. Every accepted gas node retained positive thermal energy. The correction reduced the translation error on all three grids. The remaining lag is almost entirely in the finite-volume surface fluxes.

## Translation after one dynamical time

The 3D polytrope has index 3/2, unit central density and γ = 5/3. Its discrete hydrostatic equilibrium is computed with the same isolated FFT gravity solver used during evolution. I added a uniform x velocity of 0.08 and the corresponding kinetic energy. The exterior starts at exact vacuum. The star evolves freely in the open cube [−5, 5]³. The continuum radius is 3.653754. The expected travel distance is 0.08 √(R³/GM), using each mesh’s initial quadrature mass.

Each cubic element has 4³ Gauss–Lobatto nodes. The same HLLC solver acts at element boundaries in every run. The flux choice in the tables applies to the internal low-order subcell fluxes. “Old” uses the previous positivity-preserving energy repair. “New” adds the momentum correction. Matched controls reproduced all numerical columns from the previous 12 translation histories at their saved precision.

**Lag** is the percentage by which the center of mass fell short of the expected displacement. Unless indicated, the nominal full-step CFL is 0.48.

| Grid | Flux | Exact Δx | New Δx | Old lag | New lag | New lag at 0.24 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 0.332671 | 0.313859 | 7.631% | 5.655% | 5.655% |
| 8³ | HLLC | 0.332671 | 0.312170 | 8.198% | 6.163% | 6.163% |
| 12³ | LLF | 0.336166 | 0.329370 | 2.926% | 2.021% | 2.022% |
| 12³ | HLLC | 0.336166 | 0.328610 | 3.220% | 2.248% | 2.249% |
| 16³ | LLF | 0.337439 | 0.334375 | 1.403% | 0.908% | 0.908% |
| 16³ | HLLC | 0.337439 | 0.333974 | 1.571% | 1.027% | 1.028% |

LLF has slightly less lag at every resolution. Reducing CFL to 0.24 changes the corrected lag by at most 0.0012 percentage points. Refining from 8³ to 16³ reduces it by a factor of about six. This test covers only about 6 to 12 elements across the star.

## Conservation and admissibility

The table shows maxima over all full steps. Momentum error is the Euclidean norm of the change in total momentum, including any momentum that escaped through the boundary, divided by the magnitude of the initial momentum. No momentum crossed the box boundary in these translations. Energy drift is relative to the magnitude of the initial gas plus gravitational energy. The old momentum column uses percent and the new column gives a dimensionless fraction.

| Grid | Flux | Old ΔP / P₀ | New ΔP / P₀ | New energy drift | Splits |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 4.621% | 5.53 × 10⁻¹⁷ | 1.67 × 10⁻¹⁶ | 1 |
| 8³ | HLLC | 4.811% | 3.67 × 10⁻¹⁷ | 3.77 × 10⁻¹⁶ | 2 |
| 12³ | LLF | 2.028% | 3.88 × 10⁻¹⁷ | 1.20 × 10⁻¹⁶ | 2 |
| 12³ | HLLC | 2.197% | 2.67 × 10⁻¹⁷ | 1.95 × 10⁻¹⁶ | 1 |
| 16³ | LLF | 1.063% | 7.72 × 10⁻¹⁷ | 1.69 × 10⁻¹⁶ | 3 |
| 16³ | HLLC | 1.177% | 3.11 × 10⁻¹⁷ | 1.28 × 10⁻¹⁶ | 2 |

The worst relative mass drift was 1.28 × 10⁻¹⁶ over both corrected CFL sets. The minimum accepted thermal energy density across the monitored stages was 5.23 × 10⁻³⁵, with the smallest thermal fraction of gas energy about 3.33 × 10⁻⁸. Very small positive values do not establish accurate temperatures in the dilute tail.

All 11 timestep subdivisions at CFL 0.48 and eight at 0.24 came from the existing element thermal budget. None came from the momentum correction. The largest correction used only 0.0131% of the available impulse bound. This is a measurement for the tested star. Stronger flows can exhaust the bound.

## Why the center of mass still lags

For an isolated translating star the x mass moment should change at rate Pₓ. On the nodal grid a shared mass flux F across an internal subcell face of area A changes that moment at rate **A (xᵣ − xₗ) F**. Inter-element fluxes cancel in this sum because the two boundary traces are at the same position. Adding all the internal contributions need not give Pₓ. Conserving the integral of momentum alone therefore leaves a separate error in the motion of the density.

I repeated the six CFL 0.48 corrected cases on Sagan with diagnostics for the actual limited mass fluxes. The split below assigns each element to the method it used at that stage. Steep or partly dry elements use hydrostatic finite volumes (FV). DG elements use the low-order flux plus the accepted correction. Each column gives a **signed contribution in percentage points**. A negative contribution offsets some of the lag.

| Grid | Flux | FV contribution | DG contribution | Total lag |
| :--- | ---: | ---: | ---: | ---: |
| 8³ | LLF | 5.653730 | 0.001005 | 5.654735 |
| 8³ | HLLC | 6.158432 | 0.004226 | 6.162658 |
| 12³ | LLF | 2.021559 | -0.000094 | 2.021465 |
| 12³ | HLLC | 2.248070 | -0.000270 | 2.247800 |
| 16³ | LLF | 0.907417 | 0.000802 | 0.908219 |
| 16³ | HLLC | 1.024040 | 0.003022 | 1.027062 |

The diagnostic integrates 0.6 times each forward Euler increment of length Δt/6, including accepted subdivisions. These are the effective weights of SSPRK(10,4) on this linear moment. Discarded attempts roll back. At every saved output I checked the unmodified columns against MrCharlie and the sum of the two contributions against the measured lag. The split localizes the error to the surface treatment. It does not isolate a single step of that reconstruction.

## The correction

For this isolated gravity operator, trilinear mass deposition and potential gathering are transposes, and the centered mesh force kernel is antisymmetric. The original hydrostatic pressure subtractions and residual gravity sources can nevertheless produce a nonzero combined impulse. The new step measures the **actual** defect after limiting and gravitational work, without using the initial stellar velocity as a target.

1. Accumulate the outward momentum impulse B from the raw exterior Riemann fluxes, including pressure and tangential momentum. Use the signed face area and the Euler stage length. Accumulate this before subtracting hydrostatic pressure. The boundary integral follows the same RK combinations as the gas.
2. For provisional momentum density mᵢ, input momentum density mᵢ⁰ and LGL volume wᵢ, form **D = B + Σᵢ wᵢ (mᵢ − mᵢ⁰)**. The required internal correction is −D. No external body force is present.
3. For gas with thermal energy density Iᵢ = Eᵢ − |mᵢ|²/(2ρᵢ), define the safe impulse density **sᵢ = 0.9 Iᵢ √(ρᵢ / (2Eᵢ))**. Set sᵢ = 0 in vacuum. Let S = Σᵢ wᵢ sᵢ. When S is positive and |D| ≤ S, use **mᵢ ← mᵢ − sᵢ D / S**. A zero defect needs no impulse. If the bound fails, reject and subdivide the step. This is a sufficient bound. Other allocations might still be feasible.
4. The weighted momentum changes sum to −D. The correction leaves each node’s gas energy Eᵢ, density, tracer and gravitational potential unchanged. Thus it also leaves **Σᵢ wᵢ (Eᵢ + ρᵢ Φᵢ / 2)** unchanged. It can exchange kinetic and thermal energy at a node. At exact hydrostatic balance the residual and boundary impulse both vanish.

**Positivity bound.** Retaining 10% of Iᵢ allows a final momentum magnitude up to Rᵢ = √(2ρᵢ(Eᵢ − 0.1 Iᵢ)). The distance from the current momentum to this sphere is Rᵢ − |mᵢ| = 1.8 ρᵢ Iᵢ / (Rᵢ + |mᵢ|) ≥ sᵢ. The proposed increment has magnitude at most sᵢ. This proves the 10% bound in exact arithmetic. The code verifies strict thermal positivity in floating point. Empty nodes receive nothing.

**Scope and cost.** This is a global linear-momentum projection for an isolated system. It gives no pairwise force or angular-momentum guarantee. An imposed physical force would also have to enter the target. The standalone driver reuses the density limiter’s scratch array. A distributed version would need a reduction of three impulse components and one bound per forward Euler stage. The method adds no gravity solve. Formal time order with these state-dependent weights has not been established.

## Regression checks

The stationary controls used the same correction with no imposed boost. No energy redistributions, step retries or incursions into vacuum occurred. The correction used at most 6.49 × 10⁻¹⁸ of its bound. Mach numbers here include nodes with density at least 10⁻⁶. The threshold affects diagnostics only.

| Grid | Flux | Dyn. times | Peak Δρ | Peak Mach | Energy drift |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 10 | 2.16 × 10⁻¹⁴ | 1.52 × 10⁻¹² | 6.51 × 10⁻¹⁵ |
| 8³ | HLLC | 10 | 2.22 × 10⁻¹⁴ | 3.20 × 10⁻¹² | 5.21 × 10⁻¹⁵ |
| 12³ | LLF | 2 | 1.21 × 10⁻¹⁴ | 7.65 × 10⁻¹³ | 1.20 × 10⁻¹⁵ |
| 12³ | HLLC | 2 | 1.45 × 10⁻¹⁴ | 9.27 × 10⁻¹³ | 5.09 × 10⁻¹⁵ |
| 16³ | LLF | 1 | 7.11 × 10⁻¹⁵ | 7.63 × 10⁻¹³ | 8.63 × 10⁻¹⁶ |
| 16³ | HLLC | 1 | 8.99 × 10⁻¹⁵ | 1.13 × 10⁻¹² | 1.54 × 10⁻¹⁵ |

All six radial expansion controls also finished one dynamical time with no retries. Their peak RMS radius growth agreed with the previous test to the saved precision. The maximum fractional energy drift in those cases was 3.92 × 10⁻¹⁶.

The local checks included a near-capacity impulse, unequal quadrature weights, an all-vacuum box, a deliberately excessive impulse, oblique translation, and supersonic outflow through each face with two tangential velocity components. For outflow, the mass-normalized momentum residual including the escaping flux stayed below 1.2 × 10⁻¹⁶. The focused momentum tests also passed with address, leak and undefined-behavior sanitizers.

## Reproduction and related work

The standalone benchmark uses AstroTiger headers from `21360a7`. I built it with GCC 13 on Sagan and checked the executable SHA-256 on MrCharlie before running the 36 cases there. Each trajectory used a single CPU. With the current driver, `momentum original` selects linear momentum alone and `unprojected original` reproduces the control.

```sh
g++-13 -std=c++23 -O3 -DNDEBUG -march=x86-64-v3 -ffp-contract=off \
    -Iinclude benchmark/nodal_star_3d.cpp -lfftw3 -o star3d
./star3d LLF 16 boost wb 1 0.48 positive momentum original
./star3d HLLC 16 boost wb 1 0.48 positive momentum original
./star3d LLF 16 boost wb 1 0.48 positive unprojected original
```

[Mullen, Hanawa and Gammie, §3.2, equations 69–71](https://arxiv.org/pdf/2012.01340#page=11) remove net force from Poisson residuals with a uniform acceleration. [Käppeli’s review](https://pmc.ncbi.nlm.nih.gov/articles/PMC9581881/) discusses the gravitational stress formulation and hydrostatic balance. Here the correction targets the measured defect of the complete limited update and is weighted by local thermal capacity. I found no close precedent combining this particular impulse bound, the nodal limiter and an isolated stellar vacuum surface.

[Matched runs and diagnostics](results/nodal_momentum_mrcharlie.csv)
