# Fixing translation lag at a free stellar surface

**MrCharlie · 3D Cartesian nodal DG · Self-gravity · Exact exterior vacuum**

**The directed correction brought center-of-mass lag down to roundoff for both LLF and HLLC.** It changes the internal mass fluxes in surface elements according to the current momentum. It has no target position or velocity. The global mass moment is constrained by construction, so the independent accuracy tests are the translated density profile and deviations from a uniform velocity.

## Translation after one dynamical time

The star starts in its discrete equilibrium, moving at 0.08 along x. The expected displacement is 0.08 √(R³/GM), with continuum radius 3.653754 and each grid’s initial quadrature mass. The free surface can move into the surrounding vacuum. The computational box is open. No momentum escaped during these translations.

The control uses the previous well-balanced energy and momentum corrections. The directed variant adds surface transport. Time integration uses SSPRK(10,4). The nominal full-step CFL in this table is 0.48. Old lag is a percentage. The three columns to its right are dimensionless fractions. New relative lag is the absolute displacement error divided by expected travel. The other two columns show maximum relative changes in total momentum and in gas plus gravitational energy over all full steps.

| Grid | Flux | Expected Δx | Old lag | New relative lag | ΔP / P₀ | Energy drift |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 0.332671 | 5.655% | 7.67 × 10⁻¹⁷ | 7.18 × 10⁻¹⁷ | 1.80 × 10⁻¹⁶ |
| 8³ | HLLC | 0.332671 | 6.163% | 1.43 × 10⁻¹⁷ | 2.67 × 10⁻¹⁷ | 1.43 × 10⁻¹⁶ |
| 12³ | LLF | 0.336166 | 2.021% | 2.49 × 10⁻¹⁶ | 2.08 × 10⁻¹⁷ | 1.64 × 10⁻¹⁶ |
| 12³ | HLLC | 0.336166 | 2.248% | 1.07 × 10⁻¹⁶ | 1.35 × 10⁻¹⁷ | 1.73 × 10⁻¹⁶ |
| 16³ | LLF | 0.337439 | 0.908% | 8.06 × 10⁻¹⁷ | 5.85 × 10⁻¹⁷ | 1.40 × 10⁻¹⁶ |
| 16³ | HLLC | 0.337439 | 1.027% | 1.37 × 10⁻¹⁶ | 4.08 × 10⁻¹⁷ | 1.47 × 10⁻¹⁶ |

Across all 12 directed translations at both CFLs, the largest final relative displacement error was 2.49 × 10⁻¹⁶. The peak relative errors were below 9.55 × 10⁻¹⁷ in mass, 1.29 × 10⁻¹⁶ in linear momentum and 4.13 × 10⁻¹⁶ in total energy. The smallest monitored internal energy density in gas remained positive at 1.54 × 10⁻⁴⁸. Exact vacuum is allowed. All saved control samples matched the earlier momentum runs in every common column.

At 16³ and CFL 0.48, the accumulated transport corrections corresponded to displacements of 0.003966 for LLF and 0.003657 for HLLC. The limited DG interior contributed less than 0.03% of either correction in magnitude. The surface fluxes accounted for the rest. These are time integrals along the corrected trajectories, which evolve differently from the controls.

## Does the star keep its shape?

The four density columns show the **integrated absolute density error as a percentage of initial mass**. The reference is the initial discrete equilibrium shifted by the expected displacement. I evaluated the initial potential by cubic interpolation along x and recovered density from the same hydrostatic relation with zero exterior density. This comparison includes interpolation and quadrature errors. The sampled reference mass differs by at most 0.028% at the final time. RMS velocity errors are mass-weighted vector differences from the imposed velocity, in code units.

| Grid | Flux | Old | Pooled | Local | Directed | RMS Δv old | RMS Δv directed |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 1.513% | 1.722% | 1.051% | 1.052% | 0.00785 | 0.00431 |
| 8³ | HLLC | 1.639% | 2.179% | 1.607% | 1.603% | 0.00966 | 0.00704 |
| 12³ | LLF | 0.939% | 0.879% | 0.591% | 0.585% | 0.00512 | 0.00249 |
| 12³ | HLLC | 1.041% | 1.124% | 0.851% | 0.845% | 0.00642 | 0.00394 |
| 16³ | LLF | 0.524% | 0.480% | 0.326% | 0.320% | 0.00375 | 0.00180 |
| 16³ | HLLC | 0.601% | 0.643% | 0.469% | 0.462% | 0.00491 | 0.00302 |

**For this problem I would use directed transport with LLF inside elements.** At 16³, it lowered the density error by 39.0% and the RMS velocity error by 52.0% relative to the LLF control. HLLC lowered them by 23.0% and 38.5% relative to its control. The improvements persist at 12³. The bulk constraint alone is insufficient for accurate translation. The pooled allocation also eliminates the lag, yet increases the HLLC density error at all three resolutions. Even with the directed rule, some dilute gas has large velocity errors. The peak Mach number at densities of at least 10⁻⁶ was 9.70 on 16³ with HLLC at CFL 0.24. This measures speed in the grid frame divided by the local sound speed, which becomes small at the free surface.

## Timestep sensitivity

These maxima are absolute relative displacement errors at the saved checkpoints. The last column gives the number of timestep subdivisions for CFL 0.48 and 0.24. The smaller CFL uses approximately half the timestep.

| Grid | Flux | Max lag at 0.48 | Max lag at 0.24 | ρ error at 0.24 | Splits 0.48 / 0.24 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 4.40 × 10⁻¹⁶ | 1.06 × 10⁻¹⁵ | 1.153% | 0 / 1 |
| 8³ | HLLC | 9.71 × 10⁻¹⁶ | 1.41 × 10⁻¹⁵ | 1.726% | 2 / 0 |
| 12³ | LLF | 3.22 × 10⁻¹⁶ | 6.00 × 10⁻¹⁶ | 0.602% | 0 / 0 |
| 12³ | HLLC | 5.12 × 10⁻¹⁶ | 9.64 × 10⁻¹⁶ | 0.863% | 1 / 1 |
| 16³ | LLF | 5.49 × 10⁻¹⁶ | 1.62 × 10⁻¹⁵ | 0.333% | 7 / 0 |
| 16³ | HLLC | 2.57 × 10⁻¹⁶ | 3.21 × 10⁻¹⁶ | 0.481% | 1 / 1 |

Halving the timestep kept the center of mass accurate. The improvement in density error relative to the corresponding control held in 11 of 12 translations across the two CFLs. The exception was HLLC at 8³ and CFL 0.24, where the error grew from 1.639% to 1.726% (5.3% larger).

All 14 directed subdivisions were caused by insufficient thermal energy for the existing repair. The new moment budget never ran out. LLF at 16³ and CFL 0.48 needed seven subdivisions in 38 nominal steps, up from three in the control. HLLC needed one, down from two. These tests do not measure a maximum stable CFL.

## Equilibrium and expansion

All three corrected variants were tested with both fluxes at rest and with an initial radial velocity 0.06 r/R. Rest durations are in dynamical times. The rest columns report the directed method’s peak absolute density change and peak relative total-energy drift. The two growth columns give peak fractional growth of the RMS radius during one dynamical time of expansion.

| Grid | Flux | Rest duration | Rest Δρ | Rest ΔE / E | Growth, local | Growth, directed |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 5 | 1.45 × 10⁻¹⁴ | 3.58 × 10⁻¹⁵ | 4.504% | 3.281% |
| 8³ | HLLC | 5 | 1.79 × 10⁻¹⁴ | 1.85 × 10⁻¹⁵ | 4.530% | 3.233% |
| 12³ | LLF | 2 | 1.24 × 10⁻¹⁴ | 1.28 × 10⁻¹⁵ | 4.428% | 3.896% |
| 12³ | HLLC | 2 | 1.28 × 10⁻¹⁴ | 4.75 × 10⁻¹⁵ | 4.453% | 3.863% |
| 16³ | LLF | 1 | 7.11 × 10⁻¹⁵ | 6.28 × 10⁻¹⁶ | 4.399% | 4.085% |
| 16³ | HLLC | 1 | 9.10 × 10⁻¹⁵ | 1.58 × 10⁻¹⁵ | 4.406% | 4.054% |

At rest no gas entered vacuum and there were no retries. No expansion case with directed transport required subdivision. The directed rule matched the peak radius growth from the earlier uncorrected transport to the saved precision on all six expansion cases. The local rule alone introduced opposing currents and inflated that growth, especially on the coarsest grid.

**Additional checks on Sagan.** The focused tests cover opposing requests, near-capacity transfers in three directions, uphill work, unequal nodal volumes, exact vacuum, an infeasible budget, and flow through the two x boundaries. A five-step oblique translation with velocity (−0.04, 0.06, −0.03) tests both signs and all three coordinates. The maximum component error was below 4.30 × 10⁻¹⁷ in code length units. The entire focused suite passed with address, leak and undefined-behavior sanitizers.

At two dynamical times the four 8³ and 12³ directed translations at CFL 0.48 had final relative lag below 1.83 × 10⁻¹⁶. The 12³ density errors were 0.607% with LLF and 1.017% with HLLC. The corresponding thermal subdivisions grew to 30 and 20 over 58 nominal steps. At rest over 20 dynamical times on 8³, peak absolute density drift was 5.37 × 10⁻¹⁴ for LLF and 7.77 × 10⁻¹³ for HLLC. Both 12³ rest runs stayed below 3.78 × 10⁻¹⁴ over five dynamical times. All four rest runs kept vacuum empty and needed no retries.

## What the flux correction enforces

The test starts from a discrete index-3/2 polytrope in [−5, 5]³ with γ = 5/3, unit central density, live isolated self-gravity and exact exterior vacuum. Each cubic element uses 4³ Gauss–Lobatto nodes. Elements whose minimum density is at most 2% of their maximum use the finite-volume surface update. Elsewhere the method applies limited DG corrections. Both schemes use HLLC on element boundaries. The LLF or HLLC choice applies to the internal subcell fluxes.

Let Xₐ = Σᵢ wᵢ xᵢₐ ρᵢ be a component of the mass moment and Pₐ = Σᵢ wᵢ mᵢₐ be the corresponding momentum. In a closed system dXₐ/dt = Pₐ. With outward mass flux, subtract its position-weighted boundary integral. A shared mass flux F across an internal subcell face with area A contributes A (xᵣ − xₗ) F to the moment rate. Neighboring element traces coincide, so transfers across element boundaries contribute zero to the volume sum. The actual exterior flux remains in the update.

For every forward Euler stage of length δt the driver measures the difference

**Dₐ = δt (Pₐ − Σ internal A (xᵣ − xₗ) F)**

using the *input* momentum and the *accepted* internal fluxes. This includes the effect of the DG face limiter and the final element positivity factor. All three components are computed from live data. Neither a reference stellar profile nor an imposed displacement enters the correction.

### Moving gas over an internal FV face

After limiting and before recomputing gravity, consider moving mass μ from node i to adjacent node j in the same FV element. Both nodes must already contain gas. This adds μ (xⱼ − xᵢ) to the mass moment. The donor sends the same fraction of its mass, vector momentum, gas energy and tracer. The nodal density changes are −μ/wᵢ and +μ/wⱼ. The volume weights are essential.

Use the larger of the two old potentials as the face potential. On an uphill transfer the donor also pays μ (Φⱼ − Φᵢ). Downhill the receiver gains μ (Φᵢ − Φⱼ). Thus the gas energy change summed over the pair is −μ (Φⱼ − Φᵢ). This is exactly minus the old potential times the mass change, summed over both nodes.

For gas internal energy density Iᵢ = Eᵢ − |mᵢ|²/(2ρᵢ), the allowed directed mass is

**Cᵢⱼ = 0.3 min(wᵢρᵢ, wⱼρⱼ) Iᵢ / (Iᵢ + ρᵢ max(0, Φⱼ − Φᵢ)).**

An element uses one sign per coordinate, so each node has at most three outgoing transfers. Each consumes at most 30% of its initial mass and 30% of its initial internal energy including any potential rise. Applying them simultaneously leaves at least 10% of both before incoming packets and subsequent gravity work. Mixing incoming positive states preserves admissibility. Dry nodes remain untouched by this correction. The original Riemann update can still wet them.

### Choosing transfers

For each element, sum Cᵢⱼ times the positive node separation in each direction to obtain its signed interval [−L, R] of possible moment changes. The **local** rule clips the element’s own missing moment to [−0.04 L, 0.04 R]. This empirical 4% limit applies to the first allocation only. In an early, unrestricted local trial on Sagan, both 12³ translations eventually generated a negative density in the next low-order predictor. Limiting the first allocation resolved those failures in the measured cases.

The **directed** rule uses the sign of the net defect Dₐ. It discards local requests in the opposite direction. Write Lₑ for the magnitude of each retained, clipped request and Cₑ for the full capacity in that direction. Let T = |Dₐ|, W = Σ Lₑ and C = Σ Cₑ.

- When T = 0, transfer nothing. When 0 < T ≤ W, assign T Lₑ / W to element e.
- If W < T ≤ C, assign Lₑ + (T − W) (Cₑ − Lₑ) / (C − W).
- If T > C, the current surface cannot supply enough admissible transport. Retry with a smaller step.

Both allocations sum to T, and every element stays within its interval. All transfers use the sign of Dₐ. The rule removes the canceling mass currents that arise if each element tries to transport its own defect even during symmetric expansion.

For comparison the **local** rule keeps preferences of both signs and uses spare capacity in the required direction to balance the remainder. The **pooled** rule sets all preferences to zero. Within an element, transfers use the same fraction of each applicable face’s capacity in a given direction. Gas moves only between neighbors in the same element. A shared sum determines how much each element contributes.

The final density goes through the original isolated gravity solve. The forward Euler correction −Δρ ΔΦ/2 and the corresponding RK quadratic terms use that density and its potential. The conservative energy repair and thermal bound on the net momentum correction remain active. In equilibrium the mass fluxes and momentum vanish, so the new correction vanishes in exact arithmetic. In floating point the tests check positivity after every transfer and after the existing repairs. Infeasible capacity or an inadmissible state triggers timestep subdivision, up to the existing limit of eight levels.

**Limits.** This is a global first-moment constraint using local FV transfers. A grid with too few wet FV neighbors can lack capacity. In particular this rule is intended for a star with a resolved FV surface. It does not impose a local maximum principle on the changed FV densities, guarantee angular momentum conservation, or establish formal order in time. A distributed implementation would need a reduction of the three net defects, six directional preferences and six directional capacities per Euler stage, in addition to the existing momentum correction. The standalone benchmark has no additional gravity solve.

## Related work and reproduction

[Ván and coauthors](https://arxiv.org/pdf/1510.03900#page=14) relate the motion of the center of mass to the equality of mass flux and momentum density. [Kuzmin and coauthors](https://doi.org/10.1016/j.jcp.2010.08.009) constrain coupled variables in conservative gas-dynamics transfers. [Lin and Chan](https://arxiv.org/pdf/2306.12663#page=6) impose a linear constraint on DG subcell limiting coefficients for entropy control. I found no direct precedent for this particular mass-moment constraint at an isolated stellar vacuum surface.

The comparison uses the standalone Cartesian benchmark against AstroTiger headers at `dfa76a8`. GCC 13 and double-precision FFTW were used. The two binaries built on Sagan were verified by SHA-256 on MrCharlie. The directed variant was added for the second batch. Each case used one CPU. The transport argument selects `directed`, `local`, `pooled` or `original`. The current driver defaults to `directed`. Select `original` explicitly for the control.

```sh
g++-13 -std=c++23 -O3 -DNDEBUG -march=x86-64-v3 -ffp-contract=off \
    -Iinclude benchmark/nodal_star_3d.cpp -lfftw3 -o star3d
./star3d LLF 16 boost wb 1 0.48 positive momentum directed
./star3d HLLC 16 boost wb 1 0.48 positive momentum directed
./star3d LLF 16 boost wb 1 0.48 positive momentum original
```

[Matched runs and diagnostics](results/nodal_transport_mrcharlie.csv)
