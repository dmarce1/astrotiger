# Conservative gravity at a moving stellar surface

**MrCharlie · Three-dimensional nodal DG · Self-gravitating polytrope · Exact vacuum**

**Both HLLC and LLF finished every expansion and translation with the full repair.** Over one dynamical time the largest relative drift in gas plus gravitational energy was 5.09 × 10⁻¹⁶ at nominal CFL 0.48 and 9.48 × 10⁻¹⁶ at 0.24. Every accepted gas node retained positive thermal energy. No atmosphere, density reset or external energy source was used.

The most important result is where the repair has to act. Protecting the quadratic gravity and Runge–Kutta terms resolved the earlier 12³ translation failures and the 16³ LLF expansion failure. On 16³ the low-order predictor could itself run out of internal energy. Applying the same conservative transfer there resolved the remaining failures.

## Where the original update failed

There are 12 moving cases per comparison, covering two motions, three grids and two internal fluxes. At CFL 0.48 the **original scheme finished 7**, the **two quadratic repairs finished 9**, and the **full repair finished 12**. These are the stopping times in dynamical units for the cases that failed in at least one configuration. All other cases finished with every configuration.

| Motion | Grid | Flux | Original | Gravity and RK | Full repair |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Expansion | 16³ | LLF | 0.946 gravity | Finished | Finished |
| Expansion | 16³ | HLLC | Finished | 0.730 predictor | Finished |
| Translation | 12³ | LLF | 0 RK | Finished | Finished |
| Translation | 12³ | HLLC | 0 RK | Finished | Finished |
| Translation | 16³ | LLF | 0.158 predictor | 0.789 predictor | Finished |
| Translation | 16³ | HLLC | 0.632 predictor | 0.763 predictor | Finished |

A transfer can change later stage inputs and the sequence of retries. The HLLC expansion on 16³ is the clearest example. It passed originally and failed with just the two quadratic repairs. In the full scheme the predictor repaired 20 nonpositive candidates in that run.

## What happened to the star

The tables use the full repair at nominal CFL 0.48. Energy drift is the maximum absolute fractional change in ℰ over full steps. Splits count timestep subdivisions for insufficient thermal energy in a single element.

**Expansion.** The initial radial speed was 0.06 r/R. Growth measures the fractional increase in the mass-weighted RMS radius. “On new nodes” is the peak fraction of initial mass at nodes that started empty. It measures surface motion. Actual mass drift was below 10⁻¹⁶ across the 12 moving cases at this CFL.

| Elements | Flux | Peak growth | End growth | On new nodes | Splits | Peak energy drift |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 3.281% | 3.277% | 0.0100% | 0 | 3.14 × 10⁻¹⁶ |
| 8³ | HLLC | 3.233% | 3.228% | 0.0069% | 0 | 5.09 × 10⁻¹⁶ |
| 12³ | LLF | 3.896% | 3.896% | 0.1236% | 0 | 1.39 × 10⁻¹⁶ |
| 12³ | HLLC | 3.863% | 3.861% | 0.1075% | 0 | 1.76 × 10⁻¹⁶ |
| 16³ | LLF | 4.085% | 4.085% | 0.1452% | 0 | 1.34 × 10⁻¹⁶ |
| 16³ | HLLC | 4.054% | 4.053% | 0.1290% | 0 | 1.10 × 10⁻¹⁶ |

**Translation.** The imposed speed was 0.08 in the x direction. Lag is 100 × (1 − Δx measured / Δx expected), where the expected displacement is 0.08 times elapsed time. The expected displacement varies with the discrete stellar mass.

| Elements | Flux | Measured Δx | Expected Δx | Lag | Splits | Peak energy drift |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 0.30729 | 0.33267 | 7.63% | 1 | 2.27 × 10⁻¹⁶ |
| 8³ | HLLC | 0.30540 | 0.33267 | 8.20% | 2 | 1.19 × 10⁻¹⁶ |
| 12³ | LLF | 0.32633 | 0.33617 | 2.93% | 2 | 1.26 × 10⁻¹⁶ |
| 12³ | HLLC | 0.32534 | 0.33617 | 3.22% | 1 | 2.80 × 10⁻¹⁶ |
| 16³ | LLF | 0.33270 | 0.33744 | 1.40% | 4 | 1.56 × 10⁻¹⁶ |
| 16³ | HLLC | 0.33214 | 0.33744 | 1.57% | 2 | 1.28 × 10⁻¹⁶ |

LLF had a little less translation lag at every resolution. At 16³, the peak momentum change per unit initial mass was 0.000850 for LLF and 0.000942 for HLLC, or 1.06% and 1.18% of the imposed speed. HLLC had fewer splits at that resolution. The two expansion amplitudes differ by 0.030 percentage points there. Without a reference expansion solution this difference cannot rank their accuracy.

**Timestep sensitivity.** All 12 moving cases also completed at nominal CFL 0.24. Across all matched pairs, reducing CFL changed translation lag by at most 0.0037 percentage points and peak RMS growth by less than 0.001 percentage points. This sensitivity is small relative to the variation with grid spacing. Where the original runs finished, the full repair changed the final displacement by at most 7.97 × 10⁻⁷ in code units and peak fractional radius growth by at most 4.13 × 10⁻⁷.

**Equilibrium.** In six unperturbed controls at CFL 0.48 the repair never moved energy. There were no retries or incursions into vacuum. Maximum absolute density change was 9.77 × 10⁻¹⁵ and peak relative energy drift was 2.92 × 10⁻¹⁵ or less over one dynamical time.

## How much energy moved

The three count columns show candidate gas-node updates with nonpositive raw thermal energy before repair, summed over accepted stages at CFL 0.48. They can count the same node more than once. The transfer column sums positive adjustments across all repairs, including those for positive nodes below the reserve. The last column sums absolute element energy mismatches after redistribution. Both energy columns are divided by the magnitude of the initial total energy.

| Motion | Flux | Predictor | Gravity | RK | Transferred | Residual |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Expand 8³ | LLF | 0 | 0 | 0 | 0 | 0 |
| Expand 8³ | HLLC | 0 | 0 | 0 | 0 | 0 |
| Expand 12³ | LLF | 0 | 144 | 0 | 3.45 × 10⁻²⁶ | 2.85 × 10⁻²⁶ |
| Expand 12³ | HLLC | 0 | 144 | 0 | 9.26 × 10⁻²⁵ | 4.80 × 10⁻²⁵ |
| Expand 16³ | LLF | 0 | 144 | 0 | 2.94 × 10⁻²⁵ | 1.59 × 10⁻³⁴ |
| Expand 16³ | HLLC | 20 | 116 | 0 | 2.07 × 10⁻²⁵ | 3.58 × 10⁻²⁷ |
| Translate 8³ | LLF | 0 | 0 | 164 | 2.23 × 10⁻¹² | 1.91 × 10⁻²³ |
| Translate 8³ | HLLC | 0 | 0 | 96 | 3.51 × 10⁻¹³ | 9.72 × 10⁻²⁴ |
| Translate 12³ | LLF | 0 | 12 | 520 | 4.69 × 10⁻¹³ | 2.75 × 10⁻²⁴ |
| Translate 12³ | HLLC | 0 | 72 | 573 | 4.29 × 10⁻¹³ | 2.92 × 10⁻²⁴ |
| Translate 16³ | LLF | 32 | 0 | 1268 | 1.32 × 10⁻⁹ | 1.41 × 10⁻²⁴ |
| Translate 16³ | HLLC | 88 | 5 | 1336 | 3.91 × 10⁻⁹ | 2.91 × 10⁻²⁴ |

The gravity and RK terms accounted for 637 and 3,957 nonpositive candidates respectively. Their deficient nodes had densities at most 1.05 × 10⁻⁸ and 1.08 × 10⁻⁶. The predictor accounted for only 140 but required the largest transfers, reaching densities of 0.00312 relative to unit central density. Even in the largest case the cumulative transferred amount was below 4 × 10⁻⁹ of the initial energy magnitude. The largest cumulative absolute mismatch was 1.91 × 10⁻²³. When a transfer is smaller than one representable increment in every eligible donor, rounding can leave part of it uncompensated.

**Limits.** All 12 splits at CFL 0.48 and nine at 0.24 occurred during translations when an element lacked sufficient thermal energy. The smallest positive thermal energy densities were 4.71 × 10⁻⁴³ and 1.92 × 10⁻⁴⁹ respectively. In some nodes the thermal fraction of gas energy was only about 3.5 × 10⁻¹⁵. Positivity at those nodes gives little assurance of temperature accuracy. These tests establish the behavior of this moving star for one dynamical time.

## How the repair conserves energy

The benchmark evolves a three-dimensional index-3/2 polytrope in [−5, 5]³ with γ = 5/3, 4πG = 1, unit central density and an initially empty exterior. It solves for the initial discrete equilibrium, then adds the requested velocity and its kinetic energy. Each element has 4³ Gauss–Lobatto nodes. The interior uses the nodal DG flux limiter. The surface uses hydrostatically reconstructed finite volumes, chosen afresh at every stage. Both flux variants use HLLC at element faces. The internal subcell flux is the only flux choice that changes. The stellar surface can move into vacuum, and the outer box faces permit outflow.

With volume weights wᵢ, gas energy density Eᵢ and the live isolated potential Φᵢ, the conserved quantity for zero boundary flux is

**ℰ = Σᵢ wᵢ (Eᵢ + ρᵢ Φᵢ / 2).**

The FFT gravity operator is linear and symmetric in these weights. Transport with the limited mass flux accounts for the term Σᵢ wᵢ Φᵢ Δρᵢ in the change of binding energy. Forward Euler still needs a gas correction **cᵢ = −Δρᵢ ΔΦᵢ / 2** after the field solve. Mixing states A and B with fraction t of B needs **cᵢ = t(1 − t)(ρᴮᵢ − ρᴬᵢ)(Φᴮᵢ − Φᴬᵢ) / 2** so the mixed total energy equals the same convex combination of the inputs’ total energies. The code applies this to all three SSPRK(10,4) combinations and computes differences before overwriting an aliased input. Both corrections can be negative at individual nodes.

1. Form the usual candidate Yᵢ = Eᵢ + cᵢ. For a gas node let Kᵢ = |mᵢ|²/(2ρᵢ) and Iᵢ = Eᵢ − Kᵢ. Use the lower bound Fᵢ = Kᵢ + max(0.1 Iᵢ, 16 ε Kᵢ), capped at the valid starting Eᵢ. The 10% reserve follows the existing DG limiter. The ε term separates kinetic and total energy in floating point. Exact vacuum must end at Eᵢ = 0.
2. In the low-order predictor, the potential-energy flux and source work are already included. Take Yᵢ equal to that result. When its raw Iᵢ is nonpositive, size the reserve using 0.1 τᵢ<sup>γ</sup> and the same roundoff guard. The positive tracer only sets a target. The element must pay for the whole increase, and pressure is still computed from E − K.
3. Set dry energies to zero and raise deficient gas nodes to Fᵢ. Call the weighted sum of these changes D, and the weighted gas surplus S = Σᵢ wᵢ max(0, Yᵢ − Fᵢ). When 0 < D ≤ S, take the fraction D/S from every donor’s surplus. The weighted transfer sums to D − (D/S) S = 0. If dry nodes return a net surplus, distribute it in proportion to gas density. A last adjustment reduces any representable rounding mismatch while respecting the bounds.
4. If D exceeds S, or there is no recipient for a surplus, reject the stage and subdivide the timestep. Every accepted stage checks positive raw internal energy and tracer at gas nodes and a zero state in vacuum. The existing maximum subdivision depth is eight. Statistics roll back with rejected attempts.

Redistribution changes only E. It preserves the element’s intended gas energy integral up to rounding and leaves mass, momentum, the tracer and the field unchanged. The method needs 64 local bounds, no donor search outside the element and no extra Poisson solve. It does not establish an entropy inequality or positivity for arbitrary steps. Open boundaries can carry total energy out of the domain. The underlying hydrostatic reconstruction allows a small total momentum error.

## Checks and reproduction

The comparison uses a standalone scalar benchmark against AstroTiger headers at `0a10f6b`. One dynamical time is √(R³/GM), using R = 3.653754 and each discrete star’s quadrature mass. The requested step count is rounded up to an integer. Each SSPRK step uses ten forward Euler stages of length Δt/6. The same executable was built on Sagan with GCC 13 and FFTW and verified by SHA-256 on MrCharlie. Each trajectory ran on one CPU there. Simultaneous trajectories were used for numerical comparisons only.

Local tests exercised the 125-to-1 nodal volume ratio, positive and negative work assigned to an empty node, a gas node one representable increment above kinetic energy, insufficient energy, the predictor and both in-place and disjoint RK outputs. Checks against direct sums on all three grids gave potential and force differences below 1.6 × 10⁻¹⁵. Address, leak and undefined-behavior sanitizer checks passed on the focused tests and two steps of each 12³ translation.

```sh
g++-13 -std=c++23 -O3 -DNDEBUG -march=x86-64-v3 -ffp-contract=off \
    -Iinclude benchmark/nodal_star_3d.cpp -lfftw3 -o thermal
./thermal LLF 16 kick wb 1 0.48 positive unprojected original
./thermal HLLC 16 boost wb 1 0.48 positive unprojected original
```

The first argument after the CFL number selects the heat policy. This study used `original`, `quadratic` or `positive` (default). The first reproduces the earlier scheme. The second repairs only the forward Euler and RK quadratic terms. The third includes the predictor. The last two arguments disable the later momentum and mass transport corrections.

## Related work

[Maier, Shadid and Tomas](https://arxiv.org/abs/2207.07860) construct finite-element Euler–Poisson schemes with a discrete energy law and admissibility properties. [Zhang, Xing and Endeve](https://arxiv.org/abs/2205.04448) couple DG and RK discretizations for energy conservation and hydrostatic balance in spherical symmetry. [Liu, Buzzard and Zhang](https://arxiv.org/abs/2402.15645) use a constrained optimization to preserve internal-energy positivity and conservation for a DG Navier–Stokes update. I found no exact precedent for these three element-local repairs with a moving vacuum surface and this Cartesian nodal limiter.

[Matched runs and failure records](results/nodal_positive_gravity_mrcharlie.csv)
