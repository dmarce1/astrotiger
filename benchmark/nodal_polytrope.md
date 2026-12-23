# Holding a self-gravitating polytrope in equilibrium

**MrCharlie · Spherical Euler–Poisson · Polytropic index 3/2 · Cubic nodal DG · SSPRK(10,4)**

**Both internal fluxes held the discrete star for 100 dynamical times at 32 and 64 radial elements.** At 64 elements the largest density change anywhere in the star was 1.55 × 10⁻¹³ with LLF and 3.16 × 10⁻¹³ with HLLC. On the coarsest grid HLLC held and LLF drifted. In the pure finite-volume test at 32 elements the order reversed. I would keep both options and resolve the steep outer layers before relying on either one.

## With the normal limiter

The table shows maxima over **every full step and every node** through 100 dynamical times. Density and pressure changes are maximum absolute deviations in code units, with initial central density 1 and central pressure 0.4. The Mach number uses the sound speed at the same point and time as the velocity. The starting profile satisfies hydrostatic balance with the discrete gravitational field to roundoff.

| Elements | Flux | Max Δρ | Max Δp | Max speed | Max Mach |
| :-- | --: | --: | --: | --: | --: |
| 16 | LLF | 3.59 × 10⁻⁴ | 2.39 × 10⁻⁴ | 0.0214 | 0.492 |
| 16 | HLLC | 8.74 × 10⁻¹⁴ | 1.86 × 10⁻¹⁴ | 6.35 × 10⁻¹³ | 1.47 × 10⁻¹¹ |
| 32 | LLF | 1.62 × 10⁻¹³ | 1.62 × 10⁻¹⁴ | 6.88 × 10⁻¹³ | 1.59 × 10⁻¹¹ |
| 32 | HLLC | 1.69 × 10⁻¹³ | 4.26 × 10⁻¹⁴ | 1.05 × 10⁻¹² | 2.42 × 10⁻¹¹ |
| 64 | LLF | 1.55 × 10⁻¹³ | 1.50 × 10⁻¹⁴ | 2.93 × 10⁻¹³ | 6.78 × 10⁻¹² |
| 64 | HLLC | 3.16 × 10⁻¹³ | 7.27 × 10⁻¹⁴ | 8.07 × 10⁻¹³ | 1.87 × 10⁻¹¹ |

At 64 elements both solvers took 38,000 full steps with no retries or positivity rescales. The limiter reduced the correction on 280,332 internal faces for LLF and 229,797 for HLLC, counting repeated stage evaluations. Maximum pointwise fractional density changes were 1.46 × 10⁻¹¹ and 4.67 × 10⁻¹¹ respectively. Relative total energy drift stayed below 9.14 × 10⁻¹⁴ and relative mass drift below 3.28 × 10⁻¹⁴. The small difference between fluxes at this resolution is consistent with accumulated roundoff.

At 16 elements the first LLF output with an absolute density change above 10⁻¹⁰ occurred at 7.1 dynamical times. HLLC stayed near roundoff through 100. Increasing the number of steps per dynamical time from 100 to 190 kept LLF balanced through the 10 dynamical times tested at that step size. That shorter test does not establish long-term stability.

## How much does the initialization matter?

I also integrated the continuum Lane–Emden equation independently, then sampled that profile directly at the nodes. Sampling leaves a small mismatch in the discrete enthalpy plus potential. These runs measure how much the gas moves as a consequence. The table gives peaks through 10 dynamical times so all four grids can be compared.

| Elements | LLF Δρ | HLLC Δρ | LLF Mach | HLLC Mach |
| :-- | --: | --: | --: | --: |
| 16 | 1.22 × 10⁻⁴ | 5.04 × 10⁻⁵ | 0.402 | 0.144 |
| 32 | 2.13 × 10⁻⁶ | 2.13 × 10⁻⁶ | 4.01 × 10⁻⁴ | 2.61 × 10⁻⁴ |
| 64 | 1.33 × 10⁻⁷ | 1.33 × 10⁻⁷ | 4.56 × 10⁻⁶ | 3.20 × 10⁻⁶ |
| 128 | 1.33 × 10⁻⁸ | 1.33 × 10⁻⁸ | 2.66 × 10⁻⁷ | 1.62 × 10⁻⁷ |

At 64 elements both continuum runs reached the same peak density change to three significant digits. The peak had already been reached by 10 dynamical times and did not increase through 100. HLLC reduced peak Mach number by about 30% there. With 128 elements the peak density change fell to 1.33 × 10⁻⁸ in ten dynamical times. A tabulated continuum star should be equilibrated with the numerical gravity operator if roundoff balance is the goal.

## Controls and limiter stress tests

All rows below start from the 64-element discrete star and run for ten dynamical times. The unbalanced control retains self-gravity and the same energy accounting, with the hydrostatic subtraction turned off. The pulse adds a fractional pressure perturbation of 10⁻⁴ exp(−r²) and recomputes the tracer. Its changes are measured relative to that perturbed state.

| Case | LLF Δρ | HLLC Δρ | LLF Mach | HLLC Mach |
| :-- | --: | --: | --: | --: |
| Balanced | 3.28 × 10⁻¹⁴ | 4.72 × 10⁻¹⁴ | 6.78 × 10⁻¹² | 1.92 × 10⁻¹² |
| Unbalanced | 5.46 × 10⁻³ | 8.22 × 10⁻⁴ | 1.28 | 0.22 |
| Pressure pulse | 1.73 × 10⁻⁴ | 2.17 × 10⁻⁴ | 0.0372 | 0.067 |
| Density bounds everywhere | 3.21 × 10⁻¹⁴ | 4.21 × 10⁻¹⁴ | 9.89 × 10⁻¹³ | 1.18 × 10⁻¹¹ |
| Prescribed weights | 1.64 × 10⁻¹⁴ | 6.62 × 10⁻¹⁴ | 9.02 × 10⁻¹³ | 3.38 × 10⁻¹⁰ |
| Pure FV | 1.89 × 10⁻¹⁵ | 5.63 × 10⁻⁸ | 7.08 × 10⁻¹⁴ | 4.10 × 10⁻⁴ |

The nonzero response to the pulse includes an absolute change in potential of about 7.1 × 10⁻⁵ for both fluxes. The unbalanced control develops much larger velocities than the balanced equilibrium. Enabling the density bounds everywhere also held the discrete profile near roundoff at 32, 64 and 128 elements.

**Where balance failed.** With 32 elements and the entire update forced to finite volume, LLF stayed near roundoff and HLLC reached Mach 71 with 1,538 step subdivisions. With prescribed face factors cycling through 0, 0.37 and 1 and alternating element factors of 0.41 and 1, both solvers lost admissibility in the FV predictor. LLF stopped at 2.77 dynamical times and HLLC at 3.88. Halving the step still led to rejection at 2.74 and 4.66 respectively. These forced factors replace the normal face decisions.

Moving the reflecting wall from 3.64 to 3.55 raised the initial edge density from about 1.49 × 10⁻⁴ to 3.20 × 10⁻³. Both forced tests then held to within 2 × 10⁻¹⁴ in absolute density for ten dynamical times at 32 elements. This sensitivity implicates the treatment of the steep outer layer. Moving the wall also changes the physical problem. The experiments do not isolate a single cause. Algebraic cancellation at equilibrium alone gives no stability guarantee for perturbations.

## Numerical setup

- The model uses spherical symmetry with 4πG = 1, central enthalpy and density equal to one, γ = 5/3 and p = 0.4 ρ<sup>5/3</sup>. The gravitational boundary is isolated. A stationary reflecting wall confines the gas at radius 3.64, just inside the first zero of the Lane–Emden solution. There is no vacuum interface, artificial atmosphere, density reset or gravitational softening outside the central volume.
- The dynamical time is √(R³/GM), about 4.21545. The radial element width is R divided by the element count. The nominal step satisfies Δt c₀/Δr ≤ 0.16 for the initial central sound speed c₀ = √(2/3). Each tenth of a dynamical time contains an integer number of steps. Rejected steps recursively subdivide up to 12 levels. The first element uses four finite volumes because the usual r²-weighted Lobatto mass vanishes at the origin. All remaining elements use four Gauss–Lobatto nodes, the existing DG derivative prefix, troubled-line sensor, density budgets and elemental positivity factor.
- The field calculation sums spherical shells in two linear sweeps. Both copies of a shared endpoint see one potential and acceleration. The potential kernel is −1/max(rᵢ,rⱼ) with shell weights integrating r² dr in these units. The central shell has finite self-potential. A diagonal correction integrates a uniform sphere exactly while preserving weighted symmetry. The acceleration uses enclosed mass with a local partial-shell correction. Independent local checks against the uniform sphere and a direct sum gave absolute errors below 1.4 × 10⁻¹⁵. The largest measured relative reciprocity defect was below 3 × 10⁻¹⁷.
- The discrete initialization iterates ρᵢ = [1 + Φ(0) − Φᵢ]<sup>3/2</sup> using this same field operator. During evolution each forward Euler stage recomputes self-gravity from the accepted density. RK mixing combines the fields linearly. No stored equilibrium profile enters the update. The initial state is retained for diagnostics only.
- Both solvers use HLLC at element boundaries, with the existing local HLLE safeguard. In the balanced runs each element reconstructs a capped, static profile U∗ from a live hydrostatic anchor. LLF uses the jump in U − U∗ with the full-state wave speed. Internal HLLC computes HLLC(Uₗ,Uᵣ) − HLLC(U∗ₗ,U∗ᵣ) in every field. The code never calls a Riemann solver on a residual state. Both subtract the equilibrium pressure from DG and surface fluxes, use the residual density in the gravity source and the residual pressure in the radial geometry source. The FV predictor and each face correction cancel separately at equilibrium.
- Potential transport follows the limited mass flux. After a forward Euler update the gas energy receives −Δρ ΔΦ/2. Mixing two states with second weight t adds t(1−t) Δρ ΔΦ/2 to the interpolated gas energy. The solver checks raw internal energy, density and tracer after gravity work and stage mixing. Total energy includes gravitational binding energy ρΦ/2.

This is a standalone scalar experiment using the AstroTiger nodal operators and limiter components. It does not test a three-dimensional free surface, AMR, a production gravity solver or distributed execution. The flux choice in the main solver is unchanged.

## Reproduction

The base is AstroTiger `nodal_subcell_hllc` at `0129d2d`. I compiled the driver locally with GCC 13.4 and ran the polytrope cases on MrCharlie, a Xeon Gold 5118. The following commands reproduce the main pair from the checkout root.

```sh
g++-13 -std=c++23 -O3 -DNDEBUG -march=skylake-avx512 -ffp-contract=off \
    -Iinclude benchmark/nodal_polytrope.cpp -o nodal_polytrope
./nodal_polytrope LLF 64 discrete wb auto 100
./nodal_polytrope HLLC 64 discrete wb auto 100
```

For the smaller-step runs, replace 1.6 by 0.8 in the step-count formula. For the inner-wall runs, keep 1.6 and replace the radius 3.64 by 3.55. The summary includes both variants. Each rejected row records the last saved output and its status gives the actual rejection time. Outputs are spaced 0.1 dynamical times apart. The peak columns include the intervening full steps. The 10 and 100 dynamical time histories agree exactly wherever rerun with the same settings.

[Zhang, Xing and Endeve](https://arxiv.org/abs/2205.04448) developed energy-conserving, well-balanced spherical DG for Euler–Poisson. [Grosheintz-Laval and Käppeli](https://arxiv.org/abs/1807.04074) reconstruct local hydrostatic profiles. [Wu and Xing](https://doi.org/10.1137/20M133782X) use a modified HLLC flux for known hydrostatic equilibria. I found no exact precedent for this two-flux comparison with AstroTiger’s limiter. Wu and Xing’s positivity results do not automatically apply to a difference of two HLLC solves.

[MrCharlie summary and failure records](results/nodal_polytrope_mrcharlie.csv)
