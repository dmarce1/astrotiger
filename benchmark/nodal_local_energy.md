# Local energy redistribution for a moving star

**MrCharlie · 32³ Cartesian elements · Internal HLLC and LLF fluxes**

**Energy removed by the Courant limiter now stays in the origin element or crosses one face.** All four translations and both stationary controls reached t = 0.6 at the original timestep. Each accepted exactly 160 Euler stages, with zero timestep subdivisions, rotating-balance fallbacks or thermal shortfalls. No energy was returned through a global pool.

## Translation accuracy

The errors measure the L1 difference between numerical and reference density increments divided by the reference mass. The shell includes both sides of the translated free surface where |H_ref| ≤ 0.05. Global uses the entire domain. The old results are from the preceding MrCharlie sweep with global heat redistribution. The comparison includes the change to the first-pass threshold.

| Start | Flux | Old shell | Local shell | Shell change | Global error | Global change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| discrete | HLLC | 9.7902107e-05 | 9.7900543e-05 | -0.0016% | 0.0002441977 | -0.000837% |
| discrete | LLF | 9.3111159e-05 | 9.3110001e-05 | -0.00124% | 0.0002360783 | -0.000503% |
| continuum | HLLC | 0.00011910519 | 0.00011910316 | -0.0017% | 0.0003501962 | -0.000534% |
| continuum | LLF | 0.00011198512 | 0.00011198335 | -0.00158% | 0.0003399738 | -0.000542% |

The LLF shell error was 4.89% smaller than HLLC on the discrete star. The absolute centroid displacement errors were 3.74e-16 and 3.732e-16 respectively for HLLC and LLF, against an exact shift of 0.072.

The additional 24³ runs on Sagan had shell errors 0.0001115 for HLLC and 0.0001087 for LLF. At 32³ these decreased by 12.22% and 14.31%. These two resolutions test the direction of refinement over a short translation. They do not establish an asymptotic order.

## Well balance, positivity and conservation

Peak balance errors include open-boundary fluxes and are measured at every full step. Mass, total energy and angular momentum use the initial magnitudes as denominators. Total energy includes ½∫ρΦ dV. The linear momentum norm is divided by initial mass and has velocity units. The minimum positive thermal energy density includes the recorded stage checks and excludes dry nodes.

| Start | Flux | Mass | Energy | Linear | Angular | Min. thermal |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| discrete | HLLC | 5.148e-17 | 9.557e-17 | 6.52e-18 | 1.487e-17 | 1.438e-199 |
| discrete | LLF | 4.796e-17 | 6.244e-17 | 7.622e-18 | 1.713e-17 | 1.278e-291 |
| continuum | HLLC | 9.296e-17 | 1.213e-16 | 3.192e-18 | 2.82e-17 | 7.92e-195 |
| continuum | LLF | 7.182e-17 | 1.102e-16 | 2.544e-18 | 4.781e-17 | 1.67e-221 |
| steady | HLLC | 1.042e-17 | 4.689e-17 | 5.426e-18 | 2.371e-17 | 1.134e-14 |
| steady | LLF | 1.023e-17 | 4.512e-17 | 3.815e-18 | 1.213e-17 | 1.134e-14 |

The stationary 32³ stars had normalized density drift 1.42e-15 for HLLC and 1.688e-15 for LLF. All previously recorded endpoint diagnostics match the global version exactly. Both new transfer counters stayed at zero. All accepted wet states retained positive thermal energy. The smallest observed value was 1.278 × 10⁻²⁹¹. Positivity near vacuum has little absolute margin.

## Where the energy went

Returned is cumulative energy withdrawn over the 160 accepted stages, divided by the magnitude of the initial total energy. The first two percentages partition that amount. Reserve is the portion that needed the second pass and can occur in either category. Rounding sums the absolute per-element differences between planned and realized deposits, with the same normalization as returned energy.

| Start | Flux | Returned | Same element | One face | Reserve | Rounding |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| discrete | HLLC | 7.523e-11 | 99.9999% | 9.41269e-05% | 1.232e-06% | 4.896e-21 |
| discrete | LLF | 5.849e-11 | 99.8934% | 0.106609% | 6.992e-06% | 2.455e-21 |
| continuum | HLLC | 1.844e-10 | 98.9484% | 1.05164% | 1.546e-05% | 6.57e-21 |
| continuum | LLF | 5.825e-11 | 99.9958% | 0.0041527% | 2.788e-08% | 2.696e-21 |

The following counts are repeated element visits, including repeat visits to the same element on later stages. The last two columns are maxima at nodes in elements that received reserve energy. They are evaluated after momentum correction. The Courant sum uses the narrowest subcell in each of the three directions.

| Start | Flux | Used faces | Used reserve | Peak e | Peak Courant sum |
| --- | ---: | ---: | ---: | ---: | ---: |
| discrete | HLLC | 1,054,915 | 872,819 | 0.7941 | 0.854 |
| discrete | LLF | 720,435 | 584,710 | 0.7941 | 0.8538 |
| continuum | HLLC | 1,843,455 | 1,586,506 | 0.7949 | 0.8547 |
| continuum | LLF | 1,383,674 | 1,160,046 | 0.796 | 0.8547 |

The 32³ rounding diagnostic stayed below 7 × 10⁻²¹ of the initial total energy magnitude. This is an absolute budget check. In the smaller 24³ LLF control the entire withdrawal was only 1.63 × 10⁻⁷⁰ in these units, small enough that some individual deposits could not change their receiver in double precision.

## Additional checks on Sagan

A direct test placed two withdrawals on opposite sides of one receiver. It verified the transfer amounts with and without reserve use. A diagonal sink with ample spare energy capacity remained unchanged. Exhausting the common reserve triggered rejection despite that distant capacity. An unequal-weight, off-center test checked that a purely internal payment leaves all other elements’ gas energy unchanged. It also checked global mass, energy, impulse and torque.

All seven standalone checks passed. The motion test also passed AddressSanitizer and UndefinedBehaviorSanitizer. The 8³ axial and tilted equilibrium histories for both solvers over one dynamical time were byte-identical to the previous version. The revised 12³ continuum controls completed with no subdivisions for either solver.

**Run records.** SSH disconnected during the run. All six cases wrote the initial, midpoint and final rows. All six error logs were empty. The original launcher recorded successful exit for both stationary controls and the LLF continuum run. The CSV labels the other three rows `endpoint_verified` because their exit codes were unavailable. The archive retains the original logs and includes an independent checker.

## How the local transfer works

The [previous limiter](nodal_courant.md) returned the removed energy in proportion to capacity over the entire grid. The new version keeps the same hard ceiling on specific gas energy e = E/ρ and reserves 10% of that ceiling for local shortages. The 10% is an implementation choice. The transfer uses the current gas, the mesh and the Euler timestep. It never reads an equilibrium profile.

The unchanged Euler-stage limit is e★ = 0.9²/(16λ²), where λ = δt/(h/12) uses the narrowest LGL subcell. For γ = 5/3, Cauchy–Schwarz gives (Σ|vᵢ| + 3c)² ≤ 16e. Here λ = 0.24, so **e★ = 0.87890625**. The first pass uses e₀ = 0.9e★ = 0.791015625. Thermal and kinetic energy both enter E.

1. **Withdraw excess after gravity work.** For E > ρe₀, scale momentum and gas energy by f = ρe₀/E at fixed density, entropy tracer and potential. Kinetic energy K scales by f². The remaining thermal energy f(E − K) + f(1 − f)K is positive on an admissible input.
2. **Use the source element first.** For each element accumulate its quadrature-weighted withdrawal W, spare room R = Σw max(0, ρe₀ − E) and mass M. The element keeps min(W, R). If W exceeds R, only the excess is eligible to leave.
3. **Use only the six face neighbors.** Allocate the surplus in proportion to their unused room after their own withdrawals and earlier requests. A receiver cannot forward that deposit. Overlapping requests use a fixed element traversal order. This can affect the distribution when several elements compete for the same room.
4. **Handle a saturated neighborhood.** If a remainder D survives, assign an additional specific energy D/ΣM to the source and its wet face neighbors, with the sum over that patch only. Each recipient accumulates all such assignments. Reject the stage if they exceed e★ − e₀ at any receiver. No diagonal, second-hop or global energy transfer is available.
5. **Deposit and check.** Distribute the regular allocation in proportion to nodal room, then add the reserve increment times density. The impulse and torque projection uses the actual momentum changes and the smaller thermal reserve measured before the deposit. It adjusts momentum at fixed gas energy. Check positive thermal energy and retain the existing rejection and timestep retry paths.

The regular transfers return the amount taken, up to floating-point rounding. A reserve payment returns exactly ΣM × D/ΣM = D in exact arithmetic. Density and potential stay fixed during this transfer, so the gravitational part of total energy does not change. Previously implemented local heat corrections for the predictor, gravitational work and RK mixtures are unchanged.

**Locality applies to energy transfers.** The mass moment correction, impulse and torque projection still use global sums, and gravitational forces still use the isolated Poisson solution. The new heat transfer adds four long doubles per element, 2 MiB at 32³ on this build. It shares the two nodal passes used for the momentum projection and needs no additional Poisson solve. This is a single-process FFTW benchmark. No distributed halo protocol was tested.

## Why keep a reserve?

In exploratory 12³ HLLC continuum tests on Sagan, direct redistribution with the old single ceiling exhausted the source and its face neighbors on Euler stage 27. Adding edge and corner neighbors postponed the first overdraw to stage 34. A subcell-width-dependent ceiling also ran out of capacity. Those diagnostic runs stopped at the first infeasible request. Saturated gas at fixed density cannot accept more energy under the same ceiling, even when the amount is tiny.

The first pass now makes room in advance. The second pass adds only the residual needed and enforces the old ceiling. No density or pressure floor was added. The ceiling bounds Euler outputs. Subsequent RK gravitational mixing can change specific energy. These short tests do not prove general positivity or stability for arbitrarily hot flows or larger timesteps.

[Guermond and Wang, §2](https://people.tamu.edu/~guermond/PUBLICATIONS/Guermond_Wang_JCP_2024.pdf#page=3) move a bound violation to neighboring degrees of freedom in proportion to available capacity. [Berger and Giuliani](https://arxiv.org/abs/2005.05734) stabilize small cut cells by redistributing states over overlapping neighborhoods. I found no exact precedent for using the two local energy budgets with the rotating self-gravity and momentum projection here.

## Setup and reproduction

The 3D index-3/2 star has 4πG = 1, K = 0.4 and Ω = 0.09 about z. The box [−5, 5]³ has 32³ Cartesian elements with 4³ LGL nodes each and true vacuum outside the star. HLLC is the interelement solver in both cases. The discrete initialization solves for a rotating equilibrium on the mesh. The continuum control samples an independently computed axisymmetric profile. The integrator infers the equilibrium and boost from the initial gas.

Each run requests 16 SSPRK(10,4) steps to t = 0.6, with Δt = 0.0375 and Euler stage size δt = Δt/6. The imposed boost of +0.12 translates the star 0.072, or 0.2304 element widths. The stationary controls use zero boost. The [six-case MrCharlie CSV](results/nodal_local_energy_mrcharlie.csv) includes the midpoint, final errors and cumulative counters. The same runner checks positivity, the saved steps, accepted stage counts, balance errors and limiter activity.

The executable was built on Sagan with GCC 13 and run on MrCharlie. A separate build using the installed sources produced an identical executable code section. To reproduce in an empty directory, set `AT` to the AstroTiger checkout. The profile generator uses NumPy and SciPy. Select available CPUs for the six serial jobs.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 "$AT/benchmark/nodal_surface_profile.py" > profile.txt
g++-13 -std=c++23 -O3 -DNDEBUG -march=x86-64-v3 -ffp-contract=off \
    -I"$AT/include" "$AT/benchmark/nodal_surface_accuracy.cpp" -lfftw3 -o study
python3 -B "$AT/benchmark/nodal_local_energy.py" run full ./study 2 3 4 5 6 7 > full.txt
python3 -B "$AT/benchmark/nodal_local_energy.py" check full summary.csv
```

To run just the primary pair, use `./study HLLC 32 full 16 .12 .6 discrete` and repeat with `LLF`. The additional 24³ Sagan controls use 12 steps. Build `benchmark/check_motion.cpp` with the same options for the locality and overlap tests. Keep gradual underflow enabled.
