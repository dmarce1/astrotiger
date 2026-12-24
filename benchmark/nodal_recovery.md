# Recovering rotational balance from the gas

**AstroTiger · Three-dimensional nodal Euler–Poisson benchmark · MrCharlie**

The new `auto` mode reconstructs a uniformly rotating, isentropic star using **only five volume integrals** of the gas. Its inputs are the mass, the integrated entropy tracer and the three components of angular momentum. The evolution receives no equilibrium profile, prescribed angular velocity, rotation axis, central density or potential.

After one dynamical time on the 16³ mesh, the mass-normalized density L1 change with local roundoff matching was **0 with LLF** and **0 with HLLC**. In the earlier hydrostatic-only comparison, it was 0.7879% and 0.9624%. Both calculations conserve angular momentum. The new method also holds the stellar profile in place. The equilibrium runs required no fallback stages or timestep subdivisions.

**How to read the zeros.** The code treats an element as having zero perturbation when its gas and gravitational fields are indistinguishable from the independently recovered model to the tolerance below. The unfiltered comparisons show the sensitivity to this choice.

## Equilibrium on MrCharlie

Each run uses an isolated index-3/2 polytrope on [−5, 5]³ with a free surface, open boundaries, no atmosphere, γ = 5/3 and G = 1/(4π). Each cubic element carries 4³ Legendre–Gauss–Lobatto nodes. The equilibrium is steady in inertial coordinates, with nonzero gas velocity. The solver uses a live isolated FFT gravity solve, the nodal DG limiter, the hydrostatic FV surface treatment, directed first-moment transport, conservative thermal repair, and impulse and torque corrections in SSPRK(10,4). Nominal CFL is 0.48.

HLLC is used between elements in every case. The labels select the Riemann solver on internal subcell faces. Both use the additional surface term below. FV applies where the minimum density is at most 2% of the local maximum in either the gas or the reconstructed model.

### Axial rotation

The test generator creates an oblate star with Ω = (0, 0, 0.09) using its own central-enthalpy iteration. The recovery is separate. The earlier columns are density L1 changes from the hydrostatic-only, angular-conserving MrCharlie controls at `57685a0`. The axial table reports new L1 values as **fractions**. Peak Δρ is the largest pointwise change in units of the initial central density.

| Grid | Earlier LLF | Earlier HLLC | LLF L1 | HLLC L1 | LLF peak Δρ | HLLC peak Δρ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | 2.2643% | 2.5180% | 0 | 0 | 0 | 0 |
| 12³ | 1.2684% | 1.4878% | 0 | 0 | 0 | 0 |
| 16³ | 0.7879% | 0.9624% | 0 | 0 | 0 | 0 |

### Different axes, spin rates and durations

Oblique runs use Ω = (0.03, 0.06, 0.06). Reverse runs use Ω = (0, 0, −0.06). The static case tests recovery at zero spin. Time is measured in dynamical units using the nonrotating Lane–Emden radius and the actual mass. A single dynamical time here spans only about 6% of a turn.

| Case | Grid | Time | LLF peak Δρ | HLLC peak Δρ | LLF ΔE | HLLC ΔE |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Oblique | 8³ | 1 | 0 | 0 | 0 | 0 |
| Reverse | 8³ | 1 | 0 | 0 | 0 | 0 |
| Static | 8³ | 1 | 0 | 0 | 0 | 0 |
| Full turn | 8³ | 17.2161 | 0 | 0 | 0 | 0 |
| Oblique turn | 8³ | 17.216 | 0 | 0 | 0 | 0 |
| Oblique | 12³ | 1 | 0 | 0 | 0 | 0 |
| Reverse | 12³ | 1 | 0 | 0 | 0 | 0 |
| Oblique | 16³ | 1 | 0 | 0 | 0 | 0 |

The four 8³ axial and oblique long runs covered one full turn each, 414 timesteps or 4,140 Euler stages. Peak density changes were 0 and 0 for axial LLF and HLLC. These tests measure stationarity of an Eulerian profile. Tracking a material point through one revolution would require a separate tracer.

The full-turn results use the local cancellation rule below. With that rule disabled, the peak density change for axial rotation on MrCharlie was 3.21 × 10⁻¹⁴ for LLF and 3.09 × 10⁻¹⁰ for HLLC. In a separate Sagan test of unfiltered oblique rotation through a full turn, the peaks reached 3.49 × 10⁻⁴ and 4.10 × 10⁻⁴. This dependence on the treatment of roundoff matters when interpreting the zeros.

## Do perturbations evolve?

The pulse adds a radial velocity 0.02 x / R, where R is the nonrotating radius. The two-lobed case multiplies the density by 1 + 0.04 (x² − y²) / R² while retaining the velocity and polytropic constant, then recomputes the gravitational field. The recovery runs **after** applying the perturbation. Separate `spinwb` controls get the unperturbed equilibrium explicitly.

In the table, “L1 gap” is the maximum absolute difference between the two runs' mass-normalized density-change diagnostics at the same saved times. This compares two scalar histories. Relative ΔL is the peak vector angular momentum error including boundary torque. Splits count timestep subdivisions. Fallbacks count individual Euler stages recomputed without the rotating subtraction.

| Grid | Flux | Case | Density L1 | L1 gap | Relative ΔL | Fallbacks | Splits |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | Pulse | 1.7546% | 1.00 × 10⁻¹⁴ | 2.56 × 10⁻¹⁷ | 0 | 0 |
| 8³ | LLF | Two lobes | 0.6573% | 2.15 × 10⁻¹³ | 9.60 × 10⁻¹⁸ | 0 | 0 |
| 8³ | HLLC | Pulse | 1.7019% | 0 | 2.92 × 10⁻¹⁷ | 0 | 0 |
| 8³ | HLLC | Two lobes | 0.6625% | 8.70 × 10⁻¹⁴ | 1.77 × 10⁻¹⁷ | 0 | 0 |
| 12³ | LLF | Pulse | 2.4304% | 4.00 × 10⁻¹⁴ | 1.80 × 10⁻¹⁷ | 0 | 0 |
| 12³ | LLF | Two lobes | 0.6552% | 5.66 × 10⁻⁵ | 2.62 × 10⁻¹⁷ | 17 | 7 |
| 12³ | HLLC | Pulse | 2.3942% | 4.22 × 10⁻¹² | 1.65 × 10⁻¹⁷ | 0 | 0 |
| 12³ | HLLC | Two lobes | 0.6562% | 1.38 × 10⁻⁵ | 2.49 × 10⁻¹⁷ | 25 | 7 |
| 16³ | LLF | Pulse | 2.7067% | 3.13 × 10⁻¹² | 2.58 × 10⁻¹⁷ | 0 | 0 |
| 16³ | LLF | Two lobes | 0.7029% | 9.92 × 10⁻⁵ | 5.12 × 10⁻¹⁷ | 128 | 9 |
| 16³ | HLLC | Pulse | 2.6903% | 1.65 × 10⁻¹¹ | 1.65 × 10⁻¹⁷ | 0 | 1 |
| 16³ | HLLC | Two lobes | 0.7036% | 7.70 × 10⁻⁵ | 3.00 × 10⁻¹⁷ | 163 | 21 |

The off-axis density moment 2 Σ w ρ x y / Σ w ρ₀ |x|² measures the evolution of the initially axis-aligned pair of lobes. At 16³ its final value was 1.54 × 10⁻³ for LLF and 1.52 × 10⁻³ for HLLC, starting at zero by symmetry. The largest difference in this diagnostic between automatic and supplied models was 2.86 × 10⁻⁶. The controls assess agreement with the earlier way of providing the reference. There is no exact transient solution for these tests.

### Small perturbation and stability

A radial kick of only 10⁻⁹ at radius R exposed a surface instability. In the original subtraction, both the inferred and supplied profiles amplified the signal on the coarse grid. The local roundoff treatment alone could hold the steady state but did not control the perturbation. The final code combines that treatment with the additional dissipative flux described below. On 8³ this reduced the peak density response by more than four orders of magnitude for both solvers.

The earlier small-pulse runs used Sagan and the original subtraction with automatic recovery. The final columns use MrCharlie and include the supplied-model control with the same surface term. All span three dynamical times.

| Grid | Flux | Earlier peak Δρ | New peak Δρ | Supplied peak Δρ | Final velocity RMS |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 2.81 × 10⁻⁵ | 1.52 × 10⁻⁹ | 1.52 × 10⁻⁹ | 1.61 × 10⁻¹⁰ |
| 8³ | HLLC | 6.72 × 10⁻⁵ | 1.63 × 10⁻⁹ | 1.62 × 10⁻⁹ | 1.83 × 10⁻¹⁰ |
| 12³ | LLF | — | 1.62 × 10⁻⁷ | 1.62 × 10⁻⁷ | 9.75 × 10⁻⁹ |
| 12³ | HLLC | — | 1.62 × 10⁻⁷ | 1.62 × 10⁻⁷ | 9.74 × 10⁻⁹ |

On 12³ the tiny pulse showed larger pointwise growth than on 8³. The largest density L1 change on 12³ was 1.27 × 10⁻⁹. Both versions show the effect. The equilibrium tests establish stationarity within the stated tolerances. Long-time stability for general perturbations remains open.

An instrumented replay on Sagan located both maxima at step 108, at (0.83333, −3.33333, −1.66667). At that node the initial density was 1.74634 × 10⁻⁴, so the peak change was about **0.093% of the local density**. The saved global histories matched the corresponding MrCharlie runs byte for byte.

## Conservation and admissibility

The final MrCharlie matrix has 54 runs. The table summarizes the 38 automatic runs, including 22 equilibrium cases and 16 disturbed stars. It reports peak errors using the appropriate initial scale. Linear impulse is normalized by mass because the initial total linear momentum is essentially zero. The static star is excluded from the angular ratio.

| Peak error | Equilibria | Perturbations |
| :--- | ---: | ---: |
| Mass / M₀ | 0 | 3.25 × 10⁻¹⁶ |
| Energy / abs(E₀) | 0 | 1.25 × 10⁻¹⁵ |
| Linear impulse / M₀ | 0 | 7.70 × 10⁻¹⁸ |
| Angular impulse / L₀ | 0 | 1.44 × 10⁻¹⁶ |

The diagnostics include mass, energy, impulse and angular impulse carried through the six open boundaries. The energy sum is Σ w (E + ρ Φ / 2), and the physical outward energy flux is F_E + Φ F_ρ. Its integral follows the same RK combinations as the gas. The largest absolute net outward mass and energy fractions at the final time were 1.87 × 10⁻¹¹ and 8.70 × 10⁻¹², respectively. The raw in-box changes are also in the CSV.

Over 30,770 accepted Euler stages the minimum recorded post-repair thermal energy density in gas was 2.46 × 10⁻²⁰³. The automatic runs used 333 fallback stages, 45 step subdivisions and 0 retries for insufficient heat. All 45 subdivisions followed a failed mass or tracer check in the predictor. The two-lobed cases accounted for all 333 fallbacks and 44 subdivisions. In the supplied-model controls one subdivision followed a work update that failed the admissibility check. The largest momentum correction used 0.0213% of its local allowance.

The gas must have positive density, entropy tracer and raw internal energy, or be exactly empty. The method can reject an infeasible stage. These checks do not establish an unconditional positivity theorem at arbitrary CFL.

## Reconstruction

The model assumes one isolated, centered, uniformly rotating isentropic star of the solver's γ. The code integrates the actual advected tracer τ, whose value for this closure is the thermal energy density raised to 1/γ. For a single isentrope τ/ρ is constant. Setting M = Σ w ρ and S = Σ w τ gives the enthalpy coefficient A = γ (S/M)^γ.

1. Start from a compact spherical polynomial on the box, normalized to M. No gas samples enter this seed.
2. Solve the isolated Poisson problem for the trial density. Assemble its full inertia tensor J, including off-diagonal terms, and solve J Ω = L for the measured angular momentum L.
3. With Ψ = Φ − |Ω × x|² / 2, choose C by Newton iteration on Σ w [max(0, C − Ψ) / A]^(3/2) = M. This scalar mass function is increasing on the wet branch and convex. A constant-density bound gives an upper restart.
4. Set h = max(0, C − Ψ) and ρ = (h / A)^(3/2). Iterate until the largest density correction is at most 3 × 10⁻¹⁵ of the peak. Reflection through the center is enforced only for the trial model to suppress translation of the isolated solution.
5. Build the momentum, energy and tracer of this model and cache it for the run. The model must converge and leave the box boundary dry. Its fixed point is independent of the evolving gravitational potential.

The fit used 64–68 iterations across the automatic runs. The maximum absolute recovered Bernoulli residual was 4.00 × 10⁻¹⁵. Before any equilibrium time integration the largest pointwise density mismatch against the independent initializer was 8.44 × 10⁻¹⁵. The fit uses potential-only iterations and gathers accelerations once at the end. The evolving gas still has its own unrestricted density and live gravitational field.

## Resolving the difference between two numerical equilibria

The cold-start solution and the independent initial star differ at the level of floating-point roundoff. There is no unique last bit for two different self-consistent field iterations. Before each stage the solver forms an element mask. It selects the recovered model as the flux evaluation state only where both supports agree and **every wet node** agrees in all six gas components, potential and three accelerations within a scaled tolerance. A single resolved difference makes the entire element use the live state.

The tolerance is 128 times double-precision machine epsilon, about 2.84 × 10⁻¹⁴, times the relevant model scale. For density and enthalpy scales ρ₀ and h₀, the momentum scale is ρ₀ √h₀, the energy scale is ρ₀ h₀, the tracer scale is ρ₀ S/M, and the potential and acceleration scales are h₀ and h₀ divided by the element width. Matching uses the zero perturbation only for flux and source evaluation. The stored gas is unchanged. A neighbor's trace follows its own mask, and both sides of the shared energy flux use a common face potential.

This rule can suppress differences below the local numerical resolution. The zeros in the tables mean that all gas states in those tests stayed in that range, even though the independent model differs slightly from the original gas. The `unfiltered` option disables this element rule while retaining the same reconstruction and dry-front protection.

## Coupling to the limiter

The low-order stage and the limited high-minus-low corrections are each formed as differences from the reconstructed model. Gas and model use the same FV or DG stencil. The conversion of both conservative energy-flux divergences to gas-energy updates uses the live nodal potential. The model is held fixed so that a changing nonaxisymmetric field cannot itself become the new background.

For two nodes occupied by gas in the model within a surface FV element, let δU be the live conserved state minus its model value. Let a denote the larger model wave speed along the edge. Add the following single shared flux, oriented from left to right,

    D = a · 2 ρ*L ρ*R / (ρ*L + ρ*R) · (δU_L / ρ*L − δU_R / ρ*R)

The implementation multiplies across before dividing. This term damps specific perturbation jumps and vanishes at equilibrium. It acts on all conserved components. Its mass flux enters gravitational work and first-moment transport. This adds dissipation to both solvers near the surface. A coarse small-pulse sweep guided the coefficient choice. It has no established optimality guarantee. The term is absent from DG interiors and vanishes at a model vacuum edge.

At a model vacuum edge, a negative incoming difference would require a dry node to donate mass. For aligned outgoing live and model fluxes, the solver cancels their common mass transport, scaling the complete live packet by the retained fraction. Oppositely directed live flux is left alone. It cancels a same-sign excess within 128 machine epsilons times the model peak density and square root of peak enthalpy. This narrowly scoped test avoids turning a dry node into gas through flux cancellation noise. The edge rule introduces no density floor or momentum reset.

If the rotating subtraction would yield a negative predictor density or nonpositive tracer, the code can recompute the entire stage with the hydrostatic update. The same physical flux is then used on both sides of every shared interface. Accepted stages keep the earlier heat-bounded global projection of linear and angular impulse at fixed density and gas energy.

## Independent checks and limits

On Sagan the focused test increased the density scale by 1.7 and changed the entropy constant, rotation magnitude and axis. Both solvers gave a bitwise-zero update for the recovered discrete fixed point. The independently constructed scaled star was unchanged with the roundoff rule and changed by at most 1.34 × 10⁻¹⁵ in any conserved component in one step without it. An added 10⁻¹⁰ velocity at the origin left the five fitted integrals unchanged but moved mass across an element interface. Other checks covered vacuum outflow, a boundary with nonzero energy and mass loss, hydrostatic balance, both momenta, thermal exchanges and directed transport. The focused test passed address, leak and undefined-behavior sanitizers.

This is a standalone uniform-grid FFT benchmark. The cached fit costs an extra model state and a one-time nonlinear solve. It assumes a centered single star with rigid rotation. It has no general treatment of differential rotation, binaries, displaced stellar centers, evolving entropy stratification or a model intersecting the boundary. It has not been tested with production multigrid, AMR or distributed reductions. The concurrent runs do not measure performance or maximum CFL.

## Prior work

[Zhang, Xing and Endeve, §3.4.2](https://people.math.osu.edu/xing.205/research/zxeMNRAS2022.pdf#page=5) infer a spherical polytropic equilibrium from the gas and evolve DG fluctuations. [Käppeli, Eq. 176](https://www.sam.math.ethz.ch/sam_reports/reports_final/reports2022/2022-40_fp.pdf#page=49) describes rigid rotational balance in an effective potential. [Kadam et al.](https://arxiv.org/abs/1709.00039) construct rotating stars by a self-consistent field iteration. [Grosheintz-Laval and Käppeli](https://arxiv.org/abs/2006.05960) reconstruct adiabatic moving equilibria. [Berberich, Chandrashekar and Klingenberg](https://arxiv.org/abs/1903.05154) give a framework for differences from a known solution. [Bollermann et al.](https://www.math.umd.edu/~tadmor/centpack/publications/files/Bollermann-Kurganov-Noelle-centpack.pdf) limit outflow near wet and dry transitions in shallow water. I found no direct precedent for this combination of five-integral rotation recovery, a self-gravitating free surface and the conservative nodal DG/FV limiter.

## Reproduction

Build at the root of the AstroTiger checkout with double-precision FFTW. The last optional argument sets the spin of the test generator only. The recovery function takes a mesh, five integrals and destination storage.

```sh
g++-13 -std=c++23 -O3 -DNDEBUG -march=x86-64-v3 -ffp-contract=off -Iinclude benchmark/nodal_star_3d.cpp -lfftw3 -o star3d
g++-13 -std=c++23 -O3 -DNDEBUG -march=x86-64-v3 -ffp-contract=off -Iinclude benchmark/check_recovery.cpp -lfftw3 -o check_recovery
./check_recovery
./star3d LLF 16 spin auto 1 0.48 neighbor angular directed
./star3d HLLC 16 tilt auto 1 0.48 neighbor angular directed
./star3d HLLC 8 spin auto 17.21605523746 0.48 neighbor angular directed
./star3d LLF 12 spin auto 1 0.48 neighbor angular directed -0.06
./star3d HLLC 12 tiny auto 3 0.48 neighbor angular directed
```

[All 54 MrCharlie runs and diagnostics](results/nodal_recovery_mrcharlie.csv)
