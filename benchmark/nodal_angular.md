# Angular momentum in a rotating Cartesian polytrope

**AstroTiger · Nodal Euler–Poisson experiment · MrCharlie**

**Both fluxes conserved angular momentum to roundoff in moving gas.** On the 16³ mesh without a rotating reference, the linear-only update lost 1.493% of the initial angular momentum with LLF and 1.624% with HLLC in one dynamical time. The new update reduced the peak relative vector error to 1.65 × 10⁻¹⁷ and 3.81 × 10⁻¹⁷ respectively.

**Exact balance needs the rotating reference.** When given the stationary rotating solution, both fluxes held it without any measured change in density, pressure, potential, mass, energy or either momentum. With only the original hydrostatic treatment, even exact total angular momentum allowed redistribution within the star. The new correction slightly increased the density change in those controls.

## What was measured

I used the standalone three-dimensional Cartesian benchmark, its live isolated FFT gravity solver, and the AstroTiger nodal operators. This is an experiment on a uniform mesh. It does not test the production multigrid solver, AMR or distributed reductions.

The index-3/2 polytrope has γ = 5/3, unit central enthalpy and G = 1/(4π). The domain is [−5, 5]³ with open boundaries and exact exterior vacuum. Each cubic element has 4³ Gauss–Lobatto nodes. The free surface can move. The solver uses FV where the minimum nodal density is at most 2% of the element maximum and limited DG in the interior. With a rotating reference, both states must qualify for DG. Every element boundary uses HLLC. The flux label selects the **internal subcell solver**. Time stepping uses SSPRK(10,4), nominal CFL 0.48, directed first-moment transport and conservative heat repair.

All 40 final MrCharlie runs went through one dynamical time, defined using the nonrotating Lane–Emden radius 3.653754 and the actual initial mass. These are concurrent correctness tests. They do not measure throughput or a limiting CFL.

### Rotating equilibria

I chose uniform angular velocity Ω = (0, 0, 0.09). Starting from a spherical Lane–Emden profile, the discrete self-consistent field iteration updates the enthalpy and density using the current potential,

    h = max(0, 1 + Φ(center) − Φ(x) + |Ω × x|² / 2)
    ρ = h^(3/2)       v = Ω × x       E = ρ h / γ + ρ |v|² / 2

It rejects a wet outer boundary. The residual compares enthalpy recovered from raw thermal energy to the expression above. In the next table, T and W denote the initial kinetic and gravitational energies. LLF and HLLC start from identical states. The table combines them since their equilibrium drift was identically zero in the recorded diagnostics.

| Grid | Mass | Initial L | T / abs(W) | Enthalpy residual | Steps | Turn covered | Peak Δρ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | 37.27522 | 10.29961 | 1.8631% | 2.05 × 10⁻¹⁵ | 24 | 5.8085% | 0 |
| 12³ | 36.50557 | 9.96031 | 1.8583% | 2.46 × 10⁻¹⁵ | 36 | 5.8694% | 0 |
| 16³ | 36.22781 | 9.84044 | 1.8569% | 2.91 × 10⁻¹⁵ | 49 | 5.8919% | 0 |

A separate **full rotation** on Sagan used 8³ elements and the same final executable for each flux. At 17.2161 dynamical times, 414 steps and 4,140 accepted Euler stages per run, the same diagnostics still showed zero change. No angular correction or subdivision was needed. This tests stationarity of an Eulerian profile. It cannot measure advection of an individual fluid parcel.

### Rotation without a supplied profile

For this control I initialized exactly the same star and evolved it with the ordinary hydrostatic update (`wb`). This removes the rotating reference from the evolution. “Old” always means linear momentum alone, with the same flux, heat and transport code as “new”. The latter adds the three angular constraints. The changes in the direction of the original spin were losses for every old axis-aligned control.

| Grid | Flux | Old ΔL | New ΔL | Old density L1 | New density L1 | New velocity RMS |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 7.4734% | 5.33 × 10⁻¹⁷ | 2.0044% | 2.2643% | 0.02604 |
| 8³ | HLLC | 6.3501% | 3.89 × 10⁻¹⁷ | 2.3142% | 2.5180% | 0.02421 |
| 12³ | LLF | 2.7899% | 4.25 × 10⁻¹⁷ | 1.1896% | 1.2684% | 0.01462 |
| 12³ | HLLC | 2.8105% | 1.95 × 10⁻¹⁷ | 1.4015% | 1.4878% | 0.01623 |
| 16³ | LLF | 1.4929% | 1.65 × 10⁻¹⁷ | 0.7401% | 0.7879% | 0.01012 |
| 16³ | HLLC | 1.6240% | 3.81 × 10⁻¹⁷ | 0.9118% | 0.9624% | 0.01240 |

ΔL is the peak norm of the angular momentum error, including integrated outward angular impulse, divided by the initial angular momentum magnitude. The tables give old angular errors as percentages and new ones as fractions. Density L1 is the final quadrature integral of absolute density change divided by the initial mass. Velocity RMS is the final mass-weighted departure from rigid rotation in code units. LLF kept a smaller density change on these meshes. Both corrections left some radial and velocity-profile evolution.

### Radial pulse around the rotating equilibrium

The `pulse` experiment keeps the original rotating reference but adds 0.02 x / R to the velocity of the live star, with R the Lane–Emden radius. I kept its initial thermal energy unchanged. The peak pointwise density change reached about 3.35% of central density at 16³. The correction therefore acted on an evolving star even in the balanced formulation. There is no exact time-dependent solution here. Density changes measure the response. The linear-only pulse controls cover 8³ and 12³.

| Grid | Flux | Old ΔL | New ΔL | Peak Δρ | Density L1 | ΔE | ΔP / M |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 0.2602% | 2.75 × 10⁻¹⁷ | 2.9638% | 2.2504% | 2.54 × 10⁻¹⁶ | 6.14 × 10⁻¹⁸ |
| 8³ | HLLC | 0.2229% | 2.24 × 10⁻¹⁷ | 3.1473% | 2.2306% | 3.89 × 10⁻¹⁶ | 6.21 × 10⁻¹⁸ |
| 12³ | LLF | 0.1726% | 1.09 × 10⁻¹⁷ | 3.3005% | 2.5856% | 1.89 × 10⁻¹⁶ | 2.54 × 10⁻¹⁸ |
| 12³ | HLLC | 0.1823% | 2.12 × 10⁻¹⁷ | 3.2999% | 2.5636% | 3.01 × 10⁻¹⁶ | 4.97 × 10⁻¹⁸ |
| 16³ | LLF | — | 1.84 × 10⁻¹⁷ | 3.3452% | 2.7534% | 1.75 × 10⁻¹⁶ | 7.75 × 10⁻¹⁸ |
| 16³ | HLLC | — | 1.67 × 10⁻¹⁷ | 3.3465% | 2.7398% | 1.64 × 10⁻¹⁶ | 7.10 × 10⁻¹⁸ |

ΔE is the peak absolute change in gas plus gravitational energy divided by its initial absolute value. ΔP / M is the peak norm of the change in gas momentum plus integrated outward impulse, divided by the initial mass. Normalizing by the initial linear momentum would be ill-conditioned. The rotating runs have negligible boundary losses. The largest recorded outward angular impulse magnitude in the corrected runs was 3.90 × 10⁻²⁴ in code units.

### Rotation about a tilted axis

This stress test uses Ω = (0.03, 0.06, 0.06) with the same magnitude and all three angular components nonzero. It uses `wb` without the rotating reference. A split replaces one proposed timestep by two half steps.

| Grid | Flux | Old ΔL | New ΔL | New density L1 | Old splits | New splits | New heat retries |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 7.2215% | 2.58 × 10⁻¹⁷ | 2.2407% | 0 | 0 | 0 |
| 8³ | HLLC | 5.9547% | 1.17 × 10⁻¹⁷ | 2.4767% | 0 | 0 | 0 |
| 12³ | LLF | 2.7416% | 1.87 × 10⁻¹⁷ | 1.3205% | 0 | 4 | 0 |
| 12³ | HLLC | 2.6225% | 1.64 × 10⁻¹⁷ | 1.5120% | 3 | 5 | 0 |

The only corrected cases with subdivisions were the two 12³ tilted controls. Local instrumented reruns reproduced their MrCharlie histories byte for byte. All nine rejected predictors had negative density and tracer in very dilute surface gas. Each recovered after one halving. At CFL 0.24 on Sagan both fluxes completed 72 steps without retries, with peak relative angular errors 3.90 × 10⁻¹⁷ for LLF and 2.42 × 10⁻¹⁷ for HLLC. The final density changes were 1.321% and 1.513%. A second local check with the tilted rotating reference at CFL 0.48 held both stars exactly through all 36 steps.

## How the stage conserves both momenta

Use quadrature weight w, position x, momentum density m and thermal energy density I = E − |m|²/(2ρ). After limiting transport, solving for gravity and settling the conservative work correction, measure the defects from the actual candidate including nodes that dried,

    D = Σ w (m* − m_in) + B
    T = Σ w x × (m* − m_in) + B_L

Here B is the integrated outward momentum flux for this stage and B_L sums its moments at the actual boundary nodes. These use the physical Riemann flux before any hydrostatic pressure subtraction. RK mixtures propagate both boundary ledgers with the same coefficients as the gas. The target is determined by the incoming state and physical escape each stage. No fixed spin or target rotation rate enters this projection.

On wet nodes define an impulse allowance a, its sum Q, centroid c and centered inertia tensor J,

    a = 0.9 I sqrt(ρ / (2 E))      Q = Σ w a      c = Σ w a x / Q
    r = x − c                    J = Σ w a (|r|² Id − r rᵀ)
    J ω = c × D − T              δm = a (−D / Q + ω × r)

Since Σ w a r = 0, the correction sums to −D and its torque sums to −T. The implementation uses long-double spatial moments and a pivoted three-by-three solve. A singular support must admit the requested torque. Empty states take no correction. The stage rejects an incompatible torque or a nodal correction larger than a. This is a sufficient bound. It can reject updates for which some other distribution would work.

For an accepted update, put p = |m| and p₁ = sqrt(2ρ(E − 0.1 I)). Then p₁ − p = 1.8 ρ I / (p₁ + p) ≥ a. The triangle inequality gives at least 10% of the previous heat in exact arithmetic. The code also verifies strictly positive raw thermal energy in gas after applying the change. Vacuum stays empty. Density, the entropy tracer, gas energy and the potential stay fixed during projection. The kinetic energy change is paid for by a change in thermal energy. This is **global** angular conservation. It does not independently enforce an angular flux balance in every element or preserve the angular momentum distribution.

The angular part adds 12 independent scalar sums to the existing momentum and capacity calculation, three for torque, three for the first spatial moment and six for the second. It reuses limiter scratch storage and needs no extra Poisson solve. The distributed communication cost has not been measured.

## How the rotating balance works

In `spinwb`, the code evaluates the conservative operator for the live state and for the stored discrete equilibrium on the same stencil. It subtracts their low-order updates and limits the difference of their high-minus-low fluxes. It also subtracts the reference contribution to the first mass moment. In both evaluations the conversion of the conservative energy flux back to gas energy uses the **live nodal potential**. The work and RK corrections still use the live density and potential differences. The symmetric gravity operator gives the discrete total energy Σ w (E + ρ Φ / 2).

Identical states then have zero residual at every stage. A perturbation still drives the gas, field, limiter and surface motion. This approach requires a known discrete equilibrium. In particular, a Cartesian gravity field need not be exactly axisymmetric. Holding this sampled state does not prove that it is an exact continuum solution or that arbitrary differential rotation will remain stationary.

## Positivity and regression checks

Across 22 corrected rotating runs, 7,830 accepted Euler stages gave maximum relative errors of 5.33 × 10⁻¹⁷ in angular momentum, 3.93 × 10⁻¹⁶ in total energy and 1.19 × 10⁻¹⁶ in mass. The largest linear impulse error per mass was 7.75 × 10⁻¹⁸. The smallest recorded post-repair thermal energy density in gas was 3.13 × 10⁻²¹². The largest correction used 0.134% or less of its nodal allowance. These are measured errors on accepted states, with no absolute density or energy floor.

The initial 12³ LLF tilted test failed at step 16, with both momentum policies. A nearly empty element had mass 1.57 × 10⁻¹⁶⁷ and no local thermal reserve in the predictor. I extended the existing face-neighbor energy exchange to the predictor, before computing FV donor allowances or limiting DG fluxes. A local intermediate run finished using four such exchanges. I also changed the one-sided HLLC vacuum fan to form velocity before multiplying by momentum, avoiding an underflow of squared momentum. This matters even for internal LLF because all element boundaries use HLLC.

The final rotating runs used 50 face exchanges after gravitational work and 52 at RK mixtures. The predictor fallback was available but never needed a neighbor in those runs. Internal repairs still handled 784 initially nonpositive predictor candidates. No accepted step in any of the 40 final runs required subdivision for a thermal shortfall. Infeasible steps still fail safely after the retry limit.

Two 8³ nonrotating regressions per flux checked the ordinary hydrostatic star and its uniform translation. The peak density drift at rest was at most 8.22 × 10⁻¹⁵. The largest absolute final relative translation lag was 1.21 × 10⁻¹⁶. Focused tests also exercise an off-center three-component correction at 99% of its allowance, singular supports, an empty state, a drying node, a thin vacuum fan, predictor energy sharing and nonzero boundary torques on all six faces. The largest angular residual in the six-face RK tests was 2.35 × 10⁻¹⁶. The focused checks passed with address, leak and undefined-behavior sanitizers.

## Prior work

[Kadam et al.](https://arxiv.org/abs/1709.00039) construct rotating equilibria with a self-consistent field iteration. [Berberich, Chandrashekar and Klingenberg](https://arxiv.org/abs/1903.05154) express well-balanced updates through deviations from a known solution. [Haider et al., section 7](https://gala.gre.ac.uk/id/eprint/15531/1/15531_Bonet_A%20first%20order%20hyperbolic%20framework%20%28AAM%29%202016.pdf#page=21) use a constrained linear and angular momentum correction in solid dynamics. [Angular Momentum Conserving Limiters for the Euler Equations](https://www.tandfonline.com/doi/abs/10.1080/10618562.2024.2361722) addresses angular drift from DG limiting. [Liu, Buzzard and Zhang](https://arxiv.org/abs/2402.15645) use conservative energy redistribution to restore positivity. I found no close precedent combining this heat-bounded projection, the rotating residual and live Euler–Poisson work in this DG/FV limiter.

## Reproduction

Build from the repository root with GCC 13 and double-precision FFTW. The examples select the rotating equilibrium, a radial perturbation, and the no-reference control. Substitute `LLF` or `HLLC` for either internal flux and `momentum` for the linear-only control.

```sh
g++-13 -std=c++23 -O3 -DNDEBUG -march=x86-64-v3 -ffp-contract=off -Iinclude benchmark/nodal_star_3d.cpp -lfftw3 -o star3d
g++-13 -std=c++23 -O3 -DNDEBUG -march=x86-64-v3 -ffp-contract=off -Iinclude benchmark/check_angular.cpp -lfftw3 -o check_angular
./check_angular
./star3d LLF 16 spin spinwb 1 0.48 neighbor angular directed
./star3d HLLC 16 pulse spinwb 1 0.48 neighbor angular directed
./star3d LLF 16 spin wb 1 0.48 neighbor momentum directed
```

[All 40 MrCharlie cases and diagnostics](results/nodal_angular_mrcharlie.csv)
