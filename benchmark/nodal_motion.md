# Translation of a rotating star with a moving free surface

> The [follow-up study](nodal_courant.md) adds a specific-energy bound and face-neighbor transfers. Both 32³ translations finished without step subdivision. The results below preserve the earlier method and its timeouts.

**MrCharlie · 3D Euler–Poisson · Internal HLLC and LLF fluxes**

**Both internal fluxes now converge in the moving surface band on the five common completed grids.** At t = 0.6 the fitted surface order increased from 0.052 to 1.014 for HLLC and from 0.092 to 1.056 for LLF. At 24³ the errors are 4.63 and 4.04 times smaller than before. LLF gives 2.6% less surface error and 2.2% less global increment error at that resolution. HLLC is slightly more accurate on the two coarsest grids.

**The fine-grid limitation is still significant.** The nine-minute shared run ended during repeated step subdivisions on both 32³ discrete translations and the 32³ HLLC continuum test. The two discrete stars finished the saved midpoint without fallback or subdivision. At t = 0.3 the shell error decreases through 32³, but the six-grid orders are 0.674 and 0.698. The evidence supports a reduction in the error under refinement, with no established asymptotic first-order rate.

## What the errors measure

The isolated index 3/2 star has 4πG = 1, γ = 5/3, K = 0.4, central density and enthalpy 1, Ω = 0.09 about z and no atmosphere. The Cartesian box [−5,5]³ has M³ elements and 4³ Legendre–Gauss–Lobatto (LGL) nodes per element. SSPRK(10,4) uses M/2 requested steps to reach t = 0.6, so Δt = 1.2/M. The imposed speed 0.12 gives a shift of 0.072, spanning 0.058 to 0.230 element widths. The reverse control uses −0.12. These tests measure short translations. They do not establish multi-cell or long-time convergence.

**Global** is the L1 norm of the density increment error, summed with nodal quadrature weights and divided by reference mass. At each node subtract the reference density change from the numerical change, then take the absolute value. This isolates motion from the initial offset of the discrete equilibrium. **Shell** collects the same error in the fixed physical band |H_ref(t)| ≤ 0.05 around the translated free surface, including the exterior side. Its denominator is still the full stellar mass. This tests density transport near the surface. It does not measure the order of a sharply defined radius.

The reference samples an independent axisymmetric self-consistent field (SCF) solution at the translated coordinates. Its potential uses even Legendre modes through 48, with 2,048 radial intervals and 128 angular quadrature points. A second calculation halves all three parameters. The discrete initialization independently solves the Cartesian SCF equations on each mesh. The continuum control instead samples the reference profile at t = 0. In both cases the integrator recovers the background from the gas. The baseline is the earlier MrCharlie study at `1e7c7a0` using the same reference and error definitions.

## Refinement

Each row compares the two internal subcell fluxes. Both use HLLC between elements. The fallback columns count accepted Euler stages that withdrew the rotating subtraction across the mesh, divided by all accepted Euler stages.

### Boosted discrete equilibrium

| M | Shell HLLC | Shell LLF | Global HLLC | Global LLF | Fallback HLLC | Fallback LLF |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 0.0003359 | 0.0003421 | 0.00262 | 0.002647 | 0/40 | 0/40 |
| 12 | 0.0001906 | 0.0001926 | 0.001291 | 0.001304 | 0/60 | 0/60 |
| 16 | 0.0001408 | 0.0001401 | 0.0007914 | 0.0007834 | 0/80 | 0/80 |
| 20 | 0.0001209 | 0.0001186 | 0.0005321 | 0.0005232 | 0/100 | 0/100 |
| 24 | 0.0001115 | 0.0001087 | 0.0004033 | 0.0003946 | 0/120 | 0/120 |
| 32 | timeout | timeout | timeout | timeout | — | — |

### Midpoint of the discrete translation, t = 0.3

A saved midpoint is usable even if the same case later stops. These rows compare a shift of 0.036.

| M | Shell HLLC | Shell LLF | Global HLLC | Global LLF |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 0.0001646 | 0.0001676 | 0.001452 | 0.001461 |
| 12 | 0.00011 | 0.0001116 | 0.0007379 | 0.0007442 |
| 16 | 8.715e-05 | 8.814e-05 | 0.0004599 | 0.0004573 |
| 20 | 7.818e-05 | 7.836e-05 | 0.0003217 | 0.0003191 |
| 24 | 7.135e-05 | 7.121e-05 | 0.0002469 | 0.000244 |
| 32 | 6.464e-05 | 6.359e-05 | 0.0001492 | 0.0001466 |

The fitted surface orders across all six grids are 0.674 for HLLC and 0.698 for LLF.
The fitted global orders across all six grids are 1.629 for HLLC and 1.648 for LLF.

### Boosted independent continuum profile

| M | Shell HLLC | Shell LLF | Global HLLC | Global LLF | Fallback HLLC | Fallback LLF |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 0.001018 | 0.0009602 | 0.01029 | 0.009527 | 40/40 | 40/40 |
| 12 | 0.0008482 | 0.0007873 | 0.00551 | 0.005004 | 59/60 | 69/70 |
| 16 | 0.0005073 | 0.0004715 | 0.002471 | 0.002301 | 34/80 | 35/80 |
| 20 | 0.0006539 | 0.0005769 | 0.002395 | 0.002071 | 100/100 | 100/100 |
| 24 | 0.0003887 | 0.0002322 | 0.001178 | 0.0007956 | 93/160 | 18/120 |
| 32 | timeout | 0.0001083 | timeout | 0.0003435 | — | 36/160 |

### Endpoint orders at t = 0.6

Ranges use an unweighted fit of log error versus log element width on all common grids shown. Arrows denote two-grid estimates. These are observed space-time orders with the limiter active.

| Case | Range | Shell HLLC | Shell LLF | Global HLLC | Global LLF |
| --- | :---: | ---: | ---: | ---: | ---: |
| Previous discrete | 8–24 | 0.052 | 0.092 | 1.105 | 1.214 |
| Revised discrete | 8–24 | 1.014 | 1.056 | 1.713 | 1.746 |
| Revised discrete | 8→16 | 1.254 | 1.289 | 1.727 | 1.757 |
| Revised discrete | 12→24 | 0.773 | 0.826 | 1.679 | 1.724 |
| Previous continuum | 8–24 | 0.523 | 0.623 | 1.589 | 1.703 |
| Revised continuum | 8–24 | 0.794 | 1.106 | 1.893 | 2.113 |
| Revised continuum | 8→16 | 1.005 | 1.026 | 2.059 | 2.050 |
| Revised continuum | 12→24 | 1.126 | 1.762 | 2.225 | 2.653 |

### Half timestep on the discrete equilibrium

| M | Shell HLLC | Shell LLF | Global HLLC | Global LLF | Fallback HLLC | Fallback LLF |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 0.0003468 | 0.000353 | 0.00263 | 0.002654 | 0/80 | 0/80 |
| 16 | 0.0001436 | 0.0001423 | 0.0007902 | 0.0007813 | 0/160 | 0/160 |
| 24 | 0.0001112 | 0.0001081 | 0.0004014 | 0.0003927 | 0/240 | 0/240 |

## Checks on the selected sweep

| Group | Completed | Stages | Fallbacks | Splits | Heat shortfalls |
| --- | ---: | ---: | ---: | ---: | ---: |
| discrete | 10/12 | 800 | 0 | 0 | 0 |
| continuum | 11/12 | 1010 | 624 | 5 | 0 |
| half | 6/6 | 960 | 0 | 0 | 0 |
| steady | 4/4 | 240 | 0 | 0 | 0 |
| reverse | 2/2 | 120 | 0 | 0 | 0 |
| all | 33/36 | 3130 | 624 | 5 | 0 |

Peak absolute balance errors over completed runs include the boundary fluxes. The driver records each full step. Mass, energy and angular momentum errors use their initial magnitudes. Linear momentum error is divided by initial mass and has velocity units.

| Internal flux | Mass | Energy | Linear momentum | Angular momentum |
| --- | ---: | ---: | ---: | ---: |
| HLLC | 1.55e-16 | 3.78e-16 | 1.49e-17 | 4.29e-16 |
| LLF | 1.56e-16 | 4.28e-16 | 9.23e-18 | 3.8e-16 |

* discrete 32³ HLLC ended with `host time limit`. Last saved step 8 of 16.

* continuum 32³ HLLC ended with `host time limit`. Last saved step 0 of 16.

* discrete 32³ LLF ended with `host time limit`. Last saved step 8 of 16.

### Accuracy and stability

* At 24³ the shell error represents 2.24% of the mass inside the band for HLLC and 2.18% for LLF. The global errors represent 0.91% and 0.89% of the imposed density change. The absolute centroid error is below 1.15 × 10⁻¹⁵ for all standard completed discrete translations.
* Halving the timestep changed the 24³ shell error by −0.33% and −0.54%. Reversing the velocity on 12³ changed it by less than 0.0022%. The static controls had normalized density drift below 1.20 × 10⁻¹⁵. The coarser and finer independent reference profiles differed by less than 6.8 × 10⁻¹⁰ in the sampled L1 norm.
* At 24³ the standard discrete runs recorded 62,497 and 52,646 local transfers across 120 stages. The cumulative absolute mass transferred was 1.43 × 10⁻⁵ and 1.11 × 10⁻⁵ of the reference mass. No stage of the completed discrete tests withdrew the rotating balance or required step subdivision.
* The independent continuum test was less consistent. The shell error rises on 20³ for both solvers. Five bisections and all 624 fallback stages in the completed tests belong to this family. The LLF continuum test did finish at 32³. Its shell error was 1.083 × 10⁻⁴.
* Every recorded accepted wet state had positive thermal energy. The minimum reached 4.94 × 10⁻³²⁴ in the LLF half-step control. The timeout cases are excluded from the endpoint and conservation statistics. Their stderr logs include a thermal shortfall on HLLC continuum and repeated mass or tracer rejections on both discrete runs.

### Stationary balance and perturbations

Four 8³ Sagan runs followed the rotating equilibrium for one dynamical time, with the spin axis along z and along (1,2,2). All four completed 190 Euler stages with no fallback or subdivision. Peak pointwise density drift was at most 7.22 × 10⁻¹⁵. The C++ tests also check a simultaneous oblique boost and spin with a thermal perturbation. The perturbed star responds differently from an unperturbed moving star, while conserving the integral quantities. Seven standalone checks passed. The new test passed AddressSanitizer and UndefinedBehaviorSanitizer as well.

### Finite precision near vacuum

The initial 36-case pilot finished 31 cases. Both 32³ initializations with both fluxes and the 24³ half-step LLF control rejected steps. A diagnostic replay found an infinite momentum increment in the pressure correction after lifting an extremely dilute state. Scaling only the Riemann flux did not resolve it. The revised code scales positive subnormal traces by 2⁶⁴ when forming pressure and fluxes and reverses that scaling on the result. It also evaluates the vacuum fan flux before the final density scaling when necessary.

The moving FV predictor treats a packet as unrepresentable if its density times the smallest SSPRK mixing weight (0.1) cannot support a finite double reciprocal. This corresponds to 10 divided by the largest finite double, about 5.56 × 10⁻³⁰⁸. The same conservative redistribution handles that packet. This is a machine-range guard. It sets no gas density floor and does not zero small departures from rotational equilibrium. Removing that guard in a separate Sagan trial drove the 24³ LLF half-step control into repeated mass or tracer rejections. The smallest positive double is a very weak margin. The experiments establish positivity for accepted states only, with no general guarantee that every future step or mesh can be advanced.

With scaled fluxes and element-local redistribution, 33 of 36 runs completed in a second pilot. Both 32³ discrete translations and the HLLC continuum control were still subdividing at the nine-minute shared-host limit. A diagnostic LLF replay at stage time 0.43125 found a node with density 2.73 × 10⁻⁹ about to reach −2.83 × 10⁻⁹, beyond what its own element could supply. A separate experiment allowed a neighboring element to accept the entire signed remainder if its recipient stayed admissible. The local replay progressed beyond this withdrawal and then required repeated thermal subdivisions.

I kept the element-local version. Extending the mass transfer across faces reduced the 24³ LLF continuum shell error from 2.32 × 10⁻⁴ to 1.58 × 10⁻⁴ but caused both 12³ continuum runs to reject steps. A separate eight-minute slot covered this experiment. The archive includes its histories and source.

The revised-method rates use the selected sweep only. Earlier experiments are excluded from the fits, including an early superseded 32³ HLLC pilot stopped to release the shared timing slot.

## What changed

This benchmark evolves a centered, isolated, uniformly rotating star on a fixed Cartesian grid. It recovers a rotating SCF model from initial mass, entropy tracer and angular momentum. The drift **B** is the sum of the eight momentum traces at the origin divided by their summed densities. Solid rotation vanishes there. The input star must initially be centered with a coherent central velocity. The driver prescribes a boost only when constructing initial data and sampling the independent answer.

* With zero drift the code retains the original stationary balance. There is no residual tolerance to switch the evolution off. With nonzero drift the center advances to **B**t at the Runge–Kutta stage time. Stage time follows the same mixes and bisections as the fluid.
* With **r** = **x** − **B**t the rotating background uses **v** = **Ω** × **r**, H = max(0, H₀ + Φ₀(0) − Φ_live + |**v**|²/2), ρ = ρ₀(H/H₀)³ᐟ² and p = 0.4ρH. Subscript zero denotes the recovered model at the origin. This uses the current self-gravity solution without an extra Poisson solve. Moving runs allocate one additional six-double gas array per grid, 96 MiB at M = 32. The code rejects a background that reaches the edge of the box.
* At an internal FV face, subtract the normal bulk speed, solve the hydrostatically reconstructed Riemann problem with the selected solver and transform the relative flux back. Restore the swept gas once using the upwind lab-frame state. Its mass flux is the signed drift speed times the smaller of the bounded nodal DG density estimate and the density available after lifting the donor to the subcell face. The DG estimate integrates the nodal derivative with LGL weights and is bounded by the two adjacent densities. The faces lie at 1/12, 1/2 and 11/12 of the element width. The translation can now carry gas into a dry node even when lifting all the way to that node would exhaust its enthalpy.
* Use the same mass flux for gravitational work and for tracking the density first moment. The translating rotating background can have a nonzero discrete momentum. Restore its contribution in the first-moment calculation so the centroid follows physical momentum. The existing momentum and torque correction uses the actual final increments and the available thermal reserve.
* When an FV predictor would leave an inadmissible node, restore that node and send the signed increment to the largest available quadrature mass in the element. The receiver gets the weight ratio times the conserved increment, with the energy adjusted to preserve E + Φ_old ρ. Account for the change in mass moment before the centroid correction. Pure thermal debts can use the conservative work budget. If no admissible mass or tracer transfer exists, the original fallback and retry path remains active. The stage counters record accepted stages only. The `redistributed` column sums absolute transferred mass during the local repairs across those Euler stages divided by the reference mass. It counts repeated transfers, including transfers that later cancel.
* A nonpositive raw thermal residual requires recomputing kinetic energy directly. The smallest representable positive reserve, when needed, is charged against the same energy budget. The energy diagnostic includes gas energy and half the self-gravitational potential integral. Mass, total energy, linear momentum and angular momentum include their open-boundary fluxes.

## Prior work

[Mignone and colleagues](https://iris.unito.it/retrieve/e27ce429-74b0-2581-e053-d805fe0acbaa/2012.Mignone_etal.Fargo.AA.pdf#page=3) split bulk transport from relative motion. [Rueda-Ramírez and colleagues](https://arxiv.org/abs/2202.00576) express nodal DG and low-order subcell schemes through compatible fluxes. [Berberich and colleagues](https://ifm.mathematik.uni-wuerzburg.de/~klingen/ewExternalFiles/BerberichChandraKlingen2019.pdf#page=7) evolve deviations around target solutions. [Berger and Giuliani](https://www.sciencedirect.com/science/article/pii/S0021999120305945) redistribute finite-volume states conservatively in cut-cell neighborhoods. [LAPACK Working Note 158](https://netlib.org/lapack3e/lawn158.pdf#page=15) discusses safe scaling around reciprocal range limits. I found no exact precedent for combining the inferred drift, rotating live-potential reconstruction, subcell packet and moment corrections used here.

## Reproduction

Use the [MrCharlie case table](results/nodal_motion_mrcharlie.csv) for the selected sweep. A row preserves the last saved sample. Select `status == ok` for endpoint analysis. The study runs a standalone FFTW benchmark with AstroTiger headers. It does not use HPX. The source was built on Sagan and executed on MrCharlie. The installed benchmark compiled to an identical executable code section. The local HLLC and LLF 8³ histories and the LLF 24³ half-step history matched the remote runs byte for byte.

Start in an empty directory with `AT` set to the AstroTiger tree. The reference generator uses NumPy and SciPy. The checker requires Python 3.10 or later. Pick CPU numbers available on the host, one per concurrent case.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 "$AT/benchmark/nodal_surface_profile.py" > profile.txt
g++-13 -std=c++23 -O3 -DNDEBUG -march=x86-64-v3 -ffp-contract=off \
    -I"$AT/include" "$AT/benchmark/nodal_surface_accuracy.cpp" -lfftw3 -o study
python3 -B "$AT/benchmark/nodal_motion_runs.py" full ./study 2 3 4 5 6 7 8 9 10 11 > full.txt
python3 -B "$AT/benchmark/nodal_motion_check.py" full summary.csv
```

The runner creates a new directory and reports rejected cases via the process exit status. Run the checker even if the runner reports a rejection. It verifies saved samples, preserves failure reasons and fits each time only on grids where both solvers reached it. Results near underflow may depend on floating-point settings. Keep gradual underflow enabled.

To exercise the local conservation and dilute-gas checks, build `benchmark/check_motion.cpp` with the same options and run the program without arguments. The six pre-existing standalone checks cover equilibrium recovery, heat redistribution, momentum, angular momentum and transport.
