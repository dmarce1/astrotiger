# Accuracy of the rotating stellar surface

> This report records the earlier implementation at `1e7c7a0`. Use that revision to reproduce this study. See [moving surface refinement](nodal_motion.md) for the follow-up with conservative transport and a moving background.

**MrCharlie · Three-dimensional Euler–Poisson · HLLC and LLF internal subcell fluxes**

**Keep the shared-face damping. The translating surface remains the weak point.** With the new treatment the global density increment converged at p = 1.10 with HLLC and 1.21 with LLF. Its contribution from the surface band barely changed, with fitted p = 0.05 and 0.09. At 24³, the finest common successful translation, LLF had 18.4% less global increment error and 15.0% less surface error. HLLC failed the standard 32³ translation. LLF finished that test but failed a smaller-step control at 24³.

A separate test kept the rotating surface in equilibrium while advecting a tracer. Both solvers then converged above second order globally, with similar errors on the finest grid. These tests separate loss of accuracy in surface transport from drift of the rotating background.

## Translation of the discrete rotating star

I added a uniform boost to a separately initialized discrete equilibrium and compared the density change with the translation of an independent continuum star. Both solvers used the same initial conserved fields. **Motion** is the L1 error in the density increment divided by stellar mass. **Shell** is the part of that error near the free surface with the same normalization. **Fallback** is the percentage of accepted Euler stages that withdrew rotating subtraction across the entire mesh and used hydrostatic balance.

| M | Motion HLLC | Motion LLF | Shell HLLC | Shell LLF | Fallback HLLC | Fallback LLF |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 4.888 × 10⁻³ | 4.828 × 10⁻³ | 5.410 × 10⁻⁴ | 5.178 × 10⁻⁴ | 0.00% | 0.00% |
| 12 | 2.443 × 10⁻³ | 2.378 × 10⁻³ | 4.495 × 10⁻⁴ | 4.290 × 10⁻⁴ | 0.00% | 0.00% |
| 16 | 1.957 × 10⁻³ | 1.924 × 10⁻³ | 4.570 × 10⁻⁴ | 4.520 × 10⁻⁴ | 25.56% | 26.25% |
| 20 | 1.559 × 10⁻³ | 1.570 × 10⁻³ | 4.640 × 10⁻⁴ | 4.799 × 10⁻⁴ | 73.85% | 42.00% |
| 24 | 1.439 × 10⁻³ | 1.174 × 10⁻³ | 5.164 × 10⁻⁴ | 4.389 × 10⁻⁴ | 81.48% | 64.00% |
| 32 | failed | 7.967 × 10⁻⁴ | failed | 4.165 × 10⁻⁴ | failed | 81.43% |

At 24³ the entire translation signal is 4.44% of the reference mass. HLLC misses 3.24% of that signal in L1 and LLF misses 2.64%. The shell contains about 0.50% of the mass, yet accounts for 36% and 37% of the motion error. Relative to the mass inside the band the respective errors are 10.35% and 8.80%. The centroid displacement error stays below 5 × 10⁻¹⁰ of the imposed shift for the standard full treatment. The remaining issue is the shape of the moving star.

The simpler final-density comparison looks substantially better. On 24³ the initial L1 mismatch is 0.00451 and the final errors are 0.00533 and 0.00510. The sampled mass discrepancy alone sets a lower bound equal to 85% and 88% of these final errors. The almost second-order convergence of the initial model dominates that diagnostic.

## Observed orders

Each fit uses unweighted least squares on log(error) versus log(10/M) at every successful **common** resolution in the indicated range. The sequence is M = 8, 12, 16, 20, 24, 32. Pairwise p is log(E₁/E₂) / log(M₂/M₁). The fine pair is 12→24 for the discrete star and 16→32 for the two complete sequences. Negative p indicates growth. These are empirical space-time rates with active limiting, changing fallback fractions and adaptive subdivision.

| Quantity | M | Fit HLLC | Fit LLF | 8→16 HLLC | 8→16 LLF | Fine HLLC | Fine LLF |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Density at start | 8–24 | 1.97 | 1.97 | 1.96 | 1.96 | 1.98 | 1.98 |
| Density at end | 8–24 | 1.83 | 1.86 | 1.89 | 1.89 | 1.76 | 1.83 |
| Pressure | 8–24 | 1.94 | 1.95 | 1.94 | 1.94 | 1.95 | 1.96 |
| Velocity RMS | 8–24 | 0.57 | 0.68 | 0.85 | 0.77 | 0.36 | 0.65 |
| Exterior mass | 8–24 | 2.14 | 2.20 | 2.27 | 2.29 | 1.75 | 1.90 |
| Density increment | 8–24 | 1.10 | 1.21 | 1.32 | 1.33 | 0.76 | 1.02 |
| Surface increment | 8–24 | 0.05 | 0.09 | 0.24 | 0.20 | -0.20 | -0.03 |
| Surface density at end | 8–24 | 1.16 | 1.26 | 1.63 | 1.67 | 0.70 | 0.92 |
| Tracer | 8–32 | 2.65 | 2.74 | 2.99 | 3.09 | 2.31 | 2.38 |
| Surface tracer | 8–32 | 0.76 | 0.82 | 0.68 | 0.72 | 0.82 | 0.91 |
| Fallback density | 8–32 | 1.65 | 1.75 | 1.52 | 1.63 | 1.79 | 1.88 |
| Fallback surface density | 8–32 | 0.55 | 0.66 | 0.50 | 0.57 | 0.60 | 0.75 |

The global motion fit hides a slowdown on the finer meshes, especially for HLLC. The near-zero surface rates and the sign changes in pairwise rates give no convincing evidence of asymptotic convergence of the moving band over these resolutions.

## Tracer advection on a fixed rotating surface

The specific tracer starts proportional to 1 + 0.05x. With the pressure switch set to zero, the exact rotating factor is 1 + 0.05(x cos Ωt + y sin Ωt). I multiply it by the unmodulated discrete tracer at each node and normalize the L1 error by the integral of that background tracer. **Signal** gives the error as a fraction of the exact tracer change. This manufactured transport test uses the discrete equilibrium shape. The tracer can still affect numerical admissibility checks.

| M | Tracer HLLC | Tracer LLF | Shell HLLC | Shell LLF | Signal HLLC | Signal LLF |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 2.510 × 10⁻³ | 2.806 × 10⁻³ | 9.671 × 10⁻⁵ | 1.036 × 10⁻⁴ | 92.16% | 103.06% |
| 12 | 7.755 × 10⁻⁴ | 8.421 × 10⁻⁴ | 7.429 × 10⁻⁵ | 7.777 × 10⁻⁵ | 28.68% | 31.15% |
| 16 | 3.158 × 10⁻⁴ | 3.297 × 10⁻⁴ | 6.055 × 10⁻⁵ | 6.303 × 10⁻⁵ | 11.71% | 12.23% |
| 20 | 1.955 × 10⁻⁴ | 2.011 × 10⁻⁴ | 4.850 × 10⁻⁵ | 4.993 × 10⁻⁵ | 7.26% | 7.47% |
| 24 | 1.265 × 10⁻⁴ | 1.283 × 10⁻⁴ | 4.296 × 10⁻⁵ | 4.331 × 10⁻⁵ | 4.70% | 4.77% |
| 32 | 6.380 × 10⁻⁵ | 6.322 × 10⁻⁵ | 3.432 × 10⁻⁵ | 3.349 × 10⁻⁵ | 2.37% | 2.35% |

All 26 tracer runs completed without a fallback or subdivision. Maximum final density drift in L1 was 1.834 × 10⁻¹⁵. The shell accounts for over half the tracer error on 32³. The difference between solvers there is under 1% globally. HLLC had lower tracer error on all five coarser standard grids.

## Which change helped?

**Full** uses the effective potential for Riemann-state lifting across model wet/dry edges and adds half the model signal speed times the perturbation jump on a face shared by two model FV elements. Physical gravity and work retain the gravitational potential. **Lift** omits only that extra shared-face damping. **Base** omits both changes. All three leave roundoff cutoffs disabled and retain the earlier internal specific-perturbation damping and wet/dry outflow limit.

Entries are reductions in global L1 from the control to full, computed as 1 − E_full/E_control. Positive means full is more accurate. The translation comparison includes any change in fallback and retry decisions.

| M | Motion vs base HLLC | Motion vs base LLF | Motion vs lift HLLC | Motion vs lift LLF | Tracer vs lift HLLC | Tracer vs lift LLF |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | +5.3% | +5.6% | +5.2% | +5.6% | +14.4% | +13.4% |
| 12 | +13.8% | +14.9% | +13.8% | +14.2% | +16.0% | +15.0% |
| 16 | +15.9% | +6.7% | +14.6% | +2.8% | +12.1% | +11.0% |
| 20 | +4.7% | +2.9% | +3.9% | +4.5% | +12.4% | +11.4% |
| 24 | +7.9% | +14.9% | +8.6% | +10.4% | +11.8% | +10.9% |

The full treatment reduced translation error relative to base in all ten paired comparisons. Its cleanest benefit is the 10.9–16.0% reduction in global tracer error relative to lift alone, with a 7.0–15.6% reduction in the tracer shell. No fallback occurred in that comparison. A benefit from the effective lift alone is harder to separate from changes in fallback behavior.

**Timestep sensitivity.** Halving the requested step on 8³ reduced the motion errors by 13.1% and 14.3% for HLLC and LLF. On 16³ the reductions were 14.8% and 19.3%. At 24³ HLLC improved by 3.35% and LLF failed. For the tracer at 8³ and 16³, halving the step changed global error by less than 0.05%. The translation rates have appreciable timestep dependence. They do not establish a pure spatial order.

## Independent continuum initialization

Sampling the independent equilibrium directly gives zero initial density error. **All 1,840 accepted stages in the 20 continuum cases used hydrostatic fallback.** These results measure the safety path. They cannot validate the rotating subtraction. In the matched controls at 8³ and 16³ the full and lift-only errors agree exactly.

| M | Density HLLC | Density LLF | Shell HLLC | Shell LLF | Shell / band HLLC | Shell / band LLF |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 1.170 × 10⁻² | 1.079 × 10⁻² | 1.189 × 10⁻³ | 1.124 × 10⁻³ | 24.68% | 23.33% |
| 12 | 6.369 × 10⁻³ | 5.640 × 10⁻³ | 9.673 × 10⁻⁴ | 8.980 × 10⁻⁴ | 19.34% | 17.96% |
| 16 | 4.071 × 10⁻³ | 3.476 × 10⁻³ | 8.380 × 10⁻⁴ | 7.550 × 10⁻⁴ | 16.39% | 14.77% |
| 20 | 2.740 × 10⁻³ | 2.286 × 10⁻³ | 7.354 × 10⁻⁴ | 6.408 × 10⁻⁴ | 14.72% | 12.82% |
| 24 | 2.057 × 10⁻³ | 1.672 × 10⁻³ | 6.704 × 10⁻⁴ | 5.680 × 10⁻⁴ | 13.43% | 11.38% |
| 32 | 1.174 × 10⁻³ | 9.428 × 10⁻⁴ | 5.535 × 10⁻⁴ | 4.501 × 10⁻⁴ | 11.04% | 8.98% |

A separate first-stage replay on Sagan found the first invalid predictor in an FV element on every grid for both solvers. At 8³ the live node was dry, the recovered density was 5.919 × 10⁻⁵ and the proposed density was −3.056 × 10⁻⁶. At 32³ the corresponding values were 1.470 × 10⁻⁷, 2.065 × 10⁻⁵ and −1.027 × 10⁻⁶. The mismatch at the edge is enough to trigger the global fallback. This identifies a specific limitation of recovering a discrete star from continuum samples.

## Completion and conservation

**83 of 86 runs reached t = 0.6.** The unsuccessful cases all used boosted discrete data. They reached the depth-eight subdivision limit with the energy check shown below. The guard detects a nonfinite thermal residual, or a nonpositive one outside the predictor. The logs do not identify the exact arithmetic operation or RK phase. The last saved time identifies the last available checkpoint. A failure can occur between checkpoints. Failed cases are excluded from error fits.

| Solver | M | Treatment | Target steps | Last saved t | Logged bisections | Terminal message |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| LLF | 24 | full | 24 | 0.3 | 11 | invalid energy before correction |
| HLLC | 32 | full | 16 | 0.0 | 13 | invalid energy before correction |
| LLF | 32 | lift | 16 | 0.3 | 8 | invalid energy before correction |

Across completed runs, 9,120 Euler stages were accepted after 144 step subdivisions. Of those, 143 followed a rejected mass or tracer predictor and one followed the limited-work check. The insufficient-heat counter recorded 0. Minimum recorded wet thermal energy was 1.505 × 10⁻²⁷². That small positive value and the failed attempts warrant caution near vacuum. These measurements give no general positivity guarantee.

| Largest recorded balance error in completed runs | Value |
| --- | ---: |
| Mass / initial mass | 1.605 × 10⁻¹⁶ |
| Total energy / absolute initial energy | 3.964 × 10⁻¹⁶ |
| Linear momentum norm / initial mass | 2.370 × 10⁻¹⁷ |
| Angular momentum norm / initial angular momentum norm | 3.939 × 10⁻¹⁶ |

The balances include integrated flux through the open boundary. They are maxima over requested step endpoints, after any internal subdivision. The linear momentum entry has units of speed.

## Experiment and error definitions

Each experiment uses an isolated index 3/2 star, 4πG = 1, central density and enthalpy 1, γ = 5/3, Ω = 0.09 about z and zero atmosphere. The domain is [−5,5]³. M is the number of cubic elements per direction. Each element carries 4³ Legendre–Gauss–Lobatto nodes. The two choices are the internal subcell solver. Both use HLLC on element faces and the same vacuum fan, gravity, limiter, momentum corrections and energy transfers. The experiment infers the rotating model once from the initial gas integrals. No equilibrium array is supplied to the evolution.

SSPRK(10,4) advances to t = 0.6 with M/2 requested steps, Δt = 1.2/M. The half-step controls request M steps. Automatic bisections remain enabled in both. The translation speed is 0.12 along x, so the displacement 0.072 spans 0.058 to 0.230 element widths across this sequence. The star turns through 0.054 radian. These are short transport tests. They cannot establish long-time stability or a multi-cell translation rate. The [earlier equilibrium study](nodal_cutoff.md) covers longer stationary evolutions.

**Independent reference.** An axisymmetric self-consistent field calculation expands the isolated potential in even Legendre polynomials. It solves for signed enthalpy H = 1 + Φ(0) − Φ + Ω²(x² + y²)/2, density max(H,0)³ᐟ² and pressure 0.4ρH. The gravitational integral uses Gauss quadrature in the positive half of the polar cosine and two cumulative radial trapezoids with the leading derivative-jump correction. The evaluation interpolates signed H cubically before truncation at the surface. Translation samples this profile at (x − 0.12t, y, z). The reference velocity is (0.12 − Ωy, Ω(x − 0.12t), 0).

| Radial intervals | Polar points | Highest degree | Mass | Equator | Pole | Virial residual |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1,024 | 64 | 24 | 35.865749775 | 3.912291952 | 3.527129528 | 3.65 × 10⁻⁹ |
| 2,048 | 128 | 48 | 35.865749651 | 3.912291956 | 3.527129526 | 2.90 × 10⁻¹⁰ |

The virial diagnostic is |2T + W + 3∫p dV| / |W|. The nonrotating radius is 3.65375373622. The two reference resolutions differ by under 10⁻⁸ in the sampled density L1 checks. This measures reference sensitivity and gives no rigorous bound on continuum error.

**Norms.** Sum the absolute errors with tensor LGL volume weights, retaining both traces of each shared point. These are nodal quadrature norms. Density L1 and its contributions use the fine reference mass as divisor. The increment error takes the L1 norm of [ρ(t) − ρ(0)] − [ρref(t) − ρref(0)] at fixed mesh nodes. This removes the initial offset while retaining the effect of transporting a different initial shape. The shell is the fixed physical band |H_ref(t)| ≤ 0.05, including both sides of the translated surface. The shell contribution and the remaining volume add to the global norm. Exterior mass counts all nodes where H_ref ≤ 0. The sampled mass discrepancy, corrected for outward flux, is a lower bound on absolute L1. It includes the initial discrete mass difference.

**Numerical context.** [Octo-Tiger §3.6](https://arxiv.org/pdf/2101.08226#page=18) uses translating polytropes to examine stellar advection. [Dewberry and Lai, Appendix A](https://arxiv.org/pdf/2110.12129#page=17) construct rotating equilibria using a spectral iteration and check the virial residual. [Kuzmin and colleagues, §9.1](https://www.karlin.mff.cuni.cz/~knobloch/FILES/Kuzmin-Loehner-Turek-Flux-Corrected_Transport_2012.pdf#page=191) use solid-body transport to probe limited schemes. I found no identical comparison combining recovered rotation, these surface controls and both internal flux choices.

## Reproduction

The [MrCharlie summary](results/nodal_surface_accuracy_mrcharlie.csv) has one row per case, with status, failure, initial errors and the last saved sample. Select `status == ok` for endpoint work. All ratios are fractions. Each raw CSV stores the start, midpoint and endpoint when reached. Use an empty directory and set `AT` to the AstroTiger checkout. The standalone study needs GCC 13, FFTW double precision, Python 3, NumPy and SciPy. It uses no HPX. The measured executable was built on Sagan against cea33ba with the two benchmark switches and the new study driver. The six standard 8³ replays from the integrated headers matched the MrCharlie histories byte for byte.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 "$AT/benchmark/nodal_surface_profile.py" > profile.txt
g++-13 -std=c++23 -O3 -DNDEBUG -march=x86-64-v3 -ffp-contract=off \
    -I"$AT/include" "$AT/benchmark/nodal_surface_accuracy.cpp" -lfftw3 -o study
python3 "$AT/benchmark/nodal_surface_runs.py" 2 3 4 5 6 7 8 9 10 11 > main.txt
python3 "$AT/benchmark/nodal_surface_check.py" . summary.csv
```

Use CPU numbers available on the host. The runner returns nonzero after finishing the matrix if any case is rejected. Run the verifier separately in that event. Different floating-point environments may change the decisions near vacuum.
