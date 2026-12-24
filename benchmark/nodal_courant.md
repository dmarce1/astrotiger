# Translating a rotating star on a 32³ grid

> The [local energy study](nodal_local_energy.md) replaces the global energy return described here with transfers confined to each source element and its face neighbors. This page retains the preceding results.

**MrCharlie · Cartesian nodal DG · Self-gravity and a free surface**

**Both fluxes finished all 16 requested steps without subdivision, a switch away from rotating balance or a thermal shortfall.** The timestep stayed at 0.0375. Each run accepted 160 Euler stages. The [previous runs](nodal_motion.md) had logged eight subdivisions with HLLC and seven with LLF when the shared time limit interrupted them. Their last saved state was at t = 0.3. The new results below are at t = 0.6.

| Discrete boost | Shell error | Global error | Abs. centroid error | Subdivisions | Fallbacks |
| --- | ---: | ---: | ---: | ---: | ---: |
| HLLC | 9.79e-05 | 0.0002442 | 3.678e-16 | 0 | 0 |
| LLF | 9.311e-05 | 0.0002361 | 3.69e-16 | 0 | 0 |

LLF gave 4.9% less shell error and 3.3% less global error than HLLC. Refining from 24³ to 32³ reduced shell error by 12.2% for HLLC and 14.3% for LLF. The shell error converges more slowly than the global error on these two grids. The global and shell errors measure the density increment, normalized by the reference stellar mass. The shell spans both sides of the surface where |H_ref| ≤ 0.05.

## Balance and positivity

These peaks include the open-boundary fluxes and are measured after every full step. Mass, total energy and angular momentum are relative to the initial magnitudes. The total energy includes ½∫ρΦ dV. Linear momentum error is divided by initial mass and has velocity units. The thermal minimum covers wet nodes and the recorded stage checks, excluding exact vacuum.

| Start at 32³ | Flux | Mass | Energy | Linear | Angular | Min. thermal |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| discrete | HLLC | 3.71e-17 | 2.98e-16 | 5.39e-18 | 3.06e-17 | 2.27e-234 |
| discrete | LLF | 4.74e-17 | 1.11e-16 | 7.41e-18 | 2.2e-17 | 4.75e-314 |
| continuum | HLLC | 5.54e-17 | 1.99e-16 | 2.7e-18 | 3.19e-17 | 1.72e-221 |
| continuum | LLF | 6.28e-17 | 2.95e-16 | 3.67e-18 | 4.18e-17 | 1.24e-310 |
| steady | HLLC | 1.04e-17 | 4.69e-17 | 5.43e-18 | 2.37e-17 | 1.13e-14 |
| steady | LLF | 1.02e-17 | 4.51e-17 | 3.81e-18 | 1.21e-17 | 1.13e-14 |

At zero boost on 32³, normalized density drift was 1.42e-15 with HLLC and 1.688e-15 with LLF. Neither the energy limiter nor the FV transfers activated. Both cases held the rotating equilibrium inferred from the gas. All wet states recorded positive thermal energy. Some values were subnormal, so the positivity margin can be extremely small.

Across all 38 MrCharlie cases, peak errors were 1.56e-16 in mass, 4.28e-16 in energy, 1.49e-17 in linear momentum per unit mass and 4.29e-16 in angular momentum.

## Timestep sensitivity and local checks

The two additional 32³ half-step translations ran on Sagan, with 32 requested steps and the same end time. Percent changes compare with the standard 32³ MrCharlie translations. These controls are excluded from the refinement fits.

| Flux | Shell error | Shell change | Global error | Global change | Splits | Fallbacks |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HLLC | 9.717e-05 | -0.75% | 0.0002431 | -0.45% | 0 | 0 |
| LLF | 9.233e-05 | -0.84% | 0.000235 | -0.44% | 0 | 0 |

The four 8³ stationary rotation histories on Sagan were byte-identical to the previous implementation for one dynamical time. They cover axial and tilted spin with both fluxes. Peak pointwise density drift was 7.22e-15. All seven standalone regression programs passed, including oblique translation with a thermal perturbation and rejection of infeasible impulses, energies and transfers. The motion check also passed AddressSanitizer and UndefinedBehaviorSanitizer.

## Accuracy tradeoffs

The 32³ continuum translations also completed without fallback or subdivision. Their shell errors were 1.1911 × 10⁻⁴ for HLLC and 1.1199 × 10⁻⁴ for LLF. The previous continuum HLLC run had stopped before the midpoint. The previous continuum LLF run finished with 36 rotating-balance fallbacks. The new LLF continuum shell error is **3.4% higher** than that earlier value. The new LLF global error improved by 1.0%. On 8³ the continuum shell errors also increased, by about 43% for HLLC and 45% for LLF. On 12³ through 24³ both continuum shell errors decreased. For the discrete translation the two methods agree with their earlier 8³–24³ shell errors to within 2 × 10⁻⁷ in relative terms.

At 32³ the discrete shell error continues to fall, but the last refinement gives orders of only 0.45 and 0.54. The tests support short-time convergence of the density increment in the surface band. They do not establish an asymptotic first-order surface rate.

## Refinement

### Discrete equilibrium

| M | Shell HLLC | Shell LLF | Global HLLC | Global LLF | Splits HLLC | Splits LLF |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 0.0003359 | 0.0003421 | 0.00262 | 0.002647 | 0 | 0 |
| 12 | 0.0001906 | 0.0001926 | 0.001291 | 0.001304 | 0 | 0 |
| 16 | 0.0001408 | 0.0001401 | 0.0007914 | 0.0007834 | 0 | 0 |
| 20 | 0.0001209 | 0.0001186 | 0.0005321 | 0.0005232 | 0 | 0 |
| 24 | 0.0001115 | 0.0001087 | 0.0004033 | 0.0003946 | 0 | 0 |
| 32 | 9.79e-05 | 9.311e-05 | 0.0002442 | 0.0002361 | 0 | 0 |

### Independent continuum profile

| M | Shell HLLC | Shell LLF | Global HLLC | Global LLF | Splits HLLC | Splits LLF |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 0.001453 | 0.001397 | 0.007661 | 0.007275 | 0 | 0 |
| 12 | 0.0006708 | 0.0006298 | 0.002923 | 0.002785 | 0 | 0 |
| 16 | 0.000349 | 0.0003254 | 0.001506 | 0.001454 | 0 | 0 |
| 20 | 0.0002274 | 0.0002133 | 0.0009282 | 0.0008996 | 0 | 0 |
| 24 | 0.0001672 | 0.0001583 | 0.0006345 | 0.0006177 | 0 | 0 |
| 32 | 0.0001191 | 0.000112 | 0.0003502 | 0.00034 | 0 | 0 |

### Observed orders at t = 0.6

The six-grid rate is a least-squares fit of log error against log element width. The last two rows per profile give two-grid rates. These are combined space and time errors.

| Profile | Grids | Shell HLLC | Shell LLF | Global HLLC | Global LLF |
| --- | ---: | ---: | ---: | ---: | ---: |
| discrete | 8–32 | 0.884 | 0.933 | 1.708 | 1.743 |
| discrete | 16→32 | 0.525 | 0.589 | 1.696 | 1.730 |
| discrete | 24→32 | 0.453 | 0.537 | 1.744 | 1.785 |
| continuum | 8–32 | 1.863 | 1.874 | 2.227 | 2.208 |
| continuum | 16→32 | 1.551 | 1.539 | 2.104 | 2.097 |
| continuum | 24→32 | 1.179 | 1.202 | 2.066 | 2.076 |

### Intervention at 32³

| Profile | Flux | All mass transfers | Across faces | Limited visits | Energy returned | Peak input e |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| discrete | HLLC | 193,000 | 42 | 57,913,324 | 8.533e-11 | 2114 |
| discrete | LLF | 165,806 | 54 | 28,047,230 | 5.961e-11 | 217.6 |
| continuum | HLLC | 408,263 | 173 | 87,451,667 | 4.598e-10 | 7030 |
| continuum | LLF | 360,125 | 129 | 62,160,884 | 1.514e-10 | 1.051e+04 |

Each limited visit is a node at one accepted Euler stage and can count the same node repeatedly. Energy returned sums all withdrawals over the accepted stages divided by the magnitude of the initial total energy. It measures cumulative redistribution. The net energy error is reported separately. “Across faces” counts the subset of mass transfers using a neighboring element. “Peak input e” is the largest specific gas energy found before limiting.

### All MrCharlie runs

| Group | Runs | Euler stages | Fallbacks | Subdivisions | Heat shortfalls |
| --- | ---: | ---: | ---: | ---: | ---: |
| discrete | 12 | 1120 | 0 | 0 | 0 |
| continuum | 12 | 1120 | 0 | 0 | 0 |
| steady | 6 | 560 | 0 | 0 | 0 |
| half | 6 | 960 | 0 | 0 | 0 |
| reverse | 2 | 120 | 0 | 0 | 0 |
| all | 38 | 3880 | 0 | 0 | 0 |

A fallback repeats a predictor without the rotating subtraction. A subdivision replaces one requested RK step by two smaller ones. The static controls use zero speed, the 12³ reverse controls use −0.12, and the MrCharlie half-step cases use 8³, 16³ and 24³.

## Mechanism

In the earlier LLF replay, a surface predictor at stage time 0.43125 tried to change density from 2.73 × 10⁻⁹ to −2.83 × 10⁻⁹. Its own element lacked enough mass. Extending the transfer to adjacent elements alone left thermal failures. Dilute parcels can also carry enough momentum or thermal energy per unit mass to violate the local Courant condition on the next stage. Limiting velocity alone leaves the sound speed unbounded.

A local ablation with only the new specific-energy bound completed both discrete translations without splitting a step. It withdrew the rotating residual on 21 HLLC stages and 14 LLF stages out of 160. Shell errors rose to 1.8285 × 10⁻⁴ and 1.4653 × 10⁻⁴ respectively. These Sagan pilots motivated keeping two changes together.

### 1. Transfer a signed remainder across an element face

The moving finite-volume predictor first tries the existing element-local rollback. If the largest wet quadrature mass in that element cannot absorb the increment, any purely thermal deficit still uses the heat budget. Otherwise, empty the node and queue **its entire signed predicted state**, including the old gas. Finish all local predictions and thermal exchanges before searching the six face neighbors. Merge into the largest eligible quadrature mass that stays admissible after the merge. Check the actual sums for positive tracer, adequate density and positive thermal energy. Multiple withdrawals see the updated receiver.

For a remainder Uᵢ at node i and receiver j, add (wᵢ/wⱼ)Uᵢ to the receiver, with an additional energy term (wᵢ/wⱼ)ρᵢ(Φᵢ − Φⱼ) using the old potential. This preserves the weighted sum of gas energy plus ρΦ at fixed potential. Record the change wᵢρᵢ(**x**ⱼ − **x**ᵢ) in the mass moment and refresh the limiter's predicted density. The subsequent gravity work and impulse corrections see the resulting mass and momentum. Only the list of exceptional packets needs extra storage.

The existing reciprocal-range check now also covers rounded receiver sums and the heat-only path. Its scale is about 5.56 × 10⁻³⁰⁸ with a small allowance for rounding in a single RK mixture with vacuum. No mass is created. A dry state remains exactly empty. Scaled arithmetic still handles subnormal states.

### 2. Bound specific gas energy after each Euler update

Let e = E/ρ include thermal and kinetic energy, with c² = γ(γ − 1)(e − |**v**|²/2). Cauchy–Schwarz gives

> (|vₓ| + |vᵧ| + |v<sub>z</sub>| + 3c)² ≤ (6 + 9γ(γ − 1)) e = 16e.

For these moving stars the target directional Courant sum is 0.9 on the narrowest LGL subcell. With λ = δt/(h/12), take e★ = 0.9²/(16λ²). Here δt = Δt/6 and λ = 0.24, so e★ = 0.87890625. Halving the requested step raises the bound by a factor of four. This construction uses the timestep and mesh spacing. It requires no supplied equilibrium or density-dependent switch.

* After gravitational work, scale momentum and E together by f = ρe★/E if E > ρe★. Density, tracer and potential are unchanged. Kinetic energy K scales by f². Thermal energy becomes f(E − K) + f(1 − f)K, which is positive for an admissible input.
* Accumulate removed energy and the remaining capacity Σ w max(ρe★ − E, 0). Return the energy to cooler wet nodes in proportion to their capacity. This **global** redistribution is the main physical compromise. It uses two scalar sums in the existing momentum projection, with no additional grid field or Poisson solve.
* Use the actual momentum and torque defects after scaling for the existing heat-limited correction. The reserve uses heat before the deposit. Momentum changes at fixed E. The correction checks positive thermal energy and the available impulse and rotation budgets.
* The speed bound applies to Euler outputs. RK mixing includes another gravitational energy correction, so the bound alone does not prove stability of the full update. Infeasible transfers or insufficient reserves can still trigger the original fallback or timestep retry. The stationary path skips both new interventions.

For the discrete 32³ translations the total energy returned over all Euler stages was less than 9 × 10⁻¹¹ of the magnitude of the initial total energy. This small fraction coexists with millions of limiter activations in dilute gas.

This is an experimental treatment for the translating, recovered rotating-star benchmark. It has no general positivity or convergence guarantee for shocks or prolonged motion. A fast or hot physical flow can also activate the bound. Keep gradual underflow enabled.

## Test definition

The isolated index 3/2 Cartesian polytrope has γ = 5/3, K = 0.4, 4πG = 1 and Ω = 0.09 about z. The box [−5, 5]³ contains M³ elements of 4³ LGL nodes, with vacuum outside the star. Both variants use HLLC between elements. Only the internal subcell solver changes. Each test recovers the rotating state and drift from the gas. The **discrete** initial state is a Cartesian self-consistent field solution. The **continuum** control samples an independent axisymmetric profile, which need not satisfy the discrete force balance.

The standard translation uses M/2 full SSPRK(10,4) steps to t = 0.6 at speed +0.12. At M = 32 the 16 requested steps have Δt = 0.0375, with ten Euler stages each. The exact displacement is 0.072, or 0.2304 element widths. This is a short translation. **Global** measures the quadrature L1 error in the density change from t = 0 relative to the independently translated reference change. **Shell** sums the same error over |H_ref(t)| ≤ 0.05 on both sides of the free surface. Both use the full reference mass in the denominator. An observed rate measures this density error and does not directly measure interface position.

## Related work

[Berger and Giuliani](https://arxiv.org/abs/2005.05734) redistribute finite-volume states conservatively in overlapping small-cell neighborhoods. [Bollermann, Kurganov and Noelle](https://www.math.umd.edu/~tadmor/centpack/publications/files/Bollermann-Kurganov-Noelle-centpack.pdf#page=10) restrict drainage at wet–dry fronts. Both motivate controlling a locally infeasible update while retaining the requested global step. I found no exact precedent for pairing the signed stellar transfer with this specific-energy limit and the existing self-gravity, impulse and torque corrections.
## Reproduction

The [MrCharlie table](results/nodal_courant_mrcharlie.csv) combines the main sweep and two additional stationary 32³ cases. The standalone FFTW driver was built on Sagan with GCC 13. It has no HPX dependency. The code section of a separate rebuild from this worktree matched the tested executable byte for byte.

Set `AT` to the AstroTiger checkout. From an empty working directory on a machine with NumPy, SciPy and FFTW, generate the reference and build the driver. Adjust CPU assignments to match the host.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH="$AT/benchmark"
python3 "$AT/benchmark/nodal_surface_profile.py" > profile.txt
g++-13 -std=c++23 -O3 -DNDEBUG -march=x86-64-v3 -ffp-contract=off \
    -I"$AT/include" "$AT/benchmark/nodal_surface_accuracy.cpp" -lfftw3 -o courant
python3 -B "$AT/benchmark/nodal_motion_runs.py" full ./courant 2 3 4 5 6 7 8 9 > full.txt
python3 -B - <<'PY' > steady.txt
from nodal_motion_runs import run
jobs = [(s, 32, 16, 0., 'discrete') for s in ('HLLC', 'LLF')]
raise SystemExit(bool(run('steady', './courant', (10, 11), jobs)))
PY
python3 -B "$AT/benchmark/nodal_motion_check.py" full summary.csv steady
```

For just the target pair run `./courant HLLC 32 full 16 .12 .6 discrete` and repeat with `LLF`. Replace 16 with 32 for the Sagan timestep control. Build `check_motion.cpp` with the same flags for the single-packet, conservation, rejection, oblique translation and thermal perturbation checks.
