# The M2 entropy solve on the 1D Gaussian pulse

## Where the time went

The [earlier comparison](../axial_m23/README.md) measured a 44-fold gap
between M2 and M1 at t = 0.2. Both already use the correct 1D symmetry.
M1 evaluates a closed expression for pressure. M2 evolves pressure and
has to recover the third moment Q from the gray entropy distribution.

For the 256-cell, order-3 DG pulse with opacity 5, a separate sampling
run on MrCharlie attributed 241 of 246 samples to three routines in the
M2 inversion. The slab Newton driver accounted for 40.65%, the paired
intensity and derivative for 31.30%, and the rest of the angular sum
for 26.02%. These are self samples. Small routines can be inlined into
their callers. The counts below come from a separate instrumented build.
All three executables produced identical CSVs within each revision.

| Work at 427 steps | Original | Optimized |
| --- | ---: | ---: |
| Slab closure calls | 1,748,992 | 1,748,992 |
| Nontrivial fits | 1,747,968 | 1,747,968 |
| Accepted in one predicted pass | 0 | 1,728,647 |
| Fits starting at isotropy | 1,747,968 | 19,321 |
| Angular trials including rejected steps | 9,295,724 | 1,852,558 |
| Backtracks | 567,742 | 0 |

The original solver made 5.32 angular trials per nontrivial fit, starting
from isotropy each time. A rejected trial may stop at the first invalid
group of ordinates. The new path accepts 98.9% of these fits in one pass.
It reduces the number of trials by a factor of 5.02. Each predicted pass
also evaluates a small rational function and an extra derivative.

## Method and error control

[Monreal and Frank, sections 3–4](https://arxiv.org/pdf/0812.3063#page=6)
give the gray entropy closure and interpolate normalized closing moments.
[Alldredge, Hauck, O'Leary and Tits, section 1](https://arxiv.org/pdf/1306.2881#page=3)
discuss interpolated initial guesses for entropy optimization. I found no
direct precedent for this specific combination of a gray multiplier fit
and a bounded one-pass correction.

Write f = F/E in unit light speed and p = Pxx/E. The
[predictor generator](predict.py) solves for the three multipliers at
24 × 24 Chebyshev points in s = f² and v = (p − s)/(1 − s), on
[0, 0.72] × [0.17, 0.46]. It fits the differences from isotropy in
(α₀, α₁/f, α₂) with three total-degree-eight numerators and one shared
denominator. The 44 rows of four doubles occupy 1,408 bytes. No pulse
data, mutable cache or extra per-cell fields are used. Run the generator
with NumPy to print the coefficient rows in source order. Last digits of
the fitted coefficients can depend on the linear algebra library.

The fitted multipliers are an initial guess. For m = (1, μ, μ²) and
z = α·m, use the original 64-node rule with weights w including the
half-range normalization. One pass accumulates the four moments
uᵢ = Σ w μⁱ / z⁴ and six derivatives hᵢ = Σ 4w μⁱ / z⁵.
Solve Hδ = r for Hᵢⱼ = hᵢ₊ⱼ, r = (u₀ − 1, u₁ − f, u₂ − p).
The corrected Q/E is u₃ − (h₃, h₄, h₅)·δ. This is the linearized
value at α + δ. The following checks bound the cost of omitting a
second angular sum.

* Require positive trial denominators and the original dual decrease
  from isotropy. Each normalized GL64 weight exceeds 0.0008, so
  u₀ < 1.01 implies every z > 0.15.
* Require ‖δ‖₁ < 0.001. Every corrected denominator stays positive.
  Taylor's theorem for z⁻⁴ bounds the absolute remainder of **each**
  moment by 10/(4 × 0.15) × (1 − 0.001/0.15)⁻⁶ δᵀHδ < 20 δᵀHδ,
  since |μ| ≤ 1. Require that last bound to be at most 10⁻¹³ |f|.
  Check the linear solve defect separately to 10⁻¹⁴ for even moments
  and 10⁻¹⁴ |f| for flux. This leaves margin inside the existing
  3 × 10⁻¹³ tolerances, including relative accuracy for small flux.
* The dual along the step has second derivative at most
  (1 − 0.001/0.15)⁻⁵ δᵀHδ. Requiring 0 ≤ δᵀHδ ≤ 1.5 r·δ
  therefore guarantees the original Armijo decrease in exact arithmetic.

Any failed check or out-of-range input uses the original nonlinear
solve. Vacuum, zero flux, rays, unresolved moment checks, nondefault
angular grids, outgoing boundary fits and general tensor data keep
their existing paths. Only M2 requests the extra derivative.

## Accuracy

[Cell-average errors](accuracy.csv) were measured with the independent
[Fourier and discrete ordinates solution](../gaussian.py), with 64 angles
and 512 RK4 steps. Errors here are relative L1 percentages. The energy
denominator excludes the constant background. Flux uses its own norm.

| Time | Model | Energy error | Flux error | Maximum absolute field change |
| ---: | --- | ---: | ---: | ---: |
| 0.01 | M1 | 0.000476262% | 0.175504% | 0 |
| 0.01 | M2 | 0.00000571703% | 0.000124877% | 6.66 × 10⁻¹⁶ |
| 0.2 | M1 | 11.6765% | 24.9642% | 0 |
| 0.2 | M2 | 0.905025% | 3.49270% | 5.20 × 10⁻¹⁴ |

The last column compares the two builds across E, F and, for M2, Pxx.
The M2 error fractions shifted by at most 2.3 × 10⁻¹⁵. Doubling angular
and time resolution in the reference at t = 0.2 changed its energy and
flux by 3.19 × 10⁻¹¹ and 9.35 × 10⁻¹¹ in relative L1. The checks also
enforce energy conservation, finite bounded moments and reflection.

A separate Sagan check compared the original and new solvers at 135,596
pairs of (f, v), also evaluating negative f to check odd symmetry. Use
v = j/1000 for j = 160 through 470, and f = i/500 for i = 1 through 430
plus 10⁻²⁰⁰, 10⁻¹⁰⁰, 10⁻³⁰, 10⁻¹⁵, 10⁻⁹ and 10⁻⁶.
The largest absolute difference in Q/E was 2.16 × 10⁻¹³ or less.
The largest difference divided by |f| was 2.94 × 10⁻¹³ or less.
The comparison against known smooth intensities in the closure tests
uses an independent full-range summation in extended precision.

## Measured runtime

[Six rounds per endpoint](samples.csv) on MrCharlie, Xeon Gold 5118,
GCC 13.3, Release, native architecture, fast math and contraction disabled.
The baseline was d3b32ce. The optimized build used the solver changes
in 03f3828. Both used the same production Gaussian driver with file
output disabled, one solve per process, rotating all three positions.
Times exclude process startup and include the driver's diagnostics.

**Shared host.** On 27 December 2026, 08:13:41–08:14:09 CST, the
three-second preflight showed 62.64% host activity, 1.67% on the pinned
CPU 17 and 1.34% on sibling 41. Both were reserved. These are medians,
with the full observed range in parentheses, in milliseconds.

| Time | Steps | M1 | Original M2 | Optimized M2 | M2 speedup | M2 / M1 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.01 | 22 | 3.85 (3.43–5.55) | 76.91 (76.34–79.38) | 42.69 (41.37–44.32) | 1.80× | 20.0× → 11.1× |
| 0.2 | 427 | 63.75 (62.26–66.47) | 2700.24 (2688.65–2737.15) | 835.68 (829.70–850.56) | 3.23× | 42.4× → 13.1× |

Both runs start at isotropy. The shorter run spends a larger fraction
of its steps near that initial state. The remaining work includes a full 64-node
angular sum, a rational predictor and a three-variable linear solve.
In the optimized full run 41 of 79 samples were in the extended slab
sum and 34 in the slab driver. M1 needs neither the angular sum nor
the solve.

## Reproduction

Build the [gray study](../target.cmake) at both revisions and put each
executable in its own directory. The timed builds selected just the two
Gaussian entry points from [study.cpp](../study.cpp), with unused functions
and data in separate sections and linker garbage collection enabled.
The production driver and numerical kernels were compiled unchanged.
With absolute paths to the build and results directories, use the new
scripts for both revisions. Run the profile script in a separate empty
directory per build, using the GCC Unix Makefiles compilation database.

```sh
python3 "$study/m2_solver/profile.py" "$build"
python3 "$study/axial_m23/compare.py" profiles "$old" "$new" --through 2
python3 "$study/axial_m23/compare.py" accuracy "$old" "$new" --through 2
python3 "$study/axial_m23/compare.py" timings "$old" "$new" --through 2 --rounds 6
```

The profiler relinks the unchanged objects with the sampling runtime.
A second executable counts the work in a private copy of the closure.
Use the original uninstrumented executables for wall times.
