# Axial M3 and M4 on the 1D Gaussian pulse

## What changed

The [M2 predictor and correction](../m2_solver/README.md) also work with
the cubic and quartic gray entropy distributions. Here flux and skewness
are independent. A state can have zero flux and a nonzero third moment.
The predictor treats both as signed inputs. The same 64 Gauss–Legendre
nodes, entropy, cone tests, residual tolerances and positive line search
are used to validate the fit. No new per-cell storage is needed.

[Monreal and Frank, sections 3–4](https://arxiv.org/pdf/0812.3063#page=6)
describe gray entropy closures and interpolation of normalized closing moments.
[Alldredge, Hauck, O'Leary and Tits, section 1](https://arxiv.org/pdf/1306.2881#page=3)
discuss interpolation of initial guesses for Newton iterations. I found no
direct precedent for this particular combination of parity-constrained
rational guesses and an error-controlled correction for gray M3 and M4.

### Predictor

Let x, p, q and r be the moments of orders 1–4 divided by energy, with
unit light speed. Use the following coordinates on the interior of the
moment cone.

* v = (p − x²)/(1 − x²), y = v − 1/3.
* t = (q − xp)/(p − x²) − (x − q)/(1 − p).
* For M4 only, L = p² + (q − xp)²/(p − x²), U = p − (x − q)²/(1 − p),
  z = (r − L)/(U − L) − 2/5.

The [generator](predict.py) uses synthetic tensor grids of 11³ and 7⁴
Chebyshev points. The ranges are |x| ≤ 0.84, 0.18 ≤ v ≤ 0.51,
|t| ≤ 0.27 for M3 and |t|, |z| ≤ 0.08 for M4. It solves the discrete
gray problem at each point and fits the differences between the multipliers
and their isotropic values. We selected the ranges after checking the pulse,
including the accumulated effect of skew on the M4 result. The fit itself
uses only synthetic states. Total-degree-four
numerators share one even denominator.
The coefficients occupy 712 bytes for M3 and 1,728 bytes for M4. The constant and linear terms
of the quotients are fixed by isotropy and its Legendre linearization.
Reflection reverses x and t and preserves y and z. Each numerator
therefore needs only the monomials with the corresponding parity in
x and t. Run `python3 predict.py` with NumPy to print the tables in
source order. The last digits may depend on the linear algebra library.

### Acceptance tests

With N = 4 for M3 and 5 for M4, define a polynomial
Z(μ) = Σᵢ αᵢ μⁱ of degree N − 1. A single positive angular sum returns
the moments uⱼ = Σ w μʲ/Z⁴ through order N and derivatives
hⱼ = Σ 4w μʲ/Z⁵ through order 2N − 1. Only the last derivative is
extra. We check the original convex dual decrease at each trial and
use an LDLᵀ solve for Hδ = u − target, Hᵢⱼ = hᵢ₊ⱼ, on the N fitted
moments. The fast path returns the uncorrected closing moment u[N] only when
even residuals are at most 3 × 10⁻¹⁵ and odd residuals at most
5 × 10⁻¹⁵ max(|x|, |q|). These limits reserve two extra decimal digits
compared with the original convergence test.

The last step can instead return u[N] − Σⱼ h[N+j] δⱼ if the linearization
is accurate enough. For u₀ < 1.01 every normalized GL64 weight exceeds
0.0008 and every Z exceeds 0.15. With ‖δ‖₁ < 0.001 the denominators
stay positive. Taylor's theorem bounds the error in each moment by

```
[10/(4 × 0.15)] (1 − 0.001/0.15)⁻⁶ δᵀHδ < 20 δᵀHδ.
```

We require 0 ≤ δᵀHδ ≤ 1.5 δᵀ(u − target). Since the dual curvature
can grow by at most (1 − 0.001/0.15)⁻⁵, this gives sufficient descent.
The remainder budget is 10⁻¹³ max(|x|, |q|). The linear solve defect
must be at most 10⁻¹⁴ for even moments and 10⁻¹⁴ max(|x|, |q|) for
odd moments. These checks preserve the relative tolerance on weak odd
moments. Otherwise another full step may be tried.

The predictor has a five-pass limit. A rejected trial, an out-of-domain
input or an exhausted budget uses the original damped solve from isotropy.
The original boundary formulas, unresolved-state errors, nondefault polar
grids, outgoing hemisphere fits and multidimensional solves are unchanged.

## Accuracy and work on the pulse

The test evolves a periodic Gaussian of width 0.05 above a constant
background of 0.0001 in 256 cells with DG order 3 and scattering opacity
5. The original build is `97aefb0`. The updated build adds the closure
changes in `d1fb30f`. The later material and thin-scattering fixes are
separate from these two frozen binaries.

[Errors](accuracy.csv) are relative L1 percentages against the independent
[Fourier and discrete ordinates solution](../gaussian.py) with 64 angles
and 512 RK4 steps, averaged over cells. Energy uses the norm of the
reference pulse above background. Flux uses its own absolute norm.
The last column checks all evolved moments against the original build.

| Time | Model | Energy error | Flux error | Largest absolute change |
| ---: | --- | ---: | ---: | ---: |
| 0.01 | M1 | 0.000476262% | 0.175504% | 0 |
| 0.01 | M2 | 0.00000571703% | 0.000124877% | 0 |
| 0.01 | M3 | 0.000000307301% | 0.00000415920% | 2.66 × 10⁻¹⁴ |
| 0.01 | M4 | 0.00000388376% | 0.00000675833% | 2.78 × 10⁻¹⁵ |
| 0.2 | M1 | 11.6765% | 24.9642% | 0 |
| 0.2 | M2 | 0.905025% | 3.49270% | 0 |
| 0.2 | M3 | 0.263764% | 0.320562% | 4.42 × 10⁻¹³ |
| 0.2 | M4 | 0.0982353% | 0.208863% | 7.73 × 10⁻¹³ |

At 22 steps M3 has the lowest errors. At 427 steps M4 reduces the M3
energy error by a factor of 2.69 and the flux error by a factor of 1.53.
This compares complete schemes, including their numerical fluxes.
Doubling both reference resolutions changed the full-pulse energy and
flux by 3.19 × 10⁻¹¹ and 9.35 × 10⁻¹¹ in relative L1. The largest
change in either error fraction from the solver optimization was
1.47 × 10⁻¹³. Conservation, moment bounds and reflection also passed.

An initial M4 trial with |t| ≤ 0.27 and the original residual tolerances
moved eight cell values by more than 10⁻¹² at the final time, with a
maximum change of 1.41 × 10⁻¹². Tightening the uncorrected residual limits
alone left a 1.27 × 10⁻¹² maximum. The smaller M4 skew interval and tighter
limits together passed the original checks on both hosts.

A separate extended-precision forward check used a positive denominator
1 + 0.35 a s μ + 0.21 b μ² + 0.17 c s μ³ + 0.13 d μ⁴. Each coefficient
index a, b, c, d ranges over 0, ±0.2, ±0.5, ±0.8, ±1 with d = 0 for M3.
The odd scale s ranges over 1, 10⁻¹⁸, 10⁻¹⁰⁰. We summed the GL64
intensities at s = 1 and used their first variation for the two weak
odd scales to avoid subtractive loss. Maximum closure error on MrCharlie
was 2.23 × 10⁻¹⁶ or less for 2,187 M3 states and 1.82 × 10⁻¹³ or less
for 19,683 M4 states. The M4 error divided by max(|x|, |q|) stayed below
3.75 × 10⁻¹³ when the scale was nonzero. Reflections agreed exactly.

### Angular evaluations

[Separate counters](count.py) on Sagan counted each angular trial, including
partial trials rejected on a nonpositive denominator. Each instrumented
pulse reproduced the corresponding uninstrumented CSV byte for byte.

| Model | Original trials | Predicted-path trials | Damped trials after update | Total reduction |
| --- | ---: | ---: | ---: | ---: |
| M3 | 9,764,966 | 4,777,908 | 0 | 51.1% |
| M4 | 9,893,176 | 3,534,786 | 2,849,625 | 35.5% |

Both full runs made 1,747,968 nontrivial closure calls. M3 finished
419,612 in one predicted pass and all within four passes. M4 finished
402,868 in one pass and used the original solver in 360,488 calls
(20.6%). Each predicted pass also does extra derivative and residual work.

## Measured runtime

The [72 timings](samples.csv) are from MrCharlie on 27 December 2026,
11:21:21–11:22:20 CST. Both binaries used GCC 13.3 on a Xeon Gold 5118,
`-O3 -march=native -fno-fast-math -ffp-contract=off`. We verified both
executable hashes and pinned one worker to CPU 15 in a coordinated
exclusive window. During the three-second preflight the node was 0.22%
busy, CPU 15 was 0.33% busy and sibling 39 was idle. Over the run the
node was 2.28% busy including the benchmark, CPU 15 was 98.97% busy and
the reserved sibling was 0.17% busy.

Each of the six rounds rotates the six cases by one place. Every solve
runs in a fresh process. The timer includes the production diagnostics
and excludes process startup and CSV output. The table gives medians
and observed ranges in milliseconds. Speedups and costs are ratios of
medians. M1 and M2 are unchanged controls, measured once per round.

| Time | Model | Original (ms) | Current (ms) | Speedup | Cost vs M1 |
| ---: | --- | ---: | ---: | ---: | ---: |
| 0.01 | M1 | — | 2.65 (1.93–5.50) | — | 1.00× |
| 0.01 | M2 | — | 25.19 (23.72–37.31) | — | 9.51× |
| 0.01 | M3 | 67.15 (65.59–67.68) | 57.34 (56.83–69.69) | 1.17× | 21.65× |
| 0.01 | M4 | 87.71 (87.11–109.30) | 54.28 (52.41–55.40) | 1.62× | 20.49× |
| 0.2 | M1 | — | 37.24 (34.47–39.66) | — | 1.00× |
| 0.2 | M2 | — | 459.34 (458.26–463.95) | — | 12.33× |
| 0.2 | M3 | 2243.06 (2226.78–2253.83) | 1397.07 (1384.98–1409.76) | 1.61× | 37.52× |
| 0.2 | M4 | 2926.26 (2922.66–2950.50) | 1895.04 (1888.83–1911.12) | 1.54× | 50.89× |

Both full-pulse solvers improved in every round. M4 costs 36% more
than M3 over the full evolution, with lower energy and flux errors.
On the short pulse M4 was slightly faster than M3. M3 improved in five
of six short runs and M4 in all six. Short-run ratios to M1 are more
sensitive to timing variability because that control lasts only a few
milliseconds. These measurements apply to the axial CPU problem.

## Recheck with the other radiation changes

The integrated Sagan run also includes two independent fixes. The gray
exchange code now rejects nonfinite material parameters before the
zero-step return and keeps the emission coefficient in extended range
until it is combined with heat. This relies on the wider exponent range
of `long double` on the tested hosts. Thin scattering now uses
τ/(1 + τ) for τ < 1, retaining a contribution even if the damping
rounds to one. The CPU and CUDA regressions include τ = 2⁻⁵⁵.

Across the same eight cases the largest absolute moment change from the
original build was 7.79 × 10⁻¹³ or less. All 255 focused CPU tests, 12
AMR and octant tests and 10 CUDA tests passed twice. On nondefault
angular grids with 16 and 20 latitudes, all 4,914 closure results matched
the original exactly.

## Reproduction

Build the [study driver](../target.cmake) for each revision and put the
two executables named `gray_study` into separate directories. The measured
builds selected just the four Gaussian entry points in [study.cpp](../study.cpp)
and used function and data sections with linker garbage collection.
The simulation functions and closure code are the production sources.
Run these commands from a results directory with absolute paths to the
new study scripts and both binary directories. Use separate jobs for
the profiles and the timings. Set `study` to the updated
`benchmark/radiation_moments` directory and `build` to the updated build
directory. The counter script requires GCC, the Unix Makefiles generator
and `-DCMAKE_EXPORT_COMPILE_COMMANDS=ON`. It compiles instrumented copies
in a temporary directory and checks them against the two plain binaries.
Use a single pinned CPU, reserve its sibling, and set `OMP_NUM_THREADS`
and `OPENBLAS_NUM_THREADS` to 1.

```sh
python3 "$study/m34_solver/count.py" "$build" "$old/gray_study" "$new/gray_study"
python3 "$study/axial_m23/compare.py" profiles "$old" "$new"
python3 "$study/axial_m23/compare.py" accuracy "$old" "$new" > accuracy.csv
python3 "$study/axial_m23/compare.py" timings "$old" "$new" --baseline-from 3 --rounds 6 > samples.csv
```
