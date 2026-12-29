# Bowen–York binary inspiral and merger

Build the standalone `binary_inspiral` and `check_binary_inspiral` targets.
They share the production vacuum FO-CCZ4 operator. The orbital grid and
time integrator are independent of the head-on axisymmetric driver.
One process is sufficient. The optional OpenMP workshare covers only the
independent cell updates. Set OMP_NUM_THREADS explicitly and pin the workers
to reserved physical cores. Diagnostic sums are serial.

## Initial data and evolution

The default is the nonspinning equal-mass [QC-0 late inspiral and plunge](https://arxiv.org/pdf/gr-qc/0601026#page=3).
Each bare mass is 0.453. The centers are at x = ±1.17, with
opposite y momenta ±0.333. The linear momentum vanishes and
J_z = 2 × 1.17 × 0.333. Coordinates and times are in the original code
units. The numerically estimated ADM mass is close to 1.

The [puncture split](https://arxiv.org/abs/gr-qc/9703066) is
ψ = 1 + Σ m/(2r) + u. The two [Bowen–York tensors](https://einsteintoolkit.org/thornguide/EinsteinInitialData/TwoPunctures/documentation.html)
add before contraction. We solve Δu = −ÂᵢⱼÂⁱʲ/(8ψ⁷) with the same
octant finite-volume discretization and exterior monopole condition as
[Movies](movie_review/mergers/README.md). The converged correction is
even in each coordinate. The tensor has fewer symmetries. The initial
conformal metric is flat, K = 0, Ã = ψ⁻⁶ Â, and α = W = ψ⁻².
The shift, driver and Z4 fields vanish initially. We set first gradients
from the corrected data once at startup.

* Evolve all 58 [FO-CCZ4 fields](https://arxiv.org/abs/1707.09910),
  including the auxiliary fields. As in the [head-on driver](binary_puncture.md),
  store bounded α, W, ∂ᵢα, ∂ᵢW and apply the product rule for the
  logarithmic RHS. Use definition damping of strength 2, advective 1+log
  slicing, live Gamma driver f = 0.75, η = 1, κ₂ = 0, κ₃ = 1 and
  [κ₁ = 0.1/α](https://arxiv.org/pdf/1307.7391#page=13). Project algebraic
  constraints at each SSPRK3 stage. A nonpositive lapse or W fails the run.
* Use the inertial Cartesian map x = h q + (L − N h) (q/N)⁹, q = i + ½,
  on each axis. The full grid would have (2N)³ cells. Store all x,
  positive y and positive z. Map the other quadrants by a half-turn in
  xy and equatorial reflection, including all derivative indices.
  Use fourth-order centered differences with a fourth-order biased
  correction to advection and [sixth-derivative KO dissipation](https://arxiv.org/pdf/2112.10567#page=9)
  of strength 0.32. Outer face ghosts retain nearest initial data. The
  coarsened far field and fixed outer boundary limit long evolutions.
* Advect the positive initial x puncture with −β interpolated cubically
  at each RK stage and recover its partner by symmetry. Unwrap the
  coordinate phase every time step. Separation and turns depend on gauge.
  The common marginally outer trapped surface (MOTS) is checked separately.
* Report coordinate-volume weighted RMS on 1.5 ≤ r ≤ 3 at all resolutions,
  including the map Jacobian. Use the Hamiltonian, three momentum
  components and all 33 stored first-derivative definition errors. Differentiate
  measured fields for the diagnostics even off the definition constraint
  surface. Also record the unmasked maximum |Θ|. Initial reduction error is
  zero by construction. The elliptic residual is a different discrete
  diagnostic from the independently evaluated FO Hamiltonian norm.

## Reproduction

Set `build` to a configured Release directory with testing enabled.

```sh
cmake --build "$build" --target binary_inspiral check_binary_inspiral
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ctest --test-dir "$build" -R '^BinaryInspiral[.]' --output-on-failure
```

The executable writes CSV to standard output. Positional arguments are
`N END INTERVAL [HALF_SEPARATION MASS PY CENTRAL_SPAN EDGE CFL] [PREFIX]`.
N counts positive cells per axis. Defaults are 64, 23.52, 32, 1.17, 0.453,
0.333, 2.8, 38, 0.35. INTERVAL is in steps. Zero gives only endpoints.
CENTRAL_SPAN is N h. The actual time step divides END evenly. Optional
snapshots use the Movies binary layout and require a fresh prefix.
The default CLI run starts from the last part of the orbit. For a
[wider binary](https://arxiv.org/pdf/gr-qc/0601091#page=2), positive
x, bare mass and transverse momentum can instead be set to 3, 0.47656
and 0.13808, respectively. A wider start requires a separate mesh,
boundary and convergence study.

Set `out` to a fresh directory for the matched-grid check. The Python horizon check
uses NumPy and the repository's independent Movies finder. The horizon search
processes the finest grid only. The following Bash example retains snapshots
for all four grids (about 2.6 GiB) to allow separate area checks.

```sh
mkdir -p "$out/snap"
for n in 32 40 48 64; do
    mkdir "$out/snap/$n"
    "$build/binary_inspiral" "$n" 23.52 "$((n/2))" "$out/snap/$n/s" > "$out/$n.csv"
done
python3 -B tests/check_binary_inspiral.py "$out"/{40,48,64}.csv --snapshots "$out/snap/64/s"
```

## MrCharlie study

On a stretched grid with h = 2.8/N, L = 38 and Δt = 0.35 h,
advance 24N steps to t = 23.52. Record every N/2 steps (0.49 code time).
Compare the final norm and the RMS over all 48 noninitial samples at
identical coordinate times. Track the count of pointwise improvements too.
We first ran N = 32, 40 and 48. The coarsest refinement failed, so we
extended the study to 64. Running the checker on all four should fail
on 32 → 40.

| N | ADM estimate | H final | Momentum final | Reduction final | H time RMS | Momentum time RMS | Reduction time RMS |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 32 | 1.009193 | 1.17022e-2 | 1.01453e-2 | 2.36217e-4 | 8.81409e-3 | 9.93614e-3 | 3.05355e-4 |
| 40 | 1.008707 | 1.55170e-2 | 1.57056e-2 | 1.00173e-4 | 1.36225e-2 | 1.20094e-2 | 1.28611e-4 |
| 48 | 1.008445 | 1.38806e-2 | 1.31201e-2 | 5.19021e-5 | 1.06567e-2 | 9.27153e-3 | 6.20526e-5 |
| 64 | 1.008186 | 3.82824e-3 | 3.24875e-3 | 1.75485e-5 | 2.30229e-3 | 2.09211e-3 | 1.53729e-5 |

Hamiltonian and momentum improved at only 19 and 18 of 48 times from
32 to 40. As a cross-check on these runs, differentiating the saved
metric and curvature with the Movies fourth-order mixed and second
derivative operators reproduced the same reversal. Those independent
derivatives gave H time RMS 0.00877, 0.01363, 0.01067 and 0.002314, and
momentum time RMS 0.00994, 0.01201, 0.00927 and 0.002092.
From 40 to 48 all three constraints decreased at all 48 evolved
samples. The same holds from 48 to 64. This measures convergence on
the stated shell. The pairwise rates differ substantially and do not
establish asymptotic order. The final unmasked maximum |Θ| was 0.1568,
0.1119, 0.1261 and 0.1905 in increasing grid order. It showed no convergence.

A small expansion residual alone was misleading. The late common candidates
at N = 32, 40 and 48 had areas 53.254, 64.465 and 57.418. All exceeded
the Movies sanity screen of 1.01 × 16π times the initial ADM estimate
squared. We reject those late surfaces. This empirical mass-scale screen
is not a general theorem for apparent horizons. See the
[Movies area check](movie_review/mergers/README.md#orbital-verification).

At N = 64 the initial individual area was 13.4231 (equal by symmetry).
We followed the common surface backwards from t = 23.52 with the
degree-12 finder and six-point field interpolation. Nine consecutive
samples passed the scaled expansion limit of 0.02 and the area check.
The earliest accepted sample was at t = 19.60 after 0.563 coordinate
turns, with area 40.9250 and scaled residual 0.01339. The fit at 19.11
failed the residual cut. The cadence and finder limit the onset estimate.

At t = 23.52 the area was 43.98819 with residual 0.002962. Repeating
the search at degree 14 from a larger spherical seed of radius 1.25
gave 43.98821 with residual 0.001576. The independent area also agreed
within 0.003% at t = 21.56. The punctures completed 0.754 coordinate
turns and the separation fell from 2.34 to 0.458. These checks support
a merger on the finest grid. We cannot infer a converged merger time,
a final stationary remnant or waveform accuracy.

The focused Release build used GCC 13.3 and the production vacuum
operator with `-O3 -march=native -fno-fast-math -ffp-contract=off`.
We built the two inspiral executables in isolation on MrCharlie.
The CTest checks the boosts and elliptic residual independently,
validates snapshots and rejects invalid input. On the short N = 16 run,
histories and every snapshot matched byte for byte with one, two and
three pinned workers. Rebuilding Movies
before and after sharing the Bowen–York header gave identical five-step
head-on and orbital output.

We chose N = 64 and a history interval of 32 steps as defaults after
this study because only N = 64 passed the late horizon check.
A clean rebuild gave identical solver libraries, short trajectories and
the full N = 64 initial slice. The histories used explicit arguments.
