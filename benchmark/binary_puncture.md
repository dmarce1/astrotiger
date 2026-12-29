# Equal-mass head-on collision

Build the `binary_puncture` target in an OctoII CMake build. Run it without
arguments for the reference (N = 48) calculation. The executable prints
a CSV history on stdout. To collect three matched histories and check
convergence, run the following commands from the source root, with
`build` pointing to the configured build directory.

```sh
cmake --build "$build" --target binary_puncture check_binary_puncture
ctest --test-dir "$build" -R '^BinaryPuncture[.]' --output-on-failure
for n in 32 48 72; do
    "$build/binary_puncture" "$n" 8.4 16 .32 "$((7*n/8))" > "$n.csv"
done
python3 tests/check_binary_puncture.py 32.csv 48.csv 72.csv
```

Arguments are the cell count on each positive axis, end time in ADM mass
units, outer coordinate radius on each axis, Courant factor, history
interval in steps and an optional octant file prefix. Zero interval gives
the initial and final states. Use a fresh directory for optional snapshots.
An occupied snapshot path fails the run. Set `OPENBLAS_NUM_THREADS=1` for
single-core off-line analysis with NumPy. For example, to check the
finest history for common marginally outer trapped surfaces, use

```sh
mkdir head_on
"$build/binary_puncture" 72 8.4 16 .32 63 head_on/s > 72.csv
OPENBLAS_NUM_THREADS=1 python3 tests/check_binary_puncture.py 32.csv 48.csv 72.csv --snapshots head_on/s
```

## Physical problem

Use G = c = M_ADM = 1. Initially both bare masses are 1/2 and the
punctures are at x = ±1/2. The time-symmetric [Brill–Lindquist
solution](https://arxiv.org/pdf/gr-qc/0604015#page=9) has
ψ = 1 + 1/(4r₊) + 1/(4r₋), γᵢⱼ = ψ⁴δᵢⱼ and Kᵢⱼ = 0.
We follow the equal-mass geometry of [Dumbser et al., §IV.F](https://arxiv.org/pdf/1707.09910#page=21)
in total mass units and use the gauge of the
[Movies head-on reference](movie_review/mergers/README.md).
Set α = W = ψ⁻², shift and driver zero initially. Use advective 1+log,
Gamma driver f = 3/4, η = 1, κ₁ = 0.1, κ₂ = 0, κ₃ = 0.5, μ = 0.2
and e = 1. The coordinate trajectory integrates
[dX/dt = −βˣ(X)](https://arxiv.org/pdf/1209.4085#page=3)
with the same SSPRK3 stages as the fields. Exact reflection gives
the other position. The separation column is a gauge diagnostic.

## Discretization and scope

The two positive coordinates are x and ρ = √(y²+z²). Axisymmetry about x
and exact equal-mass reflection allow the [modified Cartoon
method](https://arxiv.org/abs/1603.00362). On z = 0, ρ ∂z acts by the
generator of rotations on every Cartesian index, including the derivative
indices of the auxiliary fields. Reflection supplies the inner ghost
points. Centers avoid the axis, with no inner boundary or lapse floor.

All 58 FO-CCZ4 components are advanced. In memory the two logarithms and
six log gradients are represented as α, W, αAᵢ and WPᵢ. The right-hand
side uses the chain rule in both directions and damps first-order
definition errors on the regular variables at rate 2/M. The four
gradient families evolve independently. Algebraic projection enforces
the conformal determinant and trace conditions at each stage.

The map x(q) = 3q + (L−3)q⁹, q = (i+½)/N applies on both axes.
Use fourth-order centered differences, [sixth-derivative Kreiss–Oliger
dissipation](https://arxiv.org/pdf/2112.10567#page=9) and equal steps
no larger than CFL × 3/N up to roundoff. Exterior ghosts retain the
initial solution. This is a short, fixed-grid axisymmetric test.
Boundary effects and limited puncture smoothness can affect accuracy.

The Hamiltonian and momentum columns are coordinate-volume RMS norms of
the ADM constraints computed from evolved data on 1.5 ≤ r ≤ 3.
The weight includes ρ and both map derivatives. Momentum sums the three
Cartesian components. Reduction sums squared errors in A, P, B and D
using numerical derivatives of the evolved primary fields. The checker
compares the final samples and the RMS over ten equally spaced noninitial
epochs. It reports the number of decreasing samples in each comparison.

Optional snapshots use [Movies' octant format](movie_review/mergers/README.md).
They interpolate physical fields in ρ, rotate Cartesian tensors and crop
the outer cube to retain full interpolation stencils. They are generated
row by row. The independent Movies solver checks enclosure of both
punctures, outgoing expansion on two angular grids and area consistency.
The first accepted sample does not determine the moment of formation.

## MrCharlie refinement check

The CPU-only reference run used GCC 13.3, C++23, `-O3 -march=native
-fno-fast-math -ffp-contract=off` and one worker. The focused CMake build
linked the repository's `src/fo_ccz4.cpp` to the binary driver. The separate
N = 48 pilot produced an identical CSV down to the last byte. The table
shows shell RMS values at t = 8.4 M.

| N | Steps | Hamiltonian | Momentum | Reduction | Separation / M |
|---:|---:|---:|---:|---:|---:|
| 32 | 280 | 1.26963e-3 | 2.02613e-3 | 2.46476e-5 | 0.043300 |
| 48 | 420 | 1.64340e-4 | 2.68487e-4 | 2.97847e-6 | 0.044428 |
| 72 | 630 | 1.06726e-5 | 1.09537e-5 | 4.43042e-7 | 0.042506 |

All three shell norms decreased on both refinements at all ten common
noninitial times. For N = 72 the RMS over these times was 4.70041e-6,
5.73283e-6 and 2.97701e-7, respectively. Three resolutions establish
a decreasing trend here. The steep pairwise slopes vary substantially,
so this check does not assign an asymptotic order. It excludes the strong
interior fields. For example, the global maximum of |Θ| at the last
sample was 0.26748, 0.07620 and 0.08370 respectively, and the coordinate
separation also varied nonmonotonically with resolution.

The independent surface finder on the N = 72 octant accepted a common
surface at each output from t = 2.52 to 8.4 M, spaced by 0.84 M.
It used degree 16, sixth-order interpolation and the reference acceptance
criteria. The area rose from 48.6965 to 50.2499 M² and the final maximum
scaled absolute expansion was 2.96e-5. At 0, 0.84 and 1.68 M the common
surface solve was unresolved.
