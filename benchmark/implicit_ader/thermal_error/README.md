# Estimating local predictor error in nonlinear ADER

The [thermal ADER benchmark](../thermal.hpp) now estimates how much
the first omitted Taylor term changes the radiation **time mean**.
A large source can be balanced by transport. The new controller can
accept such a predictor without subdividing the step. It still
reactivates when a new disturbance reaches the cell. Production
IMEX RK and the global time step are unchanged.

## Work on the two waves

The [original slab study](../thermal/README.md) defines the waves,
physical normalization and numerical methods. We used P1–P4 at
independent DG/time orders 1–4 and nine coarse-grid depths from
$z=0$ to 1000. The Courant number was $0.6/(2p-1)$. Refinement
doubled cells and steps at fixed opacity and the final time was 0.075
light crossings. Errors are reconstructed, angularly weighted joint
radiation and material L² errors relative to the initial perturbation,
against an independent Fourier/Radau IIA solution at the same angular
degree.

At **fourth order** the following totals cover all four degrees and
all nine depths, including rejected trial predictions. The split
counts in the last column exclude the first global step.

| Initial state | Grid | Prior extra solves | New extra solves | Change | Later cell splits, prior → new |
|---|---:|---:|---:|---:|---:|
| Equilibrium | 32 | 3,500 | 1,876 | −46.4% | 3,500 → 224 |
| Equilibrium | 64 | 25,188 | 8,224 | −67.3% | 25,188 → 1,700 |
| Imbalanced | 32 | 10,923 | 11,240 | +2.9% | 2,216 → 1,268 |
| Imbalanced | 64 | 43,419 | 48,419 | +11.5% | 9,798 → 6,330 |

The repeated splits on the equilibrium wave largely disappeared.
At fourth order, P4 and $z=1$, the old rule split 18 cells on the
last step. The new rule split none. The total extra solves fell from
471 to 130, while the final error fell from $1.47\times10^{-6}$ to
$1.32\times10^{-6}$. At $z=3$ the extra solves fell from 404 to 129.

The new test can also request work on a step that starts in local
equilibrium. A spatial gradient then drives a transient within the
step. At $z=10$ the P4 equilibrium case now uses 86 extra solves on
the first coarse step, then none thereafter. On 64 cells that case
uses 367 extra solves over the whole run, down from 1,649. On the
initially imbalanced wave the new controller uses more total solves
because it first computes the trial. At lower orders the old rule
often did no work on the equilibrium wave. For instance order three
now uses 552 extra solves on the 32-cell sweep, up from zero.

## Matched comparison with IMEX RK

At fourth order on 32 cells, the new ADER controller reduced the sum
of median runtimes over all degrees and depths on the equilibrium wave
from 502.61 to 481.53 ms (4.2%). On the initially imbalanced wave the
sum went from 460.35 to 458.85 ms (0.3%). These totals compare the two
ADER controllers over the same 36 cases for each start. They include
the points where IMEX RK rejected a step. IMEX speed ratios below use
only completed, stable pairs.

### Fourth order, initially imbalanced, $z=10$

| Degree | ADER error | IMEX error | ADER ms | Prior ADER ms | IMEX ms | IMEX / ADER time |
|---|---:|---:|---:|---:|---:|---:|
| P1 | 5.913e-7 | 3.336e-5 | 7.27 | 7.17 | 12.19 | 1.68 |
| P2 | 5.526e-7 | 3.341e-5 | 11.73 | 12.06 | 13.22 | 1.13 |
| P3 | 5.564e-7 | 3.334e-5 | 17.65 | 17.47 | 14.59 | 0.83 |
| P4 | 5.524e-7 | 3.321e-5 | 24.37 | 24.35 | 15.82 | 0.65 |

Here ADER had 56–60 times smaller error. It was faster for P1 and P2.
IMEX RK ran faster for P3 and P4. On the equilibrium wave at the same
$z$, the errors were much closer, within 5% for all four degrees.

### Fourth-order P4 stiffness sweep

Each row covers 28 global steps. Extra counts refer to the new and
prior ADER controllers, respectively. The prior controller used the
[instantaneous source magnitude](../thermal_adaptive/README.md).
Both ADER columns use measurements from this study.

**Initially in local equilibrium**

| z | ADER error | IMEX error | ADER ms | Prior ADER ms | IMEX ms | Extra solves, new / prior |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 4.095e-7 | 4.288e-7 | 2.59 | 3.01 | 2.17 | 0 / 0 |
| 0.01 | 4.028e-7 | 4.274e-7 | 15.56 | 16.43 | 13.91 | 0 / 0 |
| 0.1 | 5.178e-7 | 6.990e-7 | 18.92 | 19.78 | 14.53 | 0 / 0 |
| 1 | 1.322e-6 | 2.678e-6 | 25.44 | 29.53 | 14.85 | 130 / 471 |
| 3 | 2.990e-6 | 3.831e-6 | 26.99 | 30.91 | 17.24 | 129 / 404 |
| 10 | 4.420e-6 | 4.634e-6 | 26.13 | 25.85 | 18.41 | 86 / 0 |
| 30 | 4.900e-6 | 4.953e-6 | 25.42 | 25.47 | 19.53 | 64 / 0 |
| 100 | 5.075e-6 | 5.079e-6 | 25.15 | 25.28 | 19.79 | 60 / 0 |
| 1000 | 5.143e-6 | 5.129e-6 | 24.21 | 25.23 | 19.89 | 0 / 0 |

**Initially out of equilibrium**

| z | ADER error | IMEX error | ADER ms | Prior ADER ms | IMEX ms | Extra solves, new / prior |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 3.216e-7 | 3.294e-7 | 2.58 | 2.99 | 2.18 | 0 / 0 |
| 0.01 | 2.876e-7 | 2.915e-7 | 16.11 | 16.61 | 13.96 | 0 / 0 |
| 0.1 | 3.300e-7 | 3.084e-7 | 20.03 | 22.70 | 14.65 | 174 / 439 |
| 1 | 3.393e-7 | 1.657e-6 | 27.76 | 25.38 | 15.07 | 758 / 584 |
| 3 | 4.375e-7 | 1.342e-5 | 26.02 | 25.55 | 15.55 | 583 / 529 |
| 10 | 5.524e-7 | 3.321e-5 | 24.37 | 24.35 | 15.82 | 470 / 448 |
| 30 | 5.949e-7 | 4.065e-5 | 23.40 | 23.24 | 16.73 | 384 / 352 |
| 100 | 6.107e-7 | rejected | 22.17 | 22.07 | — | 288 / 256 |
| 1000 | 6.169e-7 | rejected | 20.56 | 20.52 | — | 160 / 128 |

The accuracy tradeoff depends on order and stiffness. Over the entire
base-grid study the largest increase in ADER error relative to the
source detector was 8.2% on the imbalanced P4 wave at order two and
$z=0.1$. On the equilibrium wave the largest increase was 2.2% for
P2 at order three and $z=1$. All completed IMEX final errors matched
the earlier study.

### How we measured runtime

We ran the two frozen executables in one exclusive MrCharlie window,
December 27, 2026, 13:29:56–13:30:30 CST, on an Intel Xeon Gold 5118.
CPU12 was pinned and sibling 36 reserved. The whole host was 99.87%
idle in the two-second preflight, CPU12 was 99% idle and CPU36 100%.
The sibling remained 99.88% idle during both runs.

Each executable ran six paired trials per case after warm-up, rotating
stiffness and alternating which integrator went first. The new executable
ran first and the prior one second with wave order reversed. Each timed
run covers setup and advancement, including discarded predictions.
Grid allocation, initialization and diagnostics are excluded. Times
are medians, and time ratios are medians of paired ratios. ADER has
compile-time angular degree and IMEX uses runtime degree. We measured
fixed-grid costs, without tuning either method to an accuracy target.

All 6,528 completed trajectories matched their respective untimed final
squared norms to relative tolerance 2e-11. Across stable pairs the
median ratio of IMEX times between the two executables was within
0.2% of one for both waves. Some individual timings vary even on
cases with no splits. Small differences between executables cannot
be attributed to substep counts alone. The measurements are in
[timings](equilibrium/timings.csv) and
[prior-controller timings](equilibrium/source_timings.csv) for the
equilibrium wave, with [new](relaxation/timings.csv) and
[prior](relaxation/source_timings.csv) for the imbalanced wave.

## Does the estimate recognize cancellation?

The [balance test](balance.csv) uses two cell profiles with the same
initial source magnitudes up to a reversal of node order. At fourth
order let $\xi$ denote the cell reference coordinate, and set

$$
E=0.01\pm a\xi,\qquad g=0.04(E/0.01)^{1/4},\qquad b=0,
\quad F=-\frac{G}{z(1+r)},\quad
G=\frac{2(c\Delta t/\Delta x)a}{3},\quad r=\frac{4(0.01)}{3}.
$$

Higher moments start at zero. For the positive slope, the linearized
flux loss $F-rb$ is constant. Radiation and gas undergo slow affine
acceleration while the fast imbalance cancels to first order.
Reversing the slope reinforces that imbalance. This is a local test
before face correction. It is not a globally steady periodic ramp.

For P1–P4, $z=1,3$ and $a=0.0004,0.0002$, all 16 balancing cases took
one interval. The 16 reversed profiles each used two to four intervals. Halving
the slope and flux reduced the estimated error by a factor of four
in the balancing cases and by two in the reversed cases. For example, at P1,
$z=1$, $a=0.0004$, the two estimates are $5.59\times10^{-9}$ and
$2.47\times10^{-5}$ against a target $9.54\times10^{-7}$. The solver
took one and three intervals, respectively.

An independent check takes just a uniform quadrupole perturbation
$U_2=A$ about rest, which obeys $dU_2/d\tau=-U_2$ in optical time.
For $P_p(z)=\sum_{j=0}^p z^j/j!$ the expected omitted mean term is
$A z^p/[(p+1)!\,P_p(z)]$ before normalization. The driver checks
this at four optical depths, all applicable angular degrees and
orders two through four.

## Stability, late disturbances and convergence

* Adaptive ADER completed 288/288 cases on both grids. IMEX RK
  completed 256/288 on 32 cells and 264/288 on 64 cells. All coarse
  IMEX rejections were invalid material stages on the initially
  imbalanced wave. They occurred at orders two and three for
  $z=30,100,1000$ and order four for $z=100,1000$, for every degree.
* The linearized equilibrium map and all [404 fixed split maps](layer.csv)
  had ADER spectral radius below $1+3\times10^{-11}$ in scans with
  two perturbation sizes and 129 Fourier angles. This is not a
  stability proof for arbitrary switched or nonlinear solutions.
  The [512-step slope replay](slopes.csv) reproduced the separate
  IMEX P4 order-two instability at $z=1000$. Its linear spectral
  radius was 1.01916 and the flux slope grew by a factor of 9,468.
  The ADER slope fell to $2.88\times10^{-5}$ of its initial value.
  The fixed-count scans and slope streams matched the previous
  implementation byte for byte.
* In completed wave histories, radiation energy and material heat
  stayed positive. The largest absolute drifts in integrated energy
  and momentum were below $1.1\times10^{-16}$ and $4.6\times10^{-18}$.
* In the [delayed pulse](pulse.csv) all 24 adaptive runs remained
  unsplit during 28 quiet steps, activated immediately after the
  energy transfer and stopped splitting by the final step. For
  P4 at $z=10$ final error was $2.16\times10^{-8}$ vs
  $1.49\times10^{-8}$ for the earlier detector, $7.60\times10^{-6}$
  with a single interval and $5.99\times10^{-5}$ for IMEX RK.
  A separate two-event test checks that the predictor settles and
  reactivates through successive energy and momentum disturbances.

The [four-grid study](refine.csv) uses P4, order four, initial
imbalance and fixed opacity. The first column is the optical depth
on 32 cells. The last column gives the corresponding
[previous detector](../thermal_adaptive/refine.csv) result.

| z | 32→64 | 64→128 | 128→256 | Prior 128→256 |
|---:|---:|---:|---:|---:|
| 1 | 3.84 | 3.87 | 3.94 | 3.94 |
| 3 | 3.80 | 3.67 | 3.84 | 3.93 |
| 10 | 3.65 | 3.56 | 3.93 | 3.88 |
| 30 | 3.56 | 3.46 | 3.84 | 3.84 |

The estimator retains the previous recovery of intermediate-stiffness
accuracy. The observed orders still depend on the grid and stiffness.

## Local estimate

Write the radiation polynomial in backward normalized time
$s=(t_{n+1}-t)/\Delta t$. For one angular moment at one DG node,

$$
U(s) = \sum_{j=0}^{p} c_j s^j,\qquad
U^n = \sum_{j=0}^{p} c_j.
$$

The implicit Cauchy–Kovalevskaya predictor solves the coupled
transport and nonlinear source equations. It stores the first $p$
coefficients and uses $\sum_{j=0}^{p-1} c_j/(j+1)$ as the time mean
in the flux. The difference between this mean and the mean through
degree $p$ is available from the initial-value constraint,

$$
\delta\bar U = \frac{c_p}{p+1}
= \frac{U^n - \sum_{j=0}^{p-1} c_j}{p+1}.
$$

This estimates the omitted contribution to the local mean. If the
source balances transport, their cancellation is already in the
Taylor coefficients. An affine trajectory has zero omitted term
for $p\ge2$ up to rounding. Using the mean also tests what the cell
sends to its neighbors. A stiff transient can affect that integral
even when the endpoint has already relaxed.

For a cell, take the maximum over nodes $q$ and angular moments $l$,

$$
\eta=\max_{q,l}\frac{\sqrt{2l+1}\ |\delta\bar U_{l,q}|}
                         {\max(0.01, |U^n_{0,q}|)},\qquad
\epsilon=(\Delta x)^p .
$$

The floor 0.01 is the reference equilibrium radiation energy. The unit
slab has length one. The target scales with the formal order of the
time mean under joint space and time refinement. The flux integral
has an additional factor of $\Delta t$.

If $\eta\le\epsilon$, reuse the trial predictor unchanged. Otherwise
retry from the unchanged starting state with
$K=\min(K_{\max},\lceil(\eta/\epsilon)^{1/p}\rceil)$ graded intervals.
The [prior work cap and grading](../thermal_adaptive/README.md) stay
fixed to isolate the controller change. With $z=\chi c\Delta t$ and
$\alpha=2/(p+1)$ the cap for $p>1,z>0$ is

$$
K_{\max}=\max\left(1,\left\lceil
\frac{1-\exp(-\alpha z)}
 {1.25\,\alpha\,\Delta x\,(z/\Delta x)^{1/p}}
\right\rceil\right).
$$

First-order time integration, free transport and a cap of one use the
ordinary predictor. The old source amplitude threshold is gone. The
controller makes a single estimate per eligible cell and step. It does
not iterate until a tolerance is guaranteed. In particular the cap can
limit resolution and the last Taylor term need not track the true
error closely in the very stiff limit.

Only local predictors retry. The existing ordered, duration-weighted
face sums and single face update per global step remain unchanged.
There is no additional communication or neighboring implicit solve.
We count **all** predictor solves beyond one per cell-step, including
a discarded trial for each split. A retry with $K$ intervals costs
$K+1$ solves in total. The earlier source controller spent $K$.

### Related methods

[Guglielmi and Hairer, RADAR5 §2.2, equations 12–13](https://www.unige.ch/~hairer/manrad5-v2.pdf#page=5)
estimate continuous error from the difference between two local
polynomials. [Ranocha and Giesselmann](https://arxiv.org/abs/2307.12677)
study adaptive control via residuals of reconstructed Runge–Kutta
solutions. We found no direct precedent for choosing graded local
intervals from the omitted time mean in this endpoint ADER method.

## Reproduction and data

The [initially imbalanced cases](relaxation/accuracy.csv) and
[initial equilibrium cases](equilibrium/accuracy.csv) include the
full histories' diagnostics. The `split_later` count sums all splits
after the first step and includes `split_last`. The `mixed_steps`
column counts steps with both split and unsplit cells. The fine-grid
columns use the same conventions. Extra work is measured across
the whole mesh.

All 22 test inputs match `f186a5333856f79fda1011f5057cce5f26bf714e`.
The source-threshold control uses `77b23502332d985f58451f873813b135e6599ec4`.
Both builds used GCC 13.3 and the reference used NumPy 2.2.6.
The respective SHA-256 hashes of the two executables are
`2c93cc8a36e8282682b908f79133a111d44b3620b2caca00aeb051b2feffd173`
and `2a5efc57a6569e460a141ce0162c470beec42759fb0d960336f624e2d6d1116c`.
The pulse and slope streams repeated byte for byte.

To regenerate the offline interactive report from the checked-in
data, use
`python3 -B benchmark/implicit_ader/thermal_report.py benchmark/implicit_ader/thermal_error thermal_error.html`.

To repeat the experiment, use Bash in the repository root with a
reserved CPU in `core` and a coordinated timing window for the timing
commands. On Sagan export `TMPDIR=/var/tmp` before compiling.

```bash
set -euo pipefail
b=benchmark/implicit_ader
out=$(mktemp -d)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for version in f186a5333856f79fda1011f5057cce5f26bf714e 77b23502332d985f58451f873813b135e6599ec4; do
  source_dir="$out/$version"
  mkdir "$source_dir"
  git archive "$version" -- "$b" include src/pn_slab.cpp src/pn_exchange.cpp \
    src/constants.cpp | tar -xC "$source_dir"
  g++ -std=c++23 -O3 -DNDEBUG -march=native -fno-fast-math -ffp-contract=off \
    -I"$source_dir/include" "$source_dir/$b/thermal.cpp" \
    "$source_dir"/src/{pn_slab,pn_exchange,constants}.cpp -o "$source_dir/thermal"
done
new="$out/f186a5333856f79fda1011f5057cce5f26bf714e"
old="$out/77b23502332d985f58451f873813b135e6599ec4"
"$new/thermal" balance > "$out/balance.csv"
"$new/thermal" slope > "$out/slopes.csv"
for mode in layer refine pulse; do
  "$new/thermal" "$mode" | python3 -B "$new/$b/thermal_layer.py" "$mode" > "$out/$mode.csv"
done
for state in relaxation equilibrium; do
  mkdir "$out/$state"
  args=()
  if [[ $state == equilibrium ]]; then args=(equilibrium); fi
  "$new/thermal" sample "${args[@]}" | python3 -B "$new/$b/thermal.py" "${args[@]}" > "$out/$state/accuracy.csv"
done
taskset -c "$core" "$new/thermal" time > "$out/relaxation/raw.csv"
taskset -c "$core" "$new/thermal" time equilibrium > "$out/equilibrium/raw.csv"
taskset -c "$core" "$old/thermal" time equilibrium > "$out/equilibrium/source_raw.csv"
taskset -c "$core" "$old/thermal" time > "$out/relaxation/source_raw.csv"
for state in relaxation equilibrium; do
  for prefix in '' source_; do
    python3 -B "$b/thermal_report.py" --pack "$out/$state/${prefix}raw.csv" "$out/$state/${prefix}timings.csv"
  done
done
python3 -B "$b/thermal_report.py" "$out" "$out/thermal_error.html"
```
