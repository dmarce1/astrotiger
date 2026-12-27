# Adaptive local predictors for nonlinear radiation exchange

Each ADER cell now chooses its own predictor intervals from the current
radiation and material state. It can take extra intervals at any point
in a run, then return to one interval as the source weakens. This study
changes the [experimental thermal predictor](../thermal.hpp) and its
driver. Production IMEX RK and the global timestep are unchanged.

The [local error study](../thermal_error/README.md) compares this source
threshold with an estimate that accounts for transport.

## Does it respond after startup?

We start at homogeneous equilibrium for 28 steps. We then transfer
$0.0024\cos(2\pi x)$ from radiation energy to gas energy at every DG
node, keeping pointwise total energy and momentum fixed. The same
stepper runs another 28 steps. The [delayed pulse](pulse.csv) uses
32 cells and fourth-order DG and time integration for P1 through P4.
At the tested depths the startup-only schedule would already be using
one interval when the pulse arrives. We use that single-interval
control through the whole run. The independent reference restarts
from the analytic post-pulse state.

All 24 adaptive runs used **zero** splits before the pulse, split all
32 cells when it arrived, and returned to zero splits by the final
step. Across P1–P4 the final error was 12–1,200 times smaller than
the control. IMEX RK rejected the first step **after** the pulse at
$z=100$ and 1000 for every degree. The pulse test is untimed.

| z | P4 single interval | P4 adaptive ADER | P4 IMEX RK | Control error / adaptive error, P1–P4 |
|---:|---:|---:|---:|---:|
| 1 | 2.314e-5 | 6.384e-8 | 2.908e-6 | 353–370 |
| 3 | 2.298e-5 | 1.940e-8 | 2.435e-5 | 1,099–1,200 |
| 10 | 7.600e-6 | 1.490e-8 | 5.992e-5 | 502–511 |
| 30 | 2.539e-6 | 1.147e-8 | 7.302e-5 | 221 |
| 100 | 7.617e-7 | 9.401e-9 | rejected | 81 |
| 1000 | 7.618e-8 | 6.296e-9 | rejected | 12.1 |

The driver also perturbs a single node, one moment at a time, including
the periodic seam. Exactly one cell must split. A second check leaves
one cell evolving, disturbs temperature, waits for relaxation, then
perturbs momentum. Both kicks must trigger and settle while conserving
total energy and momentum. A nonfinite moment at a later node is
rejected even if a previous node requested the maximum number of
intervals.

## Repeating the stiffness sweep

We repeated the [original setup](../thermal/README.md) for angular
degrees P1–P4 and independent DG/time orders 1–4 on two initial states.
For each of nine coarse optical depths $z=\chi c\Delta t$, the two
integrators use the same 32 cells, $c\Delta t/\Delta x=0.6/(2p-1)$
and final time 0.075 in light crossings. The 64-cell run halves the
step at fixed opacity. Equal $z$ at different orders correspond to
different opacities.

Errors are joint radiation and gas L² errors normalized by the initial
perturbation. The independent reference uses Fourier collocation,
direct angular quadrature and Radau IIA at the same angular truncation.
We evaluate the reconstructed polynomials at eight Gauss points per
cell. Angular truncation error is outside this comparison.

### Fourth order at $z=10$, initially out of equilibrium

| Degree | Adaptive ADER error | IMEX RK error | Error ratio RK / ADER | ADER ms | IMEX ms | Time ratio RK / ADER |
|---|---:|---:|---:|---:|---:|---:|
| P1 | 5.912e-7 | 3.336e-5 | 56.4 | 7.19 | 12.20 | 1.70 |
| P2 | 5.525e-7 | 3.341e-5 | 60.5 | 12.12 | 13.23 | 1.09 |
| P3 | 5.563e-7 | 3.334e-5 | 59.9 | 17.45 | 14.58 | 0.84 |
| P4 | 5.523e-7 | 3.321e-5 | 60.1 | 24.40 | 15.90 | 0.65 |

ADER was more accurate across all four degrees here. It ran faster
for P1 and P2. For P4 the factor of 60 in accuracy cost about 1.53
times the IMEX wall time. All four degrees took 15 local intervals
in every cell on the first step and one on each remaining step.

### Fourth-order P4 by stiffness

The times cover all 28 steps. The order columns use 32 and 64 cells
at fixed opacity. The extra work column counts additional predictors
over the 896 cell updates on the base grid.

**Initially out of equilibrium**

| z | Adaptive ADER error | IMEX RK error | ADER order | Extra predictors | ADER ms | IMEX ms |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 3.216e-7 | 3.294e-7 | 4.03 | 0 | 3.06 | 2.17 |
| 0.01 | 2.876e-7 | 2.915e-7 | 4.02 | 0 | 16.67 | 14.05 |
| 0.1 | 3.140e-7 | 3.084e-7 | 3.99 | 439 | 22.75 | 14.72 |
| 1 | 3.413e-7 | 1.657e-6 | 3.82 | 584 | 25.43 | 15.14 |
| 3 | 4.368e-7 | 1.342e-5 | 3.74 | 529 | 25.54 | 15.64 |
| 10 | 5.523e-7 | 3.321e-5 | 3.65 | 448 | 24.40 | 15.90 |
| 30 | 5.949e-7 | 4.065e-5 | 3.56 | 352 | 23.36 | 16.80 |
| 100 | 6.107e-7 | rejected | 3.52 | 256 | 22.15 | — |
| 1000 | 6.169e-7 | rejected | 3.51 | 128 | 20.67 | — |

**Initially in local thermal equilibrium**

| z | Adaptive ADER error | IMEX RK error | ADER order | Extra predictors | ADER ms | IMEX ms |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 4.095e-7 | 4.288e-7 | 4.06 | 0 | 2.99 | 2.16 |
| 0.01 | 4.028e-7 | 4.274e-7 | 4.04 | 0 | 16.25 | 13.93 |
| 0.1 | 5.178e-7 | 6.990e-7 | 3.92 | 0 | 19.55 | 14.50 |
| 1 | 1.470e-6 | 2.678e-6 | 3.36 | 471 | 29.48 | 14.80 |
| 3 | 3.015e-6 | 3.831e-6 | 3.58 | 404 | 30.82 | 17.24 |
| 10 | 4.420e-6 | 4.634e-6 | 3.55 | 0 | 25.58 | 18.39 |
| 30 | 4.900e-6 | 4.953e-6 | 3.47 | 0 | 25.17 | 19.50 |
| 100 | 5.075e-6 | 5.079e-6 | 3.44 | 0 | 25.06 | 19.79 |
| 1000 | 5.143e-6 | 5.129e-6 | 3.43 | 0 | 24.94 | 19.89 |

At large $z$ on this second wave the errors are close and IMEX is
faster at P4. Relative to [startup-only ADER](../thermal_layer/README.md)
the largest fourth-order increase in final error on the base grid is
6.6% for P2 at $z=1$ on the equilibrium wave. It is 0.95% for P4 at
$z=1$ on the imbalanced wave. Every completed IMEX final error on the
base grid matched the previous result.

### Median paired IMEX / ADER time ratios over nonzero depths

| Degree | Imbalance p1 | p2 | p3 | p4 | Equilibrium p1 | p2 | p3 | p4 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| P1 | 1.36 | 0.95 | 1.26 | 1.69 | 1.21 | 1.06 | 1.52 | 1.96 |
| P2 | 0.90 | 0.55 | 0.73 | 1.08 | 0.82 | 0.61 | 0.87 | 1.27 |
| P3 | 0.67 | 0.41 | 0.54 | 0.83 | 0.60 | 0.44 | 0.62 | 0.97 |
| P4 | 0.59 | 0.33 | 0.45 | 0.65 | 0.53 | 0.35 | 0.52 | 0.76 |

## Stability and conservation

* Adaptive ADER completed all 288 cases on both grids. IMEX RK
  completed 256 coarse and 264 fine cases. All initial step rejections
  occurred on the initially imbalanced wave. On the coarse grid these
  were orders 2 and 3 at $z=30,100,1000$ and order 4 at $z=100,1000$,
  for every angular degree. The stage reported invalid input material.
* The equilibrium Jacobian uses the single-interval branch that applies
  for sufficiently small disturbances. We separately [froze every
  possible split count](layer.csv) at each tested coarse-grid depth
  and order. Scanning 129 Fourier angles at two finite-difference
  amplitudes gave maximum ADER spectral radius below $1+3\times10^{-11}$
  including all 404 subdivided maps. Neutral modes conserve totals.
  The scans do not prove stability of arbitrary sequences or spatial
  mixtures of these maps.
* IMEX RK has a separate growing mode for **P4, DG/time order two,
  $z=1000$**. Its spectral radius was 1.0191599. In the [512-step
  replay](slopes.csv), a cell-periodic flux slope grew by a factor of
  9,468. The corresponding ADER factor was $2.88\times10^{-5}$.
  The slope replay uses the single-interval ADER control.
* In completed wave runs the integrated energy and momentum drifts
  were below $1.1\times10^{-16}$ and $4.6\times10^{-18}$. Radiation
  energy and material heat remained positive and speeds below $0.0042c$.
  The maximum difference between the two temporal resolutions of the
  independent reference at the final time was below $10^{-13}$ in
  normalized joint error.

## Local work and convergence

With initial imbalance, 76 of the 144 coarse runs used extra intervals.
Of these, 32 still used them after the first step and **none** on the
last step. Starting from equilibrium, 136 of 144 coarse runs never
split. In the other eight runs, radiation transport itself triggered
the detector at order four, all four angular degrees and $z=1,3$.
For P4 the first step used no splits. Each of the next 27 steps used
a mixture of split and unsplit cells. The final step still split 18
cells at $z=1$ and 15 at $z=3$. Persistent transport can maintain a
source imbalance.

Resolution matters. At $z=10$ the equilibrium wave used no extra work
on the 32-cell grid but 1,649 extra predictors on the 64-cell grid
at fixed opacity for P4 and order four. The sensor detects the full
source, including a source that nearly balances transport. This can
increase work even when the solution varies slowly.

[Four-grid results](refine.csv) for P4 at fourth order starting out
of equilibrium give the following observed orders at fixed opacity.
The last column uses the [startup-only results](../thermal_layer/refine.csv).

| Initial z | 32→64 | 64→128 | 128→256 | Startup only, 128→256 |
|---:|---:|---:|---:|---:|
| 1 | 3.82 | 3.88 | 3.94 | 3.94 |
| 3 | 3.74 | 3.48 | 3.93 | 3.84 |
| 10 | 3.65 | 3.55 | 3.88 | 3.93 |
| 30 | 3.56 | 3.46 | 3.84 | 3.84 |

The adaptive method preserves most of the recovery at intermediate
stiffness. It does not reach formal order in every regime. For example,
at $z=10$ the first refinement gives 3.65 for ADER and 1.54 for IMEX RK.
Choosing 0.125 for the saturation scale instead of 0.25 raised the
finest-pair rate there from 3.51 to 3.88 at a cost of 34,353 versus
19,854 extra local predictors across 256 cells and 224 global steps.
These are calibration results on this problem.

## How the predictor chooses its intervals

The [nonlinear slab model](../thermal/README.md) and the production
IMEX RK solver are unchanged. The experimental ADER predictor uses
the same moving gas absorption and emission source as its backward
Cauchy–Kovalevskaya expansion. Each cell checks **all its DG nodes**
at the beginning of each global step. For radiation moments $U_l$,
let $R_l$ be minus the radiation source per unit optical depth. At
rest $R_0=E-B$ and $R_l=U_l$ for $l>0$. With moving matter, using the
full source accounts for the equilibrium flux and higher moments.

For this nondimensional problem, define

$$
A = \min\left(1,\max_{q,l}
\frac{\sqrt{2l+1}\,|R_{l,q}|}{0.125\,\max(0.01,|E_q|)}\right).
$$

For DG/time order $p>1$ and $z=\chi c\Delta t>0$, the cell takes

$$
K=\max\left(1,\left\lceil
\frac{1-e^{-\alpha z}}{1.25\,\alpha\,\Delta x\,(z/\Delta x)^{1/p}}
A^{2/p}\right\rceil\right),\qquad \alpha=2/(p+1).
$$

The [startup analysis](../thermal_layer/README.md) gives a leading
nonlinear impulse defect quadratic in the disturbance. Balancing an
estimated defect proportional to $A^2/K^p$ motivates the exponent.
The saturation scale is empirical. The reference energy 0.01 is the
equilibrium radiation energy in this experiment. This indicator is a
heuristic, with no prescribed local error guarantee. DG/time order one, free
transport and a work budget at most one bypass the sensor. A small
nonzero source can stay below the first split threshold.

Within the step the optical nodes are uniform in $e^{-\alpha\tau}$,
with $\tau$ measured from the start of **this step**. The solver
streams the intervals and accumulates their duration-weighted traces
in order using fused multiply-add. Each shared face sees one flux over
the entire step. Each cell uses its own last interval for the endpoint
correction with the full-step face lifts. No neighbor participates in
the implicit solve. There is no stored age, per-cell history, new halo
exchange or additional global step. A disturbance introduced by a face
update is detected on the next predictor call.

[Savcenco, Hundsdorfer and Verwer](https://ir.cwi.nl/pub/11555/11555D.pdf)
use local error estimates to subdivide steps for selected components
of stiff ODE systems. [Zhang et al.](https://iopscience.iop.org/article/10.1088/0067-0049/204/1/7)
limit the CASTRO step using estimated temperature and electron fraction
changes in core collapse. We found no direct precedent for this particular
combination of a moment-source indicator and graded local endpoint CK
predictors.

## Measurement details

We warmed up each method, then ran six paired trials per case. We alternated the
first method and rotated the depth order. Each time includes stepper
setup and advancement, including adaptive interval selection. It
excludes initialization, grid allocation and diagnostics. ADER
specializes the angular degree at compile time and the production
IMEX RK accepts it at runtime. These are fixed-grid costs. They do
not measure time to a target accuracy.

Individual times are medians. The time ratio uses the median of six
paired IMEX / ADER time ratios, so values above one favor ADER.
Rejected and growing pairs are excluded from speed comparisons. All
3,264 completed timed trajectories reproduced the untimed squared
norms within relative tolerance $2\times10^{-11}$.

We reserved one physical core on MrCharlie (Intel Xeon Gold 5118)
in a coordinated quiet window, December 27, 2026, 11:14:52–11:15:09 CST.
CPU12 ran the benchmark with sibling 36 reserved. Over the two-second
preflight the host was 99.87% idle and both logical CPUs were 100%
idle. The sibling stayed 99.94% idle during measurement. The previous
startup-only benchmark ran on a shared host, so we compare its errors
and work counts here without attributing cross-run time differences
to the detector.

The 22 hashed source inputs correspond to
`77b23502332d985f58451f873813b135e6599ec4`. The MrCharlie executable
was built with GCC 13.3 and used NumPy 2.2.6 for the independent
analysis. Its SHA-256 is
`2a5efc57a6569e460a141ce0162c470beec42759fb0d960336f624e2d6d1116c`.
Pulse and slope streams repeated byte for byte. The separate refinement
control ran on Sagan with GCC 15.2, -O2 and the same strict floating
point settings, on the same guarded solver. The four-grid results repeated byte for
byte after adding the nonfinite-rate guard and two-event regression. The matching
32- and 64-cell adaptive errors agree within 4e-17 absolute.

Raw accuracy and timing records are available for
[initial imbalance](relaxation/accuracy.csv) with [timings](relaxation/timings.csv)
and [initial equilibrium](equilibrium/accuracy.csv) with [timings](equilibrium/timings.csv).
The `split_later` count includes the last step, while `split_last`
reports it separately. The `extra_predictors` column totals local
predictors beyond one per cell per global step. It counts **the entire
mesh** in the sweep, pulse and four-grid files. The previous four-grid
study stored that quantity per cell.

### Reproduce the checks

Use a reserved CPU and an approved timing window for the timed commands.
On Sagan export `TMPDIR=/var/tmp` before compiling. From the repository
root in Bash, with NumPy and a C++23 compiler, run the following.

```bash
set -euo pipefail
b=benchmark/implicit_ader
out=$(mktemp -d)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
git archive 77b23502332d985f58451f873813b135e6599ec4 -- "$b" include \
  src/pn_slab.cpp src/pn_exchange.cpp src/constants.cpp | tar -xC "$out"
g++ -std=c++23 -O3 -DNDEBUG -march=native -fno-fast-math -ffp-contract=off \
  -I"$out/include" "$out/$b/thermal.cpp" "$out"/src/{pn_slab,pn_exchange,constants}.cpp \
  -o "$out/thermal"
"$out/thermal" slope > "$out/slopes.csv"
for mode in layer refine pulse; do
  "$out/thermal" "$mode" | python3 -B "$out/$b/thermal_layer.py" "$mode" > "$out/$mode.csv"
done
for state in relaxation equilibrium; do
  mkdir "$out/$state"
  args=()
  if [[ $state == equilibrium ]]; then args=(equilibrium); fi
  "$out/thermal" sample "${args[@]}" | python3 -B "$out/$b/thermal.py" "${args[@]}" > "$out/$state/accuracy.csv"
  taskset -c "$core" "$out/thermal" time "${args[@]}" > "$out/$state/raw.csv"
  python3 -B "$b/thermal_report.py" --pack "$out/$state/raw.csv" "$out/$state/timings.csv"
done
python3 -B "$b/thermal_report.py" "$out" "$out/thermal_adaptive.html"
```

To regenerate the report directly from the checked-in data, run
`python3 -B benchmark/implicit_ader/thermal_report.py benchmark/implicit_ader/thermal_adaptive thermal_adaptive.html`.
