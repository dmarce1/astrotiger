# Recovering intermediate-stiffness accuracy in nonlinear ADER

The original endpoint series damps the stiff transient but misses much
of its integrated **nonlinear** pressure. Short, cell-local predictors
near the initial time recover that impulse. The fourth-order P4 error
at optical depth per step $z=10$ now falls by a factor of 12.6 between
32 and 64 cells, compared with 1.03 before. On 128 and 256 cells that
factor is 15.2. The first-order solver, production IMEX RK, global step,
numerical flux and communication pattern are unchanged.

The [adaptive follow-up](../thermal_adaptive/README.md) replaces this
startup schedule with a per-cell source check and tests delayed heating.

## Cause

The [original benchmark](../thermal/README.md) describes both smooth
waves, the material model, the error norm and the two-endpoint CK scheme.
The sensitive case starts with a temperature and velocity imbalance.
For a local estimate, suppress transport for the duration of the fast
transient and set the velocity and flux to zero. At fixed combined energy
$H=g+E=.05$, set $x=E-.01$ and use optical time $\tau=\chi c t$.
The leading nonlinear term is large in the benchmark's units.

$$
\frac{dx}{d\tau} = .01(1-x/.04)^4-.01-x
 =-\lambda x+\kappa x^2+O(x^3),\qquad \lambda=2,\quad \kappa=37.5.
$$

Integrating through relaxation gives
$\lambda\int x\,d\tau=x_0+\kappa\int x^2\,d\tau+O(x_0^3)$.
The linear term telescopes when numerical steps are added. Its net
impulse is independent of how accurately a single endpoint damps.
The quadratic impulse depends on the **time history**.

Write $P_p(q)=\sum_{j=0}^p q^j/j!$ and $L=\lambda z$.
To first order in amplitude, the backward CK recurrence gives
$x_{k+1}=x_k/P_p(L)$ and coefficient $x_{k+1}L^j/j!$ in reverse time.
Convolving the series gives coefficient $x_{k+1}^2(2L)^j/j!$ for
$x^2$. The source integral keeps terms through $j=p-1$.
Thus one step contributes $x_{k+1}^2[P_p(2L)-1]/(2\lambda)$ to the
integral in optical time. Summing this geometric sequence over the
layer and dividing by the exact leading $x_0^2/(2\lambda)$ gives

$$
 R_p(L)=\frac{P_p(2L)-1}{P_p(L)^2-1}.
$$

At $p=4,z=10$ only 0.175% of this quadratic term is retained. At the
same opacity on twice the grid it is still only 1.98%. Since the leading
radiation pressure is $E/3$, its missing time integral enters the total
momentum through the spatial derivative of pressure. The resulting error
outlives the initial heat imbalance even though the domain-integrated
energy and momentum are conserved.

With fixed opacity the simple model predicts a fine/coarse defect ratio
$[1-R_4(L/2)]/[1-R_4(L)]$. It has no fitted parameters. The numerical
column uses the original P4 solver's full gas and radiation error.

| z | Predicted ratio | Measured ratio |
|---:|---:|---:|
| 1 | 0.173 | 0.175 |
| 3 | 0.632 | 0.624 |
| 10 | 0.982 | 0.970 |

There is also an amplitude check. To first order on the imbalanced wave
the deviation from *local* equilibrium is
$x_0=(\delta E-\delta g)/2=-.0024\cos(2\pi X)-.0006\sin(2\pi X)$,
where $X$ is position. The second harmonic of $\partial_X x_0^2$
has amplitude $2\pi(.0024^2+.0006^2)$. Assigning the missing momentum
impulse to the gas, neglecting subsequent transport and normalizing by
the initial velocity amplitude .003 gives the estimate

$
 e_b \simeq
 \frac{\kappa\,2\pi(.0024^2+.0006^2)}{6\lambda^2\,\chi\,(.003)}
 [1-R_4(2z)].
$

| z | Predicted velocity error | Measured original P4 error |
|---:|---:|---:|
| 1 | 1.639e-5 | 1.622e-5 |
| 3 | 1.621e-5 | 1.637e-5 |
| 10 | 5.355e-6 | 5.502e-6 |

This is an initial-layer approximation. It omits velocity, higher powers,
transport during relaxation and spatial truncation. At very large z,
the physical duration of the transient itself becomes small and spatial
error matters more.

## Correction

[Hu and Shu, Theorem 4.3 and numerical tests](https://arxiv.org/pdf/2306.08742)
separate the initial layer when studying uniform accuracy for linear
relaxation. [Dimarco and Pareschi, Remark 2](https://arxiv.org/pdf/1603.00102)
discuss shorter startup steps for stiff kinetic multistep methods.
[Layer-adapted meshes](https://link.springer.com/article/10.1155/2010/325654)
concentrate resolution where the fast solution varies most.
[ADER element-local predictors](https://www.frontiersin.org/journals/physics/articles/10.3389/fphy.2020.00032/full)
allow temporal work to stay inside each cell before computing interface
fluxes. I found no direct precedent for this specific endpoint CK
correction applied to moving-material P_N exchange.

For order $p>1$ and $z>0$ the [local solver](../thermal.hpp) uses the
following schedule in a box of unit length. Set $a=2/(p+1)$ and
$h_0=1.25\,\Delta x\,(z/\Delta x)^{1/p}$. On global step $k$ choose

$$
 K_k=\max\left(1,
 \left\lceil \frac{e^{-akz}(1-e^{-az})}{a h_0}\right\rceil\right).
$$

Place the $K_k$ intervals uniformly in $e^{-a\tau}$ with the two
global endpoints fixed. The exponent distributes samples according to
a decaying quadratic transient, using unit decay as the slower reference
rate. At small optical widths the missing integrated quadratic term
scales as $h_0^p/\chi$ in box time. At fixed CFL and fixed opacity the
chosen $h_0$ halves under refinement. A fixed optical cap would leave
a resolution-independent residual. The factor 1.25 sets the experimental
cost and accuracy tradeoff. It gives no error guarantee.

Each interval solves the original local equations, including all mixed
CK terms. The predictor carries gas and radiation forward using the
integrals for total energy and total momentum. Both face traces
accumulate the duration-weighted averages. The linear P_N flux permits
one Riemann solve on those averages. Both lifts enter the last local
correction with their full global-step weights. This preserves one
neighbor exchange per step and keeps all implicit solves in one cell.
The schedule depends only on time, grid and opacity. Both initial
conditions use it, so even a prepared wave incurs the extra work.

Only the solver coefficients for this step's intervals are shared across
the grid. The rolling three-cell sweep stores no substep history. For
P4 at fourth order and $z=10$ the 28 global steps require 14 additional
local predictions per cell. Later steps return to the original update
when the interval count reaches one. First order and zero opacity always
use one interval. This correction targets a transient at startup with
constant opacity. A new transient forced at a later time would require
a fresh trigger.

## Convergence

All errors below use the reconstructed gas and radiation fields against
the independent Fourier and five-stage Radau IIA reference. Rates are
log base two of coarse error divided by fine error. Opacity stays fixed
along each refinement path. The z labels refer to the 32-cell mesh.

**Fourth-order P4 with initial imbalance**

| z | Original ADER | Graded ADER | IMEX RK | Original order | Graded order | IMEX order |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 3.216e-7 | 3.216e-7 | 3.294e-7 | 4.03 | 4.03 | 3.98 |
| 0.01 | 2.876e-7 | 2.876e-7 | 2.915e-7 | 4.02 | 4.02 | 3.99 |
| 0.1 | 3.446e-7 | 3.116e-7 | 3.084e-7 | 3.97 | 3.99 | 3.99 |
| 1 | 1.274e-5 | 3.381e-7 | 1.657e-6 | 2.51 | 3.84 | 3.71 |
| 3 | 1.285e-5 | 4.367e-7 | 1.342e-5 | 0.68 | 3.80 | 2.71 |
| 10 | 4.321e-6 | 5.523e-7 | 3.321e-5 | 0.04 | 3.65 | 1.54 |
| 30 | 1.550e-6 | 5.949e-7 | 4.065e-5 | 0.12 | 3.56 | 1.14 |
| 100 | 7.465e-7 | 6.107e-7 | rejected | 0.79 | 3.52 | — |
| 1000 | 6.184e-7 | 6.169e-7 | rejected | 3.16 | 3.51 | — |

**Fourth-order convergence by angular degree, original → graded, 32 to 64 cells**

| Degree | z = 1 | z = 3 | z = 10 | z = 30 |
|---|---:|---:|---:|---:|
| P1 | 2.51 → 3.81 | 0.67 → 3.70 | 0.04 → 3.56 | 0.13 → 3.49 |
| P2 | 2.51 → 3.85 | 0.68 → 3.81 | 0.04 → 3.66 | 0.11 → 3.56 |
| P3 | 2.51 → 3.83 | 0.68 → 3.79 | 0.04 → 3.65 | 0.12 → 3.55 |
| P4 | 2.51 → 3.84 | 0.68 → 3.80 | 0.04 → 3.65 | 0.12 → 3.56 |

**P4, fourth order, startup enabled and disabled in the same executable**

| z | Graded 32 | Graded 64 | Graded 128 | Graded 256 | Graded orders | Original orders |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 3.38e-7 | 2.36e-8 | 1.61e-9 | 1.05e-10 | 3.84 / 3.87 / 3.94 | 2.51 / 3.28 / 3.66 |
| 3 | 4.37e-7 | 3.14e-8 | 2.46e-9 | 1.72e-10 | 3.80 / 3.67 / 3.84 | 0.68 / 1.83 / 2.89 |
| 10 | 5.52e-7 | 4.39e-8 | 3.74e-9 | 2.45e-10 | 3.65 / 3.56 / 3.93 | 0.04 / 0.22 / 0.94 |
| 30 | 5.95e-7 | 5.06e-8 | 4.60e-9 | 3.22e-10 | 3.56 / 3.46 / 3.84 | 0.12 / 0.01 / 0.07 |

The [four-grid test](refine.csv) also repeats the graded runs on 32
and 64 cells with half the time step and unchanged opacity. At z=10 the
32-cell final error changes from 5.523e-7 to 5.521e-7. On 64 cells
it changes from 4.393e-8 to 4.449e-8. Spatial resolution appears to
limit the remaining error here. This comparison includes truncation
in space and time, so it does not establish uniform fourth order in
time. The refined reference differs from the coarser reference by less
than 1.0e-13 at the final time across both sweeps.

## Comparison across orders

The tables give the median of IMEX final error divided by graded ADER
final error over angular degrees. Above one favors ADER. Exclude
rejected steps and the growing P4 pair even when the smooth wave
completes. Full per-field data are available for
[relaxation](relaxation/accuracy.csv) and [equilibrium](equilibrium/accuracy.csv).

**Initial imbalance**

| Order | 0 | 0.01 | 0.1 | 1 | 3 | 10 | 30 | 100 | 1000 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1.000 | 1.001 | 1.000 | 1.118 | 1.097 | 1.091 | 1.091 | 1.091 | 1.091 |
| 2 | 1.080 | 1.065 | 0.968 | 1.052 | 1.031 | 1.012 | — | — | — |
| 3 | 1.064 | 1.044 | 1.031 | 1.095 | 1.101 | 1.311 | — | — | — |
| 4 | 1.037 | 1.021 | 0.990 | 4.889 | 30.644 | 60.032 | 68.250 | — | — |

**Initially in equilibrium**

| Order | 0 | 0.01 | 0.1 | 1 | 3 | 10 | 30 | 100 | 1000 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1.000 | 1.001 | 1.004 | 1.005 | 1.004 | 1.002 | 1.001 | 1.000 | 1.000 |
| 2 | 1.139 | 1.136 | 1.236 | 1.443 | 1.101 | 1.016 | 1.004 | 1.001 | 1.000 |
| 3 | 1.117 | 1.116 | 1.340 | 1.611 | 1.174 | 1.044 | 1.016 | 1.008 | 1.005 |
| 4 | 1.083 | 1.090 | 1.382 | 1.910 | 1.272 | 1.048 | 1.011 | 1.001 | 0.997 |

The largest benefit is at fourth order with an initial imbalance.
At P4 with z=10 the first-step ADER error drops from 5.50e-4 to
8.38e-6, and the final error is about 60 times smaller than IMEX.
The other initial condition has little fast thermal imbalance to
correct. Its fourth-order P4 error at z=1 rises by 6.4% relative to
original ADER, and its final errors at z=1000 are 5.143e-6 for graded
ADER and 5.129e-6 for IMEX. Neither solver reaches nominal order in
every regime. For instance at P4, order two and z=1000 the graded
method still measures about 1.12 on the equilibrium wave.

## Stability and conservation

* Graded ADER completed all 288 coarse cases. IMEX completed 256.
  Initial imbalance triggered the same 32 IMEX first-step rejections
  as before, across every angular degree at orders two and three
  for z=30, 100 and 1000, and order four for z=100 and 1000.
  These are inadmissible stage inputs. Both methods finished all
  144 runs initialized in local equilibrium.
* The [startup scan](layer.csv) tests all 120 distinct subdivided
  one-step maps used on the 32-cell grid. Two perturbation sizes and
  129 Fourier phases give maximum spectral radius below 1+3e-11.
  Conservation permits neutral modes. The [stationary scan](equilibrium/accuracy.csv)
  uses the original update after startup. Neither scan detects growing
  ADER modes. Testing individual maps does not prove stability of
  arbitrary products or unconditional nonlinear stability.
* IMEX P4 at **DG/time order two**, z=1000, still has spectral radius
  1.0191599. In the [512-step replay](slopes.csv), a repeating flux
  slope grows by a factor of 9467.63. The corresponding ADER factor is
  2.88e-5. This is separate from the input rejections.
* In completed histories on both grids the radiation energy and gas
  heat stayed positive, peak speed was below 0.0042c and peak absolute
  drift in integrated energy and momentum was below 1.1e-16 and
  4.6e-18 respectively.

## MrCharlie runtime

At fourth order and z=10, ADER took less time than IMEX for P1 and
P2, while IMEX was faster for P3 and P4. The P4 ADER error was 60
times smaller for 1.41 times the wall time on the imbalanced wave.
On the initially equilibrated wave at z=1000 the two errors were
within 0.3% and IMEX took less time.

**Fourth order, initial imbalance, z=10**

| Degree | ADER final error | IMEX final error | ADER ms | IMEX ms | IMEX / ADER |
|---|---:|---:|---:|---:|---:|
| P1 | 5.912e-7 | 3.336e-5 | 7.47 | 14.81 | 2.00 |
| P2 | 5.525e-7 | 3.341e-5 | 12.99 | 16.03 | 1.23 |
| P3 | 5.563e-7 | 3.334e-5 | 18.93 | 17.15 | 0.90 |
| P4 | 5.523e-7 | 3.321e-5 | 26.12 | 18.53 | 0.71 |

**Fourth-order P4, median milliseconds per run of 28 steps**

| z | ADER relaxation | IMEX relaxation | ADER equilibrium | IMEX equilibrium |
|---:|---:|---:|---:|---:|
| 0 | 2.88 | 2.23 | 2.85 | 2.19 |
| 0.01 | 18.14 | 16.64 | 17.67 | 16.24 |
| 0.1 | 24.99 | 17.17 | 25.95 | 16.97 |
| 1 | 27.73 | 17.91 | 33.26 | 17.31 |
| 3 | 28.17 | 18.26 | 34.59 | 21.01 |
| 10 | 26.12 | 18.53 | 32.52 | 21.99 |
| 30 | 24.67 | 19.63 | 31.16 | 22.51 |
| 100 | 23.76 | — | 30.59 | 24.18 |
| 1000 | 22.33 | — | 28.01 | 22.95 |

**Paired IMEX / ADER time ratio, median over nonzero depths**

| Degree | Relaxation p1 | p2 | p3 | p4 | Equilibrium p1 | p2 | p3 | p4 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| P1 | 1.39 | 1.15 | 1.70 | 1.93 | 1.25 | 1.21 | 1.75 | 1.97 |
| P2 | 1.02 | 0.93 | 1.22 | 1.21 | 0.92 | 0.99 | 1.32 | 1.20 |
| P3 | 0.83 | 0.80 | 0.95 | 0.89 | 0.75 | 0.84 | 0.98 | 0.90 |
| P4 | 0.64 | 0.54 | 0.80 | 0.70 | 0.57 | 0.54 | 0.83 | 0.70 |

Ratios above one favor ADER. Each case uses the median of six paired
ratios before aggregating by degree. Individual times are separate
medians. We excluded failed or growing pairs from speed comparisons.
These are fixed global time steps and a fixed mesh. They do not
measure cost to achieve a specified accuracy.

One pinned hardware thread on MrCharlie, Intel Xeon Gold 5118,
CPU 17 with sibling 41 reserved, December 27, 2026,
08:48:21–08:48:41 CST. **Shared-host measurements.** During the two-second preflight
the two logical CPUs were 100% and 99% idle and the whole host
was 38.0% idle. Across preflight and measurements the host was
35.9% idle and the reserved sibling was 96.7% idle. Other groups
were active on other cores. Small speed differences require caution.
The [earlier exclusive benchmark](../thermal/README.md) also used
different arithmetic. Use the paired runs here for the comparison.

Warm-ups preceded the six paired trials.
The first method alternated and the depth ordering rotated.
Timings include advancement, setup and the additional startup
predictors. They exclude grid initialization and diagnostics.
ADER specializes angular degree at compile time and IMEX takes it
at runtime. All 3,264 completed timed trajectories agreed with
untimed final squared norms within relative tolerance 2e-11.
The six raw measurements for each method are stored for both
[initial imbalance](relaxation/timings.csv) and
[initial equilibrium](equilibrium/timings.csv).

## Reproduction

After integration with OctoII f023d6e the only change to the solver
inputs relative to the measured revision was a new, unused scattering
declaration and comments in `opacities.hpp`. A fresh Sagan rebuild
produced byte-identical objects, executable and layer scan. The
four-grid report regenerated exactly.

The 22 source inputs to the CPU sweep correspond to
`34bf6aea2f7bcce4b3fc080bb4b048791b783a45`, including the analysis
scripts. The comparison ran on MrCharlie with GCC 13.3 and NumPy 2.2.6.
SHA-256 of the benchmark executable was
`a10d8f63abe701411a53bf9a812f70ef09b6ba5336d88b7731070d5811d8ea00`.
The separate four-grid control ran on Sagan with GCC 15.2, the same
strict floating point settings and -O2. Its matching 32- and 64-cell
errors agree with MrCharlie to within 1e-12 absolute. The older ADER
curves use the [previous sweep](../thermal/README.md), with the
startup-off control on Sagan as a cross-check. The unchanged IMEX
method reproduces earlier completed final errors within 1.7e-15.

Use Bash from the repository root with NumPy, C++23 and an assigned
CPU in `core`. On Sagan set `TMPDIR=/var/tmp`. The native double sample
streams are local to the host.

```bash
set -euo pipefail
b=benchmark/implicit_ader
out=$(mktemp -d)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
git archive 34bf6aea2f7bcce4b3fc080bb4b048791b783a45 -- "$b" include \
    src/pn_slab.cpp src/pn_exchange.cpp src/constants.cpp | tar -xC "$out"
g++ -std=c++23 -O3 -DNDEBUG -march=native -fno-fast-math -ffp-contract=off \
    -I"$out/include" "$out/$b/thermal.cpp" "$out"/src/{pn_slab,pn_exchange,constants}.cpp \
    -o "$out/thermal"
"$out/thermal" slope > "$out/slopes.csv"
for mode in layer refine; do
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
python3 -B "$b/thermal_report.py" "$out" "$out/thermal_layer.html"
```

To rebuild the interactive comparison from the checked-in data, run
`python3 -B benchmark/implicit_ader/thermal_report.py benchmark/implicit_ader/thermal_layer thermal_layer.html`.
