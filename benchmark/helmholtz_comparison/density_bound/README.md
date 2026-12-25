# Sedov with a multidimensional density bound

Both Helmholtz runs reached t = 0.1 without retries. HLL saved 128 steps
(15.6%) and HLLC saved 118 (12.4%). By t = 0.04 they had already saved
111 and 116 steps, respectively. HLLC took 20.7% more steps than HLL with
the bound, compared with 16.2% more in the original runs.

| Flux | Bound | Steps | Central density | Peak annular density | Peak cell density |
| --- | --- | ---: | ---: | ---: | ---: |
| HLL | Off | 820 | 0.012789 | 3.19102 | 3.31331 |
| HLL | On | 692 | 0.013826 | 3.08444 | 3.25060 |
| HLLC | Off | 953 | 0.008772 | 3.16703 | 3.38336 |
| HLLC | On | 835 | 0.008821 | 3.04604 | 3.33166 |

![Sedov radial profiles, shell and center details, and step savings](results/density.png)

All four profiles peak in 0.28125 ≤ r < 0.296875. The bound lowered
the peak annular density by 3.34% for HLL and 3.82% for HLLC. The largest
radial change was one bin inward, where the mean fell by 0.2842 and
0.2983, respectively. The two bins immediately outside the peak gained
density. The central four cells became 8.11% denser for HLL and 0.55%
denser for HLLC. Across the full grid the mean absolute density difference
between solvers rose from 0.02354 to 0.03072.

In the original runs, the node setting the x-direction CFL maximum had
less than 10% of its cell's mean density on 162 HLL and 205 HLLC steps.
With the bound those counts were both zero. The smallest fractions were
19.7% for HLL and 17.4% for HLLC. The maximum measured bound violation
was below 1e-15 times the local mean. Mass and total energy stayed within
9e-16 of their initial totals in relative terms. HLLC used HLL at 6,088
of 82,083,840 face points (0.00742%), down from 0.00877%.

## Method

This is an isolated experiment on AstroTiger `09669ab` with Helmholtz
`c5ada4f`. It retains the [original Sedov setup](../README.md#sedov),
including the periodic 64 × 64 grid, total-degree P2 DG, SSPRK(3,3),
componentwise minmod and the same adaptive CFL rule. Only the density
polynomial gets an additional bound. Production runs are unchanged.

The [limiter](density_limiter.hpp) extends the Barth–Jespersen construction
reviewed in [Kuzmin, pp. 6–7](https://wwwold.mathematik.tu-dortmund.de/papers/Kuzmin2009.pdf#page=6)
to all 16 Gauss–Lobatto points. Let $a,b$ be the smallest and largest
density means among a cell and its four face neighbors at the same RK
stage. Including the cell itself keeps its mean $m$ admissible even at
a local extremum. For nodal minimum $l$ and maximum $h$, use

$$
\theta=\min\left(1,\frac{m-a}{m-l},\frac{b-m}{h-m}\right).
$$

Include the lower ratio only when $l<a$ and the upper ratio only when
$h>b$. Multiply all five nonconstant density coefficients by this one
factor, giving $m+\theta(\rho_q-m)$ at every quadrature point. This
preserves the mean, handles diagonal slopes together and can flatten
a smooth local extremum. It constrains the sampled points only.

[The patch](density.patch) applies the bound after minmod, before EOS
recovery at each RK stage and at the end of a step. Changing density at
fixed momentum and total energy can affect internal energy. The existing
EOS safeguard still flattens all fields in a cell if recovery fails. That
also preserves the density bound. HLLC flux fallback is a separate event.

## Reproduction

Run `bash reproduce.sh` in this directory with the build dependencies
listed in the parent benchmark, Python, NumPy and Matplotlib. Pass CMake
arguments as needed, for example
`-DFETCHCONTENT_SOURCE_DIR_HELMHOLTZ=/path/to/checkout` for an offline
checkout of the pinned Helmholtz revision. The script builds in a new
temporary directory and prints its path. It runs a [scalar reference
check](check.cpp) on 4,096 synthetic cells, then runs both fluxes with
and without the new bound, one HPX worker per run. The benchmark uses
the parent comparison's measurement and exact-input cache patches.

For the recorded comparison, both bounded runs started from the original
initial conditions and finished at $t=0.1$. The controls use the archived
full runs and their verified CFL traces. Their final fields reproduce both
original radial profiles exactly. The [analysis](compare.py) checks identical
initial conserved means, time continuity, flux counts, positive densities,
mass and energy. The bound check uses the reconstructed nodes and allows
a roundoff tolerance of 64 machine epsilons times the cell mean.

- [Profiles](results/profiles.csv) group cell centers about (0.5, 0.5) in
  annuli of width 1/64. The innermost bin contains the four central cells.
- [Differences](results/differences.csv) use absolute changes over all
  4,096 cell means and over the 45 annular means. These measure sensitivity
  to the numerical method. There is no exact Helmholtz reference here.
- [Step history](results/steps.csv) counts accepted steps starting before
  each listed time. [Run statistics](results/summary.csv) exclude the final
  time-clipped step from the minimum step calculation. The density ratio
  diagnostic uses the x-direction CFL maximum at each step start.
  Limiter counters count cell visits, including initialization and repeated
  RK checks. Blank fields indicate unavailable or inapplicable counters.
