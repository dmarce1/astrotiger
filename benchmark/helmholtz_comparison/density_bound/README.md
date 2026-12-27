# Density limiting in the 2D Helmholtz Sedov test

## Varying the smooth transition

See the [stage-by-stage symmetry diagnosis](symmetry/README.md) for the
first asymmetric positivity reset at the second sweep point and the
short HLL restarts that isolate the effect of the smooth factor.
The [partial positivity trial](positivity/README.md) compares scaling
the higher modes with fully discarding them after a failed EOS check.

The sweep changes only the transition scale $\epsilon$ in the
[momentum and energy factor](#smooth-coupling-to-momentum-and-energy).
At a fixed relative density excursion $\delta=A/m$, the fraction of the
density damping applied to both momenta and total energy is
$\delta^2/(\epsilon^2+\delta^2)$. A larger value of $\epsilon$ therefore
weakens the coupling, leaving the eight-neighbor density bound unchanged.

We ran HLL and HLLC from the same initial fields at five values spaced
uniformly in log space from 0.001 to 0.1. All ten used one Release build on
MrCharlie (Xeon Gold 5118, GCC 13.3, HPX, one worker per run)
and reached $t=0.1$ without retries. Both 0.01 reruns reproduced the prior
Sagan fields and step, CFL, symmetry and limiter check logs exactly.
Nine MrCharlie runs paused for other timing work and resumed from memory.
The step logs cover the full interval and each case has two initial
limiter visits and four visits per accepted step. These runs compare
numerical results only.

| Flux | ε | Steps | EOS resets | Per 1,000 visits | Resets near 0.15 | Final symmetry error | Worst over all stages | Density near 0.15 | Peak annular density |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| HLL | 0.001 | 705 | 12,956 | 1.121 | 580 | 0.159 | 0.188 | 0.037501 | 2.95431 |
| HLL | 0.003162 | 700 | 12,480 | 1.087 | 700 | 0.199 | 0.244 | 0.037761 | 2.99625 |
| HLL | 0.01 | 693 | 11,140 | 0.980 | 468 | 3.59e-11 | 9.53e-11 | 0.037472 | 3.06122 |
| HLL | 0.03162 | 714 | 10,248 | 0.875 | 292 | 1.15e-14 | 1.27e-14 | 0.034936 | 3.11177 |
| HLL | 0.1 | 717 | 10,624 | 0.904 | 420 | 1.02e-14 | 1.07e-14 | 0.035714 | 3.13710 |
| HLLC | 0.001 | 847 | 11,637 | 0.838 | 604 | 0.218 | 0.274 | 0.040606 | 2.91643 |
| HLLC | 0.003162 | 853 | 10,872 | 0.777 | 468 | 1.67e-07 | 4.4e-07 | 0.040707 | 2.96518 |
| HLLC | 0.01 | 852 | 9,760 | 0.699 | 392 | 1.39e-12 | 1.39e-12 | 0.042105 | 3.03516 |
| HLLC | 0.03162 | 846 | 8,260 | 0.596 | 296 | 2.66e-14 | 5.51e-14 | 0.040280 | 3.07743 |
| HLLC | 0.1 | 844 | 8,560 | 0.619 | 208 | 1.82e-14 | 1.82e-14 | 0.040938 | 3.11203 |

Symmetry error is the largest absolute difference between density means
under reflection in either axis or exchanging the axes. Each failed
EOS recovery counts once per cell visit, even if several nodes fail.
The annulus near $r=0.15$ contains the 60 cell centers at $9/64\le r<10/64$.

**Symmetry.** At 0.001 both fluxes developed large differences, especially
around the shock. At 0.003162 the fluxes diverged sharply in this respect.
HLL reached 0.244 during the run while HLLC stayed below 4.4e-7.
At 0.01 both remained below 1e-10. At 0.03162 and 0.1 the worst stage
error for either solver was below 6e-14. No smooth run ever applied a
zero momentum or energy factor before the EOS check. Literal zeroing
by the added bound is therefore unnecessary for large errors to develop.
The sweep does not isolate the amplification mechanism.

**Density.** All ten radial profiles peaked in the same annulus,
$0.28125\le r<0.296875$. Peak density rose monotonically with $\epsilon$.
At 0.1 the peaks were 2.48% (HLL) and 2.53% (HLLC) above the 0.01 peaks.
The interior behaved differently. Moving from 0.01 to 0.03162 lowered
the mean density near $r=0.15$ by 6.77% for HLL and 4.33% for HLLC.
Increasing the scale to 0.1 recovered part of that loss.

**Steps and positivity.** Both the total and the rate of resets were
lowest at 0.03162 for both solvers. Compared with 0.01, HLL had 8.0%
fewer resets and took 21 more steps. HLLC had 15.4% fewer resets and
took six fewer steps. The fewest steps occurred at 0.01 for HLL and
0.1 for HLLC. The reset count in the highlighted annulus alone was
smallest at 0.03162 for HLL and 0.1 for HLLC.

![Shock profiles, fractional changes and symmetry over time](results/sweep.png)

![Spatial distribution of symmetry errors](results/sweep_symmetry.png)

[Statistics](results/sweep_summary.csv) · [Radial means](results/sweep_profiles.csv) · [Step counts](results/sweep_steps.csv)

Run `bash reproduce.sh --sweep` with the same optional CMake arguments as
in [Reproduction](#reproduction). For an existing build of this benchmark
the smooth variant reads `SEDOV_EPSILON` (default 0.01) when both
`SEDOV_DIAGONALS` and `SEDOV_SMOOTH` are set. Production settings are
unchanged. The [analysis](sweep.py) also produces per-visit symmetry CSVs.
The plots use the worst error in each step at the end time of that step.
The profile differences use each solver's own fresh 0.01 run as the
reference. These changes show sensitivity to the transition. We have no
exact solution here.

## Smooth eight-neighbor limiting at 1%

Both runs in the initial 1% comparison reached $t=0.1$ without retries. Keeping the eight-neighbor
density bound and relaxing its effect on momentum and energy in cells
with small density variation removed the large symmetry errors of the
common factor. The transition scale was fixed at 1% of the mean density.
This experiment leaves the production solver unchanged.

| Flux | Limiting | Steps | EOS resets | Resets near 0.15 | Density near 0.15 | Peak annular density |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| HLL | Density only | 713 | 17,336 | 744 | 0.032195 | 3.14053 |
| HLL | Common | 716 | 13,455 | 573 | 0.036763 | 2.91665 |
| HLL | Smooth | 693 | 11,140 | 468 | 0.037472 | 3.06122 |
| HLLC | Density only | 840 | 17,764 | 824 | 0.034580 | 3.11252 |
| HLLC | Common | 866 | 13,135 | 560 | 0.041139 | 2.87585 |
| HLLC | Smooth | 852 | 9,760 | 392 | 0.042105 | 3.03516 |

Compared with the common factor, smooth limiting saved 23 steps for HLL
and 14 for HLLC. Positivity resets fell by 17.2% and 25.7%, respectively.
The number of resets per thousand cell visits also fell, from 1.146 to
0.980 and from 0.925 to 0.699. The smooth HLLC run used HLL for 2,392 of
83,755,008 flux evaluations (0.00286%).

At $r\simeq0.1491$, smooth limiting raised the density by 16.4% (HLL)
and 21.8% (HLLC) over limiting density alone. A deficit of 11.2% and
4.1% remains relative to the respective original runs without the
additional density bound. Those runs are comparison cases, not exact
solutions. Both shock peaks rose by about 5% relative to the common factor
and remained about 2.5% below density-only limiting. All six peaks fell
in the same annulus, $0.28125\le r<0.296875$.

The final maximum absolute differences in cell-mean density are shown
below. Reflection takes the worse of the two axes.

| Flux | Limiting | Reflection | Exchange x and y |
| --- | --- | ---: | ---: |
| HLL | Density only | 8.88e-15 | 1.04e-14 |
| HLL | Common | 0.163 | 0.18 |
| HLL | Smooth | 2.27e-11 | 3.59e-11 |
| HLLC | Density only | 4.53e-14 | 1.15e-14 |
| HLLC | Common | 0.279 | 0.307 |
| HLLC | Smooth | 1.39e-12 | 1.16e-12 |

Across all recorded stages of the smooth runs, the largest errors were
9.53e-11 for HLL and 1.39e-12 for HLLC. The added density factor was zero
on 42,628 and 58,311 cell visits, respectively. The momentum and energy
factor stayed exactly one on 4,180 and 7,888 of those visits and never
reached zero in either run. The separate EOS check can still reset a cell.

![Radial profiles, differences from the original runs and symmetry histories](results/smooth.png)

## One eight-neighbor factor for density, momentum and energy

Both fluxes reached $t=0.1$ without retries. Applying the density factor to
both momenta and total energy as well reduced failed EOS checks and raised
the density near $r=0.15$. The shock peak fell and the solution lost
reflection symmetry. This is a benchmark experiment only.

| Flux | Fields scaled | Steps | EOS resets | Resets near 0.15 | Density near 0.15 | Peak annular density |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| HLL | Density | 713 | 17,336 | 744 | 0.032195 | 3.14053 |
| HLL | All | 716 | 13,455 | 573 | 0.036763 | 2.91665 |
| HLLC | Density | 840 | 17,764 | 824 | 0.034580 | 3.11252 |
| HLLC | All | 866 | 13,135 | 560 | 0.041139 | 2.87585 |

![Density in the shell and interior and change from the original runs](results/common.png)

The shaded annulus contains 60 cell centers with $9/64 \le r < 10/64$.
Its mean density rose 14.2% with HLL and 19.0% with HLLC relative to
density-only scaling. Compared with the original runs without the added
bound, the deficit narrowed from 23.7% to 12.9% and from 21.2% to 6.3%,
respectively. For HLLC the largest remaining interior deficit is one bin
farther out, 13.9% near $r=0.165$.

The shock peak remained in the same bin ($18/64 \le r < 19/64$), falling
7.1% and 7.6% relative to density-only scaling. In the bin at $r=0.321$,
density rose 9.5% and 13.6%. The peak is broader. The mean absolute
difference from the original density across the grid increased from
0.01346 to 0.03214 for HLL and from 0.01258 to 0.03721 for HLLC.

### Symmetry check

Radial averages hide a loss of symmetry near the shock. In the two
density-only eight-neighbor runs, swapping $x$ and $y$ changed density
by at most $1.2\times10^{-14}$. With a shared factor the largest absolute
differences were 0.1803 for HLL and 0.3065 for HLLC. The table gives the
cell pair with the largest difference for each flux, using zero-based
indices. The grid-wide mean absolute differences were 0.00356 and 0.00384.

| Flux | (i, j) | Radius | Density at (i, j) | Density at (j, i) |
| --- | --- | ---: | ---: | ---: |
| HLL | (32, 49) | 0.27355 | 2.51263 | 2.69291 |
| HLLC | (13, 32) | 0.28917 | 2.93304 | 2.62650 |

The annulus $16/64 \le r < 22/64$ accounts for 77% and 91% of the sums
of absolute differences under this interchange. These results locate
the asymmetry at the final time. A subsequent stage-by-stage replay traced the first large reflection
errors to the second RK evaluation of steps 4 (HLL) and 16 (HLLC).
At a local extremum a density excursion of one or ten floating-point
spacings made the denominator positive while the numerator was zero.
Preserving the momentum and energy modes at just those visits reduced
the next-stage maximum reflected density mismatch from 7.57e-5 to
2.22e-16 for HLL and from 2.96e-3 to 1.60e-13 for HLLC.

### Time steps and positivity

Sharing the factor added 3 steps for HLL (+0.42%) and 26 steps for HLLC
(+3.10%). HLLC fell back to HLL at 2,222 of 85,131,264 face points
(0.00261%), down from 0.00848% with density-only scaling.

An EOS reset discards the higher modes of all four fields if any
quadrature point fails pressure recovery. These resets fell by 22.4%
for HLL and 26.1% for HLLC. Per 1,000 cell checks the rates fell from
1.483 to 1.146 and from 1.290 to 0.925. Within the shaded annulus,
reset counts fell by 23.0% and 32.0%.

There is a separate way to flatten the solution. Before the EOS check,
the shared factor was exactly zero at 38,982 HLL and 55,871 HLLC cell
visits. This sets all higher modes to zero even when pressure recovery
would succeed. In the density-only runs a zero factor affected density
alone at 53,841 and 58,322 visits. Some modes may already have been zero.
Fewer EOS resets therefore need not imply less dissipation.

## Four versus eight neighbors with density-only scaling

Adding the four diagonals cost **21 steps for HLL** (+3.03%) and
**5 for HLLC** (+0.60%) relative to the four-neighbor bound. Relative
to the original runs, the eight-neighbor bound saved 107 steps for HLL
(13.05%) and 113 for HLLC (11.86%). All runs reached $t=0.1$ without
retries. HLLC took 17.8% more steps than HLL with eight neighbors,
compared with 20.7% more with four and 16.2% more originally.

| Flux | Neighbors | Steps | Central density | Peak annular density | Peak cell density |
| --- | --- | ---: | ---: | ---: | ---: |
| HLL | Original | 820 | 0.012789 | 3.19102 | 3.31331 |
| HLL | 4 | 692 | 0.013826 | 3.08444 | 3.25060 |
| HLL | 8 | 713 | 0.013229 | 3.14053 | 3.28025 |
| HLLC | Original | 953 | 0.008772 | 3.16703 | 3.38336 |
| HLLC | 4 | 835 | 0.008821 | 3.04604 | 3.33166 |
| HLLC | 8 | 840 | 0.008835 | 3.11252 | 3.32634 |

![Shell density, relative profile changes and cumulative step savings](results/density.png)

### Density profiles

All six profiles peak in the same radial bin, 0.28125 ≤ r < 0.296875.
Compared with four neighbors, eight raised the annular peak by 1.82% for
HLL and 2.18% for HLLC, recovering 53% and 55% of the respective drop
from the original. The largest absolute change in the radial means was
one bin inward, where density rose by 0.13534 for HLL and 0.19757 for
HLLC. Density fell in the two bins immediately outside the peak.

The largest relative change occurred farther inside the blast. In
0.140625 ≤ r < 0.15625, HLL density fell from 0.04710 with four neighbors
to 0.03219 with eight, 23.7% below the original 0.04221. HLLC fell from
0.04521 to 0.03458, 21.2% below the original 0.04389. Over the full grid,
the mean absolute departure from each solver's original density dropped
from 0.02505 to 0.01346 for HLL and from 0.02870 to 0.01258 for HLLC.
Agreement with an earlier run alone cannot establish accuracy.

### Limiting and time steps

The wider stencil reduced the fraction of cell visits with density
rescaling from 5.86% to 2.78% for HLL and from 6.75% to 3.13% for HLLC.
For the original runs the node setting the x-direction CFL maximum had
less than 10% of its cell mean density on 162 HLL and 205 HLLC steps.
Both stencils reduced these counts to zero. The minimum fractions fell
from 19.7% to 13.9% for HLL and from 17.4% to 13.5% for HLLC when the
diagonals were included. By $t=0.04$ the eight-neighbor runs had already
saved 100 and 111 steps relative to the originals.

HLLC fell back to HLL at 7,000 of 82,575,360 face points (0.00848%),
compared with 0.00742% with four neighbors and 0.00877% originally.
Across the bounded runs the largest measured violation of the density
bounds was below 1e-15 times the local mean. Mass and total energy
stayed within 9e-16 of their initial totals in relative terms.

## Method

This isolated experiment uses AstroTiger `09669ab` and Helmholtz
`c5ada4f`. It retains the [original Sedov setup](../README.md#sedov),
including the periodic 64 × 64 grid, total-degree P2 DG, SSPRK(3,3),
componentwise minmod and the same adaptive CFL rule. Density alone determines
the extra limiting factor. Production runs are unchanged. This 2D
Helmholtz trial is independent of the 3D adaptive Euler limiter.

The [limiter](density_limiter.hpp) extends the Barth–Jespersen construction
reviewed in [Kuzmin, pp. 6–7](https://www.mathematik.tu-dortmund.de/papers/Kuzmin2009.pdf#page=6)
to all 16 Gauss–Lobatto points. Kuzmin uses a separate neighborhood of
cells meeting at each vertex. For the eight-neighbor trial we take the
union of the four vertex neighborhoods and apply a single range to the cell.

Let $a,b$ be the smallest and largest density means in a stencil at the
same RK stage. The four-neighbor stencil includes the cell itself and
its four face neighbors. The eight-neighbor stencil adds the four
diagonals, with periodic wrapping on both axes. Including the central
mean $m$ keeps it admissible at local extrema. Adding diagonals can
only widen the allowed range or leave it unchanged for a fixed state.
For nodal minimum $l$ and maximum $h$, use

$$
\theta=\min\left(1,\frac{m-a}{m-l},\frac{b-m}{h-m}\right).
$$

Include the lower ratio only when $l<a$ and the upper ratio only when
$h>b$. Multiply all five nonconstant density coefficients by this one
factor, giving $m+\theta(\rho_q-m)$ at every quadrature point. This
preserves the mean, handles diagonal slopes together and can flatten
a smooth local extremum. It constrains the sampled points only.

In the common-factor trial, apply exactly the same $\theta$ to all
five higher modes of each conserved component. At every Lobatto point,

$$
U'_q=\bar U+\theta(U_q-\bar U),\qquad U=(m_x,m_y,\rho,E).
$$

Recompute all four nodal fields before EOS recovery. Each component
keeps its own mean. [Schaal et al., p. 7](https://ifm.mathematik.uni-wuerzburg.de/~klingen/ewExternalFiles/Schaal_et_al_2015.pdf#page=7)
also scale the entire conserved state in their pressure limiter. Here
the density stencil alone sets the common factor. This gives no guarantee
of pressure recovery for the tabulated EOS.

[The patch](density.patch) applies the bound after minmod, before EOS
recovery at each RK stage and at the end of a step. Changing density at
fixed momentum and total energy can affect internal energy. The existing
EOS safeguard still flattens all fields in a cell if recovery fails. That
also preserves the density bound. HLLC flux fallback is a separate event.

### Smooth coupling to momentum and energy

Let $A=\max(m-l,h-m)$ be the largest nodal density departure from its
cell mean after minmod and before the density bound. Keep the original
eight-neighbor factor $\theta$ for density. For both momenta and total energy
use the same factor

$$
\phi=\frac{(s m)^2+\theta A^2}{(s m)^2+A^2},\qquad s=0.01.
$$

Each mean is preserved. The five higher modes of each field use its
respective factor. The original EOS check still runs on the updated
nodes. This formula gives $\theta\le\phi\le1$, and
$1-\phi\le (A/(sm))^2$. Thus even when $\theta=0$, the effect on momentum
and energy vanishes quadratically as the density polynomial becomes flat.
At $A/m=1\%$ the damping is halfway between density-only and common
scaling. For a 10% excursion, momentum and energy receive 100/101 of
the density damping. The extrema and the strict bound still have kinks
away from zero.

[Venkatakrishnan (1995)](https://doi.org/10.1006/jcph.1995.1084) and
[Pečnik et al., p. 36, Eqs. (2.10)–(2.11)](https://web.stanford.edu/group/ctr/ResBriefs09/03_pecnik.pdf#page=4)
describe smoothly weakening limiting in nearly uniform flow. Applying
this idea to the coupling between conserved fields and using a 1%
transition are choices for this experiment. No optimization of this
scale or convergence study is implied.

## Reproduction

Run `bash reproduce.sh` in this directory with the build dependencies
listed in the parent benchmark, Python 3.10+, NumPy and Matplotlib. Pass CMake
arguments as needed, for example
`-DFETCHCONTENT_SOURCE_DIR_HELMHOLTZ=/path/to/checkout` for an offline
checkout of the pinned Helmholtz revision. The script builds in a new
temporary directory and prints its path. It checks all four limiter variants against
an [independent scalar implementation](check.cpp) on 4,096 synthetic
cells, including unchanged means, higher-mode scales and the updated
EOS input at all 16 nodes. It runs both fluxes for each setting with one
HPX worker per run. The benchmark uses the parent comparison's
measurement and exact-input cache patches.

The two original 1% runs used the same initial conditions as the eight
previous runs. We reused the archived common-factor runs and the
six replays of the earlier runs with positivity reset counts. Those
replays reproduced all accepted step histories and final conserved
means exactly. The [analysis](compare.py) checks identical
initial conserved means, time continuity, flux counts, positive densities,
mass and energy. The bound check uses the reconstructed nodes and allows
a roundoff tolerance of 64 machine epsilons times the cell mean.

In the CSVs, `control` means no additional bound, `bounded` means four
face neighbors and `eight` means all eight neighbors with density-only
scaling. The `common` cases scale all fields using the eight-neighbor
factor. The summary uses `common=1` for these runs.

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
  RK checks. A positivity reset (`cells_reset`) is a failed EOS check
  at one or more nodes in one cell at that visit. `ring_resets` counts
  those in 9/64 ≤ r < 10/64. `zero_scales` counts density factors equal
  to zero before the EOS check. Only the common-factor variant applies
  this zero to all conserved fields. Neither count measures how many
  cells had nonzero higher modes before scaling. Blank fields indicate
  unavailable or inapplicable counters.
- The smooth runs use both `SEDOV_DIAGONALS=1` and `SEDOV_SMOOTH=1`.
  The `smooth` column distinguishes them from density-only and common
  runs. The blend test includes mixed density modes of one and ten
  floating-point spacings at an extremum, a flat cell, the transition
  point and a strong variation, with nonzero momentum and energy modes.
- The final density symmetry errors are the maximum absolute differences
  between cell averages under swapping axes (`transpose_difference`),
  reflecting x (`mirror_x`) and reflecting y (`mirror_y`). For the 1% comparison
  the [HLL](results/smooth_hll_symmetry.csv) and
  [HLLC](results/smooth_hllc_symmetry.csv) histories also record all
  three at each limiter call. Visits 0 and 1 are the initial projection
  and initial limiting. Each accepted step then has four visits, the three
  RK evaluations followed by the final combination. There were no retries.
  The plot uses the largest difference per step, omitting exact zeros on
  the log axis. `peak_transpose` and `peak_mirror` cover all visits.
- `coupled_zero` counts zero factors applied to momentum and energy by the
  added bound before EOS recovery. `retained` counts smooth-run visits with
  zero density factor and momentum and energy factor exactly one. Partial
  attenuation is possible even when no full flattening occurs.
