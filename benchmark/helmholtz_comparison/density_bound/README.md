# Density limiting in the 2D Helmholtz Sedov test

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
the asymmetry at the final time. They do not establish how it began.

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

## Reproduction

Run `bash reproduce.sh` in this directory with the build dependencies
listed in the parent benchmark, Python, NumPy and Matplotlib. Pass CMake
arguments as needed, for example
`-DFETCHCONTENT_SOURCE_DIR_HELMHOLTZ=/path/to/checkout` for an offline
checkout of the pinned Helmholtz revision. The script builds in a new
temporary directory and prints its path. It checks all three limiter variants against
an [independent scalar implementation](check.cpp) on 4,096 synthetic
cells, including unchanged means, higher-mode scales and the updated
EOS input at all 16 nodes. It runs both fluxes for each setting with one
HPX worker per run. The benchmark uses the parent comparison's
measurement and exact-input cache patches.

For the recorded comparison the two common-factor runs started from
the same initial conditions as the six previous cases. We used the
archived replays of the earlier runs to recover their positivity
reset counts. Those replays reproduced all accepted step histories
and final conserved means exactly. The [analysis](compare.py) checks identical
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
