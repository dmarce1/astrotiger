# Directional viscosity for the Mach 20 sphere

**All four 49³ starts improved.** On MrCharlie the early density
mirror RMS peaks fell 59–88% below the best previous value for
each seed. The 25³ roughness and 37³ shock width fell below the
previous field bounds. The largest late peak on any mesh was
5.214e−15. Density and pressure differences decreased for
all three adjacent mesh pairs at both t = 16 and 32.

The [standalone P1 driver](bow_shock_dg.cpp) uses
`./bow 49 40 1e-6 output 4 --directional-viscosity` to enable the
new treatment. It adds diffusion across angular faces near the
nose and across radial faces toward the flanks. The wall-to-inflow
pressure ratio switches it off in a constant-pressure flow. The
default remains uniform primitive minmod.

## Early symmetry on 49³

The test uses the maximum **relative density mirror RMS** over
every step with 7 < t ≤ 16. The norm combines the differences
under both angular reflections, summing the squared differences
and dividing by twice the sum of squared densities before taking
the square root. It covers the 15° nose cone out to 1.35 R.
The target for each seed is the smallest of the three previous
values on that row.

| Seed | Conserved | Uniform primitive | Field bounds | Directional | Reduction from best previous |
|---|---:|---:|---:|---:|---:|
| 12345 | 1.026e−11 | 2.121e−11 | 1.134e−11 | 3.409e−12 | 66.8% |
| 12346 | 7.645e−11 | 5.874e−11 | 4.917e−11 | 5.708e−12 | 88.4% |
| 12347 | 2.060e−11 | 1.005e−11 | 2.679e−11 | 4.107e−12 | 59.1% |
| 12348 | 2.353e−11 | 1.106e−11 | 1.593e−11 | 2.482e−12 | 77.6% |

The [primary runs](results/bow_shock_directional.csv) and
[repeats](results/bow_shock_directional_seeds.csv) give peak
times, medians and endpoints. The prior results come from
[adaptive damping with conserved slopes](bow_shock_adaptive.md),
[uniform primitive minmod](bow_shock_primitive.md) and
[field-specific bounds](bow_shock_bounds.md#initial-perturbations).

## Symmetry under refinement

The table uses seed 12345. The [plot data](results/bow_shock_directional_history.csv)
retain quarter-time samples, each method's peak in each interval
and the step nearest t = 8.65 on 61³.

| Mesh | Field, 7 < t ≤ 16 | Directional, 7 < t ≤ 16 | Field, 16 < t ≤ 32 | Directional, 16 < t ≤ 32 |
|---|---:|---:|---:|---:|
| 25³ | 1.849e−11 | 4.353e−12 | 6.469e−14 | 1.296e−15 |
| 37³ | 1.437e−11 | 1.165e−12 | 1.478e−14 | 2.002e−15 |
| 49³ | 1.134e−11 | 3.409e−12 | 2.078e−14 | 2.965e−15 |
| 61³ | 6.329e−11 | 2.444e−11 | 5.902e−14 | 5.214e−15 |

![Density mirror RMS on each mesh from t = 7 to the end of the run](results/bow_shock_directional.png)

On 49³ the extended peak over 32 < t ≤ 40 fell from 2.721e−14
to 2.505e−15. On 61³ at steps 2111 and 6405 (t = 8.65164 and
26.25), the values changed from 1.025e−11 and 4.459e−14 to
1.930e−12 and 2.748e−15. At these very small late values,
differences in floating-point evaluation can matter.

To check for asymmetry outside the nose, we also applied the
same mirror norm to the entire spherical sector at each of the
nine primary snapshots. The [snapshot table](results/bow_shock_directional.csv)
includes both norms in `sector_rms` and `bounds_sector_rms`.
The full-sector error fell on every snapshot. Its maximum fell
from 2.120e−13 to 9.525e−15. For seed 12346 the early nose peaks
on 25³, 37³ and 61³ were 2.610e−12, 3.278e−12 and 2.653e−11,
all below the [prior repeats](results/bow_shock_bounds_seeds.csv).

## Accuracy and convergence

Each triple in the next two tables gives **uniform primitive / field bounds /
directional viscosity**, for seed 12345. For the [adjacent-grid
comparisons](results/bow_shock_directional_l1.csv) we integrate
the absolute difference between cell-mean fields on their
[common spherical partition](bow_shock_meshes.md#reading-the-convergence-measures).
The denominator is the volume integral of the finer field.
The reference numbers come from the [uniform](results/bow_shock_primitive_l1.csv)
and [field](results/bow_shock_bounds_l1.csv) tables. These differences
measure consistency under refinement. We have no exact solution
for the three-dimensional shock, and the refinement ratios vary.

| t | Pair | Density L¹ (%) | Pressure L¹ (%) |
|---:|---|---:|---:|
| 16 | 25³ → 37³ | 2.4526 / 2.5305 / 2.4176 | 10.1760 / 10.1617 / 10.0472 |
| 16 | 37³ → 49³ | 1.5974 / 1.6784 / 1.5888 | 6.7355 / 6.8363 / 6.6969 |
| 16 | 49³ → 61³ | 1.2530 / 1.2947 / 1.2107 | 5.2881 / 5.3076 / 5.1251 |
| 32 | 25³ → 37³ | 2.4526 / 2.5301 / 2.4177 | 10.1758 / 10.1610 / 10.0473 |
| 32 | 37³ → 49³ | 1.5974 / 1.6780 / 1.5888 | 6.7344 / 6.8350 / 6.6967 |
| 32 | 49³ → 61³ | 1.2530 / 1.2951 / 1.2107 | 5.2883 / 5.3095 / 5.1252 |

At t = 32 the density differences are 4.4%, 5.3% and 6.5%
smaller than with field bounds. They are also 1.4%, 0.5% and
3.4% smaller than with uniform primitive minmod. The middle
pair has the least margin. The pressure differences improve
on both controls as well.

### Shock shape at t = 32

The triples follow the same order. Standoff is for directional viscosity.

| Mesh | Shock width (cells) | Roughness × 1000 | Nose pressure deficit (%) | Standoff / R |
|---|---:|---:|---:|---:|
| 25³ | 1.5650 / 1.4996 / 1.4746 | 1.3527 / 1.0312 / 0.9715 | 9.846 / 9.586 / 9.425 | 0.206115 |
| 37³ | 1.5845 / 1.4612 / 1.4349 | 0.7141 / 0.7065 / 0.5976 | 7.101 / 6.801 / 6.670 | 0.203624 |
| 49³ | 1.4709 / 1.3923 / 1.3331 | 0.4381 / 0.4435 / 0.3932 | 5.513 / 5.288 / 5.227 | 0.202686 |
| 61³ | 1.4421 / 1.4233 / 1.4229 | 0.2785 / 0.2754 / 0.2708 | 4.455 / 4.229 / 4.101 | 0.201981 |

[Angular roughness](bow_shock_dg.md#results-at-16-flow-times)
uses second differences behind the shock, so it also measures
smooth curvature. It fell on every mesh relative to field bounds,
including a 5.8% drop on 25³. On 37³ the outermost 10–90%
pressure crossings moved 1.8% closer together. On 61³ the width
changed by less than 0.03%. The width in cells need not decrease
monotonically as the shock moves relative to the cells.

The pressure deficit compares the first axial cell to the
normal-shock stagnation estimate. This proxy fell on each grid.
The sample moves closer to the wall as N increases.
Its fitted log–log slope against N changed from −0.912 with
field bounds to −0.921. Physical width fell from 0.07373 R on
25³ to 0.02916 R on 61³.

Two smaller diagnostics regressed relative to field bounds.
On 61³ the axial density excess nearest 1.12 R rose from
0.04919% to 0.04955%. On 37³ the range of the shock standoff
over the last four flow times rose from 5.76e−12 R to
2.12e−10 R. The range remained below 9e−10 R on all four grids.

### Entropy wave

We also advected a smooth constant-pressure entropy wave of
amplitude 0.05 through t = 0.25. This has an exact solution.
The [directional](results/bow_shock_directional_waves.csv)
and [field](results/bow_shock_bounds_waves.csv) density errors
agree to roundoff. Successive L¹ orders are 1.61, 1.74, 1.84
with minmod and 2.05, 2.04, 2.03 without it. The limited wave
retains the field bounds' tradeoff with [uniform primitive minmod](results/bow_shock_primitive_waves.csv).
The L¹ errors are 6.7–12.5% smaller and the maximum errors are
2.8–4.6% larger. The uniform-state maximum error was 4.55e−15.
None of these wave tests triggered corner rescaling.

## Directional viscosity and slope bounds

The standalone [P1 sphere driver](bow_shock_dg.cpp) accepts
`--directional-viscosity` as the last argument. It combines the
[previous field bounds](bow_shock_bounds.md#what-changed) with
a directional flux correction and a pressure-dependent taper.
The default and `--field-bounds` remain available as controls.
The application solver is unchanged.

### Pressure and orientation

For each radial column at each RK stage, let $p_i$ and $p_o$ be the
pressures from the innermost and outermost cell means. Let $n_x$
be the axial component of the unit column normal. Compute

$$
q = \min(1, \max(0, 2-2p_o/p_i)), \qquad
A = \frac{1}{1+[16(1-n_x^2)]^2}, \qquad
w = 1-q(1-A).
$$

Let $a = q n_x^4$. Use the following half-cell minmod coefficients
for the density, velocity and radial pressure increments.

$$
\beta_\rho = \tfrac12 + w(1-a)/16, \qquad
\beta_v = \tfrac12 + w/6 + wa/24, \qquad
\beta_{p,r} = \tfrac12 + w/2.
$$

Angular pressure and tracer retain $1/2$. With no inward pressure
increase, $q=0$ and the field bounds apply unchanged. At a twofold
increase or more, $w=A$. The coefficients then approach uniform
primitive minmod toward the flanks. At the nose, the density
coefficient tightens from 9/16 to 1/2 and velocity relaxes from
2/3 to 17/24. Radial pressure retains its full jump there.

### Flux correction

The dimensionless viscosity coefficient $D$ has two forms.
On an interior angular face use
$D = (3/4)\max(q_L n_{x,L}^4, q_R n_{x,R}^4)$ from the
adjacent columns. On an interior radial face use
$D = (1/4)q(1-n_x^2)$ from the shared column. This puts
the strongest angular diffusion at the nose, where the radial
correction vanishes. The radial correction grows toward the
oblique flanks.

For each side, compute
$S^2 = \gamma p/\rho + |\mathbf{v}|^2$ from the cell mean.
At each Gauss point apply the following correction to the flux
in physical coordinates, with left and right reconstructed states.

$$
F^* = F_{\rm HLLC} - \frac{1}{2} D \sqrt{\max(S_L^2,S_R^2)}
           (U_R-U_L).
$$

Using total speed allows the incident radial stream to damp
transverse perturbations. Both cells use the same corrected flux.
The term vanishes for identical traces and can diffuse contact
and shear jumps. The boundary fluxes receive no direct
correction. There is no explicit dependence on mesh size, seed,
time, reflection error or the test mode. The existing corner
rescaling and HLLC shock detector still apply.

Detection uses the pressure array first. The volume pass then
reads the two pressure endpoints and reuses the array for the
squared speeds. Each thread owns a full column in this pass.
The usual OpenMP barrier separates those writes from face reads.
The three new weights use three doubles per angular column.
This body-fitted construction assumes each radial column is
available in full on one host.

### Motivation and scope

[Simon and Mandal, Eqs. 49–50](https://arxiv.org/pdf/1803.04954#page=21)
modulate HLLC antidiffusion with pressure ratios on a transverse
stencil. [Nishikawa and Kitamura](https://www.sciencedirect.com/science/article/pii/S0021999107004822)
use the direction of a velocity jump in a hybrid Riemann solver.
[Modified Newtonian impact theory](https://ntrs.nasa.gov/api/citations/19910013767/downloads/19910013767.pdf#page=125)
motivates using the fraction of incident kinetic energy normal to
the surface. [Hennemann et al.](https://arxiv.org/abs/2008.12044)
use a troubled-element indicator to blend DG and subcell terms.
We found no published prescription for this particular pressure
and angle dependence. The constants are empirical. These tests
establish neither an entropy inequality nor a general CFL bound.

## How the trials narrowed the choice

We used matched initial conditions and discrete diagnostics for
the screens. Most were shorter than the main runs. We stopped
superseded runs early and excluded them from the final tables.

1. A subsonic jump penalty used the smaller of the two local speeds
   $a\max(0,1-M^2)$ on a face, with coefficients 1/8 or 1/2.
   We tried angular faces alone and all directions. Across those
   four trials, the best 49³ result for seed 12347 over 7 < t ≤ 8
   was 1.953e−11, almost twice the target. The smallest 25³–37³
   density difference at t = 12 was 2.518%.
2. Including the full velocity in the speed scale on angular faces
   brought the short 49³ peak for that seed down to 2.451e−12
   at coefficient 3/4. Applying the same viscosity in all columns
   with the original field bounds gave 2.4605% and 1.6674% for
   the first two density differences at t = 16. Adding even
   1/16 of the full speed on radial faces in a separate trial
   with angular coefficient 1/4 gave a 1.557-cell shock on 37³
   at t = 10.
3. Tapering just the slope bounds and keeping uniform angular
   viscosity brought the two differences down to 2.3700% and
   1.6096%. The second still exceeded 1.5974%. Splitting the
   density integral into 15° bands at t = 16 showed that the
   45–60° band alone contributed 0.6943 percentage points to the
   37³–49³ difference, versus 0.6773 with uniform primitive minmod.
   The limited smooth-wave L¹ error on 61³ rose from 0.0007461
   to 0.0011584 relative to the previous field bounds.
4. Using the column pressure ratio to turn both changes off in
   constant-pressure flow recovered the smooth-wave accuracy. With
   angular viscosity proportional to $q A$ the 49³ peak for seed
   12345 was 9.936e−12 over 7 < t ≤ 11. Sharpening the
   angular taper by replacing the exponent 2 in $A$ with 4
   increased it to 1.298e−11.
5. We used the broader $q n_x^4$ angular profile and varied radial
   viscosity away from the nose. With radial coefficients 1/16,
   1/8 and 1/4 the 37³–49³ density differences at t = 11 were
   1.5985%, 1.5937% and 1.5893%. We chose 1/4 for the margin on
   this pair. In a separate trial, tightening just the density
   bound to 1/2 in strongly compressed columns with no added radial
   viscosity reduced 25³ roughness to 0.000988. The 37³–49³
   density difference was still 1.6063%.
6. A full run using $1/2+w/16$ for density and $1/2+w/6$ for
   velocity recovered the density differences. At t = 32 they were
   2.4212%, 1.5894% and 1.2107%. Its four early 49³ peaks in seed
   order were (3.087, 6.422, 3.571, 2.621) × 10⁻¹². Its largest
   late peak was 4.946e−15. The 25³ roughness was 0.0010691 and
   the 37³ width was 1.4713 cells, still above the field bounds
   by 3.68% and 0.69%.
7. Keeping the same viscosity, we tightened density near the nose
   and relaxed velocity by $wa/k$ as above. At t = 11, $k=96$ gave
   a 1.4612-cell width on 37³, close to the field result. At
   $k=12$ the 25³ nose pressure deficit reached 9.71%, above
   the field result. We advanced $k=48$ and 24 through 49³.
   Both gave a 37³–49³ density difference near 1.589% and
   early 49³ peaks near 3.41e−12 for seed 12345. We chose 24
   for the lower 25³ roughness (0.000971 versus 0.000987) and
   narrower 37³ shock (1.435 versus 1.452 cells).

## Run conditions and checks

- The [body-fitted P1 sphere](bow_shock_dg.md) uses Mach 20,
  γ = 5/3, SSPRK2 and Δt = 1/(4N). We ran the standalone driver
  on MrCharlie with GCC 13 and 9 OpenMP threads per case.
  The runs shared the host, so we make no throughput comparison.
- The full comparison uses headers at `1b83836` and reuses the
  [uniform primitive](bow_shock_primitive.md) and
  [field-specific](bow_shock_bounds.md) runs from drivers
  `70473cb` and `54209dd`. Each initial density is one plus an
  MT19937 perturbation bounded by 10⁻⁶. We checked matching
  initial mirror RMS between treatments at fixed mesh and seed.
  A given seed produces different spatial patterns at different N.
- We ran seed 12345 through t = 32 on all four meshes and continued
  49³ to t = 40. We repeated every mesh through t = 16 for seed
  12346 and added 12347 and 12348 on 49³ through t = 16. We
  screened variants using 12345 and 12347 and saw results for the
  other seeds on earlier variants. These four starts are a
  regression check on this problem, with no independent test set.
- Measurements used a scratch driver with runtime coefficients.
  A replay with the fixed coefficients and headers at `de49cb1`
  reproduced the 25³ final field byte for byte. All 129 samples
  of nose pressure, standoff, mirror RMS, slope RMS, minimum
  thermal fraction and cumulative rescaling count matched.
  The same checks passed through t = 0.25 on the other meshes.
- An instrumented replay tested all eight corners after each
  of the 790,576 rescalings on 25³ through t = 32. None failed.
  The smallest thermal fraction at those corners was
  0.00100000000085. ASan and UBSan passed with leak checks off
  on the corner, pressure response and flux checks, and in all
  three modes on an 11³ sphere, limited wave and uniform state.
  Validation covers this standalone benchmark only.
- The original raw outputs reproduced the archived field-bounds
  diagnostics for all nine primary snapshots. Rebuilding the
  benchmark on Sagan with the new Euler gas template at `8fd2922`
  also reproduced the default and field-bounds 25³ traces through
  t = 0.25. The directional replay matched the MrCharlie diagnostics
  at that time up to rounding in the two budget reductions.
- The minimum stage-mean thermal fraction exceeded 0.0044798.
  Relative mass and energy residuals after accounting for
  boundary fluxes stayed below 7.25e−14 and 8.94e−14.
  All nine primary snapshots had positive density, pressure
  and entropy tracer. The fraction of cell stages requiring
  rescaling through t = 32 fell from 2.55% to 0.79% on 25³
  and from 1.35% to 0.38% on 61³ relative to field bounds.

## Reproducing the comparison

Use Bash, GCC 13, GNU sed, OpenMP and Python 3 at the repository
root. Both drivers use headers from `1b83836` to match the archived
controls. The scratch copies retain step histories and intermediate
means, select the seed, and increase the output precision on waves.
Regenerate the figure with
`python3 benchmark/bow_shock_primitive.py benchmark/results --directional`
and Matplotlib.

~~~sh
set -euo pipefail
repo=$PWD
work=$(mktemp -d)
mkdir -p "$work"/{data,smooth}
git archive 1b83836 include benchmark/bow_shock_sensor.hpp | tar xf - -C "$work"
git show 54209dd:benchmark/bow_shock_dg.cpp > "$work/bounds.cpp"
git show 0f92646:benchmark/bow_shock_dg.cpp > "$work/directional.cpp"
cd "$work"
export OMP_NUM_THREADS=9 OMP_PROC_BIND=true OMP_PLACES=threads
flags="-std=gnu++23 -O3 -march=native -DNDEBUG -ffp-contract=off -fopenmp -Iinclude -Ibenchmark"
for method in bounds directional; do
    sed -e '/if ((step + 1) % int(std::lround(0.25/d' \
        -e '/report((step + 1) \* dt, trace);/a\            if (!test \&\& step + 1 == 64 * n) dump(prefix + "_16");\n            if (!test \&\& step + 1 == 128 * n \&\& steps > step+1) dump(prefix + "_32");' \
        -e '/^        std::ofstream out(prefix + ".bin"/i\        dump(prefix);\n    }\n    void dump(std::string const\& prefix) const {' \
        -e 's/std::cout << "n="/std::cout << std::setprecision(16) << "n="/' \
        "$method.cpp" > measure.cpp
    g++-13 $flags measure.cpp -o bow
    ./bow --check-corners
    opts=(--field-bounds)
    if test "$method" = directional; then opts=(--directional-viscosity); fi
    for n in 25 37 49 61; do
        end=32
        if test "$n" = 49; then end=40; fi
        p="data/${method}_$n"
        if test "$method" = directional; then p="${p}_12345"; fi
        ./bow "$n" "$end" 1e-6 "$p" 4 "${opts[@]}"
    done
done
for mode in wave limited; do
    for n in 25 37 49 61; do
        p="smooth/directional_${mode}_$n"
        ./bow "$n" .25 .05 "$p" 4 "$mode" --directional-viscosity > "$p.log"
    done
done
./bow 11 .25 0 smooth/directional_uniform 4 wave --directional-viscosity > smooth/directional_uniform.log
for seed in 12346 12347 12348; do
    sed "s/mt19937 rng(12345)/mt19937 rng($seed)/" measure.cpp > repeat.cpp
    g++-13 $flags repeat.cpp -o repeat
    for n in 25 37 49 61; do
        if test "$seed" = 12346 || test "$n" = 49; then
            ./repeat "$n" 16 1e-6 "data/directional_${n}_$seed" 4 --directional-viscosity
        fi
    done
done
python3 "$repo/benchmark/bow_shock_primitive.py" results --directional --work . --no-plot
~~~
