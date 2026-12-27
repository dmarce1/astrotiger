# Limiting radial pressure slopes on the Mach 20 sphere

**Pressure agreement recovered, early symmetry did not.**
On MrCharlie, changing the radial pressure bound gave smaller
pressure differences than [selective](bow_shock_selective.md)
on all three grid pairs at both $t=16$ and $t=32$.
Compared with [focused](bow_shock_focused.md) at $t=32$,
the 61³ axial density excess fell 28% to 0.01668% and the
37³ standoff range fell 73% to $5.56\times10^{-13} R$.

Use `--oblique-viscosity` in the [standalone P1 driver](bow_shock_dg.cpp)
to reproduce this comparison. This option tightens the radial
pressure slope bound at the nose and loosens it on the flanks.
It leaves the focused viscous flux unchanged. The default
driver and the application are unchanged.

![Four-mesh comparisons with the selective and focused targets](results/bow_shock_oblique.png)

The [acoustic startup study](bow_shock_acoustic_startup.md) follows up
on the four early symmetry misses using this radial bound.

## How we judge recovery

* On 49³, match or beat the [selective](bow_shock_selective.md)
  peak relative density mirror RMS in **each** of four runs. We
  check both angular reflections at every step over $7 < t \leq 16$,
  within 15° of the axis and out to $1.35 R$. We keep the first
  step after $t=7$.
* At $t=32$, match or beat the selective relative pressure L¹
  difference on **each** successive pair of meshes. We also
  check $t=16$ and the density differences at both times.
* Preserve the [focused](bow_shock_focused.md) 37³ standoff
  range of $2.0430\times10^{-12} R$ over $28 \leq t \leq 32$
  and the 61³ axial density excess of 0.023296% at $t=32$.
  We also check the slightly smaller 0.023290% excess from
  [projection alone](bow_shock_projected.md).

Standoff is the interpolated axial half-pressure crossing.
The range includes both endpoints and every step in between.
Axial excess compares the density at the axial cell center
nearest $1.12 R$ with the average in its four angular neighbors.
The excess includes physical curvature. The standoff range
depends on the interval. Neither diagnostic is an absolute
accuracy measurement.

Triples below give **selective / focused / oblique** in that order.

## Early symmetry on 49³

The [primary run](results/bow_shock_oblique.csv) used seed 12345.
The [three repeats](results/bow_shock_oblique_seeds.csv) used seeds
12346 through 12348. Positive changes mean larger errors.

| Seed | Selective | Focused | Oblique | vs. focused | vs. selective |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 12345 | 3.456e−12 | 1.089e−11 | 1.206e−11 | +10.78% | +249.03% |
| 12346 | 1.339e−11 | 3.684e−11 | 3.404e−11 | -7.59% | +154.35% |
| 12347 | 2.844e−12 | 2.124e−11 | 2.252e−11 | +6.02% | +692.07% |
| 12348 | 3.244e−12 | 8.523e−12 | 8.223e−12 | -3.51% | +153.47% |

The four maxima fall between $t=7.005$ and $t=7.041$.
With the oblique bound, seeds 12346 and 12348 improved relative
to focused. Seeds 12345 and 12347 regressed. All four peaks were
between 2.53 and 7.92 times their selective targets.

Over the shorter interval $8<t\leq16$ all four peaks fell
relative to focused. Only seed 12348 beat selective there.
The shorter window therefore does not explain away the gap.
The largest miss remains seed 12347, with a shorter-window
peak of 8.80e−12 versus 2.75e−12 for selective.

## Agreement between grids

The [relative L¹ differences](results/bow_shock_oblique_l1.csv)
use the common partition of the two grids weighted by volume and
normalized by the finer grid's integral. We recover pressure from
the conserved cell means. There is no exact sphere flow for these
comparisons. Grid ratios vary, and the time step and spatial
perturbation pattern also change with resolution.

| t | Grids | Density L¹ (%) | Pressure L¹ (%) | Pressure vs. focused |
| :--- | ---: | ---: | ---: | ---: |
| 16 | 25³ → 37³ | 2.3713 / 2.4027 / 2.3668 | 10.0452 / 10.1186 / 9.9897 | -1.27% |
| 16 | 37³ → 49³ | 1.5821 / 1.5924 / 1.5902 | 6.7597 / 6.7830 / 6.7432 | -0.59% |
| 16 | 49³ → 61³ | 1.2238 / 1.2425 / 1.2253 | 5.1884 / 5.2484 / 5.1798 | -1.31% |
| 32 | 25³ → 37³ | 2.3714 / 2.4024 / 2.3665 | 10.0457 / 10.1183 / 9.9893 | -1.27% |
| 32 | 37³ → 49³ | 1.5820 / 1.5924 / 1.5900 | 6.7592 / 6.7825 / 6.7426 | -0.59% |
| 32 | 49³ → 61³ | 1.2239 / 1.2426 / 1.2254 | 5.1891 / 5.2489 / 5.1801 | -1.31% |

The pressure differences decreased with refinement and fell
below selective on every pair at both times. At $t=32$ the
margins over selective were 0.0564, 0.0166 and 0.0090 percentage
points from coarsest to finest. The reduction is small on the
finest pair. The differences between grids do not establish
a formal order of accuracy across the shock.

Density agreement improved over focused on all three pairs at
both times. At $t=32$ only the coarsest pair beat selective.

The [polar breakdown](bow_shock_projected.md#where-pressure-agreement-changed)
places 0.05152 percentage points of the 0.06877 point reduction
on the finest pair between 30° and 45°. The 45°–60° band
accounts for another 0.01015 points.

The [wave tests](results/bow_shock_oblique_waves.csv)
reproduced the focused density L¹ and maximum errors at the
reported precision. The limited density orders were 1.61, 1.74
and 1.84. The unlimited orders were 2.05, 2.04 and 2.03. The
11³ uniform-flow maximum error was 4.55e−15. No wave needed
corner rescaling.

## Shape and settling

The [standoff history](results/bow_shock_oblique_standoff.csv)
includes signed drifts and ranges in successive four-time-unit
windows. We report the final window through t = 32 on every mesh.

| Mesh | Axial excess (%) | Standoff range / R | Oblique standoff / R |
| :--- | ---: | ---: | ---: |
| 25³ | 0.061095 / 0.006572 / 0.008783 | 1.779e−9 / 9.4e−10 / 9.97e−10 | 0.206031 |
| 37³ | 0.056024 / 0.024527 / 0.016766 | 3.097e−11 / 2.043e−12 / 5.56e−13 | 0.203565 |
| 49³ | 0.057929 / 0.033452 / 0.019966 | 4.529e−9 / 5.743e−9 / 5.838e−9 | 0.202425 |
| 61³ | 0.054326 / 0.023296 / 0.016677 | 1.373e−10 / 4.154e−11 / 7.176e−12 | 0.201999 |

The 37³ range decreased in each of the last three intervals.
From $t=20$ to 24 it fell from 1.116e−8 to 1.071e−9 R. From
24 to 28 it fell from 2.281e−10 to 5.847e−11 R. Over 28–32 the
oblique signed drift was +5.56e−13 R, equal to the range.
On the 25³ and 49³ meshes the final ranges increased slightly.
The axial excess decreased on all but the coarsest mesh.

The width uses the 10–90% pressure rise. The roughness includes
smooth curvature as well as any unresolved angular oscillation.
See the [sphere diagnostics](bow_shock_dg.md#results-at-16-flow-times).

| Mesh | Width (cells) | Roughness × 1000 | Nose pressure deficit (%) |
| :--- | ---: | ---: | ---: |
| 25³ | 1.4653 / 1.4745 / 1.4612 | 0.9383 / 1.0210 / 1.0257 | 9.119 / 9.450 / 9.634 |
| 37³ | 1.4257 / 1.4559 / 1.4769 | 0.5928 / 0.5922 / 0.5811 | 6.310 / 6.727 / 6.831 |
| 49³ | 1.3549 / 1.3591 / 1.3655 | 0.3945 / 0.3929 / 0.3801 | 4.793 / 5.189 / 5.256 |
| 61³ | 1.4197 / 1.4365 / 1.4384 | 0.2797 / 0.2595 / 0.2464 | 3.754 / 4.192 / 4.260 |

Relative to focused at $t=32$, the shock narrowed on 25³
by 0.013 cells and widened on the other meshes, most on
37³ by 0.021 cells. Roughness increased slightly on 25³
and decreased on the other meshes. The nose pressure deficit
increased on all four meshes, most on 25³ by about 0.18
percentage points. Smaller pressure differences between grids
therefore coexist with a larger error against the stagnation
pressure reference.

## Other reflection peaks

The seed 12345 windows are 7 < t ≤ 16, 16 < t ≤ 32 and 32 < t ≤ 40.
The [sampled histories](results/bow_shock_oblique_history.csv) include
quarter times and both the focused and oblique peak steps.

| Mesh | Through t | Selective | Focused | Oblique |
| :--- | ---: | ---: | ---: | ---: |
| 25³ | 16 | 2.909e−12 | 4.796e−12 | 5.042e−12 |
| 25³ | 32 | 7.774e−16 | 5.807e−15 | 6.764e−15 |
| 37³ | 16 | 1.619e−12 | 5.402e−12 | 5.466e−12 |
| 37³ | 32 | 1.381e−15 | 5.122e−15 | 5.09e−15 |
| 49³ | 16 | 3.456e−12 | 1.089e−11 | 1.206e−11 |
| 49³ | 32 | 3.017e−15 | 1.036e−14 | 8.741e−15 |
| 49³ | 40 | 1.137e−15 | 8.964e−15 | 8.347e−15 |
| 61³ | 16 | 1.286e−11 | 3.082e−11 | 2.95e−11 |
| 61³ | 32 | 3.923e−15 | 1.169e−14 | 7.957e−15 |

In the primary runs the peak through $t=16$ increased on
25³, 37³ and 49³ versus focused. It decreased on 61³.
All the later peaks remained below $10^{-14}$ for the
oblique treatment. The good late behavior does not resolve
the early seed sensitivity.

On 61³ the oblique mirror RMS was 2.779e−12 at $t=8.65164$
and 5.024e−15 at $t=26.25$.

## A separate radial pressure bound

The [focused method](bow_shock_focused.md) made only small
changes to pressure agreement between 30° and 45°. The
[angular breakdown](bow_shock_projected.md#where-pressure-agreement-changed)
identified this region as a major contributor to the pressure
gap. The mean shock position and density excess, by contrast,
are measured on the axis. This suggested treating the two
regions separately.

[Kuzmin et al.](https://onlinelibrary.wiley.com/doi/full/10.1002/fld.4360)
constrain directional derivatives independently in DG.
[Schaal et al.](https://arxiv.org/pdf/1506.06140#page=5)
use a parameter in a generalized minmod limiter to control
how far the slope can extend relative to neighboring means.
We found no published prescription for the following angular
profile on the Mach 20 sphere.

Let $n$ be the axial component of the column normal, $s=1-n^2$,
and $p_i,p_o$ the pressures at the inner and outer ends of
the radial column. Use the existing compression and alignment
weights $q,a$ and add a flank weight $f$.

$$
q=\mathrm{clamp}(2-2p_o/p_i,0,1),\qquad
a=\frac{1}{1+(16s)^2},\qquad
f=\mathrm{clamp}(4s-1,0,1).
$$

The radial primitive pressure half-slope uses minmod on the
unlimited half-slope and the two one-sided mean differences
multiplied by $b$. The old and new bounds are

$$
b_{\rm focused}=1-\tfrac12 q(1-a),\qquad
b_{\rm oblique}=b_{\rm focused}+\tfrac14 q f-\tfrac18 q a.
$$

For a fully compressed column the axial bound drops from
1 to 7/8. The positive term starts at 30° and reaches 1/4 at 45°.
For $q=0$ both bounds are 1. The new bound stays between 1/2
and 1. To see the upper bound, for $s\leq 1/4$ the gain is zero,
and elsewhere $a\leq1/17$, so $3a/8+f/4<1/2$.

The other slope bounds, angular slope damping, projected mass
flux, HLLC sensor and corner guard are unchanged. The code caches
one pressure bound per column. There is no extra field per cell
or additional neighbor pass. The pressure limiter preserves each
mean. The tests below check admissibility and conservation
numerically without establishing a general positivity proof.

## Reduced screens on MrCharlie

We screened the bounds on an unperturbed, symmetry-constrained
[sector](bow_shock_projected.md#screening) with the original cell
spacing and time step. It retains the inner $\lfloor N/2\rfloor+3$
radial cells. For the preliminary L¹ comparisons we extended the
sector by reflection and filled the omitted upstream region with
the incident state. This sector cannot measure mirror error.
All reported symmetry comparisons use the full perturbed grids.

For focused damping the sector gave a 25³–37³ pressure difference
of 10.11827% at $t=32$. Adding $qf/4$ only to the angular pressure
bound raised it to 10.13186%. Adding it only to the radial bound
lowered it to 9.99049%, but the 37³ standoff range rose to
$5.157\times10^{-12} R$. Increasing the radial gain to $qf/2$
lowered the pressure difference to 9.94925% while raising the
range to $2.575\times10^{-11} R$.

We kept the radial gain $qf/4$ and subtracted $\beta qa$ at the nose.
The selection criterion here was the standoff range on 37³.
The dependence on $\beta$ is nonmonotone.

| $\beta$ | Axial bound at full compression | Range / R, t = 28–32 |
| ---: | ---: | ---: |
| 0 | 1 | 5.157e−12 |
| 1/64 | 63/64 | 3.376e−12 |
| 1/32 | 31/32 | 1.862e−12 |
| 1/16 | 15/16 | 3.015e−12 |
| **1/8** | **7/8** | **5.564e−13** |
| 1/4 | 3/4 | 3.218e−12 |
| 1/2 | 1/2 | 3.816e−12 |

### Alternatives

[Peng, Sun and Wu](https://arxiv.org/abs/2310.04807) apply
modal damping at Runge–Kutta stages. Starting with the radial
gain alone, we increased the sensitivity of the
[angular slope filter](bow_shock_focused.md#the-pressure-transient).
Doubling $z$ reduced the range slightly to $4.666\times10^{-12} R$.
Multiplying $z$ by 16 gave sustained oscillations with range
$2.127\times10^{-3} R$. On the full 49³ grid with seed 12347
the doubled response gave a peak of $1.893\times10^{-11}$ over
$7<t\leq8$. This already exceeds the selective target over the
entire early window. We stopped that trial at $t=8$ and kept
the original filter sensitivity.

[Barter and Darmofal](https://acdl.mit.edu/darmofalpubs/Barter_2007_PDEbased_Artificial_Viscosity.pdf#page=8)
discuss total enthalpy in the design of artificial viscosity.
Adding an angular energy flux proportional to the total enthalpy
jump did not beat the focused range. Using the harmonic mean
trace density and one eighth of the full-state jump coefficient
gave $4.286\times10^{-12} R$ without pressure bound changes.
Combining it with the radial gain alone gave $4.070\times10^{-12} R$.
Tightening just the angular velocity and density bounds toward
1/2 using the column angular weight also missed the target.

[Beccantini et al.](https://doi.org/10.1016/j.jcp.2024.113369)
investigated tangential viscosity for carbuncle control. As a
separate experiment we applied a velocity penalty along the normal
$\mathbf n$ of each **angular** face. It acts across the bow
laterally. We found no direct precedent for tying its coefficient
to the pressure term in the [mass projection](bow_shock_projected.md).
In the [focused flux notation](bow_shock_focused.md#how-the-angular-flux-changes)
we added the following fluxes to the oblique treatment, with jumps
left minus right.

$$
\delta F_m = \eta \tfrac{S}{2}\lambda[C-(\gamma-1)D]
\frac{2\rho_L\rho_R}{\rho_L+\rho_R}
(\Delta\mathbf v\cdot\mathbf n)\mathbf n,\qquad
\delta F_E = \bar{\mathbf v}\cdot\delta F_m .
$$

The densities and the velocity jump here use the traces. The energy
flux uses the arithmetic average of the two cell-mean velocities.
The reduced 37³ ranges for $\eta=1/8,1/4,1/2,1$ were
$1.884\times10^{-13}$, $3.939\times10^{-13}$,
$1.800\times10^{-12}$ and $1.152\times10^{-12}$ in units of $R$.
We therefore tried the strongest of these four on seed 12347.

At $t=7.11224$ the 49³ mirror RMS reached
$1.7924\times10^{-11}$. This is already 6.30 times the
selective target. The reservation expired before $t=8$.
The last recorded time was 7.90816. This partial screen
rules out recovery on this seed, but cannot give a peak for
the entire window. The penalty is absent from the oblique
option and all the full runs.

## Full runs on MrCharlie

We used the body-fitted P1 Mach 20 sphere with $\gamma=5/3$,
SSPRK2, $\Delta t=1/(4N)$ and an initial density perturbation
of amplitude $10^{-6}$. The seed 12345 runs reached $t=32$ on
25³, 37³ and 61³ and $t=40$ on 49³. We repeated 49³ through
$t=16$ for seeds 12346, 12347 and 12348. We matched the initial
mirror RMS for each seed across all three treatments.

The [selective](bow_shock_selective.md) and
[focused](bow_shock_focused.md) controls used the archived
runs from `a3420fc` and `15beed3`. All runs used headers
at `1b83836`, GCC 13.3, OpenMP, native optimization and disabled
floating-point contraction. The measurement build accepts a seed,
samples every step, saves intermediate fields and prints more
digits for the wave errors. We did not measure performance.

We built the standalone driver against the headers at
`d4fd188`. The corner checks exercise full and partial
activation, zero compression, the axial bound and unchanged
bounds for density and velocity. A separate 25³ replay to
$t=32$ checked all eight corners after each of 2,088,492
rescalings. All passed. The smallest thermal fraction at
these corners was 0.00100000000033, just above 0.001.
The final conserved means matched the measurement run
byte for byte.

All seven previous options reproduced the short 25³ controls.
With leak checks disabled, AddressSanitizer and
UndefinedBehaviorSanitizer passed the corner tests and 24
short 11³ runs across the eight options. These covered the
sphere, a limited entropy wave and uniform flow.

The oblique driver SHA-256 is
`030f42b6fd454b1756c5f1e4143bb096c284e1d5865ea9d302519c4519466a6b`.

The replay and primary run matched at all 129 quarter times
for standoff, nose pressure, mirror RMS, minimum thermal fraction,
slope RMS and rescaling count. The same checks passed on the
larger meshes at $t=0$ and 0.25. A rebuild against `29e3b6a`
passed the corner checks and matched the short diagnostics
on all four meshes.

Across the seven full histories the largest absolute relative
mass and energy residuals including boundary fluxes were
1.25e−13 and 8.53e−14 or less. The minimum cell-mean thermal
fraction was 0.004477. Density and pressure were positive in
every primary snapshot. The analysis reproduced all six CSVs
and the plot byte for byte.

## Reproduction

Run this from the repository root in Bash with GCC 13, GNU sed
and Python 3.10 or later. This generates the focused and oblique
runs for the six CSVs. To plot the comparison with the archived
selective results from the checked-in tables, install Matplotlib
and run
`python3 benchmark/bow_shock_primitive.py benchmark/results --oblique`.

~~~sh
set -euo pipefail
repo=$PWD
work=$(mktemp -d)
mkdir -p "$work"/{data,smooth}
git archive 1b83836 include benchmark/bow_shock_sensor.hpp | tar xf - -C "$work"
git show 15beed3:benchmark/bow_shock_dg.cpp > "$work/focused.cpp"
cp benchmark/bow_shock_dg.cpp "$work/oblique.cpp"
cd "$work"
export OMP_NUM_THREADS=6 OMP_PROC_BIND=true OMP_PLACES=threads
flags="-std=gnu++23 -O3 -march=native -DNDEBUG -ffp-contract=off -fopenmp -Iinclude -Ibenchmark"
for method in focused oblique; do
    sed -e '/if ((step + 1) % int(std::lround(0.25/d' \
        -e '/report((step + 1) \* dt, trace);/a\            if (!test \&\& step + 1 == 64 * n) dump(prefix + "_16");\n            if (!test \&\& step + 1 == 128 * n \&\& steps > step+1) dump(prefix + "_32");' \
        -e '/^        std::ofstream out(prefix + ".bin"/i\        dump(prefix);\n    }\n    void dump(std::string const\& prefix) const {' \
        -e 's/std::cout << "n="/std::cout << std::setprecision(16) << "n="/' \
        "$method.cpp" > measure.cpp
    g++-13 $flags measure.cpp -o bow
    ./bow --check-corners
    option=--focused-viscosity
    if test "$method" = oblique; then option=--oblique-viscosity; fi
    for n in 25 37 49 61; do
        end=32
        if test "$n" = 49; then end=40; fi
        p="data/${method}_$n"
        if test "$method" = oblique; then p="${p}_12345"; fi
        ./bow "$n" "$end" 1e-6 "$p" 4 "$option"
    done
done
for mode in wave limited; do
    for n in 25 37 49 61; do
        p="smooth/oblique_${mode}_$n"
        ./bow "$n" .25 .05 "$p" 4 "$mode" "$option" > "$p.log"
    done
done
./bow 11 .25 0 smooth/oblique_uniform 4 wave "$option" > smooth/oblique_uniform.log
for seed in 12346 12347 12348; do
    sed "s/mt19937 rng(12345)/mt19937 rng($seed)/" measure.cpp > repeat.cpp
    g++-13 $flags repeat.cpp -o repeat
    ./repeat 49 16 1e-6 "data/oblique_49_$seed" 4 "$option"
done
python3 "$repo/benchmark/bow_shock_primitive.py" results --oblique --work . --no-plot
~~~
