# Settling of the Mach 20 bow shock

**Both target diagnostics improved on MrCharlie.** The revised P1
run reduced the 61³ axial density excess and the 37³ standoff
range below the [field-bounds control](bow_shock_bounds.md).
All four early 49³ reflection peaks also stayed below that control.
The [previous directional treatment](bow_shock_directional.md)
still gave smaller 49³ peaks and smaller pressure differences
on every adjacent mesh pair.

Use the [standalone driver](bow_shock_dg.cpp) with
`./bow 49 40 1e-6 out 4 --relaxed-viscosity` for the revised
treatment. Keep `--directional-viscosity` when symmetry and pressure
agreement across grids are the priorities. Uniform primitive minmod
remains the default.

## Target measurements

The target for each row is the field-bounds value. All three
methods use the same grid, initial perturbation and diagnostic
on a given row, with seed 12345.


| Diagnostic | Field bounds | Directional | Revised | Reduction from field bounds |
|---|---:|---:|---:|---:|
| 61³ axial density excess at t = 32 | 0.049189% | 0.049550% | 0.045108% | 8.3% |
| 37³ standoff range / R, t = 28–32 | 5.762e−12 | 2.115e−10 | 4.386e−12 | 23.9% |

Relative to the previous directional run, the reductions are
8.96% and 97.93%. Only the primary seed ran through t = 32.

The density diagnostic is the signed percentage by which the
axial cell density exceeds the average of its four angular
neighbors at the radial cell center nearest 1.12 R. The
standoff is the axial half-pressure crossing. We measure its
range over **every step** from t = 28 through 32, including
both endpoints. The [four-unit time intervals](results/bow_shock_relaxation_standoff.csv)
give both range and signed displacement. The interval starting at
t = 0 includes zero standoff before a shock crossing exists.
These diagnostics measure local curvature and temporal variation.
An exact shock solution is unavailable.

## Shock structure at t = 32

Triples show **field bounds / directional / revised**. Width is the
distance between the outermost 10% and 90% pressure crossings.
The [shape diagnostics](bow_shock_dg.md#results-at-16-flow-times)
include angular roughness in the postshock layer, which also
responds to smooth curvature.


| Mesh | Axial excess (%) | Width (cells) | Roughness × 1000 |
| :--- | ---: | ---: | ---: |
| 25³ | -0.13361 / +0.04141 / +0.05378 | 1.4996 / 1.4746 / 1.4719 | 1.0312 / 0.9715 / 0.9849 |
| 37³ | +0.08175 / +0.04145 / +0.05345 | 1.4612 / 1.4349 / 1.4506 | 0.7065 / 0.5976 / 0.6321 |
| 49³ | +0.06117 / +0.04411 / +0.04984 | 1.3923 / 1.3331 / 1.3591 | 0.4435 / 0.3932 / 0.4127 |
| 61³ | +0.04919 / +0.04955 / +0.04511 | 1.4233 / 1.4229 / 1.4349 | 0.2754 / 0.2708 / 0.2839 |

The 25³ roughness and 37³ width remain below field bounds. Both
rose relative to the directional run. On 61³ the smaller axial
excess came with a wider, rougher shock than either control.

The first three numeric columns below give the standoff range
in units of R over t = 28–32. The next column gives the revised
standoff at t = 32. Pressure deficits use the same order as above.

| Mesh | Field | Directional | Revised | Standoff / R | Nose pressure deficit (%) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 25³ | 2.132e−9 | 5.894e−10 | 3.682e−9 | 0.205665 | 9.586 / 9.425 / 9.439 |
| 37³ | 5.762e−12 | 2.115e−10 | 4.386e−12 | 0.203244 | 6.801 / 6.670 / 6.701 |
| 49³ | 1.251e−8 | 8.564e−10 | 1.680e−8 | 0.202230 | 5.288 / 5.227 / 5.209 |
| 61³ | 3.845e−10 | 1.595e−10 | 3.610e−11 | 0.201688 | 4.229 / 4.101 / 4.093 |

Standoff settled faster on 37³ and 61³. The 25³ and 49³ ranges
exceeded both controls. On 49³ the revised range fell to 3.34e−10 R
over t = 36–40. The nose pressure deficit fell with refinement and
remained below the field result on all four grids.

## Reflection symmetry

The [primary data](results/bow_shock_relaxation.csv) use seed 12345.
Each entry is the largest relative density mirror RMS over the
steps in one interval. An end time of 16 means 7 < t ≤ 16, 32
means 16 < t ≤ 32, and 40 means 32 < t ≤ 40. The norm uses both
angular reflections in a 15° cone up to radius 1.35 R. We also
report whole-sector RMS at each snapshot in the CSV.


| Mesh | Through t | Field | Directional | Revised |
| :--- | ---: | ---: | ---: | ---: |
| 25³ | 16 | 1.849e−11 | 4.353e−12 | 3.845e−12 |
| 25³ | 32 | 6.469e−14 | 1.296e−15 | 2.138e−15 |
| 37³ | 16 | 1.437e−11 | 1.165e−12 | 9.712e−12 |
| 37³ | 32 | 1.478e−14 | 2.002e−15 | 4.459e−15 |
| 49³ | 16 | 1.134e−11 | 3.409e−12 | 1.067e−11 |
| 49³ | 32 | 2.078e−14 | 2.965e−15 | 2.286e−14 |
| 49³ | 40 | 2.721e−14 | 2.505e−15 | 2.174e−15 |
| 61³ | 16 | 6.329e−11 | 2.444e−11 | 5.219e−11 |
| 61³ | 32 | 5.902e−14 | 5.214e−15 | 9.988e−15 |

The early peak stayed below field bounds on all four primary runs.
On 49³ the t = 16–32 peak slightly exceeded the field value on
the first step after t = 16. The t = 32–40 peak beat both controls.
On 61³ the revised RMS at t = 8.65164 was 7.36e−12, up from
1.93e−12 with directional viscosity. At t = 26.25 it was 3.34e−15,
up from 2.75e−15. The late spike did not return.

The [additional starts](results/bow_shock_relaxation_seeds.csv)
cover 7 < t ≤ 16.

| Mesh | Seed | Field | Directional | Revised |
| :--- | ---: | ---: | ---: | ---: |
| 25³ | 12346 | 8.170e−12 | 2.610e−12 | 2.056e−12 |
| 37³ | 12346 | 1.044e−11 | 3.278e−12 | 1.234e−11 |
| 49³ | 12346 | 4.917e−11 | 5.708e−12 | 4.586e−11 |
| 49³ | 12347 | 2.679e−11 | 4.107e−12 | 1.338e−11 |
| 49³ | 12348 | 1.593e−11 | 2.482e−12 | 6.340e−12 |
| 61³ | 12346 | 4.653e−11 | 2.653e−11 | 5.564e−11 |

On 49³ all four peaks exceeded the directional result. Seeds
12345 and 12347 also exceeded the [best earlier result](bow_shock_directional.md)
among conserved, uniform primitive and field bounds. The 37³
and 61³ repeats exceeded the field result as well.

![Density mirror RMS for the previous and revised directional methods on four grids](results/bow_shock_relaxation.png)

The [plotted samples](results/bow_shock_relaxation_history.csv)
include each method's peak in every interval.

## Refinement

Entries show **uniform primitive / field bounds / directional /
revised**. The [new comparisons](results/bow_shock_relaxation_l1.csv)
use the [common spherical partition](bow_shock_meshes.md#reading-the-convergence-measures)
of each adjacent pair. We integrate the absolute differences of
cell means with spherical volume weights and divide by the
integral of the finer field. The [uniform](results/bow_shock_primitive_l1.csv),
[field](results/bow_shock_bounds_l1.csv) and
[directional](results/bow_shock_directional_l1.csv) controls use
the same definition. These are measures of consistency under
refinement. The refinement ratio varies, and we have no exact
solution for the shock.


| t | Pair | Density L¹ (%) | Pressure L¹ (%) |
| :--- | ---: | ---: | ---: |
| 16 | 25³ → 37³ | 2.4526 / 2.5305 / 2.4176 / 2.4160 | 10.1760 / 10.1617 / 10.0472 / 10.2066 |
| 16 | 37³ → 49³ | 1.5974 / 1.6784 / 1.5888 / 1.5914 | 6.7355 / 6.8363 / 6.6969 / 6.8228 |
| 16 | 49³ → 61³ | 1.2530 / 1.2947 / 1.2107 / 1.2502 | 5.2881 / 5.3076 / 5.1251 / 5.3246 |
| 32 | 25³ → 37³ | 2.4526 / 2.5301 / 2.4177 / 2.4159 | 10.1758 / 10.1610 / 10.0473 / 10.2071 |
| 32 | 37³ → 49³ | 1.5974 / 1.6780 / 1.5888 / 1.5913 | 6.7344 / 6.8350 / 6.6967 / 6.8218 |
| 32 | 49³ → 61³ | 1.2530 / 1.2951 / 1.2107 / 1.2505 | 5.2883 / 5.3095 / 5.1252 / 5.3256 |

Density and pressure differences decreased with refinement at both
times. For density the revised run still beat uniform primitive
and field bounds on every pair. It improved on directional viscosity
only for 25³–37³. Pressure differences rose on all three pairs
relative to both directional viscosity and uniform primitive.

On the [smooth entropy wave](results/bow_shock_relaxation_waves.csv),
density L¹ orders were 1.61, 1.74 and 1.84 with limiting and 2.05,
2.04 and 2.03 without. The largest change in L¹ error from the
directional control was 1.91e−17. The 11³ uniform state had a maximum
density error of 4.56e−15 or less. No wave needed rescaling.

## What changed

The [earlier directional calculation](bow_shock_directional.md)
had a small steady drift on 37³. The axial standoff moved from
0.203623683728569 R at t = 28 to 0.203623683940104 R at t = 32.
The late density mirror RMS was already 2.00e−15. We therefore
measured how the shock settled separately from how closely the
reflected density fields agreed.

[Venkatakrishnan](https://ntrs.nasa.gov/citations/19930040944)
examines how limiting affects convergence toward steady flow.
[Simon and Mandal](https://arxiv.org/abs/1803.04954) use pressure
sensing to control HLLC dissipation. We varied the limiter and the
face correction separately. We found no published prescription
for this particular angle dependence or velocity split.
The coefficients are empirical.

Use the original [pressure and orientation weights](bow_shock_directional.md#pressure-and-orientation).
For inner and outer column pressures $p_i$ and $p_o$, and axial
component $n_x$ of the unit radial normal, set

$$
s = 1-n_x^2,\quad q=\operatorname{clamp}(2-2p_o/p_i,0,1),
\quad A=1/(1+256s^2),\quad a=qn_x^4,\quad w=1-q(1-A).
$$

Let $B=\operatorname{clamp}(3-4s,0,1)$. It equals one within
45° of the nose and zero beyond 60°. The transverse fraction of
the incident kinetic energy, $s$, sets the transition.

In every coordinate direction, limit the half-cell variations of
the two transverse velocities, the axial velocity and the density
with these respective minmod coefficients.

$$
\begin{aligned}
\beta_\perp &= 1/2 + [w+(1-w)B]/6 + wa/48,\\
\beta_x &= 1/2 + [w+3(1-w)B/4]/6 + wa/48,\\
\beta_\rho &= 1/2 + w(1-a/2)/16 .
\end{aligned}
$$

At the compressed nose the velocity coefficients decrease from
17/24 to 11/16 and the density coefficient increases from 1/2 to
17/32. The pressure and tracer bounds, corner rescaling and HLLC
solver are unchanged.

For the [same conservative flux correction](bow_shock_directional.md#flux-correction),
use the coefficients

$$
D_r=qs(1-B)/2,\qquad
d=(3/4)a[n_x^6+(1-n_x^6)(1-B)],\qquad
D_{\rm angular}=\max(d_L,d_R).
$$

The radial correction now vanishes inside the 45° cone and doubles
relative to the previous method beyond 60°. Angular damping falls
off faster away from the axis inside the cone and returns to its
previous weight beyond 60°. The two extra doubles per radial column
store $B$ and $d$. The calculation assumes each entire column
is locally available.

The coefficients do not depend on resolution, seed, elapsed time,
reflection error or standoff. At constant pressure, $q=0$ and both
corrections vanish. The field bounds then apply.

## Screening the changes

The table gives measured standoff ranges from t = 28 through 32
on 37³, seed 12345, in units of R. These tests all used the same
timestep on MrCharlie. The first two rows are archived controls.

| Treatment | Range / R |
|---|---:|
| Field bounds | 5.762e−12 |
| Directional | 2.115e−10 |
| Directional with half its angular viscosity | 6.03e−10 |
| Directional without radial viscosity | 6.14e−10 |
| Directional with an enthalpy correction | 1.77e−10 |
| Wider velocity bound throughout, radial coefficient 1/8 | 1.923e−11 |
| Angular factor proportional to the tenth power of the axial normal | 2.712e−12 |
| Additional angular damping near the axis, same bounds on all velocities | 3.053e−12 |
| Additional angular damping, different axial and transverse bounds | 5.258e−12 |
| Revised treatment | 4.386e−12 |

- For the [enthalpy experiment](https://acdl.mit.edu/darmofalpubs/Barter_2007_PDEbased_Artificial_Viscosity.pdf#page=8)
  we replaced the energy density jump in the added viscosity with
  the jump of energy density plus pressure. For equal specific
  total enthalpy on both sides, the added energy flux then equals
  that enthalpy times the added mass flux.
- The wider velocity bound was $2/3+wa/32$ at all angles, with
  density coefficient $1/2+w(1-3a/4)/16$. Removing radial viscosity
  from this variant gave a 37³–49³ density difference of 1.616%
  at t = 9. The [earlier band
  integrals](bow_shock_directional.md#how-the-trials-narrowed-the-choice)
  identified 45–60° as an important contributor to that pair.
  This motivated concentrating the radial correction on the flanks.
- With $d=3qn_x^{10}/4$, the revised radial coefficient, the
  previous density bound and $\beta_\perp$ for all three velocity
  components, standoff settled faster. But the early 49³ mirror peak
  reached 1.239e−11 by t = 9 on seed 12345.
- We tried replacing $3/4$ by $3/4+3A/8$ in the revised angular
  coefficient and halving the revised radial coefficient, retaining
  the previous density bound. With the same velocity limits that
  gave 1.157e−11 through t = 16. Splitting velocity as above
  reduced it to 1.054e−11 but raised the 61³ axial excess to
  0.05231% at t = 32. The revised run relaxed the density limit,
  removed that extra axial damping and restored the larger radial
  coefficient on the flanks.

The screens include shorter and interrupted trials. We report
values only for completed intervals. The main tables use complete
runs of the revised treatment.

## Controls and checks

The [P1 sphere benchmark](bow_shock_dg.md) uses Mach 20, γ = 5/3,
SSPRK2 and Δt = 1/(4N). On MrCharlie we ran the standalone driver
with GCC 13 and OpenMP on a shared host. We did not compare speed.
We used the same headers at `1b83836` as the archived controls.
The field, directional and uniform primitive drivers were
`54209dd`, `0f92646` and `70473cb`, respectively. No application
solver, equilibrium or AMR test changed.

Seed 12345 ran to t = 32 on all four grids, continuing to t = 40
on 49³. Seed 12346 ran to t = 16 on all grids, with two additional
49³ starts through t = 16. The initial density had a uniform
MT19937 perturbation bounded by 10⁻⁶. Initial mirror RMS agreed
between the methods for each matching mesh and seed. Different
meshes sample different spatial realizations. All four 49³ starts
have been examined in earlier studies, so there is no independent
holdout sample.

The runs used an instrumented driver with adjustable coefficients.
The [fixed implementation](bow_shock_dg.cpp) with headers at
`210d90c` reproduced the 25³ final field byte for byte. At all
129 quarter-time samples the two drivers agreed on nose pressure,
standoff, mirror and slope RMS, minimum thermal fraction and
cumulative rescaling count. These checks also passed through
t = 0.25 on the other meshes. Default, field-bound and prior
directional checks on 25³ matched their respective controls
through t = 0.25. The two global budget reductions may differ
in their last bits across thread counts.

All eight corners passed after each of the 1,302,496 rescalings
on the 25³ primary run. The smallest thermal fraction among those
corners was 0.00100000000036. AddressSanitizer and UndefinedBehaviorSanitizer
passed the embedded checks and short 11³ bow, limited-wave and
uniform runs for default, field and revised modes with leak
detection disabled. These results do not establish a general
positivity or stability bound.

Across primary runs and repeats the smallest stage-mean thermal
fraction was 0.00447984. Relative mass and energy residuals after
accounting for boundary fluxes stayed below 6.94e−14 and 7.45e−14.
The proportion of cell stages rescaled by t = 32 increased on all
four meshes relative to directional viscosity, from 0.79% to 1.30%
on 25³ and from 0.38% to 0.60% on 61³.

## Reproduction

At the repository root use Bash, GNU sed, GCC 13 with OpenMP,
and Python 3. Both drivers use the same historical headers. The
measurement copies save every step, the cell means at the ends
of the comparison intervals and extra digits for the wave errors.
To regenerate the plot from the committed tables, run
`python3 benchmark/bow_shock_primitive.py benchmark/results --relaxation`
with Matplotlib available.
The tested revised driver has SHA-256
`b3975f098513cd2f31985535654db3bede4048f8293330d49ec9886e6c2d8b67`.

~~~sh
set -euo pipefail
repo=$PWD
work=$(mktemp -d)
mkdir -p "$work"/{data,smooth}
git archive 1b83836 include benchmark/bow_shock_sensor.hpp | tar xf - -C "$work"
git show 0f92646:benchmark/bow_shock_dg.cpp > "$work/directional.cpp"
git show f7edc3a:benchmark/bow_shock_dg.cpp > "$work/relaxation.cpp"
cd "$work"
export OMP_NUM_THREADS=6 OMP_PROC_BIND=true OMP_PLACES=threads
flags="-std=gnu++23 -O3 -march=native -DNDEBUG -ffp-contract=off -fopenmp -Iinclude -Ibenchmark"
for method in directional relaxation; do
    sed -e '/if ((step + 1) % int(std::lround(0.25/d' \
        -e '/report((step + 1) \* dt, trace);/a\            if (!test \&\& step + 1 == 64 * n) dump(prefix + "_16");\n            if (!test \&\& step + 1 == 128 * n \&\& steps > step+1) dump(prefix + "_32");' \
        -e '/^        std::ofstream out(prefix + ".bin"/i\        dump(prefix);\n    }\n    void dump(std::string const\& prefix) const {' \
        -e 's/std::cout << "n="/std::cout << std::setprecision(16) << "n="/' \
        "$method.cpp" > measure.cpp
    g++-13 $flags measure.cpp -o bow
    ./bow --check-corners
    option=--directional-viscosity
    if test "$method" = relaxation; then option=--relaxed-viscosity; fi
    for n in 25 37 49 61; do
        end=32
        if test "$n" = 49; then end=40; fi
        p="data/${method}_$n"
        if test "$method" = relaxation; then p="${p}_12345"; fi
        ./bow "$n" "$end" 1e-6 "$p" 4 "$option"
    done
done
for mode in wave limited; do
    for n in 25 37 49 61; do
        p="smooth/relaxation_${mode}_$n"
        ./bow "$n" .25 .05 "$p" 4 "$mode" --relaxed-viscosity > "$p.log"
    done
done
./bow 11 .25 0 smooth/relaxation_uniform 4 wave --relaxed-viscosity > smooth/relaxation_uniform.log
for seed in 12346 12347 12348; do
    sed "s/mt19937 rng(12345)/mt19937 rng($seed)/" measure.cpp > repeat.cpp
    g++-13 $flags repeat.cpp -o repeat
    for n in 25 37 49 61; do
        if test "$seed" = 12346 || test "$n" = 49; then
            ./repeat "$n" 16 1e-6 "data/relaxation_${n}_$seed" 4 --relaxed-viscosity
        fi
    done
done
python3 "$repo/benchmark/bow_shock_primitive.py" results --relaxation --work . --no-plot
~~~
