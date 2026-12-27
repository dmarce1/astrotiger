# Projecting the angular mass flux on the Mach 20 sphere

**Both settling targets recovered, with a loss of early symmetry.**
On MrCharlie the projection reduced the 61³ axial density excess to
0.02329% and the 37³ standoff range to 3.641e−12 R. These are
48% and 17% below the [relaxed targets](bow_shock_relaxation.md).
All four 49³ seeds had larger early mirror errors than selective.
The pressure differences on all three grid pairs still decreased
under refinement, retaining 52–61% of the gain from relaxed to
[selective viscosity](bow_shock_selective.md) at t = 32.

The [standalone driver](bow_shock_dg.cpp) exposes the experiment as
`--projected-viscosity`. Use it to study the two settling measures.
For early 49³ symmetry and pressure agreement, retain
`--selective-viscosity`. Uniform primitive minmod remains the default.
This experiment does not change the application.

![Bow shock diagnostics relative to the selective and relaxed targets](results/bow_shock_projected.png)

## What counts as recovery

The [relaxed treatment](bow_shock_relaxation.md) sets two targets
on seed 12345. They measure different properties of the bow shock.

* The 61³ density at the axial cell nearest 1.12 R exceeded the
  mean of its four angular neighbors by 0.045108% at t = 32.
* On 37³ the range of the half-pressure crossing over every step
  from t = 28 through 32 was 4.386e−12 R, including both endpoints.

The [selective treatment](bow_shock_selective.md) sets targets
for the early relative density mirror RMS on 49³. We check each of
the four seeds separately. Each value is the maximum over every step
with 7 < t ≤ 16, inside a 15° cone out to 1.35 R, using both angular
reflections. The pressure targets are the three adjacent-grid
relative L¹ differences at t = 32. We also check the pairs at
t = 16 and compare late reflection peaks.

An improvement in one diagnostic cannot compensate for a regression
in another. None of these four starts is an independent holdout.
A smooth bow shock can have physical curvature on the axis, and the
axial density excess contains that curvature. A very small standoff
range can also coincide with a turning point in the motion.

## Shape and settling at t = 32

Entries separated by slashes are **relaxed / selective / projected**
throughout. The [standoff series](results/bow_shock_projected_standoff.csv)
includes the signed drift and the full range over each interval.

| Mesh | Axial excess (%) | Standoff range / R | Projected standoff / R |
| :--- | ---: | ---: | ---: |
| 25³ | 0.053776 / 0.061095 / 0.004963 | 3.682e−9 / 1.779e−9 / 6.314e−10 | 0.205766 |
| 37³ | 0.053447 / 0.056024 / 0.024887 | 4.386e−12 / 3.097e−11 / 3.641e−12 | 0.203349 |
| 49³ | 0.049837 / 0.057929 / 0.033429 | 1.68e−8 / 4.529e−9 / 5.686e−9 | 0.202267 |
| 61³ | 0.045108 / 0.054326 / 0.023290 | 3.61e−11 / 1.373e−10 / 3.331e−11 | 0.201840 |

On 61³ the excess fell 57% from selective. On 37³ the standoff
range fell 88%. A smaller range measures steadiness. It does not
establish positional accuracy. For example, the 37³ crossing settled at 0.203349 R
instead of 0.203074 R. The half-pressure crossing moved outward
on every mesh.

The projected 37³ standoff had a signed drift of just
1.31e−13 R over t = 28–32, so the range is more informative
than the change in endpoints. In the preceding interval,
t = 24–28, its range was 1.849e−10 R, between the relaxed
1.649e−10 R and selective 5.922e−10 R. The improvement over
relaxed depends on the observation window.

Width is the 10–90% axial pressure rise. Roughness measures angular
second differences behind the shock and includes smooth curvature.
See the [measurement definitions](bow_shock_dg.md#results-at-16-flow-times).

| Mesh | Width (cells) | Roughness × 1000 | Nose pressure deficit (%) |
| :--- | ---: | ---: | ---: |
| 25³ | 1.4719 / 1.4653 / 1.4741 | 0.9849 / 0.9383 / 1.0177 | 9.439 / 9.119 / 9.440 |
| 37³ | 1.4506 / 1.4257 / 1.4560 | 0.6321 / 0.5928 / 0.5930 | 6.701 / 6.310 / 6.729 |
| 49³ | 1.3591 / 1.3549 / 1.3592 | 0.4127 / 0.3945 / 0.3931 | 5.209 / 4.793 / 5.189 |
| 61³ | 1.4349 / 1.4197 / 1.4365 | 0.2839 / 0.2797 / 0.2597 | 4.093 / 3.754 / 4.192 |

Compared with selective, all four shocks widened and the nose
pressure deficit increased on every mesh. The increase in width
was largest on 37³, about 0.030 cells. On 25³ the roughness rose
8.5%, while on 61³ it fell about 7%. Smaller axial excess did
not consistently predict smoother profiles.

## Early 49³ symmetry

Compare seed 12345 from the [primary runs](results/bow_shock_projected.csv)
and seeds 12346–12348 from the [repeats](results/bow_shock_projected_seeds.csv).
A positive change means a larger peak in the same time interval.

| Seed | Relaxed | Selective | Projected | vs. selective | vs. relaxed |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 12345 | 1.067e−11 | 3.456e−12 | 1.274e−11 | +268.54% | +19.31% |
| 12346 | 4.586e−11 | 1.339e−11 | 4.015e−11 | +199.94% | -12.46% |
| 12347 | 1.338e−11 | 2.844e−12 | 2.377e−11 | +736.01% | +77.72% |
| 12348 | 6.34e−12 | 3.244e−12 | 8.966e−12 | +176.35% | +41.42% |

No seed retained the selective improvement. Relative to the relaxed
control, only seed 12346 improved. On 12347 the peak grew by a
factor of 8.36 relative to selective. The maxima occur close to
the start of the measurement interval. We retained its original
lower bound for every treatment.

## Agreement under refinement

The [L¹ data](results/bow_shock_projected_l1.csv) include the same-grid
changes as well as these adjacent-grid differences.

| t | Grids | Density L¹ (%) | Pressure L¹ (%) | Pressure vs. selective |
| :--- | ---: | ---: | ---: | ---: |
| 16 | 25³ → 37³ | 2.4160 / 2.3713 / 2.4030 | 10.2066 / 10.0452 / 10.1238 | +0.78% |
| 16 | 37³ → 49³ | 1.5914 / 1.5821 / 1.5918 | 6.8228 / 6.7597 / 6.7841 | +0.36% |
| 16 | 49³ → 61³ | 1.2502 / 1.2238 / 1.2423 | 5.3246 / 5.1884 / 5.2490 | +1.17% |
| 32 | 25³ → 37³ | 2.4159 / 2.3714 / 2.4027 | 10.2071 / 10.0457 / 10.1235 | +0.77% |
| 32 | 37³ → 49³ | 1.5913 / 1.5820 / 1.5918 | 6.8218 / 6.7592 / 6.7837 | +0.36% |
| 32 | 49³ → 61³ | 1.2505 / 1.2239 / 1.2423 | 5.3256 / 5.1891 / 5.2495 | +1.16% |

Both fields show decreasing differences as the grids get finer.
At both times all six pressure comparisons lie between relaxed
and selective. At t = 32 the fraction of the selective improvement
retained is 52%, 61% and 56%, respectively, computed as
(relaxed − projected) / (relaxed − selective). The projected
density differences are larger than selective on all three pairs.
The middle pair also slightly exceeds relaxed. These are
volume-weighted differences on the common partition, normalized
by the finer grid's integral. We have no exact sphere flow, and
the grid ratios vary, so we report differences between meshes.
We do not assign a formal convergence order to the shock.

The [smooth entropy wave](results/bow_shock_projected_waves.csv)
has an exact solution. With limiting, the density L¹ orders at
t = 0.25 were 1.61, 1.74 and 1.84. Without limiting they were
2.05, 2.04 and 2.03. At the recorded precision all density L¹
and maximum errors matched selective. No wave needed rescaling.
The 11³ uniform flow had a maximum error of 4.55e−15.

### Where pressure agreement changed

Following the [angular partition of the selective study](bow_shock_selective.md#where-pressure-agreement-changed),
assign each patch of the common partition to the polar angle of
its tangential midpoint. Each band contributes a share of the
whole-sector relative L¹ difference, using the entire fine-grid
pressure integral as denominator. Values below are **projected
minus selective** in percentage points at t = 32.

| Pair | 0°–20° | 20°–30° | 30°–45° | 45°–60° | Beyond 60° | Total |
|---|---:|---:|---:|---:|---:|---:|
| 25³ → 37³ | +0.00344 | +0.05768 | −0.02353 | +0.03808 | +0.00211 | +0.07777 |
| 37³ → 49³ | +0.00823 | +0.00636 | +0.02441 | −0.01287 | −0.00161 | +0.02450 |
| 49³ → 61³ | +0.00585 | +0.00198 | +0.03755 | +0.01254 | +0.00249 | +0.06040 |

The coarsest pair lost the most agreement in the 20°–30° band.
On the finest pair the 30°–60° band accounted for 83% of the
increase. A smaller axial excess can coexist with larger pressure
differences on the flanks. The last digit can differ from the
total because of rounding.

## Reflection peaks on all grids

Each entry gives the maximum on seed 12345 in the interval ending
at the listed time. The intervals are 7 < t ≤ 16, 16 < t ≤ 32 and
32 < t ≤ 40. The [sampled history](results/bow_shock_projected_history.csv)
includes quarter times and every selective and projected peak.

| Mesh | Through t | Relaxed | Selective | Projected |
| :--- | ---: | ---: | ---: | ---: |
| 25³ | 16 | 3.845e−12 | 2.909e−12 | 4.335e−12 |
| 25³ | 32 | 2.138e−15 | 7.774e−16 | 4.045e−15 |
| 37³ | 16 | 9.712e−12 | 1.619e−12 | 5.654e−12 |
| 37³ | 32 | 4.459e−15 | 1.381e−15 | 4.129e−15 |
| 49³ | 16 | 1.067e−11 | 3.456e−12 | 1.274e−11 |
| 49³ | 32 | 2.286e−14 | 3.017e−15 | 1.105e−14 |
| 49³ | 40 | 2.174e−15 | 1.137e−15 | 8.858e−15 |
| 61³ | 16 | 5.219e−11 | 1.286e−11 | 3.122e−11 |
| 61³ | 32 | 9.988e−15 | 3.923e−15 | 1.15e−14 |

The absolute late peaks remained small, but all increased relative
to selective. On 61³ the mirror RMS was 3.2511e−12 at t = 8.65164
and 4.4281e−15 at t = 26.25. The largest value after t = 16
was 1.1504e−14 at t = 17.5205. The old isolated spike at
t = 26.25 did not recur.

## Why inspect the pressure contribution?

For a perfect gas at [fixed entropy](https://www.grc.nasa.gov/www/k-12/airplane/isentrop.html)
the density ratio is $(p_a/\bar p)^{1/\gamma}$. Here $a$ denotes
the axial cell and the bars denote arithmetic means over the four
angular neighbors. We use the density excess predicted from that
pressure ratio as a diagnostic. Subtracting it from the measured
excess leaves the contribution from departures from this relation,
including entropy variations and the effect of averaging.

| 61³ at t = 32 | Measured excess (%) | From pressure (%) | Remainder (percentage points) |
|---|---:|---:|---:|
| Relaxed | 0.045108 | 0.070450 | −0.025342 |
| Selective | 0.054326 | 0.090494 | −0.036168 |
| Projected | 0.023290 | 0.062582 | −0.039291 |

From relaxed to selective the pressure contribution increased by
0.02004 percentage points while the measured excess increased by
only 0.00922. The remainder offset part of the change. These
measurements alone cannot identify the responsible flux.

With projection the pressure contribution fell by 0.02791
percentage points from selective. This accounts for roughly 90%
of the 0.03104 percentage point reduction in measured excess.

## What changes on angular faces

[Simon and Mandal, Eq. 14](https://arxiv.org/pdf/1806.03187#page=5)
write the contact strength using the density and pressure jumps.
At a common state the combination
$\Delta\rho-\Delta p/c^2$ is proportional to a linearized entropy
jump, with sound speed $c$ and jumps taken left minus right.
This is a diagnostic of the Euler variables. The driver also
evolves a separate entropy tracer.

We retain the [selective treatment](bow_shock_selective.md#selective-correction-in-the-full-comparison)
except for how it computes the extra mass flux. On an interior
angular face take the two adjacent cell means to set the signal
speed $S^2=\max_i(c_i^2+|v_i|^2)$. Each column has pressure switch
$q=\operatorname{clamp}(2-2p_{\rm outer}/p_{\rm inner},0,1)$ and
axial normal component $n_x$. Take independent face maxima of the
[relaxed angular coefficient](bow_shock_relaxation.md#what-changed)
$D_i$ and the selective mass coefficient $C_i=3q n_x^2/2$
to obtain $D$ and $C$.

Hold those coefficients fixed and linearize about equal traces and
means, using pressure from total energy. Suppress the common $S/2$.
The base diffusion gives $D\Delta\rho$ for density. For pressure
it gives $D\Delta p$ plus $(\gamma-1)D\Delta p$ from the
[enthalpy correction of Barter and Darmofal](https://acdl.mit.edu/darmofalpubs/Barter_2007_PDEbased_Artificial_Viscosity.pdf#page=8).
The extra mass diffusion $C\Delta\rho$ makes no direct contribution
to either mean's thermal energy rate. The linearized diffusive flux
for the contact strength is therefore

$$
(D+C)(\Delta\rho-\Delta p/c^2)
    + [C-(\gamma-1)D]\Delta p/c^2 .
$$

Even an isentropic pressure perturbation can drive the second term.
Remove a fraction $\lambda$ of it by using this extra mass flux
at each angular face quadrature point, with reconstructed pressures
and densities and the common speed factor restored.

$$
J=\frac{S}{2}\left(C\Delta\rho -
\lambda[C-(\gamma-1)D]\frac{\Delta p}{\bar c^2}\right),\qquad
\bar c^2=\frac{\gamma(p_L+p_R)}{\rho_L+\rho_R},\qquad
\lambda=\frac{D}{3/4}.
$$

At full weight this cancels the pressure contribution to the
linearized contact mode. At equal pressure the extra mass flux
is unchanged. The taper reuses the normalized angular viscosity
and is strongest near the compressed nose. It needs no new stored
field. Neither the resolution, the seed nor elapsed time enters it.

Use the same $J$ for the shared momentum flux
$(v_L+v_R)J/2$ and energy flux $(v_L\cdot v_R)J/2$, with the
**cell-mean** velocities. Keep the separate $SD\Delta p/2$ energy
term. The [mean thermal energy identity](bow_shock_selective.md#angular-mass-diffusion)
holds for any $J$. The additional mass term does not change the
tracer flux. HLLC, the radial fluxes, the slope bounds and the
corner guard stay the same as in the selective treatment.

We found no published prescription combining this projection
and angular taper with the enthalpy correction. We chose the
taper empirically. The linearization gives no guarantee of
entropy stability or positivity at a strong shock.

## Screening

We used an inexpensive symmetry-reduced sector to screen candidates
for the two settling measurements. We evolved the triangular region
between a reflection plane and the diagonal of the angular grid,
including the rows centered on both planes. Ghost values came from
reflecting or exchanging angular coordinates, modal slopes and
momentum components. We retained the original angular spacing,
radial spacing and time step, set the perturbation to zero and kept
the first $(N+5)/2$ radial layers. The shifted inflow boundary and
the symmetry constraint can change the answer. We checked this
approximation against the earlier controls.

Only the full, perturbed three-dimensional runs enter the comparison.
They evolve all angular columns independently using the unmodified
sector boundaries.

On 37³ the reduced sector gave ranges of 4.3862e−12 and
3.0974e−11 R for relaxed and selective, compared with
4.3860e−12 and 3.0974e−11 R on the full grids. At t = 32
the two estimates of standoff for each treatment agreed to
better than 1e−12 R.

| Screen on 37³ | Range over t = 28–32 / R |
|---|---:|
| Selective | 3.0974e−11 |
| Constant projection, λ = 1 | 1.0277e−9 |
| Constant projection, λ = 1/2 | 3.4298e−11 |
| Constant projection, λ = 3/8 | 4.0016e−11 |
| Constant projection, λ = 1/4 | 1.6102e−11 |
| Half of the tapered projection | 2.7545e−11 |
| Full tapered projection | 3.6403e−12 |

The angular dependence mattered more than the choice of a single
constant. We also tried three alternatives to pressure projection.

* Multiplying the extra mass flux by the smaller side's
  $\max(0,(1-M^2)/(1+M^2))$ using cell-mean Mach numbers gave
  1.5600e−11 R. This reduces contact diffusion in fast flow.
* The [tangential viscosity analysis of Beccantini et al.](https://doi.org/10.1016/j.jcp.2024.113369)
  motivated a separate velocity correction. We diffused streamwise
  momentum jumps after subtracting the arithmetic mean velocity times
  the density jump, and included the associated work at that velocity.
  With the same coefficient as the base angular viscosity the range
  was 2.9331e−11 R.
* We also tried [heat conduction](https://www.sciencedirect.com/science/article/pii/S0021999113005305)
  on radial faces in the subsonic layer. A penalty on the temperature
  jump scaled by the harmonic mean density gave 2.9316e−11 R.

These are screening results only. In particular the symmetry constraint
eliminates the very modes used for the reflection test.

## Testing where the correction matters

[Simon and Mandal](https://arxiv.org/abs/1803.04954) use a
multidimensional pressure sensor to control HLLC antidiffusion.
We used the benchmark's existing transverse shock flag to split
the projection into two parts. The flag tests the neighboring
pressure ratios against √2 and requires compression on the local
acoustic scale. In both trials the selective viscosity remained
active everywhere it was before. Only λ changed.

On the reduced 37³ grid, projecting at flagged angular faces alone
gave a range of 3.7808e−12 R. Projecting only at the remaining
angular faces gave 2.7236e−11 R. This suggests that the change near
the shock accounts for most of the settling improvement.

On the full perturbed 49³ grid the flagged-only version reached
1.3113e−11 at t = 7.12245 on seed 12345, already above the selective
target of 3.4558e−12 for the whole early interval. We ended this
screen at t = 8 and kept the simpler continuous taper in the
four-mesh study.

## Runs and checks

All measurements used the [standalone body-fitted P1 benchmark](bow_shock_dg.md)
on MrCharlie with GCC 13.3, OpenMP and floating-point contraction
disabled. The Mach 20 runs used γ = 5/3, SSPRK2 and Δt = 1/(4N).
We used the same MT19937 perturbations of amplitude 10⁻⁶ for each
treatment. Seed 12345 ran through t = 32 on 25³, 37³ and 61³ and
t = 40 on 49³. Seeds 12346–12348 ran through t = 16 on 49³.
All peaks and ranges use every step. Timings on the shared machine
have no role in this comparison.

We used the archived relaxed (`f7edc3a`) and selective (`a3420fc`)
studies and compiled against the same headers at `1b83836`.
The selective control uses its [original sweep evaluation order](bow_shock_selective.md#controls-and-checks).
The projection uses the angular weight directly. We instrumented
the projected driver to accept a seed, report every step, save
intermediate fields and print wave errors at higher precision.
The final source adds a partial-weight test to `--check-corners`.

We also built the final driver with the same eleven
header dependencies as `de832a8`.
The projection checks cover full weight, partial weight and
exchange of the two states. All eight corners passed after each
of 1,308,568 rescalings in an instrumented 25³ replay through
t = 32. Its final cell means matched the study byte for byte.
The standoff, nose pressure, mirror and slope RMS, minimum thermal
fraction and rescaling counts matched at all 129 quarter times.
We checked these diagnostics on the three larger grids at t = 0
and 0.25 only. Mass and energy reductions can change in the last
bits with thread count.

The five earlier options each matched their own short 25³ control.
AddressSanitizer and UndefinedBehaviorSanitizer with leak checks
disabled passed the corner tests and 18 short 11³ runs covering
all six options on the sphere, a limited entropy wave and a uniform
flow. We checked both measurement recipes against the 25³ traces
through t = 0.25.

Across all seven sphere histories, the largest absolute relative
residuals including boundary fluxes were 7.93e−14 for mass and
8.68e−14 for total energy. The minimum cell-mean thermal fraction
was 0.0044794. All primary snapshots had positive density and pressure.

## Reproduction

Run this in Bash at the repository root with GNU sed, GCC 13
and Python 3.10 or later. It writes to a new temporary directory.
To redraw the comparison from the archived data use
`python3 benchmark/bow_shock_primitive.py benchmark/results --projected`
with Matplotlib. The final driver has SHA-256
`67ebb9381d60898ef77aa49c37b79a5519981a4abcd0a731ce7fbefaa8e097f1`.

~~~sh
set -euo pipefail
repo=$PWD
work=$(mktemp -d)
mkdir -p "$work"/{data,smooth}
git archive 1b83836 include benchmark/bow_shock_sensor.hpp | tar xf - -C "$work"
# Match the evaluation order of the archived selective control.
git show a3420fc:benchmark/bow_shock_dg.cpp |
    sed 's/0.75 \* angular \* blend/0.75 * angular * (1. - (1. - blend))/' > "$work/selective.cpp"
git show 8925089:benchmark/bow_shock_dg.cpp > "$work/projected.cpp"
cd "$work"
export OMP_NUM_THREADS=6 OMP_PROC_BIND=true OMP_PLACES=threads
flags="-std=gnu++23 -O3 -march=native -DNDEBUG -ffp-contract=off -fopenmp -Iinclude -Ibenchmark"
for method in selective projected; do
    sed -e '/if ((step + 1) % int(std::lround(0.25/d' \
        -e '/report((step + 1) \* dt, trace);/a\            if (!test \&\& step + 1 == 64 * n) dump(prefix + "_16");\n            if (!test \&\& step + 1 == 128 * n \&\& steps > step+1) dump(prefix + "_32");' \
        -e '/^        std::ofstream out(prefix + ".bin"/i\        dump(prefix);\n    }\n    void dump(std::string const\& prefix) const {' \
        -e 's/std::cout << "n="/std::cout << std::setprecision(16) << "n="/' \
        "$method.cpp" > measure.cpp
    g++-13 $flags measure.cpp -o bow
    ./bow --check-corners
    option=--selective-viscosity
    if test "$method" = projected; then option=--projected-viscosity; fi
    for n in 25 37 49 61; do
        end=32
        if test "$n" = 49; then end=40; fi
        p="data/${method}_$n"
        if test "$method" = projected; then p="${p}_12345"; fi
        ./bow "$n" "$end" 1e-6 "$p" 4 "$option"
    done
done
for mode in wave limited; do
    for n in 25 37 49 61; do
        p="smooth/projected_${mode}_$n"
        ./bow "$n" .25 .05 "$p" 4 "$mode" "$option" > "$p.log"
    done
done
./bow 11 .25 0 smooth/projected_uniform 4 wave "$option" > smooth/projected_uniform.log
for seed in 12346 12347 12348; do
    sed "s/mt19937 rng(12345)/mt19937 rng($seed)/" measure.cpp > repeat.cpp
    g++-13 $flags repeat.cpp -o repeat
    ./repeat 49 16 1e-6 "data/projected_49_$seed" 4 "$option"
done
python3 "$repo/benchmark/bow_shock_primitive.py" results --projected --work . --no-plot
~~~
