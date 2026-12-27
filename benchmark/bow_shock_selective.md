# Pressure convergence and reflection error on the Mach 20 sphere

**Partial recovery.** On MrCharlie the selective correction reduced
the early 49³ mirror error for every seed and tightened pressure
agreement on every grid pair compared with the
[relaxed treatment](bow_shock_relaxation.md). Against the
[directional treatment](bow_shock_directional.md), only seed
12347 had a smaller peak and only the coarsest pair had a smaller
pressure difference at t = 32. Neither settling diagnostic kept
its improvement over the earlier [field bounds](bow_shock_bounds.md).

Use `--selective-viscosity` in the [standalone driver](bow_shock_dg.cpp)
to study this tradeoff. Keep `--relaxed-viscosity` for low axial
density excess on 61³ and low standoff variation on 37³.
Uniform primitive minmod remains the default.

![Measured diagnostics divided by their individual targets](results/bow_shock_selective.png)

## Comparison criteria

We check four seed peaks, three grid pairs and two settling diagnostics.
For early symmetry we use the peak relative density mirror RMS
in the 15° cone through 1.35 R over every step with 7 < t ≤ 16.
The directional targets cover the
[primary 49³ seed](results/bow_shock_directional.csv) and the
[other three seeds](results/bow_shock_directional_seeds.csv).
For pressure we use the three [directional differences](results/bow_shock_directional_l1.csv)
at t = 32 and check the same pairs at t = 16. These volume-weighted
relative L¹ differences use the common partition of neighboring grids.
For the two settling diagnostics we use the [relaxed targets](results/bow_shock_relaxation.csv)
on seed 12345. The 61³ diagnostic is the signed density excess
over the four angular neighbors at the axial cell nearest 1.12 R.
The 37³ diagnostic is the range of the half-pressure crossing
from t = 28 through t = 32, including both endpoints.

We compare each value to its own target. A smaller error on one
grid cannot offset a larger one on another. These measures quantify
symmetry, consistency under refinement, local curvature and drift.
We lack an exact reference flow for this sphere. All four seeds
have been used in earlier trials.

## Early symmetry on 49³

The [primary seed](results/bow_shock_selective.csv) and
[three repeats](results/bow_shock_selective_seeds.csv) all use
the same coefficients. Negative changes indicate smaller peaks.

| Seed | Directional | Relaxed | Selective | vs. directional | vs. relaxed |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 12345 | 3.409e−12 | 1.067e−11 | 3.456e−12 | +1.37% | -67.63% |
| 12346 | 5.708e−12 | 4.586e−11 | 1.339e−11 | +134.49% | -70.81% |
| 12347 | 4.107e−12 | 1.338e−11 | 2.844e−12 | -30.77% | -78.74% |
| 12348 | 2.482e−12 | 6.34e−12 | 3.244e−12 | +30.71% | -48.83% |

The largest remaining gap is seed 12346. Its peak is over twice
the directional value. The selective peaks on this seed and on seed
12345 both occur on the first step after t = 7. For seed 12346
the largest value over 8 < t ≤ 16 falls to 2.481e−12. We retain
the original window for all comparisons.

## Agreement under refinement

Triples throughout are **directional / relaxed / selective**.
The [L¹ table](results/bow_shock_selective_l1.csv) contains
adjacent-grid differences and changes on the same mesh. The last
column below gives the relative change in pressure difference.

| t | Grids | Density L¹ (%) | Pressure L¹ (%) | Pressure vs. directional |
| :--- | ---: | ---: | ---: | ---: |
| 16 | 25³ → 37³ | 2.4176 / 2.4160 / 2.3713 | 10.0472 / 10.2066 / 10.0452 | -0.02% |
| 16 | 37³ → 49³ | 1.5888 / 1.5914 / 1.5821 | 6.6969 / 6.8228 / 6.7597 | +0.94% |
| 16 | 49³ → 61³ | 1.2107 / 1.2502 / 1.2238 | 5.1251 / 5.3246 / 5.1884 | +1.24% |
| 32 | 25³ → 37³ | 2.4177 / 2.4159 / 2.3714 | 10.0473 / 10.2071 / 10.0457 | -0.02% |
| 32 | 37³ → 49³ | 1.5888 / 1.5913 / 1.5820 | 6.6967 / 6.8218 / 6.7592 | +0.93% |
| 32 | 49³ → 61³ | 1.2107 / 1.2505 / 1.2239 | 5.1252 / 5.3256 / 5.1891 | +1.25% |

Both density and pressure differences decrease with refinement.
The pressure differences improve over relaxed on all pairs at
both times. The middle and fine pairs fall short of directional.
These grids have unequal refinement ratios. The shock results
measure grid agreement, so we do not infer a formal order from them.

For the [smooth entropy wave](results/bow_shock_selective_waves.csv)
we can compare to an exact solution. The density L¹ orders at
t = 0.25 are 1.61, 1.74 and 1.84 with limiting and 2.05,
2.04 and 2.03 without. No wave required rescaling.
Compared with relaxed, the largest change in density L¹ was
6.91e−17. The 11³ uniform-state maximum error was 4.55e−15.

## Shape and settling at t = 32

The [standoff series](results/bow_shock_selective_standoff.csv)
gives ranges and signed drifts over 34 four-unit intervals. The
initial interval includes startup before a crossing exists.

| Mesh | Axial excess (%) | Standoff range / R | Selective standoff / R |
| :--- | ---: | ---: | ---: |
| 25³ | 0.04141 / 0.05378 / 0.06110 | 5.894e−10 / 3.682e−9 / 1.779e−9 | 0.205660 |
| 37³ | 0.04145 / 0.05345 / 0.05602 | 2.115e−10 / 4.386e−12 / 3.097e−11 | 0.203074 |
| 49³ | 0.04411 / 0.04984 / 0.05793 | 8.564e−10 / 1.68e−8 / 4.529e−9 | 0.201974 |
| 61³ | 0.04955 / 0.04511 / 0.05433 | 1.595e−10 / 3.61e−11 / 1.373e−10 | 0.201356 |

The 37³ range remains smaller than with directional viscosity,
but is about seven times the relaxed range. On 61³ the axial
density excess exceeds both controls.

Width uses the 10% and 90% crossings of the axial pressure rise.
Angular roughness behind the shock also responds to smooth curvature.
See the [diagnostic definitions](bow_shock_dg.md#results-at-16-flow-times).

| Mesh | Width (cells) | Roughness × 1000 | Nose pressure deficit (%) |
| :--- | ---: | ---: | ---: |
| 25³ | 1.4746 / 1.4719 / 1.4653 | 0.9715 / 0.9849 / 0.9383 | 9.425 / 9.439 / 9.119 |
| 37³ | 1.4349 / 1.4506 / 1.4257 | 0.5976 / 0.6321 / 0.5928 | 6.670 / 6.701 / 6.310 |
| 49³ | 1.3331 / 1.3591 / 1.3549 | 0.3932 / 0.4127 / 0.3945 | 5.227 / 5.209 / 4.793 |
| 61³ | 1.4229 / 1.4349 / 1.4197 | 0.2708 / 0.2839 / 0.2797 | 4.101 / 4.093 / 3.754 |

Relative to relaxed, selective reduces width, roughness and nose
pressure deficit on every mesh. Axial density excess increases on
every mesh. A thinner shock alone did not predict a smaller excess.

## Symmetry on all four grids

For seed 12345 each entry is the peak over the interval ending
at the listed time. The intervals are 7 < t ≤ 16, 16 < t ≤ 32
and, on 49³ only, 32 < t ≤ 40. The [sampled history](results/bow_shock_selective_history.csv)
includes quarter times and both the relaxed and selective peak steps.

| Mesh | Through t | Directional | Relaxed | Selective |
| :--- | ---: | ---: | ---: | ---: |
| 25³ | 16 | 4.353e−12 | 3.845e−12 | 2.909e−12 |
| 25³ | 32 | 1.296e−15 | 2.138e−15 | 7.774e−16 |
| 37³ | 16 | 1.165e−12 | 9.712e−12 | 1.619e−12 |
| 37³ | 32 | 2.002e−15 | 4.459e−15 | 1.381e−15 |
| 49³ | 16 | 3.409e−12 | 1.067e−11 | 3.456e−12 |
| 49³ | 32 | 2.965e−15 | 2.286e−14 | 3.017e−15 |
| 49³ | 40 | 2.505e−15 | 2.174e−15 | 1.137e−15 |
| 61³ | 16 | 2.444e−11 | 5.219e−11 | 1.286e−11 |
| 61³ | 32 | 5.214e−15 | 9.988e−15 | 3.923e−15 |

All late peaks improved over relaxed. On 49³ the peak through
t = 32 was slightly higher than directional and the peak through
t = 40 was lower. On 61³ the selective values were 1.243e−12
at t = 8.65164 and 1.975e−15 at t = 26.25. Both are below the
corresponding directional values of 1.930e−12 and 2.748e−15.

## Where pressure agreement changed

We split the absolute pressure difference by polar angle, assigning
each patch in the common partition according to the midpoint of
its two tangential coordinates. Each contribution uses the
whole-sector finer-grid pressure integral as its denominator.
The table gives percentage points at t = 16.

| Grids | Directional, total | Relaxed, total | Directional, 30°–60° | Relaxed, 30°–60° |
|---|---:|---:|---:|---:|
| 25³–37³ | 10.04715 | 10.20655 | 7.31807 | 7.43230 |
| 37³–49³ | 6.69688 | 6.82280 | 4.95635 | 5.09088 |
| 49³–61³ | 5.12507 | 5.32462 | 3.84426 | 4.03255 |

On the finest pair that band accounts for 94% of the increase.
On the middle pair a slight decrease outside the band compensates
for part of the increase inside it.

## Separating angular and radial changes

[Venkatakrishnan](https://ntrs.nasa.gov/citations/19930040944)
studied how slope limiting can slow convergence toward steady flow.
[Simon and Mandal](https://arxiv.org/abs/1803.04954) relate shock
instability to transverse HLLC fluxes. To test the two effects
separately we varied which derivatives get the relaxed velocity
bounds and which faces get the relaxed viscosity. Density used
the relaxed bound throughout. All four trials ran on 37³ with
seed 12345.

| Velocity derivatives using relaxed bounds | Angular viscosity | Radial viscosity | Late standoff range / R |
|---|---|---|---:|
| Radial | Directional | Directional | 1.206e−10 |
| Angular | Directional | Directional | 2.870e−10 |
| Radial | Relaxed | Relaxed | 2.483e−11 |
| All | Directional | Relaxed | 2.083e−11 |

The smallest range here was still 4.75 times the relaxed target.

Write $w$ for the [relaxed slope weight](bow_shock_relaxation.md#what-changed).
We also added $3qs(1-s)/4$ to the relaxed angular coefficient before
taking the maximum across a face. Here $s=1-n_x^2$ and $q$ is the
column pressure switch. This term is largest at 45°. It gave
1.425e−11 R. Reducing the two angular pressure bounds and the
radial pressure bound by $(1-w)/8$ in that trial raised the range
to 1.699e−10 R.

For the next trials we returned to the relaxed bounds and face
weights. Adding angular mass diffusion at coefficient
$q n_x^2/2$ gave 1.524e−11 R. Also including pressure in the
angular energy jump brought the range to 1.217e−11 R.
Increasing the mass coefficient to $q n_x^2$ and using the
transverse velocity bound for all velocity components gave a
37³ range of 2.620e−11 R. For that variant the 49³ peak on
seed 12345 was 3.574e−12. The first two pressure differences
at t = 16 were 10.1000% and 6.7836%. We stopped its 49³
screen after t = 16 and kept only complete intervals.

### Angular mass diffusion

[Chandrashekar](https://arxiv.org/abs/1209.4994) relates the
momentum flux to mass flux times the average velocity for discrete
kinetic energy conservation. [Ranocha and Gassner](https://arxiv.org/abs/2009.13139)
examine pressure equilibrium and its limitations as a stability
criterion. This suggests trying a separate angular mass correction
without directly changing either cell's thermal energy at first order.
We found no published prescription for its strength on this sphere.

Let $v_L,v_R$ be the two **cell-mean** velocities and $J$ an
extra mass flux from left to right. Add the following shared flux
to the momentum, density and energy components and leave the
entropy tracer flux alone.

$$
\delta F_m=\frac{v_L+v_R}{2}J,\qquad
\delta F_\rho=J,\qquad
\delta F_E=\frac{v_L\cdot v_R}{2}J.
$$

For each $i=L,R$ the directional derivative of
the mean internal energy density is zero for this correction.

$$
\delta F_E-v_i\cdot\delta F_m+\tfrac12 |v_i|^2\delta F_\rho = 0 .
$$

This identity holds before stepping. The new flux can still
alter pressure through finite time steps, evolved slopes and
subsequent transport. We retained the existing corner rescaling
and tested the cell-mean budgets independently.

### Selective correction in the full comparison

Keep the [relaxed slope bounds and base viscosity](bow_shock_relaxation.md#what-changed).
Write $q$ for the column pressure switch, $n_x$ for its axial
normal component, $D$ for the relaxed angular coefficient and
$S$ for the larger of the two cell-mean signal speeds. Each side
contributes $C = 3q n_x^2/2$. On an interior angular face set

$$
J = \tfrac12 S\max(C_L,C_R)(\rho_L-\rho_R).
$$

Here the two densities are **reconstructed traces** at the
same Gauss point. In addition to the mass term and its momentum
and energy contributions we add $SD(p_L-p_R)/2$ to the energy
flux, using reconstructed pressures. The latter replaces the
energy-density jump in the base viscosity by the jump of energy
density plus pressure, following the enthalpy argument of
[Barter and Darmofal](https://acdl.mit.edu/darmofalpubs/Barter_2007_PDEbased_Artificial_Viscosity.pdf#page=8).
Only this base term has that enthalpy property. The added
mass term has the separate thermal-energy property above.

The new treatment reuses the existing speed calculation and stores
one additional scalar per radial column. It leaves the HLLC solver,
radial faces and boundary conditions unchanged. No coefficient uses
time, grid size, seed or a measured error. Both new terms vanish
when the column pressure switch vanishes on both sides. The
coefficients were chosen empirically. The results apply to this
standalone body-fitted P1 test.

### Further screens

With the selective correction, increasing the radial and angular
pressure slope bounds by $(1-w)/8$ gave a 37³ standoff range of
5.462e−11 R and an early peak of 1.436e−12 on the primary seed.

[Simon and Mandal](https://arxiv.org/abs/1803.04922) use a Mach
switch to adjust extra HLL dissipation. We tried a different
switch on the two added angular corrections with $C=2qn_x^2$.
For each cell let $K=|v|^2/(|v|^2+c^2)$ with sound speed $c$.
Multiply both corrections by the smaller of the two values of
$\operatorname{clamp}(1-b(1-2K),0,1)$ on the adjacent cells.

For $b=1$ and $b=2$, respectively, the early 37³ peaks were
1.369e−12 and 1.525e−12. The standoff ranges rose to
4.531e−11 R and 4.336e−11 R. Both failed the settling target,
so we did not extend these variants to all four meshes.
With $b=2$ on 49³, seed 12346 had already reached
1.179e−11 over 7 < t ≤ 9. That exceeds the directional peak
for the entire early interval. We stopped this screen at t = 9.

## Controls and checks

These MrCharlie runs used the [P1 sphere](bow_shock_dg.md),
Mach 20, γ = 5/3, SSPRK2 and Δt = 1/(4N). We used GCC 13.3,
OpenMP and disabled floating-point contraction. Runs shared the
host, so we draw no timing conclusions. The primary run used
MT19937 seed 12345 and uniform density noise bounded by 10⁻⁶.
The three additional seeds ran through t = 16 on 49³ only.
The comparison uses archived directional (`0f92646`) and relaxed
(`f7edc3a`) results and the same headers at `1b83836`.
The fixed driver was checked against the headers at `517d14b`.

All eight corners passed after each of 1,271,436 rescalings in
the 25³ fixed-driver audit. The smallest thermal fraction at
those corners was 0.00100000000031. AddressSanitizer and
UndefinedBehaviorSanitizer with leak detection disabled passed
the embedded checks and 11³ bow, limited-wave and uniform tests
in all five modes. Short 25³ checks in all four pre-existing
modes matched their respective controls through t = 0.25 for
nose pressure, standoff, mirror and slope RMS, minimum thermal
fraction and rescaling count. These checks provide empirical
evidence only. They do not establish general positivity.

The smallest stage-mean thermal fraction was 0.00447693 across
primary runs and repeats. At all measured steps the absolute
relative residuals, including boundary fluxes, stayed below
8.77e−14 for mass and 8.26e−14 for energy. All archived states
had positive density and pressure. The fraction of cell stages
rescaled through t = 32 ranged from 1.27% on 25³ to 0.60% on 61³.

The parameter sweep evaluated the relaxed angular blend
$B_d=n_x^6+(1-n_x^6)(1-B)$
as `1 - (1 - B_d)` with its interpolation parameter set to one.
The fixed implementation uses `B_d` directly, as in the relaxed
control. Their arithmetic differs by rounding. On 25³ the
largest absolute difference among the six final cell means
over all cells was 1.79e−13 or less. Across 129 quarter-time
samples the differences in standoff, nose pressure, mirror
and slope RMS and minimum thermal fraction were below 1.8e−15.
All rescaling counts agreed. On 37³, 49³ and 61³ these direct
checks covered only t = 0 and 0.25.

The recipe preserves the sweep's evaluation order. With that
one change the fixed driver reproduced the 25³ final field
byte for byte and the above diagnostics exactly through t = 0.25
on every grid. All four-mesh shock tables use the sweep runs.
Global budget reductions can vary in their last bits across
thread counts.

## Reproduction

Run the block below in Bash at the repository root with GNU sed,
GCC 13 with OpenMP and Python 3.10 or later. It uses a temporary
directory for the measurement copies, histories, snapshots and
tables. To redraw the figure from the three sets of committed
tables with Matplotlib, run
`python3 benchmark/bow_shock_primitive.py benchmark/results --selective`.
The fixed source has SHA-256
`4fb86ed382afe4945460502f47df6a153ce5377486c4f2ecca56fdf5499d1d74`.

~~~sh
set -euo pipefail
repo=$PWD
work=$(mktemp -d)
mkdir -p "$work"/{data,smooth}
git archive 1b83836 include benchmark/bow_shock_sensor.hpp | tar xf - -C "$work"
git show f7edc3a:benchmark/bow_shock_dg.cpp > "$work/relaxation.cpp"
# Match the evaluation order of the archived selective control.
git show a3420fc:benchmark/bow_shock_dg.cpp |
    sed 's/0.75 \* angular \* blend/0.75 * angular * (1. - (1. - blend))/' > "$work/selective.cpp"
cd "$work"
export OMP_NUM_THREADS=6 OMP_PROC_BIND=true OMP_PLACES=threads
flags="-std=gnu++23 -O3 -march=native -DNDEBUG -ffp-contract=off -fopenmp -Iinclude -Ibenchmark"
for method in relaxation selective; do
    sed -e '/if ((step + 1) % int(std::lround(0.25/d' \
        -e '/report((step + 1) \* dt, trace);/a\            if (!test \&\& step + 1 == 64 * n) dump(prefix + "_16");\n            if (!test \&\& step + 1 == 128 * n \&\& steps > step+1) dump(prefix + "_32");' \
        -e '/^        std::ofstream out(prefix + ".bin"/i\        dump(prefix);\n    }\n    void dump(std::string const\& prefix) const {' \
        -e 's/std::cout << "n="/std::cout << std::setprecision(16) << "n="/' \
        "$method.cpp" > measure.cpp
    g++-13 $flags measure.cpp -o bow
    ./bow --check-corners
    option=--relaxed-viscosity
    if test "$method" = selective; then option=--selective-viscosity; fi
    for n in 25 37 49 61; do
        end=32
        if test "$n" = 49; then end=40; fi
        p="data/${method}_$n"
        if test "$method" = selective; then p="${p}_12345"; fi
        ./bow "$n" "$end" 1e-6 "$p" 4 "$option"
    done
done
for mode in wave limited; do
    for n in 25 37 49 61; do
        p="smooth/selective_${mode}_$n"
        ./bow "$n" .25 .05 "$p" 4 "$mode" "$option" > "$p.log"
    done
done
./bow 11 .25 0 smooth/selective_uniform 4 wave "$option" > smooth/selective_uniform.log
for seed in 12346 12347 12348; do
    sed "s/mt19937 rng(12345)/mt19937 rng($seed)/" measure.cpp > repeat.cpp
    g++-13 $flags repeat.cpp -o repeat
    ./repeat 49 16 1e-6 "data/selective_49_$seed" 4 "$option"
done
python3 "$repo/benchmark/bow_shock_primitive.py" results --selective --work . --no-plot
~~~
