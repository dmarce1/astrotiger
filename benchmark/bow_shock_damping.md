# Damping the early 61³ bow-shock transient

**The early peak fell by a factor of 5.05 relative to the guarded limiter.**
On MrCharlie the largest relative density mirror RMS over 7 < t ≤ 16
fell from 1.096e−8 to 2.170e−9. This is also 70% below the 16-bisection
peak that preceded the [late-spike fix](bow_shock_corner.md). The new
run kept the late spikes suppressed through t = 32.

The [four-mesh comparison](bow_shock_meshes.md) found that the extra
damping also slightly reduced the early peak on 25³, but raised it on
37³ and 49³. This pattern held for two seeds.

![Mirror RMS near the early peak and through the second half of the run](results/bow_shock_damping.png)

| Mirror RMS, seed 12345 | Original 16 | Guarded 36 | Guarded 36 with damping |
|---|---:|---:|---:|
| Step 2111, t = 8.65164 | 7.135e−9 | 1.096e−8 | 1.558e−9 |
| Peak over 7 < t ≤ 16 | 7.241e−9 | 1.096e−8 | 2.170e−9 |
| Time of this peak | 8.64754 | 8.65574 | 7.75410 |
| At t = 16 | 5.788e−11 | 8.044e−11 | 9.090e−11 |
| Peak over 16 < t ≤ 32 | 2.581e−9 | 1.331e−10 | 9.086e−11 |
| Largest single-step increase after t = 16 | 2.018e−9 | 1.148e−12 | 3.213e−13 |
| At t = 26.25 | 9.659e−10 | 3.378e−13 | 8.253e−13 |
| At t = 32 | 2.983e−12 | 3.808e−13 | 8.762e−13 |

The diagnostic compares cell-mean densities across both transverse
reflections in a cone of half-angle 15° through radius 1.35 R. The time
nearest 8.65 is step 2111. We measured peaks and differences at every
step. The [data](results/bow_shock_damping_history.csv) include both
transient windows at full resolution, quarter-time samples and selected
late peaks. Empty entries mark runs that ended earlier.

The damped result was higher at t = 16, 26.25 and 32 than the guarded
result. Over 26 ≤ t ≤ 26.5 it remained below 9.0e−13. No single step
after t = 16 raised the error by more than 0.61%. The largest late value
occurred on the first step of that interval.

For a second noise realization (seed 12346), damping reduced the peak over
7 < t ≤ 10 from 1.0175e−8 at t = 8.09426 to 1.6302e−9 at
t = 8.95492, a factor of 6.24. Only seed 12345 ran through the
late interval. Two seeds on one mesh cannot establish a general
stability guarantee.

## A small contraction of limited slopes

The [sphere driver](bow_shock_dg.cpp) first applies minmod to the three
modal slopes of each field. When a corner of the resulting affine state
fails the admissibility test, a 36-step bisection finds the largest
admissible grid value on the segment from the cell mean to that corner.
Let θ be the minimum over all failing corners. Cells with no failures keep
their minmod slopes unchanged. For a limited cell the new multiplier is

$$
s = \max\left(0,\ \theta-\frac{\theta(1-\theta)}{64}-2^{-36}\right).
$$

All three slopes of every field get the same multiplier. The mean is
unchanged. The extra contraction is zero at both ends of the unit interval
and at most 1/256 in absolute scale. Before the one-increment guard and
clamp, the derivative is between 63/64 and 65/64. The change therefore
preserves the ordering of the bounds and does not introduce a finite
damping jump when limiting first activates. Quantization at the 36-bit
resolution remains.

Because the admissible set is convex, a smaller nonnegative multiplier
keeps the polynomial on the admissible side in exact arithmetic. The
thermal, density and tracer tests and the reconstruction margin are
unchanged. Only already limited cells do the extra arithmetic. There are
no new fields, neighbor reads, pressure thresholds or Riemann solver
changes.

[Zhang and Shu](https://www.math.purdue.edu/~zhan1966/research/paper/euler.pdf)
give the mean-preserving positivity scaling framework.
[Simon and Mandal](https://arxiv.org/abs/1803.04954) use a pressure sensor
to control HLLC antidiffusion near shocks. Here the correction acts on
the P1 slopes. I found no published prescription for this particular
factor. The coefficient 1/64 is an empirical choice, tested at one value.

### What the comparisons isolate

We also tried to recover the average downward bias of the old
16-step search. It subtracted the smaller of 2⁻¹⁷ and 1 − θ before the
same final guard. Its peak over 7 < t ≤ 10 was 1.116e−8, slightly higher
than the guarded 1.096e−8. The proportional correction was the only other
candidate tested. Its contraction can be much larger, so the comparison
does not isolate the shape of the correction from its size.

To test when the difference arises, we saved the mean and all three
slopes for every cell at t = 8 in each simulation. We switched the
limiter in each checkpoint and advanced both for another 305 steps.
The [four trajectories](results/bow_shock_damping_replay.csv) show
that the amplitude near 8.65 depends mainly on the state already
present at t = 8. Turning on damping at that time leaves almost the
entire peak in place. Turning it off retains the improvement through
9.25. This test does not identify a unique earlier trigger.

| Limiter through t = 8 | Limiter after t = 8 | RMS at 8.65164 | Peak over 8 < t ≤ 9.25 |
|---|---|---:|---:|
| Guarded | Guarded | 1.0957e−8 | 1.0960e−8 |
| Guarded | Damped | 1.0958e−8 | 1.0961e−8 |
| Damped | Guarded | 1.5586e−9 | 2.1218e−9 |
| Damped | Damped | 1.5585e−9 | 2.1215e−9 |

## Physical and numerical checks

The relative mass and energy budget errors, including boundary fluxes,
stayed below 3.61e−14 and 2.66e−14 at the quarter-time reports.
All 34,715,353 rescaled cell updates passed a second evaluation of all
eight corners. The minimum thermal fraction in these reconstructed
corners was 0.0010000000245062, above the switch at 0.001. The minimum
cell-mean fraction was 0.004476.

A separate pass over the 226,981 final cell means checked positive
density, pressure and tracer, reproduced the mirror RMS and measured
the shock geometry. The axial density excess compares the cell near
1.12 R to its four angular neighbors. It tests for a symmetric density
spike that would be invisible to the mirror diagnostic.

| At t = 32 | Guarded 36 | With damping |
|---|---:|---:|
| Standoff / R | 0.20255630 | 0.20255423 |
| Pressure width, 10–90% in cells | 1.46826 | 1.46860 |
| Axial density excess | +0.06148% | +0.06150% |
| Nose pressure deficit | 4.63859% | 4.63781% |
| Angular roughness | 2.90779e−4 | 2.90876e−4 |

The small corner regression exercises opposite traversal orders, nearly
reflected thermal bounds straddling the old 16-bit boundary, and tracer
slopes just below and above the onset of limiting. The thermal test checks
both strict admissibility and the distance to the analytically corrected
bound. All four historical header sets used in the previous comparisons
also passed the new corner test.

The smooth wave, minmod-limited wave and uniform-state checks reproduced
all seven guarded results at printed precision. For 9³, 17³ and 33³ the
unlimited density L1 errors at t = 0.25 were 0.0044043, 0.0012013 and
0.000305551. The uniform 11³ case gave a maximum error of 4.55e−15.

## Moving Quirk and rotating stars

The P1 change is confined to the sphere driver. The following are
regression controls on the shared solver. All ten [moving Quirk results](results/moving_quirk.csv)
for the transverse detector reproduced to the archived precision on both
axes and five CFL fractions. At 0.40, the larger entropy probe was
4.723e−8 and the adjacent-row entropy RMS was 1.709e−4. The probe is still
17.3 times smaller than the previous normal-blend result of 8.186e−7.

A fresh run reproduced all 22 [stellar summaries](results/bow_shock_corner_stars.csv)
byte for byte. The runs use automatic equilibrium recovery, a free surface
and the paired pressure ratio 2. For each internal flux we tested axial
and tilted rotation for one dynamical time at 8³, 12³ and 16³, three
times at 12³ and a full turn at 8³. Peak absolute density change was
3.80e−14 for HLLC and 2.55e−14 for LLF. The 20 equilibria had no retries,
heat shortfalls or fallbacks across 25,240 Euler stages. Both additional
12³ radial velocity perturbations of amplitude 1e−9 gave a density
response of 1.68e−9. The independent recovery check passed.

We also built the revised driver against two newer integration points,
`680c75c` and `c9ee8b6`. At each, the corner and recovery checks passed,
the 61³ sphere diagnostics through t = 0.5 agreed apart from the
parallel budget sums, and all ten Quirk results still matched. Both
8³ tilted stars stayed within 1e−14 over one dynamical time. The long
sphere and complete stellar suite used the revisions specified below.

## Reproduction on MrCharlie

Use GCC 13.3 with OpenMP. Start in the repository root. The old coarse
search is at `85827f0`, the [guarded version](bow_shock_corner.md) at
`a0f73ac` and the revised driver is in this change. The production
application does not call this body-fitted P1 limiter. The comparisons
used Mach 20, γ = 5/3, SSPRK2, Δt = 1/244, amplitude 10⁻⁶ and the same
√2 transverse pressure test, acoustic compression test and 1.98–2.02
normal blend in all three runs.

The following commands record all steps. For speed the measured runs
used an equivalent density-only trace between the usual quarter-time
reports. The new trajectory continued at t = 10 from all four saved DG
modes, cumulative boundary exchange, step number and running diagnostics.
The overlapping steps reproduced the same mirror RMS. A single run to
32 needs no checkpoint. The historical 16-bisection trace is the archived
MrCharlie run from the earlier study. A fresh guarded run matched the
archived mirror RMS at each step through t = 10.0082 within a relative
tolerance of 1e−12.

~~~sh
work=$(mktemp -d)
flags="-std=gnu++23 -march=native -fopenmp -O3 -DNDEBUG -ffp-contract=off"
export OMP_NUM_THREADS=12 OMP_PROC_BIND=true OMP_PLACES=threads
for v in coarse guarded damped; do
    rev=a0f73ac
    if test "$v" = coarse; then rev=85827f0; fi
    dir="$work/$v"
    mkdir -p "$dir"
    git archive "$rev" include benchmark/bow_shock_dg.cpp benchmark/bow_shock_sensor.hpp |
        tar xf - -C "$dir"
    file="$dir/benchmark/bow_shock_dg.cpp"
    if test "$v" = damped; then git show 96d47d7:benchmark/bow_shock_dg.cpp > "$file"; fi
    sed -i '/if ((step + 1) % int(std::lround(0.25/d' "$file"
    g++-13 $flags -I"$dir/include" "$file" -o "$dir/bow"
    "$dir/bow" --check-corners
    "$dir/bow" 61 32 1e-6 "$dir/sphere" 4
    if test "$v" != coarse; then
        sed -i 's/mt19937 rng(12345)/mt19937 rng(12346)/' "$file"
        g++-13 $flags -I"$dir/include" "$file" -o "$dir/second"
        "$dir/second" 61 10 1e-6 "$dir/second_seed" 4
    fi
done
~~~

To repeat the switch without checkpoint files, start each run at zero
and enable the extra contraction only on the desired side of step 1952.
In a scratch copy of the damped driver with seed 12345, use a file-scope
boolean to guard just the line that subtracts θ(1 − θ)/64. Set the flag
before the first `advance` in each iteration of `run`, keeping it fixed
for both RK stages. Use `step >= 1952` for guarded to damped and
`step < 1952` for damped to guarded. Stop at 9.25. For the half-increment
trial instead replace the extra subtraction with
`theta -= std::min(0x1p-17, 1 - theta);` and stop at 10. The slope
expectations in `--check-corners` apply to the unmodified damped driver.

For the two smooth-wave checks, use the damped executable with arguments
`N 0.25 0.05 prefix 4 mode`, choosing N from 9, 17, 33 and mode from
`wave` and `limited`. For the uniform check use `11 0.25 0 prefix 4 wave`.

For the controls at `a0f73ac`, follow the [moving Quirk commands](moving_quirk.md#reproduction-on-mrcharlie)
and the [22 stellar cases](nodal_hllc_blend.md#reproduction). Use the
unpatched FFTW driver at that revision with its default gravity solver.
The builds used `-O3 -DNDEBUG -march=x86-64-v3 -ffp-contract=off` and
the local MPI-only HPX 2 installation with the TCP parcelport disabled.
The runs shared MrCharlie with other work and provide no controlled
performance comparison.
