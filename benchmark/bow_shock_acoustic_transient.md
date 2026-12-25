# The 61³ acoustic bow shock has two sources of transient error

**The transverse compression test accounts for most of the larger density asymmetry at t = 8.5.** The sharp maximum at t = 8.299 has a separate contribution from the precision of the corner limiter. Both effects are visible when measuring every timestep. At the original quarter-time sampling interval, the sharp maximum falls between samples.

![Every-step mirror RMS, compression tests applied separately, and the distribution of squared density differences by layer](results/bow_shock_acoustic_transient.png)

## Which compression test matters?

The four runs use the same Mach 20 sphere, P1 DG, SSPRK2, Δt = 1/244, seed 12345 and initial density perturbation of ±10⁻⁶. All use the [continuous normal pressure transition](../include/euler_state.hpp#L366-L389) over ratios 1.98–2.02. The [acoustic test](../include/transverse_shocks.hpp#L15-L23) requires a normal velocity drop greater than 6% of the larger local sound speed. The previous rule accepts any positive drop.

The normal test acts on face quadrature states. The transverse detector examines pairs of cell means with pressure ratio above 2. A qualifying pair marks neighboring faces transverse to the jump, suppressing HLLC contact restoration there. The acoustic test can therefore leave contact restoration active at weak compressions. The table separates these two uses from the initial condition onward.

| Acoustic test applied to | Mirror RMS at t = 8.5 | Every-step maximum over 7 < t ≤ 9.5 | Time of maximum |
|---|---:|---:|---:|
| Neither | 2.049e−9 | 4.336e−9 | 9.07787 |
| Normal only | 2.259e−9 | 5.124e−9 | 9.09016 |
| Transverse only | 1.030e−8 | 1.225e−8 | 8.29508 |
| Both | 9.552e−9 | 1.226e−8 | 8.29918 |

The two reference histories each match all 39 [previous](results/bow_shock_continuous_61_long.csv) and [acoustic](results/bow_shock_acoustic_61.csv) quarter-time samples through t = 9.5 at the archived precision. At t = 8.5 the ratio is 4.66. The ratio of the maxima in this shorter every-step window is 2.83. The [four-mesh study](bow_shock_acoustic.md) reported a factor of 2.42 for the quarter-time maxima over 7 < t ≤ 16. The acoustic run reached 5.11e−10 at t = 16 and 1.57e−9 at t = 32.

## When the transverse detector matters

The seeded perturbation is important. Starting with uniform density gave 2.11e−14 at t = 8.5. At that time, radial layers 8–11 contributed 69.7% of the squared mirror difference in the seeded acoustic run, compared with 37.4% in the previous run. The largest single angular column contributed only 1.28% in the acoustic run. These fractions use the same relative density mirror RMS over both reflections within 15° of the axis, through r = 1.35 R.

We restored all four modes in every cell and changed the velocity rule for the remainder of each run. The unchanged replay from t = 6.5 matched every recorded step through t = 8.75. The shorter peak interval below gives every restart the same comparison window.

| Change to the acoustic run | RMS at t = 8.5 | Maximum over 7 < t ≤ 8.75 |
|---|---:|---:|
| Unchanged | 9.552e−9 | 1.226e−8 |
| Previous transverse rule from t = 4 | 2.474e−9 | 1.005e−8 |
| Previous transverse rule from t = 5.5 | 1.239e−8 | 1.247e−8 |
| Previous transverse rule from t = 6.5 | 9.491e−9 | 1.261e−8 |
| Previous normal rule from t = 6.5 | 9.694e−9 | 9.868e−9 |
| Both previous rules from t = 6.5 | 9.778e−9 | 1.619e−8 |
| 32 limiter bisections from t = 6.5 | 9.559e−9 | 9.677e−9 |

On the acoustic trajectory, the previous transverse criterion would have changed monitored face flags in 46 stages, all by the end of step 375 (t = 1.537). At later times the criteria can still differ elsewhere in the domain. The change of normal criterion continued to affect pressure-eligible states in the monitored region.

A selective run used the old transverse mask only for the first 375 steps on the central 21 × 21 columns, including both bounding angular faces, through radial index 18. This gave 9.5520534e−9 at t = 8.5 versus 9.5520539e−9 with both acoustic tests. Changing just the early decisions near the nose had negligible effect.

The global restarts at t = 4 and 5.5 apply different rules for only 366 steps. They give a fivefold difference at t = 8.5. The t = 4 replay still peaks at 1.005e−8 at t = 8.053, so the reduction at t = 8.5 partly reflects a change in timing. On the acoustic trajectory in that interval, **all 4,992 distinct interior faces** where the transverse flags would differ were radial, with face centers at 24.6°–67.0° from the axis and positive-side radial indices 12–22. We counted 1,670,479 differences across 732 stages by testing both criteria on the same states. Face angles use the angular grid coordinates at the face centers. The detector flags alone do not measure changes in the numerical flux. This identifies sensitivity to the earlier transverse decisions away from the nose. The tests do not isolate a unique responsible face or establish the path by which the disturbance reached the measurement cone.

## Why step 2025 stands out

The mirror RMS jumped from 6.437e−9 to 1.226e−8 in one step. At the end of the first stage, the corner limiter gave unequal slope multipliers to two reflected pairs in layer 11 at offsets (±3, ±7). Both differences were exactly 2⁻¹⁶, one increment of the bisection grid. In the second stage the largest reflected mass-flux difference in the monitored region reached 3.37e−5.

A replay from t = 8 used 32 bisections in **only those four cells in the first stage of step 2025**, keeping 16 everywhere else. The histories agreed through step 2024. The second-stage maximum mass-flux gap fell to 5.28e−7, the step 2025 RMS fell to 6.489e−9 and the RMS at t = 8.5 changed by only 0.017%, to 9.554e−9. This isolates the single-step spike from the later broad rise. The [corner order fix](bow_shock_dg.cpp#L219-L240) is present in every run. Finite bisection precision can give adjacent scale values to slightly different inputs even when corner order is immaterial.

Using 32 bisections throughout gave 6.351e−9 at step 2025 and 9.525e−9 at t = 8.5. A later maximum of 1.101e−8 at t = 8.910 remained. The extra precision changes the short spikes and leaves the broader transient. These are diagnostic interventions, with no production limiter or solver changes.

## What the trace covers

[Simon and Mandal](https://arxiv.org/abs/1803.04954) analyzed the role of HLLC antidiffusion along shocks. [Fleischmann et al.](https://www.sciencedirect.com/science/article/pii/S0045793018308399) studied numerical symmetry breaking from floating-point arithmetic. Here we checked the actual decisions and limiter scales on reflected states, following the [earlier hard-cutoff investigation](bow_shock_61.md).

The instrumented history matched the reference mirror RMS at every recorded time. In 4,636 RK stages through t = 9.5 there were **zero** reflected transverse flag disagreements and **zero** compression-test disagreements where either normal pressure ratio could engage the blend. Continuous weights could still differ. From t = 6.5 to 8.5, there were 903 unequal reflected corner-scale comparisons, all in layers 11 or 12 and all one bisection increment apart.

The first face in each pair has positive-side cell offsets within ±10 in each angular direction, and one-based radial index 1–18 on angular faces or 2–18 on radial faces. The pair mapping includes the staggered face index, reflected Gauss lane and sign of the oriented mass flux. This covers the measurement cone and some surrounding cells. Wall and more distant faces are excluded. Stage statistics sum counts over intervals of 0.25 and take maxima for gap columns. The `mirror` columns compare reflected faces. The `criterion` columns compare the two tests on the same acoustic state at either member of a pair. Counts include repeated faces and lanes, and a change in a criterion need not change the flux.

## How to reproduce the experiment

The [patch](bow_shock_acoustic_transient.patch) adds diagnostic options to a scratch copy of the benchmark and headers at `49ff4bd`. The normal override changes only the velocity test. Supplying zero sound speed to the transverse test restores the positive velocity-drop test without changing the pressure check. The optional `LOCAL_OLD` run substitutes the old transverse face mask only in the specified region and interval. No switch forces the flux onto a particular branch.

Use GCC with C++23, OpenMP, Python 3.10 or newer, NumPy and Matplotlib. Run these commands from the repository root. Keep the same 61³ mesh and build for binary restarts. Snapshots include the full DG state, boundary exchange, step number and running diagnostics. They are temporary, machine-specific files.

```sh
set -eu
repo=$(pwd)
work=$(mktemp -d)
git archive 49ff4bd include benchmark/bow_shock_dg.cpp benchmark/bow_shock_sensor.hpp | tar xf - -C "$work"
cd "$work"
patch -p1 < "$repo/benchmark/bow_shock_acoustic_transient.patch"
g++ -std=gnu++23 -O3 -DNDEBUG -march=native -ffp-contract=off -fopenmp -Iinclude benchmark/bow_shock_dg.cpp -o probe
export OMP_NUM_THREADS=1
unset SAVE TRACE SNAP OLD_NORMAL OLD_TRANSVERSE BITS LOCAL_OLD PINPOINT MAP_FACES
./probe --check-corners
SAVE=1 ./probe 61 9.5 1e-6 ac 4
SAVE=1 OLD_NORMAL=1 OLD_TRANSVERSE=1 ./probe 61 9.5 1e-6 prev 4
OLD_TRANSVERSE=1 ./probe 61 9.5 1e-6 normalOnly 4
OLD_NORMAL=1 ./probe 61 9.5 1e-6 transverseOnly 4
LOCAL_OLD=1 ./probe 61 9.5 1e-6 local 4
BITS=32 ./probe 61 9.5 1e-6 precise 4
./probe 61 9.5 0 uniform 4
TRACE=1 ./probe 61 4 1e-6 initial 4 >early.log 2>earlyscales.log
TRACE=1 SNAP=ac976.snap ./probe 61 9.5 1e-6 observed 4 >trace.log 2>scales.log
MAP_FACES=1 SNAP=ac976.snap ./probe 61 5.5 1e-6 mapped 4
TRACE=1 PINPOINT=1 SNAP=ac1952.snap ./probe 61 8.5 1e-6 point 4 >point.log 2>pointscales.log
for s in 976 1342; do
    SNAP=ac$s.snap OLD_TRANSVERSE=1 ./probe 61 8.75 1e-6 early$s 4
done
export SNAP=ac1586.snap
./probe 61 8.75 1e-6 same 4
OLD_NORMAL=1 ./probe 61 8.75 1e-6 oldN 4
OLD_TRANSVERSE=1 ./probe 61 8.75 1e-6 oldT 4
OLD_NORMAL=1 OLD_TRANSVERSE=1 ./probe 61 8.75 1e-6 both 4
BITS=32 ./probe 61 8.75 1e-6 refine 4
unset SNAP
python3 "$repo/benchmark/bow_shock_acoustic_transient.py" "$work" --output "$work/results"
```

The runs used GCC 13.3 on MrCharlie and GCC 15.2 on Sagan. Set the thread count within the available allocation. The analysis checks the archived trajectory exactly, so a different floating-point trajectory can fail verification. It also reconstructs the cap RMS independently from the half-time snapshots and checks it to a relative tolerance of 10⁻¹². Only small central density cutouts from the remote snapshots were transferred. The script also reads full snapshots directly.

[Peak and replay table](results/bow_shock_acoustic_transient.csv) · [Step histories](results/bow_shock_acoustic_transient_history.csv) · [Four-cell replay](results/bow_shock_acoustic_transient_spike.csv) · [Changed transverse flags](results/bow_shock_acoustic_transient_faces.csv) · [Stage statistics](results/bow_shock_acoustic_transient_flags.csv) · [Radial contributions](results/bow_shock_acoustic_transient_layers.csv) · [Analysis](bow_shock_acoustic_transient.py)
