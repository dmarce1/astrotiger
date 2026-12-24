# Where the 49³ bow shock loses symmetry

The [original P1 DG sphere results](results/bow_shock_dg_before/bow_shock_dg.csv) used an order-dependent corner limiter. It introduced a small, reproducible difference between mirror partners even under uniform initial conditions. The HLLC **normal** pressure-ratio test magnified that difference once the shock nearly stopped moving. The transverse detector agreed on both sides throughout the interval studied.

**Follow-up.** The [four-mesh rerun](bow_shock_dg.md) now computes the bound for each failing corner on [0, 1] and takes the minimum over corners. A gradual flux transition also reduced amplification in short replays. Its effects on other shock and contact problems remain untested.

![Reflection history and replays from the same state](results/bow_shock_symmetry.png)

## How the difference starts

In the benchmark at `21524ff`, each failing corner got 16 bisections with the previous corner's scale θ as the upper endpoint. If that scale already works at the next corner, every midpoint passes. The original algorithm still multiplies θ by 65535/65536. Mirroring permutes the Gauss lanes used to enumerate the corners, so two reflected cells can leave the limiter with different slopes. The limiter preserves the means. The next flux evaluation converts the slope discrepancy into a density difference.

- In the uniform run the relative density mirror RMS in the 15° nose cone went from 2.26 × 10⁻¹⁴ after step 167 to 3.32 × 10⁻¹⁰ after step 168. At t = 1 it was 1.15 × 10⁻⁸.
- Replaying from step 140 with the four angular corner visits reversed changed the t = 1 density field by 1.62 × 10⁻⁸ in relative L² over that cone. Reflecting the reversed result in both angles reduced that difference to 2.47 × 10⁻¹³. The asymmetry follows the visit order.
- Keeping the same 16 bisections, but starting each at 1 and reducing the results by minimum, gave 7.37 × 10⁻¹⁵ at t = 1. This change belongs to the benchmark. [The nodal implementation](../include/nodal_hydro.hpp#L235-L256) checks the current bound before shrinking it and uses a different 24-iteration search.

## How a small difference grows

Starting from the uniform baseline at t = 7.75, I compared both transverse reflections at all four points of every face near the nose, for both stages of all 147 steps through t = 8.5. The monitored region includes angular offsets through ±8 cells in each direction and one-based outer cell indices 3 through 11 in radius. The 15° cone used for density RMS is smaller. The diagnostic accounts for the reflected Gauss lane and the flux sign if the face normal reverses.

1. At the second stage of step 1548, the first differing normal decisions appeared just outside the cone. At angular offsets (−6, +4) and (+6, +4), the ratios max(pL,pR)/min(pL,pR) were 2.000001631 and 1.999998114. Both pairs of traces were compressive. The [threshold](../include/transverse_shocks.hpp#L9-L12) is strictly greater than 2. The [normal branch](../include/euler_state.hpp#L260-L276) widens the acoustic bounds and suppresses the contact contribution. The two pointwise mass fluxes differed by 0.11714 in freestream units. Both transverse flags were false.
2. During the second stage of step 1574 a radial pair inside the cone at (−6, +1) and (+6, +1) had ratios 2.000001539 and 1.999974191. The mass flux difference was 0.11004 across the reflected pair. The face lies between radial cells 8 and 9, at r = 1.20408 R. In that step the mirror RMS jumped from 7.25 × 10⁻⁷ to 6.04 × 10⁻⁵.
3. Across the replay window, the trace recorded 2,944 radial and four angular point comparisons with different normal decisions. No transverse flags disagreed. These are repeated comparisons over time and across both reflections, not counts of distinct faces.

## Controlled replays

All rows start with exactly the same DG means and slopes at t = 7.75 and RMS 1.32 × 10⁻⁷. For the last two rows only, linearly interpolate the full numerical flux between the normal control off and on for compressive radial traces within the specified band. Leave the transverse flags, limiter and flux elsewhere unchanged.

| Change after t = 7.75 | RMS at 8 | RMS at 8.25 | RMS at 8.5 |
|---|---:|---:|---:|
| None | 9.05e−7 | 6.90e−5 | 7.05e−5 |
| Independent corner bounds | 9.01e−7 | 6.90e−5 | 7.05e−5 |
| Blend from 1.98 to 2.02 | 1.65e−7 | 2.50e−7 | 2.71e−7 |
| Blend from 1.90 to 2.10 | 1.65e−7 | 2.47e−7 | 2.72e−7 |

Correcting the limiter late leaves the existing disturbance in the solution. Smoothing the radial decision reduced the t = 8.5 RMS by about 260×. These controls distinguish the source of the disturbance from its amplification. [Wakimura et al.](https://arxiv.org/abs/2106.01872) investigated arithmetic symmetry in high-order shock capturing. [Simon and Mandal](https://arxiv.org/abs/1803.04954) used a differentiable pressure sensor to control HLLC antidiffusion. The linear blends here are diagnostic experiments with AstroTiger's two flux paths.

## Changing only the corner search from t = 0

Both initial conditions used the unmodified shock-controlled flux throughout. “Seeded” is the original ±10⁻⁶ density perturbation. The baseline is the controlled run in the earlier DG comparison. The table gives relative mirror RMS.

| Initial density | Baseline at 8.25 | Independent at 8.25 | Baseline at 16 | Independent at 16 |
|---|---:|---:|---:|---:|
| Uniform | 6.90e−5 | 2.16e−14 | 7.03e−5 | 1.49e−14 |
| Seeded | 6.90e−5 | 9.66e−11 | 7.03e−5 | 2.24e−9 |

With independent corner searches, the uniform error stayed below 2.65 × 10⁻¹⁴ at every completed step. The seeded error stayed below 3.19 × 10⁻⁹ from t = 7.75 through 16. The shock standoff changed by less than 3 × 10⁻⁸ R in either comparison at t = 16. The pressure width stayed at 1.491 cells and angular roughness stayed at 0.000438 to the precision shown. The first-cell pressure still undershoots the analytic stagnation value by 5.87%.

This diagnosis applies to 49³ with the benchmark's specific limiter. It does not establish whether similar effects occur in the application's nodal solver. The [corrected limiter](bow_shock_dg.cpp#L209-L239) retains the production HLLC flux unchanged.

## Reproduction

The [instrumentation patch](bow_shock_symmetry.patch) targets the exact 21524ff sources. Apply it only in a scratch copy. The diagnostic binary uses the pressure-ratio override solely for the two flux-blending experiments. The independent-corner branch searches from 0 to 1 for every failed corner and assigns `theta = std::min(low, theta)` after each search. The original branch instead searches from 0 to the current θ and assigns `theta = low`.

Run these commands from the repository root with GCC 15, OpenMP and GNU patch. Use a thread count within the available allocation.

```sh
set -eu
repo=$(pwd)
work=$(mktemp -d)
git archive 21524ff include benchmark/bow_shock_dg.cpp | tar -xf - -C "$work"
cd "$work"
patch -p1 < "$repo/benchmark/bow_shock_symmetry.patch"
g++ -Iinclude -std=c++23 -O3 -fopenmp -march=native -ffp-contract=off -DNDEBUG benchmark/bow_shock_dg.cpp -o probe
export OMP_NUM_THREADS=1
unset TRACE SNAP WIDTH SAVE INDEPENDENT REVERSE
SAVE=1 ./probe 49 16 0 baseline 4
./probe 49 16 1e-6 seeded 4
INDEPENDENT=1 ./probe 49 16 0 independent 4
INDEPENDENT=1 ./probe 49 16 1e-6 seeded_independent 4
SNAP=baseline140.snap ./probe 49 1 0 early 4
SNAP=baseline140.snap REVERSE=1 ./probe 49 1 0 reverse 4
export SNAP=baseline1519.snap
TRACE=1 ./probe 49 8.5 0 replay 4 > switches.csv 2> flags.csv
INDEPENDENT=1 ./probe 49 8.5 0 late_independent 4
WIDTH=0.02 ./probe 49 8.5 0 narrow 4
WIDTH=0.10 ./probe 49 8.5 0 wide 4
```

Use only snapshots from the same binary, mesh and initial condition. The face trace writes the zero-based step index, stage (0 or 1), face direction (0, 1, 2 for α, β, radial), reflection axis, angular offsets, one-based right cell radial index, Gauss lane, two pressure ratios, two compressive velocity differences, two normal flags, two transverse flags and the absolute mass-flux difference. It logs mismatches with flux difference above 10⁻⁹. The separate counts file records all mismatches by step, stage, face direction and reflection axis, followed by the maximum mass-flux difference for that group. Add one to the raw step index for the completed step shown in the replay table.

The original uniform trace through t = 9 agreed with the archived quarter-time samples. The independent uniform run was continued from its t = 8.25 state and matched the overlapping values through t = 9. Replay comparisons use the evolved fields and reflection diagnostics. The original scratch snapshots omitted cumulative boundary balances, so the reproduction patch also saves those counters. The plot omits exact zeros on the logarithmic axis.

[Full-duration samples](results/bow_shock_symmetry.csv) · [Every replay step](results/bow_shock_symmetry_replay.csv) · [Figure](results/bow_shock_symmetry.png)
