# The 61³ bow shock alternates between two flux decisions

In the [corrected P1 DG comparison](bow_shock_dg.md), shock-controlled HLLC amplifies the seeded asymmetry when reflected traces fall on opposite sides of the **normal pressure-ratio cutoff**. Once the shock settles, the same four reflected comparisons inside the nose cone disagree in the second SSPRK stage on every step. Their on/off decisions alternate with a period of two steps. The pressures and densities themselves still vary.

![Density mirror RMS, alternating pressure ratios and spatial location of the mismatch](results/bow_shock_61.png)

The white dashed curve marks the 15° measurement cone. The map shows the RMS of the density differences over two reflection axes and two radial layers, in freestream density units. The cyan circles mark eight columns at offsets (±3, ±7) and (±7, ±3) from the axis. Their centers are at 14.895°. At t = 16, **99.04%** of the squared density difference in the cone came from those eight columns in radial cells 10 and 11. Larger local differences outside the cone are visible on the map. All relative mirror RMS values below use the original cone through 1.35 R.

## What triggered the growth

The seeded run uses the same ±10⁻⁶ perturbation, MT19937 seed 12345, corrected corner limiter, Δt = 1/244 and pinned HLLC as the four-mesh study. The instrumented run reproduced all 65 archived mirror samples exactly and the six final cell-mean fields bit for bit. With uniform initial density, the final mirror RMS was 3.34 × 10⁻¹², compared with 2.34 × 10⁻⁵ with the perturbation. The uniform error grew late, so this control establishes sensitivity to the seed through t = 16 only.

For compressive traces, the [pressure comparison](https://github.com/dmarce1/astrotiger/blob/b0ca724b7d545c4c4c92f6c70137dd36c60d0416/include/transverse_shocks.hpp#L9-L12) tests whether the larger pressure exceeds twice the smaller one. A true [normal flag](https://github.com/dmarce1/astrotiger/blob/b0ca724b7d545c4c4c92f6c70137dd36c60d0416/include/euler_state.hpp#L260-L276) expands the wave-speed bounds to include both acoustic cones and disables the contact contribution in this flux configuration. Across a reflected pair, tiny pressure differences can therefore produce large mass-flux differences. This is the Boolean shock-control path in `b0ca724`. The optional ADC variants on later branches were not used.

| Completed step | Flow time | Angular offsets of first trace | Pressure ratios across reflection | Absolute mass-flux difference |
|---:|---:|---|---:|---:|
| 1794 | 7.35246 | (−7, −6) | 1.999999928 / 2.000000333 | 0.116230 |
| 1820 | 7.45902 | (−5, −6) | 2.000000052 / 1.999999939 | 0.110313 |
| 2037 | 8.34836 | (−3, −7) | 1.999879379 / 2.001649509 | 0.110569 |
| 3904 | 16 | (−7, +3) | 2.003962555 / 1.994755314 | 0.111682 |

- All four examples are radial, at r = 1.204918 R between cells 10 and 11. Both traces were compressive and the transverse flags were false. At steps 1794 and 2037 the reflection flips the second angular offset. At 1820 and 3904 it flips the first.
- Some early threshold crossings have little effect. At step 291 the two logged radial discrepancies inside the cone had mass-flux differences below 2.1 × 10⁻⁸. The first radial mismatch above 0.01 in the monitored region was at step 1794, outside the cone. At step 1820 the first-stage mismatch at 15.19° accompanied a rise from 5.44 × 10⁻⁸ to 6.56 × 10⁻⁷ in the cone.
- At step 2037 the first radial mismatches above 0.01 inside the cone occurred on two reflected pairs during the second stage. The relative mirror RMS jumped from 2.96 × 10⁻⁶ to 3.12 × 10⁻⁵. The first transverse disagreement anywhere in the monitored region came later, at step 2123. The peak measured every step was 6.82 × 10⁻⁵ at t = 11.1844. Sampling every 0.25 as in the original study gives 4.39 × 10⁻⁵ at t = 10.
- From step 2929 through 3904, all 3,904 logged radial mismatches in the cone came from four fixed comparisons. At each pair, the larger ratio switched sides on all 975 transitions. Both traces stayed compressive, the ratios stayed between 1.9939 and 2.0065 and the absolute mass-flux difference stayed between 0.1114 and 0.1122. The transverse flags agreed and were off at those points.

## Controlled replays

The [49³ diagnosis](bow_shock_symmetry.md) used a linear transition to test the role of the hard cutoff. These replays apply the same experiment to compressive radial traces. For a ratio Q between 1.98 and 2.02, use the full flux with normal control off plus (Q − 1.98)/0.04 times the difference between the on and off fluxes. Keep the transverse flag fixed for both evaluations. Elsewhere retain the usual flux. Every replay restores all DG means and slopes from the corresponding seeded state.

| Start | Stop | Change during replay | Unchanged RMS at stop | Replay RMS at stop |
|---|---|---|---:|---:|
| 8.25 | Step 2037 | Four points in stage 2 of step 2037 only | 3.12e−5 | 3.27e−6 |
| 8.25 | 8.5 | All radial faces | 1.54e−5 | 9.03e−7 |
| 6.5 | 16 | All radial faces | 2.34e−5 | 2.38e−9 |
| 12 | 16 | All radial faces | 2.34e−5 | 1.28e−8 |
| 12 | 16 | Eight radial faces at k = 11 | 2.34e−5 | 7.29e−6 |

**Onset.** In the four-point test, both runs had identical mirror histories up to step 2036. At step 2037, the replay changed only the outer angular Gauss point on the four radial faces at (±3, ±7). The two reflected pairs kept identical input states across both runs. The mass-flux differences fell from 0.11057 and 0.11058 to 0.00486 and 0.00464. Comparing all six final means cell by cell showed changes only in the eight cells touching those four faces. This isolates the large jump at that step.

**Persistence.** Starting the blend on all radial faces at t = 6.5 reduced the final error by about 9,860×. Even after the alternating pattern developed, starting at t = 12 reduced the final error by 1,826×. Restricting the change to the eight radial faces reduced it by only 3.22×. That replay reached 1.28 × 10⁻⁶ at t = 15.25 and rose again to 7.29 × 10⁻⁶, with 91.03% of the squared error still on those columns in layers 10 and 11. The eight faces explain where the error concentrates, but treating those faces alone leaves a much larger residual. The all-radial tests moved the final shock midpoint by less than 1.5 × 10⁻⁶ R. The early replay's error grew again in the last samples, so the reductions are endpoint measurements.

[Simon and Mandal](https://arxiv.org/abs/1803.04954) use a differentiable pressure-ratio sensor to control selected HLLC antidiffusion terms. [Wakimura et al.](https://arxiv.org/abs/2106.01872) examine arithmetic sources of numerical symmetry breaking. Here the full-flux blend is a diagnostic intervention specific to the measured cutoff. These tests leave the solver unchanged and do not establish a production transition width, performance on other problems or stability at later times.

## Reproduction

Run from the repository root using GCC with C++23, OpenMP, NumPy, Matplotlib and GNU patch. The archived `daaa035` include tree is identical to `b0ca724`. The [instrumentation patch](bow_shock_61.patch) is for the scratch copy only. Use the same executable, grid and perturbation for restarts. Keep the thread count within your allocation.

```sh
set -eu
repo=$(pwd)
work=$(mktemp -d)
git archive daaa035 include benchmark/bow_shock_dg.cpp | tar -xf - -C "$work"
cd "$work"
patch -p1 < "$repo/benchmark/bow_shock_61.patch"
g++ -Iinclude -std=gnu++23 -O3 -fopenmp -march=native -ffp-contract=off -DNDEBUG benchmark/bow_shock_dg.cpp -o probe
export OMP_NUM_THREADS=1
unset TRACE SNAP WIDTH SAVE SINGLE EIGHT
./probe --check-corners
TRACE=1 SAVE=1 ./probe 61 16 1e-6 seeded 4 >seeded.events 2>seeded.counts
./probe 61 16 0 uniform 4
SNAP=seeded1586.snap WIDTH=0.02 ./probe 61 16 1e-6 early 4
SNAP=seeded2928.snap WIDTH=0.02 ./probe 61 16 1e-6 late 4
SNAP=seeded2928.snap WIDTH=0.02 EIGHT=1 ./probe 61 16 1e-6 eight 4
export SNAP=seeded2013.snap TRACE=1
./probe 61 8.5 1e-6 unchanged 4 >unchanged.events 2>unchanged.counts
WIDTH=0.02 ./probe 61 8.5 1e-6 mid 4 >mid.events 2>mid.counts
./probe 61 8.34836065573771 1e-6 direct 4 >direct.events 2>direct.counts
WIDTH=0.02 SINGLE=1 ./probe 61 8.34836065573771 1e-6 single 4 >single.events 2>single.counts
python3 "$repo/benchmark/bow_shock_61.py" "$work" --output "$work/results"
```

The analysis script requires Python 3.10 or newer. The runs here used GCC 13.3 on MrCharlie with 12 threads per run. The two localization options were added to the diagnostic binary after recording the baseline. The unchanged restarts check the trajectory with both builds. The analysis checks the saved baseline from this experiment, so a different floating-point trajectory can fail that comparison.

The trace covers the two RK stages and two transverse reflections for all three face directions. The first face in each comparison has angular offsets within ±10 and one-based radial index 2 through 18. Its partner accounts for the reflected face index, quadrature lane and oriented flux. The counts include repeated point comparisons, including both lane orders on a reflection plane. The event log lists only disagreements with mass-flux difference above 10⁻⁹. The trace recomputes the raw Boolean test even when a blend is used. Switch statistics refer to the unblended seeded run.

The event columns are completed step, zero-based RK stage, face direction (0, 1, 2 for the two angular directions and radius), reflection axis, angular offsets i and j, radial index, lane, two pressure ratios, two velocity compressions, two normal flags, two transverse flags and absolute mass-flux difference. Counts in the histories cover the preceding 0.25 flow times over the entire monitored region. Blank cells precede the replay start or follow its end.

[Histories](results/bow_shock_61.csv) · [Step replay](results/bow_shock_61_replay.csv) · [Final 12 steps](results/bow_shock_61_switches.csv) · [Analysis](bow_shock_61.py)
