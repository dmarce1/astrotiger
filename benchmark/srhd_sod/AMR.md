# Relativistic Sod with patch AMR

The single-core measurements at `49e4a5e` support two comparisons,
[HLLC versus HLL on both meshes](solver_comparison/README.md) and
[patch AMR versus uniform grids](#patch-amr-versus-uniform-grids).
The original AMR solver comparison below uses the separate `4633fe5` measurements.

**HLLC reached the same density error in 7.8–15.5% less time.** HLL was
faster for matching velocity or pressure. At equal wall time, HLLC reduced
density error by 3.0–6.2% and increased velocity and pressure errors by
2.7–5.2% and 3.1–5.8%, respectively.

## Ratios at equal accuracy and equal cost

Each solver has three measured pairs of median wall time and integrated
L₁ error per field. Between adjacent resolutions we interpolate linearly
in log time and log error. We divide HLLC by HLL only where both have
data. The dashed line marks parity. The purple curve is the pointwise
cube root of the product of the three ratios on their common interval.
The plots retain every change of slope, including both solvers' middle
resolutions. No curve is extrapolated.

![HLLC over HLL median runtime at equal L₁ error](amr_results/runtime_ratio.png)

| Field | Shared target L₁ range | HLLC / HLL runtime |
| --- | ---: | ---: |
| Rest density | 0.00513024–0.01876241 | 0.8452–0.9221 |
| Velocity | 0.00432371–0.01616112 | 1.0809–1.1408 |
| Pressure | 0.00389209–0.01496013 | 1.0894–1.1572 |
| Geometric mean | 0.00513024–0.01496013 | 1.0027–1.0606 |

![HLLC over HLL L₁ error at equal median runtime](amr_results/error_ratio.png)

All fields share the interval **1.056623–37.482861 s** at equal runtime.
The geometric mean of the error ratios falls from 1.0260 to 0.9978 and
crosses 1 at an interpolated 24.36 s. The 0.22% advantage at the long
end is small relative to the variation in the timings. Five trials and
three resolutions give little precision for that crossover. Matching each
field to the same target error uses three different pairs of runtimes.
The two geometric means therefore answer different questions.

## Patch AMR versus uniform grids

Both meshes used AstroTiger `49e4a5e` on Sagan CPU 8. Within each solver,
divide the patch value by the uniform value. Ratios below one favor AMR.

AMR used less wall time at equal error and gave lower error at equal
wall time for all three fields throughout the measured overlaps.
At L₁ = 0.010, the geometric mean runtime ratio was **0.6959 for HLL
and 0.6928 for HLLC**. At 30 seconds, the geometric mean error ratio
was **0.7971 for HLL and 0.8009 for HLLC**.

![AMR over uniform runtime at equal L₁ error for HLL and HLLC](mesh_comparison/runtime_ratio.png)

![AMR over uniform L₁ error at equal runtime for HLL and HLLC](mesh_comparison/error_ratio.png)

### Matched measurements

Each entry is the median wall time in seconds, followed by the observed
minimum and maximum. All five measurements per case were retained.

| Mesh | Finest equivalent | HLL seconds (min–max) | HLLC seconds (min–max) |
| --- | ---: | ---: | ---: |
| Uniform | 64² | 1.0274 (1.0223–2.0525) | 1.1546 (1.0989–1.8507) |
| Uniform | 128² | 8.6433 (8.5179–12.0364) | 9.1678 (9.0513–15.1966) |
| Uniform | 256² | 76.9692 (76.0793–123.1633) | 80.7474 (79.0282–129.6938) |
| Patch AMR | 64² | 0.9347 (0.9232–1.3895) | 0.9923 (0.9802–1.0033) |
| Patch AMR | 128² | 5.5336 (5.4551–9.1865) | 5.8808 (5.8043–8.5997) |
| Patch AMR | 256² | 35.3071 (34.8177–55.1940) | 37.3226 (37.0710–61.2268) |

Both builds used GCC 15.2, `-O3 -DNDEBUG -march=native`, double precision,
one HPX worker and the same solver source snapshot. Five rounds ran
serially. In each round, all four solver/mesh combinations ran in
separate processes, each evolving 64², 128² and 256² in that order.
The two meshes ran back to back for each solver. Each case occupied
every launch position once over the first four rounds. Round five
repeated the first order. The timing tables record the round as `pair`
and the process order as `position`.

The launcher checked the CPU affinity of each process's live threads
after every width. Both sibling slots (8 and 20) were reserved for this
comparison among AstroTiger jobs. A separate low-priority process used
CPU 20 during the first two rounds. As a sensitivity check, the median
of just the last three rounds differed from the five-run median by at
most 4.71% (uniform HLLC at 64²) and by at most 2.10% in the other cases.
The plots use median `wall_s`, including construction, evolution, checks
and final planar output. HPX startup and shutdown are outside the timer.

The physical setup, exact solution and AMR settings are described below.
The AMR bases are 32², 64² and 128² with one synchronized 2:1 level.
Both levels were active on every AMR step. All five profiles for each
case matched byte for byte. Across all runs the maximum conserved-integral
drift was below 4.4 × 10⁻¹³ and the largest transverse discrepancy below
9.0 × 10⁻¹⁵. Doubling quadrature from 128 to 256 points changed every
error integral by less than 0.00027%.

[Uniform timings](mesh_comparison/uniform/timings.csv) ·
[AMR timings](mesh_comparison/amr/timings.csv) ·
[Uniform errors](mesh_comparison/uniform/errors.csv) ·
[AMR errors](mesh_comparison/amr/errors.csv)

### Interpolation

The figures interpolate between measured points in log–log space.
Each field uses the overlap of the two meshes for that solver.
The geometric mean is the pointwise cube root of the product of the
density, velocity and pressure ratios over their shared interval.
At equal error, each field is matched independently.

| Geometric mean | Shared interval | Ratio at low → high endpoint |
| --- | ---: | ---: |
| HLL runtime | L₁ 0.00513024–0.01496013 | 0.4979 → 0.8527 |
| HLLC runtime | L₁ 0.00475170–0.01509902 | 0.4857 → 0.8247 |
| HLL error | 1.0274–35.3071 s | 0.9637 → 0.7901 |
| HLLC error | 1.1546–37.3226 s | 0.9428 → 0.7915 |

The [runtime ratios](mesh_comparison/runtime_ratio.csv) and
[error ratios](mesh_comparison/error_ratio.csv) include the endpoints
and every change of slope. Regenerate the figures and tables from the
new archives with the following command from the repository root.

```sh
python3 benchmark/srhd_sod/mesh_ratio.py benchmark/srhd_sod/mesh_comparison
```

To repeat the runs on Linux, choose one available CPU and reserve its
sibling. The following commands build both drivers from the pinned
revision and use the analysis scripts from the current checkout.

```sh
b=benchmark/srhd_sod
work=$(mktemp -d)
rev=$(git rev-parse 49e4a5e)
git archive "$rev" include src/amr_hydro.cpp src/util.cpp "$b" | tar -x -C "$work"
for mesh in uniform amr; do
  mode=OFF
  if test "$mesh" = amr; then mode=ON; fi
  cmake -G Ninja -S "$work/$b" -B "$work/build/$mesh" \
    -DCMAKE_BUILD_TYPE=Release -DSOD_PATCH_AMR="$mode"
  cmake --build "$work/build/$mesh" --parallel 1
done
out="$work/measurements"
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
taskset -c 8 python3 "$b/matched_timing.py" "$work/build" "$out" --revision "$rev"
python3 "$b/compare.py" "$out/uniform"
python3 "$b/compare.py" "$out/amr"
python3 "$b/mesh_ratio.py" "$out" --input "$out"
```

The [earlier cross-core comparison](mesh_comparison/cross_core) used
the [uniform archive](results) at `f83bd51` on CPU 7 and the
[AMR archive](amr_results) at `4633fe5` on CPU 11. Those separate
measurements are retained for the original HLLC/HLL comparisons.


## Original AMR measurements at `4633fe5`

| Base → finest equivalent | Final active cells | HLL median (s) | HLLC median (s) | Change |
| --- | ---: | ---: | ---: | ---: |
| 32² → 64² | 3,712 | 0.9348 | 1.0566 | +13.03% |
| 64² → 128² | 14,080 | 5.7981 | 6.1990 | +6.91% |
| 128² → 256² | 40,960 | 37.4829 | 38.8006 | +3.52% |

| Finest | Solver | Steps | Density L₁ | Velocity L₁ | Pressure L₁ |
| --- | --- | ---: | ---: | ---: | ---: |
| 64² | HLL | 63 | 0.020246 | 0.016161 | 0.014960 |
| 64² | HLLC | 63 | 0.018762 | 0.016220 | 0.015099 |
| 128² | HLL | 126 | 0.010236 | 0.007968 | 0.007443 |
| 128² | HLLC | 126 | 0.009506 | 0.008071 | 0.007528 |
| 256² | HLL | 252 | 0.005130 | 0.004262 | 0.003822 |
| 256² | HLLC | 251 | 0.004752 | 0.004324 | 0.003892 |

[All 30 timings and mesh diagnostics](amr_results/timings.csv) ·
[Full precision errors](amr_results/errors.csv) ·
[Errors versus median runtime](amr_results/error_vs_time.png) ·
[Profiles against the exact solution](amr_results/profiles.png)

## Original AMR setup and checks

The [benchmark driver](patch_sod.cpp) at AstroTiger `4633fe5` uses the
production periodic 2D patch solver, third-order modal DG, SSPRK(3,3),
γ = 5/3 and c = 1. It evolves the [same two mirror waves](README.md#exact-solution)
to t = 0.125 as the uniform comparison. For related relativistic shock
tube tests with conservative AMR see [Zhang & MacFadyen, RAM](https://arxiv.org/abs/astro-ph/0505481).

- One synchronized 2:1 refinement level starts from the projected base
  solution. Relative jumps in D or E − D of at least 0.08 trigger refinement,
  with 0.04 for retention. Two-cell tiles leave part of the 32² base coarse
  even after buffering. The hierarchy is reconsidered every four steps.
  Both levels were active on every step of every trial. Both solvers changed
  layout 2, 6 and 11 times after initial refinement, ending with 3, 3 and
  5 patches. At 256² they updated 7,925,760 and 7,884,800 cells respectively.
- Five serial pairs ran on Sagan (Ryzen 9 3900X), CPU 11 with sibling 23
  reserved, one HPX worker, GCC 15.2.0, double precision, Release
  `-O3 -DNDEBUG -march=native`. Each process ran one solver in ascending
  width order. The first solver alternated between pairs. Other work used
  other cores. The median of `wall_s` includes setup, adaptation, evolution,
  checks and final profile writing. It excludes process and HPX startup.
  The original uniform timings were collected separately.
- Within each solver and width, all five profiles matched byte for byte.
  The largest absolute conserved-integral drift was 2.01 × 10⁻¹³. The largest
  transverse discrepancy or discarded mode was below 9.0 × 10⁻¹⁵.
  At 64² both production CLI checkpoints (Release with `-O1`) matched
  the recorded x modes across all rows to within 1.2 × 10⁻¹⁵.
- Each CSV row gives the start index `i` and width `span` in finest cells,
  then three Legendre coefficients each for Sₓ, D and E − D. The analyzer
  verifies a complete, disjoint partition and integrates on the actual
  leaf intervals. It splits at cell faces, exact wave fronts and contact
  windows, with the [same primitive recovery and reference checks](README.md#how-the-errors-were-measured).
  Doubling Gauss–Legendre quadrature from 128 to 256 points changed
  every integral by less than 0.00027%.

## Reproduce the original AMR comparison

From the repository root, with HPX, HDF5, Silo, NumPy and Matplotlib,
use the pinned solver and the analysis scripts in this archive. Choose
an available physical core and reserve its sibling during timing.

```sh
work=$(mktemp -d)
b=benchmark/srhd_sod
git archive 4633fe5 include src/amr_hydro.cpp src/util.cpp "$b" | tar -x -C "$work"
cmake -S "$work/$b" -B "$work/build" -DCMAKE_BUILD_TYPE=Release -DSOD_PATCH_AMR=ON
cmake --build "$work/build" --parallel 2
out="$work/data"
APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset -c 11 \
  python3 "$b/timing.py" "$out/timings.csv" --build "$work/build" --pairs 5 --amr --archive "$out"
python3 "$b/plot.py" "$out"
python3 "$b/plot.py" --runtime "$out"
```

To regenerate the figures without new simulations, use a fresh directory.

```sh
b=benchmark/srhd_sod
out=$(mktemp -d)
cp "$b"/amr_results/*.csv "$out/"
python3 "$b/timing.py" "$out/timings.csv" --summary
python3 "$b/plot.py" "$out"
python3 "$b/plot.py" --runtime "$out"
```
