# Does the mixed Hermite projection damp the rotating star?

**We measured accumulated differences, with no sustained extra damping from the mixed filters over three dynamical times.** At the end, the limited run had $3.55\times10^{-16}K_0$ less kinetic energy than its bypass control with the previous projection and $3.67\times10^{-16}K_0$ more with the mixed projection. The signed difference changed sign eight and nine times, respectively. Both comparisons are for the recovered equilibrium on one mesh and one gravity build. Three dynamical times span only 0.178 rotations, so this cannot establish a secular damping rate.

The [full-rotation follow-up](nodal_hermite_rotation.md) continues these controls to 16.89 dynamical times and tracks spin and moment of inertia separately.

![Density drift and normalized energy differences at each of the 291 accepted steps](results/nodal_hermite_long.png)

## How the differences grew

All four trajectories completed 291 steps on MrCharlie. The two short controls reproduced the [archived audit](results/nodal_hermite_limiter_archive.csv), including its 1,585 and 2,180 hits. Neither those trials nor any long step required a retry, fallback, positivity rescale or thermal shortfall. The [full history](results/nodal_hermite_long.csv) includes every accepted step and both short controls.

All energy entries below are fractions of the initial kinetic energy $K_0$. Positive paired loss means less kinetic energy with limiting. Positive paired heat means greater internal energy with limiting.

| Projection | Dynamical times | Loss with limiter | Loss with bypass | Paired loss | Paired heat | Peak density drift with limiter |
|---|---:|---:|---:|---:|---:|---:|
| Previous | 1 | 3.48e−15 | 3.29e−15 | 1.84e−16 | 7.18e−15 | 2.83e−14 |
| Mixed | 1 | 3.97e−15 | 3.61e−15 | 3.62e−16 | −1.43e−16 | 3.23e−14 |
| Previous | 2 | 7.56e−15 | 7.01e−15 | 5.48e−16 | 8.86e−15 | 4.71e−14 |
| Mixed | 2 | 4.28e−15 | 4.15e−15 | 1.31e−16 | 2.94e−15 | 5.68e−14 |
| Previous | 3 | 6.79e−15 | 6.43e−15 | 3.55e−16 | 4.13e−14 | 5.13e−14 |
| Mixed | 3 | −1.62e−15 | −1.25e−15 | −3.67e−16 | −9.32e−15 | 5.87e−14 |

The largest absolute paired kinetic differences were $1.32\times10^{-15}K_0$ and $5.44\times10^{-16}K_0$. The previous projection's positive final paired heat deserves attention. Both trajectories actually cooled relative to their starts, by $3.01\times10^{-14}K_0$ with limiting and $7.13\times10^{-14}K_0$ without it. With the mixed projection both warmed, and the bypass warmed more. The thermal differences do not track a corresponding loss of rotational energy.

Local changes accumulated even as positive and negative kinetic changes largely canceled. The integrated absolute difference of kinetic energy densities reached $9.56\times10^{-14}K_0$ and $9.32\times10^{-14}K_0$. The final paired density $L^1$ differences were $1.67\times10^{-14}$ and $1.64\times10^{-14}$ of initial mass. The limited stars' energies in the co-rotating frame reached $1.54\times10^{-26}K_0$ and $1.48\times10^{-26}K_0$, corresponding to mass-weighted RMS velocity departures about $1.2\times10^{-13}$ of the original rotational RMS speed. Across all four trajectories the largest relative mass, total energy and angular momentum balance residuals were $1.46\times10^{-15}$, $6.24\times10^{-15}$ and $1.10\times10^{-15}$ or less, each normalized separately.

## Why the short count was misleading

The 37.5% increase in the clipped trial became a 1.10% increase over 231,310,080 eligible face-stage decisions per projection. The mixed projection had fewer hits in both of the first two intervals, followed by more in the third. Its largest withheld density increments grew appreciably in local ULPs while gross withheld mass stayed slightly smaller.

| Face diagnostic | Previous | Mixed |
|---|---:|---:|
| First dynamical time | 133,125 | 132,190 |
| Second dynamical time | 146,201 | 145,909 |
| Third dynamical time | 148,029 | 153,949 |
| All limited faces | 427,355 | 432,048 |
| Up to one ULP | 180,016 | 185,586 |
| Over one through eight ULPs | 191,175 | 196,051 |
| Over eight through 64 ULPs | 56,111 | 49,385 |
| Over 64 ULPs | 53 | 1,026 |
| Maximum ULPs | 64.70 | 144.84 |
| Gross withheld transfer / initial mass | 1.054e−17 | 1.025e−17 |

The withheld increments are small in aggregate, but many exceed one representable spacing. A hit count or ULP threshold alone cannot separate rounding effects from dissipation. The paired energy histories measure their net dynamical effect more directly.

## What was held fixed

We followed the [short rotating-star audit](nodal_hermite_limiter.md) on MrCharlie. The previous and mixed degree-three projections each used $16^3$ cubic Gauss–Lobatto elements, a $32^3$ gravity mesh, 64 independent reciprocal James channels, 24 fixed symmetric cycles, SIMD surface fluxes and smoothing, HLLC, neighbor heat exchange, angular momentum projection and directed transport. The angular velocity was $0.09$ about the $z$ axis. The model is an $n=3/2$ polytrope with vacuum outside the star.

Each projection constructs its own rotating equilibrium and recovers a reference from its integrals. The resulting stars differ slightly. With $t_{dyn}=\sqrt{R_{LE}^3/(G M_0)}$, the previous and mixed stars have dynamical times of 4.1341828523 and 4.1341827228 in code units. We compare at matched multiples of each star's dynamical time. CFL 0.24 gave 97 equal steps per dynamical time. The original clipped $0.01t_{dyn}$ trial is separate from the first $t_{dyn}/97$ step.

Within each pair the limited and bypassed trajectories start with identical data, use the same reference and step sizes, and recompute their own gravity at every stage. The bypass forces only the density limiter factor to one. This factor acts on the entire antidiffusive flux, including energy and momentum. The difference includes later nonlinear evolution and rounding along both trajectories. It cannot isolate truncation error from roundoff or assign a fraction of all hydro dissipation to the limiter.

## Reading the diagnostics

* `on_` and `off_` refer to the limited and bypassed runs relative to their common initial state. Kinetic loss is $(K_0-K)/K_0$. The paired columns use $(K_{off}-K_{on})/K_0$ and $(U_{on}-U_{off})/K_0$ for kinetic loss and thermal gain, respectively. We sum extended-precision differences at each node using the [local energy identity](nodal_hermite_limiter.md#what-the-audit-measures). Positive values indicate less kinetic or more thermal energy in the limited run. Gravity and pressure can exchange energy reversibly.
* `relative_motion` is kinetic energy in the frame rotating at the initial angular velocity divided by $K_0$. The mass, total energy and angular momentum balance residuals account for escaped material and use the corresponding initial magnitude as denominator. Total energy includes self-gravity.
* `drho_max` measures the largest absolute nodal density difference. The density and momentum $L^1$ norms use volume weights and are divided by initial mass and the initial integral of momentum magnitude, respectively.
* A hit counts a face at one Euler stage with $\theta<1$. `le_one`, `le_eight` and `le_64` count hits cumulatively by the larger of the two withheld density increments in units of the local predictor spacing (ULPs). These are individual face contributions before summing incident corrections. `rejected_mass` measures the gross fraction of initial mass whose transfer the limiter withheld in that step, with the SSPRK(10,4) stage weights. It measures internal flux changes. The mass balance measures actual conservation.

## How to reproduce the run

All long runs used GCC 13.3 on MrCharlie and the same CPU gravity library from the [archived limiter audit](nodal_hermite_limiter.md). The previous projection and gravity sources are from `c35acbe`. The mixed projection replaces the two transfer headers with those from `3ddccc6`. The stellar driver and limiter hooks come from `76eb121`. The archived `libgravity.a` was built with GCC 15.2 on Sagan and has SHA-256 digest `55ffcf94a3b16b788725c623eb2328c4f7d119b1eba4c246bd3899415e3f6dc2`. A fresh library can change counts and drift. For a fresh build, regenerate the short reference with the same library and keep that comparison separate.

To check the [published history](results/nodal_hermite_long.csv) and redraw the figure, use Python 3 with Pillow and the DejaVu Sans fonts. Omit `--plot` for a standard-library-only check. Each projection starts with one `phase=check` row. Select `phase=run` for the 291-step time series per projection.

```bash
python3 benchmark/nodal_hermite_long.py benchmark/results/nodal_hermite_limiter_archive.csv \
    benchmark/results/nodal_hermite_long.csv --plot history.png
```

The benchmark uses the tensor contractions of [matrix-free DG evaluation](https://arxiv.org/abs/1711.03590). Changing the order of a floating-point reduction can change the result, as illustrated in [Intel's discussion of consistency](https://www.intel.com/content/dam/develop/external/us/en/documents/pdf/fp-consistency-121918.pdf#page=7). For this experiment the 64 independent James solves run on separate worker workspaces with serial FFTW planning. Deposition skips only completely dry elements and keeps all additions to a cell in order. Each worker gathering a slab reuses the intermediate interpolations shared by several overlapping elements. Every target, including vacuum, receives the same sequence of terms in the same order as the original serial routine. This is a benchmark-only implementation.

The program compares the potential and all acceleration components bitwise against the serial routine on the first field evaluation, the spherical seed. It then constructs the spinning equilibrium, independently advances a short limited and bypassed trial to $0.01t_{dyn}$ and starts both trajectories afresh. The analysis checks this trial against the previously recorded density, face counts, ULP maxima, conservation residuals, energy differences and rejected mass. It requires all steps to be paired with ten stages and no retry, fallback, positivity rescale or thermal shortfall. Bitwise equivalence to serial throughout the long evolution was not tested.

In Bash from the repository root, set `out` to a new scratch directory, `archive` to the directory containing the earlier `libgravity.a` and `cpus` to six allocated logical CPUs. The two cases can run concurrently with disjoint CPU sets. The measurements used 0–2 and 24–26 for the previous projection and 3–5 and 27–29 for the mixed one.

```bash
set -eu
mkdir -p "$out"/{old,mixed}
git archive c35acbe include | tar -C "$out/old" -xf -
git archive 76eb121 benchmark/nodal_star_3d.cpp include/nodal_{stellar,hydro,simd_gravity}.hpp |
    tar -C "$out/old" -xf -
cp -r "$out/old/include" "$out/mixed/"
git archive 3ddccc6 include/nodal_{gravity,reciprocal}.hpp | tar -C "$out/mixed" -xf -
# Historical sources use their own build and environment prefix.
prefix=$(sed -n 's/.*getenv("\([A-Z0-9_]*\)_GRAVITY_HERMITE").*/\1/p' \
    "$out/old/benchmark/nodal_star_3d.cpp")
: "${prefix:?missing Hermite setting in the pinned driver}"
flags=(-O3 -march=native -std=gnu++23 -DNDEBUG -ffp-contract=off -fopenmp
       "-D${prefix}_JAMES" "-D${prefix}_NODAL_MULTIGRID" "-D${prefix}_NODAL_TIMING"
       "-D${prefix}_NODAL_SIMD_GRAVITY" "-D${prefix}_STELLAR_LIMITER_AUDIT")
export "${prefix}_GRAVITY_HERMITE=jet3" "${prefix}_GRAVITY_SMOOTHER=simd" "${prefix}_SURFACE=simd"
export OMP_NUM_THREADS=6 OMP_DYNAMIC=false OMP_PROC_BIND=close OMP_PLACES=threads
export OMP_WAIT_POLICY=passive MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cp benchmark/nodal_hermite_long.{cpp,hpp} "$out/"
for method in old mixed; do
    taskset -c "$cpus" g++ "${flags[@]}" -I"$out/old/benchmark" -I"$out/$method/include" \
        "$out/nodal_hermite_long.cpp" "$archive/libgravity.a" -lfftw3 -o "$out/$method/run"
done
```

For the [full rotation](nodal_hermite_rotation.md#reproduction), continue there with these binaries. To reproduce the three-dynamical-time run, use

```bash
for method in old mixed; do
    taskset -c "$cpus" "$out/$method/run" "$method" > "$out/$method.csv"
done
taskset -c "$cpus" python3 benchmark/nodal_hermite_long.py \
    benchmark/results/nodal_hermite_limiter_archive.csv "$out/old.csv" "$out/mixed.csv" \
    --output "$out/nodal_hermite_long.csv" --plot "$out/nodal_hermite_long.png"
```
