# Guarded corner limiting removes the sharp late spikes on 49³

**The sharp jumps disappeared through t = 32.** With Q > √2 the largest one-step rise in relative density mirror RMS fell by a factor of 1,350. The largest late error fell by a factor of 16.1. A slower rise remained, peaking at t = 29.051 before subsiding.

![Both transverse thresholds with the original and guarded corner limiters](results/bow_shock_49_guarded.png)

The dashed line marks t = 16. Dots mark each curve’s maximum over 16 < t ≤ 32. Mirror RMS compares cell-mean density with both transverse reflections in the 15° nose cone through r = 1.35 R. Both panels use the same logarithmic scale. The [guarded](results/bow_shock_49_guarded.csv) and [original](results/bow_shock_49_long.csv) histories include the initial state and all 6,272 completed steps. Flow time is step / 196.

## Q > √2

| Measure | 16 bisections | 36 bisections with guard |
|---|---:|---:|
| Peak over 7 < t ≤ 16 | 7.93e−11 | 2.10e−11 |
| At t = 16 | 7.93e−11 | 5.35e−12 |
| Peak over 16 < t ≤ 32 | 2.84e−9 at 28.510 | 1.76e−10 at 29.051 |
| Median over 16 < t ≤ 32 | 8.58e−11 | 2.23e−11 |
| Largest one-step rise over 16 < t ≤ 32 | 2.13e−9 | 1.58e−12 |
| Steps above 10⁻⁹ over 16 < t ≤ 32 | 60 | 0 |
| At t = 32 | 1.47e−10 | 1.57e−11 |

The largest one-step rise is the maximum of RMS at step n minus RMS at step n − 1. Scanning all 3,136 late steps catches spikes that shift in time. In the original run the error grew 203-fold in step 4309 alone. With the guard, the largest relative increase in any late step was 3.41%.

| Interval around an earlier burst | Original peak | Guarded peak |
|---|---:|---:|
| 21.75 < t ≤ 22.25 | 1.73e−9 | 1.30e−11 |
| 23.5 < t ≤ 24 | 1.63e−9 | 3.59e−11 |
| 26 < t ≤ 27 | 2.40e−9 | 2.21e−11 |
| 27 < t ≤ 28 | 2.43e−9 | 6.48e−11 |
| 28 < t ≤ 29 | 2.84e−9 | 1.72e−10 |
| 31.75 < t ≤ 32 | 1.65e−9 | 1.57e−11 |

At t = 32 the axial standoff changed from 0.203327309 R to 0.203327313 R and both pressure widths rounded to 1.49175 cells. The [angular roughness](bow_shock_transverse.md#shock-structure), which also detects symmetric striping, was 0.00043743 in both cases.

## Q > 2 control

With the previous transverse threshold, the peak over 16 < t ≤ 32 fell from 3.23e−9 to 3.49e−11. The largest one-step rise fell from 2.09e−9 to 5.06e−13. The number of late samples above 10⁻⁹ fell from 215 to zero. The guarded error was still rising at t = 32. This test covers one mesh, one seed and a finite duration.

## What changed and what stayed fixed

Both runs use the [guarded P1 driver](bow_shock_dg.cpp) at `8d89bdd`. For each failing corner it takes 36 bisections, then backs the limiting scale off by one increment (2⁻³⁶) before scaling the three slopes. The old driver used 16 bisections and no such margin. The [61³ replay](bow_shock_corner.md) isolated a slope quantization error on that mesh. The 49³ comparison changes both the precision and the margin together. It cannot separate their contributions.

For each transverse pressure threshold we use the same headers as in the [previous 49³ study](bow_shock_49_long.md), `85827f0` for √2 and `49ff4bd` for 2. The normal flux blend and acoustic compression criterion stay fixed. The two guarded integrations start at t = 0 with the same Mach 20 inflow and initial density perturbation (MT19937 seed 12345, amplitude 10⁻⁶). Both use SSPRK2, Δt = 1/196, GCC 13.3 on MrCharlie and 12 OpenMP threads per run.

The driver and sensor adapter are identical at `8d89bdd` and `a0f73ac`. A separate 49-step √2 check on Sagan produced identical histories and final cell means byte for byte with the archived headers and with the `a0f73ac` headers. Both guarded builds passed the reflected-corner and near-threshold checks.

Both final dumps had positive density, pressure and tracer throughout. Recomputing mirror RMS from the final density fields reproduced both endpoints within 10⁻¹³ relative tolerance. The minimum cell-mean thermal fraction was 0.00448. Absolute relative mass and energy balance errors including boundary fluxes stayed below 3.89e−14 and 7.90e−14. The thermal minimum refers to the means. We did not log each reconstructed corner in these long runs.

## Reproduction

Use the repository root, GCC with C++23 and OpenMP, Python 3.10 or later, NumPy and Matplotlib 3.6 or later. Adjust the thread count for the available cores. The single reporting edit in the scratch copy writes every completed step. The [analysis script](bow_shock_49_guarded.py) reads the original [two 16-bisection histories](results/bow_shock_49_long.csv) from the repository.

```sh
set -eu
work=$(mktemp -d)
git archive a0f73ac benchmark/bow_shock_dg.cpp benchmark/bow_shock_sensor.hpp |
    tar -xf - -C "$work"
sed -i '/if ((step + 1) % int(std::lround(0.25/d' "$work/benchmark/bow_shock_dg.cpp"
export OMP_NUM_THREADS=1 OMP_PROC_BIND=true OMP_PLACES=cores
for key in sqrt2 q2; do
    revision=85827f0
    if [ "$key" = q2 ]; then revision=49ff4bd; fi
    mkdir "$work/$key"
    git archive "$revision" include | tar -xf - -C "$work/$key"
    (
        cd "$work/$key"
        g++ -Iinclude -O3 -ffp-contract=off -march=native -std=c++23 -fopenmp -DNDEBUG \
            ../benchmark/bow_shock_dg.cpp -o bow
        ./bow --check-corners
        ./bow 49 32 1e-6 sphere 4
    )
done
python3 -B benchmark/bow_shock_49_guarded.py "$work" --output "$work/results"
```
