# The 49³ bow shock through 32 flow times

**The rise at t = 16 subsides, then larger bursts appear.** With the transverse pressure threshold Q > √2, relative density mirror RMS finishes at 1.47e−10, 1.86 times its value at t = 16. The largest burst after t = 16 reaches 2.84e−9. The median falls across the final three two-unit intervals. Even the lowest value in those six flow times exceeds the earlier endpoint.

The [guarded corner replay](bow_shock_49_guarded.md) removes the sharp late jumps with both transverse thresholds.

![Relative density mirror RMS on the 49³ mesh with both transverse pressure thresholds](results/bow_shock_49_long.png)

The dashed line marks the end of the [four-mesh comparison](bow_shock_transverse.md). The dotted line gives the √2 error there. Both panels use logarithmic vertical scales. The upper panel magnifies the later part of the √2 run. The [CSV](results/bow_shock_49_long.csv) gives the initial values and every completed step for both thresholds. Divide the step by 196 for flow time.

## When the error grows

- **The original rise fades.** From 7.93e−11 at t = 16, the error reaches 9.72e−11 at t = 16.607, then falls to 2.23e−12 at t = 21.25.
- **Later spikes are abrupt.** In step 4309 (t = 21.985), the error jumps from 7.69e−12 to 1.56e−9. It peaks at 2.84e−9 in step 5588 (t = 28.510). Sampling every 0.25 as before would give a maximum of 1.85e−9 at t = 27.75 over the extension.
- **The late decline has interruptions.** The median falls from 5.24e−10 to 2.36e−10 to 1.82e−10 in successive two-unit intervals from t = 26. A spike at t = 31.816 reaches 1.65e−9. Every step from t = 26 through t = 32 stays above the t = 16 value.

The table uses all 392 steps in each interval, excluding the left endpoint and including the right.

| Flow time | Q > √2 median | Q > √2 peak | Q > 2 median | Q > 2 peak |
|---:|---:|---:|---:|---:|
| 16–18 | 4.88e−11 | 9.72e−11 | 1.16e−12 | 1.86e−12 |
| 18–20 | 1.87e−11 | 2.84e−11 | 8.73e−13 | 1.05e−12 |
| 20–22 | 4.96e−12 | 1.73e−9 | 2.01e−13 | 3.92e−13 |
| 22–24 | 7.86e−11 | 1.63e−9 | 8.26e−13 | 1.42e−12 |
| 24–26 | 8.15e−11 | 1.15e−10 | 1.76e−12 | 3.22e−12 |
| 26–28 | 5.24e−10 | 2.43e−9 | 4.04e−11 | 1.56e−9 |
| 28–30 | 2.36e−10 | 2.84e−9 | 1.94e−11 | 9.18e−11 |
| 30–32 | 1.82e−10 | 1.65e−9 | 1.07e−9 | 3.23e−9 |

With the previous Q > 2 threshold, the error remains below 3.23e−12 over 16 < t ≤ 26. It later reaches 3.23e−9 at t = 31.939 and finishes at 3.13e−9. Over the extension, the √2 run has a 12% lower peak and 95% less error at t = 32, yet its error is higher on 2,742 of 3,136 steps (87%). The endpoint comparison is sensitive to when the bursts occur.

The √2 run's axial shock standoff varies by just 1.11e−5 R over 16 ≤ t ≤ 32. The first axial cell's pressure varies by 2.99e−5 in freestream ram-pressure units. This is a single seeded experiment. The time history alone cannot identify what triggers a spike or determine stability beyond t = 32.

## Verification

Both runs start from the same Mach 20 inflow with a relative density perturbation bounded by 10⁻⁶ (MT19937 seed 12345). The solver uses P1 DG, SSPRK2, Δt = 1/196 and the 16-bisection corner limiter. These runs predate the [guarded corner refinement tested on 61³](bow_shock_corner.md). The transverse pressure detector uses Q > √2 at `85827f0` and Q > 2 at `49ff4bd`. The acoustic compression criterion and the normal pressure transition are the same in both. Mirror RMS compares cell-mean density against reflections across both angular axes inside the 15° nose cone through r = 1.35 R.

The saved fields omit DG slopes, so we integrated from t = 0. On MrCharlie with GCC 13.3 and 12 OpenMP threads per run, the six cell means at t = 16 matched the respective earlier binary dumps byte for byte by SHA-256. All 65 common samples of mirror RMS, standoff, nose pressure, minimum thermal fraction, slope RMS and rescale count matched the [√2](results/bow_shock_transverse_history.csv) and [Q > 2](results/bow_shock_acoustic_history.csv) histories exactly. Recomputing mirror RMS from the final densities reproduced both endpoints. Both builds passed the corner checks. The maximum absolute relative balance errors including boundary fluxes were below 4.14e−14 in mass and 7.50e−14 in energy. The minimum thermal fraction was 0.00448 in both runs.

## Reproduction

Use a fresh scratch directory, GCC with C++23 and OpenMP, GNU patch, Python 3.10 or later, NumPy and Matplotlib 3.6 or later. The [patch](bow_shock_49_long.patch) only changes output in a scratch copy of the pinned driver. Adjust the thread count to your allocation. The [analysis](bow_shock_49_long.py) checks the archived samples exactly, so floating-point differences on other platforms can cause a check to fail.

```sh
set -eu
repo=$(pwd)
work=$(mktemp -d)
git archive 85827f0 benchmark/bow_shock_dg.cpp benchmark/bow_shock_sensor.hpp | tar -xf - -C "$work"
(cd "$work" && patch -p1 < "$repo/benchmark/bow_shock_49_long.patch")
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
(cd "$work" && sha256sum -c - <<'SUMS'
e368ecc8799215205dcac324d3023e4b7520041f64d318e7adfe1c56eb6309f1  sqrt2/sphere_half.bin
23a610cb626934995ef386cd97bf342b4bcff68f5fa478b1825fffd5ad2f1642  q2/sphere_half.bin
SUMS
)
python3 -B benchmark/bow_shock_49_long.py "$work" --output "$work/results"
```
