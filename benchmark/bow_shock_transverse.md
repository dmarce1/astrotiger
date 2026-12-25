# Transverse pressure threshold in the 3D Mach 20 bow shock

**Lowering the threshold from 2 to √2 reduced the largest sampled asymmetry over 7 < t ≤ 16 on all four meshes.** At t = 16 the error fell on 25³ and 61³ and rose on 37³ and 49³. All four finished below original HLLC.

![Time histories for original HLLC and both transverse pressure thresholds with late-time detail](results/bow_shock_transverse_mirror.png)

The [transverse detector](../include/transverse_shocks.hpp) tests the pressure ratio Q of adjacent cell means. Earlier damping uses Q > √2 in place of Q > 2. Both controlled solvers still require a velocity drop greater than 6% of the larger sound speed. They blend the normal flux over pressure ratios 1.98–2.02 at the face quadrature points. The [moving Quirk study](moving_quirk.md) explains the choice of √2.

The Mach 20 flow approaches a spherical forebody on a 3D body-fitted grid. Relative mirror RMS compares cell-mean density with its reflections across both transverse axes in the 15° nose cone through r = 1.35 R. Lower values indicate better symmetry.

## Late-time asymmetry

The table gives the largest relative mirror RMS among the 36 samples over 7 < t ≤ 16, with its time. The percentage compares the two controlled peaks. The last column counts how often √2 gave the lower error at the same time.

| Mesh | Original HLLC | Q > 2 | Q > √2 | Peak reduction | Lower with √2 |
|---|---:|---:|---:|---:|---:|
| 25³ | 6.36e−7 at 10.50 | 8.58e−10 at 12.25 | 7.75e−10 at 12.25 | 9.6% | 33/36 |
| 37³ | 8.30e−8 at 9.00 | 7.23e−10 at 13.50 | 6.14e−10 at 13.25 | 15.0% | 19/36 |
| 49³ | 2.73e−5 at 8.50 | 2.04e−10 at 7.25 | 7.93e−11 at 16.00 | 61.2% | 5/36 |
| 61³ | 1.52e−3 at 9.00 | 9.55e−9 at 8.50 | 6.56e−9 at 8.25 | 31.4% | 28/36 |

These samples are spaced by 0.25 flow times. The [earlier 61³ diagnosis](bow_shock_acoustic_transient.md) showed that shorter spikes can fall between them. For both transverse thresholds the largest post-initialization sample over the full run occurred at t = 0.25 on every mesh.

## Final asymmetry

| Mesh | Original HLLC | Q > 2 | Q > √2 |
|---|---:|---:|---:|
| 25³ | 7.24e−9 | 5.88e−10 | 2.05e−10 |
| 37³ | 1.31e−8 | 1.36e−10 | 2.12e−10 |
| 49³ | 2.74e−8 | 3.62e−13 | 7.93e−11 |
| 61³ | 2.07e−4 | 5.11e−10 | 5.79e−11 |

- **25³ and 37³.** At t = 16 the error fell by 65% on 25³ and rose by 56% on 37³. On 37³ the new run passed through a smaller peak near t = 13.25 and then stayed above the previous curve from t = 14.25 onward.
- **49³.** With √2 the error rose from 9.15e−12 at t = 15.25 to 7.93e−11 at t = 16. The final sample was the largest in the late window and 219 times the previous endpoint. It was still 346 times smaller than original HLLC. The [extension through t = 32](bow_shock_49_long.md) shows how that rise subsides and larger bursts follow.
- **61³.** At t = 8.5 the error fell from 9.55e−9 to 5.17e−9. The largest late sample moved to t = 8.25. The endpoint fell by a factor of 8.82. The separate [32-flow-time comparison](moving_quirk.md) covers the subsequent evolution.

### Every-step check on 61³

The independent limiter investigation recorded the same 16-bisection baseline on every step through t = 16. All 64 post-initialization samples shared with this run agreed to a relative tolerance of 10⁻¹⁴. Over 7 < t ≤ 16 its maximum was **7.241e−9 at step 2110** (t = 8.64754), 10.4% above the sampled maximum. Over the matched interval 7 < t ≤ 9.5 this is 41% below the [previous every-step maximum](results/bow_shock_acoustic_transient.csv) of 1.226e−8. The two maxima occurred at different steps. For a direct check, run the same new solver with the reporting condition in the pinned DG driver changed to report after every step.

## Shock structure

![Density in both angular directions near r = 1.12 R on the four meshes](results/bow_shock_transverse_angles.png)

The mirror metric cannot detect symmetric stripes. Angular roughness measures centered second differences of density along both angular directions through r = 1.14 R, normalized by four times the RMS density. Standoff uses the axial pressure midpoint and width uses the 10–90% pressure rise. The first axial cell approximates wall pressure, with p₀ = 0.88198028 as the reference. Each pair gives **original HLLC / Q > √2** at t = 16.

| Mesh | Angular roughness | Standoff / R | Width in cells | Nose pressure error (%) |
|---|---:|---:|---:|---:|
| 25³ | 0.02044 / 0.001255 | 0.20076 / 0.20780 | 0.94 / 1.55 | -2.70 / -10.36 |
| 37³ | 0.02168 / 0.0006896 | 0.20292 / 0.20460 | 0.99 / 1.47 | -1.10 / -7.57 |
| 49³ | 0.01327 / 0.0004376 | 0.20254 / 0.20332 | 0.93 / 1.49 | -3.75 / -5.87 |
| 61³ | 0.00522 / 0.0002908 | 0.20242 / 0.20256 | 1.28 / 1.47 | -3.69 / -4.64 |

Relative to original HLLC, the √2 solver reduced angular roughness by factors of 16–31. The pressure rise remained broader and the nose pressure deficit larger than with original HLLC. Changing the transverse threshold from 2 to √2 shifted standoff by at most 5.5e−6 R, width by less than 0.00018 cells and nose pressure error by less than 0.007 percentage points.

## Verification and reproduction

We reran [original HLLC](https://github.com/dmarce1/astrotiger/tree/0927edc8879890a4f80f6f533a20b0e5edd77cc0) and the √2 solver (`85827f0` with the `5fe15e2` detector) for every mesh. The Q > 2 comparison uses the [archived acoustic run](bow_shock_acoustic.md) at `49ff4bd`. The [P1 DG driver](bow_shock_dg.cpp) and [sphere sensor adapter](bow_shock_sensor.hpp) are identical between those two controlled revisions. The sphere supplies a Boolean transverse flag. Compiling the driver on Sagan against the archived headers and against the pre-threshold revision at `922c95f` gave byte-identical executables. The `--transverse` option pins the driver and sensor adapter to `85827f0` for both solvers, including the same 16-bisection corner limiter.

All eight fresh runs used GCC 13.3 on MrCharlie with 12 OpenMP threads per solver, one socket each. The setup uses γ = 5/3, the corrected corner limiter, SSPRK2 and Δt = 1/(4N). A single MT19937 seed of 12345 sets the initial density perturbation of at most 10⁻⁶ on each mesh. These measurements cover one perturbation per mesh.

The original final cell means matched the earlier run byte for byte on all four meshes, as verified by SHA-256. The updated 61³ history matched all 65 samples of [the independently recorded run](results/moving_quirk_bow.csv) through t = 16 for mirror RMS, standoff, nose pressure, thermal fraction, slope RMS and rescale count. Recomputing the mirror RMS from the final density fields reproduced every endpoint. Both builds passed the reflected-corner, uniform-flow and smooth-advection checks on MrCharlie and Sagan. The sampled mass and energy balances include boundary fluxes. The absolute relative errors stayed below 3.63e−14 in mass and 6.33e−14 in energy. The minimum thermal fraction was 0.002765.

Run from the repository root with GCC, OpenMP, NumPy and Matplotlib. Choose a fresh scratch directory and adjust the thread count to your allocation.

```sh
work=$(mktemp -d)
OMP_NUM_THREADS=1 python3 benchmark/bow_shock.py --transverse "$work" --output "$work/results"
```

The runner also supports `--only old`, `--only new` and `--only analysis` for separate stages. The CSVs use `old` for original HLLC and `new` for the √2 run. The summary gives the largest post-initialization sample in `mirror_peak` and the largest sample over 7 < t ≤ 16 in `late_peak`.

[Summary](results/bow_shock_transverse.csv) · [Histories](results/bow_shock_transverse_history.csv) · [Smooth-flow checks](results/bow_shock_transverse_checks.csv) · [61³ density and angular cut](results/bow_shock_transverse.png) · [Previous Q > 2 histories](results/bow_shock_acoustic_history.csv)
