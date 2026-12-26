# Tuning the first and third derivatives in reciprocal Hermite gravity

The [resolved-wavenumber comparison](nodal_hermite_spectrum.md) uses the coefficients recorded here at `44d3603` as its baseline. The results below describe that earlier update.

On the centered $32^3$ sphere, the new degree-3 projection reduces peak force error by 3.75% and RMS error by 4.93%. On a shifted sphere held out of tuning, the reductions are 6.76% and 5.41%. Degree 3 now has the lowest RMS error on both fine meshes. Degree 2 still has the lower peak of the two. Repeated field timings show no measurable change in cost.

The comparison starts from the [two-phase moment projection](nodal_hermite_projection.md) at `d2029a8`. Its gravity code matches `ceb84b6`. In the CSVs, `old` denotes that two-phase projection and `new` denotes the tuned projection.

Only the independent `jet1` through `jet3` transfers change. They use the same 8, 27 and 64 fourth-order James solves with 24 symmetric cycles, the same number of grid points per row and the same contraction loops. The [implementation](../include/nodal_reciprocal.hpp) changes the coefficients during setup. The single-solve Hermite, ordinary multipole, default gravity and hydro algorithms are unchanged.

## Constraints and coefficients

The two-phase derivation defines $T=(2I-P-P^T)/4$ for a unit shift $P$, with $z=h\partial_x$. Each interior filter takes the form $(1-T)^p$ times a polynomial in $T$. Since $T^3=-z^6/64+O(z^8)$, the free part of the cubic coefficient of $F_1$ controls short wavelengths without affecting powers zero through five. All averaging factors, lower coefficients and gains are retained for this row.

| Radius | Free part before | Free part after |
|---:|---:|---:|
| 4 | 1 | 1/2 |
| 5 | 4 | −4 |
| 6, degree 1 or 2 | 12 | 12 |
| 6, degree 3 | 12 | 45/4 |

Degree 3 also changes the difference filter $E$ coupling the first and third channels. Keep $c=q_{31}/q_{11}$ and $\beta=c/4$ fixed. Subtract $64\gamma=24$ from its cubic coefficient, with $\gamma=3/8$. On a full row this gives

$$
E = z^2 + \gamma z^6 + O(z^8).
$$

The upper channel response is $(F_3^2(Q_3-cQ_1)+\beta F_3 E Q_1)/(p_3+A)$, where $A=\beta q_{11}$ and $p_3=q_{33}-c q_{13}$. Its seventh-power numerator changes by $A\gamma+(2p_3+A)\Delta b_3$. Use

$$
\Delta b_3=-\frac{A\gamma}{2p_3+A}
$$

in the quartic term of $F_3$. This preserves the upper smooth moments through power seven and both deposited phases through power five. The production rows still shorten near the box boundary. In particular, radius 3 and radius 4 truncate the third channel before the cubic term. The full-row proof does not apply to compact rows.

Each deposition remains the volume-weighted transpose of its own potential return. Thus the same symmetric inverse yields the same discrete work identity. No global binding-energy correction is introduced.

## Tuning and validation

[Deserno and Holm](https://arxiv.org/abs/cond-mat/9807100) study RMS mesh-force error. [Bailly and Bogey](https://acoustique.ec-lyon.fr/publi/bailly_eccomascfd06_635.pdf) discuss finite-wavelength optimization of discrete operators. We found no direct reference for this coupled nodal transfer. We swept the free coefficients with fixed support using the centered sphere and Fourier response. We also inspected several radial profiles during selection. Changing the normalization of the third derivative was excluded from the final choice. The chosen coefficients balance peak and RMS force error. The sweep is empirical and does not establish a global optimum.

For an interior DG element of width $2h$, take $h=1$ and a unit density mode $\exp(ikx)$. The deposited grid modes have wavenumbers $k$ and $k+\pi$. The [regression](../tests/test_nodal_gravity.cpp) applies the fourth-order Poisson symbol to both, then compares the returned acceleration at all four LGL nodes with $i\exp(ikx)/k$. The peak relative errors for degree 3 are

| Elements per wavelength | Old | New |
|---:|---:|---:|
| 3 | 0.084697 | 0.074902 |
| 4 | 0.014432 | 0.011275 |
| 5 | 0.003174 | 0.002095 |

### Centered sphere used for tuning

The source is $\rho=\max(1-r^2,0)^4$ with $4\pi G=1$ in a cube of side 3. There are $M^3$ Q3 elements and $(2M)^3$ gravity points. The [centered measurements](results/nodal_hermite_odd_fields.csv) include absolute potential and individual derivative errors. Peak force covers all nodes and Cartesian components, and RMS weights each component and each trace equally.

| Degree | M | Old peak | New peak | Change | Old RMS | New RMS | Change |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 8 | 7.8775e-04 | 7.3703e-04 | -6.439% | 1.1874e-04 | 1.0764e-04 | -9.346% |
| 1 | 16 | 4.0932e-05 | 3.7631e-05 | -8.064% | 5.3699e-06 | 5.3328e-06 | -0.690% |
| 1 | 32 | 2.1779e-06 | 2.1779e-06 | +0.000% | 2.3587e-07 | 2.3588e-07 | +0.001% |
| 2 | 8 | 9.1301e-04 | 8.0215e-04 | -12.142% | 1.2493e-04 | 1.2024e-04 | -3.758% |
| 2 | 16 | 4.7816e-05 | 4.1902e-05 | -12.368% | 5.8262e-06 | 5.7194e-06 | -1.833% |
| 2 | 32 | 2.0009e-06 | 2.0009e-06 | +0.000% | 2.0814e-07 | 2.0814e-07 | -0.002% |
| 3 | 8 | 9.9166e-04 | 8.5144e-04 | -14.140% | 1.4425e-04 | 1.3961e-04 | -3.218% |
| 3 | 16 | 5.2884e-05 | 4.6085e-05 | -12.857% | 6.2666e-06 | 5.6180e-06 | -10.350% |
| 3 | 32 | 2.3355e-06 | 2.2478e-06 | -3.752% | 2.1820e-07 | 2.0743e-07 | -4.933% |

At $32^3$, degree 3 reduces its RMS error slightly below degree 2 while its peak remains 12.3% larger. The largest degree-3 error moved from $(0,0,0.9375)$ to a point near $(0.026,0.068,1.005)$, up to symmetry. The error at the former peak dropped from $2.3355\times10^{-6}$ to $2.2365\times10^{-6}$. The center $zzz$ error fell by 66%, 73% and 53% in mesh order. Some mixed derivatives grew, including the degree-1 $xyz$ error on the coarsest mesh by 9.0%. Degrees 1 and 2 have the same full rows as before, so their finest-grid peaks stayed fixed.

### Shifted sphere held out of tuning

After coefficient selection we moved the center to $(h/4,h/2,3h/4)$ with the same box, nodal sampling and analytic solution. The [shifted measurements](results/nodal_hermite_odd_shifted.csv) use the same definitions.

| Degree | M | Old peak | New peak | Change | Old RMS | New RMS | Change |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 8 | 4.9556e-03 | 4.9547e-03 | -0.018% | 1.6304e-04 | 1.5772e-04 | -3.264% |
| 1 | 16 | 1.9034e-04 | 1.9034e-04 | +0.000% | 6.2486e-06 | 6.1729e-06 | -1.212% |
| 1 | 32 | 2.3533e-06 | 2.3533e-06 | +0.000% | 2.3479e-07 | 2.3480e-07 | +0.003% |
| 2 | 8 | 4.9701e-03 | 4.9672e-03 | -0.058% | 1.7328e-04 | 1.7137e-04 | -1.102% |
| 2 | 16 | 1.9943e-04 | 1.9943e-04 | +0.000% | 7.2292e-06 | 7.0768e-06 | -2.109% |
| 2 | 32 | 2.8806e-06 | 2.8806e-06 | +0.000% | 2.0413e-07 | 2.0414e-07 | +0.003% |
| 3 | 8 | 4.9995e-03 | 4.9954e-03 | -0.083% | 1.9180e-04 | 1.8913e-04 | -1.390% |
| 3 | 16 | 2.0222e-04 | 2.0223e-04 | +0.005% | 7.9075e-06 | 7.2825e-06 | -7.903% |
| 3 | 32 | 3.2980e-06 | 3.0752e-06 | -6.756% | 2.1290e-07 | 2.0138e-07 | -5.410% |

At the finest resolution degree 3 improved both measures and had the smallest RMS of all three degrees. The peak still exceeded degree 2. At the two coarser resolutions the peak changed by less than 0.1%, including a small increase at 16³. Differences between the centered and shifted tests show that the residual force error still depends on the position of the surface relative to the grid.

## Reciprocity, recovery and stellar evolution

The [moment and exchange tests](../tests/test_nodal_gravity.cpp) keep the original normalization checks and tolerances. The exchange test now includes a degree-3 case on nine DG elements per axis padded to a 32³ gravity grid, exercising full-width rows. The separate [compact-source test](nodal_hermite.md#reciprocity-and-smooth-field-accuracy) on eight elements per axis measured relative reciprocity defects of 2.37e−16, 3.43e−16 and 1.01e−16 in degree order.

All 91 focused Release tests passed with the tuned transfer on both the AMR tree at `1b83836` and the subsequent rotation merge at `f64d636`. These include the degree-1 recovery check. Additional recovery checks on `1b83836` passed with maximum density mismatches of 1.24e−14 and 9.77e−15 for degrees 2 and 3. All 15 nodal gravity unit tests passed with AddressSanitizer, UndefinedBehaviorSanitizer and leak detection enabled.

The previous projection reproduced all nine centered field records and all 66 stellar correctness records from the earlier comparison at printed precision. All 132 stellar runs completed without time-step retries, fallbacks or thermal shortfalls. All 66 scalar/SIMD pairs agreed at printed precision on step and stage counts, interior and limiter counts, peak density change and both balance errors.

The [stellar runs](results/nodal_hermite_odd.csv) cover LLF and HLLC at 8³ for the discrete equilibrium, kick, boost, prescribed rotation and recovered rotation. The 16³ case advances the recovered HLLC rotator one step. Each old/new pair uses the same hardware thread, with the first method alternating by case and driver. The two projections can produce different discrete equilibria and limiter counts. The [recovery test](check_recovery.cpp) reads the gravity correction counter directly. The reciprocal stellar driver omits that column because its evolution skips the global binding adjustment. Density drift below includes the stationary and rotating equilibria. Mass and energy errors cover all cases.

| Largest absolute error | Old | New |
|---|---:|---:|
| Equilibrium density drift | 3.664e-15 | 3.220e-15 |
| Relative mass balance | 5.723e-16 | 6.447e-16 |
| Relative total energy balance | 1.467e-15 | 2.077e-15 |

## Timing on Sagan

The performance comparison uses matching builds from `d2029a8` with only the transfer header changed. Hardware was a Ryzen 9 3900X with GCC 15.2 and FFTW 3.3.10. The driver used `-O3 -DNDEBUG -std=gnu++23 -march=native -ffp-contract=off`, four lanes in the SIMD hydro driver, and the same gravity library with SIMD smoothing. Integration tests were rebuilt after the AMR merge.

### Field evaluation

Each [sample](results/nodal_hermite_odd_solve.csv) measures deposition, solves including James screening, and return of potential and acceleration. We reserved both hardware threads of physical core 9 and ran on CPU 9 only. Other cores were shared. The four passes ran in old, new, new, old order. Each mesh and degree discarded a warmup per pass, then alternated the independent and single-solve modes for six repetitions each. Table entries are medians of twelve solves in milliseconds. Ratios divide tuned time by baseline time. Raw files use seconds.

| M | Degree | Old jet | New jet | Ratio | Old single | New single | Ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1 | 73.49 | 73.39 | 0.999 | 8.08 | 8.05 | 0.996 |
| 8 | 2 | 252.70 | 251.00 | 0.993 | 9.23 | 9.05 | 0.981 |
| 8 | 3 | 588.52 | 587.37 | 0.998 | 9.16 | 9.12 | 0.995 |
| 16 | 1 | 768.10 | 766.20 | 0.998 | 52.62 | 52.56 | 0.999 |
| 16 | 2 | 2585.55 | 2577.45 | 0.997 | 62.28 | 62.04 | 0.996 |
| 16 | 3 | 6079.02 | 6045.28 | 0.994 | 62.20 | 61.56 | 0.990 |

All six median jet times stayed within 0.7% of the baseline. The unchanged single-solve control moved by up to 1.9%. These data do not establish a speed change.

### Stellar advance

Times are seconds summed over ten 8³ cases or one 16³ case per row. Hydro covers the rest of the advance after subtracting gravity. The ten cases require 440 field evaluations per driver, degree and projection, and the single 16³ case requires ten. The raw `wall_s` also includes setup and equilibrium construction. These are single runs on shared cores with active siblings. The isolated repeated measurements above are better for comparing operator cost.

| M | Degree | Driver | Old hydro | New hydro | Old gravity | New gravity | Old advance | New advance | Gravity ratio | Advance ratio |
|---:|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1 | scalar | 3.548 | 3.361 | 38.382 | 36.119 | 41.930 | 39.480 | 0.941 | 0.942 |
| 8 | 1 | simd | 2.066 | 2.038 | 37.676 | 37.126 | 39.742 | 39.165 | 0.985 | 0.985 |
| 8 | 2 | scalar | 4.088 | 4.092 | 168.509 | 168.219 | 172.597 | 172.311 | 0.998 | 0.998 |
| 8 | 2 | simd | 2.503 | 2.510 | 168.412 | 167.738 | 170.915 | 170.249 | 0.996 | 0.996 |
| 8 | 3 | scalar | 4.228 | 4.153 | 403.334 | 395.991 | 407.562 | 400.144 | 0.982 | 0.982 |
| 8 | 3 | simd | 2.490 | 2.511 | 387.253 | 395.309 | 389.743 | 397.820 | 1.021 | 1.021 |
| 16 | 1 | scalar | 1.168 | 1.178 | 10.871 | 10.958 | 12.039 | 12.136 | 1.008 | 1.008 |
| 16 | 1 | simd | 0.635 | 0.635 | 10.317 | 10.342 | 10.952 | 10.977 | 1.002 | 1.002 |
| 16 | 2 | scalar | 1.139 | 1.152 | 35.000 | 34.876 | 36.139 | 36.028 | 0.996 | 0.997 |
| 16 | 2 | simd | 0.640 | 0.630 | 36.690 | 34.749 | 37.330 | 35.378 | 0.947 | 0.948 |
| 16 | 3 | scalar | 0.836 | 1.023 | 50.498 | 63.891 | 51.334 | 64.914 | 1.265 | 1.265 |
| 16 | 3 | simd | 0.624 | 0.624 | 77.729 | 78.300 | 78.353 | 78.924 | 1.007 | 1.007 |

Across the ten 8³ cases, median gravity time ratios for each degree and driver ranged from 0.998 to 1.006. Individual ratios ranged from 0.587 to 1.265. The 16³ scalar degree-3 case spent 50.50 s and 63.89 s in gravity. Its hydro time also rose from 0.836 s to 1.023 s, even though the hydro code was unchanged. The workload on the sibling thread varied during the experiment. These single pairs cannot isolate the cost of changing the coefficients. We discarded incomplete pairs after interruptions and ran both members again.

## Reproduction

Use two complete source copies of `d2029a8`, with `include/nodal_reciprocal.hpp` from `44d3603` replacing its counterpart in the second copy. Build the [same Release targets](nodal_hermite_independent.md#reproduction) with `ASTROTIGER_JAMES=ON`. Use `old` and `new` for the build directories and `old_src` and `new_src` for the source copies. Run these commands from the updated checkout with an available CPU assigned to `cpu`. Use the same updated field driver with both sets of headers to enable the off-center check.

```sh
for mode in old new
do
  g++ -O3 -DNDEBUG -std=gnu++23 -march=native -ffp-contract=off -DASTROTIGER_JAMES \
    -I"${mode}_src/include" benchmark/nodal_hermite_fields.cpp \
    "$mode/libgravity.a" -lfftw3 -o "$mode/fields"
  for d in 1 2 3
  do
    taskset -c "$cpu" "$mode/fields" jet$d --rms
    taskset -c "$cpu" "$mode/fields" jet$d --shifted
  done
done
for pass in old1 new1 new2 old2
do
  taskset -c "$cpu" "${pass%?}/fields" timing > "$pass.csv"
done
taskset -c "$cpu" python3 benchmark/nodal_hermite_timing.py \
  new/nodal_star_multigrid new/nodal_star_multigrid_simd stellar.csv \
  --reference old/nodal_star_multigrid old/nodal_star_multigrid_simd \
  --cases 0 1 2 3 4 5 6 7 8 9 10
```

The [timing script](nodal_hermite_timing.py) calls its two methods `reference` and `jet`. The archived stellar CSV labels them `old` and `new` and includes extra thermal diagnostics. Run the following against a Release build of the updated checkout with testing enabled.

```sh
ctest --test-dir build -R '^(Gravity|NodalGravity|NodalHydro)\.' --output-on-failure
for d in 1 2 3
do
  ASTROTIGER_GRAVITY_HERMITE=jet$d taskset -c "$cpu" build/nodal_star_simd_checks
done
```
