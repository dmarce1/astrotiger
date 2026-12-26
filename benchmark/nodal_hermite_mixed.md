# Mixed derivative filters for reciprocal degree-three Hermite gravity

The degree-three space-diagonal peak fell **8.29%**, from 0.089241 to 0.081843. The axial response was unchanged to roundoff. Degree two still has a smaller space-diagonal peak (0.07062). The degree-three RMS on that diagonal is smaller than degree two's. These are infinite-grid force errors over the resolved radial band.

The reference is the [previous full transfer](nodal_hermite_spectrum.md) at `c35acbe`. The new projection changes the first-derivative weights inside mixed degree-three tensor channels. Both builds use the same CPU James solver, fourth-order stencil and hydro implementation at that revision. The [production transfer](../include/nodal_reciprocal.hpp) and [nodal setup](../include/nodal_gravity.hpp) choose the rows once per channel, outside the contractions. CSVs label the reference `old` and the mixed filters `new`.

## What changed

Use the [original basis and normalization](nodal_hermite_spectrum.md#coefficients). For a channel with derivative orders $(j,b,c)$, this table applies to the $j=1$ factor. Permute the indices for the other two factors. The (1,1,2) channel uses the second row twice, (1,0,3) uses the last row once and (0,0,1) uses the first row once.

| Transverse orders | Cubic | $a$ | $b$ | $g_0$ | $g_2$ |
|:---|---:|---:|---:|---:|---:|
| Both zero | −2.5 | −1968 | −944 | 3.75 | −880 |
| At least one first derivative | 0.885 | −4080.0287 | 364.3528 | 3.4153 | −899.6426 |
| Only second or third derivatives and possibly a zero | 6.5107 | −1051.299 | 1150.4519 | 3.1381 | −1390.6127 |

* **Axial accuracy.** A constant transverse density deposits zero into each nonzero derivative channel on both quadrature phases. In the uniform interior this removes every changed term from the axial response, including the alternating image. Boundary closures and vacuum padding can break transverse translation invariance in a finite box.
* **Moments.** Only coefficients of the existing high-order stencil basis change. The free cubic multiplies $T^3(1-T)^3$, where $T=(2I-P-P^T)/4$. The skew term starts at power seven and the even couplings at eight and ten. The factors $1/32$ and $769/15360$ in the odd coupling retain the alternating cancellations. The [moment argument](nodal_hermite_spectrum.md#moment-checks) therefore holds for each row separately. The tests compare both phases through power five and check the added upper return stencils through powers six and seven. All shortened stencils retain their original coefficients.
* **Reciprocity.** Each tensor channel $j$ uses its own value map $B_j$ for the return and $B_j^T W$ for deposition, with $W$ the DG volume weights in grid-cell units. The map $A=\sum_j B_j S B_j^T W$ obeys $WA=A^T W$ for a symmetric solve $S$. This identity holds for a channel-dependent choice of rows. The slopes differentiate the selected bases. The number of James solves stays at 64 and no thermal correction is added.
* **Storage.** For $M$ DG elements per side, the degree-three independent projection allocates two additional tables of $M$ one-dimensional rows when the gravity grid supports radius six. This adds $2M$ transfers, each with eight arrays of sixteen doubles and two integers. The same tables are shared across all three axes. Degrees one and two, compact grids, single-solve Hermite, and the default trilinear projection need no additional rows.

## Fitting and validation

[Hamilton and Bilbao](https://doi.org/10.1121/2.0000455) used directional plane waves to optimize three-dimensional stencils. [Deserno and Holm](https://arxiv.org/abs/cond-mat/9807100) studied force-error estimates for particle-mesh solvers. We found no direct precedent for these reciprocal Hermite filters with isolated-sphere constraints.

We optimized the relative peak of the returned [111] force with a weight of 0.025 on each of the [110] and [123] relative peaks. The fit used six equally spaced radii from 0.44 to 1 times the axial element Nyquist frequency. It constrained the other two peaks and a band RMS estimate in all three directions (half weight at the upper endpoint). The two mixed rows start from the pure row, with coefficient increments scaled by (3, 320, 200, 1, 110). The selected run used a quadratic penalty of $3\times 10^{-5}$ on the sum of squares of the ten scaled increments. The symmetric selection preserves axial accuracy analytically.

The eight sphere constraints bound peak and RMS force errors by the reference values for both centered and shifted density at $16^3$ and $32^3$. Both positions are **tuning data**. We approximated the force using the isolated fourth-order lattice Green function and linearized its error field near the original projection. Sequential least squares programming (SLSQP) steps used the RMS quadratic form and samples near the largest errors or sensitivities. We corrected the bounds using the nonlinear errors, rounded the coefficients to four decimal places, and checked the full fields. This is a local fit. The production James solves provide a separate check of that model on the same data.

## Wave sweep

The [wave driver](nodal_hermite_response.cpp) explicitly sums each tensor channel and all eight image combinations in the same order for both builds. The [measurements](results/nodal_hermite_mixed_waves.csv) use 480 equally spaced positive magnitudes through $|k|h=\pi/2$, with $h$ the gravity spacing. Peak and RMS refer to the relative vector force error over all frequencies and 64 nodal traces. The cutoff is radial and excludes the outer corners of the Cartesian Nyquist cube. Directions [210], [311], [322] and [443] were held out of the fit.

| Direction | Old peak | New peak | Change | Old RMS | New RMS | Change |
|:----|----:|----:|----:|----:|----:|----:|
| 100 | 0.434443 | 0.434443 | +0.00% | 0.112310 | 0.112310 | +0.00% |
| 110 | 0.184851 | 0.177305 | -4.08% | 0.035655 | 0.035516 | -0.39% |
| 111 | 0.089241 | 0.081843 | -8.29% | 0.013367 | 0.013148 | -1.64% |
| 123 | 0.192157 | 0.188473 | -1.92% | 0.045045 | 0.044876 | -0.38% |
| 210 | 0.247222 | 0.248144 | +0.37% | 0.073135 | 0.073045 | -0.12% |
| 311 | 0.259646 | 0.259848 | +0.08% | 0.076512 | 0.076430 | -0.11% |
| 322 | 0.134626 | 0.128841 | -4.30% | 0.027532 | 0.027315 | -0.79% |
| 443 | 0.104633 | 0.098623 | -5.74% | 0.017373 | 0.017119 | -1.46% |

The largest axial difference across the 480 printed peak and RMS pairs was below $10^{-18}$. The two lower degrees matched exactly. The peaks along [210] and [311] rose by 0.37% and 0.08%, while RMS decreased in every oblique direction. Some individual frequencies also get worse. At 60.42% of Nyquist on [111], the peak over traces rises from 0.001504 to 0.001714 (13.94%). This is below the maximum over the band for that direction.

![Percent change in peak force error by frequency for the fitted and held-out directions](results/nodal_hermite_mixed.png)

The plot omits the first five samples in each direction, where the ratio is sensitive to roundoff. All 480 contribute to the table.

## Production sphere results

The [field driver](nodal_hermite_fields.cpp) uses $4\pi G=1$ and $\rho=\max(1-r^2,0)^4$ in a cube of side 3. The gravity mesh has $2M$ cells along each axis. The shifted density is displaced by $(1/4,1/2,3/4)$ gravity spacings. Peak is the largest absolute force component error and RMS counts every Cartesian component and LGL trace equally. These are the degree-three cases where the projection changed.

| Center | $M$ | Old peak | New peak | Change | Old RMS | New RMS | Change |
|:--|--:|--:|--:|--:|--:|--:|--:|
| Centered | 16 | 3.9602129e-05 | 3.9596970e-05 | -0.01303% | 4.4714504e-06 | 4.4712818e-06 | -0.00377% |
| Centered | 32 | 1.7883363e-06 | 1.7880365e-06 | -0.01677% | 1.9813363e-07 | 1.9810777e-07 | -0.01305% |
| Shifted | 16 | 2.0212864e-04 | 2.0212815e-04 | -0.00024% | 6.8356320e-06 | 6.8354860e-06 | -0.00213% |
| Shifted | 32 | 2.1234925e-06 | 2.1223493e-06 | -0.05384% | 1.9045921e-07 | 1.9045196e-07 | -0.00381% |

The [centered](results/nodal_hermite_mixed_fields.csv) and [shifted](results/nodal_hermite_mixed_shifted.csv) measurements include all three degrees and the compact $8^3$ controls. Force improvements are small and all eight constraints hold. The constraints apply to the returned force. The independently normalized mixed derivative errors can increase. At $16^3$, the centered maximum $yz$ and $xyz$ errors increase by 11.43% and 5.91%. At $32^3$, $yz$ improves at both positions, but $xyz$ is 2.48% worse at the center and 4.35% worse when shifted. The pure derivative errors are unchanged.

## Timing

All timings used pinned hardware threads on Sagan with other tasks sharing the machine. We used 24 fixed symmetric cycles and the SIMD smoother.

### Consecutive pairs

The [paired driver](nodal_hermite_pair.cpp) uses one compiled solver, buffers and contraction code. It constructs both tables outside the measurement. The [96 timings](results/nodal_hermite_mixed_pair.csv) on CPU 19 omit the warm-up pair and alternate the first method in each of eight pairs. Ratios below one indicate a faster mixed build. The ratio column takes the median of the eight **individual** ratios.

| $M$ | Degree | Old median (ms) | New median (ms) | Median new/old | Pair range |
|--:|--:|--:|--:|--:|--:|
| 8 | 1 | 104.34 | 103.70 | 0.9907 | 0.9805–1.0058 |
| 8 | 2 | 347.97 | 348.59 | 0.9965 | 0.9881–1.0057 |
| 8 | 3 | 826.33 | 824.65 | 0.9987 | 0.9877–1.0018 |
| 16 | 1 | 910.10 | 911.02 | 1.0003 | 0.9546–1.0104 |
| 16 | 2 | 3069.40 | 3065.95 | 0.9993 | 0.9837–1.0183 |
| 16 | 3 | 6135.84 | 5145.52 | 1.0001 | 0.7255–1.0082 |

During the fourth $16^3$ degree-three pair, solve times dropped from about 7.2 to 5.1 seconds, coinciding with the sibling thread becoming idle. The old and new populations have different medians because of this transition. All eight pairs are included. The median paired ratio is 1.0001.

### Separate builds

The [288 timings](results/nodal_hermite_mixed_solve.csv) measure the field solve including deposit, screening and return. CPU 7 ran alone on its physical core with sibling 19 reserved. Runs alternated the independent and single-solve modes within each pass. The pass order was old, new, new, old. The table gives median milliseconds over 12 samples per configuration and the ratio of medians.

| $M$ | Degree | Old independent | New independent | Ratio | Old single | New single | Ratio |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 8 | 1 | 71.50 | 70.93 | 0.992 | 7.85 | 7.73 | 0.986 |
| 8 | 2 | 239.70 | 237.00 | 0.989 | 8.93 | 8.82 | 0.987 |
| 8 | 3 | 572.01 | 565.34 | 0.988 | 8.98 | 8.84 | 0.984 |
| 16 | 1 | 731.53 | 738.03 | 1.009 | 50.50 | 51.03 | 1.011 |
| 16 | 2 | 2474.68 | 2494.35 | 1.008 | 60.03 | 60.56 | 1.009 |
| 16 | 3 | 5942.52 | 5973.30 | 1.005 | 60.10 | 60.52 | 1.007 |

The changed case takes 0.5% longer in these separate runs. Its unchanged single-solve control takes 0.7% longer. Between the paired comparison and control variation, the measurements do not establish a speed change.

### Stellar runs

The [stellar measurements](results/nodal_hermite_mixed.csv) pair old and new on one hardware thread per case and driver. They include equilibrium, kick, boost, prescribed rotation and recovered rotation on $8^3$ with LLF and HLLC, then one $16^3$ HLLC step with recovered rotation. Both drivers request SIMD surface treatment where supported. Only degree three on $16^3$ activates the mixed rows in this matrix. The table sums advance seconds over ten compact cases or one full case. Setup is excluded from the advance and included in the CSV wall time.

The stellar reference was rebuilt at `c35acbe`. The historical results in `nodal_hermite_spectrum.csv` came from an earlier solver build. The thermal minima or other numerical diagnostics differ at printed precision in all 66 reference records, including 30 different limiter counts. All comparisons here use fresh runs of both projections.

| $M$ | Degree | Driver | Old hydro | New hydro | Old gravity | New gravity | Old advance | New advance | Gravity ratio | Advance ratio |
|--:|--:|:---|--:|--:|--:|--:|--:|--:|--:|--:|
| 8 | 1 | scalar | 3.615 | 3.609 | 41.476 | 41.666 | 45.091 | 45.276 | 1.005 | 1.004 |
| 8 | 1 | simd | 2.298 | 2.243 | 41.237 | 41.712 | 43.535 | 43.954 | 1.012 | 1.010 |
| 8 | 2 | scalar | 3.805 | 3.866 | 140.689 | 143.417 | 144.494 | 147.283 | 1.019 | 1.019 |
| 8 | 2 | simd | 2.604 | 2.455 | 155.616 | 149.393 | 158.220 | 151.848 | 0.960 | 0.960 |
| 8 | 3 | scalar | 3.950 | 4.006 | 358.190 | 360.008 | 362.140 | 364.014 | 1.005 | 1.005 |
| 8 | 3 | simd | 2.299 | 2.473 | 318.504 | 352.665 | 320.803 | 355.138 | 1.107 | 1.107 |
| 16 | 1 | scalar | 0.850 | 0.875 | 6.172 | 6.253 | 7.021 | 7.128 | 1.013 | 1.015 |
| 16 | 1 | simd | 0.467 | 0.467 | 6.198 | 6.251 | 6.665 | 6.718 | 1.009 | 1.008 |
| 16 | 2 | scalar | 1.186 | 1.051 | 33.695 | 29.686 | 34.882 | 30.737 | 0.881 | 0.881 |
| 16 | 2 | simd | 0.672 | 0.467 | 33.703 | 20.842 | 34.374 | 21.310 | 0.618 | 0.620 |
| 16 | 3 | scalar | 1.207 | 1.210 | 83.842 | 82.011 | 85.049 | 83.221 | 0.978 | 0.979 |
| 16 | 3 | simd | 0.655 | 0.668 | 72.029 | 84.078 | 72.685 | 84.746 | 1.167 | 1.166 |

On the changed $16^3$ case, scalar gravity took 83.84 s before and 82.01 s after. SIMD gravity took 72.03 s before and 84.08 s after. This is a single pair per driver on a shared machine. Ratios on unchanged compact cases range from 0.593 to 1.518. The opposite changes, variation on compact controls, and repeated field timings limit what we can infer about speed. An interrupted scalar degree-two compact case was rerun in full on the same thread. Only the completed pair is included.

The two drivers agree on the $16^3$ degree-three limiter count, which rises from 1,585 to 2,180 across the ten stages. Peak density drift in the same test falls from $9.16\times10^{-16}$ to $6.66\times10^{-16}$. The energy-balance residual rises from $2.95\times10^{-18}$ to $2.47\times10^{-16}$. This comparison is for one recovered stellar step. It cannot establish long-time behavior.

The [limiter audit](nodal_hermite_limiter.md) reproduces these counts with the original gravity library and compares each projection with a replay that bypasses the density limiter.

## Validation

The [gravity tests](../tests/test_nodal_gravity.cpp) cover the actual production table routing, both deposit phases, upper coupling moments, axial suppression, shared traces and weighted reciprocity on padded full-width grids. The separate [compact-source exchange](nodal_hermite.md#reciprocity-and-smooth-field-accuracy) defects were $1.46\times10^{-16}$, $1.96\times10^{-16}$ and $4.75\times10^{-16}$ in degree order. The compact grid uses the original rows.

* The focused Release suite passed 98/98 on `c35acbe` with the mixed rows and tests. The 17 nodal-gravity tests passed with AddressSanitizer, UndefinedBehaviorSanitizer and leak detection enabled.
* The additional [SIMD recovery checks](check_recovery.cpp) passed with maximum density mismatches $1.11\times10^{-14}$ and $1.42\times10^{-14}$ at degrees two and three. The reciprocal timing driver omits the thermal correction column. The recovery tests exercise the actual correction counter.
* The combined Release suite passed 101/101 on `2bd45fd` with these changes. This includes the intervening Hermite weight updates. The full wave sweep and centered and shifted degree-three field records reproduced the mixed build's output byte for byte.
* All 132 stellar runs completed with no retries, fallbacks or thermal shortfalls. All 66 scalar/SIMD pairs matched on step and stage counts, retries, interior and limited counts, density drift and mass and energy residuals at printed precision. Across both builds the largest mass and energy residuals were $5.70\times10^{-16}$ and $3.03\times10^{-15}$ or less. The largest density drift among the equilibrium and rotation controls was $3.67\times10^{-15}$ or less.

## Reproduction

Use a clean reference checkout at `c35acbe` as `old_src`. Use another copy with only `include/nodal_reciprocal.hpp`, `include/nodal_gravity.hpp` and `benchmark/nodal_hermite_fields.cpp` replaced by their mixed-filter versions as `new_src`. Keep the same compiled CPU gravity library in both measurements. Run the following from the mixed-filter checkout using Bash, GCC and FFTW. Select an available hardware thread in `cpu`, pin all runs, and reserve its sibling for the four field timing passes.

```bash
cmake -S old_src -B old -DCMAKE_BUILD_TYPE=Release -DASTROTIGER_JAMES=ON \
    -DASTROTIGER_BUILD_MMS=OFF -DASTROTIGER_HELMHOLTZ=OFF
cmake --build old --target gravity
mkdir -p new
flags=(-O3 -DNDEBUG -std=gnu++23 -march=native -ffp-contract=off -DASTROTIGER_JAMES)
export ASTROTIGER_GRAVITY_SMOOTHER=simd ASTROTIGER_SURFACE=simd
for mode in old new
do
  src=${mode}_src
  extra=()
  if [[ $mode == old ]]; then extra=(-DASTROTIGER_HERMITE_REFERENCE_ONLY); fi
  g++ "${flags[@]}" -I"$src/include" "${extra[@]}" \
      benchmark/nodal_hermite_response.cpp -o "$mode/response"
  g++ "${flags[@]}" -I"$src/include" "$src/benchmark/nodal_hermite_fields.cpp" \
      old/libgravity.a -lfftw3 -o "$mode/fields"
  for driver in scalar simd
  do
    extra=(-DASTROTIGER_NODAL_MULTIGRID -DASTROTIGER_NODAL_TIMING)
    if [[ $driver == simd ]]; then extra+=(-DASTROTIGER_NODAL_SIMD_GRAVITY); fi
    g++ "${flags[@]}" -I"$src/include" "${extra[@]}" "$src/benchmark/nodal_star_3d.cpp" \
        old/libgravity.a -lfftw3 -o "$mode/$driver"
  done
  taskset -c "$cpu" "$mode/response" > "${mode}_summary.csv"
  taskset -c "$cpu" "$mode/response" --sweep > "${mode}_sweep.csv"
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
g++ "${flags[@]}" -Inew_src/include \
    -DASTROTIGER_HERMITE_REFERENCE="\"$PWD/old_src/include/nodal_reciprocal.hpp\"" \
    benchmark/nodal_hermite_pair.cpp old/libgravity.a -lfftw3 -o paired
taskset -c "$cpu" ./paired > paired.csv
taskset -c "$cpu" python3 benchmark/nodal_hermite_timing.py \
    new/scalar new/simd stellar.csv --reference old/scalar old/simd \
    --cases 0 1 2 3 4 5 6 7 8 9 10
```

The repository timing script labels the projections `reference` and `jet`. The archived stellar CSV also includes the four thermal minima. For the focused suite use a Release build with testing and James enabled.

```bash
cmake --build build --target gravity_tests nodal_tests nodal_star_checks nodal_star_simd_checks
ctest --test-dir build -R '^(Gravity|NodalGravity|NodalHydro)\.' --output-on-failure
for d in 2 3
do
  ASTROTIGER_GRAVITY_HERMITE=jet$d build/nodal_star_simd_checks
done
```
