# Reciprocal Hermite force response across resolved wavenumbers

See the [mixed derivative follow-up](nodal_hermite_mixed.md) for the updated degree-three filters. This report and its reproduction commands use the drivers and updated transfer as of `c6b7a71`.

At $32^3$ DG elements, degree 3 now gives the smallest peak and RMS force errors on both the centered and shifted spheres. Relative to the previous degree-3 projection, peak error falls 20.4% on the centered sphere and 30.9% on the shifted one. Across the resolved band, the largest RMS improvement is 40% for degree-3 axial waves. Some oblique waves get worse, as do potential error and some mixed derivative errors.

## Transfer and constraints

The baseline is the [previous first and third derivative projection](nodal_hermite_odd.md) from `44d3603`, tested here at `efee1f5`. The measured builds use that same tree with only [the transfer header](../include/nodal_reciprocal.hpp) changed. The CSV files call these builds `old` and `new`.

Each axis still solves one channel for each derivative order from 0 through the selected degree. The tensor products require 8, 27 or 64 fourth-order James solves per field at 24 symmetric cycles. Only the first-derivative row of `jet1`, `jet2` and `jet3` changes. This includes mixed tensor channels containing order one. In particular, the standalone third-derivative solve and all pure second derivatives retain the baseline projection. The trilinear default, single-solve Hermite modes, multipole solver and hydro algorithms are unchanged.

Let $B_j$ be the potential return from one tensor channel, $W$ the diagonal DG volume weights in gravity-cell units, and $S$ the symmetric inverse. The potential map remains

$$
A=\sum_j B_j S B_j^T W,\qquad WA=A^T W.
$$

The gradient uses the derivatives of these same basis functions. Reciprocity follows from the paired value rows and symmetric inverse. No global thermal adjustment is required. All new terms are folded into the original coefficient arrays during setup. This keeps the 16-entry maximum row width and the tensor contraction loops intact.

### Coefficients

Use $P u_i=u_{i+1}$, $T=(2I-P-P^T)/4$ and $z=h\partial_x$. The $H_j$ are the unit-spacing Hermite bases of the [two-phase projection](nodal_hermite_projection.md). Change the free cubic coefficient of $F_1$ inside its $(1-T)^3$ factor as shown below. Additionally, add the following term directly to the normalized first-channel return $B_1$ on full rows.

$$
K(g_0 H_0+g_2 H_2),\qquad
K=\tfrac12(P-P^T)T^3(1-T)^2.
$$

| Degree | Old cubic | New cubic | $g_0$ | $g_2$ |
|---:|---:|---:|---:|---:|
| 1 | 12 | −6 | −5.5 | 0 |
| 2 | 12 | 0 | −2.75 | −192 |
| 3 | 11.25 | −2.5 | 3.75 | −880 |

Degree 1 has no $H_2$. The only change to shorter rows is a degree-1 radius-five cubic coefficient of −5.5 in place of −4. Radius four and smaller remain unchanged. For degree 3 add one more term to $B_1$ on full rows, with $a=-1968$ and $b=-944$.

$$
(aU+bV)(H_3-H_1/32)-\frac{769}{15360}bU H_1,
\qquad U=T^4(1-T)^2,\quad V=T^5(1-T).
$$

This lets the independently solved first channel contribute to the third knot derivative. The transpose also changes how the density enters that first solve. An earlier candidate changed the standalone third channel as well. On the centered $32^3$ sphere that candidate increased its maximum $zzz$ error from 0.00269 to 0.02033. Holding this channel fixed removed that regression while improving the peak force slightly further.

### Moment checks

* For smooth modes $T=-z^2/4+O(z^4)$. The change to $F_1$ starts at power six, multiplying an odd deposit that starts at power one. The additional smooth stencils $K,U,V$ start at powers seven, eight and ten. The first deposit starts at power one, so the new contributions to the second and third knot derivatives start at powers eight and nine. This preserves the smooth upper matches through powers six and seven.
* For alternating modes $1-T=-z^2/4+O(z^4)$. The three averaging factors of the full $F_1$ suppress powers zero through five. The skew stencil $K$ has a fifth-order zero, multiplied by an even basis whose alternating deposit has no constant term.
* In the odd coupling, denote the raw phase-A Taylor coefficients by $q^A_{jk}$. For degree 3 the constant ratio $q^A_{30}/q^A_{10}=1/32$ cancels the constant in $H_3-H_1/32$. The remaining quadratic term in its alternating deposit times $V$ is canceled by the term proportional to $U H_1$, since $4(q^A_{32}-q^A_{12}/32)/q^A_{10}=-769/15360$. Thus the full deposited phases still agree through power five. The full-row proof does not extend to shortened boundary stencils.

## Search and validation

[Bogey and Bailly](https://www.sciencedirect.com/science/article/pii/S0021999103004662) optimized finite differences in wavenumber space. [Deserno and Holm](https://arxiv.org/abs/cond-mat/9807100) studied RMS force errors in particle-mesh calculations. We found no direct precedent for this coupled two-phase Hermite transfer.

The objective used the entire returned force from a unit density wave. For unit gravity spacing, wavenumber $k$ and one element of width two, the incoming nodal values are $\rho_q=\exp(ik(1+\xi_q))$. Each axis produces two images, $w=k$ and $w=k+\pi$. In one dimension the deposit is $D_j(w)=\tfrac12\sum_q W_q\rho_q\overline{B_j(q,w)}$, where $W_q$ are the four LGL weights. For each image use the slope response times $D_j$ and divide by $4\sin^2(w/2)(1+\sin^2(w/2)/3)$. This includes the fourth-order inverse and the sign of the acceleration. The [wave driver](nodal_hermite_response.cpp) factors the three-dimensional tensor sum over channels and adds all eight image combinations, dividing by the sum of the three symbols.

The search used axial waves and the centered sphere. We swept low-frequency weights, then varied the free coefficients using a local least-squares model of the centered force errors and numerical minimization. Terms included ordinary RMS, low-frequency weighted RMS, peak error, and the errors at three, four and five elements per wavelength. The final degree-3 refinement weighted the low-frequency residual by $k^{-3.6}$ over $[0.18,\pi/2]$ and used a tenth-power norm for the wave peaks. We rounded the coefficients and checked the full finite-box results. These are empirical choices, with no claim of a global optimum. The shifted source and oblique directions were excluded from the objective. We inspected these diagnostics for the earlier candidate too.

### Wave response

The [wave data](results/nodal_hermite_spectrum_waves.csv) use 480 uniformly spaced positive magnitudes up to $|k|h=\pi/2$, the axial element Nyquist frequency. All four directions use this same radial cutoff, so diagonal samples cover only part of the Cartesian Nyquist cube. Each sample measures $\| |k|g-i\hat k\rho\|_2$ over the three vector components at each of 64 equally weighted traces. The table reports the maximum and RMS over frequency and trace. This measures the infinite interior symbol, excluding boundaries and iterative solve residuals.

| Degree | Direction | Old peak | New peak | Change | Old RMS | New RMS | Change |
|---:|:---|---:|---:|---:|---:|---:|---:|
| 1 | 100 | 0.64175 | 0.53618 | -16.5% | 0.18443 | 0.16523 | -10.4% |
| 1 | 110 | 0.20758 | 0.18460 | -11.1% | 0.05261 | 0.04708 | -10.5% |
| 1 | 111 | 0.08796 | 0.07904 | -10.1% | 0.02091 | 0.01862 | -10.9% |
| 1 | 123 | 0.23934 | 0.20863 | -12.8% | 0.06211 | 0.05552 | -10.6% |
| 2 | 100 | 0.65780 | 0.53139 | -19.2% | 0.18646 | 0.16453 | -11.8% |
| 2 | 110 | 0.20285 | 0.17074 | -15.8% | 0.05114 | 0.04555 | -10.9% |
| 2 | 111 | 0.08437 | 0.07062 | -16.3% | 0.01995 | 0.01760 | -11.8% |
| 2 | 123 | 0.23554 | 0.19554 | -17.0% | 0.06086 | 0.05410 | -11.1% |
| 3 | 100 | 0.65045 | 0.43444 | -33.2% | 0.18708 | 0.11231 | -40.0% |
| 3 | 110 | 0.19511 | 0.18485 | -5.3% | 0.05123 | 0.03566 | -30.4% |
| 3 | 111 | 0.08125 | 0.08924 | +9.8% | 0.02002 | 0.01337 | -33.2% |
| 3 | 123 | 0.22650 | 0.19216 | -15.2% | 0.06078 | 0.04505 | -25.9% |

RMS decreases for all twelve comparisons. The peak over the band decreases in eleven of twelve. The degree-3 space diagonal is the exception, with a 9.8% increase. On the axis at three, four and five elements per wavelength the degree-3 peak changes from 0.07490, 0.01128 and 0.002095 to 0.03797, 0.002913 and 0.001397.

![Relative change of peak force error at each frequency](results/nodal_hermite_spectrum.png)

The plot compares peak error at each frequency separately. The lowest five frequencies are omitted from the plot because dividing two very small errors magnifies roundoff. All 480 samples contribute to the table. The largest relative penalty in the plot occurs near 48% of the axial Nyquist frequency for degree 3 along the space diagonal. Here the absolute error relative to the exact wave amplitude rises from 0.000223 to 0.000494. This local increase and the 9.8% change in the maximum over the whole band measure different things.

## Isolated spheres

Set $4\pi G=1$, $\rho=\max(1-r^2,0)^4$ in a cube of side 3 with $M^3$ Q3 DG elements and $(2M)^3$ gravity cells. Compare the force with the exact radial solution. Peak denotes the largest absolute component error. RMS counts all Cartesian components and LGL traces equally. The [field driver](nodal_hermite_fields.cpp) also records potential and individually normalized derivative errors. The two source locations use the same mesh, boundary conditions and exact solution translated with the source.

### Centered sphere used for tuning

[Centered field data](results/nodal_hermite_spectrum_fields.csv)

| Degree | M | Old peak | New peak | Change | Old RMS | New RMS | Change |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 8 | 7.3703e-04 | 7.3703e-04 | +0.000% | 1.0764e-04 | 1.0764e-04 | +0.000% |
| 1 | 16 | 3.7631e-05 | 3.7136e-05 | -1.317% | 5.3328e-06 | 5.2549e-06 | -1.462% |
| 1 | 32 | 2.1779e-06 | 2.1492e-06 | -1.316% | 2.3588e-07 | 2.3009e-07 | -2.452% |
| 2 | 8 | 8.0215e-04 | 8.0215e-04 | +0.000% | 1.2024e-04 | 1.2024e-04 | +0.000% |
| 2 | 16 | 4.1902e-05 | 3.9908e-05 | -4.758% | 5.7194e-06 | 5.5127e-06 | -3.613% |
| 2 | 32 | 2.0009e-06 | 1.8937e-06 | -5.358% | 2.0814e-07 | 2.0089e-07 | -3.483% |
| 3 | 8 | 8.5144e-04 | 8.5144e-04 | +0.000% | 1.3961e-04 | 1.3961e-04 | +0.000% |
| 3 | 16 | 4.6085e-05 | 3.9602e-05 | -14.067% | 5.6180e-06 | 4.4715e-06 | -20.409% |
| 3 | 32 | 2.2478e-06 | 1.7883e-06 | -20.442% | 2.0743e-07 | 1.9813e-07 | -4.483% |

### Shifted sphere

The [shifted field data](results/nodal_hermite_spectrum_shifted.csv) move the center by $(h/4,h/2,3h/4)$, where $h$ is one gravity spacing.

| Degree | M | Old peak | New peak | Change | Old RMS | New RMS | Change |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 8 | 4.9547e-03 | 4.9547e-03 | +0.000% | 1.5772e-04 | 1.5772e-04 | +0.000% |
| 1 | 16 | 1.9034e-04 | 1.9014e-04 | -0.106% | 6.1729e-06 | 6.1372e-06 | -0.579% |
| 1 | 32 | 2.3533e-06 | 2.2284e-06 | -5.306% | 2.3480e-07 | 2.2891e-07 | -2.509% |
| 2 | 8 | 4.9672e-03 | 4.9672e-03 | +0.000% | 1.7137e-04 | 1.7137e-04 | +0.000% |
| 2 | 16 | 1.9943e-04 | 1.9922e-04 | -0.106% | 7.0768e-06 | 6.9395e-06 | -1.940% |
| 2 | 32 | 2.8806e-06 | 2.5562e-06 | -11.263% | 2.0414e-07 | 1.9605e-07 | -3.960% |
| 3 | 8 | 4.9954e-03 | 4.9954e-03 | +0.000% | 1.8913e-04 | 1.8913e-04 | +0.000% |
| 3 | 16 | 2.0223e-04 | 2.0213e-04 | -0.050% | 7.2825e-06 | 6.8356e-06 | -6.137% |
| 3 | 32 | 3.0752e-06 | 2.1235e-06 | -30.948% | 2.0138e-07 | 1.9046e-07 | -5.423% |

At $32^3$ degree 3 now has the smallest peak and RMS errors for both source locations. Its centered peak is 5.6% below the new degree-2 value and its shifted peak is 16.9% below. At $16^3$ the centered degree-3 peak is just below degree 2, but the shifted peak is slightly higher. At $8^3$ only short rows fit, so all results are unchanged.

The force improvements come with larger errors in some other quantities. For degree 3, peak potential error increases by 74% and 77% at $16^3$ for the centered and shifted sources, respectively, and by 2.7% and 2.0% at $32^3$. The centered $16^3$ potential error goes from $4.96\times10^{-6}$ to $8.65\times10^{-6}$. The peak $xyz$ derivative error increases by 47% and 56% at $16^3$ and by 1.1% and 2.8% at $32^3$. The individual $zz$ and $zzz$ errors match the baseline at printed precision on both sources and all meshes.

## Reciprocity and stellar evolution

The [regressions](../tests/test_nodal_gravity.cpp) cover both phase moments, polynomial transfer, added cross terms, weighted exchange, shared traces and a 240-point axial wave sweep. All three degrees exercise the full rows in a box of nine DG elements per side padded to a $32^3$ gravity mesh. The measured exchange defects there were below the existing relative tolerance of $10^{-14}$. In the separate [compact-source check](nodal_hermite.md#reciprocity-and-smooth-field-accuracy), the relative defects were $2.37\times10^{-16}$, $3.43\times10^{-16}$ and $1.01\times10^{-16}$ in degree order.

The focused Release suite passed 93/93 at `efee1f5` with the new transfer and tests. The suite includes the degree-1 independent recovery case. The two extra [SIMD recovery checks](check_recovery.cpp) passed with maximum density mismatches of $1.24\times10^{-14}$ for degree 2 and $9.77\times10^{-15}$ for degree 3. These checks read the binding correction counter directly.

The 16 nodal gravity unit tests passed with AddressSanitizer, UndefinedBehaviorSanitizer and leak detection enabled. The expanded focused Release suite passed 95/95 on both the gravity fixes at `ceb9fbe` and the combined solver at `8fd2922`.


The old build reproduced all 18 centered and shifted field records and all 66 stellar correctness records from the previous comparison at printed precision. Each of the 66 scalar/SIMD comparisons agreed on step and stage counts, retries, interior and limited counts, peak density drift, mass balance and energy balance. No run reported a retry, fallback or thermal shortfall. The new and previous compact projections gave identical diagnostics on all $8^3$ cases. The table takes the maximum equilibrium density drift over the stationary and rotating cases, and the maximum relative mass and total energy balance errors over all runs.

| Maximum | Old | New |
|:---|---:|---:|
| Equilibrium density drift | 3.220e-15 | 3.220e-15 |
| Relative mass balance | 6.447e-16 | 6.447e-16 |
| Relative total energy balance | 2.077e-15 | 2.077e-15 |

## Timing on Sagan

The comparison used a Ryzen 9 3900X, GCC 15.2 and FFTW 3.3.10. The stellar and field drivers used `-O3 -DNDEBUG -std=gnu++23 -march=native -ffp-contract=off` with the same Release gravity library, SIMD smoothing and four lanes for SIMD hydro. The library and both drivers were built before bringing subsequent concurrent changes into the gravity worktree.

### Isolated field evaluation

The [288 field timings](results/nodal_hermite_spectrum_solve.csv) measure deposition, James solves with screening, and the potential and force return. We reserved CPU 6 and its hardware sibling 18, running on CPU 6 only. Other cores were shared. Four passes ran in old, new, new, old order. Each pass warmed up both modes at each degree and mesh, then alternated their order for six repetitions. The table shows median milliseconds over twelve measurements per entry. The single-solve James control uses the same code in both builds. Ratios are new time divided by old time.

| M | Degree | Old independent | New independent | Ratio | Old single | New single | Ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1 | 92.30 | 98.88 | 1.071 | 10.16 | 10.58 | 1.042 |
| 8 | 2 | 317.16 | 332.73 | 1.049 | 11.28 | 12.37 | 1.097 |
| 8 | 3 | 773.77 | 580.88 | 0.751 | 11.25 | 9.04 | 0.804 |
| 16 | 1 | 903.42 | 765.46 | 0.847 | 63.57 | 52.50 | 0.826 |
| 16 | 2 | 2695.99 | 2571.84 | 0.954 | 63.24 | 61.70 | 0.976 |
| 16 | 3 | 6478.58 | 6048.00 | 0.934 | 61.73 | 61.47 | 0.996 |

### Consecutive pairs on one warmed solver

The control timings also varied substantially between passes, even on the unmodified $8^3$ transfer. To minimize the gap between samples, the [paired driver](nodal_hermite_pair.cpp) sets up the two transfer tables once, then feeds each to the same compiled contractions, density, buffers and warmed James hierarchy. It omits setup. The [96 timings](results/nodal_hermite_spectrum_pair.csv) use CPU 11, with other jobs sharing the machine. Each degree and mesh has one untimed pair, followed by eight consecutive pairs with alternating first method. The last two CSV columns check the potential and one force component at the outer corner, where only the unchanged zeroth channel contributes. The table reports median times in milliseconds and statistics of the eight individual new/old ratios.

| M | Degree | Old | New | Median paired ratio | Range |
|---:|---:|---:|---:|---:|---:|
| 8 | 1 | 117.90 | 117.90 | 0.9998 | 0.9976–1.0029 |
| 8 | 2 | 396.71 | 396.79 | 0.9997 | 0.9458–1.0022 |
| 8 | 3 | 942.68 | 941.86 | 0.9989 | 0.9976–1.0005 |
| 16 | 1 | 1101.29 | 1102.12 | 1.0010 | 0.9768–1.0227 |
| 16 | 2 | 3672.51 | 3687.35 | 1.0013 | 0.9952–1.0211 |
| 16 | 3 | 5806.53 | 5813.59 | 0.9997 | 0.9943–1.0411 |

The median paired change is within 0.14% in all six groups. We cannot distinguish a change in solve cost at that level. By contrast, the four separate passes show changes between −25% and +7%, with large changes even in the single-solve control. We give the consecutive comparison more weight because both members use exactly the same solve loop and run seconds apart.

### Stellar advance

The [stellar comparison](results/nodal_hermite_spectrum.csv) pairs the two projections on one pinned hardware thread per case and driver. The order alternates by degree, case and driver. At $8^3$ the times sum ten cases per driver and degree, with LLF and HLLC for equilibrium, kick, boost, prescribed rotation and recovered rotation. These use exactly the same compact rows and serve as timing controls. The $16^3$ run uses the full-width filters and advances the recovered HLLC rotator one step. The table shows seconds spent in the advance, excluding equilibrium setup. Wall times in the CSV include setup.

| M | Degree | Driver | Old hydro | New hydro | Old gravity | New gravity | Old advance | New advance | Gravity ratio | Advance ratio |
|---:|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1 | scalar | 3.746 | 3.737 | 40.951 | 40.666 | 44.697 | 44.403 | 0.993 | 0.993 |
| 8 | 1 | simd | 2.127 | 2.203 | 38.514 | 39.881 | 40.641 | 42.083 | 1.035 | 1.036 |
| 8 | 2 | scalar | 4.422 | 4.200 | 150.434 | 154.217 | 154.857 | 158.417 | 1.025 | 1.023 |
| 8 | 2 | simd | 2.899 | 2.703 | 171.102 | 166.001 | 174.001 | 168.704 | 0.970 | 0.970 |
| 8 | 3 | scalar | 3.966 | 4.023 | 337.553 | 335.807 | 341.518 | 339.830 | 0.995 | 0.995 |
| 8 | 3 | simd | 2.089 | 2.109 | 305.809 | 306.415 | 307.897 | 308.525 | 1.002 | 1.002 |
| 16 | 1 | scalar | 1.160 | 1.150 | 9.405 | 9.549 | 10.565 | 10.698 | 1.015 | 1.013 |
| 16 | 1 | simd | 0.652 | 0.664 | 10.941 | 10.948 | 11.593 | 11.613 | 1.001 | 1.002 |
| 16 | 2 | scalar | 1.589 | 1.389 | 41.417 | 42.021 | 43.006 | 43.410 | 1.015 | 1.009 |
| 16 | 2 | simd | 0.444 | 0.824 | 21.328 | 33.972 | 21.772 | 34.796 | 1.593 | 1.598 |
| 16 | 3 | scalar | 1.052 | 1.320 | 64.708 | 81.593 | 65.759 | 82.913 | 1.261 | 1.261 |
| 16 | 3 | simd | 0.597 | 0.841 | 74.626 | 96.414 | 75.223 | 97.255 | 1.292 | 1.293 |

At $16^3$, the degree-3 scalar gravity time rose from 64.71 to 81.59 seconds and SIMD gravity time rose from 74.63 to 96.41 seconds. The time spent in the unchanged hydro kernels also rose from 1.05 to 1.32 seconds and from 0.60 to 0.84 seconds respectively. Across the ten compact cases at $8^3$, the median gravity ratios by degree and driver ranged from 0.982 to 1.009, with individual ratios from 0.683 to 1.421 even though the transfer tables were identical. Other jobs shared the hardware siblings and other cores. Each case has only one stellar pair. These wall-clock variations limit what can be inferred from a single pair. We excluded pilot runs and repeated both sides of any affected comparison with the final builds.

## Reproduction

For a matched comparison, use two source trees at `efee1f5` named `old_src` and `new_src`. Replace only `new_src/include/nodal_reciprocal.hpp` with the [updated header](../include/nodal_reciprocal.hpp). Configure both [Release builds](nodal_hermite_independent.md#reproduction) with `ASTROTIGER_JAMES=ON`, `ASTROTIGER_BUILD_MMS=OFF`, `ASTROTIGER_HELMHOLTZ=OFF`, testing enabled and identical compiler flags. Use `old` and `new` as build directories. Run these commands from the updated checkout with an available CPU assigned to `cpu`, keeping its sibling idle during field timings. Both builds use the same benchmark sources.

```sh
for mode in old new
do
  cmake --build "$mode" --target gravity nodal_star_multigrid nodal_star_multigrid_simd
  for driver in fields response
  do
    g++ -O3 -DNDEBUG -std=gnu++23 -march=native -ffp-contract=off -DASTROTIGER_JAMES \
      -I"${mode}_src/include" "benchmark/nodal_hermite_${driver}.cpp" \
      "$mode/libgravity.a" -lfftw3 -o "$mode/$driver"
  done
  taskset -c "$cpu" "$mode/response" > "${mode}_waves.csv"
  taskset -c "$cpu" "$mode/response" --sweep > "${mode}_sweep.csv"
  for degree in 1 2 3
  do
    taskset -c "$cpu" "$mode/fields" jet$degree --rms
    taskset -c "$cpu" "$mode/fields" jet$degree --shifted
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

The [timing script](nodal_hermite_timing.py) labels the projections `reference` and `jet`. The archived data use `old` and `new` and include the additional thermal diagnostics. The plot shows $100(E_{\rm new}/E_{\rm old}-1)$ from the `peak` column of the two sweep files for samples 6 through 480.

For consecutive old/new solves in a single process, point the paired driver at the previous transfer header. It reads that header into a distinct C++ namespace and copies the two tables into the same layout.

```sh
g++ -O3 -DNDEBUG -std=gnu++23 -march=native -ffp-contract=off -DASTROTIGER_JAMES \
  -Inew_src/include -DASTROTIGER_HERMITE_REFERENCE="\"$PWD/old_src/include/nodal_reciprocal.hpp\"" \
  benchmark/nodal_hermite_pair.cpp new/libgravity.a -lfftw3 -o new/pair
taskset -c "$cpu" new/pair > pair.csv
```

For regression coverage, use a Release build of the updated checkout with the new tests.

```sh
cmake --build build --target gravity_tests nodal_tests nodal_star_checks nodal_star_simd_checks
ctest --test-dir build -R '^(Gravity|NodalGravity|NodalHydro)\.' --output-on-failure
for degree in 1 2 3
do
  ASTROTIGER_GRAVITY_HERMITE=jet$degree taskset -c "$cpu" build/nodal_star_simd_checks
done
```
