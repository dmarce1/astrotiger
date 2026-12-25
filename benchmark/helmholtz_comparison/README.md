# HLLC and HLL with the Helmholtz EOS

HLLC used the HLL fallback on **zero Sod face points** and **0.00877% of
Sedov face points**. The fallback was local to the failed quadrature point.
Every event failed the intermediate pressure test (nonpositive or nonfinite).
None failed the wave ordering test. Neither solver retried a time step.

| Problem | End time | HLL steps | HLLC steps | HLLC evaluations | HLL fallbacks | Steps with a fallback |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Sod | 0.125 | 138 | 139 | 13,664,256 | 0 | 0 |
| Sedov | 0.1 | 820 | 953 | 93,683,712 | 8,216 | 283 |

Each step has two orientations, 64² shared periodic faces per orientation,
four Lobatto points per face and three Runge–Kutta stages. That gives
98,304 evaluations, with each SIMD lane counted separately. The denominator
includes supersonic upwind fluxes. Among the 92,033,024 Sedov evaluations
whose wave speeds straddled zero, 0.00893% fell back.
The [per-step log](results/sedov_fallback.csv) shows the first event on
step 43 and the first maximum of 120 points (0.122%) on step 104.

![Sod profile, contact, Sedov radial density and fallback counts](results/comparison.png)

## Sod

HLLC narrowed the contact by 11.0% and reduced density and momentum errors.
HLL gave smaller pressure and energy errors. The numbers below are mean
absolute errors in code units over all 4,096 cells, including both waves.

| Flux | Contact width (cells) | Density | x momentum | Total energy density | Pressure |
| --- | ---: | ---: | ---: | ---: | ---: |
| HLL | 3.502 | 0.015386 | 0.013474 | 0.022968 | 0.012000 |
| HLLC | 3.116 | 0.015106 | 0.013044 | 0.024598 | 0.013149 |

The [reference](sod_reference.cpp) uses the same carbon EOS and solves the
Riemann problem independently of the DG code. Following
[Chen et al. (2019), §2](https://arxiv.org/pdf/1903.04568#page=4), we integrate
the left rarefaction, with de/dρ = p/ρ² and du/dρ = −a/ρ, and enforce the
right shock energy jump by bisection. Pressure and normal velocity are
continuous across the contact. The common pressure is 0.297036956, the
contact speed is 0.899602870 and the shock speed is 1.752212780.
The two shocks have yet to meet at t = 0.125.

The [analysis](compare.py) integrates the conserved reference fields over
each cell, splitting at the jumps. Both pressures are recovered from
conserved cell means. Refining the rarefaction density increment from
1/4096 to 1/16384 changed the reference cell densities by less than 8 × 10⁻⁹.
The [10–90% width](https://arxiv.org/pdf/2612.22003#page=8) measures the density transition
between 0.44424735 and 0.25688958. We interpolate linearly between cell
centers and average the two mirrored widths.

[Errors](results/sod_errors.csv) · [Cell means](results/sod_profile.csv)

## Sedov

[The density-bound experiment](density_bound/README.md) compares these
controls with a multidimensional limiter at all 16 Lobatto points.

| Flux | Radius bin of peak mean density | Peak mean density | Peak cell density |
| --- | --- | ---: | ---: |
| HLL | 0.281250–0.296875 | 3.19102 | 3.31331 |
| HLLC | 0.281250–0.296875 | 3.16703 | 3.38336 |

The [radial profiles](results/sedov_profile.csv) group cell centers by
distance from (0.5, 0.5) in annuli of width 1/64, as in the
[FLASH Sedov test](https://flash.rochester.edu/site/flashcode/user_support/flash2_users_guide/docs/FLASH2.0/flash2.0_ug.html).
The mean absolute density difference over the full grid is 0.0235411.
These are solver-to-solver differences. A constant-γ Sedov solution
would describe a different EOS.

## Reproduction and checks

The [summary](results/summary.csv) and [field differences](results/differences.csv)
use AstroTiger `09669ab`, Helmholtz `c5ada4f`, GCC 15.2 Release and one HPX
worker per run. Both solvers use order-three total-degree DG, adaptive
SSPRK(3,3) and identical initial data, units and limiter. The EOS uses
Ā = 12, Z̄ = 6 and a speed unit of 2 × 10⁸ cm/s. The density unit is
10⁵ g/cm³ for Sod and 10⁻⁴ g/cm³ for Sedov. All final conserved means
matched the HDF5 checkpoints. The largest relative drift in mass or
total energy using Python’s `math.fsum` was 8.88e-16.

Run from this directory with the AstroTiger build dependencies, Python
and NumPy. Optional CMake arguments can specify HPX or an offline
Helmholtz checkout. The script prints its scratch directory. Plot its
`results/` or the committed CSVs with Matplotlib.

```sh
bash reproduce.sh
python3 plot.py
```

The [measurement patch](measure.patch) targets an isolated archive of the
tested revision. It counts the production HLLC mask, includes the previous
HLL flux from `d046b69` and logs accepted and rejected attempts. Counters
assume a single worker. In the original measurements Sod and the first
300 Sedov steps used the standard EOS adapter. Both Sedov runs resumed at
step 300 with a [larger exact-input cache](reuse.patch) to reduce duplicate
table work. A separate run without that cache matched every time step and
counter through step 400 for both fluxes. All 98,304 DG coefficients
matched bitwise at that checkpoint. The uninstrumented HLLC build also
matched at Sod completion and Sedov step 100. To simplify replay the script
uses the larger cache throughout. Set `REUSE=0` to use the standard adapter.
