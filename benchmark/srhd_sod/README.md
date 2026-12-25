# Relativistic Sod tube against the exact solution

**HLLC reduced the L₁ error in rest density by 7.1–7.4% across all three grids.**
The gain came from a sharper contact. Within the two contact windows, HLLC
reduced the density error by 18.5–19.7%. Outside those windows HLL had
slightly smaller density error. Pressure and normal velocity were also
slightly more accurate with HLL on every grid. Both methods roughly halved
their global errors when the number of cells per axis doubled.

![Rest density, pressure and velocity against the exact solution](results/profiles.png)

## Integrated absolute errors at t = 0.125

| Grid | Flux | Steps | Rest density | Velocity | Pressure | Density in contact windows |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 64² | HLL | 63 | 0.020246 | 0.016161 | 0.014960 | 0.009283 |
| 64² | HLLC | 63 | 0.018762 | 0.016220 | 0.015099 | 0.007455 |
| 128² | HLL | 126 | 0.010236 | 0.007968 | 0.007443 | 0.005048 |
| 128² | HLLC | 126 | 0.009506 | 0.008071 | 0.007528 | 0.004090 |
| 256² | HLL | 252 | 0.005130 | 0.004262 | 0.003822 | 0.002492 |
| 256² | HLLC | 251 | 0.004752 | 0.004324 | 0.003892 | 0.002031 |

[Full precision results](results/errors.csv) use HLL as the baseline for
the percentages above. At 64² the exact contact and shock are only 3.05
cell widths apart. At 256² they are 12.21 cell widths apart. The adaptive
step counts can differ because the acoustic bounds depend on the evolved
states. This comparison covers one shock tube, limiter and end time.

## Exact solution

This is AstroTiger's [built-in SRHD Sod problem](../../include/srhd_problems.hpp) at
*t* = 0.125, with γ = 5/3 and *c* = 1. Gas starts at rest. The high state
(ρ, p) = (1, 1) occupies x < 0.25 and x > 0.75. The middle state is
(0.125, 0.1). The two periodic Riemann solutions have not yet interacted.
The plot shows the wave pattern from x = 0.25. The other is its mirror
about x = 0.5, with the opposite sign of velocity.

[Rezzolla & Zanotti (2001), §§3–5](https://arxiv.org/pdf/gr-qc/0103005#page=4)
give the rarefaction invariant and shock relations. The reference code
solves the Taub adiabat for the post-shock enthalpy and matches the two
fluid velocities by bisection in pressure. Inside the expansion fan it
solves (v − cₛ)/(1 − v cₛ) = (x − 0.25)/t on the left isentrope.
It uses no numerical wave speeds or fitted front positions.

| Exact quantity | Value |
| --- | ---: |
| Common pressure | 0.3089099552 |
| Contact velocity | 0.4370650403 |
| Rest density before / after the contact, left to right | 0.4941959053 / 0.2412236886 |
| Shock speed | 0.8185914167 |
| Rarefaction head / tail position | 0.1637418051 / 0.2152505563 |
| Contact / shock position | 0.3046331300 / 0.3523239271 |

## How the errors were measured

The benchmark uses the production [HyperSubgrid](../../include/hyper_subgrid.hpp),
[SRHD fluxes](../../include/srhd_state.hpp), limiter and adaptive SSPRK(3,3)
step on the full periodic unit square. Only the Riemann solver changes
within each pair. The order-three DG polynomials have total degree two.
HLLC includes the contact wave and retains the production HLL fallback for
an inadmissible intermediate state. See [Mignone & Bodo (2005), §3.1](https://arxiv.org/pdf/astro-ph/0506414#page=4).

For each field q the reported L₁ error is the integral of |qDG − qexact|
over the unit square. The transverse solution is uniform to roundoff, so
this equals the integral along x. Both mirror waves count. We evaluate
the conserved polynomial inside each cell, recover rest density ρ,
velocity vₓ and pressure p, then take absolute differences at the same
points. The analysis independently inverts the ideal-gas equation of
state and checks the forward conversion. The reported ρ is
the rest density. The conserved lab density is D = ρW.

The quadrature splits at cell faces, exact wave fronts and contact-window
edges. The contact column integrates the absolute density error over both
windows, each centered at the exact contact with half-width equal to
half the contact-to-shock separation (0.0238454). It is a contribution
to the total density error. The reference is also checked against the
exact integrals of x momentum, D and E − D on [0, 0.5], respectively
0.1125, 0.28125 and 0.4125.

## Reproduce

From the repository root, with AstroTiger's HPX, HDF5 and Silo dependencies
plus NumPy and Matplotlib, run the following. The experiment has a separate
CMake project. The numerical runs need one HPX thread each.

```sh
cmake -S benchmark/srhd_sod -B build/srhd_sod -DCMAKE_BUILD_TYPE=Release
cmake --build build/srhd_sod --parallel 2
(
  cd build/srhd_sod
  APEX_DISABLE=1 ./sod_hll --hpx:threads=1 --hpx:bind=none
  APEX_DISABLE=1 ./sod_hllc --hpx:threads=1 --hpx:bind=none
)
python3 benchmark/srhd_sod/plot.py build/srhd_sod
```

To skip the evolution and recompute the errors from the saved coefficients,
copy the six `hll*_*.csv` files from [results](results) into a new directory
and give its path to [compare.py](compare.py) or [plot.py](plot.py).
Each row holds a zero-based x-cell index followed by the three Legendre
coefficients for each of Sₓ, D and e = E − D. The local coordinate spans
[−1, 1]. The two-dimensional computation checks every transverse row
and all discarded modes before writing a single planar profile.

## Validation

The six runs used AstroTiger `f83bd51` on Sagan, GCC 15.2.0, Release
(`-O3 -DNDEBUG -march=native`), double precision. The analysis used NumPy
2.3.5 and Matplotlib 3.10.7. Each solver ran on a single HPX thread.
The 64² planar coefficients matched the corresponding final HDF5 checkpoint
of the production executable exactly for both choices of `solver`.

```sh
./build/astrotiger --run.problem=sod --run.mode=srhd --hydro.srhdSolver="$solver" \
  --output.interval=0 --checkpoint.interval=1000 --hpx:threads=1 --hpx:bind=none
```

Across all six runs the largest absolute drift in any conserved integral
was below 4.4 × 10⁻¹³. The largest discarded transverse coefficient or
row discrepancy was below 2.6 × 10⁻¹⁷. The exact contact and shock
satisfy all three Rankine–Hugoniot relations to within 10⁻¹⁴. The error
integrals use 128-point Gauss–Legendre quadrature per smooth subinterval.
Doubling to 256 points changed each integral by less than 0.0003%.
