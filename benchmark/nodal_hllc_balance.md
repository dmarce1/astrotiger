# Keeping HLLC shock control compatible with rotating stars

On MrCharlie the revised HLLC detector kept the peak density change below
3.26 × 10⁻¹⁴ through a full turn of an independently initialized rotating
polytrope. The planar shock diagnostics matched the previous protected solver.
The Mach 20 sphere retained its suppression of the axial density spike.

## Why the previous switch failed

Rigid rotation has velocity Ω × x. Points separated along a Cartesian face
normal have the same normal velocity even when their pressures differ
substantially. At the surface of a star the pressure ratio can easily exceed
two. Rounding momentum and density separately can reverse the ordering of
the two normal velocities. With the former strict sign test, the live gas
could then select HLLE with widened waves while the independently recovered
equilibrium selected HLLC. Subtracting the two numerical fluxes left a finite
residual. The problem occurs even when the two states differ by only one
representable increment.

The [detector](../include/transverse_shocks.hpp) now requires both

    max(pL, pR) > 2 min(pL, pR)
    uL − uR > 0.06 max(aL, aR)       a² = γ p / ρ

Here u is the projected velocity. The test uses the existing sound speeds
on normal faces and the corresponding mean-state speeds for transverse
flags. A transverse flag alone still suppresses the contact contribution
without widening the waves. The invalid-star fallback, 1D solver,
equilibrium recovery and perturbation evolution are unchanged. The optional
pressure-only ADC weighting is unchanged. Its optional normal widening
uses the new compression test.

The [modal](../include/hyper_subgrid.hpp) and [nodal](../include/nodal_simd.hpp)
stencils evaluate mean sound speeds only for pressure jumps above the ratio
threshold. The nodal predictor reuses its scratch storage for one more
inverse-density value per element. The solver stores no additional flags.
The standalone stellar benchmark calls the normal Riemann solver directly.
The grid and shock tests below exercise the transverse stencil separately.

### Choice of scale

[Prior work on spectral refinement](https://www.sciencedirect.com/science/article/pii/S0021999124005035)
uses a discrete velocity divergence normalized by sound speed, with a critical
compression of 0.06. [Simon and Mandal](https://arxiv.org/abs/1803.04954)
control HLLC antidiffusion using a multidimensional pressure sensor.
[Berberich et al.](https://arxiv.org/abs/1903.05154) evolve deviations from
a reference solution. I found no direct precedent for this particular
combination. Using the larger of the two sound speeds makes the criterion
symmetric and avoids division by a small sound speed near vacuum.

For γ = 5/3 the [normal shock relations](https://www.grc.nasa.gov/www/k-12/airplane/normal.html)
at a pressure ratio of two give upstream Mach squared 9/5 and compression
ratio 3/2. The velocity drop divided by the downstream sound speed is
√(3/20) ≈ 0.387, well above 0.06. A numerically spread front can have
much smaller jumps on individual faces. The choice is empirical. Both
switches still have finite thresholds, so their behavior exactly at a
threshold and stability for arbitrary shock geometries remain open.

## Rotating polytropes

The [stellar runs](results/nodal_hllc_balance_mrcharlie.csv) used the
same source for the baseline at `b6b6401` and the revised detector. Each
element has 4³ Lobatto nodes. The grid is Cartesian with self-gravity,
a free surface and vacuum. The solver fits one rotating polytrope from
the gas without a supplied equilibrium. All runs used SSPRK(10,4), CFL
0.48, local energy redistribution, linear and angular momentum conservation
and directed transport. HLLC is used between elements. The flux labels
select the internal subcell solver.

The numbers are the largest absolute density changes at any node over all
completed steps. Initial central density is one. Axial Ω = (0, 0, 0.09)
and tilted Ω = (0.03, 0.06, 0.06). Each short run covers one dynamical
time. LLF histories for the six matched short runs were byte-identical.

| Elements | Axis | Previous HLLC | Revised HLLC | LLF |
|---|---|---:|---:|---:|
| 8³ | Axial | 5.68e−6 | 9.99e−15 | 8.66e−15 |
| 8³ | Tilted | 3.62e−6 | 7.77e−15 | 9.33e−15 |
| 12³ | Axial | 2.74e−5 | 1.09e−14 | 1.27e−14 |
| 12³ | Tilted | 6.13e−5 | 1.24e−14 | 1.31e−14 |
| 16³ | Axial | 9.86e−6 | 1.60e−14 | 1.37e−14 |
| 16³ | Tilted | 1.26e−5 | 1.90e−14 | 1.78e−14 |

Each full turn on 8³ took 414 steps, about 17.216 dynamical times.
L1 is the integrated absolute density change divided by initial mass.

| Axis | HLLC peak Δρ | LLF peak Δρ | HLLC peak L1 | LLF peak L1 |
|---|---:|---:|---:|---:|
| Axial | 2.78e−14 | 2.16e−14 | 9.67e−15 | 1.04e−14 |
| Tilted | 3.25e−14 | 2.55e−14 | 8.69e−15 | 7.02e−15 |

Across 20 revised equilibria, including both 12³ axes through three
dynamical times, all 25,240 Euler stages completed without subdivisions,
equilibrium fallbacks or heat shortfalls. Initially dry nodes stayed empty.
The smallest thermal energy density recorded by the work, mixing and transport checks was 3.51e−12. The
following peak budgets include export through all six open boundaries.
Energy includes half the mass-weighted gravitational potential.

| Error | HLLC | LLF |
|---|---:|---:|
| Mass / M₀ | 1.30e−15 | 1.36e−15 |
| Energy / abs(E₀) | 4.11e−15 | 3.75e−15 |
| Linear impulse / M₀ | 1.29e−15 | 1.52e−15 |
| Angular impulse / abs(L₀) | 1.10e−14 | 9.54e−15 |

The [scaled, oblique regression](check_recovery.cpp) failed with the old
detector. The revised solver holds the exact recovered state bitwise fixed
and the independently scaled state to 1.33e−15 in both fluxes after one
step. Signed 1e−14 kicks still propagate. Two additional 12³ runs with
a radial 1e−9 velocity kick had peak density changes of 1.6753e−9 in
both fluxes through three dynamical times.

## Carbuncle checks

The [stationary planar regression](../tests/test_subgrid.cpp) used 12²
piecewise-constant cells, an alternating ±1e−7 perturbation and 1,200
steps. The [moving shock setup](../README.md#carbuncle-control) used
128² cells through time 0.4. The diagnostics below matched the protected
baseline to every printed digit.

| Diagnostic | x | y |
|---|---:|---:|
| Mach 7, maximum row density difference | 1.78e−15 | 4.88e−15 |
| Mach 20, maximum row density difference | 1.78e−15 | 7.55e−15 |
| Quirk, absolute adjacent-row entropy difference | 7.6336774768e−7 | 7.63367746348e−7 |

The [3D FV bow shocks](results/hllc_balance_bow_mrcharlie.csv) used Mach 20,
the same seeded 1e−6 perturbation and 16 flow times. Axial excess compares
the on-axis density near 1.12 R with the mean of its four neighbors in the
same radial layer. The unprotected runs use HLLC at `0927edc`
without carbuncle control. The other two retain both normal and transverse
protection.

| Elements | Unprotected | Previous | Revised | Revised final mirror RMS |
|---|---:|---:|---:|---:|
| 49³ | +3.28876% | +0.063962% | +0.063961% | 1.15e−14 |
| 61³ | +11.73508% | −0.062938% | −0.062937% | 4.49e−14 |

On 61³ the final shock standoff changed from 0.214957 R to 0.214574 R
(0.019 radial cell). This is a first-order sphere comparison. It does
not test the [separate P1 pressure-ratio issue](bow_shock_61.md).

As an integration check, a separate build applied the acoustic test to
the `compress` condition in the continuous pressure blend at `9d38bec`.
It passed the scaled rotating-star regression with both solvers. The
tables above use the original binary pressure-ratio test throughout.

The [combined detector and pressure blend](nodal_hllc_blend.md) follow-up
compares both subcell fluxes and tracks the 61³ P1 bow shock through
32 flow times.

## Reproduction on MrCharlie

For the tables above, use the binary pressure switch at `b421884`.
Run from that revision’s project root with GCC 13, C++23 and double-precision FFTW.
The bow driver also accepts the older detector API when compiled against
its archived headers. Use `-DORIGINAL_HLLC` for `0927edc`.

~~~sh
flags="-std=c++23 -O3 -DNDEBUG -march=x86-64-v3 -ffp-contract=off -Iinclude"
g++-13 $flags benchmark/nodal_star_3d.cpp -lfftw3 -o star
g++-13 $flags benchmark/check_recovery.cpp -lfftw3 -o recovery
./recovery
for flux in HLLC LLF; do
    for n in 8 12 16; do
        for axis in spin tilt; do
            ./star "$flux" "$n" "$axis" auto 1 0.48 neighbor angular directed
        done
    done
    for mode in spin tilt tiny; do
        ./star "$flux" 12 "$mode" auto 3 0.48 neighbor angular directed
    done
    ./star "$flux" 8 spin auto 17.21605523746 0.48 neighbor angular directed
    ./star "$flux" 8 tilt auto 17.21599289288 0.48 neighbor angular directed
done
g++-13 $flags benchmark/bow_shock.cpp -o bow
for n in 49 61; do
    ./bow "$n" 16 1e-6 "n$n" 4
done
~~~

The 34 stellar rows are the 12 baseline short runs, the same 12 revised
runs, four revised runs through three dynamical times, four revised turns and two
perturbation controls. Each CSV row summarizes a completed run.
