# HLLC with acoustic compression and a pressure blend

**MrCharlie · Rotating polytropes and a 61³ Mach 20 bow shock**

At [the normal flux](../include/euler_state.hpp#L366-L389) in `49ff4bd`, the
acoustic test decides whether to apply shock control. The pressure ratio
then determines how much of the widened two-wave flux to use. In the
matched stellar runs, the acoustic test restored equilibrium. On the sphere,
blending reduced the time-16 symmetry error by about 46,800× relative to the
same acoustic test with a hard pressure cutoff.

![Peak stellar density error and four bow-shock symmetry histories](results/nodal_hllc_blend.png)

| HLLC variant | Compression | Normal pressure test | Tilted 12³ star, peak Δρ | 61³ P1 bow, mirror RMS at time 16 |
|---|---|---|---:|---:|
| Old detector | Δu > 0 | Q > 2 | 6.13e−5 | 2.34e−5 |
| Blend only | Δu > 0 | 1.98–2.02 | 5.56e−5 | 1.65e−9 |
| Acoustic only | Δu > 0.06 a | Q > 2 | 1.24e−14 | 2.39e−5 |
| Combined | Δu > 0.06 a | 1.98–2.02 | 1.24e−14 | 5.11e−10 |

Here Δu = uL − uR, a is the larger sound speed and Q is the larger pressure
divided by the smaller one. For sufficient compression, the weight on the
normal shock flux is clamp((Q − 1.98)/0.04, 0, 1). All conserved components
use the same weight. Both endpoints use the same transverse flag. The
[transverse stencil](../include/transverse_shocks.hpp) uses element means,
the acoustic threshold and a binary Q > 2 test. The normal pressure transition
is continuous. The compression and transverse tests remain binary.

[Simon and Mandal](https://arxiv.org/abs/1803.04954) use pressure weights
for selected HLLC antidiffusion terms. A [spectral refinement study](https://www.sciencedirect.com/science/article/pii/S0021999124005035)
normalizes compression by sound speed. The full-flux interpolation comes
from the [sphere replays](bow_shock_61.md). I found no direct published
precedent for this precise combination. Both thresholds are empirical.

## Stellar equilibrium

The [34 new runs](results/nodal_hllc_blend_stars.csv) comprise 12 pressure-only
controls and 22 combined runs. HLLC handles element boundaries. HLLC or LLF
handles the internal subcell faces. Each Cartesian element has 4³ Lobatto
nodes. These are self-gravitating stars with a free surface and no atmosphere.
The solver reconstructs a uniformly rotating polytrope from the initial gas.
It receives no equilibrium profile. The axial and tilted initial angular
velocities are (0, 0, 0.09) and (0.03, 0.06, 0.06).

The table gives the largest absolute density change over all nodes and
completed steps. Initial central density is one. Time is in dynamical
units. Each full turn lasted about 17.216 dynamical times.

| Grid | Duration | Axial HLLC | Axial LLF | Tilted HLLC | Tilted LLF |
|---|---:|---:|---:|---:|---:|
| 8³ | 1 | 9.99e−15 | 8.66e−15 | 7.77e−15 | 9.33e−15 |
| 12³ | 1 | 1.09e−14 | 1.27e−14 | 1.24e−14 | 1.31e−14 |
| 16³ | 1 | 1.60e−14 | 1.37e−14 | 1.90e−14 | 1.78e−14 |
| 12³ | 3 | 2.65e−14 | 1.91e−14 | 2.84e−14 | 1.78e−14 |
| 8³ | Full turn | 2.78e−14 | 2.16e−14 | 3.25e−14 | 2.55e−14 |

The 22 combined CSV histories matched the [acoustic-only runs](nodal_hllc_balance.md)
byte for byte, including two 12³ perturbation controls with a 1e−9 radial
velocity kick. Both kicks produced peak density changes of about 1.68e−9.
The independently scaled oblique star in [check_recovery](check_recovery.cpp)
drifted by 1.33e−15 in one step with each flux. The recovered discrete model
was bitwise stationary and the signed 1e−14 perturbation checks passed.

All 20 combined equilibria completed without subdivisions, fallbacks or
heat shortfalls over 25,240 Euler stages. Initially dry nodes stayed dry.
The smallest recorded post-repair internal energy density in gas was
3.51e−12. The peak budgets include exported fluxes and gravitational energy.

| Error | HLLC | LLF |
|---|---:|---:|
| Mass / initial mass | 1.30e−15 | 1.36e−15 |
| Energy / absolute initial energy | 4.11e−15 | 3.75e−15 |
| Linear impulse / initial mass | 1.29e−15 | 1.52e−15 |
| Angular impulse / initial angular momentum magnitude | 1.10e−14 | 9.54e−15 |

## Shock checks

The [P1 DG calculation](bow_shock_dg.cpp) uses SSPRK2, Δt = 1/244, Mach
20 inflow and a density perturbation of amplitude 1e−6 with seed 12345.
The [histories](results/nodal_hllc_blend_61.csv) sample every quarter flow
time. Mirror RMS compares density to both transverse reflections in the
central 15° cone through 1.35 sphere radii. Both cutoff runs end at 16.
The two blends continue to 32. Each long run takes 7,808 steps.

| P1 variant | Peak mirror RMS for 16 < t ≤ 32 | Peak time | RMS at 32 | Standoff at 32 (R) | Pressure width (cells) |
|---|---:|---:|---:|---:|---:|
| Blend only | 1.057e−7 | 19.00 | 2.177e−9 | 0.202553 | 1.46838 |
| Combined | 2.667e−9 | 19.50 | 1.570e−9 | 0.202554 | 1.46833 |

The combined run's largest sampled error after time 16 was 39.6× smaller
than with the blend alone. The difference at 32 was smaller, about 28%.
Earlier, both blended runs reached 1.08e−7 at time 0.25. These results
use one grid and one perturbation seed.

A symmetric density spike would pass the mirror test. At time 32, the
on-axis density at about 1.12 R exceeded the four-neighbor mean by 0.0615%
for both blends. The [axial pressure profile](bow_shock.py#L108-L133)
gives the 10–90% width and the 50% standoff above. Maximum sampled
relative mass and energy budget errors in the combined run were
3.06e−14 and 2.90e−14. The thermal fraction stayed above 0.00447.

The [field diagnostics](results/nodal_hllc_blend_fields.csv) also cover
the acoustic and finite-volume controls. At time 16, the separate first-order
[FV control](bow_shock.cpp)
had axial density excess −0.0443% and mirror RMS 4.28e−14. Its axial excess
was −0.0629% with the acoustic test alone and +11.735% without protection.
The FV and P1 tests use different spatial discretizations.

All 49 physics tests and 44 nodal hydrodynamics tests passed on MrCharlie.
The stationary Mach 7 and 20 regressions matched the earlier protected
solver on both axes, with maximum row density difference 7.55e−15. In the
[moving Quirk test](../README.md#carbuncle-control), the absolute adjacent-row
difference in p/ρ^γ rose from 7.63e−7 to 8.19e−7 (7.2%) with the blend.
The blend-only and combined values agreed to all printed digits. This is
one tradeoff in the measured cases. No general stability claim follows from
these tests.

## Reproduction

The combined solver is `49ff4bd`, the acoustic control is `b421884` and the
blend control is `9d38bec`. The old detector entries come from the archived
[stellar baseline](results/nodal_hllc_balance_mrcharlie.csv) at `b6b6401`
and [P1 baseline](results/bow_shock_dg_history.csv) at `b0ca724`. The
[blend-only sphere history](results/bow_shock_continuous_61_long.csv) is
also archived. The new acoustic and combined P1 runs used 12 and 24 OpenMP
threads respectively. The combined executable matched the shared MrCharlie
build byte for byte. The two end-state fields for the blended runs are at
time 32. All time-16 comparisons of those two runs use the saved histories.

Run from the repository root with Bash, GCC 13.3 and FFTW. Set
`OMP_NUM_THREADS` to the available allocation. For the pressure-only
stellar controls, extract just `include` from `9d38bec` over the combined
headers before compiling the same driver for one dynamical time. For the
acoustic-only DG run, use `b421884` and stop at 16.

~~~sh
work=$(mktemp -d)
git archive 49ff4bd include benchmark/{bow_shock_dg.cpp,bow_shock.cpp,bow_shock_sensor.hpp,nodal_star_3d.cpp,check_recovery.cpp} | tar -xf - -C "$work"
cd "$work"
flags="-O3 -DNDEBUG -ffp-contract=off -Iinclude"
g++-13 -std=gnu++23 -march=native -fopenmp $flags benchmark/bow_shock_dg.cpp -o bow
g++-13 -std=c++23 -march=x86-64-v3 $flags benchmark/bow_shock.cpp -o fv
g++-13 -std=c++23 -march=x86-64-v3 $flags benchmark/nodal_star_3d.cpp -lfftw3 -o star
g++-13 -std=c++23 -march=x86-64-v3 $flags benchmark/check_recovery.cpp -lfftw3 -o check
./check
./bow --check-corners
./bow 61 32 1e-6 dg61 4
./fv 61 16 1e-6 fv61 4
for f in HLLC LLF; do
    for n in 8 12 16; do
        for axis in spin tilt; do
            ./star "$f" "$n" "$axis" auto 1 0.48 neighbor angular directed > "$f.$n.$axis.1.csv"
        done
    done
    for mode in spin tilt tiny; do
        ./star "$f" 12 "$mode" auto 3 0.48 neighbor angular directed > "$f.12.$mode.3.csv"
    done
    ./star "$f" 8 spin auto 17.21605523746 0.48 neighbor angular directed > "$f.8.spin.turn.csv"
    ./star "$f" 8 tilt auto 17.21599289288 0.48 neighbor angular directed > "$f.8.tilt.turn.csv"
done
~~~
