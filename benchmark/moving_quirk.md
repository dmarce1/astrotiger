# Moving Quirk shock with earlier transverse damping

On MrCharlie, lowering the transverse pressure-ratio threshold from 2 to √2
reduced the adjacent-row entropy difference at the original shock column by
**17.3×**. The full-grid RMS fell **26.1%**. Both measured improvements held
across both coordinate axes and five CFL fractions. The normal pressure
blend and the acoustic test are unchanged.

![Moving shock probe versus CFL fraction and density mirror RMS versus flow time](results/moving_quirk.png)

## What changed

The [transverse stencil](../include/transverse_shocks.hpp) marks the two
elements sharing a compressive jump in their mean states. Faces perpendicular
to that jump can then use HLLE to damp perturbations along the shock front.
The change affects only the pressure test in this stencil. It adds no
neighbor reads, storage, divisions or square roots at run time.

If a pressure rise greater than twofold is spread over two interfaces, the
product of the two successive pressure ratios exceeds two. At least one
exceeds √2. This motivates an earlier **local** threshold. An isolated
1.42-fold jump can also qualify. In every case the normal velocity drop in
the direction of the jump must still exceed 0.06 times the larger sound
speed. Without that compression a steep pressure gradient alone cannot
activate the flag.

The ordinary HLLC normal flux still blends between 1.98 and 2.02 and the
two-argument pressure test used by the paired stellar fluxes still uses 2.
The [regression test](../tests/test_physics.cpp) distinguishes 1.41 and 1.42,
reverses the pressure gradient, checks weak compression and verifies the
normal threshold separately.

[Kim et al.](https://www.sciencedirect.com/science/article/pii/S0021999109003842)
use a transverse shock sensor to combine HLLC and HLL.
[Simon and Mandal](https://arxiv.org/abs/1803.04954) weight selected
HLLC antidiffusion terms with a multidimensional pressure sensor. I found
no published validation of this particular √2 threshold for the combined
detector. It is a heuristic. It can increase transverse diffusion near
moderate compressions.

## Moving shock

The [driver](moving_quirk.cpp) uses the same initial states and probe as the
[earlier test](../README.md#carbuncle-control). It evolves 128² constant
elements with forward Euler through time 0.4, copies the updated adjacent
cell to either end of the shock-normal direction and wraps transversely.
The probe is the absolute difference in p/ρ^γ between rows 0 and 1 at
column 50. Grid RMS and maxima use every adjacent-row pair in every
column, including the periodic seam.

| At CFL fraction 0.40 | Hard switch | Normal blend | Revised transverse test |
|---|---:|---:|---:|
| Entropy probe | 7.634e−7 | 8.186e−7 | 4.723e−8 |
| Entropy RMS | 2.312e−4 | 2.312e−4 | 1.709e−4 |
| Maximum entropy difference | 8.781e−4 | 8.780e−4 | 6.457e−4 |
| Maximum density difference | 6.083e−4 | 6.083e−4 | 4.575e−4 |

The 7.2% regression was concentrated at the probe. The original grid RMS
changed by only 0.002% when the normal blend was introduced. The revised
transverse test improved all four metrics for every matched comparison.

| CFL fraction | Hard switch | Normal blend | Revised transverse test |
|---:|---:|---:|---:|
| 0.30 | 7.65e−7 | 9.13e−7 | 7.32e−8 |
| 0.35 | 9.59e−7 | 9.36e−7 | 9.48e−8 |
| 0.40 | 7.63e−7 | 8.19e−7 | 4.72e−8 |
| 0.45 | 8.47e−7 | 8.69e−7 | 8.92e−8 |
| 0.50 | 9.95e−7 | 1.06e−6 | 1.90e−7 |

Each entry is the larger probe value across the two axes. The [30 runs](results/moving_quirk.csv)
used separately compiled headers for the hard switch at `b421884`, the
normal blend at `2a58caa` and the new test on the same base. All three took
1,225 steps at 0.40. An exploratory sweep of symmetric linear normal blends
with half-widths from 0.01 through 0.50, keeping the transverse threshold
at 2, failed to recover the hard-switch probe value at 0.40. Moving the
normal transition to higher ratios also helped in some cases. Adjusting
only the transverse test leaves the validated [normal transition](bow_shock_61.md)
intact.

## Rotating polytropes

The [standard 22 stellar histories](nodal_hllc_blend.md#stellar-equilibrium)
reproduced byte for byte, including the two small radial perturbations.
This is a control. The standalone driver at `2a58caa` calls the pairwise
flux with its default empty transverse mask.

A [validation patch](moving_quirk_star.patch) connects the transverse stencil
to that driver. Each Euler stage computes Lobatto-weighted conserved means
of the live gas and uses their pressure, velocity and sound speed. A dry
ghost layer prevents periodic wraparound. Gas–vacuum pairs keep their
rarefaction treatment. The live and recovered equilibrium fluxes use the
same masks. Internal LLF fluxes ignore the masks, while both variants use
HLLC at element boundaries. In the [stellar results](results/moving_quirk_stars.csv),
`masked` counts flagged element directions accumulated over Euler stages.
Several lines can share one flag and some flags touch only dry gas.

The table gives peak absolute density changes over all nodes and completed
steps, for stars with unit central density and a free surface. The solver
recovered the rotating model from the gas. A turn takes about 17.216
dynamical times.

| Grid | Dynamical times | Axial HLLC | Axial LLF | Tilted HLLC | Tilted LLF |
|---|---:|---:|---:|---:|---:|
| 8³ | 1 | 1.07e−14 | 8.44e−15 | 1.02e−14 | 9.77e−15 |
| 12³ | 1 | 1.32e−14 | 1.50e−14 | 8.99e−15 | 1.23e−14 |
| 16³ | 1 | 1.61e−14 | 1.04e−14 | 1.67e−14 | 1.80e−14 |
| 12³ | 3 | 2.61e−14 | 2.35e−14 | 2.92e−14 | 1.92e−14 |
| 8³ | Full turn | 3.55e−14 | 2.66e−14 | 3.88e−14 | 2.33e−14 |

With the flags connected, all 20 equilibria finished without retries,
fallbacks or heat shortfalls over 25,240 Euler stages. The minimum recorded
internal energy density in gas after correction was 3.51e−12. The largest
relative mass and total energy balance errors were 2.05e−15 and 6.50e−15.
Net linear impulse divided by initial mass stayed below 1.35e−15 and
relative angular momentum error below 1.06e−14. Both 12³ radial velocity
perturbations of amplitude 1e−9 produced a density response of 1.68e−9.
The independent scaled-star check also retained its bitwise discrete
fixed point and its response to signed perturbations of 1e−14.

As a separate integration check, I also built the FFTW stellar driver from
`2697b49` with this header. Its paired normal decisions retain the 2-fold
threshold. One dynamical time of tilted 8³ rotation gave peak density changes
of 8.88e−15 with HLLC and 9.33e−15 with LLF. Its recovery tests passed.

## 61³ Mach 20 bow shock

The [P1 DG run](bow_shock_dg.cpp) uses SSPRK2 at Δt = 1/244 with the same
initial density perturbation of amplitude 1e−6 and MT19937 seed 12345.
Relative mirror RMS compares density with both transverse reflections
inside the 15° cone through 1.35 R. The [old](results/bow_shock_acoustic_61.csv)
and [new](results/moving_quirk_bow.csv) histories sample every quarter flow
time. The tabulated peaks are maxima of those samples.

| Mirror RMS | Normal blend, transverse Q > 2 | Revised Q > √2 |
|---|---:|---:|
| Peak for 7 < t ≤ 16 | 9.55e−9 at 8.50 | 6.56e−9 at 8.25 |
| At t = 16 | 5.11e−10 | 5.79e−11 |
| Peak for 16 < t ≤ 32 | 2.67e−9 at 19.50 | 9.66e−10 at 26.25 |
| At t = 32 | 1.57e−9 | 2.98e−12 |

Both runs peaked after initialization at t = 0.25 near 1.07e−7. The
revised run had a brief late increase from 1.44e−12 at t = 26 to
9.66e−10 at 26.25. By 26.5 it had fallen to 5.42e−11. The 527× reduction
at the endpoint is larger than the 2.76× reduction in the largest sample
over the entire second half.

The [every-step follow-up](bow_shock_corner.md) traced this burst to
the P1 corner limiter and refined its slope scale. The historical run
above used the 16-bisection driver from `85827f0`.

The [final field checks](results/moving_quirk_fields.csv) independently
reproduced the mirror error. A symmetric density spike could pass that
test, so I also compared axial density near 1.12 R with its four neighbors.
The excess was +0.0615% for both runs. The 10–90% pressure width changed
from 1.46833 to 1.46826 cells and the standoff shifted by +1.93e−6 R.
The nose pressure deficit stayed at 4.64%. Maximum sampled relative
mass and energy budget errors were 4.38e−14 and 2.65e−14. The minimum
reported thermal fraction exceeded 0.00447.

In the separate [first-order FV run](bow_shock.cpp) at time 16, the axial
density excess moved from −0.0443% to −0.0133%. Mirror RMS was 3.18e−14.
The FV nose pressure deficit increased from 2.70% to 2.74%. These results
cover one seeded perturbation on this mesh.

## Reproduction on MrCharlie

The comparisons used GCC 13.3 at `-O3 -DNDEBUG -ffp-contract=off`, with
`-march=x86-64-v3` for the Quirk and stellar comparisons and
`-march=native -fopenmp` for P1 DG. The CMake target also reproduced the
standard Quirk probe with native code generation. HPX used the local MPI
build. All 50 physics, 44 nodal hydro and two stationary Mach 7 and 20
shock tests passed. The sphere corner checks passed and the uniform and
smooth wave checks reproduced the archived errors to printed precision.

Run these commands from the project root. For an older control use that
revision's include tree with the same moving-shock source.

~~~sh
work=$(mktemp -d)
export HPX_DIR="$HOME/local/hpx-2.0.0-mpi/lib/cmake/HPX"
cmake -S . -B "$work/build" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
    -DHPX_DIR="$HPX_DIR" -DHPX_WITH_PARCELPORT_MPI=ON -DHPX_WITH_PARCELPORT_TCP=OFF
cmake --build "$work/build" --target moving_quirk
for cfl in 0.30 0.35 0.40 0.45 0.50; do
    "$work/build/moving_quirk" "$cfl"
done
flags="-O3 -DNDEBUG -ffp-contract=off -Iinclude"
git archive 85827f0 include benchmark/bow_shock_dg.cpp benchmark/bow_shock_sensor.hpp | tar xf - -C "$work"
g++-13 -std=gnu++23 -march=native -fopenmp -I"$work/include" $flags "$work/benchmark/bow_shock_dg.cpp" -o "$work/bow"
"$work/bow" --check-corners
OMP_NUM_THREADS=16 OMP_PROC_BIND=true OMP_PLACES=cores "$work/bow" 61 32 1e-6 "$work/p1" 4
g++-13 -std=c++23 -march=x86-64-v3 $flags benchmark/bow_shock.cpp -o "$work/fv"
"$work/fv" 61 16 1e-6 "$work/fv61" 4
~~~

To rerun the stellar validation after the gravity driver refactor, apply
the patch to the pinned source in scratch space. Reuse the 22 calls in
the [stellar run matrix](nodal_hllc_blend.md#reproduction) with the patched
binary. The production star driver is unchanged.

~~~sh
git archive 2a58caa include benchmark/nodal_star_3d.cpp benchmark/check_recovery.cpp | tar xf - -C "$work"
cp include/transverse_shocks.hpp "$work/include/"
patch -d "$work" -p1 < benchmark/moving_quirk_star.patch
cd "$work"
g++-13 -std=c++23 -march=x86-64-v3 $flags benchmark/nodal_star_3d.cpp -lfftw3 -o star
g++-13 -std=c++23 -march=x86-64-v3 $flags benchmark/check_recovery.cpp -lfftw3 -o check
./check
./star HLLC 8 tilt auto 17.21599289288 0.48 neighbor angular directed
./star LLF 8 tilt auto 17.21599289288 0.48 neighbor angular directed
~~~
