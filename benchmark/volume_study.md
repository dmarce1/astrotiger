# Three-dimensional resolution study

Browse the convergence plots for [hydro](volume_figures/hydro.png),
[gravity](volume_figures/gravity.png), [MHD](volume_figures/mhd.png)
and [radiation](volume_figures/radiation.png).
The [radiation refinement plot](volume_figures/refinement.png) compares
grid changes and closure differences directly. The [first crossing](volume_figures/beam_cut.png)
shows the light left between the beams. The [wall shock plot](volume_figures/noh_wall.png)
compares the global error with the specific internal energy error next to the wall.
The [P2 DG and SSPRK3 follow-up](volume_dg_study.md) compares the crossing
beams and emitting sphere against these first-order controls at every grid width.

Each row in [the error table](volume_results.csv) is one simulation.
The table lists the physical end time, reference, error, executable digest
and the rate since the preceding run. The rate is
log(error₁/error₂) / log(N₂/N₁). Negative rates are retained.
N is the x width. Doubling N multiplies the number of cells by eight
on a cube. Fractional transverse widths in the shadow ducts are rounded
to the nearest integer.

## Spatial discretization and time integration

The [run plan](volume_convergence.py) keeps each problem's default method.
A moment rank M1, M2 or M3 specifies the angular approximation, independent
of the spatial polynomial degree. For DG the catalog's order 3 means a
total-degree P2 modal Legendre basis with ten modes per field in 3D.

| Cases in this study | Spatial discretization | Time integration |
|---|---|---|
| Sod, Sedov | P2 modal DG, HLLC | Three-stage SSP-RK3 |
| Other 3D hydro, including both Noh geometries in the cube | Piecewise-linear finite volumes, HLLC | Two-stage SSP-RK2 |
| Magnetic waves, tilted vortex and field loop | P2 modal DG with constrained transport | Three-stage SSP-RK3 |
| Ryu–Jones, magnetic blast, rotor and Orszag–Tang | Piecewise-constant finite volumes with constrained transport | Forward Euler |
| Static gravity | Second-order Poisson stencil | Static solve |
| Jeans, translated slab and free fall | Limited linear finite volumes with Poisson gravity | Explicit midpoint |
| Cartesian gray benchmarks, including the beams and emitter | Piecewise-constant finite volumes, global Lax–Friedrichs | Forward Euler transport, local implicit source step when applicable |

The cylindrical `noh` uses P2 modal DG with six modes in two dimensions
and SSP-RK3. The 1D `noh_wall` uses the same finite-volume method as
`noh_wall_3d`. The original periodic streaming and Gaussian drivers have
their own [radiation campaign](radiation_campaign.md).

## Reproducing the runs

Use a CPU build with James gravity and HDF5 enabled. The scripts use
Python 3.11 or later, NumPy, SciPy, h5py, Matplotlib, Linux taskset and
ffmpeg with libx264. Use a clean directory for each binary and run on
an assigned CPU set. Each worker uses one hardware thread. To resume a
partially completed batch, use the same executable and flags.

```sh
python3 benchmark/volume_convergence.py build/astrotiger study --workers 2
python3 benchmark/volume_results.py study results.csv
python3 benchmark/volume_plots.py results.csv figures
python3 benchmark/volume_refinement.py study results.csv figures
python3 benchmark/volume_convergence.py build/astrotiger movies --movies --workers 2
for name in noh noh_wall rayleigh_taylor kelvin_helmholtz mhd_blast mhd_rotor \
            orszag_tang crossing_beams double_shadow emitting_sphere point_source
do
    python3 benchmark/volume_movies.py movies "${name}_3d" "${name}_3d.mp4" --fps 9
done
python3 benchmark/volume_movies.py movies kelvin_helmholtz_3d kelvin_helmholtz_pair_3d.mp4 --fps 9 --kh-pair
# The earlier movie uses 32 × 128 × 32 cells and output every 12 steps.
for m in 1 2 3
do
    case_name=crossing_beams_3d_m$m
    mkdir -p "movies32/$case_name"
    (cd "movies32/$case_name" && ../../build/astrotiger --run.problem="$case_name" --grid.cellsPerAxis=32 --output.enabled=true --output.interval=12)
done
python3 benchmark/volume_movies.py movies32 crossing_beams_3d crossing_beams_original.mp4 --fps 9
```

For the wall shock run the [1D sweep](literature_hydro.md#planar-noh-wall-shock)
with `study/noh_wall` as the output directory and run
`python3 benchmark/noh_wall_study.py study figures`.

For a subset, supply the same `--select` regular expression to both run
and analysis scripts. For instance `--select '^point_source_3d_'` picks
three grids per closure. Movie frames use the actual output times,
without interpolation or inferred intermediate states. The log and
the exact run options remain in each output directory.

## Which errors have analytic meaning?

* Hydro comparisons use cell-mean density or velocity. For Sod the two
  periodic Riemann fans have not met at t=0.06. The integrated curves in
  [volume_shocks.py](volume_shocks.py) follow
  [Ketcheson, LeVeque & del Razo](https://faculty.washington.edu/rjl/riemann_book/Euler_equations.html).
  The spherical [Sedov solution of Kamm](https://cococubed.com/papers/kamm_2000.pdf)
  assumes a cold medium and a point source, whereas eight cells receive
  unit energy in total at startup. The spherical Noh reference takes the cold limit. The planar wall
  solution uses the actual upstream pressure. The standing and travelling acoustic solutions are linear.
  Vortex quadrature, periodic seams and shock-cell sampling contribute to
  errors. The fast dense cube runs to t=0.01, or 1.423 x crossings.
* The magnetic wave tests compare the density with the integrated
  linear modes. The circular Alfvén wave is nonlinear and exact.
  The translated magnetic vortex uses t=5. The weak field loop uses
  t=0.5 and compares against passive advection. The reference omits
  magnetic back reaction. The [MHD guide](volume_mhd.md) describes the
  Ryu–Jones plateau solution and the tilted coordinates.
* Static [gravity](literature_gravity.md) uses relative L2 acceleration
  error with second-order differences. The sphere and primary aligned
  binary, prism and spheroid use isolated James boundaries. The sinusoidal
  gravity mode, translating slab and Jeans modes are periodic. The
  slab has finite amplitude and the Jeans predictions are linear. Cold
  free fall compares the central density to the pressureless prediction
  at t=0.7 in a calculation with finite gas pressure.
* [Radiation](volume_radiation.md) uses identical meshes and end times for
  the three moment orders. Ray solutions use volume averages for the
  crossing beams and attenuation integrals sampled at cell centers for
  the shadows. For line and point pulses the metric integrates the absolute
  difference in enclosed energy over radius, with no leakage rescaling.
  The emitter uses steady full-transport energy at the cell centers.
  The hot front transports the original angular intensity along
  characteristics. The Su–Olson reference numerically inverts a Fourier
  and Laplace transform with reflected walls. The acoustic comparison
  follows the linear mode for each closure and scales density error by
  the input amplitude. The pressure tube and equilibrium bulb compare
  with diffusion approximations. Gaussian comparisons use linear P1.
  The existing streaming cases have exact advected profiles and use
  the periodic solver's phase symmetry.
* The [radiation reference code](volume_radiation_reference.py) identifies
  each quadrature and normalization. Moment errors against transport
  include spatial, temporal, angular and closure errors. An observed
  rate on three small meshes cannot isolate a continuum closure error.
  Repeated points for the two-beam and shadow solutions can coincide
  because M2 and M3 both represent the incident directions exactly.

The nonlinear mixing and shock-interaction tests, radiating shocks,
time-dependent Ensman heating and cooling, dusty shell, radiating blast,
Marshak boundary problem and material-exchange tests do not have an
exact solution for the full configurations used here. Their smoke
checks exercise the appropriate budgets and boundary conditions. The
study does not assign an analytic order from those checks.

## Comparing the two radiation fields

[The detailed table](volume_figures/refinement.csv) contains three
different volume means of absolute differences in energy density.

* `error` compares a field with the ray or transport reference.
  [Jiang, Stone and Davis, §5.4](https://arxiv.org/pdf/1403.6126#page=10)
  examine beam broadening under refinement. Our extension also limits the
  source in z. The [uniform sphere](https://arxiv.org/pdf/1701.07027#page=7)
  starts in vacuum, with fixed opacity 8 inside the radius-one sphere.
* `change` compares E at N with E at N/2. We average each group of eight
  children onto its parent, as in [finite-volume restriction](https://amrex-codes.github.io/amrex/doxygen/classamrex_1_1MLCellLinOpT.html).
  The cell means conserve the volume integral. This test only uses complete
  2:1 grid pairs. Blank entries have no matching parent.
* `gap` compares two closures at identical N. A gap much smaller than a
  grid change is difficult to interpret as a limiting closure difference.
  These field differences can be large even for two nearly equal scalar
  errors. The table also gives the signed fractional error in the volume
  of the emitting region represented by cell centers.

The [beam cut](volume_figures/beam_cut.png) averages over 0.45 ≤ y ≤ 0.55
and 0.45 ≤ z ≤ 0.55. The first crossing of the central rays occurs
at y = 0.25. At y = 0.5 they have separated again to x = 0.25 and
x = 0.75. Averaging the exact aperture over this y interval gives
a triangle at each position. For `dark_E` we also average over
0.4 ≤ x ≤ 0.6, which has exact energy zero. The weights are the lengths
of intersection with each cell. At coarse resolution a cell can straddle
the edge of the sampling region, introducing another averaging error.
The [2D comparison](literature_suite/refinement.md) used the same x and y
intervals. In 3D numerical diffusion can spread light outside the
beam height even though the incident directions have no z component.

## Recorded campaign

MrCharlie ran 261 final solutions, spanning 74 series on three to eight
meshes. The 44 physical setups comprise 14 hydro, six MHD, nine gravity
and 15 radiation comparisons. Each radiation setup has three series.
The run loop uses single-worker HPX with a fixed process mask.
The CPU Release configuration used GCC, `-O1 -DNDEBUG`, James enabled,
and Helmholtz and MMS disabled. The original 237 rows used `9dbb7c1` with the volume
implementation under development. For the extension we used the same
binary for all 21 additional radiation solutions. The planar Noh solver
was built on `d3442fb` with the wall shock changes from `21e3094`. The CSV records each executable's
full SHA-256 digest. These are the five builds represented in the data.

| SHA-256 prefix | Rows | Scope |
|---|---:|---|
| 6c403cc1 | 36 | New Newtonian profiles and Ryu–Jones, before the change to the emitter startup |
| 7dc1b296 | 210 | Vacuum startup for the emitter and exact transverse cancellation for identical states. Includes both crossing-beam movie endpoints and the emitting-sphere movie endpoint |
| efad65a2 | 3 | Double shadow at N=80 after guarding the exponential outside the cloud |
| fb2f02c6 | 9 | Rerun of every single-shadow mesh after checking and restoring single-ray identities to roundoff |
| 39e6d567 | 3 | Planar Noh wall shock on 16³, 32³ and 64³ grids |

The emitter initially failed an M3 inversion when initialized by
projecting the steady solution. The recorded runs all use a common
vacuum startup. Two high-resolution shadow issues were fixed during
the study. The exponent overflowed near the domain corners, where the
density already rounds to the ambient value, and roundoff in a single
beam led to a negative angular variance in M3. No failed run contributes
an error. For the original two hydro movies, step-zero output was generated with
the corrected output hook. The next frame matched the original run
byte for byte. The H.264 movies use 9 fps at 1440 × 720, except the paired
Kelvin–Helmholtz movie at 1440 × 1200. The latter shows density above
transverse velocity and uses the same snapshots as the velocity-only cut.

| Case | N | Output frames | Display |
|---|---:|---:|---|
| Spherical Noh | 32 | 44 | Three density cuts |
| Rayleigh–Taylor | 32 | 55 | Three density cuts |
| Magnetic blast | 40 | 57 | Three pressure cuts |
| Magnetic rotor | 40 | 37 | Three pressure cuts |
| Crossing beams | 32 | 61 | M1, M2 and M3 in the positive central z plane |
| Double shadow | 60 | 55 | M1, M2 and M3 in the positive central z plane |
| Planar Noh | 48 | 45 | Mean density, pressure and velocity vs. the exact step |
| Kelvin–Helmholtz | 40 | 60 | Density and transverse velocity in three planes |
| Orszag–Tang | 40 | 33 | Three pressure cuts |
| Crossing beams | 64 | 62 | M1, M2 and M3 in the positive central z plane |
| Scattering point source | 24 | 24 | M1, M2 and M3 in the positive central z plane |
| Emitting sphere | 24 | 58 | M1, M2 and M3 in the positive central z plane |

## Wall heating

The [1D and 3D data](volume_figures/noh_wall.csv) use the same solver
and boundary states. The shock locator picks the cell face with the
largest pressure drop. At t = 0.6 the exact front is at 0.20000075.
The 1D grids, all multiples of five, align almost exactly with the
front. They give a shock location of 0.2 on every grid. At 64³ the
nearest face is 0.203125, also the measured shock location.

For 50 to 800 cells the 1D mean absolute density error goes from
0.03485 to 0.00446. Across 16³ to 64³ it goes from 0.07942 to 0.02455.
The specific internal energy at the wall stays high by 13.61% at 800
cells and 15.94% at 64³. Volume convergence alone misses this local
error. On the eight grids the absolute mass and energy budget residuals
are below 6 × 10⁻¹⁵.

## Interpreting the measured rates

The two finest meshes give density rates of 2.03 for the isentropic
vortex and 1.90 for the translating self-gravitating slab. The periodic
Poisson acceleration error gives 2.00. Shock errors decline more slowly,
including 0.65 for Noh and 0.49 for Ryu–Jones. The 4³ to 12³ DG wave
series are short, so large fitted slopes there should not be treated as
asymptotic orders.

The line pulse at N=24 has integrated enclosed-energy errors of 0.18392,
0.16535 and 0.16517 for M1, M2 and M3. The point pulse gives 0.21210,
0.21124 and 0.21115. On these grids the last refinement changes each
error by more than the M2–M3 gap. The single-shadow rate is 0.67 for
all three ranks. For the original periodic streaming driver M1 and the
higher orders use different numerical fluxes. For the beams and emitting
sphere all ranks share the same discretization. Optically thick faces in
the sphere use a diffusion correction subject to realizability.

### Crossing beams

All three closures use grids with N = 8, 16, 24, 32, 48 and 64 in x and z
and 4N cells in y. From N = 32 to 64 the volume error against the exact
rays barely changes, from 0.03312 to 0.03310 for M1 and from 0.03638 to
0.03588 for M2 and M3. A smaller mean error for M1 can be misleading.
At the first crossing the M1 beams merge. The light between the outgoing
beams rises from 0.06715 to 0.08910. M2 and M3 give two peaks and the
energy in the dark band falls from 0.05988 to 0.05626. The exact peaks
reach one, much brighter than any of the three solutions at N = 64.

At N = 64 the mean absolute M1–M3 field difference is 0.01305, larger
than either change on doubling the mesh (0.00224 and 0.00621). The M2–M3
difference is below 3 × 10⁻¹⁸. Both retain enough moments to describe the
same two incident directions. The [two-ray limit](../include/radiation_plane.hpp)
checks that the higher moments remain consistent with their span. This
agreement is specific to the beams. Numerical diffusion still strongly
affects the solution, so these values do not measure the continuum error.

### Emitting sphere

The grids have N = 4, 6, 8, 10, 12, 16, 20 and 24 cells per axis.
On the four finest meshes the reference error falls for each closure.
From 12³ to 24³ it falls from 0.05542 to 0.02755 for M1, from 0.05685
to 0.03117 for M2 and from 0.05704 to 0.03145 for M3. Between 20³ and
24³ the respective rates are 1.33, 1.11 and 1.10. The full sequence
is nonmonotonic. At 12³ the cell-center mask gives 20.25% too much
emitting volume. At 24³ the excess is 0.80%.

The 12³ to 24³ field changes are 0.03051, 0.02847 and 0.02841. On
the 24³ mesh the M1–M3 gap is 0.004214 and the M2–M3 gap is 0.000420.
The field changes also increase between the 8³ to 16³ and 12³ to 24³
pairs. The finer results show improvement against steady transport,
but the changing spherical mask and grid errors still obscure the
limiting closure differences.
