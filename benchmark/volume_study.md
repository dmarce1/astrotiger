# Three-dimensional resolution study

Browse the convergence plots for [hydro](volume_figures/hydro.png),
[gravity](volume_figures/gravity.png), [MHD](volume_figures/mhd.png)
and [radiation](volume_figures/radiation.png).

Each row in [the error table](volume_results.csv) is one simulation.
The table lists the physical end time, reference, error, executable digest
and the rate since the preceding run. The rate is
log(error₁/error₂) / log(N₂/N₁). Negative rates are retained.
N is the x width. Doubling N multiplies the number of cells by eight
on a cube. Fractional transverse widths in the shadow ducts are rounded
to the nearest integer.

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
python3 benchmark/volume_convergence.py build/astrotiger movies --movies --workers 2
for name in noh rayleigh_taylor mhd_blast mhd_rotor crossing_beams double_shadow
do
    python3 benchmark/volume_movies.py movies "${name}_3d" "${name}_3d.mp4" --fps 9
done
```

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
  unit energy in total at startup. The Noh reference also takes the cold
  limit. The standing and travelling acoustic solutions are linear.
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

## Recorded campaign

MrCharlie ran 237 final solutions, spanning 73 series on three to five
meshes. The 43 physical setups comprise 13 hydro, six MHD, nine gravity
and 15 radiation comparisons. Each radiation setup has three series.
The run loop uses single-worker HPX with a fixed process mask.
The CPU Release configuration used GCC, `-O1 -DNDEBUG`, James enabled,
and Helmholtz and MMS disabled. The base was `9dbb7c1` with the volume
implementation under development. The CSV records each executable's
full SHA-256 digest. These are the four builds represented in the data.

| SHA-256 prefix | Rows | Scope |
|---|---:|---|
| 6c403cc1 | 36 | New Newtonian profiles and Ryu–Jones, before the change to the emitter startup |
| 7dc1b296 | 189 | Vacuum startup for the emitter and exact transverse cancellation for identical states. Includes the 32 × 128 × 32 crossing-beam movie endpoints |
| efad65a2 | 3 | Double shadow at N=80 after guarding the exponential outside the cloud |
| fb2f02c6 | 9 | Rerun of every single-shadow mesh after checking and restoring single-ray identities to roundoff |

The emitter initially failed an M3 inversion when initialized by
projecting the steady solution. The recorded runs all use a common
vacuum startup. Two high-resolution shadow issues were fixed during
the study. The exponent overflowed near the domain corners, where the
density already rounds to the ambient value, and roundoff in a single
beam led to a negative angular variance in M3. No failed run contributes
an error. For the two hydro movies, step-zero output was generated with
the corrected output hook. The next frame matched the original run
byte for byte. All six H.264 movies use 1440 × 720 frames at 9 fps.

| Case | N | Output frames | Display |
|---|---:|---:|---|
| Spherical Noh | 32 | 44 | Three density cuts |
| Rayleigh–Taylor | 32 | 55 | Three density cuts |
| Magnetic blast | 40 | 57 | Three pressure cuts |
| Magnetic rotor | 40 | 37 | Three pressure cuts |
| Crossing beams | 32 | 61 | M1, M2 and M3 in the positive central z plane |
| Double shadow | 60 | 55 | M1, M2 and M3 in the positive central z plane |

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
all three ranks. The crossing-beam errors barely move from N=16 to 32
and the sphere error is nonmonotonic. In the latter case the center
sampling of a sharp spherical opacity boundary changes the represented
source volume as the mesh changes. Neither case establishes a limiting
closure difference. The original periodic streaming driver also uses
different numerical fluxes for M1 and higher orders.
