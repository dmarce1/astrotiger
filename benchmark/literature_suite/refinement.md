# Radiation closure convergence

[Eight-page comparison](refinement/closure_convergence.pdf) ·
[Run diagnostics](refinement/runs.csv) ·
[Same-model changes](refinement/self.csv) ·
[Model differences](refinement/pairs.csv)

Queen Bee ran 45 standard cases plus six M1 flux controls, all at the
catalog end times. Grids are N × 4N for crossing beams, N × N for the
scattering line source and N spherical shells for the dusty shell.

| Problem | N | M1 versus M2 | M1 versus M3 | M2 versus M3 |
| --- | --- | ---: | ---: | ---: |
| Crossing beams | 32, 64, 128, 256, 512 | 106.41% | 106.41% | 0 |
| Scattering line source | 50, 100, 200, 400 | 50.99% | 51.98% | 32.16% |
| Dusty shell | 64, 128, 256, 512, 1,024, 2,048 | 42.41% | 12.24% | 32.16% |

Each entry is the finest-grid integrated absolute difference in radiation
energy density relative to the first model's energy. Large, persistent
differences indicate sensitivity to the angular model. They include the
remaining numerical error.

**Crossing beams.** M1 fills the region between the outgoing beams.
Its mean energy there hardly changed on the last doubling (0.39666 to
0.39711). For M2 and M3 it fell from 0.02991 to 0.00824 toward the exact
zero. The two higher orders agree at every grid size. The gap with M1
grew from 85.15% to 106.41%, exceeding the combined last shifts of 40.50%.
This gives strong evidence for a difference in angular representation.
All three retain visible spatial diffusion.

**Scattering line source.** The transport solution encloses 28.54% of
the pulse at r = 0.5. At 400², M1 encloses 11.31%, M2 34.28% and M3
28.18%. Across all radii, M3 has the smallest integrated discrepancy
(0.01729, versus 0.04865 for M2 and 0.11640 for M1). The M2–M3
energy gap grew from 16.93% to 32.16%. Its signed field moved by
16.21% of M2 energy on the last refinement. The distinction is clear
in the cumulative profile, but the pointwise shapes remain sensitive
to the grid. Both M2 and M3 give ∫ r² E dA = 0.50802, which includes
the expected discrete broadening above the continuum value 0.49051.

**Dusty shell.** The M2–M3 radiation gap grew from 30.23% to 32.16%.
The combined last changes were 5.46%, and the signed difference field
moved by 3.77%. Interior light accounts for most of the discrepancy.
Summing the shell-volume contributions to ‖E₂ − E₃‖₁ below 2r₀ gives
97.68% of the total. The pairwise gaps in radiation energy look
predominantly model dependent. At 2,048 shells, changing the M1
interior flux changes its energy field by 1.58%. With a common standard
M1 denominator, that switch moves the M1–M2 gap from 42.41% to 41.38%
and the M1–M3 gap from 12.24% to 11.02%.

| 2,048 shells | Mass-weighted radius / r₀ | Mass-weighted speed (km/s) | RMS width / r₀ |
| --- | ---: | ---: | ---: |
| M1 | 2.05389 | 27.251 | 0.01993 |
| M2 | 2.04124 | 26.950 | 0.01942 |
| M3 | 2.03963 | 26.860 | 0.01961 |
| M1 with GLF | 2.03616 | 26.739 | 0.01962 |

Gas motion is more sensitive to grid and flux choices. The M2–M3
radius difference is 0.00161 r₀. Their radii moved by 0.02931 and
0.03001 r₀ on the last doubling. Switching M1 to GLF moves its mean
radius by more than the spread across the three standard runs.
The density peak continues to narrow and shift. The data do not
establish a converged difference in shell position or density.

Job 1291262 checked all 51 outputs, four executable hashes, nine ratios
against the earlier catalog, 99 field comparisons and 61 refinement
changes. The largest relative energy budget residual was below 7.37 × 10⁻¹³.
The maximum atmosphere mass and energy additions were under
6.04 × 10⁻⁸ and 7.24 × 10⁻⁶ of their reference scales. The quadrature
change from 96 to 128 points was below 10⁻⁸ for all sampled transport
integrals. The 2,048-shell M3 output is byte-identical to the unmodified
solver. M2 at 512 and 2,048 matches the build with only the angular fix.

## What the differences measure

These are first-order finite-volume runs at the [catalog end times](../literature_radiation.md).
Every step refines space and time together. The moment order changes the angular
model. It does not change the spatial order. All norms below use cell areas in
the plane and shell volumes in spherical symmetry. All reported field differences
include the entire domain.

Let A and B be the fine-grid fields in the order listed, a and b the preceding
solutions, and R the conservative average from the fine grid onto that preceding
grid. R averages four planar cells or two radial cells weighted by
`(j+1)^3 - j^3`. The CSVs contain ratios. The figures multiply these by 100.

| Column | Definition |
| --- | --- |
| `gap` | ‖A − B‖₁ / ‖A‖₁ on the native fine grid |
| `projected_gap` | ‖RA − RB‖₁ / ‖RA‖₁ |
| `gap_change` | ‖(RA − RB) − (a − b)‖₁ / ‖RA‖₁ |
| `sum_change` | (‖RA − a‖₁ + ‖RB − b‖₁) / ‖RA‖₁ |
| `self_L1` | ‖RA − a‖₁ / ‖RA‖₁ for each model separately |
| `gap_over_m1` | Native gap with the standard M1 integral in the denominator, including for the flux controls |

The signed difference field can move while its norm stays constant. That
is why we report the change in the field. A large projected gap compared
with the observed sum of changes supports a persistent model difference.
The sum is an upper bound on the change in the signed field in that step,
by the triangle inequality. It gives **no bound on remaining grid error**.
A difference can exceed 100% when profiles have little spatial overlap.
Sharp fronts and nonmonotone refinement make a single Richardson extrapolation
unreliable here. See [NASA's grid convergence guidance](https://www.grc.nasa.gov/www/wind/valid/tutorial/spatconv.html).

### Crossing beams

Following [Jiang, Stone & Davis §5.4](https://arxiv.org/pdf/1403.6126#page=10),
we double the width while keeping the 1 × 4 periodic strip, apertures, angles
and t = 6 fixed. The plotted profile averages E over y = 0.45–0.55. The
exact translated apertures give triangles centered at x = 0.25 and 0.75
in this average. The middle band x = 0.4–0.6 is dark. We integrate overlap
with the sampling box at every width. The solver's `ray_L1` is the domain
mean absolute error against the x-averaged rays at each row center.
`exit_flux` is the instantaneous top flux, with analytic value 0.2/√2.
M2 and M3 stay in the span of the two incident beams. Only M1 develops
a returning component that can leave through the lower face. The angular
representation therefore affects both the interior and the escaping flux.

### Scattering line source

The [line pulse](https://arxiv.org/pdf/1510.08171#page=25) has unit energy,
unit scattering, zero absorption and t = 1 on [−2,2]². The initial four
central cells form a shrinking approximation to a delta source. We assign
cell energy by center to annuli of width h = 4/N. `outside` includes this
initial spread and numerical diffusion across r = 1. For background see
[Garrett & Hauck](https://doi.org/10.1080/00411450.2014.910226).

[The reference](line_reference.py) integrates the three-dimensional transport
solution in [Bennett & McClarren, Eqs. 8 and 38–41](https://arxiv.org/pdf/2205.15783#page=10).
At t = 1 the unscattered fraction outside cylindrical radius r ≤ 1 is
exp(−1) √(1−r²). A scattered spherical layer at s ≥ r contributes a fraction
√(1−r²/s²) outside that cylinder. Integrating this with their point-source
kernel gives the enclosed energy without sampling the singular front.
The code uses 96-point Gauss–Legendre quadrature in each variable, checks
normalization and the analytic second moment, and differences adjacent
enclosed energies to obtain a ring average. `cdf_L1` is h times the sum of
absolute enclosed-energy discrepancies on the outer ring radii. The
full-field comparison uses the native Cartesian cells.

For transport with this isotropic scattering law, let J = ∫ x·F dA
and M = ∫ r² E dA. The total angular distribution stays isotropic. Its
in-plane pressure trace integrates to 2/3. The transport equations give
J′ = 2/3 − J and M′ = 2J with zero initial values. Thus M(1) = 4/(3e).
M2 and M3 both evolve the in-plane pressures. On an unbounded grid their
discrete second moments follow the same recurrence, starting at J = 0,
M = h²/2 and using old J in both updates.

- M ← M + 2 Δt (J + h)
- J ← (J + 2 Δt/3) / (1 + Δt)

Here Δt is the smaller of 0.425h and the remaining time. The h term comes
from the unit-speed Lax–Friedrichs flux. The file lists the measured
integral as `mean_r2` and the unbounded-grid prediction as `llf_r2`.
Boundary leakage is measurable at N = 50. Equal second moments alone
cannot resolve the difference between a central peak and a ring.

### Dusty shell

Use [Skinner & Ostriker §4.3.6](https://arxiv.org/pdf/1306.0010#page=25)
and the [AstroTiger setup](../literature_radiation.md) for the shell
parameters. The end time is 0.125 r₀/(2 km/s), r₀ = 5 pc, the outer radius
is 4r₀ and the reduced light speed stays at 1,720 km/s. Radius and RMS
width are in r₀ units, signed radial velocity in km/s. All three use
gas mass weights. The thin-shell speed uses each measured radius and
has no claim to be the exact velocity at a common time. Source deposition
is integrated over a shell. Midpoint sampling of the initial density and
radiation column introduces small resolution-dependent differences.
The budget includes added atmosphere mass and heat separately. The energy
residual accounts for radiation weighted by c/ĉ, gas energy, sources,
floor heating and boundary fluxes.

Standard M1 uses an HLL radiation flux. M2 and M3 use unit signal speeds.
The [control patch](shell_flux.patch) changes only the dusty-shell M1
interior radiation flux to global Lax–Friedrichs (GLF). See
[Rosdahl et al., Eq. 24](https://arxiv.org/pdf/1304.7126#page=8).
It keeps the M1 pressure, thick-cell safeguard for realizability, gas
Riemann solver, source terms and boundary treatment. The control tests
sensitivity to numerical diffusion. It cannot separate the closure from
every angular quadrature and boundary effect.

## Reproduce the study

The [runner](refine.py) uses [run.py](run.py) and the installed AstroTiger
executable. Use an allocated compute node, a Release build and Python with
NumPy and Matplotlib. For a new comparison on one integrated revision, use
the following commands from the repository root.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 APEX_DISABLE=1
suite=benchmark/literature_suite
python3 "$suite/refine.py" build/astrotiger runs --revision "$(git rev-parse HEAD)"
python3 "$suite/measure_refinement.py" runs data
python3 "$suite/plot_refinement.py" data plots
```

Each run writes to a new `runs/N/problem_model` directory. For an array
append `--index "$SLURM_ARRAY_TASK_ID"` to the runner for indices 0–44.
`--only R09` and `--models M2 M3` filter before indexing. The optional
`--reuse` argument points to the earlier catalog outputs. The runner checks
the solver hash, revision, command arguments, problem, size and status before
linking. The analysis checks mesh geometry, times, energy budgets and binary
consistency across levels. Keep the raw run log, result JSON and field CSV.

For the GLF control, apply `shell_flux.patch` with `patch -p1` to a separate
checkout and build a second executable. Run the following before plotting.

```sh
python3 "$suite/refine.py" build_control/astrotiger ctrl --revision "GLF-control" --only R09 --models M1
python3 "$suite/measure_refinement.py" runs data --control ctrl
```

To redraw the archived figures, the plot script needs only the three CSVs
and `profiles.npz` and `maps.npz` from the data package. The plotter uses
standard NumPy datasets without pickle. `profiles.npz` keys contain problem,
width, model and field. `maps.npz` stores the finest planar energies as
single-precision arrays solely for display, omitting an identical M3 copy
when M2 and M3 agree exactly. All field metrics use double precision.

### Queen Bee provenance

The base executable is the [catalog build](README.md) at
`909d7f1d1ec919216be2c64f9af5953b2eeb7580` (GCC 13.2, Release, one
HPX worker, no MMS or Helmholtz, James on). Each row of the run table
identifies its binary by SHA-256, revision, wall time and Slurm job.
Arrays 1291037 and 1291049 ran the initial matrix, with archive reuse at
the catalog widths. Only successful, matched runs enter the analysis.

| Dataset | Base and changes |
| --- | --- |
| Crossing beams | Catalog inlet and subnormal corrections from `1c1f17d` in `include/radiation_plane.hpp` and `src/radiation_plane.cpp`. Reuse all three original 256 × 1024 fields. |
| Line source | Unchanged base. Reuse all three original 200 × 200 fields. |
| Standard M1 shell | Unchanged base. Reuse the original 256-shell M1 field. |
| M2 and M3 shells | Base with just the production changes to `src/m2_closure.cpp` from `a6c0b87` and `src/m2_transport.cpp` from `c270629`. Array 1291126 reran every level. |
| M1 flux control | Base with `shell_flux.patch` only. Job 1291082 built it and array 1291083 ran all six levels. |

For a historical replay build each row in isolation. At the base revision,
apply the M2/M3 source changes with
`git diff a6c0b87^ a6c0b87 -- src/m2_closure.cpp | patch -p1` and
`git diff c270629^ c270629 -- src/m2_transport.cpp | patch -p1`.
Use `--only` and `--models` to populate disjoint subdirectories under a
common run root. The `--revision` strings with patch names in the CSV
describe these source overlays. They are not branch names.

The original angular inversion stalled on narrow M2 slab states starting at
512 shells. Positive angular weights had a common scale error even though the
normalized first two moments met tolerance. The fix checks both normalized
moments at the existing tolerances and uses the same scale for the closure
and boundary flux. [Alldredge et al.](https://arxiv.org/abs/1306.2881)
discuss near-boundary conditioning. This change follows AstroTiger's M3
normalization. Job 1291105 passed all eight focused tests.

Cold material exposed a second issue in M2 and M3. Subtracting large
radiation energies lost precision relative to the gas heat. Only if the
last iteration stalls within radiation roundoff and the two opacities
match, the solver checks transfer from absorbed minus emitted energy.
It still requires the heat tolerance and consistency with radiation
conservation. [He, Wibking & Krumholz §3](https://arxiv.org/pdf/2404.08247#page=6)
also formulate exchange in terms of transferred energy. Job 1291125 passed
65 focused tests, including captured failing states. All six M2 and M3
profiles at 64, 128 and 256 shells matched the original CSVs byte for byte.
Failed runs and earlier diagnostic variants are excluded.
