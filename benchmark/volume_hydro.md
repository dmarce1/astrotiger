# Three-dimensional Newtonian hydrodynamics

The 18 cases below use the [uniform finite-volume solver](../include/literature_hydro_fv.hpp).
Every cell stores three momentum components, density, total energy and an
entropy tracer. Each Runge–Kutta stage evaluates independent HLLC fluxes
in x, y and z and adds the three divergences to the same stage state.
The multidimensional CFL bound uses the sum of the directional signal
speeds. Only one line of reconstructed faces is stored at a time.
The original `sod_3d` and `sedov_3d` retain their patch solver.

```sh
./build/astrotiger --run.problem=noh_3d --grid.cellsPerAxis=24
./build/astrotiger --run.problem=acoustic_right_3d --grid.cellsPerAxis=16
./build/astrotiger --run.problem=double_mach_3d --grid.cellsPerAxis=12 --run.finalTime=0.02
```

Set `--grid.cellsPerAxis=N` with N ≥ 4 for N³ cells, or 4N × N × N
for double Mach reflection. Choose first-order constant reconstruction
and forward Euler with `--grid.order=1`, or piecewise linear reconstruction
and SSP-RK2 with `--grid.order=2`. Both orders include the hydrostatic
pressure variation for Rayleigh–Taylor. Use a fixed mesh and the Newtonian
ideal gas. The [lower-dimensional benchmarks](literature_hydro.md)
specify the parent physical parameters and original literature for H1–H10.
The volume data are in [volume_hydro.hpp](../include/volume_hydro.hpp).

| Problem | End time | γ | Geometry and boundaries |
| --- | ---: | ---: | --- |
| `noh_3d` | 0.6 | 5/3 | Spherical collapse, prescribed inflow on six faces |
| `noh_wall_3d` | 0.6 | 5/3 | Planar wall at x = 0, prescribed inflow at x = 1, periodic y and z |
| `rayleigh_taylor_3d` | 5 | 5/3 | Periodic x and z, reflecting y |
| `kelvin_helmholtz_3d` | 1.5 | 5/3 | Periodic shear layers with a transverse modulation |
| `gresho_3d` | 3 | 5/3 | Stationary tilted vortex in a periodic cube |
| `isentropic_vortex_3d` | 10 | 1.4 | Translating tilted vortex in a periodic cube |
| `acoustic_left_3d`, `acoustic_right_3d`, `acoustic_standing_3d` | 1 | 5/3 | Oblique periodic waves |
| `advected_square_3d` | 10 | 1.4 | Fast periodic translation of a dense cube |
| `advected_square_slow_3d` | 1 | 1.4 | One diagonal circuit |
| `leblanc_3d` | 6 | 5/3 | Transmissive x, periodic y and z |
| `double_rarefaction_3d` | 0.15 | 1.4 | Transmissive x, periodic y and z |
| `shu_osher_3d` | 1.8 | 1.4 | Prescribed x fluxes, periodic y and z |
| `interacting_blasts_3d` | 0.038 | 1.4 | Reflecting x, periodic y and z |
| `implosion_3d` | 2.5 | 1.4 | Tetrahedral low-density region, six reflecting walls |
| `double_mach_3d` | 0.2 | 1.4 | Mixed x and y boundaries, periodic z |
| `keplerian_disk_3d` | ≈6.33025 | 5/3 | Equilibrium exterior in x and y, periodic z |

## Initial data and checks

**Spherical Noh.** [Sutherland §7.3, Table 19](https://arxiv.org/pdf/1003.0724#page=46)
gives the cold solution for a shock at radius t/3. The postshock density
is 64, the pressure is 64/3 and the gas is at rest. The surrounding
gas moves inward at unit speed with density (1 + t/r)². The domain here
is the entire unit cube centered on (½,½,½), with upstream pressure 10⁻⁶.
Each inflow face uses two Gauss points per tangential direction at each
stage time. The shock reaches a face at t = 1.5, the latest supported
end time. The reference uses tensor quadrature on conserved variables.
Cells cut by the curved shock have quadrature error. Finite upstream
pressure also makes the cold solution approximate.

**Planar Noh.** Every column in the cube has the [same wall shock](literature_hydro.md#planar-noh-wall-shock)
as the 1D tube. The timestep includes both transverse signal speeds.
The exact comparison uses the fraction of each cell behind the moving
shock. The reported wall diagnostics sample the first column.

**Stratified gas and shear layers.** [Springel §8.8](https://arxiv.org/pdf/0901.4107#page=51)
perturbs a hydrostatic two-layer gas. AstroTiger retains the unit-square
case's gravity −0.5 and multiplies its vertical velocity by 1 − cos(2πz).
The vertical reconstruction follows [Käppeli & Mishra §2.2](https://www.sam.math.ethz.ch/sam_reports/reports_final/reports2014/2014-37_fp.pdf#page=4).
It limits pressure differences after subtracting the hydrostatic increment
and restores ±ρgΔy/2 at the two faces. Use even N to align the density
jump with a face for the unperturbed balance check. For Kelvin–Helmholtz,
[McNally et al. Eqs. 1–5](https://arxiv.org/pdf/1111.1764#page=3)
define the shear profile and sinusoidal y velocity. The volume test uses
0.01 sin(4πx) cos(2πz). These z dependences are AstroTiger adaptations.

**Tilted vortices.** The principle of inclining a periodic test to exercise
every Cartesian direction follows [Stone et al. §8.6](https://arxiv.org/pdf/0804.0402#page=19).
The stationary [Gresho profile](https://arxiv.org/pdf/1409.7395#page=16)
and [Schaal et al. §5.1 vortex](https://arxiv.org/pdf/1506.06140#page=11)
use orthonormal transverse directions (1,0,1)/√2 and (0,1,0).
In a cube of side L, evaluate the parent profile at

- X = wrap(x + z − L − s, L)
- Y = √2 wrap(y − L/2 − s, L)

where wrap returns the nearest periodic image around zero. Both transverse
distances have the same scale factor √2. Gresho uses L = 1 and s = 0.
The isentropic vortex uses L = 10, s = t and boost (½,1,½), so its profile
returns after t = 10. The Gaussian has a small mismatch at the periodic seam.
These tilted geometries are adaptations of the planar equilibria.

**Oblique sound waves.** Following the linear eigenmodes of
[Stone et al. §8.1](https://arxiv.org/pdf/0804.0402#page=15),
a unit-wavelength wave travels along (1,1,1)/√3 in a periodic cube of
side √3. The background speed along this direction is −1 for the standing
mode. The amplitude diagnostic accounts for the product of the three
cell-average sinc factors. Compare phase and amplitude against the
linear prediction while truncation errors exceed nonlinear corrections.

**Cube transport and implosion.** The two density-square controls use
a cube of side ½ with density 4 in a unit-density exterior. Both add
velocity +1 in z to the planar boost. Exact periodic overlaps give total
mass 1.375. The fast run makes 1423 box crossings in x and can be expensive.
For the implosion, the initial low-density region is x + y + z < 0.15 in
[0,0.3]³. Its volume fraction is 1/48. Cut cells use the
[distribution of the sum of three unit uniforms](https://mathworld.wolfram.com/UniformSumDistribution.html).
The symmetry diagnostic averages density mismatches for the three distinct
coordinate swaps. These geometries extend H3 and H8. We found no matching
published reference for this particular tetrahedral implosion.

**Planar controls.** H4–H7 use the original x profiles and a cube whose
side equals the original interval length. H9 extends the moving upper
shock and lower split boundary through the entire unit depth.
H10 uses the cylindrical external potential at the same x and y on each
plane of the five-unit-deep domain, with zero vertical force. These
solutions should stay independent of z. The solver still updates every
cell along all three axes. Shock diagnostics sample a representative
plane. Integrated mass, energy and angular momentum include the full volume.

## Diagnostics and output

The end-of-run summary checks mass and energy against boundary transfers
and external work. It prints `nz`, `max_abs_vz`, and the largest absolute
density jump between consecutive z planes, `max_z_density_jump`.
For the planar controls both z diagnostics should stay near zero.

With output enabled, `<problem>.csv` contains the full final volume in
x-fastest order. The columns include z and vz and, where available,
the three components of the reference velocity. Choose
`--output.interval=K` for additional `<problem>.<step>.csv` files or
`--output.enabled=false` for console diagnostics alone. Use a separate
directory for each resolution.

## Comparing three or more resolutions

Keep the end time, order and physical parameters fixed. On these uniform
meshes `rho_l1` is the mean absolute density error and `velocity_l1` is
the mean Euclidean velocity error, both over **all** cells. Pressure uses
the maximum absolute error, `pressure_linf`. Each reference is projected
onto the current mesh before recovering primitive variables, except for
the disk's point-sampled equilibrium. For a doubling sequence report both
successive rates log₂(error at N / error at 2N). Check the actual errors
before interpreting a rate, particularly near discontinuities.

| Case group | Suggested N | Comparison time | Primary diagnostic and limits |
| --- | --- | ---: | --- |
| Noh | 12, 24, 48 | 0.6 | `rho_l1` against the cold spherical limit |
| Planar Noh wall | 16, 32, 64 | 0.6 | `rho_l1`, shock position and specific internal energy at the wall |
| Gresho | 12, 24, 48 | 0.5 | `velocity_l1` against the stationary vortex with slope breaks |
| Isentropic vortex | 16, 32, 64 | 1 | `rho_l1` against the translated equilibrium |
| Three acoustic modes | 8, 16, 32 | 1 | `rho_l1` divided by the perturbation amplitude 10⁻⁶, linear reference |
| Fast cube | 8, 16, 32 | 0.01 | `rho_l1` against exact translation after 1.423 x crossings |
| Slow cube | 8, 16, 32 | 1 | `rho_l1` against exact translation |
| LeBlanc and double rarefaction | 12, 24, 48 | 6 and 0.15 respectively | `rho_l1` against exact Riemann solutions, N divisible by 6 aligns both jumps |
| Keplerian disk | 12, 24, 48 | 1 | `rho_l1` against the steady cylindrical equilibrium |

The shortened end times above are examples for a refinement study.
Kelvin–Helmholtz, Rayleigh–Taylor, Shu–Osher, the interacting blasts,
the tetrahedral implosion and double Mach reflection lack full analytic
profiles at positive time. Use a resolved numerical reference for those
cases. Conservation and symmetry checks alone cannot establish accuracy.
