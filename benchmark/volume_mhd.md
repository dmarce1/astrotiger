# Three-dimensional ideal MHD benchmarks

All of these cases evolve a cube of cells. The wave, vortex and loop cases
use the existing 3D periodic patch solver. The [spherical rotor](amr_mhd_rotor.md)
also supports synchronized HLL with DG3 CT on AMR. By default,
the rotor and remaining cases use a uniform
finite-volume mesh with face-centred constrained transport (CT). This gives
the tubes physical boundaries in x and lets the shock problems run without
the 2D-only DG shock limiter. Both solvers use OctoII's MHD state and
HLLD or HLL interface flux. The default is HLLD with CT.

| Problem | Base width | Order | End time | Comparison |
|---|---:|---:|---:|---|
| `brio_wu_3d` | 32 | 1 | 0.08 | Planar shock structure and constant normal field |
| `orszag_tang_3d` | 16 | 1 | 0.5 | Vortex interaction in three dimensions |
| `alfven_wave_3d` | 8 | 3 | 1/√3 | Existing exact wave |
| `mhd_vortex_3d` | 8 | 3 | 20 | B1 tilted vortex after one crossing |
| `fast_magnetosonic_3d` | 8 | 3 | 1/(2√3) | B2 fast branch, speed 2 |
| `slow_magnetosonic_3d` | 8 | 3 | 2/√3 | B2 slow branch, speed 1/2 |
| `mhd_rotor_3d` | 16 | 1 | 0.15 | B3 magnetic braking |
| `field_loop_3d` | 16 | 3 | 2 | B4 tilted loop and magnetic energy |
| `ryu_jones_2a_3d` | 32 | 1 | 0.2 | B5 seven waves and reservoir fluxes |
| `mhd_blast_3d` | 16 | 1 | 0.2 | B6 spherical blast with a diagonal field |
| `mhd_blast_axis_3d` | 16 | 1 | 0.2 | B6 spherical blast with an axial field |
| `current_sheet_3d` | 16 | 1 | 10 | B7 magnetic energy and bending |

Use a separate directory for each run with output enabled. Example invocations
from the repository root follow.

```sh
./build/octoII --run.problem=mhd_blast_3d --grid.cellsPerAxis=32 --output.interval=4
./build/octoII --run.problem=ryu_jones_2a_3d --grid.cellsPerAxis=64 --hydro.mhdSolver=hll
./build/octoII --run.problem=field_loop_3d --grid.cellsPerAxis=16 --amr.levels=1
./build/mhd_tests --gtest_filter='VolumeMHD.*'
```

The computational cube has unit side. Use the default mode and `grid.boxLength=1`.
The adiabatic index is 2 for Brio–Wu, 1.4 for the rotor and 5/3 elsewhere.
The default widths are small functional checks. Compare successive doublings
for physical interpretation. The [earlier MHD benchmarks](literature_mhd.md)
give lower-dimensional reference data and conventions.

## Periodic DG patches

The [initial data](../include/mhd_volume.hpp) supply the vector potential
in the solver's antisymmetric convention (A_z, −A_y, A_x) and a uniform
background field separately. CT computes their discrete curl on each patch.
Use the [existing patch controls](mhd.md) for AMR, the time integrator,
cleaning method, Silo snapshots and restart. The width must be at least
four and compatible with the patch layout. A wave tag follows a crest.
Loop and vortex tags follow all periodic images of the tilted tube.
Inspect `divB_modal_max` and `Bn_jump_max` across faces and changes of
resolution.

* **B2** rotates the [Gardiner & Stone eigenvectors](https://arxiv.org/pdf/astro-ph/0501557)
  to the orthonormal basis (1,1,1)/√3, (−1,1,0)/√2 and (−1,−1,2)/√6.
  [Stone et al. §8.6](https://arxiv.org/pdf/0804.0402#page=19) similarly
  check 3D oblique waves. The wave here has phase
  2π(x+y+z−√3 v t), with v the branch speed. Each reference volume average
  includes three sinc factors. The perturbation amplitude is 10⁻⁶, so the
  linear reference neglects terms quadratic in amplitude. Measure
  `rho_l1`, `B_l1`, `amplitude_ratio` and `phase_error_rad`. A least-squares
  fit to the density perturbation handles nonuniform patches.
* **B1 and B4** use an oblique cylinder, as in the
  [tilted field-loop test in Stone et al. §8.6](https://arxiv.org/pdf/0804.0402#page=20).
  Its axis is (−1,0,1)/√2. For physical coordinates X,Y,Z measured from
  the cube centre, the transverse coordinates are
  remainder(X+Z−(v_x+v_z)t,L)/√2 and remainder(Y−v_y t,L).
  The vortex uses L=20 and velocity (1,1,1), with the pressure-balanced
  Gaussian in [Guillet et al. Eqs. 59–61](https://arxiv.org/pdf/1806.02343#page=13).
  The small Gaussian tails at periodic seams are truncated. The loop uses
  L=2 and velocity (2,1,1), with the radius 0.3 and field strength 10⁻³
  of [Guillet et al. §5.4.1](https://arxiv.org/pdf/1806.02343#page=26).
  Time and potential are scaled by L on the computational cube. A 4³
  Gauss rule averages the translated reference in each leaf. The loop
  reference assumes passive transport and incurs quadrature error near
  its sharp edge. Compare `B_l1` and `magnetic_energy_ratio`, which uses the
  full magnetic polynomial and the energy at startup or restart.

For these four new patch cases the final `<problem>.csv` includes physical
coordinates, cell width and volume-averaged fields. Reference primitive
variables are derived from the averaged conserved data. The log samples
the initial and final errors, and also the vortex at t = 5. Use the last
sample for end-time convergence. Vector L1 errors sum component magnitudes.

## Uniform CT volumes

The [first-order update](../include/mhd_volume_ct.hpp) solves a Riemann
problem on each face, using the single staggered normal field on both
sides while preserving each gas pressure. The edge electric field uses
[Gardiner & Stone Eq. 49 with α = 0](https://arxiv.org/pdf/astro-ph/0501557#page=17).
Each edge combines half the sum of the four neighboring face values and
subtracts one quarter the sum of the four cell values. The face update is
a discrete curl. Opposite differences cancel in the cell divergence and
plane-parallel solutions reduce to the normal 1D Riemann flux. The log
reports the maximum face divergence, minimum gas pressure and energy
partition. Time stepping uses forward Euler, with a maximum directional
Courant number of 0.22. Failed positivity checks reduce the step before
any state is committed.

Uniform cases require `--grid.order=1`, CT, RK and at least four cells per
axis. These cases run locally without AMR, subcycling or checkpoints.
`--output.interval=k` with k positive writes full-volume
`<problem>.<step>.csv` snapshots at step zero and every k steps, with
additional samples at integer times for the sheet. The final profile
is `<problem>.csv`. The fields include time, x, y, z, h, density, velocity,
pressure, magnetic components and total energy density. The positive
central plane for an even mesh lies at z=0.5+h/2.

* **Brio–Wu and B5** use an even width, a discontinuity at x=0.5 and
  periodic y and z. The first problem extrapolates the adjoining states
  at the x boundaries. The second imposes the fixed physical fluxes of
  the [Ryu & Jones 2a reservoirs](https://arxiv.org/pdf/astro-ph/9404074#page=19).
  Stop before the rightmost wave reaches the reservoir. In both cases
  the boundary fluxes enter the conserved integral checks. The tubes are
  purposely aligned for transverse invariance. Check `Bx_error_max` and,
  for B5, `rho_l1` against the seven-wave solution integrated over cells.
* **Orszag–Tang** scales the three-dimensional modes in
  [Eq. 5.21 of arXiv:1905.13722](https://arxiv.org/pdf/1905.13722#page=23)
  to the compressible test's velocity, density and pressure. With
  S(X)=sin(2πX), the initial magnetic field is
  (−S(2y)+S(z)/2, S(x)+S(z)/2, [S(x)+S(y)]/2)/√(4π).
* **B3** uses a rotating sphere of radius 0.1 with a linear taper to
  0.115, in a uniform x-directed magnetic field. The sphere is a geometric
  extension of the rotor. The [3D test of Price et al. §5.6.4](https://www.cambridge.org/core/journals/publications-of-the-astronomical-society-of-australia/article/phantom-a-smoothed-particle-hydrodynamics-and-magnetohydrodynamics-code-for-astrophysics/182F569916933E20686B8032111A6182)
  uses a cylinder. No identical spherical reference was found. Track the
  angular momentum about the central z axis and the magnetic energy.
* **B6** follows the [spherical blast geometry of Stone et al. §8.6](https://arxiv.org/pdf/0804.0402#page=20).
  The pressures 10 and 0.1, radius 0.1 and unit field strength are retained
  from the 2D test. Compare (1,1,1)/√3 with (1,0,0) under refinement.
* **B7** retains the [two current reversals of Guillet et al. §5.4.2](https://arxiv.org/pdf/1806.02343#page=27).
  The x velocity is modulated as 0.1 sin(2πy) cos(2πz) to excite structure
  in both transverse directions. Use a width divisible by four.
  Compare `mean_abs_Bx` and energy histories. The ideal equations have no
  physical resistivity, so reconnection depends on resolution and fluxes.
