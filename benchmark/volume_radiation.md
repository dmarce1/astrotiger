# Cartesian gray radiation benchmarks

All 21 problems accept `_3d_m1`, `_3d_m2` or `_3d_m3` after the name.
The finite-volume cases `crossing_beams`, `double_shadow`, `point_source`
and `emitting_sphere` also accept `_3d_m4`. M4 evolves 25 independent
components through fourth degree and closes the fifth moment once per cell.

```sh
./build/astrotiger --run.problem=crossing_beams_3d_m3 --grid.cellsPerAxis=32 --output.interval=12
./build/astrotiger --run.problem=double_shadow_3d_m4 --grid.cellsPerAxis=12 --output.interval=2
./build/astrotiger --run.problem=point_source_3d_m2 --grid.cellsPerAxis=12
./build/astrotiger --run.problem=ensman_heating_3d_m1 --grid.cellsPerAxis=8 --run.finalTime=2000
```

The suffix `_m3_3d` is also accepted, and leaving off the moment order
selects M1. The default is piecewise-constant finite volumes with
`grid.order=1`, N = `grid.cellsPerAxis` between 4 and 128, and no restart.
For crossing beams and the emitting sphere, `--grid.order=3` selects
[modal P2 DG with SSPRK3](volume_dg_study.md) for M1 through M3.
It requires an even N with the default symmetric initial and boundary data.
The earlier [periodic Gaussian, front and wave](radiation_campaign.md)
already operate in three dimensions. The [1D and 2D reference suite](literature_radiation.md)
and the original shock and sphere drivers retain their own names.

## Geometry, sources and boundaries

The mesh has N³ cells except for the two duct geometries. The times
below are the defaults. Choose shorter runs to test setup or budgets.
An optical crossing can require many steps at the physical speed of light,
especially in the shock tubes. The default widths are intended for checks.

| Name | End time | Domain and boundary data |
|---|---:|---|
| crossing_beams | 6 | [0,1] × [0,4] × [0,1], N × 4N × N, periodic x and z, incident beams at y=0 and outflow at y=4 |
| single_shadow, double_shadow | 1.2 | Centered 1 × 0.6 × 0.6 duct, N × round(0.6N)². Specified rays at −x and, for the pair, the incoming ±y characteristics. Periodic z |
| line_source | 1 | Unit pulse along z in [−2,2]³, periodic z and vacuum on four sides |
| point_source | 1 | Unit pulse in the center of [−2,2]³, vacuum on all six faces |
| emitting_sphere | 5 | Unit-radius source, [−2,2]³, vacuum, absorption 8 or 7500 with `run.mode=opaque` |
| su_olson | 10 | Width 30, reflecting x ends, source distributed by overlap with x < 0.5 |
| advected_pulse | 4.8 × 10⁻⁵ s | Periodic pulse over 1024 cm, rest, dynamic and dynamic_rest variants |
| pressure_tube | 3.177 × 10⁻⁶ s | 128 cm, fixed reservoirs at both x faces |
| radiative_acoustic | 7.5 | Periodic unit box, linear radiation-modified sound wave, optional thick mode |
| dusty_shell | 0.125 sound crossings | Centered cube 8 initial radii wide, central Gaussian luminosity, optically open exterior |
| ensman_heating, ensman_cooling | 160000, 980000 s | Static sphere in a cube 5 × 10¹⁴ cm wide, incoming vacuum |
| equilibrium_sphere | 0.2 | [−1,1]³ with the analytic exterior evaluated at ghost centers |
| subcritical_shock, supercritical_shock | 38300, 7500 s | 7 × 10¹⁰ cm, reflecting wall on the left and a fixed inflowing reservoir on the right |
| radiating_blast | 22000 s | Centered cube 2 × 10¹³ cm wide, one-time heat deposit and outflow |
| marshak | 1 | Unit width, half-space thermal reservoirs at the x faces |
| gaussian_pulse | 0.2 | Periodic scattering pulse with extinction 5 and zero absorption |
| radiation_front | 0.15 | Periodic hot central slab, initial flux factor 0.9 |
| radiation | 0.05 | Periodic material-exchange test with moving gas and a sinusoidal energy variation |

The slab and tube cases preserve the physical problems by using periodic
transverse faces. Each cell has three momentum or flux components.
Opposing transverse faces cancel exactly on identical planes. The code checks
this equality on the numerical data before reusing the x-polar closure or a
material solve. A perturbed state takes the full stencil. Uniform tests
therefore check planar symmetry while the spherical and point-source
problems exercise all six directions.

[Jiang, Stone & Davis](https://arxiv.org/pdf/1403.6126#page=10) use
two-dimensional beam and shadow tests. Here the 45° apertures are also
restricted to 0.45 < z < 0.55. Set `run.mode=one_beam` for a single
inlet. The absorbing cloud uses √(y²+z²) in the original smooth profile.
The second illumination uses ±14° rays. These are extensions of those
geometries. A planar rank-two radiation field has an exact two-ray
representation at M2 through M4. The code checks the residual against that
subspace before removing roundoff and retains the distinct M1 closure.

The point and line pulses initially occupy the cell or cells touching
the origin, normalized to total energy one. The line is integrated over
the entire depth. Both scatter isotropically at unit rate.
[Bennett & McClarren, equations 38–41](https://arxiv.org/pdf/2205.15783#page=10)
supply the full transport Green functions. The point solution has a
ballistic shell of mass exp(−1) at unit time. The line response includes
the cylindrical projection of this shell.

For the uniform sphere the reference integrates the steady emergent
intensity as in [Murchikova et al., equations 29–30](https://arxiv.org/pdf/1701.07027#page=7).
Projecting a narrow angular cap straight onto a finite quadrature can
make the initial M3 inversion fail. [Alldredge et al.](https://arxiv.org/abs/1306.2881)
show how regularizing difficult moment data can change convergence.
All four orders start from vacuum here. The furthest source-to-detector
path is 1 + 2√3. At the default light speed the physical transport solution
has reached steady state everywhere by t=5. This argument concerns the
reference and does not guarantee that the discrete moments have equilibrated.

[Skinner & Ostriker §4.3.6](https://arxiv.org/pdf/1306.0010#page=25) evolve
a dusty shell on a Cartesian octant. Here the whole cube is active. Gaussian
power is normalized over the computational domain, and the initial shell
is volume sampled. The Ensman heating luminosity is shared over the cells
touching the origin. Spherical profiles rotate the axial tensors about
the local radial direction. Static heating and cooling use the thermal
balance law. Shocks, pressure tubes, sound waves, moving pulses, dusty
shells and blasts evolve the gas with facewise HLLC fluxes and the gray
implicit exchange. The pure exchange control omits gas advection.
The original default reduced light speeds apply to the pressure tube
and dusty shell.

## Update and diagnostics

The [transport operator](../include/volume_radiation.hpp) uses one
three-direction global Lax–Friedrichs update for M1 through M4
([Rosdahl et al. §2](https://arxiv.org/pdf/1304.7126#page=8)).
With `grid.order=1` the unsplit transport step is forward Euler with piecewise constant
cell states. For the emitting sphere a local backward Euler update then
takes E to (E + κ Δt)/(1 + κ Δt) at unit light speed. This is first-order
operator splitting. The crossing beams have no material step. M1 through
M4 select the angular moments retained on the same spatial mesh.
The code evaluates the appropriate closure once per independent state. The
Courant step is 0.8 divided by the sum of the directional inverse
cell crossing times. For optically thick material faces, the solver
reduces isotropic numerical diffusion where the donor half-state
remains realizable. Reflecting faces reverse every moment containing
an odd number of normal factors. Vacuum has zero incoming intensity.
Marshak faces integrate the outgoing hemisphere plus the incoming bath.

The normalized energy budget includes gas energy, (c/ĉ)E, net boundary
flux, imposed emission and absorption, and explicit floor work. A failed
budget or invalid terminal radiation flux raises an error. The log also
prints the largest z flux and adjacent energy difference. Output
`NAME.csv` contains cell centers, E, H=F/c, independent P, Q and R components
where evolved, and material fields where present. Dimensional tests use
their physical units. Positive `output.interval` additionally writes three
intersecting central energy sections at step zero, each requested step
and the final time. See [the convergence study and movies](volume_study.md).
