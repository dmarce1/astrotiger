# Radiation hydrodynamics on independent patches

`radiation_hydro_3d` evolves two sets of leaves on the same periodic unit
cube. The gas uses third-order DG with RK or ADER. Radiation uses the
first-order finite-volume M1 solver. Even with identical level limits,
the gas and radiation indicators can refine different regions.

This example refines the gas around a density enhancement and radiation
around a separate pulse. Each mesh has 448 coarse cells and 512 fine
cells. Gas is finer over one eighth of the volume, radiation over another
eighth, and the resolutions match elsewhere.

```sh
./build/octoII --run.problem=radiation_hydro_3d \
  --grid.cellsPerAxis=8 --amr.layout=octree --amr.blockSize=2 \
  --amr.levels=1 --amr.threshold=0.18 --amr.radiationLevels=1 \
  --amr.radiationThreshold=0.18 --amr.subcycle=true --run.finalTime=0.03
```

To keep the radiation mesh uniform while refining the gas, set
`--amr.radiationLevels=0`. For the reverse, use `--amr.levels=0` and
`--amr.radiationLevels=1`. A missing radiation key inherits the corresponding
gas value. Set `--amr.radiationCellsPerAxis` for a different radiation base
width. Both widths must be multiples of `--amr.blockSize`, and their ratio
must be a power of two, including 1. Use
`--amr.layout=octree` for fixed-size blocks on both meshes. A zero regrid
interval freezes the initial adapted meshes.

The initial density enhancement is centered at (0.25, 0.5, 0.5) and the
radiation pulse at (0.75, 0.5, 0.5). Gas moves at 0.01 along x in units
with c = 1. Absorption and scattering per unit length are 5 and 3. The
emission normalization puts radiation at equilibrium energy density
10⁻⁴ for gas specific internal energy 0.01 at rest.

The final `radiation_hydro_3d_gas.csv` and `radiation_hydro_3d_radiation.csv`
list the native cell averages with centers, widths, levels and patch indices.
Match them by physical extent. Patch numbers and row indices are local to
each file. The reported mass, momentum and energy errors compare volume
integrals before initial refinement with the synchronized final solution.

## Coupling

[Chardin et al.](https://doi.org/10.1093/mnras/stv1786) transported radiation
on the base grid of a refined RAMSES simulation. [CoDa](https://academic.oup.com/mnras/article/463/2/1462/2892403)
coupled the RAMSES and ATON solvers during evolution.
[Farrell and Maddison](https://www.sciencedirect.com/science/article/pii/S0045782510002276)
describe conservative local Galerkin projection between volume meshes.
Here the common refinement is implicit. An overlap of two aligned dyadic
cells is always the smaller cell. The traversal descends only where at
least one mesh is refined, using the existing spatial indices. Storage for
the source update comes from the inactive buffers of the two integrators.

1. Advance hydro for one accepted cycle. Advance M1 over that same physical
   interval, taking as many radiation CFL steps as needed. Each solver may
   subcycle its own levels. Apply the implicit source after each complete
   radiation cycle. Regrid only at a shared endpoint.
2. On each overlap, prolong the gas polynomial to the finer cell. Treat the
   finite-volume radiation state as constant. At each Gauss–Lobatto volume
   point, solve the mixed-frame implicit exchange with the same incident
   radiation and the local density, momentum, total energy and tracer.
3. Project the updated nodal gas states onto the overlap's Legendre basis. Sum
   the mass-adjoint child projections for a coarser gas cell. Average
   moments by volume for a coarser radiation cell. Each child restriction
   contributes a factor of 1/8 per level to the mean. All overlapping
   solves read the same pre-exchange state. A failed source solve leaves
   both inputs to that source step unchanged.
4. With R = c / ĉ and H = F / c, gas receives −R ΔEᵣ in total energy and
   −R ΔH / c in momentum. Consequently the periodic integrals of
   Egas + R Eᵣ and pgas + R H / c are conserved up to rounding. Density
   is unchanged by exchange. The tracer has its own projection.
   Limiting energy and tracer coefficients for positivity preserves their
   means.

The combined time update is first-order operator splitting. The M1
transport step omits stationary scattering because the implicit source
already applies it. The default driver uses one HPX locality.
Select `--amr.distributed=true` for resident patches on one or more HPX
localities. This path writes `radiation_hydro_3d.<step>.chk.h5` when
output is enabled and the interval is positive. Use
`--checkpoint.restart=<file>` in distributed mode to resume both meshes.
A terminal checkpoint defers a due regrid to the continuation.

The driver uses stationary Cartesian coordinates, an ideal gas and
gray M1. It excludes gravity, rotation, expansion, reactions and higher
radiation moments.

Run the [coupling regressions](../tests/test_amr_radiation_hydro.cpp) and
the command-line smoke tests with

```sh
ctest --test-dir build -R '^(AmrRadiationHydro[.]|Problems[.]AmrCoupled)' --output-on-failure
```
