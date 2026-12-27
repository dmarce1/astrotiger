# Gray Monte Carlo and diffusion in AstroTiger

The `mcfld` problem runs the MCFLD project's CPU radiation solver on a uniform
three-dimensional Cartesian mesh. It follows photon packets in transparent
material and solves an implicit ordinary diffusion equation in opaque material.
MCFLD is the historical project name. The diffusion coefficient has no flux
limiter. Use the hybrid or packet modes when the diffusion approximation fails.

## Running the reference problems

The solver uses the header-only Boost.Units library. Build the usual
`astrotiger` target. A small comparison with the original CPU code takes two
steps on a 100 cm box, with an optically thin half and an opaque half.

```sh
./build/astrotiger --run.problem=mcfld --grid.cellsPerAxis=4 --run.finalTime=.04
./build/astrotiger --run.problem=mcfld --mcfld.hydro=true --mcfld.velocityX=1e5
./build/astrotiger --run.problem=mcfld --run.mode=sphere --mcfld.subcellInterface=true --run.finalTime=.05
```

Use `run.mode` to select initial data and `mcfld.transport` to choose the
transport method independently. The default `hybrid` reclassifies the material
each radiation step. Set `imc` for packets everywhere or `diffusion` to force
the implicit field solve everywhere. Forced diffusion requires positive
extinction in every cell.

| `run.mode` | Initial data | Gas dynamics by default |
| --- | --- | --- |
| `interface` (default) | Offset radiation pulse, opacity jump at the midpoint | off |
| `streaming` | Same pulse in transparent material | on |
| `equilibrium` | Uniform material and radiation at 1 K | on |
| `diffusion` | Cosine perturbation with uniform scattering | on |
| `sphere` | Hot Kramers sphere, dilute exterior, central luminosity of 10³⁵ erg/s | off |
| `sod` | Gas shock tube in transparent material | on |

Lengths are in cm. **Time on the command line is in box light-crossing times**
(`L/c`). The solver uses CGS units internally and reports elapsed physical
time in seconds. The default box is 100 cm and the duration is 0.6 crossings.
The sphere uses 10¹⁰ cm and 10 crossings. The maximum radiation step is 0.02
crossings, or 0.05 for the sphere. Gas evolution respects its own CFL limit.

| Option | Meaning and default |
| --- | --- |
| `grid.cellsPerAxis` | 8, with 4–128 cells on each axis. Use `grid.order=1` for the cell averages. |
| `grid.boxLength` | Override the physical box side in cm. |
| `mcfld.diffusionThreshold` | Minimum optical depth for hybrid diffusion, default 3 and minimum 3. |
| `mcfld.subcellInterface` | Use a planar split from the reconstructed extinction inside a cell. Default false. |
| `mcfld.packetsPerCell` | Number per census birth or source sample, default 8. |
| `mcfld.maxPackets` | Maximum number in one packet vector, default 4,194,304. A failed step rolls back the state. |
| `mcfld.seed` | Unsigned 64-bit seed, default 42. |
| `mcfld.boundary` | `reflecting`, `periodic` or `outflow` on all faces. The sphere defaults to outflow, other cases to reflecting. |
| `mcfld.hydro` | Evolve the gas with radiation forces. When false, prescribe density and velocity while retaining thermal exchange. |
| `mcfld.velocityX` | Uniform initial x velocity in cm/s, default zero. Use nonrelativistic velocities. |
| `hydro.gamma` | Ideal-gas adiabatic index, default 5/3. |

At fixed physical opacity, refining the grid decreases cell optical depth.
For example, the thick side of `interface` has optical depth `200/N` for
the default box with N cells per axis. Above 66 cells the default threshold
puts the entire problem in transport. Packets survive across steps and each
emitting cell can produce a new sample on every step. The packet limit applies
to each census or trial separately. Budget memory for the saved census,
replay, temporary packet storage, mesh and linear solve. Increase the limit
only when that storage is available.

With output enabled, `mcfld.csv` contains the final cell centers, density,
velocity, temperature, gas total energy density, comoving radiation energy
density `E0`, radiation energy density used for conservation, and diffusion
volume fraction. Each radiation column already includes the streaming census.
Use `radiation_energy` once in the energy sum, including for cut cells. The
driver checks gas plus radiation plus losses through the boundary and work
on prescribed motion against initial energy plus the injected source.
Interface transfers are internal to this sum.

## Numerical method

The [public C++ interface](include/mcfld/core.hpp) exposes `Config`, `Grid`,
`Radiation` and `Diagnostics`. Fill gas, radiation and prescribed mass
opacities or call `initializeProblem`. Initialize the packet census once with
`Radiation::initialize`. Use `advanceStep` for gas and radiation together,
or `Radiation::step` for the radiation and material exchange alone. Keep the
same configuration and grid geometry. The C++ step takes a dimensional
duration in seconds.

* The gas half-steps use primitive MUSCL reconstruction, Rusanov fluxes and
  SSP RK2. Diffusion pressure, advection and compression use the comoving
  field. The full radiation step owns the current at a streaming interface.
* The [packet solver](src/mcfld/radiation.cpp) uses continuous absorption,
  isotropic physical and effective scattering and a centered Fleck factor.
  For volumetric heat capacity ρcᵥ, β = 4aT³/(ρcᵥ) and
  f = 1/(1 + αβcσₐΔt). The effective absorption is fσₐ. Material exchange
  transforms each lab weight by one Doppler factor, while a comoving energy
  density on the lab time slice uses two. Replays iterate the gas velocity
  to the midpoint when hydro is active.
* The diffusion flux is −c∇E₀/(3σₜ). The two half-cell optical resistances
  determine one common face conductivity. A Jacobi-preconditioned conjugate
  gradient solve checks its true residual. For cut cells the unknown is
  scaled by the square root of the volume fraction to preserve symmetry.
* The [moving P1/Marshak match](include/mcfld/moving_interface.hpp) uses
  boosted half currents. At rest, for cell optical thickness τ, the transmitted
  fraction is p = 8/(3τ + 4) and the outward leakage speed is q = 2c/(3τ + 4).
  An isotropic field balances because pc/4 = q. The remaining packet weight
  reflects. Inadmissible hybrid interfaces revert to packet transport.
* A packet arriving at time t after the start of a step contributes its
  projected energy density to I and that density times (1 − t/Δt) to J.
  The centered solve uses α = 1/2 and M = J. Replaying the same random
  streams couples emitted packets and incident radiation within the step.
  With stage value E*, the endpoint is
  `(E* - (1 - α) Eold)/α + I - M/α`. This uses the actual M in the solve.
  A stiff negative endpoint triggers a backward Euler retry with α = 1 and
  M = I. Recoverable failures subdivide the interval.

This is a single-locality CPU solver with its own finite-volume gas step.
It does not implement AMR, DG transport, reduced light speed, frequency
groups, self-gravity, CUDA, or restart. The standalone project's moving
self-gravitating star requires additional gravity and initialization machinery.

## Verification and references

```sh
cmake --build build --target mcfld_tests astrotiger
ctest --test-dir build --output-on-failure -R '^(Mcfld[.]|Problems[.]Mcfld)'
```

The [solver regressions](tests/test_mcfld.cpp) include the 4³ comparison,
vacuum rays, variable-opacity diffusion, equilibrium, timed packet arrival,
material recoil, a planar half-cell, switching and rollback. In the two-step
comparison with seed 42, the original CPU solver recorded 1,024 surviving
packets, 140 crossings, 9.84520820011 erg entering diffusion and 0.50258709946
erg returning to transport. Matching these samples checks the port. It does
not measure Monte Carlo sampling uncertainty or establish convergence.

[Fleck and Cummings](https://doi.org/10.1016/0021-9991%2871%2990015-5) introduced
implicit Monte Carlo. [N’Kaoua](https://doi.org/10.1137/0912028) coupled a
matrix Monte Carlo method to deterministic Rosseland diffusion.
[Densmore](https://doi.org/10.1016/j.anucene.2005.11.007) compared interface
conditions. [Roth and Kasen, equations 23–31](https://arxiv.org/abs/1404.4652)
give the photon transformations. The fixed-face match, arrival-time replay
and treatment of cut cells here follow the original MCFLD implementation.
