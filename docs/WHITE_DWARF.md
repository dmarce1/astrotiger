# White dwarf initial conditions

Use `white_dwarf::solve` for an isolated gas star or a detached synchronous
pair. The public interface is [white_dwarf.hpp](../include/white_dwarf.hpp).
The [structural SCF runner](SCF.md) retains its original scaling and CSV format.
The thermal path requires `OCTOII_HELMHOLTZ=ON` and a nuclear network.

## Reproduce the example

From a configured OctoII build environment with HPX, mathlib and GTest, run

```sh
export TMPDIR=/var/tmp
build=/var/tmp/octoii_wd_example
cmake -S . -B "$build" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
    -DOCTOII_HELMHOLTZ=ON -DOCTOII_NUCLEAR_NETWORK=aprox13
cmake --build "$build" --target white_dwarf_tests -j1
ctest --test-dir "$build" -R '^Scf.WhiteDwarf$' --output-on-failure
```

[The example](../tests/test_white_dwarf.cpp) writes two **synthetic** MESA tables
and exercises both the single-star mesh handoff and the binary solution.
It uses a 0.62 solar mass C/O star with a 2% helium layer and a hotter
0.58 solar mass companion with a 0.01% helium layer. These fixtures test
mass accounting and the EOS. They do not represent an evolutionary sequence.

For the 64³ case at initial separation 0.34, the expected stellar masses
in solar units, after subtracting the atmosphere, are

| Component | Total | He-4 | C-12 | O-16 | Central temperature (K) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Primary | 0.62 | 0.0124 | 0.21266 | 0.39494 | 1.194e7 |
| Secondary | 0.58 | 0.000058 | 0.3769623 | 0.2029797 | 1.992e7 |

The reference mapped pressure error is about 0.00143 and the mapped
virial error is about 0.00409. Both models retain helium-dominated surface
cells. The mesh test deliberately reverses transport order and prepares
pure helium fuel to detect accidental replacement of the C/O core.

For evolved models, link `white_dwarf` and `amr_hydro`. In a single-locality
HPX entry point, start with fresh options and supply your profile paths.

```cpp
#include "amr_hydro.hpp"
#include "helmholtz_state.hpp"
#include "nuclear_hydro.hpp"
#include "options.hpp"
#include "white_dwarf.hpp"

void initializeBinary() {
    auto& h = globalOptions.hydro;
    h.eos = "helmholtz";
    h.densityUnit = 1.e6;
    h.velocityUnit = 1.e8;
    globalOptions.burn.hydro = true;
    globalOptions.burn.timeUnit = 86.;
    globalOptions.burn.fuel = "He-4";
    nuclear::prepareHydro(globalOptions);

    scf::Parameters p;
    p.binary = true;
    p.size = .34;
    p.star[0].mesaProfile = "primary.data";
    p.star[1].mesaProfile = "secondary.data";
    auto const data = white_dwarf::solve(64, p, {.order = 4, .degree = 8});
    amr::HydroImpl<amr::Hydro::RK, 3, HelmholtzState> mesh(64, 0);
    mesh.reset({{0, {{0, 0, 0}, {64, 64, 64}}}});
    white_dwarf::initialize(mesh, data);
    // Inspect the mesh here or pass it to the gravity driver.
}
```

Use a smaller box for a single star and omit the binary flag and second
path. For the example primary use 28 seconds per code time. Mesh storage
scales with the number of transported isotopes and modes. Inspect
`data.cell(i,j,k)` alone to avoid allocating a hydro mesh for diagnostics.
The mesh must cover the base grid with local level-zero patches. Regrid
after initialization. The code fills means and zeroes higher modes.
Do not call `mesh.initialize` afterward, as that resets gas and installs
`burn.initial`. The background and any floor deficit use pure He-4.
The default floor is 1e-5 g/cm³ at 1e5 K. At a partially filled surface,
only the missing density is added. The temperature is mass weighted and the
occupied cell retains the stellar velocity. Subtract `data.atmosphereMass`
from total and He-4 mass to recover stellar budgets.

## Input contract and units

Export named [MESA profile columns](https://docs.mesastar.org/en/latest/using_mesa/output.html)
in either radial order. One representative header is

```text
zone mass logR logRho logT he4 c12 o16
```

* `mass` is the positive enclosed outer-face mass in solar units. Supply
  the whole star down to the innermost zone. Its inner face is zero.
  The maximum sets each physical mass, with the heavier star first.
  The solver infers q and total mass using the [nominal solar mass
  conversion](physical_constants.md).
* `logR` or `radius` uses the nominal solar radius, while `logR_cm`
  and `radius_cm` give cm. `logRho` or `rho` is in CGS and `logT`,
  `temperature` or `T` is in K. All logs are base ten. Radius and
  mass must increase outward. Density and rebuilt pressure must decrease.
  An optional MESA pressure column is ignored.
* Use individual mass fractions, matched by isotope to the configured
  hydro transport order, case insensitive with an optional hyphen.
  Missing network entries are zero. The represented sum must be one
  within 1e-10, corrected only for roundoff. Choose a network that can
  represent the profile. In particular, significant Ne-22 cannot be
  represented by aprox13. No redistribution into C/O is performed.
* Use intact profiles without replacement cores, particles, a mass
  override or contact. By default single stars use `axisRatio` for rigid
  spin and binaries corotate with the orbit. Set `mesaRotation` on a
  component to import its spin using the [SCF rotation law](SCF.md#differential-rotation-from-mesa).
  The physical input mass and radius set its angular momentum unit.
  Choose a resolved detached pair with a vacuum gap at L1. Contact and free-q are unsupported.

The code cube has unit side. The length unit is velocity unit times
`burn.timeUnit`. For density, length, velocity and time units D, L, V, t,
the mass unit is D L³, pressure and energy-density unit D V², and
`data.gravitationalConstant` is G_CGS × D t². Use this value for the
isolated gravity solve. This is a library handoff. A problem driver should
call this initializer once in place of its ordinary gas and fuel setup,
then pass the filled mesh to the [reactive solver](NUCLEAR.md). The
hydro box must leave room between stellar gas and periodic faces even
with isolated gravity. Input radii seed the density. The single-star
radius and the two binary fills adjust during iteration. In binaries
`size` sets initial separation in box lengths, fixing orbital angular
momentum as in SCF. The converged separation is an output. Coarse grids
are sensitive to the phase of each component relative to cell centers.
For example, starting at 0.36 on this 64³ grid gave a slowly drifting
binary that failed the density defect test after 400 iterations. Check
the domain, resolution and separation when convergence fails.

## Equilibrium and accuracy

[Willcox et al. §3.2](https://arxiv.org/pdf/1602.06356#page=6) retained
MESA temperature and abundance information while restoring hydrostatic
balance with Helmholtz. [Even & Tohline](https://arxiv.org/pdf/0908.2116#page=5)
use separate Bernoulli constants and a virial check in cold binary SCF.
[Roy et al. §2](https://doi.org/10.3847/2041-8213/ac75e7) recompute pressure
and energy after mapping helium-layered white dwarfs. We found no exact
precedent combining two independent thermal MESA files with this SCF solver.

At every input density compute Helmholtz pressure from the local T and
composition. SCF integrates dP/ρ on its usual piecewise power laws,
subtracting the surface pressure for vacuum matching. Fix the enthalpy
conversion at 1/V². The density projection keeps each trial at the target
mass. Adjust the free surfaces until the remaining density scale relative
to 1/D differs from unity by at most `p.tolerance`, and apply the usual
SCF density defect test independently. Check `model.defect` and
`model.virialError` on a sequence of refined meshes.

Order occupied cell means by density within each star. Integrate the input
temperature and mass fractions over each shell's enclosed mass interval.
Ties share a shell. This conserves each isotope even for a layer thinner
than a cell, though it cannot resolve its peak abundance. Re-evaluate the
Helmholtz EOS at this averaged state. In hydro order, store ρv, ρ and
ρ(e + |v|²/2) plus each ρX. The velocity is inertial, with the rotation
axis and rate from the accepted SCF solution.

SCF balance is approximate after remapping. `data.pressureError` is the
volume integral of the absolute difference between mapped and structural
pressures, divided by the structural pressure integral. It includes the
surface offset, shell averaging and cut-cell effects. `data.virialError`
uses the mapped pressure in |2K + W + 3∫P dV|/|W| over occupied cells with
the stellar SCF kinetic and binding energies. Reject either error at 5%
or more, or added atmosphere at 1e-5 of the stellar mass or more. These
are coarse rejection limits. Verify the residuals, spatial convergence
and survival of thin layers before any production evolution.
