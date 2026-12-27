# Linear Einstein–Boltzmann transfers

The `cosmology` library includes the CPU solver from CosmicTiger
`62522bf3d9bdf7c77ceccef51226c3263fbb14a3`. Include
[`boltzmann.hpp`](include/boltzmann.hpp) and link the `cosmology` target.
The example samples the signed CDM and baryon density contrasts at redshifts
49 and 0 for one comoving wavenumber.

```cpp
#include <cstdio>

#include "boltzmann.hpp"

int main() {
    cosmology::BoltzmannBackground const background;
    auto const modes = cosmology::solveBoltzmannTransfers(background, 0.1, {0.02, 1.0});
    for (auto const& mode : modes) {
        std::printf("%.8g %.12g %.12g\n", mode.scaleFactor, mode.deltaCdm, mode.deltaBaryon);
    }
}
```

Build one background for each cosmology and share it read-only across
wavenumbers. The constructor takes `BoltzmannParameters` and an optional
maximum scale factor (default 1.1). The densities are present-day fractions
of critical density, `hubble` is H₀ in units of 100 km/s/Mpc, and
`cmbTemperature` is in kelvin. The code computes photon and massless neutrino
densities from that temperature and `nEff`. Set `nEff = 0` to omit neutrinos.
Flatness fixes the cosmological constant.

Supply **k in Mpc⁻¹** and nondecreasing scale factors a = 1/(1+z) between
`minScaleFactor()` and `maxScaleFactor()`. The fourth argument,
`BoltzmannSolverOptions`, controls the error tolerances, maximum step in
ln a, maximum multipole and step budget. One integration returns all requested
epochs. A repeated epoch takes no additional steps.

## Conventions and scope

The equations use [Ma and Bertschinger (1995)](https://arxiv.org/abs/astro-ph/9506072),
synchronous gauge with CDM at rest. Equation 96 supplies the adiabatic
initial mode with η → +1. This reverses CAMB's unit-curvature sign.
Primes are derivatives with respect to ln a, the baryon velocity variable
is θᵦ/k, conformal time is in Mpc and the quadrupoles satisfy F₂ = 2σ.
The code evolves the Einstein trace independently to check the Hamiltonian
constraint. The returned `constraintResidual` is normalized by the sum of
the absolute constraint terms.

CosmicTiger's native H/He background uses the RECFAST 1.5.2 effective atom
with hydrogen switch 1 and helium switch 6. See
[Wong, Moss and Scott (2008)](https://arxiv.org/abs/0711.1357) and the
[RECFAST attribution and terms](src/eb/recombination.cpp).
The background tabulates Thomson scattering and baryon sound speed on a
uniform ln a grid. The perturbation solver evolves photons, polarization
and massless neutrinos together with the metric and matter using the
original three-stage implicit method. It eliminates the tridiagonal
hierarchies before solving the 14-variable core. The port reuses per-mode
stage storage and uses a partial-pivot solve for both the core and the
three-variable recombination correction.

The solver returns linear transfers without a primordial spectrum or σ₈
normalization. It excludes massive neutrinos and late stellar reionization.
The default accuracy controls target matter transfers. The library does
not generate CMB spectra or automatically initialize a particle or hydro run.

## Verification

In a configured build with testing enabled, run

```sh
cmake --build build --target boltzmann_tests
ctest --test-dir build -R '^Boltzmann\.' --output-on-failure
```

[The tests](tests/test_boltzmann.cpp) check the native CosmicTiger transfers
and the signed CAMB 1.6.5 reference values from CosmicTiger's
`tests/boltzmann.cpp` at k = 0.1 Mpc⁻¹. The convergence test compares
the default hierarchy (ℓ = 64, relative tolerance 10⁻⁶) to ℓ = 128 at
10⁻⁸ for six wavenumbers between 10⁻⁶ and 10 Mpc⁻¹.
