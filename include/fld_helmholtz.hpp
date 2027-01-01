// Stationary gray matter coupling. Only the caller commits a candidate after
// all owners have accepted the same step. No global unit or EOS settings.
#pragma once

#include <optional>

namespace fld {

class HelmholtzExchange {
public:
    // One code length, mass density and speed in cm, g/cm^3 and cm/s.
    // Time unit = length / speed. Energy density unit = density * speed^2.
    struct Units {
        double length, density, speed;
    };

    // Local code density and OPAL Type 1 GN93 mass fractions. Helium makes
    // up the balance. Do not use nuclear ash or a Saha mixture here.
    struct Material {
        double density, hydrogen, metals;
    };

    struct Energy {
        double gas, radiation;    // Code energy densities. Gas excludes photons and bulk motion.
    };

    struct State {
        Energy energy;
        double temperature;     // K
        double heatCapacity;    // Gas energy density per K at fixed density and composition
        double kappa, chi;      // Planck absorption and total Rosseland extinction per code length
    };

    // Optional prescribed gray mass coefficients in cm^2/g for controlled
    // problems, including conservative elastic scattering (zero absorption).
    struct MassOpacity {
        double absorption, extinction;
    };

    explicit HelmholtzExchange(Units units, double lightRatio = 1.,
        std::optional<MassOpacity> prescribed = std::nullopt);

    [[nodiscard]] State equilibrium(Material material, double temperature) const;

    // Backward Euler on the accepted gas interval (code time). Preserves
    // gas + (c / c_hat) * radiation. Returns the final transport coefficient.
    // Invalid inputs, uncovered states and failed solves throw before commit.
    [[nodiscard]] State solve(Material material, Energy initial, double dt) const;

private:
    struct Cell;
    Units units_;
    double ratio_, lightSpeed_, emission_;
    std::optional<MassOpacity> prescribed_;
};

}    // namespace fld
