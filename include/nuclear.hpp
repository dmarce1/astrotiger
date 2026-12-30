#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

#include "chemistry.hpp"
#include "nuclear_config.hpp"

namespace nuclear {

// One network per build. Only evolved nuclei occupy transport slots.
using Fractions = std::array<double, count>;
using Isotopes = std::array<chemistry::Nuclide, count>;

Isotopes const& isotopes();
// Expand a single mixture into network order, with absent nuclei set to zero.
Fractions fuel(chemistry::Composition const& mixture);

struct Burn {
    double temperature;            // K after burning
    double specificHeatRelease;    // net change in specific internal energy (erg/g)
    double electronFraction;       // electrons per baryon after burning
};

// Construct once per composition and reuse across cells. Default order is isotopes().
class Network {
public:
    Network();
    explicit Network(std::span<chemistry::Nuclide const> order);
    explicit Network(chemistry::Composition const& composition);

    std::size_t transportSlot(std::size_t nucleus) const {
        return slot_.at(nucleus);
    }

    // Constant-density, self-heating burn. All arguments in cgs. The X_i must
    // sum to one. Invalid input or a failed solve throws without changing X_i.
    [[nodiscard]] Burn burn(
        double density, double temperature, double dt, std::span<double> massFractions) const;

    // Same solve for a Newtonian cell. Both energies are per volume. The
    // change in total energy equals the change in internal energy. No change
    // to density or momentum. Pass distinct, nonoverlapping storage.
    [[nodiscard]] Burn burnConserved(double density, double dt, std::span<double> partialDensities,
        double& internalEnergy, double& totalEnergy) const;

private:
    // Index of each network nucleus in the caller's arrays.
    std::array<std::uint8_t, count> slot_{};
    friend struct HydroBurnStep;
    Burn burnParcel(double density, double seconds, std::span<double> values,
        double& internalEnergy, double& totalEnergy, double limit) const;
    Burn advance(double density, double thermal, double dt, std::span<double> values,
        double* internalEnergy, double* totalEnergy, double limit = 0) const;
    Burn integrateCell(double density, double thermal, double dt, std::span<double> values,
        double* internalEnergy, double* totalEnergy, double limit) const;
};

}    // namespace nuclear
