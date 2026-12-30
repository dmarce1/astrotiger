#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include <mathlib/physics/periodic_table.hpp>

#include "nuclear.hpp"
#include "nuclear_hydro.hpp"
#include "options.hpp"

namespace nuclear {

char const* hydroNetwork() {
    return name.data();
}

void prepareHydro(Options& options) {
    auto& b = options.burn;
    auto& h = options.hydro;
    if (h.eos != "helmholtz" || h.fixedPlasma || h.localSaha || !h.sahaMixture.empty() ||
        h.integrator != "rk" || options.grid.scale.enabled() || options.grid.omega.rotating())
        throw std::invalid_argument("Nuclear burning requires Newtonian RK hydro with local Helmholtz EOS");
    if (!(b.timeUnit > 0 && std::isnormal(b.timeUnit) &&
            b.maxEnergyFraction > 0 && b.maxEnergyFraction <= 1))
        throw std::invalid_argument("Expected burn.timeUnit > 0 and burn.maxEnergyFraction in (0,1]");
    if (h.species && h.species != int(count))
        throw std::invalid_argument("Inconsistent reacting species count");
    auto const& ids = isotopes();
    if (h.composition.empty()) {
        std::string fields;
        for (auto id : ids) {
            if (!fields.empty())
                fields += ',';
            if (id.Z == 0) {
                fields += "neutron";
            } else {
                fields += mathlib::physics::PeriodicTable::find(id.Z)->symbol;
                fields += '-' + std::to_string(id.A);
            }
        }
        h.composition = chemistry::Composition::parse(fields);
    }
    Network const network(h.composition);
    h.composition.useMassNumbers();
    h.species = int(count);
    auto const x = fuel(chemistry::Composition::parse(b.fuel));
    b.initial.resize(count);
    b.slot.resize(count);
    for (std::size_t i = 0; i < count; ++i) {
        auto const s = network.transportSlot(i);
        b.slot[i] = static_cast<unsigned char>(s);
        b.initial[s] = x[i];
    }
    if (!(h.composition.plasma(b.initial, 0).zbar > 0))
        throw std::invalid_argument("Burning requires fuel with positive electron fraction");
}

double burnNode(double rho, double internal, double dt, std::span<double> partial) {
    return HydroBurnStep(dt).burn(rho, internal, partial);
}

HydroBurnStep::HydroBurnStep(double dt) : seconds(dt * getOptions().burn.timeUnit) {
    if (!(dt > 0))
        throw std::domain_error("Inadmissible hydro burn state");
    if (!(seconds > 0 && std::isfinite(seconds)))
        throw std::out_of_range("Hydro burn duration outside floating point range");
}

double HydroBurnStep::burn(double rho, double internal, std::span<double> partial, double limit) const {
    auto const& h = getOptions().hydro;
    if (!(rho > 0 && internal > 0) || partial.size() != count)
        throw std::domain_error("Inadmissible hydro burn state");
    double const density = h.densityUnit * rho;
    double const v2 = h.velocityUnit * h.velocityUnit;

    // Correct only roundoff from modal synthesis, including nearly empty slots.
    double sum = 0;
    std::size_t largest = 0;
    for (std::size_t s = 0; s < count; ++s) {
        if (!(partial[s] >= -1.e-12 * rho))
            throw std::domain_error("Negative hydro burn abundance");
        partial[s] = std::max(0., partial[s]) * h.densityUnit;
        sum += partial[s];
        if (partial[s] > partial[largest])
            largest = s;
    }
    if (!(std::abs(sum - density) <= 1.e-12 * density))
        throw std::domain_error("Hydro burn abundances do not sum to density");
    partial[largest] += density - sum;
    double thermal = internal * (h.densityUnit * v2);
    // A pure thermal parcel. Kinetic energy never enters the EOS inversion.
    double total = thermal;
    static Network const native;
    auto const result = native.burnParcel(density, seconds, partial, thermal, total, limit);
    for (auto& value : partial)
        value /= h.densityUnit;
    return rho * (result.specificHeatRelease / v2);
}

}    // namespace nuclear
