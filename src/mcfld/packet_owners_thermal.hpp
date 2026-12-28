#pragma once

#include <array>
#include <cstdint>
#include <exception>
#include <stdexcept>

#include "mcfld/radiation_frame.hpp"
#include "packet_owners.hpp"

namespace mcfld::packet_thermal {

// Carry retry vs permanent failure in the existing owner maximum vote.
double severity(std::exception_ptr const &error);
void reject(double code, std::exception_ptr const &error, char const *message);
inline constexpr unsigned subdivisionLimit = 12; // Radiation::step

inline bool supported(Config const &c) {
    return c.materialOpacity.model == OpacityModel::kramers && c.hydro && !c.subcycle;
}

inline bool illuminated(Config const &c) {
    return c.problem == "sphere" && c.sphereLuminosity > Power{};
}

inline bool validModel(Config const &c) {
    return (!usesMaterialOpacity(c) && !illuminated(c)) || supported(c);
}

void checkInjection(Config const &c, PacketPatch::Injection const &injected);

// The material model in the agreed controls selects the row type. The
// Kramers coefficients and frame are derived, so the same seven CGS words
// can carry the independent gas fields without enlarging either wire.
using Row = std::array<double, 7>;

inline Row pack(PacketPatch::Medium const &m) {
    return {m.density.value(), m.absorption.value(), m.scattering.value(), m.fleck,
        m.frame[0].value(), m.frame[1].value(), m.frame[2].value()};
}

inline PacketPatch::Medium prescribed(Row const &row) {
    return {make<Density>(row[0]), make<Extinction>(row[1]), make<Extinction>(row[2]), row[3],
        {make<Velocity>(row[4]), make<Velocity>(row[5]), make<Velocity>(row[6])}};
}

inline Row pack(Conserved const &g) {
    return {g.density.value(), g.energy.value(), g.thermalEnergy.value(), 0.,
        g.momentum[0].value(), g.momentum[1].value(), g.momentum[2].value()};
}

inline Conserved unpack(Row const &row) {
    if (row[3] != 0.) throw std::invalid_argument("Invalid MCFLD thermal row");
    Conserved g{};
    g.density = make<Density>(row[0]);
    g.energy = make<EnergyDensity>(row[1]);
    g.thermalEnergy = make<EnergyDensity>(row[2]);
    for (int a = 0; a < 3; ++a) g.momentum[a] = make<MomentumDensity>(row[4 + a]);
    return g;
}

// The native octree reconstruction has zero slopes (reconstruction.hpp).
// Re-evaluate both rates at accepted states, including after restriction.
PacketPatch::Medium medium(Conserved const &gas, Config const &c);

// Match amr.cpp:restrictFamily, including unresolved kinetic energy. A
// second pass in octant order preserves the cold auxiliary reservoir.
inline Conserved restrictGas(auto const &family) {
    Conserved mean{};
    for (auto const &f : family) mean = mean + unpack(f.material) * .125;
    auto const v = radiation_frame::velocity(mean);
    mean.thermalEnergy = {};
    for (auto const &f : family) {
        auto const g = unpack(f.material);
        auto const w = radiation_frame::velocity(g);
        auto u = internalEnergy(g);
        for (int a = 0; a < 3; ++a)
            u += .5 * g.density * (w[a] - v[a]) * (w[a] - v[a]);
        mean.thermalEnergy += .125 * u;
    }
    return mean;
}

} // namespace mcfld::packet_thermal
