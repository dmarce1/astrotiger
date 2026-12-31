// Adapter for the stationary, local Helmholtz unit cube.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "amr_ratio.hpp"
#include "nuclear.hpp"
#include "options.hpp"
#include "supernova_tracers.hpp"

namespace supernova {

inline Units hydroUnits() {
    auto const &o = getOptions();
    return {o.hydro.densityUnit, o.hydro.velocityUnit, o.burn.timeUnit};
}

inline void checkMesh(Tracers const &tracers, auto const &mesh, int growth = 0, bool burning = true) {
    auto const &o = getOptions();
    auto const u = tracers.units();
    if (mesh.dimensions != 3 || !mesh.isHelmholtz || mesh.partitioned() ||
        mesh.omega().rotating() || mesh.scale().enabled() ||
        mesh.speciesCount() != int(nuclear::count) || o.burn.hydro != burning ||
        o.burn.slot.size() != nuclear::count || !o.gravity.isolated ||
        u.density != o.hydro.densityUnit || u.velocity != o.hydro.velocityUnit ||
        growth < 0 || growth > 15 || !std::isnormal(o.burn.timeUnit * u.velocity) ||
        std::ldexp(u.seconds, growth) != o.burn.timeUnit)
        throw std::invalid_argument("Expected local 3D hydro with isolated gravity and matching units and burn mode");
}

// One tracer per selected leaf cell. Return the explicitly excluded mass in grams.
inline double seedLeaves(Tracers &tracers, auto const &mesh, double excludeThroughDensity = 0) {
    checkMesh(tracers, mesh);
    if (tracers.size() || !(excludeThroughDensity >= 0 && std::isfinite(excludeThroughDensity)))
        throw std::invalid_argument("Invalid initial tracer selection");
    auto const &o = getOptions();
    nuclear::Network const network(o.hydro.composition);
    for (std::size_t a = 0; a < nuclear::count; ++a)
        if (o.burn.slot[a] != network.transportSlot(a))
            throw std::invalid_argument("Unprepared transport slots");
    auto const u = tracers.units();
    if (!excludeThroughDensity) tracers.reserve(mesh.cells());
    double excluded = 0;
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const &[level, box] = mesh.region(p);
        auto const stride = box.strides();
        auto const cells = std::size_t(box.volume());
        double const dx = u.length() / (mesh.baseWidth() * amr::refinementPower(level));
        double const volume = dx * dx * dx;
        auto const &rho = mesh.state(p)[3][0];
        auto const species = mesh.species(p);
        for (std::size_t i = 0; i < cells; ++i) {
            double const density = rho[i] * u.density;
            if (density <= excludeThroughDensity) {
                excluded += density * volume;
                continue;
            }
            Vector x;
            for (int d = 0; d < 3; ++d) {
                int const j = box.lowerBound(d) + int(i / stride[d] % box.span(d));
                x[d] = (j + 0.5) * dx - 0.5 * u.length();
            }
            nuclear::Fractions initial;
            for (std::size_t a = 0; a < nuclear::count; ++a)
                initial[a] = species[o.burn.slot[a] * cells + i] / rho[i];
            tracers.seed(x, density * volume, initial);
        }
    }
    return excluded;
}

// Call only at a synchronized, accepted endpoint. Provide the matching
// isolated PeriodicGravity field. Its potential is specific, not half of it.
// growth counts box doublings since seeding. Keep the original file header
// and all physical samples unchanged, including across a restart.
inline void captureHydro(Tracers &tracers, auto const &mesh, auto const &gravity, double codeTime,
    int growth = 0, bool burning = true) {
    checkMesh(tracers, mesh, growth, burning);
    auto const u = hydroUnits();
    int const level = mesh.maxLevel();
    int const width = mesh.baseWidth() * amr::refinementPower(level);
    auto const locate = [&](Vector const &x) {
        std::array<int, 3> j;
        for (int d = 0; d < 3; ++d) {
            double const a = x[d] / u.length() + 0.5;
            if (!(a >= 0 && a < 1))
                throw std::out_of_range("Tracer left the isolated hydro domain");
            j[d] = int(a * width);
        }
        return mesh.locateCell(level, j);
    };
    auto const velocity = [&](auto const &state, std::size_t i) {
        double const scale = u.velocity / state[3][0][i];
        return Vector{state[0][0][i] * scale, state[1][0][i] * scale, state[2][0][i] * scale};
    };
    auto const predict = [&](Vector const &x) {
        auto const [p, i] = locate(x);
        return velocity(mesh.state(p), i);
    };
    auto const sample = [&](Vector const &x) {
        auto const [p, i] = locate(x);
        auto const &state = mesh.state(p);
        auto const v = velocity(state, i);
        auto const rho = state[3][0][i];
        // Use the exact cell-mean EOS projection used by OctoII output.
        auto const thermal = state.equilibriumGas(mesh.species(p), i);
        double const v2 = u.velocity * u.velocity;
        return Sample{v, rho * u.density, thermal.temperature, thermal.energy * v2,
            gravity.potential(p, i) * v2};
    };
    tracers.capture(codeTime * u.seconds, predict, sample);
}

}    // namespace supernova
