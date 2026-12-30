// Synchronized leaf-cell source for the local periodic Euler-Poisson solver.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_layout.hpp"
#include "constants.hpp"
#include "dark_matter_detail.hpp"
#include "options.hpp"
#include "star_formation.hpp"

namespace star_formation {

inline Model makeModel(Options const &opts, double gravity, double referenceDensity, bool cosmology) {
    auto const &s = opts.starFormation;
    if (!cosmology && !(opts.hydro.densityUnit > 0 && std::isnormal(opts.hydro.densityUnit) &&
            opts.hydro.velocityUnit > 0 && std::isnormal(opts.hydro.velocityUnit)))
        throw std::invalid_argument("Star formation requires positive finite hydro units");
    auto const cgs = getCgsConstants();
    // The frozen 2LPT solver uses Mpc, c and G. Other periodic problems
    // choose the time unit by requiring G_code = G_cgs rho_unit t_unit^2.
    // Convert once, in extended precision. The driver traps overflow and
    // division by zero, including while interpreting extreme input units.
    long double const speed = cosmology ? cgs.c : opts.hydro.velocityUnit;
    long double const seconds = cosmology ? 1.e6L * cgs.pc / speed :
        std::sqrt(gravity / (static_cast<long double>(cgs.g) * opts.hydro.densityUnit));
    long double const grams = gravity * seconds * speed * speed * speed / cgs.g;
    auto const checked = [](long double value) {
        using Limits = std::numeric_limits<double>;
        if (value != 0 && !(value >= Limits::min() && value <= Limits::max()))
            throw std::invalid_argument("Invalid star formation units or thresholds");
        return double(value);
    };
    return {gravity, checked(static_cast<long double>(s.overdensityThreshold) * referenceDensity),
        s.efficiency, checked(s.minimumMass * (cgs.msol / grams)),
        checked(s.minimumTime * (3.15e7L / seconds)), s.temperatureThreshold,
        checked(1.3095e8L / (speed * speed)), s.useJeans};
}

namespace detail {

    // Restrict fine neighbors conservatively before dividing momentum by
    // density. A coarse donor supplies its piecewise-constant mean.
    template <typename Mesh>
    std::array<double, 2> neighbor(Mesh const &mesh, int level, amr::PointD<3> x, int d) {
        auto const [patch, cell] = mesh.locateCell(level, x);
        if (mesh.region(patch).level <= level) {
            auto const &u = mesh.state(patch);
            return {u[d][0][cell], u[3][0][cell]};
        }
        auto const r = amr::refinementRatio();
        std::array<double, 2> sum{};
        for (int i = 0; i < r; ++i)
            for (int j = 0; j < r; ++j)
                for (int k = 0; k < r; ++k) {
                    auto const child = neighbor(mesh, level + 1,
                        {x[0] * r + i, x[1] * r + j, x[2] * r + k}, d);
                    sum[0] += child[0];
                    sum[1] += child[1];
                }
        double const w = 1. / (double(r) * r * r);
        return {sum[0] * w, sum[1] * w};
    }

    inline double divergenceSign(auto const &mesh, int level, int n, amr::PointD<3> x) {
        double sum = 0;
        for (int d = 0; d < 3; ++d) {
            auto const velocity = [&](int i) {
                auto y = x;
                y[d] = i < 0 ? n - 1 : i == n ? 0 : i;
                auto const [momentum, rho] = neighbor(mesh, level, y, d);
                return rho > 0 ? momentum / rho : 0.;
            };
            sum += velocity(x[d] + 1) - velocity(x[d] - 1);
        }
        return sum;    // Common positive divisor 2 dx is unnecessary.
    }

    // Deposit in the target level's coordinates, just as for a uniform
    // patch. Never allocate a uniform mesh at the finest AMR resolution.
    inline auto deposit(auto const &mesh, int level, int n, double length,
        std::span<dark_matter::Particle const> particles) {
        std::vector<std::vector<double>> density(mesh.size());
        dark_matter::detail::Cloud const cloud(n, length);
        double const inverseVolume = double(dark_matter::detail::inverseCellVolume(n, length));
        for (auto const &particle : particles) {
            double const rho = particle.mass * inverseVolume;
            cloud.visit(particle.position, [&](int i, int j, int k, double weight) {
                if (!weight) return;
                auto const [patch, cell] = mesh.locateCell(level, {i, j, k});
                auto const &region = mesh.region(patch);
                if (region.level != level) return;
                auto &values = density[patch];
                if (values.empty()) values.resize(region.box.volume());
                values[cell] += weight * rho;
            });
        }
        return density;
    }

    struct Event {
        std::size_t patch;
        amr::PointD<3> x;
        Conversion conversion;
    };

    template <typename Mesh>
    void removeGas(Mesh &mesh, std::size_t p, std::size_t i, double keep) {
        auto &u = mesh.state(p);
        // Scale the whole polynomial. The dual energy field stores e^(1/gamma).
        for (int f = 0; f < 5; ++f)
            for (auto &mode : u[f]) mode[i] *= keep;
        double const factor = Mesh::State::entropyTracer(keep);
        for (auto &mode : u[5]) mode[i] *= factor;
        if (mesh.speciesCount()) {
            auto &field = mesh.speciesField(p);
            for (auto *values : {&field.density, &field.higher})
                for (std::size_t j = i; j < values->size(); j += field.cells)
                    (*values)[j] *= keep;
        }
    }

}    // namespace detail

// Evaluate an entire accepted step from the same state. In particular, new
// particles never shorten a later cell's free-fall time during this pass.
template <typename Mesh>
bool form(Mesh &mesh, double length, double time, double dt, Model const &model,
    Population &stars, std::vector<dark_matter::Particle> &particles, auto releaseGravity,
    auto coolingTime) {
    if (!model.efficiency) return false;
    auto const &gas = std::as_const(mesh);
    auto const &composition = getOptions().hydro.composition;
    std::vector<detail::Event> events;
    for (int level = 0; level <= gas.maxLevel(); ++level) {
        int const n = gas.baseWidth() * amr::refinementPower(level);
        double const dx = length / n, volume = dx * dx * dx;
        std::vector<std::vector<double>> density;
        for (std::size_t p = 0; p < gas.size(); ++p) {
            auto const &region = gas.region(p);
            if (region.level != level) continue;
            auto const &fields = gas.state(p);
            forEach(region.box, [&](auto const &x) {
                auto const i = region.box.flatten(x);
                double const rho = fields[3][0][i];
                if (rho < model.densityThreshold || !(rho > 0) || 0.9 * (rho * volume) < model.minimumMass)
                    return;
                double const div = detail::divergenceSign(gas, level, n, x);
                if (div >= 0) return;
                typename Mesh::State u;
                for (int f = 0; f < 6; ++f) u[f] = fields[f][0][i];
                // Anonymous gas uses the same isothermal conversion as Enzo.
                double kelvin = (u.getPressure() / rho) / model.soundSpeedSquaredPerKelvin;
                if (!composition.empty())
                    kelvin *= (1.3095e8 / 8.314462618e7) * composition.meanMolecularWeight(gas.species(p), i);
                if (!model.eligible(rho, dx, kelvin, div)) return;
                double const cooling = kelvin <= model.temperatureThreshold ? 0. : coolingTime(p, i);
                if (cooling == std::numeric_limits<double>::infinity()) return;
                if (density.empty()) density = detail::deposit(gas, level, n, length, particles);
                double const other = density[p].empty() ? 0. : density[p][i];
                auto const conversion = model.convert(rho, other, rho * volume, kelvin, cooling, dt);
                if (conversion.fraction > 0) events.push_back({p, x, conversion});
            });
        }
    }
    if (events.empty()) return false;

    chemistry::Projection hydrogen, helium;
    if (!composition.empty()) {
        hydrogen = composition.element("H");
        helium = composition.element("He");
    }
    // The field solver retains spans into the particle vector. Release it
    // before the first possible reallocation and rebuild only after births.
    releaseGravity();
    for (auto const &[p, x, conversion] : events) {
        auto const &[level, box] = gas.region(p);
        double const dx = length / (gas.baseWidth() * amr::refinementPower(level));
        auto const i = box.flatten(x);
        auto const &u = gas.state(p);
        double const rho = u[3][0][i];
        dark_matter::Particle body;
        body.mass = conversion.fraction * (rho * (dx * dx * dx));
        for (int d = 0; d < 3; ++d) {
            body.position[d] = (x[d] + 0.5) * dx;
            body.momentum[d] = u[d][0][i] / rho;
        }
        double z = 0;
        if (!composition.empty()) {
            auto const parts = gas.species(p);
            z = std::clamp(1 - (hydrogen(parts, i) + helium(parts, i)) / rho, 0., 1.);
        }
        stars.births.push_back({time, conversion.dynamicalTime, z});
        particles.push_back(body);
        detail::removeGas(mesh, p, i, 1 - conversion.fraction);
    }
    return true;
}

}    // namespace star_formation
