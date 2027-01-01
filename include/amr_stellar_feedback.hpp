// Enzo Method 0 returns ejecta within the leaf patch containing the particle.
// The particle and the leaf are co-located after the accepted drift.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <type_traits>

#include "amr_layout.hpp"
#include "amr_particles.hpp"
#include "dark_matter_detail.hpp"
#include "physical_constants.hpp"
#include "star_formation.hpp"

namespace star_formation::hydrogen {

// The photon energy specifies the model group. Both absorption models
// deposit the excess above the same physical H I ionization energy.
inline constexpr double photon = 21.;
inline constexpr double threshold =
    static_cast<double>(PhysicalConstants::hydrogenIonization() / PhysicalConstants::electronVolt());
inline constexpr double excess = photon - threshold;

}    // namespace star_formation::hydrogen

namespace star_formation::detail {

// Enzo follows one total metallicity. OctoII transports species densities.
// Precompute the attainable range of Z once for the configured mixture.
inline void configureMetals(Feedback &source, auto const &composition) {
    if (!source.ejection || composition.empty()) return;
    auto &z = source.metallicity;
    z.resize(composition.size());
    for (std::size_t s = 0; s < z.size(); ++s) {
        for (auto const &[fraction, particle] : composition[s])
            z[s] += fraction * (1 - particle.elementFraction(1) - particle.elementFraction(2));
        z[s] = std::clamp(z[s], 0., 1.);
        if (z[s] < z[source.poor]) source.poor = s;
        if (z[s] > z[source.rich]) source.rich = s;
    }
    // No metal tracer is equivalent to Enzo's MetallicityField off.
    // A fixed metal-bearing mixture cannot absorb arbitrary fresh yield.
    if (source.yield && z[source.rich] > 1.e-14 && z[source.rich] < 1 - 1.e-14)
        throw std::invalid_argument("Stellar metal production requires a pure metal tracer in a metal-bearing mixture");
}

// Retain as much of the ambient mixture as possible, adding material from
// the metal-rich or metal-poor end member to reach the prescribed ejecta Z.
// Anonymous tracers and compositions with a single Z retain their fractions.
inline void enrich(auto &field, std::size_t i, double rho, double returned,
    double formed, double stellarZ, Feedback const &source) {
    auto const &z = source.metallicity;
    auto const count = field.density.size() / field.cells;
    double extra = 0;
    std::size_t target = 0;
    if (source.rich != source.poor) {
        double ambient = 0;
        for (std::size_t s = 0; s < count; ++s)
            ambient += z[s] * field.density[s * field.cells + i];
        ambient = std::clamp(ambient / rho, z[source.poor], z[source.rich]);
        double const metals = formed * (source.yield * (1 - stellarZ) + source.ejection * stellarZ);
        double const delta = metals - returned * ambient;
        target = delta > 0 ? source.rich : source.poor;
        if (z[target] != ambient)
            extra = std::clamp(delta / (z[target] - ambient), 0., returned);
    }
    double const scale = (returned - extra) / rho;
    for (std::size_t s = 0; s < count; ++s) {
        auto &density = field.density[s * field.cells + i];
        density += density * scale;
    }
    field.density[target * field.cells + i] += extra;
}

template <class Mesh>
void depositGas(Mesh &mesh, std::size_t patch, std::size_t i, double density,
    Feedback const &source, dark_matter::Particle const &body, Birth const &birth) {
    auto &fields = mesh.state(patch);
    double const rho = fields[3][0][i];
    double const returned = density * source.ejection;
    if (returned && mesh.speciesCount())
        enrich(mesh.speciesField(patch), i, rho, returned, density, birth.metallicity, source);

    // Enzo dual energy: deposit heat into internal energy and recompute
    // kinetic energy after mixing momenta. A uniform cell source changes
    // only the means, preserving the existing higher modes.
    typename Mesh::State state;
    for (int f = 0; f < 6; ++f) state[f] = fields[f][0][i];
    double const internal = state.recoverInternalEnergy(state.energyResidual(1 / rho)) + density * source.heat;
    fields[3][0][i] += returned;
    double const halfInverse = 0.5 / fields[3][0][i];
    double kinetic = 0;
    for (int d = 0; d < 3; ++d) {
        auto &momentum = fields[d][0][i];
        momentum += returned * body.momentum[d];
        kinetic += halfInverse * momentum * momentum;
    }
    fields[4][0][i] = internal + kinetic;
    fields[5][0][i] = Mesh::State::entropyTracer(internal);
}

// Shift the full stencil into the active grid, as in star_feedback2.
// For a narrower OctoII leaf, shrink just the axes that cannot fit.
// Count contiguous z runs without materializing offsets or visiting
// excluded cells. The limits are bounded by the actual patch extent.
inline void spread(auto const &box, amr::PointD<3> center, int radius, int step,
    double density, auto const &add) {
    std::array<int, 3> r;
    for (int d = 0; d < 3; ++d) {
        int const lo = box.lowerBound(d), hi = box.upperBound(d) - 1;
        r[d] = std::min(radius, (hi - lo) / 2);
        center[d] = std::clamp(center[d], lo + r[d], hi - r[d]);
    }
    auto const rows = [&](auto const &visit) {
        for (int x = -r[0]; x <= r[0]; ++x) {
            int const left = step - std::abs(x);
            int const end = std::min(r[1], left);
            for (int y = -end; y <= end; ++y)
                visit(x, y, std::min(r[2], left - std::abs(y)));
        }
    };
    std::size_t count = 0;
    rows([&](int, int, int z) { count += 2 * z + 1; });
    double const share = density / count;
    rows([&](int x, int y, int z) {
        auto const first = box.flatten({center[0] + x, center[1] + y, center[2] - z});
        for (int j = 0; j <= 2 * z; ++j) add(first + j, share);
    });
}

template <class Mesh, class Light = std::nullptr_t>
bool depositFeedback(Mesh &mesh, double length, double time, double dt, Feedback const &source,
    dark_matter::Particle &body, Birth const &birth, Light light = nullptr) {
    double const formed = source.formedMass(birth, body.mass, time, dt);
    if (!formed) return false;
    auto cell = amr::distributed::particleFinestCell(mesh, length, body.position);
    auto const [patch, i] = mesh.locateCell(mesh.maxLevel(), cell);
    assert(mesh.owns(patch));
    auto const &region = mesh.region(patch);
    int const n = mesh.baseWidth() * amr::refinementPower(region.level);
    double const density = double(formed * dark_matter::detail::inverseCellVolume(n, length));

    // NormalStar emission is isotropic at the true position. It has no
    // host gas mass cutoff and does not remove a second mass from the star.
    if constexpr (!std::is_same_v<Light, std::nullptr_t>) {
        if (light) {
            assert(light->owns(patch));
            light->state(patch)[i][3] += source.uv * density;
        }
    } else {
        if (source.uv) throw std::logic_error("Missing stellar radiation mesh");
    }
    if (!source.gas() || density < 1.e-10 * mesh.state(patch)[3][0][i]) return false;
    auto const add = [&](std::size_t index, double share) {
        depositGas(mesh, patch, index, share, source, body, birth);
    };
    if (source.radius) {
        int const scale = amr::refinementPower(mesh.maxLevel() - region.level);
        for (int d = 0; d < 3; ++d) cell[d] /= scale;
        spread(region.box, cell, source.radius, source.cellStep, density, add);
    } else {
        add(i, density);
    }
    body.mass -= source.ejection * formed;
    return true;
}

// Stored M1 moments are H=F/c and E. With r=c/c_hat their momentum
// density is r H/c. Absorb both moments together, and return the work
// of the optional kick separately from photoelectron heating.
inline double absorb(auto &fields, std::size_t i, auto &u, double fraction, double floor,
    double momentumScale) {
    double work = 0;
    for (int d = 0; d < 3; ++d) {
        if (momentumScale) {
            auto &momentum = fields[d][0][i];
            double const impulse = fraction * u[d] * momentumScale;
            work += impulse * (momentum + .5 * impulse);
            momentum += impulse;
        }
        u[d] *= 1 - fraction;
    }
    u[3] = floor + (1 - fraction) * (u[3] - floor);
    return work / fields[3][0][i];
}

// Fixed effective H I opacity. Only the excess over threshold heats
// the gas. Preserve the numerical background required by the closure.
template <class Mesh>
void photoheat(Mesh &mesh, auto &light, double column, double ratio, double floor,
    double momentumScale = 0) {
    constexpr double excess = hydrogen::excess / hydrogen::photon;
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        if (!mesh.owns(p)) continue;
        auto &fields = mesh.state(p);
        auto &cells = light.state(p);
        for (std::size_t i = 0; i < cells.size(); ++i) {
            auto &u = cells[i];
            if (u[3] <= floor) continue;
            double const rho = fields[3][0][i];
            double const fraction = -std::expm1(-column * rho);
            double const lost = fraction * (u[3] - floor);
            typename Mesh::State gas;
            for (int f = 0; f < 6; ++f) gas[f] = fields[f][0][i];
            double const heat = excess * ratio * lost;
            double const internal = gas.recoverInternalEnergy(gas.energyResidual(1 / rho));
            double const work = absorb(fields, i, u, fraction, floor, momentumScale);
            fields[4][0][i] += heat + work;
            fields[5][0][i] = Mesh::State::entropyTracer(internal + heat);
        }
    }
}

}    // namespace star_formation::detail
