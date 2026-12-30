// Enzo Method 0 returns ejecta to the leaf containing the particle.
// The particle and the leaf are co-located after the accepted drift.
#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "amr_layout.hpp"
#include "amr_particles.hpp"
#include "dark_matter_detail.hpp"
#include "star_formation.hpp"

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
bool depositFeedback(Mesh &mesh, double length, double time, double dt, Feedback const &source,
    dark_matter::Particle &body, Birth const &birth) {
    double const formed = source.formedMass(birth, body.mass, time, dt);
    if (!formed) return false;
    auto const cell = amr::distributed::particleFinestCell(mesh, length, body.position);
    auto const [patch, i] = mesh.locateCell(mesh.maxLevel(), cell);
    assert(mesh.owns(patch));
    int const n = mesh.baseWidth() * amr::refinementPower(mesh.region(patch).level);
    double const density = double(formed * dark_matter::detail::inverseCellVolume(n, length));
    auto &fields = mesh.state(patch);
    double const rho = fields[3][0][i];
    // star_feedback2 compares the formed mass with the host gas mass
    // before applying the ejection fraction, including for heat-only runs.
    if (density < 1.e-10 * rho) return false;
    double const returned = density * source.ejection;
    if (returned && mesh.speciesCount())
        enrich(mesh.speciesField(patch), i, rho, returned, density, birth.metallicity, source);
    body.mass -= source.ejection * formed;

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
    return true;
}

}    // namespace star_formation::detail
