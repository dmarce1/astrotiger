#include <algorithm>
#include <cmath>
#include <optional>
#include <span>
#include <stdexcept>

#include "dark_matter.hpp"
#include "dark_matter_detail.hpp"

namespace dark_matter {

Particles::Particles(std::span<Particle> particles, double length)
  : particles_(particles)
  , length_(length) {
    validate(particles, length);
}

Particles::Particles(ParticleBlock &particles, double length)
  : block_(&particles)
  , length_(length) {
    validateRows(particles.rows(), length);
}

void Particles::deposit(std::span<double> density, int width) {
    peak_ = detail::deposit(rows(), density, width, length_);
    width_ = width;
    correction_ = {};
    maxSpeed_ = -1;
}

gravity::KickCorrection Particles::balance(
    gravity::Solver const &field, gravity::KickMoments moments) {
    detail::Cloud const cloud(width_, length_, field);
    correction_ = detail::balance(rows(), cloud, field, moments);
    return correction_;
}

void Particles::balanceAndKick(gravity::Solver &field, double kick) {
    // The scalar solve has consumed the RHS. Interpolation reads only phi.
    // Keep as many raw forces as fit until the correction is known. No
    // intervening callback can change the externally owned particles here.
    auto const forces = field.scalarSource();
    detail::Cloud const cloud(width_, length_, field);
    correction_ = detail::balance(rows(), cloud, field, {}, forces);
    finishKickFrom(field, kick, forces);
}

void Particles::finishKick(gravity::Solver const &field, double kick) {
    finishKickFrom(field, kick, {});
}

void Particles::finishKickFrom(
    gravity::Solver const &field, double kick, std::span<double const> forces) {
    if (!std::isfinite(kick)) {
        throw std::invalid_argument("Nonfinite dark matter kick");
    }
    detail::Cloud const cloud(width_, length_, field);
    maxSpeed_ = -1;
    double maxSpeed = 0, maxForce = 0;
    for (auto particle : rows()) {
        Vector raw;
        if (forces.size() >= raw.size()) {
            std::copy_n(forces.begin(), raw.size(), raw.begin());
            forces = forces.subspan(raw.size());
        } else {
            raw = cloud.acceleration(field, particle.position);
        }
        auto const g = correction_.apply(particle.position, raw);
        detail::finishKick(particle, g, kick, maxSpeed, maxForce);
    }
    maxSpeed_ = maxSpeed;
    maxForce_ = maxForce;
}

double Particles::stepLimit(double constant, double a) const {
    return detail::stepLimit(constant, a, width_, length_, peak_, maxSpeed_, maxForce_);
}

void Particles::kickDrift(gravity::Solver const &field, double kick, double drift,
    lightcone::Shell const *shell) {
    if (!std::isfinite(kick) || !std::isfinite(drift)) {
        throw std::invalid_argument("Nonfinite dark matter kick or drift");
    }
    detail::Cloud const cloud(width_, length_, field);
    maxSpeed_ = -1;
    for (auto particle : rows()) {
        auto const g = correction_.apply(
            particle.position, cloud.acceleration(field, particle.position));
        detail::kickDrift(particle, g, kick, drift, length_, shell);
    }
}

double Particles::potentialEnergy(gravity::Solver const &field) const {
    detail::Cloud const cloud(width_, length_, field);
    return detail::potentialEnergy(rows(), cloud, field);
}

Evolution::Evolution(std::span<Particle> particles, int width, double length, double constant,
    int order, gravity::Method method)
  : Evolution(Particles(particles, length), width, length, constant, order, method) {}

Evolution::Evolution(ParticleBlock &particles, int width, double length, double constant,
    int order, gravity::Method method)
  : Evolution(Particles(particles, length), width, length, constant, order, method) {}

Evolution::Evolution(Particles particles, int width, double length, double constant,
    int order, gravity::Method method)
  : particles_(particles)
  , width_(width)
  , constant_(constant)
  , field_(width, length,
        {.boundary = gravity::Boundary::periodic,
            .order = order,
            .gravitationalConstant = constant,
            .tolerance = 1.e-11, .method = method}) {
    if (particles_.rows().empty() || width < 4) {
        throw std::invalid_argument(
            "Dark matter requires particles and at least four cells per axis");
    }
    solve(0);
}

void Evolution::solve(double kick) {
    auto density = field_.scalarSource();
    std::fill(density.begin(), density.end(), 0.);
    particles_.deposit(density, width_);
    residual_ = field_.solve(density).final.relativeResidual;
    particles_.balanceAndKick(field_, kick);
}

double Evolution::advance(
    cosmology::ScaleFactor const &scale, cosmology::State &state, double remaining,
    lightcone::View *view) {
    if (!(remaining > 0 && std::isfinite(remaining))) {
        throw std::invalid_argument("Expected a finite positive dark matter time interval");
    }
    auto const step = scale.step(state, remaining, particles_.stepLimit(constant_, state.a));
    if (!(step.physical > 0 && step.supercomoving > 0)) {
        throw std::runtime_error("Dark matter time step stalled");
    }
    // Split at the physical midpoint. In an evolving background the two
    // conformal kick integrals generally differ.
    double const first = scale.advance(state, 0.5 * step.physical).conformal;
    auto const shell = view ? view->begin(step) : std::nullopt;
    particles_.kickDrift(field_, first, step.supercomoving, shell ? &*shell : nullptr);
    solve(step.conformal - first);
    state = step.end;
    return step.physical;
}

}    // namespace dark_matter
