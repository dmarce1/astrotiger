#include <algorithm>
#include <cmath>
#include <optional>
#include <span>
#include <stdexcept>

#include "amr_apex.hpp"
#include "dark_matter.hpp"
#include "dark_matter_detail.hpp"
#include "dark_matter_p3m.hpp"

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
    OCTOII_APEX_SCOPE(depositTime, "particles.deposit");
    peak_ = detail::deposit(rows(), density, width, length_);
    width_ = width;
    correction_ = {};
    maxSpeed_ = -1;
}

gravity::KickCorrection Particles::balance(
    gravity::Solver const &field, gravity::KickMoments moments) {
    OCTOII_APEX_SCOPE(balanceTime, "particles.balance");
    detail::Cloud const cloud(width_, length_, field);
    correction_ = detail::balance(rows(), cloud, field, moments);
    return correction_;
}

void Particles::balanceAndKick(gravity::Solver &field, double kick) {
    OCTOII_APEX_SCOPE(balanceTime, "particles.balance");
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
    OCTOII_APEX_SCOPE(kickTime, "particles.kick");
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
    OCTOII_APEX_SCOPE(driftTime, "particles.drift");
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
            .tolerance = 1.e-11, .method = gravity::meshMethod(method),
            .p3mClouds = gravity::particleSplit(method)})
  , method_(method) {
    if (particles_.rows().empty() || width < 4) {
        throw std::invalid_argument(
            "Dark matter requires particles and at least four cells per axis");
    }
    solve(0);
}

void Evolution::solve(double kick) {
    OCTOII_APEX_SCOPE(solveTime, "particles.solve");
    auto density = field_.scalarSource();
    std::fill(density.begin(), density.end(), 0.);
    particles_.deposit(density, width_);
    residual_ = field_.solve(density).final.relativeResidual;
    if (gravity::particleSplit(method_))
        pairKick(kick);
    else
        particles_.balanceAndKick(field_, kick);
}

double *Evolution::pairForce(std::span<double> storage, std::size_t i) {
    auto const capacity = storage.size() / 3;
    return i < capacity ? storage.data() + 3 * i : extra_.data() + 3 * (i - capacity);
}

void Evolution::pairKick(double kick) {
    OCTOII_APEX_SCOPE(pairsTime, "particles.pairs");
    auto const storage = field_.scalarSource();
    auto const bodies = particles_.rows();
    auto const count = bodies.size();
    auto const length = particles_.length_;
    detail::Cloud const cloud(width_, length, field_);
    if (count > storage.size() / 3)
        extra_.resize(3 * (count - storage.size() / 3));
    for (std::size_t i = 0; i < count; ++i) {
        auto const g = cloud.acceleration(field_, bodies[i].position);
        std::copy_n(g.data(), 3, pairForce(storage, i));
    }
    double energy = 0;
    detail::addPairs(count, width_, length, constant_, [&](std::size_t i) {
        auto const body = bodies[i];
        return detail::PairPoint{body.position, body.mass, pairForce(storage, i)};
    }, [&](detail::PairPoint const &target, double phi) {
        energy += detail::bindingEnergy(target.mass, phi);
    }, method_);
    pairEnergy_ = energy;
    detail::PairMoments moments;
    for (std::size_t i = 0; i < count; ++i) {
        auto const body = bodies[i];
        auto const *g = pairForce(storage, i);
        moments.add(body.mass, {g[0], g[1], g[2]});
    }
    auto const correction = moments.correction();
    particles_.maxSpeed_ = particles_.maxForce_ = 0;
    for (std::size_t i = 0; i < count; ++i) {
        auto body = bodies[i];
        auto *raw = pairForce(storage, i);
        auto const g = detail::pairKick(correction, {raw[0], raw[1], raw[2]});
        std::copy_n(g.data(), 3, raw);
        detail::finishKick(body, g, kick, particles_.maxSpeed_, particles_.maxForce_);
    }
}

double Evolution::advance(
    cosmology::ScaleFactor const &scale, cosmology::State &state, double remaining,
    lightcone::View *view) {
    OCTOII_APEX_SCOPE(advanceTime, "particles.advance");
    if (!(remaining > 0 && std::isfinite(remaining))) {
        throw std::invalid_argument("Expected a finite positive dark matter time interval");
    }
    double const limit = gravity::particleSplit(method_) ? detail::stepLimit(constant_, state.a,
        gravity::p3m::refinement * width_, particles_.length_, particles_.peak_,
        particles_.maxSpeed_, particles_.maxForce_) : particles_.stepLimit(constant_, state.a);
    auto const step = scale.step(state, remaining, limit);
    if (!(step.physical > 0 && step.supercomoving > 0)) {
        throw std::runtime_error("Dark matter time step stalled");
    }
    // Split at the physical midpoint. In an evolving background the two
    // conformal kick integrals generally differ.
    double const first = scale.advance(state, 0.5 * step.physical).conformal;
    auto const shell = view ? view->begin(step) : std::nullopt;
    if (gravity::particleSplit(method_)) {
        auto const storage = field_.scalarSource();
        std::size_t i = 0;
        for (auto body : particles_.rows()) {
            auto const *g = pairForce(storage, i++);
            detail::kickDrift(body, {g[0], g[1], g[2]}, first, step.supercomoving,
                particles_.length_, shell ? &*shell : nullptr);
        }
    } else {
        particles_.kickDrift(field_, first, step.supercomoving, shell ? &*shell : nullptr);
    }
    solve(step.conformal - first);
    state = step.end;
    return step.physical;
}

}    // namespace dark_matter
