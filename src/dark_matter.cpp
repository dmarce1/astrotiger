#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>

#include "dark_matter.hpp"

namespace dark_matter {
namespace {

    // Both transfers use exactly these eight weights, including across seams.
    struct Cloud {
        int width;
        double inverseSpacing;

        Cloud(int n, double length)
          : width(n)
          , inverseSpacing(n / length) {}

        Cloud(int n, double length, gravity::Solver const &field)
          : Cloud(n, length) {
            if (n < 4 || field.potentialRow(0, 0).size() != std::size_t(n)) {
                throw std::logic_error("Dark matter transfer requires the deposited mesh width");
            }
        }

        void visit(Vector const &position, auto const &apply) const {
            int index[3][2];
            double weight[3][2];
            for (int d = 0; d < 3; ++d) {
                double const u = position[d] * inverseSpacing - 0.5;
                int const left = int(std::floor(u));
                index[d][0] = left < 0 ? width - 1 : left;
                index[d][1] = left + 1 == width ? 0 : left + 1;
                weight[d][1] = u - left;
                weight[d][0] = 1 - weight[d][1];
            }
            for (int i = 0; i < 2; ++i) {
                for (int j = 0; j < 2; ++j) {
                    double const xy = weight[0][i] * weight[1][j];
                    for (int k = 0; k < 2; ++k) {
                        apply(index[0][i], index[1][j], index[2][k], xy * weight[2][k]);
                    }
                }
            }
        }

        Vector acceleration(gravity::Solver const &field, Vector const &position) const {
            Vector result{};
            visit(position, [&](int i, int j, int k, double w) {
                auto const g = field.acceleration(i, j, k);
                for (int d = 0; d < 3; ++d) {
                    result[d] += w * g[d];
                }
            });
            return result;
        }
    };

    double wrap(double x, double length) {
        if (x >= 0 && x < length) {
            return x;
        }
        if (!std::isfinite(x)) {
            throw std::overflow_error("Dark matter drift out of range");
        }
        x = std::fmod(x, length);
        if (x < 0) {
            x += length;
        }
        // A tiny negative displacement can round back to the upper face.
        return x == length ? 0 : x;
    }

}    // namespace

void validate(std::span<Particle const> particles, double length) {
    if (!(length > 0 && std::isfinite(length))) {
        throw std::invalid_argument("Invalid dark matter box length");
    }
    for (auto const &particle : particles) {
        if (!(particle.mass > 0 && std::isfinite(particle.mass))) {
            throw std::invalid_argument("Dark matter masses must be positive and finite");
        }
        for (int d = 0; d < 3; ++d) {
            double const x = particle.position[d];
            if (!(x >= 0 && x < length && std::isfinite(particle.momentum[d]))) {
                throw std::invalid_argument("Invalid dark matter position or momentum");
            }
        }
    }
}

Particles::Particles(std::span<Particle> particles, double length)
  : particles_(particles)
  , length_(length) {
    validate(particles, length);
}

void Particles::deposit(std::span<double> density, int width) {
    if (width < 4 || std::size_t(width) > density.size() / width / width ||
        density.size() != std::size_t(width) * width * width) {
        throw std::invalid_argument("Expected one density per dark matter mesh cell");
    }
    long double const r = static_cast<long double>(width) / length_;
    long double const factor = r * r * r;
    if (factor < std::numeric_limits<double>::denorm_min() ||
        factor > std::numeric_limits<double>::max()) {
        throw std::overflow_error("Dark matter cell volume out of range");
    }
    width_ = width;
    correction_ = {};
    Cloud const cloud(width, length_);
    double const inverseVolume = double(factor);
    maxSpeed_ = -1;
    peak_ = 0;
    for (auto const &particle : particles_) {
        double const rho = particle.mass * inverseVolume;
        cloud.visit(particle.position, [&](int i, int j, int k, double w) {
            auto &cell = density[(std::size_t(i) * width + j) * width + k];
            cell += w * rho;
            peak_ = std::max(peak_, cell);
        });
    }
}

gravity::KickCorrection Particles::balance(
    gravity::Solver const &field, gravity::KickMoments moments) {
    Cloud const cloud(width_, length_, field);
    // Use a nearby origin for an isolated group of almost coincident
    // particles. Otherwise subtracting the centroid can round the entire
    // inertia tensor to zero. Gas moments already use the box origin.
    bool const standalone = moments.mass == 0 && !particles_.empty();
    Vector const origin = standalone ? particles_.front().position : Vector{};
    for (auto const &body : particles_) {
        Vector x;
        for (int d = 0; d < 3; ++d) {
            x[d] = body.position[d] - origin[d];
        }
        moments.add(x, body.mass, cloud.acceleration(field, body.position));
    }
    correction_ = moments.correction();
    if (standalone) {
        // Evaluate the affine correction relative to that same origin.
        correction_.translation = correction_.apply({}, {});
        correction_.center = origin;
    }
    return correction_;
}

void Particles::finishKick(gravity::Solver const &field, double kick) {
    Cloud const cloud(width_, length_, field);
    maxSpeed_ = maxForce_ = 0;
    for (auto &particle : particles_) {
        auto const g = correction_.apply(
            particle.position, cloud.acceleration(field, particle.position));
        for (int d = 0; d < 3; ++d) {
            particle.momentum[d] += kick * g[d];
            maxSpeed_ = std::max(maxSpeed_, std::abs(particle.momentum[d]));
            maxForce_ = std::max(maxForce_, std::abs(g[d]));
        }
    }
}

double Particles::stepLimit(double constant, double a) const {
    if (maxSpeed_ < 0) {
        throw std::logic_error("Dark matter time step requires synchronized momenta");
    }
    if (!(constant > 0 && a > 0 && std::isfinite(constant) && std::isfinite(a))) {
        throw std::invalid_argument("Invalid dark matter gravitational constant or scale");
    }
    // In supercomoving time dx/ds = p and dp/ds = a g. Limit motion
    // from velocity and acceleration, and resolve cold, small-amplitude
    // modes even when the displacement constraint is initially inactive.
    double const r = width_ / length_;
    double const frequency = std::max({2.5 * maxSpeed_ * r, std::sqrt(4 * a * maxForce_ * r),
        5 * std::sqrt(4 * std::numbers::pi * constant * a * peak_)});
    return frequency == 0 ? std::numeric_limits<double>::infinity() : 1 / frequency;
}

void Particles::kickDrift(gravity::Solver const &field, double kick, double drift) {
    Cloud const cloud(width_, length_, field);
    maxSpeed_ = -1;
    for (auto &particle : particles_) {
        auto const g = correction_.apply(
            particle.position, cloud.acceleration(field, particle.position));
        for (int d = 0; d < 3; ++d) {
            particle.momentum[d] += kick * g[d];
            auto &x = particle.position[d];
            x = wrap(x + drift * particle.momentum[d], length_);
        }
    }
}

double Particles::potentialEnergy(gravity::Solver const &field) const {
    Cloud const cloud(width_, length_, field);
    double sum = 0;
    for (auto const &particle : particles_) {
        double phi = 0;
        cloud.visit(particle.position,
            [&](int i, int j, int k, double w) { phi += w * field.potential(i, j, k); });
        sum += particle.mass * phi;
    }
    return 0.5 * sum;
}

Evolution::Evolution(
    std::span<Particle> particles, int width, double length, double constant, int order)
  : particles_(particles, length)
  , width_(width)
  , constant_(constant)
  , field_(width, length,
        {.boundary = gravity::Boundary::periodic,
            .order = order,
            .gravitationalConstant = constant,
            .tolerance = 1.e-11}) {
    if (particles.empty() || width < 4) {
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
    particles_.balance(field_);
    particles_.finishKick(field_, kick);
}

double Evolution::advance(
    cosmology::ScaleFactor const &scale, cosmology::State &state, double remaining) {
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
    particles_.kickDrift(field_, first, step.supercomoving);
    solve(step.conformal - first);
    state = step.end;
    return step.physical;
}

}    // namespace dark_matter
