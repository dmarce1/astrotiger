// Periodic Euler-Poisson coupling at synchronized AMR cycle boundaries.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <vector>

#include "amr_hydro.hpp"
#include "amr_parallel.hpp"
#include "dark_matter.hpp"
#include "gravity.hpp"

namespace amr {

template <typename Mesh>
class PeriodicGravity {
    static_assert(Mesh::dimensions == 3 && Mesh::hasTracer);
    using Vector = std::array<double, 3>;
    using Fields = typename Mesh::Fields;

    struct Patch {
        size_t offset;
        Vector maximum;
        double potentialEnergy;
    };

    Mesh &mesh_;
    double length_;
    double constant_;
    int width_ = 0;
    std::unique_ptr<gravity::Solver> solver_;
    std::vector<Patch> patches_;
    std::vector<Vector> acceleration_;
    double maximum_ = 0;
    double residual_ = 0;
    std::optional<dark_matter::Particles> particles_;

    // Intersect a leaf cell at resolution n with the Poisson grid at
    // resolution width_. The common lattice has spacing 1/(n*width_).
    // Intersections are exact even on a non-power-of-two hydro mesh.
    void overlaps(PointD<3> x, int n, auto const &visit) const {
        auto const line = [&](int d, auto const &next) {
            int const lo = x[d] * width_;
            int const hi = lo + width_;
            for (int j = lo / n; j * n < hi; ++j) {
                next(j, std::min(hi, (j + 1) * n) - std::max(lo, j * n));
            }
        };
        line(0, [&](int i, int dx) {
            line(1, [&](int j, int dy) {
                line(2, [&](int k, int dz) { visit(i, j, k, double(dx) * dy * dz); });
            });
        });
    }

    void solve(double particleKick = 0) {
        // O(active cells) storage. Do not expand the entire domain to
        // the resolution of a possibly very small, deeply refined patch.
        size_t const cells = mesh_.cells();
        // A centered periodic gradient vanishes on a two-cell mesh.
        int width = particles_ ? 4 : 2;
        while (size_t(width) * width * width < cells) {
            width *= 2;
        }
        if (width != width_) {
            solver_.reset();
            solver_ = std::make_unique<gravity::Solver>(width, length_,
                gravity::Options{.boundary = gravity::Boundary::periodic,
                    .gravitationalConstant = constant_, .tolerance = 1.e-11});
            width_ = width;
        }
        acceleration_.resize(cells);
        patches_.resize(mesh_.size());
        auto rho = solver_->scalarSource();
        std::fill(rho.begin(), rho.end(), 0.);
        // Several leaves may deposit into the same cell. Sum in layout
        // order, using the Poisson cell volume as the denominator.
        size_t offset = 0;
        for (size_t p = 0; p < mesh_.size(); ++p) {
            auto const &[level, box] = mesh_.region(p);
            int const n = mesh_.baseWidth() << level;
            double const invVolume = 1. / (double(n) * n * n);
            auto const &means = mesh_.state(p).getDensity()[0];
            patches_[p].offset = offset;
            offset += box.volume();
            forEach(box, [&](auto x) {
                double const coefficient = means[box.flatten(x)] * invVolume;
                overlaps(x, n, [&](int i, int j, int k, double volume) {
                    rho[(size_t(i) * width + j) * width + k] += coefficient * volume;
                });
            });
        }
        if (particles_) {
            particles_->deposit(rho, width);
        }
        residual_ = solver_->solve(rho).final.relativeResidual;
        if (particles_) {
            particles_->finishKick(*solver_, particleKick);
        }

        // Gather with the volume adjoint of deposition. The periodic
        // centered difference then imparts zero net force up to solve error.
        double const invVolume = 1. / (double(width) * width * width);
        forPatches(mesh_.size(), [&](size_t p) {
            auto const &[level, box] = mesh_.region(p);
            int const n = mesh_.baseWidth() << level;
            auto const &means = mesh_.state(p).getDensity()[0];
            auto &patch = patches_[p];
            patch.maximum = {};
            double energy = 0;
            forEach(box, [&](auto x) {
                size_t const cell = box.flatten(x);
                auto &g = acceleration_[patch.offset + cell];
                g = {};
                double phi = 0;
                overlaps(x, n, [&](int i, int j, int k, double volume) {
                    auto const force = solver_->acceleration(i, j, k);
                    double const weight = volume * invVolume;
                    phi += weight * solver_->potential(i, j, k);
                    for (int d = 0; d < 3; ++d) {
                        g[d] += weight * force[d];
                    }
                });
                energy += means[cell] * phi;
                for (int d = 0; d < 3; ++d) {
                    patch.maximum[d] = std::max(patch.maximum[d], std::abs(g[d]));
                }
            });
            patch.potentialEnergy = 0.5 * energy / (double(n) * n * n);
        });
        Vector maximum{};
        for (auto const &patch : patches_) {
            for (int d = 0; d < 3; ++d) {
                maximum[d] = std::max(maximum[d], patch.maximum[d]);
            }
        }
        maximum_ = std::accumulate(maximum.begin(), maximum.end(), 0.);
    }

    // A constant velocity shift in each leaf is exact in the modal space.
    // Use mean-in-time momentum for the work, preserving internal energy
    // pointwise as well as leaving density and entropy tracer unchanged.
    void kick(size_t p, Fields &u, double dt) const {
        for (size_t i = 0; i < u[3][0].size(); ++i) {
            Vector delta = acceleration(p, i);
            for (double &v : delta) {
                v *= dt;
            }
            for (size_t m = 0; m < u[3].size(); ++m) {
                double const rho = u[3][m][i];
                double work = 0;
                for (int d = 0; d < 3; ++d) {
                    auto &momentum = u[d][m][i];
                    double const change = rho * delta[d];
                    work += delta[d] * (momentum + 0.5 * change);
                    momentum += change;
                }
                u[4][m][i] += work;
            }
        }
    }

public:
    // Construct after initialization or restart. All further mesh changes
    // go through adapt() so a remap also updates the gravitational field.
    // Keep any supplied particle storage alive and unchanged between calls.
    PeriodicGravity(Mesh &mesh, double length, double constant,
        std::span<dark_matter::Particle> particles = {})
      : mesh_(mesh)
      , length_(length)
      , constant_(constant) {
        if (mesh.omega().rotating() || mesh.scale().enabled()) {
            throw std::invalid_argument("Periodic self-gravity requires a stationary mesh");
        }
        if (!particles.empty()) {
            for (size_t p = 0; p < mesh.size(); ++p) {
                if (!mesh.owns(p)) {
                    throw std::invalid_argument("Dark matter requires a local mesh");
                }
            }
            particles_.emplace(particles, length);
        }
        solve();
    }

    bool adapt(double threshold) {
        if (!mesh_.adapt(threshold)) {
            return false;
        }
        solve();
        return true;
    }

    int width() const {
        return width_;
    }
    double residual() const {
        return residual_;
    }
    double potentialEnergy() const {
        double energy = 0;
        for (auto const &patch : patches_) {
            energy += patch.potentialEnergy;
        }
        // Mesh totals are per unit physical volume, while particle masses
        // are extensive. Both contributions use the combined potential.
        if (particles_) {
            energy += particles_->potentialEnergy(*solver_) / (length_ * length_ * length_);
        }
        return energy;
    }
    Vector const &acceleration(size_t p, size_t i) const {
        return acceleration_[patches_[p].offset + i];
    }

    double advance(double time, double finalTime, TimeStepping stepping) {
        // Hydro uses a unit cube. Divide physical time by L, with velocities
        // unchanged. RAMSES-style time centering uses old and new gravity
        // on either side of a complete synchronized (possibly subcycled) step.
        double const remaining = finalTime - time;
        double const allowed = particles_ ?
            std::min(remaining, particles_->stepLimit(constant_)) : remaining;
        double const limit = allowed / length_;
        typename Mesh::Kick const source{
            [&](size_t p, Fields &u, double half) { kick(p, u, length_ * half); },
            length_ * maximum_};
        double const dt = mesh_.advance(0., limit, stepping, source);
        double const physical = dt == limit ? allowed : length_ * dt;
        if (!(time + physical > time)) {
            throw std::runtime_error("Euler-Poisson time step stalled");
        }
        // Only move particles once hydro has accepted the step, keeping
        // retries and all fine substeps on the old gravitational field.
        if (particles_) {
            particles_->kickDrift(*solver_, 0.5 * physical, physical);
        }
        solve(0.5 * physical);
        forPatches(mesh_.size(), [&](size_t p) { kick(p, mesh_.state(p), 0.5 * physical); });
        return physical;
    }
};

}    // namespace amr

namespace problems {

void runAmrGravity(Run const &run);

}    // namespace problems
