// Local gravitational energy flux on the periodic Poisson mesh.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <numbers>
#include <numeric>
#include <span>
#include <vector>

#include "amr_parallel.hpp"
#include "dark_matter_detail.hpp"

namespace amr::gravity_work {

// At each field cell define D = deposited density minus its periodic mean,
// W = D phi / 2, and R = D - Laplacian(phi)/(4 pi G). Then
//
//   delta W = phi_mid delta D - div F - (phi0 R1 - phi1 R0)/2,
//   F_ab = (phi0_a phi1_b - phi1_a phi0_b)/(8 pi G h).
//
// F is the time-integrated Jiang et al. field flux. Evaluating its
// divergence through the same seven-point Laplacian avoids three face
// arrays. Only the local residual term goes back through the overlap map.
// The shared face terms cancel even for an incompletely converged solve.
class FieldWork {
    using Vector = dark_matter::Vector;
    std::vector<double> defect_, previous_, source_;
    std::vector<Vector> positions_;

public:
    void save(auto const &field, int n, auto const &particles) {
        previous_.resize(size_t(n) * n * n);
        forPatches(n, [&](size_t i) {
            for (int j = 0; j < n; ++j) {
                auto const row = field.potentialRow(i, j);
                std::copy_n(row.begin(), n, previous_.data() + (i * n + j) * n);
            }
        });
        positions_.clear();
        positions_.reserve(particles.size());
        for (auto const &particle : particles) {
            positions_.push_back(particle.position);
        }
    }

    // The solve consumes its input. Preserve the physical density until
    // the stencil is available, then reuse this buffer for the work.
    void deposit(std::span<double const> density) {
        source_.assign(density.begin(), density.end());
    }

    void finish(auto const &field, int n, double length, double constant, bool step) {
        double const mean = double(std::accumulate(source_.begin(), source_.end(), 0.L) /
            source_.size());
        double const scale = (n / length) * (n / length) / (4 * std::numbers::pi * constant);
        defect_.resize(source_.size());
        forPatches(n, [&](size_t i) {
            for (int j = 0; j < n; ++j) {
                auto const phi = field.potentialRow(i, j);
                auto const l = field.potentialRow((i + n - 1) % n, j);
                auto const r = field.potentialRow((i + 1) % n, j);
                auto const b = field.potentialRow(i, (j + n - 1) % n);
                auto const t = field.potentialRow(i, (j + 1) % n);
                for (int k = 0; k < n; ++k) {
                    size_t const a = (i * n + j) * n + k;
                    double const lap = (l[k] + r[k]) + (b[k] + t[k]) +
                        (phi[k ? k - 1 : n - 1] + phi[k + 1 == n ? 0 : k + 1]) - 6 * phi[k];
                    double const residual = source_[a] - mean - scale * lap;
                    source_[a] = step ? 0.5 * (previous_[a] * residual - phi[k] * defect_[a]) : 0.;
                    defect_[a] = residual;
                }
            }
        });
    }

    // A moving CIC cloud transfers its mass from its old eight weights to
    // its new eight weights. Pair the two stencils through their shared
    // particle. Half the potential drop belongs at each end of the drift.
    void drift(auto const &field, int n, double length, auto const &particles, auto const &add) const {
        dark_matter::detail::Cloud const cloud(n, length);
        auto const mid = [&](Vector const &x) {
            double value = 0;
            cloud.visit(x, [&](int i, int j, int k, double w) {
                value += w * (previous_[(size_t(i) * n + j) * n + k] + field.potential(i, j, k));
            });
            return 0.5 * value;
        };
        size_t id = 0;
        for (auto const &particle : particles) {
            auto const &old = positions_[id++];
            auto const &next = particle.position;
            double const half = 0.5 * particle.mass * (mid(old) - mid(next));
            add(old, half);
            add(next, half);
        }
    }

    double operator[](size_t a) const {
        return source_[a];
    }
};

}    // namespace amr::gravity_work
