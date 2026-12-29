// Local gravitational energy flux on the periodic Poisson mesh.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <numbers>
#include <numeric>
#include <span>
#include <vector>

#include "amr_parallel.hpp"
#ifdef OCTOII_CUDA
#include "cuda_slab_gas.hpp"
#endif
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
    int first_ = 0, planes_ = 0;
#ifdef OCTOII_CUDA
    std::unique_ptr<astro_cuda::SlabFieldWork> device_;
#endif

public:
    void save(auto const &field, int n, auto const &particles, bool distributedClouds = false) {
        if constexpr (requires { field.firstPlane(); }) {
            first_ = field.firstPlane();
            planes_ = field.planeCount();
        } else {
            planes_ = n;
        }
#ifdef OCTOII_CUDA
        if constexpr (requires { field.device(); }) {
            // The slab kernel keeps its own previous potential. Only
            // the particle midpoint queries may need a host copy.
            if (field.device() && !distributedClouds) {
                previous_.clear();
                return;
            }
        }
#endif
        // A cloud spanning two slabs is sampled by the owner of its
        // right plane. Keep the old left ghost only for these midpoints.
        bool const ghost = planes_ && planes_ < n && distributedClouds;
        previous_.resize(size_t(planes_ + ghost) * n * n);
        forPatches(planes_ + ghost, [&](size_t i) {
            int const x = (first_ + int(i) - int(ghost) + n) % n;
            for (int j = 0; j < n; ++j) {
                auto const row = field.potentialRow(x, j);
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
        double const mean = [&] {
            if constexpr (requires { field.background(); }) {
                first_ = field.firstPlane();
                planes_ = field.planeCount();
                return field.background();
            } else {
                planes_ = n;
                return double(std::accumulate(source_.begin(), source_.end(), 0.L) / source_.size());
            }
        }();
        double const scale = (n / length) * (n / length) / (4 * std::numbers::pi * constant);
#ifdef OCTOII_CUDA
        if constexpr (requires { field.device(); }) {
            if (field.device()) {
                if (planes_) {
                    if (!device_) device_ = std::make_unique<astro_cuda::SlabFieldWork>();
                    device_->finish(n, planes_, mean, scale, step, field.deviceSlab(), source_.data());
                }
                source_.clear();
                return;
            }
            device_.reset();
        }
#endif
        defect_.resize(source_.size());
        size_t const offset = step ? previous_.size() - source_.size() : 0;
        forPatches(planes_, [&](size_t local) {
            int const i = first_ + int(local);
            for (int j = 0; j < n; ++j) {
                auto const phi = field.potentialRow(i, j);
                auto const l = field.potentialRow((i + n - 1) % n, j);
                auto const r = field.potentialRow((i + 1) % n, j);
                auto const b = field.potentialRow(i, (j + n - 1) % n);
                auto const t = field.potentialRow(i, (j + 1) % n);
                for (int k = 0; k < n; ++k) {
                    size_t const a = (local * n + j) * n + k;
                    double const lap = (l[k] + r[k]) + (b[k] + t[k]) +
                        (phi[k ? k - 1 : n - 1] + phi[k + 1 == n ? 0 : k + 1]) - 6 * phi[k];
                    double const residual = source_[a] - mean - scale * lap;
                    source_[a] = step ? 0.5 * (previous_[offset + a] * residual - phi[k] * defect_[a]) : 0.;
                    defect_[a] = residual;
                }
            }
        });
    }

    std::span<double const> previousSlab() const { return previous_; }
    double const *deviceResidualWork() const {
#ifdef OCTOII_CUDA
        if (device_) return device_->data();
#endif
        return nullptr;
    }

    std::span<double const> residualWork() const { return source_; }

    double previous(int n, int i, int j, int k) const {
        bool const ghost = previous_.size() > size_t(planes_) * n * n;
        int const local = (i + n - first_ + int(ghost)) % n;
        return previous_[(size_t(local) * n + j) * n + k];
    }

    // A moving CIC cloud transfers its mass from its old eight weights to
    // its new eight weights. Pair the two stencils through their shared
    // particle. Half the potential drop belongs at each end of the drift.
    void drift(auto const &field, int n, double length, auto const &particles, auto const &add,
        std::span<double const> oldCorrection = {}, std::span<double const> correction = {}) const {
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
            auto const &old = positions_[id];
            auto const &next = particle.position;
            double start = mid(old), end = mid(next);
            if (!correction.empty()) {
                // DM-only binding is m * deltaPhi / 2. Split its change
                // equally between the drift endpoints, including migrants.
                start += 0.5 * oldCorrection[id];
                end += 0.5 * correction[id];
            }
            ++id;
            double const half = 0.5 * particle.mass * (start - end);
            add(old, half);
            add(next, half);
        }
    }

    double operator[](size_t a) const {
        return source_[a];
    }
};

}    // namespace amr::gravity_work
