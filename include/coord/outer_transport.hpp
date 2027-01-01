// Conservative one-way scalar transport on a uniformly refined finite shell forest.
#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <vector>

#include "coord/forest_geometry.hpp"
#include "coord/geometry_quadrature.hpp"
#include "coord/outer_shell.hpp"
#include "dg/dg_matrices.hpp"

namespace coord::outer {

// q = r^2 E, constant outward speed. A radial P1 and angular constant per 3D leaf.
// The zero-flux angular seams need no runtime storage. The forest determines
// the one downstream neighbor of every nonterminal leaf.
class RadialTransport {
    using Index = forest::Index;

public:
    struct Linear {
        double mean, slope;    // q(z) = mean + slope * z, -1 <= z <= 1
    };

    struct Transfer {
        double injected, escaped;
    };

    RadialTransport(FiniteShell const &grading, int layers, int level, double speed)
      : speed_(speed) {
        detail::checkScale(speed);
        if (level < 0 || level > forest::maxLevel || layers <= 0 ||
            6ull * unsigned(layers) >
                (std::uint64_t{std::numeric_limits<Index>::max()} >> (3 * level))) {
            throw std::invalid_argument("Invalid radial transport mesh size");
        }
        auto const domain = shells(grading, layers);
        auto const leaves = forest::uniform<3>(std::vector<int>(domain.mesh.roots(), level));

        // All six orientations share the +x wedge's exact radial partition.
        int const n = 1 << level;
        faces_.reserve(std::size_t(layers) * n + 1);
        faces_.push_back(grading.sample(0).radius);
        double minWidth = std::numeric_limits<double>::max();
        for (int i = 0; i < layers; ++i) {
            auto const &root = domain.roots[6 * std::size_t(i)];
            for (int j = 1; j <= n; ++j) {
                double const r = position(root, {}, {2. * j / n - 1, 0, 0})[0];
                minWidth = std::min(minWidth, r - faces_.back());
                faces_.push_back(r);
            }
        }
        if (!(minWidth > 0))
            throw std::invalid_argument("Unresolved radial face spacing");
        maxDt_ = minWidth / speed_;

        next_.resize(leaves.size(), end);
        columns_.reserve(6 * n * n);
        forest::plan(
            domain.mesh, leaves,
            [&](forest::Mortar<3> const &m) {
                if (m.ownerFace > 1)
                    return;
                assert(m.tile < 0 && m.peerFace == 1 - m.ownerFace);
                if (m.ownerFace == 1)
                    next_[m.owner] = m.peer;
                else
                    next_[m.peer] = m.owner;
            },
            [&](Index i, forest::RootFace f) {
                assert(f.face < 2);
                if (f.face == 0) {
                    using Rule = dg_detail::Rule<20, Quadrature::gaussLegendre>;
                    double const area =
                        faceMeasure<Rule>(domain.roots[f.root], forest::bounds(leaves[i]), 0);
                    columns_.push_back({i, area / (faces_[0] * faces_[0])});
                }
            });
        state_.resize(leaves.size());
    }

    double maxDt() const {
        return maxDt_;
    }
    std::span<double const> faces() const {
        return faces_;
    }
    std::span<Linear const> state() const {
        return state_;
    }

    // Traverse in physical order, keeping the forest index of each leaf.
    void visit(auto const &cell) const {
        for (auto const &column : columns_) {
            Index i = column.first;
            for (std::size_t k = 1; k < faces_.size(); ++k) {
                assert(i != end);
                cell(i, faces_[k - 1], faces_[k], column.omega, state_[i]);
                i = next_[i];
            }
            assert(i == end);
        }
    }

    double energy() const {
        double total = 0;
        visit([&](Index, double a, double b, double omega, Linear q) {
            total += omega * (b - a) * q.mean;
        });
        return total;
    }

    // inflow(first leaf, physical time) supplies finite nonnegative q at the
    // inner sphere. Optionally collect the energy crossing each sphere this step.
    Transfer advance(double t, double dt, auto const &inflow, std::span<double> crossed = {}) {
        if (!(dt > 0 && dt <= maxDt_ && std::isfinite(t) && t + dt > t) ||
            (!crossed.empty() && crossed.size() != faces_.size())) {
            throw std::invalid_argument("Invalid radial step or observer storage");
        }
        std::fill(crossed.begin(), crossed.end(), 0.);
        double const shift = dt * speed_;
        constexpr double node = std::numbers::inv_sqrt3;
        Transfer budget{};
        for (auto const &column : columns_) {
            Index i = column.first;
            double const weight = shift * column.omega;
            // The earlier emission arrives farther out in the incoming strip.
            double const early = inflow(i, t + 0.5 * dt * (1 - node));
            double const late = inflow(i, t + 0.5 * dt * (1 + node));
            assert(early >= 0 && late >= 0 && std::isfinite(early) && std::isfinite(late));
            Linear strip{0.5 * (early + late), 1.5 * node * (early - late)};
            budget.injected += weight * strip.mean;

            for (std::size_t k = 1; k < faces_.size(); ++k) {
                assert(i != end);
                auto &q = state_[i];
                double const f = std::min(1., shift / (faces_[k] - faces_[k - 1]));
                double const g = 1 - f;
                // Shift, then project the two strips onto the local Legendre basis.
                Linear const out{q.mean + g * q.slope, f * q.slope};
                double const kept = q.mean - f * q.slope;
                double const slope =
                    3 * f * g * (kept - strip.mean) + g * g * g * q.slope + f * f * strip.slope;
                q.mean = g * kept + f * strip.mean;
                // Keep both endpoints nonnegative without changing the mean.
                q.slope = std::clamp(slope, -q.mean, q.mean);
                strip = out;
                if (!crossed.empty())
                    crossed[k] += weight * out.mean;
                i = next_[i];
            }
            assert(i == end);
            budget.escaped += weight * strip.mean;
        }
        if (!crossed.empty())
            crossed[0] = budget.injected;
        return budget;
    }

private:
    struct Column {
        Index first;
        double omega;
    };
    static constexpr Index end = std::numeric_limits<Index>::max();
    double speed_, maxDt_;
    std::vector<double> faces_;
    std::vector<Index> next_;
    std::vector<Column> columns_;
    std::vector<Linear> state_;
};

}    // namespace coord::outer
