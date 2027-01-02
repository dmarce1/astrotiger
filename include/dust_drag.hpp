// Local backward Euler elimination for pressureless grain populations, with frozen thermal speed.
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "dust_transport.hpp"

namespace dust {

struct Grain {
    double radius;
    double materialDensity;

    // Subsonic Epstein law, Paardekooper & Mellema (2006), Eq. 12.
    // Multiply this by sqrt(P/rho_g) and the *other* phase's density to
    // obtain the dimensionless drag coefficient in a velocity equation.
    double coefficient(double dt) const {
        double const column = radius * materialDensity;
        if (!(radius > 0 && materialDensity > 0 && column > 0 && std::isfinite(column) && dt >= 0 &&
                std::isfinite(dt))) {
            throw std::invalid_argument("Invalid Epstein grain or drag interval");
        }
        return (dt / column) * std::sqrt(8. / std::numbers::pi);
    }
};

namespace drag_detail {

    // The grain list is immutable during a run. Compute rates once per
    // accepted interval, even when a bin occupies many patches.
    class Rates {
        std::vector<Grain> grains_;
        std::vector<double> coefficients_;
        double dt_ = 0;
        std::vector<std::size_t> order_;
        bool duplicates_ = false;

        auto key(std::size_t k) const {
            return std::pair{grains_[k].radius, grains_[k].materialDensity};
        }

        // Equal definitions may still carry distinct states. Give these
        // finite inputs a total order, including the sign of zero.
        static auto stateKey(State const &u) {
            return std::array{std::bit_cast<std::uint64_t>(u.rho),
                std::bit_cast<std::uint64_t>(u.momentum[0]),
                std::bit_cast<std::uint64_t>(u.momentum[1]),
                std::bit_cast<std::uint64_t>(u.momentum[2])};
        }

    public:
        explicit Rates(std::span<Grain const> grains)
          : grains_(grains.begin(), grains.end()), coefficients_(grains.size()) {}

        void prepare(std::size_t bins, double dt) {
            if (!bins || bins != grains_.size())
                throw std::invalid_argument("Expected one grain definition per dust bin");
            dt_ = dt;
            for (std::size_t k = 0; k < bins; ++k)
                coefficients_[k] = grains_[k].coefficient(dt);

            // Sort only after validation. The caller's bin numbers remain
            // the indices for coefficients, state, packets and checkpoints.
            if (bins > 1 && order_.empty()) {
                order_.resize(bins);
                std::iota(order_.begin(), order_.end(), std::size_t{0});
                std::sort(order_.begin(), order_.end(),
                    [&](auto a, auto b) { return key(a) > key(b); });
                for (std::size_t i = 1; i < bins; ++i)
                    duplicates_ |= key(order_[i - 1]) == key(order_[i]);
            }
        }

        // Build a cell-specific order only for repeated grain definitions.
        // Finish sorting before any in-place kick changes the sort keys.
        std::span<std::size_t const> order(auto const &get,
            std::vector<std::size_t> &scratch) const {
            static constexpr std::size_t single[]{0};
            if (size() == 1) return single;
            if (!duplicates_) return order_;
            scratch = order_;
            auto first = scratch.begin();
            while (first != scratch.end()) {
                auto last = first + 1;
                while (last != scratch.end() && key(*first) == key(*last)) ++last;
                if (last != first + 1)
                    std::sort(first, last, [&](auto a, auto b) {
                        return stateKey(get(a)) < stateKey(get(b));
                    });
                first = last;
            }
            return scratch;
        }

        std::span<Grain const> grains() const { return grains_; }
        std::size_t size() const { return grains_.size(); }
        double column(std::size_t k) const {
            return grains_[k].materialDensity * grains_[k].radius;
        }
        double coupling(std::size_t k, double density, double speed = 1.) const {
            double const z = coefficients_[k] * density * speed;
            if (std::isnormal(z)) return z;
            // A tiny grain column can overflow dt/column before a small
            // mass rescales it. Widen only the exceptional product.
            long double const scaled = static_cast<long double>(dt_) * density * speed;
            return double(scaled / column(k) * std::sqrt(8. / std::numbers::pi));
        }
    };

    inline Vector velocity(State const& u) {
        return {u.momentum[0] / u.rho, u.momentum[1] / u.rho, u.momentum[2] / u.rho};
    }

    inline Vector difference(Vector const& a, Vector const& b) {
        return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
    }

    inline double norm2(Vector const& a) {
        return std::fma(a[0], a[0], std::fma(a[1], a[1], a[2] * a[2]));
    }

    // For a fine cell l sharing a coarse cell c, v_l' = v_l + b (v_c' - v_l).
    // The complementary form avoids inf / inf in the stiff limit.
    inline double fraction(double z) {
        return z < 1 ? z / (1 + z) : 1 - 1 / (1 + z);
    }

    // Eliminate all fine velocities *before* updating the shared coarse cell.
    // Masses are measured per coarse volume. Either phase can be coarse.
    struct Group {
        Vector old;
        Vector reference{};
        Vector relative{};
        double weight = 0;
        double largest = 0;

        void add(double mass, double b, Vector const& v) {
            double const w = mass * b;
            // Center the weighted sum on the strongest fine contributor.
            // A light first donor can otherwise lose its whole impulse when
            // the large opposing terms cancel in solve(). Translate only
            // the previous sum before including the new reference weight.
            if (w > largest) {
                if (weight)
                    for (int d = 0; d < 3; ++d)
                        relative[d] = std::fma(weight, reference[d] - v[d], relative[d]);
                reference = v;
                largest = w;
            } else {
                for (int d = 0; d < 3; ++d)
                    relative[d] = std::fma(w, v[d] - reference[d], relative[d]);
            }
            weight += w;
        }

        // Resolve both increments directly. In particular when all the heavy
        // fine cells have the same velocity we retain even a tiny recoil.
        Vector solve(double rho) {
            double const total = rho + weight;
            Vector dv;
            for (int d = 0; d < 3; ++d) {
                double const slip = reference[d] - old[d];
                dv[d] = std::fma(weight, slip, relative[d]) / total;
                relative[d] = std::fma(-rho, slip, relative[d]) / total;
            }
            return dv;
        }

        // Mean of this group and a scaled second group. Keep the offset
        // from the strongest contributor until the final slip subtraction.
        Group blend(Group const& other, double scale) const {
            Group result = *this;
            result.add(other.weight, scale, other.reference);
            for (int d = 0; d < 3; ++d)
                result.relative[d] = std::fma(scale, other.relative[d], result.relative[d]) / result.weight;
            return result;
        }

        Vector slip(Vector const& v) const {
            auto result = difference(reference, v);
            for (int d = 0; d < 3; ++d)
                result[d] += relative[d];
            return result;
        }
    };

    // For a fine cell, dt K |v_l' - v_c'|^2 + rho_l |v_l' - v_l|^2 / 2.
    // The coarse cell contributes another rho_c |v_c' - v_c|^2 / 2.
    // All terms are nonnegative even for a tiny slip atop a large bulk speed.
    inline double dissipation(double rho, double b, Vector const& slip) {
        return .5 * rho * b * (2 - b) * norm2(slip);
    }

    inline Vector kick(State const& u, Vector const& dv, double scale) {
        Vector result;
        double const mass = scale * u.rho;
        for (int d = 0; d < 3; ++d)
            result[d] = std::fma(mass, dv[d], u.momentum[d]);
        return result;
    }

    // A gas leaf sees every populated bin of every enclosed dust leaf.
    // Use a single reduced impulse for the legacy coincident pair.
    inline void gasCell(auto const& g, Rates const& rates, bool same, auto const& visit,
        auto const& apply) {
        double const speed = g.speed();
        if (same && rates.size() == 1) {
            visit([&](State const& u, std::size_t, double, Vector& next) {
                if (!u.rho) return;
                double const b = fraction(rates.coupling(0, g.rho, speed));
                double const weight = b * u.rho;
                double const total = g.rho + weight;
                double const gasFraction = weight / total;
                double const dustFraction = b * (g.rho / total);
                auto slip = difference(velocity(u), g.v);
                double const heat =
                    .5 * g.rho * gasFraction * (2 - gasFraction - dustFraction) * norm2(slip);
                next = kick(u, slip, -dustFraction);
                for (double& value : slip)
                    value *= gasFraction;
                apply(slip, heat);
            });
            return;
        }

        // For one size all fine leaves have exactly the same fraction.
        bool const single = rates.size() == 1;
        double const common = single ? fraction(rates.coupling(0, g.rho, speed)) : 0.;
        auto const drag = [&](std::size_t k) {
            return single ? common : fraction(rates.coupling(k, g.rho, speed));
        };
        Group group{g.v};
        visit([&](State const& u, std::size_t k, double volume, Vector& next) {
            next = u.momentum;
            if (u.rho)
                group.add(volume * u.rho, drag(k), velocity(u));
        });
        if (!group.weight) return;
        Vector const dv = group.solve(g.rho);
        double heat = .5 * g.rho * norm2(dv);
        visit([&](State const& u, std::size_t k, double volume, Vector& next) {
            if (!u.rho) return;
            double const b = drag(k);
            Vector const slip = group.slip(velocity(u));
            heat += volume * dissipation(u.rho, b, slip);
            next = kick(u, slip, b);
        });
        apply(dv, heat);
    }

    // The same coarse grain population interacts with all enclosed gas
    // leaves. Preserve the one-population solve for partially empty cells.
    inline void oneBin(State const& u, Rates const& rates, std::size_t k,
        auto const& visit, auto const& put) {
        Group group{velocity(u)};
        visit([&](auto const& g, double vol, auto const&) {
            group.add(vol * g.rho, fraction(rates.coupling(k, u.rho, g.speed())), g.v);
        });
        if (!group.weight) return;
        Vector const dv = group.solve(u.rho);
        double const share = (.5 * u.rho * norm2(dv)) / group.weight;
        visit([&](auto const& g, double, auto const& apply) {
            double const b = fraction(rates.coupling(k, u.rho, g.speed()));
            Vector slip = group.slip(g.v);
            double const heat = dissipation(g.rho, b, slip) + share * g.rho * b;
            for (double& value : slip) value *= b;
            apply(slip, heat);
        });
        put(kick(u, dv, 1.));
    }

    // The fine gas drag weights factor as P_i Q_k times a common rate.
    // The two weighted target velocities therefore need only two reductions.
    // See docs/DUST.md for the elimination and the nonnegative energy budget.
    inline void dustCell(Rates const& rates, auto const& get, auto const& put, auto const& visit) {
        std::vector<std::size_t> scratch;
        auto const order = rates.order(get, scratch);
        std::size_t active = 0, first = 0;
        for (auto k : order) {
            auto const& u = get(k);
            if (!u.rho) continue;
            if (!active || rates.column(k) < rates.column(first)) first = k;
            ++active;
        }
        if (!active) {
            // The owner path must also clear any previously staged gas recoil.
            visit([](auto const&, double, auto const&) {});
            return;
        }
        if (active == 1) {
            oneBin(get(first), rates, first, visit, [&](Vector const& v) { put(first, v); });
            return;
        }

        // Scale the coefficients by the smallest occupied column. This
        // keeps the bin weights finite even for very small grains.
        double const column = rates.column(first);
        auto const q = [&](std::size_t k, double rho) {
            double const ratio = column / rates.column(k);
            if (std::isnormal(ratio)) return rho * ratio;
            return double(static_cast<long double>(rho) * column / rates.column(k));
        };
        double Q = 0;
        for (auto k : order)
            if (double const rho = get(k).rho) Q += q(k, rho);
        Group gas{}, dust{};
        double P = 0, Pr = 0, Qb = 0;
        visit([&](auto const& g, double volume, auto const&) {
            double const speed = g.speed(), mass = volume * g.rho;
            double const r = fraction(rates.coupling(first, Q, speed));
            gas.add(mass, r, g.v);
            double const p = mass * speed;
            P += p;
            Pr = std::fma(p, r, Pr);
        });
        for (auto k : order) {
            auto const& u = get(k);
            if (!u.rho) continue;
            double const b = fraction(rates.coupling(k, P));
            dust.add(u.rho, b, velocity(u));
            Qb = std::fma(q(k, u.rho), b, Qb);
        }
        if (!gas.weight || !dust.weight) return;
        Group const gasTarget = dust.blend(gas, Qb / Q);
        Group const dustTarget = gas.blend(dust, Pr / P);

        // The variance of final dust velocities about their common target
        // supplies the part of the frictional heat missing from a single
        // mean slip. Accumulate shifted velocities, never bulk energies.
        // Store the running mean scaled by sqrt(total drag weight).
        // This avoids forming an overflowing rate times a tiny variance.
        double shared = 0, weight = 0;
        Vector mean{};
        for (auto k : order) {
            auto const& u = get(k);
            if (!u.rho) continue;
            double const z = rates.coupling(k, P), b = fraction(z);
            auto const slip = dustTarget.slip(velocity(u));
            double const w = q(k, u.rho);
            double const total = weight + w;
            double const scale = std::sqrt(u.rho * b / (1 + z));
            if (w && !weight) {
                for (int d = 0; d < 3; ++d) mean[d] = scale * slip[d];
            } else {
                double const left = w ? std::sqrt(weight / total) : 1.;
                double const right = w ? std::sqrt(w / total) : 0.;
                Vector delta;
                for (int d = 0; d < 3; ++d) {
                    double const value = scale * slip[d];
                    delta[d] = std::fma(left, value, -right * mean[d]);
                    mean[d] = std::fma(right, value, left * mean[d]);
                }
                shared += norm2(delta);
            }
            weight = total;
            shared = std::fma(.5 * u.rho * b * b, norm2(slip), shared);
            put(k, kick(u, slip, b));
        }
        double const share = shared / gas.weight;
        visit([&](auto const& g, double, auto const& apply) {
            double const r = fraction(rates.coupling(first, Q, g.speed()));
            Vector slip = gasTarget.slip(g.v);
            double const heat = dissipation(g.rho, r, slip) + share * g.rho * r;
            for (double& value : slip) value *= r;
            apply(slip, heat);
        });
    }

}    // namespace drag_detail
}    // namespace dust
