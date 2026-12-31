#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "physical_constants.hpp"

namespace scf::detail {

// Per-face data while reading profile.data. All physical conversions happen
// before the optional gas-core replacement discards interior zones.
struct SpinFace {
    double radius = 0, rho = 0, mass = 0, weight = 0, j = 0, inertia = 0, omega = 0;
};

struct SpinLaw {
    // Dimensionless specific angular momentum in units sqrt(G M R).
    // label[k] is the circulation divided by 2 pi at gas mass fraction
    // sin^2(k pi/(2N)), with extra resolution near the axis and surface.
    std::vector<double> label;
    double mean = 0, excised = 0;

    double at(double f) const {
        double const x = std::asin(std::sqrt(std::clamp(f, 0., 1.))) * (2 / std::numbers::pi) *
            (label.size() - 1);
        auto const i = std::min(std::size_t(x), label.size() - 2);
        return std::lerp(label[i], label[i + 1], x - i);
    }

    void build(std::vector<SpinFace>& rows, double mass, double length, double particle,
        bool angularMomentum, bool speed, bool inertia, bool weights, bool masses) {
        if (!(mass > 0 && length > 0 && std::isfinite(mass * length)))
            throw std::invalid_argument("MESA rotation needs a positive stellar mass and radius");
        double const scale = std::sqrt(PhysicalConstants::gravitationalConstant<double>() * mass * length);
        double total = 0;
        for (std::size_t i = 0; i < rows.size(); ++i) {
            auto& a = rows[i];
            double const r = a.radius;
            if (!weights) {
                if (masses) {
                    double const next = i + 1 < rows.size() ? rows[i + 1].mass : 0;
                    double const prev = i ? rows[i - 1].mass : a.mass;
                    if (next > a.mass)
                        throw std::invalid_argument("MESA enclosed mass increases inward");
                    a.weight = .5 * (prev - next);
                } else {
                    double const hi = i ? .5 * (rows[i - 1].radius + r) : r;
                    double const lo = i + 1 < rows.size() ? .5 * (r + rows[i + 1].radius) : 0;
                    a.weight = a.rho * (hi * hi * hi - lo * lo * lo);
                }
            }
            if (!(a.weight >= 0))
                throw std::invalid_argument("MESA rotation has a negative shell mass");
            total += a.weight;
            if (!angularMomentum) {
                if (speed)
                    a.j = (2. / 3) * r * (1.e5 * a.omega);
                else
                    a.j = (inertia ? a.inertia : (2. / 3) * r * r) * a.omega;
            }
            a.j /= scale;
            if (!std::isfinite(a.j))
                throw std::invalid_argument("Invalid MESA specific angular momentum");
        }
        if (!(total > 0 && std::isfinite(total)))
            throw std::invalid_argument("Empty MESA rotation mass table");

        double cut = particle, maximum = 0;
        int sign = 0;
        for (auto it = rows.rbegin(); it != rows.rend(); ++it) {
            auto& a = *it;
            a.weight /= total;
            double const removed = std::min(cut, a.weight);
            excised += removed * a.j;
            cut -= removed;
            a.weight = (a.weight - removed) / (1 - particle);
            if (!a.weight)
                continue;
            mean += a.weight * a.j;
            if (a.j) {
                int const direction = a.j < 0 ? -1 : 1;
                if (sign && direction != sign)
                    throw std::invalid_argument("MESA rotation reverses within one star");
                sign = direction;
            }
            // Spherical shell j(mu)=A(1-mu^2) has mean 2A/3.
            a.j = 1.5 * std::abs(a.j);
            maximum = std::max(maximum, a.j);
        }
        if (!sign)
            throw std::invalid_argument("MESA rotation profile has zero spin");
        auto const cumulative = [&](double j) {
            double f = 0;
            for (auto const& a : rows) {
                if (j >= a.j)
                    f += a.weight;
                else {
                    double const x = j / a.j;
                    f += a.weight * x / (1 + std::sqrt(1 - x));
                }
            }
            return f;
        };
        constexpr int bins = 512;
        label.resize(bins + 1);
        double lo = 0;
        for (int i = 1; i < bins; ++i) {
            double const x = std::sin(i * (std::numbers::pi / (2 * bins)));
            double hi = maximum;
            for (int step = 0; step < 48; ++step) {
                double const mid = .5 * (lo + hi);
                if (cumulative(mid) < x * x)
                    lo = mid;
                else
                    hi = mid;
            }
            label[i] = sign * lo;
        }
        label.back() = sign * maximum;
    }
};
}    // namespace scf::detail
