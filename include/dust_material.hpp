// Specific internal energy and its inverse share one interpolant.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

#include "dust_radiation_pressure.hpp"

namespace dust {

struct MaterialTable {
    std::vector<double> temperature, cv;
    std::vector<Optics> optics;    // Temperature-major, then frequency.

    // Sample analytic material laws once, outside the source iteration.
    static MaterialTable sample(std::span<double const> knots, std::size_t groups,
        auto const &specificHeat, auto const &efficiencies) {
        MaterialTable table;
        if (!groups || knots.size() > table.optics.max_size() / groups)
            throw std::invalid_argument("Invalid grain sampling grid");
        table.temperature.assign(knots.begin(), knots.end());
        table.cv.reserve(knots.size());
        table.optics.reserve(knots.size() * groups);
        for (double t : knots) {
            table.cv.push_back(specificHeat(t));
            for (std::size_t g = 0; g < groups; ++g)
                table.optics.push_back(efficiencies(t, g));
        }
        return table;
    }
};

class HeatCapacity {
public:
    struct Knot {
        double temperature, cv;
        long double energy;
    };

private:
    std::vector<Knot> knots_;
    bool constant_ = true;

    static void check(long double x) {
        if (!(x >= 0 && std::isfinite(x)))
            throw std::domain_error("Expected a finite nonnegative grain state");
    }

public:
    explicit HeatCapacity(double cv) : knots_{{0., cv, 0.L}} {
        if (!(cv > 0 && std::isfinite(cv)))
            throw std::invalid_argument("Invalid grain specific heat");
    }

    HeatCapacity(std::span<double const> t, std::span<double const> cv) {
        if (t.empty() || t.size() != cv.size() || t.front() != 0 || !(cv.back() > 0))
            throw std::invalid_argument("Expected grain heat data starting at zero temperature");
        knots_.reserve(t.size());
        long double e = 0;
        for (std::size_t j = 0; j < t.size(); ++j) {
            if (!std::isfinite(t[j]) || !std::isfinite(cv[j]) || cv[j] < 0 ||
                (j && (!(t[j] > t[j - 1]) || !cv[j])))
                throw std::invalid_argument("Invalid grain temperature or specific heat");
            if (j) {
                e += .5L * (static_cast<long double>(cv[j - 1]) + cv[j]) *
                    (static_cast<long double>(t[j]) - t[j - 1]);
                if (!(e > knots_.back().energy && std::isfinite(e)))
                    throw std::range_error("Indistinguishable grain energy knots");
                constant_ &= cv[j] == cv.front();
            }
            knots_.push_back({t[j], cv[j], e});
        }
    }
    bool constant() const { return constant_; }
    std::span<Knot const> knots() const { return knots_; }
    std::size_t interval(long double t) const {
        check(t);
        auto const end = std::upper_bound(knots_.begin(), knots_.end(), t,
            [](long double x, Knot const &k) { return x < k.temperature; });
        return std::size_t(end - knots_.begin() - 1);
    }

private:
    long double interpolate(std::size_t j, long double t) const {
        auto const &a = knots_[j];
        if (j + 1 == knots_.size()) return a.cv;
        auto const &b = knots_[j + 1];
        long double const left = t - a.temperature, right = b.temperature - t;
        return (right * a.cv + left * b.cv) / (left + right);
    }

public:
    long double cv(long double t) const {
        return interpolate(interval(t), t);
    }

    long double energy(long double t) const {
        if (constant_) {
            check(t);
            return t * knots_.front().cv;
        }
        auto const j = interval(t);
        auto const &a = knots_[j];
#ifndef NDEBUG
        check(t);
#endif
        return a.energy + .5L * (t - a.temperature) * (a.cv + interpolate(j, t));
    }

    // Invert e(T) + extraCv*T. The linear term absorbs an implicit
    // collisional conductance without another nonlinear solve.
    long double temperature(long double e, long double extraCv = 0) const {
        check(e);
        check(extraCv);
        if (constant_) return e / (knots_.front().cv + extraCv);
        auto const value = [&](Knot const &k) { return k.energy + extraCv * k.temperature; };
        auto const end = std::upper_bound(knots_.begin(), knots_.end(), e,
            [&](long double x, Knot const &k) { return x < value(k); });
        auto const &a = *(end - 1);
        long double const de = e - value(a), left = a.cv + extraCv;
        if (!de) return a.temperature;
        if (end == knots_.end()) return a.temperature + de / left;
        // cv(T)^2 varies linearly with energy on a linear-cv segment.
        // Avoid subtracting nearly equal quadratic roots.
        long double const right = end->cv + extraCv, rem = value(*end) - e;
        long double const slope = std::sqrt((rem * left * left + de * right * right) / (rem + de));
        return a.temperature + 2 * de / (left + slope);
    }
};

}    // namespace dust
