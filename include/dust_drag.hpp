// Local backward Euler elimination for one grain size, with frozen thermal speed.
#pragma once

#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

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

}    // namespace drag_detail
}    // namespace dust
