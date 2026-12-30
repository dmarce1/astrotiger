// Comoving, thermal, free e-/e+ pairs. D always counts baryons alone.
#pragma once

#include <cmath>
#include <cstddef>
#include <functional>
#include <span>
#include <stdexcept>

#include "compton_gas.hpp"
#include "grrad.hpp"

namespace grrad {

struct ThermalPairs {
    double const mu, gamma, rest; // rest = 2 m_e per unit background mass per ion

    ThermalPairs(double weight, double index)
      : mu(weight), gamma(index), rest(restFraction(weight, index)) {}

    // Input rho is baryonic, pressure includes all thermal particles.
    // Q = D z with z = n_+ / (n_- - n_+). Only D is subtracted from E.
    valencia::Conserved fromPrimitive(fo_ccz4::State const &g, valencia::Primitive v,
        double z) const {
        double const factor = 1 + rest * z;
        if (!(z >= 0 && std::isfinite(factor) && v.rho > 0)) {
            throw std::invalid_argument("Expected positive background density and nonnegative pairs");
        }
        v.rho *= factor;
        auto u = valencia::fromPrimitive(g, v, gamma);
        u[valencia::mass] /= factor;
        u[valencia::tau] += rest * (u[valencia::mass] * z);
        return u;
    }

    // For inversion only use D_eff = D + 2 b Q at unchanged E and S_i.
    // The resulting sound speed is for frozen composition. Use the original
    // conserved array with Point::flux so the energy flux subtracts D alone.
    valencia::Point recover(fo_ccz4::State const &g, valencia::Conserved u, double q) const {
        double const d = u[valencia::mass];
        if (!(d > 0 && q >= 0)) {
            throw std::domain_error("Inadmissible GR pair current or background density");
        }
        double const extra = rest * q;
        u[valencia::mass] += extra;
        u[valencia::tau] -= extra;
        valencia::Point point(g, u, gamma);
        point.primitive.rho *= d / u[valencia::mass];
        return point;
    }

private:
    static double restFraction(double mu, double gamma) {
        if (!(mu > 0 && std::isfinite(mu) && gamma > 1 && gamma <= 2)) {
            throw std::invalid_argument("Invalid thermal pair parameters");
        }
        double const r = 2 * radiation::pairMassUnit(mu, getCodeConstants());
        if (!(r > 0 && std::isfinite(r))) {
            throw std::invalid_argument("Unrepresentable pair rest mass");
        }
        return r;
    }
};

// One densitized Q per cell. Trial storage must be disjoint from all inputs.
struct PairCurrent {
    ThermalPairs const eos;
    std::span<double const> current;
    std::span<double> next;

    PairCurrent(ThermalPairs const &mixture, std::span<double const> q, std::span<double> trial)
      : eos(mixture), current(q), next(trial) {}

    void validate(std::size_t cells, std::span<double const> radiation,
        std::span<double const> updated) const {
        auto const overlaps = [](std::span<double const> a, std::span<double const> b) {
            std::less<double const *> const before;
            return !a.empty() && !b.empty() && before(a.data(), b.data() + b.size()) &&
                before(b.data(), a.data() + a.size());
        };
        if (current.size() != cells || next.size() != cells || overlaps(current, next) ||
            overlaps(next, radiation) || overlaps(next, updated) || overlaps(current, updated) ||
            overlaps(current, radiation)) {
            throw std::invalid_argument("Expected disjoint GR pair current buffers");
        }
    }

    double flux(std::size_t i, valencia::Point const &gas, fo_ccz4::State const &g, int d) const {
        return current[i] * (gas.lapse * gas.primitive.velocity[d] - g[fo_ccz4::beta + d]);
    }
};

namespace detail {

inline Opacity const &grayOpacity(Opacity const &opacity) {
    return opacity;
}

inline Opacity grayOpacity(PairCurrent const &pairs) {
    return {0, 0, 1, pairs.eos.gamma};
}

inline valencia::Point gasPoint(Opacity const &opacity, fo_ccz4::State const &g,
    valencia::Conserved const &u, std::size_t, bool = false) {
    return {g, u, opacity.gamma};
}

inline valencia::Point gasPoint(PairCurrent const &pairs, fo_ccz4::State const &g,
    valencia::Conserved const &u, std::size_t i, bool trial = false) {
    return pairs.eos.recover(g, u, trial ? pairs.next[i] : pairs.current[i]);
}

} // namespace detail
} // namespace grrad
