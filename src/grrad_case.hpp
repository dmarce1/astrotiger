#pragma once

#include <algorithm>
#include <charconv>
#include <cmath>
#include <limits>
#include <numbers>
#include <ostream>
#include <stdexcept>
#include <string_view>

#include "grrad.hpp"

namespace grrad::detail {
constexpr double wave = 2 * std::numbers::pi;

// A smooth, periodic static gravitational field. The lapse and proper cell
// size vary independently. No Einstein constraints are assumed for this test.
inline fo_ccz4::AdmData background(double x) {
    fo_ccz4::AdmData adm;
    adm.lapse = 1 + 0.1 * std::sin(wave * x);
    adm.dLapse[0] = 0.1 * wave * std::cos(wave * x);
    adm.spatial[0] = 1.2 + 0.15 * std::cos(wave * x);
    adm.dSpatial[0][0] = -0.15 * wave * std::sin(wave * x);
    return adm;
}

inline double pulse(double x) {
    return 0.02 + 0.05 * std::exp(-60 * (1 - std::cos(wave * (x - 0.3))));
}

struct Report {
    std::size_t steps{};
    double time{}, energy{}, minimum = std::numeric_limits<double>::infinity();

    double step(double maximum, double target) {
        double const dt = std::min(maximum, target - time);
        if (!(dt > 0 && time + dt > time)) {
            throw std::runtime_error("GR radiation timestep underflow");
        }
        time = dt == target - time ? target : time + dt;
        ++steps;
        return dt;
    }

    void sample(std::ostream *out, double x, double volume, Moments const &m, int band = -1) {
#ifndef NDEBUG
        if (!(m.energy >= 0 && std::isfinite(m.energy))) {
            throw std::domain_error("Nonphysical GR radiation profile");
        }
#endif
        minimum = std::min(minimum, m.energy);
        energy += volume * m.energy;
        if (out) {
            *out << x << ',' << m.energy << ',' << m.flux[0] << ',' << m.flux[1] << ','
                 << m.flux[2] << ',' << m.pressure[0][0];
            if (band >= 0) {
                *out << ',' << band;
            }
            *out << '\n';
        }
    }
};

struct Method {
    int degree;
    bool pn, spectral;
};

inline Method parseMode(std::string_view mode) {
    bool const spectral = mode.starts_with("groups_");
    auto const method = mode.substr(spectral ? 7 : 0);
    bool const pn = method.starts_with('p');
    if (method.size() < 2 || (!pn && !method.starts_with('m'))) {
        throw std::invalid_argument("grrad requires mN, pN, groups_mN, groups_pN, fld, mcfld or packet");
    }
    int degree = -1;
    auto const end = method.data() + method.size();
    auto const parsed = std::from_chars(method.data() + 1, end, degree);
    if (parsed.ec != std::errc{} || parsed.ptr != end || degree < 0 || degree > (pn ? 8 : 4)) {
        throw std::invalid_argument("Unknown grrad angular degree");
    }
    return {degree, pn, spectral};
}

} // namespace grrad::detail
