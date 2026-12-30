// Common finite-distance diagnostics for a wave propagating into fresh fuel.
#pragma once

#include <algorithm>
#include <span>
#include <stdexcept>

#include "planar_detonation.hpp"

namespace detonation {

// Four successive passages, measured in the upstream frame. Heat is the
// integrated deposition per reference area (erg/cm^2). Lag is the distance
// to fresh, reacted fuel (use front for missing). Band means are mass weighted.
struct Probe {
    double time, front, heat, lag, specific, original; // s, cm, erg/cm^2, cm, erg/g, seed X
    bool compressed;
    nuclear::Fractions ash;
};

struct Assessment {
    bool sustained = false;
    double speed = 0, lo = 0, hi = 0, q = 0;
};

// Planar acceptance test. Curved callers must supply equivalent mass per
// reference area, or separately analyse their changing swept column.
inline Assessment assess(std::span<Probe const> probes, bool carbon, double radius,
    double rho0, double sound) {
    if (!(radius > 0 && rho0 > 0 && sound > 0) || probes.size() > 4)
        throw std::invalid_argument("Invalid propagation controls");
    if (probes.size() < 4)
        return {};
    auto const &first = probes.front();
    auto const &last = probes.back();
    Assessment result{first.compressed};
    for (std::size_t j = 1; j < probes.size(); ++j) {
        auto const &a = probes[j - 1];
        auto const &b = probes[j];
        if (!(b.front > a.front && b.time > a.time))
            throw std::invalid_argument("Expected ordered shock passages");
        double const speed = (b.front - a.front) / (b.time - a.time);
        result.lo = j == 1 ? speed : std::min(result.lo, speed);
        result.hi = std::max(result.hi, speed);
        double const delta = (b.heat - a.heat) / (rho0 * (b.front - a.front));
        result.sustained &= b.compressed && b.lag >= 0 && b.lag < radius &&
            b.original < 0.01 && b.specific > 1.e17 && delta > 1.e17 &&
            (!carbon || b.ash[isotope(8, 16)] < 0.4);
    }
    result.speed = (last.front - first.front) / (last.time - first.time);
    result.q = (last.heat - first.heat) / (rho0 * (last.front - first.front));
    result.sustained &= result.lo > 1.5 * sound && result.hi < 1.15 * result.lo;
    return result;
}

}    // namespace detonation
