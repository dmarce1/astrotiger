// Cold Keplerian disk of Hopkins (2015), sec. 4.2.4, Eq. (34),
// https://arxiv.org/abs/1409.7395. The softened force, pressure and
// exterior states come directly from the native uniform FV benchmark.
#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_planar_mach.hpp"

namespace amr::physical {

// Our fixed refinement covers the strong central force through the
// reference orbit r=1. Project the same x,y mask through all z planes.
template <int D>
auto diskLayout(int w) {
    auto const& a = getOptions().amr;
    int const b = a.blockSize;
    if (w < 4 || w > (D == 2 ? 64 : 32) || b < 2 || b % 2 || w % b ||
        a.levels < 0 || a.levels > 1 || a.ratio != 2)
        throw std::invalid_argument("Invalid Keplerian disk hierarchy");
    std::vector<std::vector<PointD<D>>> tags(a.levels);
    if (a.levels) {
        auto const gap = [&](int i) { return std::max({0, i - w / 2, w / 2 - i - b}); };
        forEach(Region<D>(w / b), [&](auto x) {
            for (int& i : x) i *= b;
            int const dx = gap(x[0]), dy = gap(x[1]);
            if (25 * (dx * dx + dy * dy) <= w * w) tags[0].push_back(x);
        });
    }
    return makeLayout<D>(w, std::move(tags), LayoutMode::octree, b, machTopology<D>);
}

// Compare cell-centred values with the native circular solution. Equal
// weights per cell on a uniform grid become volume weights across levels.
// Track angular momentum separately from the conserved FV components.
struct DiskDiagnostics {
    double initial = 0, angular = 0, rho = 0, velocity = 0, pressure = 0;
    double circular = 0, annulus = 0;

    template <class State>
    void sample(problems::literature_hydro::Domain const& d, double x, double y,
        State const& u0, State const& u) {
        using problems::literature_hydro::omega;
        double const r = std::sqrt(x * x + y * y);
        double const den = u.getDensity(), den0 = u0.getDensity();
        double const l = x * u[1] - y * u[0];
        initial += (x * u0[1] - y * u0[0]) * d.volume();
        angular += l * d.volume();
        double const weight = 1. / d.count();
        rho += weight * std::abs(den - den0);
        double const vx = u[0] / den - u0[0] / den0, vy = u[1] / den - u0[1] / den0;
        if constexpr (State::kFields == 6)
            velocity += weight * std::hypot(vx, vy, u[2] / den - u0[2] / den0);
        else
            velocity += weight * std::hypot(vx, vy);
        pressure = std::max(pressure, std::abs(u.getPressure() - u0.getPressure()));
        if (std::abs(r - 1.) <= std::max(.1, .5 * d.dx) && r > 0) {
            circular += weight * std::abs(l / den / r - r * omega(x, y));
            annulus += weight;
        }
    }
};

}    // namespace amr::physical
