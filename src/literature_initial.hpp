// Shared initial profiles for the Cartesian and one-dimensional gray drivers.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "benchmark_slab.hpp"
#include "constants.hpp"
#include "ensman.hpp"
#include "literature_radiation.hpp"
#include "options.hpp"

namespace problems::radtest {

using slab::Cell;
using slab::Gas;
using std::numbers::pi;

inline constexpr double gammaGas = Gas::kGamma;
inline constexpr double particle = 2.33 * ensman::kHydrogenMass;

enum class Test { sphere, suOlson, pulse, tube, wave, dust };

struct Setup {
    Test test;
    std::string_view mode;
    Constants const c = getCgsConstants();
    double const ratio = getOptions().radiation.clightRsla;
    bool const radial = test == Test::dust || test == Test::sphere;
    bool const moving = test != Test::sphere && test != Test::suOlson;
    double const density = moving ? getUnits().g2code() / std::pow(getUnits().cm2code(), 3) : 1;
    double const energy = moving ? density / (c.c * c.c) : 1;
    double const gasConstant =
        test == Test::wave ? Wave::pressure * c.c * c.c / 1e7 : c.kB / particle;
    double const mu = c.kB / (gasConstant * c.amu);
    double const r0 = 5 * c.pc;
    double const t0 = r0 / 2e5;
    double const rhoFloor = 1e-8 * (3 * 5e5 * c.msol) / (4 * pi * std::pow(r0, 3));
    double const pressureFloor = gammaGas * rhoFloor * sqr(2e5);
    double const time =
        !moving || test == Test::wave ? 1. : c.c * (test == Test::dust ? t0 : 1.);
    double const origin = test == Test::pulse ? -512 : 0;
    double const length = test == Test::sphere ? 2 :
        test == Test::suOlson                  ? 30 :
        test == Test::tube                     ? 128 :
        test == Test::pulse                    ? 1024 :
        test == Test::dust                     ? 4 * r0 :
                                                 1;
    double const opacity = test == Test::sphere            ? (mode == "opaque" ? 7500 : 8) :
        test == Test::pulse && mode.starts_with("dynamic") ? 500 :
        test == Test::dust                                 ? 20 :
                                                             100;
    double const boost =
        test == Test::pulse && !mode.ends_with("rest") ? (mode == "dynamic" ? 3e7 : 1e6) : 0;
    Wave wave{mode == "thick" ? 10. : .01, Wave::pressure*(mode == "thick" ? 10 : 1), ratio};

    Setup(Test kind, std::string_view variant)
      : test(kind)
      , mode(variant) {
        if (!mode.empty() && !(test == Test::sphere && mode == "opaque") &&
            !(test == Test::pulse &&
                (mode == "dynamic" || mode == "rest" || mode == "dynamic_rest")) &&
            !(test == Test::wave && mode == "thick")) {
            throw std::invalid_argument("Unsupported radiation benchmark mode");
        }
    }

    double area(double i) const {
        return radial ? i * i : 1;
    }
    double volume(double i) const {
        return radial ? i * (i + 1) + 1. / 3 : 1;
    }

    Cell fluid(double rho, double velocity, double pressure, double e, double h) const {
        double const v = velocity / c.c, d = rho * density;
        double const thermal = pressure * energy / (gammaGas - 1);
        Gas gas({d * v, d, thermal + .5 * d * v * v, Gas::entropyTracer(thermal)});
        slab::Moment rad{e * energy, h * energy, 0};
        rad.p = rad.m1().flux(0)[0];
        return {gas, rad, 0, test == Test::wave ? wave.extinction : opacity * rho};
    }
};

inline constexpr double dustPower = 2e42;

inline double dustWidth(double r0) {
    return std::sqrt(2.) * .3 * r0;
}

// Density and F/c in CGS. At the single point r = 0 the Gaussian shell's
// 1/r² volume density is undefined. Volume integration uses interior nodes.
inline std::array<double, 2> dustProfile(
    double r, double r0, double rhoFloor, Constants const& c) {
    if (r == 0)
        return {rhoFloor, 0};
    double const sigma = .3 * r0 / std::sqrt(8 * std::log(2.));
    double const rho = std::max(rhoFloor,
        5e5 * c.msol * std::exp(-.5 * sqr((r - r0) / sigma)) /
            (4 * pi * r * r * std::sqrt(2 * pi) * sigma));
    double const h =
        dustPower * ensman::detail::enclosed(r / dustWidth(r0)) / (4 * pi * c.c * r * r);
    return {rho, h};
}

template <int order>
std::array<Cell, 2> initialize(std::vector<Cell>& cells, Setup const& p, double dx) {
    int const n = int(cells.size());
    auto const& c = p.c;
    Tube const tube{c.aR, p.gasConstant};
    double eTube = c.aR * std::pow(tube.t0, 4);
    auto const tubeState = [&](double e) {
        return p.fluid(
            tube.density(e), 0, tube.total - e / 3, e, -tube.slope / (3 * p.opacity));
    };
    double column = 0;
    // Integrate the dusty shell's diffusion contribution from outside
    // inward. The thin exterior starts with a finite angular width.
    for (int i = 0; i < n; ++i) {
        int const j = p.test == Test::dust ? n - 1 - i : i;
        double const x = p.origin + (j + .5) * dx;
        auto& a = cells[j];
        switch (p.test) {
        case Test::sphere: {
            auto const u = shell(j * dx, (j + 1) * dx, p.opacity);
            a = {{}, {u[0], u[1], u[2], u[3]}, 0, x < 1 ? p.opacity : 0.};
            break;
        }
        case Test::suOlson:
            a = {{}, {1e-10, 0, 1e-10 / 3}, std::clamp(.5 / dx - j, 0., 1.), 1};
            a.gas[2] = 1e-10;
            break;
        case Test::pulse: {
            double const t = 1e7 * (1 + std::exp(-.5 * sqr(x / 24)));
            double const e = c.aR * std::pow(t, 4);
            double const pressure = 1.2e7 * p.gasConstant + (c.aR * 1e28 - e) / 3;
            double const rho = pressure / (p.gasConstant * t);
            a = p.fluid(rho, p.boost, pressure, e, 4. / 3 * e * p.boost / c.c);
            break;
        }
        case Test::tube:
            eTube = tube.advance(eTube, dx / 2);
            a = tubeState(eTube);
            eTube = tube.advance(eTube, dx / 2);
            break;
        case Test::wave: {
            auto const& w = p.wave;
            double const e = c.aR * 1e28;
            double const scale = e / w.energy;
            auto const perturb = std::polar(Wave::amplitude, Wave::k * x);
            auto const delta = [&](Wave::C value) { return (value * perturb).real(); };
            a = p.fluid(scale / sqr(c.c) * (1 + perturb.real()), c.c * delta(w.z),
                scale * (Wave::pressure + delta(w.p)), e + scale * delta(w.u[0]),
                scale * delta(w.u[1]));
            a.u.p = p.energy * (e / 3 + scale * delta(w.u[2]));
            a.u.q = p.energy * scale * delta(w.u[3]);
            break;
        }
        case Test::dust: {
            auto const [rho, h] = dustProfile(x, p.r0, p.rhoFloor, c);
            double const width = dustWidth(p.r0);
            double const increment = 3 * p.opacity * rho * h * dx;
            double const e = h / .95 + column + .5 * increment;
            column += increment;
            a = p.fluid(rho, 0,
                std::max(p.pressureFloor, rho * p.gasConstant * std::pow(e / c.aR, .25)), e, h);
            a.source = dustPower * p.energy / c.c *
                ensman::detail::gaussianShell(j * dx / width, (j + 1) * dx / width) /
                (4 * pi * p.volume(j) * std::pow(dx, 3));
            break;
        }
        }
        if constexpr (order == 3) {
            if (p.moving && p.test != Test::wave) {
                a.u.q = radiation::closeM2Slab(a.u.tensor()).q[0];
            }
        }
    }
    if (p.test == Test::tube) {
        std::array<Cell, 2> ends{tubeState(c.aR * std::pow(tube.t0, 4)), tubeState(eTube)};
        if constexpr (order == 3) {
            for (auto& a : ends) {
                a.u.q = radiation::closeM2Slab(a.u.tensor()).q[0];
            }
        }
        return ends;
    }
    return {};
}

}    // namespace problems::radtest
