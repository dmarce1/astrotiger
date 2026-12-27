#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <utility>

#include <helmholtz/eos.hpp>

#include "dg.hpp"
#include "helmholtz_state.hpp"
#include "hyper_subgrid.hpp"
#include "nuclear.hpp"
#include "nuclear_hydro.hpp"
#include "options.hpp"
#include "runge_kutta.hpp"

namespace manufactured::dg {
namespace {

using State = HelmholtzState<double, 3>;
using Vector = std::array<double, 3>;
constexpr double densityUnit = 1.e7;
constexpr double velocityUnit = 1.e9;
constexpr double temperature = 1.e9;
constexpr double secondsPerUnit = 2.e-7;
constexpr double v2 = velocityUnit * velocityUnit;

struct Setup {
    Options saved = globalOptions;

    Setup() {
        auto& h = globalOptions.hydro;
        auto& b = globalOptions.burn;
        h.eos = "helmholtz";
        h.densityUnit = densityUnit;
        h.velocityUnit = velocityUnit;
        b.hydro = true;
        b.timeUnit = secondsPerUnit;
        b.fuel = "{{0.98,He-4},{0.02,C-12}}";
        nuclear::prepareHydro(globalOptions);
    }
    ~Setup() {
        globalOptions = std::move(saved);
    }
};

// Density, composition and thermal energy are spatially uniform. The wave
// velocity is transverse to n=(1,1,1) and its mean advects the phase. Thus
// div v and the material acceleration vanish. The only remaining continuum
// evolution is a homogeneous isochoric burn, including its pressure change.
State shear(Vector const& x, double t, double e) {
    double const phase = 2 * std::numbers::pi * (x[0] + x[1] + x[2] - 0.15 * t);
    double const s = 0.025 * std::sin(phase), c = 0.015 * std::cos(phase);
    Vector const v{0.05 + s + c, 0.05 - s + c, 0.05 - 2 * c};
    double const kinetic = 0.5 * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    return State{{v[0], v[1], v[2], 1., e + kinetic}};
}

template <int P, int N>
Result evolve(double end, double cfl) {
    Setup const setup;
    auto const& options = getOptions();
    auto const& b = options.burn;
    auto const mix = options.hydro.composition.plasma(b.initial, 0);
    helmholtz::Eos const eos;
    auto const initial = eos.evaluate({temperature, densityUnit, mix.abar, mix.zbar});
    double const internal = initial.total.energy.value / v2;
    nuclear::Fractions x;
    for (std::size_t i = 0; i < x.size(); ++i)
        x[i] = b.initial[b.slot[i]];
    nuclear::Network const network;
    auto const burn = network.burn(densityUnit, temperature, end * secondsPerUnit, x);
    if (!(burn.specificHeatRelease > 0))
        throw std::runtime_error("No heat in the uniform reference burn");

    using RK = typename RungeKutta<double, P>::type;
    using Grid = HyperSubgrid<double, 3, N, P, RK, HelmholtzState>;
    auto grid = std::make_unique<Grid>();
    grid->initialize([&](Vector const& position) { return shear(position, 0., internal); });
    double time = 0, heat = 0;
    Result result;
    while (time < end) {
        double const target = std::min(time + cfl * grid->beginStep(), end);
        double const dt = grid->template advanceHydro<false>(time, target);
        if (!(time + dt > time && dt <= target - time))
            throw std::runtime_error("Invalid reacting hydro step");
        heat += grid->lastNuclearHeat();
        time = dt == target - time ? target : time + dt;
        ++result.steps;
    }
    if (!(heat > 0 && std::isfinite(heat)))
        throw std::runtime_error("Reaction source did not heat the DG solution");

    auto const& state = grid->state();
    auto const means = grid->species(), higher = grid->speciesModes();
    result.blocks.push_back({"hydro"});
    result.blocks.push_back({"partial_density"});
    // The exact shear has constant rho and X. Separate their errors to
    // distinguish spurious compression from changes in composition.
    result.blocks.push_back({"density"});
    result.blocks.push_back({"nuclear_X"});
    integrate<P>(N, [&](int cell, Vector const& position, auto const& basis, double weight) {
        auto const exact = shear(position, end, internal + burn.specificHeatRelease / v2);
        double rho = 0;
        for (int f = 0; f < 5; ++f) {
            double value = 0;
            for (std::size_t m = 0; m < basis.size(); ++m)
                value += state[f][m][cell] * basis[m];
            result.blocks[0].add(value, exact[f], weight);
            if (f == 3)
                rho = value;
        }
        if (!(rho > 0))
            throw std::runtime_error("Nonpositive density at a reacting hydro sample");
        result.blocks[2].add(rho, 1., weight);
        constexpr std::size_t cells = N * N * N;
        for (std::size_t s = 0; s < x.size(); ++s) {
            std::size_t const slot = b.slot[s];
            double value = means[slot * cells + cell];
            for (std::size_t m = 1; m < basis.size(); ++m)
                value += higher[(slot * (basis.size() - 1) + m - 1) * cells + cell] * basis[m];
            result.blocks[1].add(value, x[s], weight);
            result.blocks[3].add(value / rho, x[s], weight);
        }
    });
    return result;
}

}    // namespace

template <int P>
Result reactingHydro(int width, double time, double cfl) {
    switch (width) {
    case 4: return evolve<P, 4>(time, cfl);
    case 8: return evolve<P, 8>(time, cfl);
    case 16: return evolve<P, 16>(time, cfl);
    default: throw std::invalid_argument("Reacting hydro widths are 4, 8 and 16");
    }
}

template Result reactingHydro<MMS_ORDER>(int, double, double);

}    // namespace manufactured::dg
