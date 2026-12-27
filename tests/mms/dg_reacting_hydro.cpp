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
#include "dg/dg_tables.hpp"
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

// Diagnose the first *spatial* residual, before any RK combination.
// Separate -div(momentum) inside the element from the lift of the
// normal-momentum jump under a centered mass flux. Their sum is an
// independent reference for the measured HLLC density derivative.
template <int P, int N>
DensityRate initialRate(auto& grid, double cfl) {
    double const dt = cfl * grid.beginStep();
    auto const& increment = grid.template subStep<false>(dt, 0)[3];
    auto const& u = grid.state();
    auto const& powers = dg_detail::gradedPowers<3, P>;
    DensityRate sums{};
    for (std::size_t m = 0; m < powers.size(); ++m) {
        auto const& a = powers[m];
        double const weight = 1. / (N * N * N * (2 * a[0] + 1) * (2 * a[1] + 1) * (2 * a[2] + 1));
        int const degree = a[0] + a[1] + a[2];
        std::array<std::array<int, P>, 3> line{};
        for (int d = 0; d < 3; ++d) {
            auto b = a;
            for (b[d] = 0; b[d] < P - degree + a[d]; ++b[d])
                line[d][b[d]] = dg_detail::gradedIndex(b);
        }
        for (int cell = 0; cell < N * N * N; ++cell) {
            double volume = 0, lift = 0;
            for (int d = 0, stride = N * N; d < 3; ++d, stride /= N) {
                int const i = cell / stride % N;
                int const hi = cell + (i == N - 1 ? 1 - N : 1) * stride;
                int const lo = cell - (i == 0 ? 1 - N : 1) * stride;
                double right = 0, left = 0;
                // Orthogonal tangential modes do not contribute. In the
                // normal direction P_b' contains (2a+1) P_a for b-a odd > 0.
                for (int k = 0; k < P - degree + a[d]; ++k) {
                    auto const& momentum = u[d][line[d][k]];
                    double const v = momentum[cell];
                    if (k > a[d] && (k - a[d]) % 2)
                        volume -= 2 * N * (2 * a[d] + 1) * v;
                    // Traces at +1 and -1 use P_b(+1)=1 and P_b(-1)=(-1)^b.
                    double const sign = k % 2 ? -1. : 1.;
                    right += sign * momentum[hi] - v;
                    left += momentum[lo] - sign * v;
                }
                lift -= 0.5 * N * (2 * a[d] + 1) * (right - (a[d] % 2 ? -left : left));
            }
            double const rate = increment[m][cell] / dt;
            double const diff = rate - volume - lift;
            double const rho = u[3][m][cell] - double(m == 0);
            sums.initial += weight * rho * rho;
            sums.rate += weight * rate * rate;
            if (m == 0)
                sums.mean += weight * rate * rate;
            if (degree == P - 1)
                sums.highest += weight * rate * rate;
            sums.volume += weight * volume * volume;
            sums.lift += weight * lift * lift;
            sums.difference += weight * diff * diff;
        }
    }
    for (double* x : {&sums.initial, &sums.rate, &sums.mean, &sums.highest,
             &sums.volume, &sums.lift, &sums.difference}) {
        if (!std::isfinite(*x))
            throw std::runtime_error("Nonfinite initial density diagnostic");
        *x = std::sqrt(*x);
    }
    return sums;
}

template <int P, int N>
Result evolve(double end, double cfl, bool burn, DensityRate* diagnostic) {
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
    double referenceHeat = 0;
    if (burn) {
        nuclear::Network const network;
        referenceHeat =
            network.burn(densityUnit, temperature, end * secondsPerUnit, x).specificHeatRelease;
        if (!(referenceHeat > 0))
            throw std::runtime_error("No heat in the uniform reference burn");
    }

    using RK = typename RungeKutta<double, P>::type;
    using Grid = HyperSubgrid<double, 3, N, P, RK, HelmholtzState>;
    auto grid = std::make_unique<Grid>();
    grid->initialize([&](Vector const& position) { return shear(position, 0., internal); });
    // initializeMixture needs burn.hydro to seed the same He/C mixture.
    // Disable only the two source half-steps, keeping species transport.
    globalOptions.burn.hydro = burn;
    if (diagnostic) {
        *diagnostic = initialRate<P, N>(*grid, cfl);
        return {};
    }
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
    if (!std::isfinite(heat) || (burn ? heat <= 0 : heat != 0))
        throw std::runtime_error("Unexpected heat in the shear solution");

    auto const& state = grid->state();
    auto const means = grid->species(), higher = grid->speciesModes();
    result.blocks.push_back({"hydro"});
    result.blocks.push_back({"partial_density"});
    // The exact shear has constant rho and X. Separate their errors to
    // distinguish spurious compression from changes in composition.
    result.blocks.push_back({"density"});
    result.blocks.push_back({"nuclear_X"});
    integrate<P>(N, [&](int cell, Vector const& position, auto const& basis, double weight) {
        auto const exact = shear(position, end, internal + referenceHeat / v2);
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
    if (!burn) {
        // A constant passive fraction is an invariant. Its roundoff-level
        // error has no meaningful convergence rate.
        if (!(result.blocks.back().relative()[2] < 1.e-12))
            throw std::runtime_error("Uniform passive fractions changed during shear advection");
        result.blocks.pop_back();
    }
    return result;
}

}    // namespace

template <int P>
Result reactingHydro(int width, double time, double cfl, bool burn, DensityRate* diagnostic) {
    switch (width) {
    case 4: return evolve<P, 4>(time, cfl, burn, diagnostic);
    case 8: return evolve<P, 8>(time, cfl, burn, diagnostic);
    case 16: return evolve<P, 16>(time, cfl, burn, diagnostic);
    default: throw std::invalid_argument("Reacting hydro widths are 4, 8 and 16");
    }
}

template Result reactingHydro<MMS_ORDER>(int, double, double, bool, DensityRate*);

}    // namespace manufactured::dg
