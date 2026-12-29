// Paired timings of full uniform, periodic P2 Euler updates. Sample the
// final DG polynomial separately so error integration does not affect timing.
#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <type_traits>

#include "ader.hpp"
#include "dg/dg_transforms.hpp"
#include "euler_state.hpp"
#ifdef DG_LIMITER_HELMHOLTZ
#include "helmholtz_state.hpp"
#endif
#include "hyper_subgrid.hpp"
#include "options.hpp"
#include "runge_kutta.hpp"
#include "sod_shock_tube.hpp"

#ifndef DG_LIMITER_WIDTH
#define DG_LIMITER_WIDTH 32
#endif

namespace {

constexpr int width = DG_LIMITER_WIDTH;
static_assert(width >= 4 && width % 4 == 0, "Both Sod jumps must lie on cell faces");
constexpr int order = 3;
using RK = RungeKutta<double, order>::type;
using Gas = EulerStateHLLC<double, 2>;

struct Primitive {
    double rho, velocity, pressure;
};

Primitive reference(bool sod, double x, double time) {
    if (!sod)
        return {1 + 0.2 * std::sin(2 * std::numbers::pi * (x - time)), 1, 1};
    // Periodic pair of reflected Riemann problems, before wave interaction.
    static SodSolver const exact(1, 0, 1, 0.125, 0, 0.1, Gas::kGamma);
    auto const [rho, v, p] = exact(std::min(x, 1 - x) - 0.25, time);
    return {rho, x < 0.5 ? v : -v, p};
}

template <class State>
State initial(bool sod, double x) {
    auto const [rho, u, p] = reference(sod, x, 0);
    if constexpr (std::is_same_v<State, Gas>) {
        double const thermal = p * Gas::kInverseGammaMinusOne;
        return Gas({rho * u, 0., rho, thermal + 0.5 * rho * u * u, Gas::entropyTracer(thermal)});
    } else {
        return State::fromPrimitive(rho, {u, 0.}, p);
    }
}

struct Errors {
    double density = 0, pressure = 0, velocity = 0;
    double minDensity = std::numeric_limits<double>::infinity(), maxDensity = 0;
    double minPressure = std::numeric_limits<double>::infinity(), maxPressure = 0;
    double peakVelocityError = 0, peakPressureError = 0;

    void sample(auto const &u, Primitive exact, double weight) {
        double const rho = u.getDensity();
        if (!(rho > 0 && std::isfinite(rho)))
            throw std::runtime_error("Invalid density sample");
        double const p = [&] {
            if constexpr (requires { u.getPressure(); })
                return u.getPressure();
            else
                return u.close().pressure;
        }();
        double const dv = std::hypot(u[0] / rho - exact.velocity, u[1] / rho);
        if (!(p > 0 && std::isfinite(p) && std::isfinite(dv)))
            throw std::runtime_error("Invalid pressure or velocity sample");
        density += weight * std::abs(rho - exact.rho);
        pressure += weight * std::abs(p - exact.pressure);
        velocity += weight * dv;
        minDensity = std::min(minDensity, rho);
        maxDensity = std::max(maxDensity, rho);
        minPressure = std::min(minPressure, p);
        maxPressure = std::max(maxPressure, p);
        peakVelocityError = std::max(peakVelocityError, dv);
        peakPressureError = std::max(peakPressureError, std::abs(p - exact.pressure));
    }
};

template <class Grid>
Errors measure(Grid const &grid, bool sod, double time) {
    using State = typename Grid::template State<double>;
    constexpr int n = Grid::kInteriorWidth;
    constexpr int points = 6;
    using Rule = DgNodal<double, 1, points>;
    constexpr auto powers = dg_detail::gradedPowers<2, order>;
    // All cells share the same reference basis. Contract the complete
    // polynomial, including transverse modes even for aligned exact data.
    static constexpr auto basis = [] {
        std::array<std::array<double, order>, points> b{};
        for (int i = 0; i < points; ++i)
            for (int k = 0; k < order; ++k)
                b[i][k] = dg_detail::legendre(k, Rule::nodes[i]);
        return b;
    }();
    Errors errors;
    for (int i = 0; i < n; ++i)
        for (int a = 0; a < points; ++a) {
            auto const exact = reference(sod, (i + 0.5 * (1 + Rule::nodes[a])) / n, time);
            for (int j = 0; j < n; ++j)
                for (int b = 0; b < points; ++b) {
                    State u{};
                    for (int m = 0; m < int(powers.size()); ++m) {
                        auto const [x, y] = powers[m];
                        double const phi = basis[a][x] * basis[b][y];
                        for (int f = 0; f < State::fieldCount(); ++f)
                            u[f] += phi * grid.state()[f][m][i * n + j];
                    }
                    errors.sample(u, exact, 0.25 * Rule::weights[a] * Rule::weights[b] / (n * n));
                }
        }
    return errors;
}

template <class Grid>
auto totals(Grid const &grid) {
    std::array<long double, 4> sums{};    // two momenta, mass, total energy
    constexpr int n = Grid::kInteriorWidth;
    for (int f = 0; f < 4; ++f) {
        for (double q : grid.state()[f][0]) sums[f] += q;
        sums[f] /= n * n;
        if (!std::isfinite(sums[f])) throw std::runtime_error("Nonfinite total");
    }
    return sums;
}

template <typename Integrator, template <typename, int> class Model = EulerStateHLLC, int n = width>
void run(bool sod, double stop, int pair, int slot, double threshold) {
    constexpr bool ideal = std::is_same_v<Model<double, 2>, Gas>;
    char const *method = std::is_same_v<Integrator, Ader> ? "ader" : "rk";
    auto &h = globalOptions.hydro;
    h.integrator = method;
    h.eos = ideal ? "ideal" : "helmholtz";
    h.fuShuThreshold = threshold;
    HyperSubgrid<double, 2, n, order, Integrator, Model> grid;
    grid.initialize([&](auto const &x) { return initial<Model<double, 2>>(sod, x[0]); });
    auto const startTotals = totals(grid);
    grid.applyLimiter();
    double time = 0;
    int steps = 0;
    using Clock = std::chrono::steady_clock;
    auto const start = pair ? Clock::now() : Clock::time_point{};
    auto advance = grid.hydroStepper();
    while (time < stop) {
        double const dt = advance(time, stop);
        if (!(time + dt > time && dt <= stop - time))
            throw std::runtime_error("Invalid timestep");
        time = grid.stepEndTime(time, dt, stop);
        ++steps;
    }
    std::chrono::duration<double> const elapsed = pair ? Clock::now() - start : Clock::duration{};
    auto const endTotals = totals(grid);
    long double drift = 0;
    for (int f = 0; f < 4; ++f)
        drift = std::max(drift, std::abs(endTotals[f] - startTotals[f]));
    auto const e = measure(grid, sod, time);
    if (pair == 0) return;    // warm both versions and diagnostics
    std::printf("%s,%s,%s,%d,%d,%d,%d,%.17g,%.17g,%d,%.9f,%.9g,%.12Lg,"
                "%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n",
        h.eos.c_str(), method, sod ? "sod" : "contact", order, n, pair, slot, threshold, time,
        steps, elapsed.count(), elapsed.count() * 1.e9 / (double(steps) * n * n), drift, e.density,
        e.pressure, e.velocity, e.minDensity, e.maxDensity, e.minPressure, e.maxPressure,
        e.peakPressureError, e.peakVelocityError);
    std::fflush(stdout);
}

template <typename T>
T number(std::string_view arg) {
    T x{};
    auto const end = arg.data() + arg.size();
    auto const [ptr, ec] = std::from_chars(arg.data(), end, x);
    if (ec != std::errc{} || ptr != end) throw std::invalid_argument("Invalid numeric argument");
    return x;
}

}    // namespace

int main(int argc, char **argv) try {
    int const pairs = argc > 1 ? number<int>(argv[1]) : 3;
    double const stop = argc > 2 ? number<double>(argv[2]) : 0.035;
    double const threshold = argc > 3 ? number<double>(argv[3]) : 0.03;
    if (argc > 4 || pairs < 0 || pairs >= std::numeric_limits<int>::max() ||
        !(stop > 0 && stop <= 0.1 && threshold > 0 && std::isfinite(threshold)))
        throw std::invalid_argument("Expected [pairs>=0] [0<time<=0.1] [threshold>0]");
    // Zero pairs exercises all ten configurations without reading the clock.
    if (pairs) std::puts("eos,integrator,case,order,width,pair,slot,threshold,time,steps,seconds,"
              "ns_per_cell_step,max_abs_drift,rho_l1,p_l1,velocity_l1,rho_min,rho_max,"
              "p_min,p_max,p_linf,velocity_linf");
    for (int pair = 0; pair <= pairs; ++pair) {
        auto const compare = [&](auto simulation, bool sod) {
            for (int slot = 0; slot < 2; ++slot)
                simulation(sod, stop, pair, slot, ((pair + slot) % 2) ? threshold : 0.);
        };
        for (bool sod : {false, true}) {
            compare(run<RK>, sod);
            compare(run<Ader>, sod);
        }
#ifdef DG_LIMITER_HELMHOLTZ
        // The nonlinear EOS has an exact moving contact, but a different Sod solution.
        compare(run<RK, HelmholtzState, 8>, false);
#endif
    }
    return 0;
} catch (std::exception const &error) {
    std::fprintf(stderr, "%s\n", error.what());
    return 1;
}
