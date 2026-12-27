#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "amr_hydro.hpp"
#include "bench.hpp"
#include "cuda_backend.hpp"
#include "cuda_hydro.hpp"
#include "hydro_problems.hpp"
#include "hyper_subgrid.hpp"

void startProbe();
void endProbe(char const* kernel, int side);

namespace {

void difference(double& e, double a, double b) {
    if (!std::isfinite(a) || !std::isfinite(b))
        throw std::runtime_error("Nonfinite multistep result");
    e = std::max(e, std::abs(a - b) / std::max({1., std::abs(a), std::abs(b)}));
}
void compare(double& e, auto const& u, auto const& v) {
    for (std::size_t f = 0; f < u.size(); ++f)
        for (std::size_t m = 0; m < u[f].size(); ++m)
            for (std::size_t i = 0; i < u[f][m].size(); ++i)
                difference(e, u[f][m][i], v[f][m][i]);
}

using astro_cuda::Mode;
using astro_cuda::ScopedMode;

template <int side, class I>
void hydro() {
    constexpr int count = side * side;
    constexpr double dt = .014 / side;
    using Grid = HyperSubgrid<double, 2, side, 3, I, EulerStateHLLC>;
    Grid initial;
    initial.initialize([](auto const& x) {
        return problems::hydroState(
            1 + .03 * std::sin(2 * std::numbers::pi * (x[0] + x[1])), .1, -.075, 1.);
    });
    initial.applyLimiter();
    Grid grid;
    auto const sample = [&](Mode mode) {
        ScopedMode const dispatch(mode);
        // New solver-owned scratch each sample. Include first upload and
        // topology setup, then evolve the same state through four steps.
        grid = initial;
        return bench::single_wall([&] {
            for (int j = 0; j < 4; ++j) {
                double const span = j == 3 ? .75 * dt : dt;
                if (grid.advanceHydro(0., span) != span)
                    throw std::runtime_error("Unexpected hydro retry");
            }
        });
    };
    sample(Mode::cpu);
    auto const ref = grid.state();
    auto const limited = astro_cuda::hydro::completedLimits();
    if (bench::verify_only)
        startProbe();
    sample(Mode::gpu);
    if (bench::verify_only)
        endProbe(std::is_same_v<I, Ader> ? "ADER 4 steps" : "SSPRK3 4 steps", side);
    if (astro_cuda::hydro::completedLimits() - limited != (std::is_same_v<I, Ader> ? 4 : 16))
        throw std::runtime_error("Expected all uniform hydro limiters on device");
    double e = 0;
    compare(e, ref, grid.state());
    bench::measure(
        "Hydro", std::is_same_v<I, Ader> ? "ADER 4 steps" : "SSPRK3 4 steps", "Euler 2D HLLC", side,
        count, "wall", [&] { return sample(Mode::cpu); }, [&] { return sample(Mode::gpu); }, e);
}

// The refined half occupies [1/2,1) in x and splits once in y. Both
// orientations of the coarse face occur across the periodic wrap.
auto mixedLayout(int n) {
    return amr::Hydro::Layout{
        {0, {{0, 0}, {n / 2, n}}}, {1, {{n, 0}, {2 * n, n}}}, {1, {{n, n}, {2 * n, 2 * n}}}};
}

template <class Grid>
void mixed(Grid const& initial, char const* family, char const* op, char const* variant,
    amr::TimeStepping method) {
    int const n = initial.baseWidth();
    double const dt = .001 / n;
    auto grid = initial;
    auto const run = [&](Mode mode) {
        ScopedMode const dispatch(mode);
        grid = initial;
        auto const elapsed = bench::single_wall([&] {
            for (int j = 0; j < 4; ++j) {
                double const step = grid.advance(0., dt, method);
                if (step != dt)
                    throw std::runtime_error("Unexpected step size in mixed benchmark");
            }
        });
        if (grid.lastFineSteps() != (method == amr::TimeStepping::subcycle ? 2 : 1))
            throw std::runtime_error(std::string("Wrong fine step count for ") + op);
        return elapsed;
    };
    run(Mode::cpu);
    auto const ref = grid;
    auto const limited = astro_cuda::hydro::completedLimits();
    auto const mortars = astro_cuda::hydro::completedMortars();
    if (bench::verify_only)
        startProbe();
    run(Mode::gpu);
    if (bench::verify_only)
        endProbe(op, n);
    if (astro_cuda::hydro::completedMortars() <= mortars)
        throw std::runtime_error(std::string("Inactive CUDA mortars for ") + op);
    auto const count = std::is_same_v<Grid, amr::AderHydro> ? 1 : 4;
    if (astro_cuda::hydro::completedLimits() - limited != 4 * grid.lastFineSteps() * count)
        throw std::runtime_error(std::string("Incomplete CUDA limiting for ") + op);
    double error = 0.;
    for (std::size_t p = 0; p < ref.size(); ++p)
        compare(error, ref.state(p), grid.state(p));
    bench::measure(
        family, op, variant, n, initial.cells(), "wall", [&] { return run(Mode::cpu); },
        [&] { return run(Mode::gpu); }, error);
}

void runMixed(int n) {
    auto const layout = mixedLayout(n);
    auto const profile = [](auto const& x) {
        return problems::hydroState(
            1. + .03 * std::sin(2 * std::numbers::pi * (x[0] + x[1])), .1, -.075, 1.);
    };
    using Step = amr::TimeStepping;
    amr::Hydro rk(n, 1);
    rk.reset(layout);
    rk.initialize(profile);
    mixed(rk, "Hydro", "SSPRK3 AMR", "2D mixed", Step::synchronized);
    mixed(rk, "Hydro", "SSPRK3 subcycle", "2D mixed", Step::subcycle);
    amr::AderHydro ader(n, 1);
    ader.reset(layout);
    ader.initialize(profile);
    mixed(ader, "Hydro", "ADER subcycle", "2D mixed", Step::subcycle);
    mixed(ader, "Hydro", "ADER AMR", "2D mixed", Step::synchronized);
}

template <int side>
void both() {
    hydro<side, Rk3Stage3<double>>();
    hydro<side, Ader>();
}

}    // namespace

void run_steps() {
    for (int n : {8, 12, 16, 24})
        runMixed(n);
    both<8>();
    both<16>();
    both<32>();
    both<64>();
}
